#include "chem/presentation/html_formatter.hpp"

#include <cstdlib>
#include <format>
#include <string>
#include <string_view>
#include <vector>

namespace chem::presentation {

namespace {

constexpr std::string_view kMiddleDotUtf8 = "\xC2\xB7";

[[nodiscard]] bool is_ascii_digit(char ch) noexcept {
    return ch >= '0' && ch <= '9';
}

// 对非标签文本做基础 HTML 转义，防止错误消息或尖括号字符破坏 QTextBrowser 的 HTML 渲染。
[[nodiscard]] std::string escape_html(std::string_view text) {
    std::string out;
    out.reserve(text.size());
    for (const char ch : text) {
        switch (ch) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            default: out.push_back(ch); break;
        }
    }
    return out;
}

// 将化学式主体中的数字（含小数下标如 Fe0.95O）包裹为 <sub>...</sub>。
// 因为水合物前缀倍数已拆到 FormulaComponent::multiplier_text 中，这里不会误把 "12H2O" 的 "12" 变成下标。
[[nodiscard]] std::string format_body_with_subscripts(std::string_view body) {
    std::string out;
    out.reserve(body.size() + 16);
    for (std::size_t i = 0; i < body.size();) {
        if (i > 0 && is_ascii_digit(body[i])) {
            out += "<sub>";
            while (i < body.size() && (is_ascii_digit(body[i]) || body[i] == '.')) {
                out.push_back(body[i]);
                ++i;
            }
            out += "</sub>";
        } else {
            out.push_back(body[i]);
            ++i;
        }
    }
    return out;
}

[[nodiscard]] std::string join(const std::vector<std::string>& items, std::string_view delimiter) {
    if (items.empty()) {
        return {};
    }
    std::string result = items.front();
    for (std::size_t i = 1; i < items.size(); ++i) {
        result += delimiter;
        result += items[i];
    }
    return result;
}

// 仅在温度或压强偏离标准态（298.15 K / 101 kPa）时在等号中间标注条件。
[[nodiscard]] std::string format_condition_arrow(const domain::ReactionCondition& cond) {
    std::string inner;
    if (!cond.is_standard_temperature()) {
        inner += std::format("{:.2f}K", cond.temperature_k);
    }
    if (!cond.is_standard_pressure()) {
        if (!inner.empty()) {
            inner.push_back(',');
        }
        inner += std::format("{:.2f}kPa", cond.pressure_kpa);
    }
    return "==" + inner + "==";
}

} // namespace

std::string HtmlResultFormatter::format_substance_html(const domain::ChemicalSubstance& substance) {
    std::string html;
    if (substance.is_bracketed_adduct()) {
        html.push_back('[');
    }

    const auto& comps = substance.components();
    for (std::size_t i = 0; i < comps.size(); ++i) {
        if (i > 0) {
            html += kMiddleDotUtf8;
        }
        html += escape_html(comps[i].multiplier_text);
        html += format_body_with_subscripts(comps[i].body);
    }

    if (substance.is_bracketed_adduct()) {
        html.push_back(']');
    }

    const std::int64_t q = substance.charge();
    if (q != 0) {
        html += "<sup>";
        const auto abs_q = std::llabs(q);
        if (abs_q != 1) {
            html += std::to_string(abs_q);
        }
        html.push_back(q > 0 ? '+' : '-');
        html += "</sup>";
    }

    if (substance.has_state()) {
        html.push_back('(');
        html += escape_html(*substance.state());
        html.push_back(')');
    }
    return html;
}

std::string HtmlResultFormatter::format(const domain::AnalysisResult& result) const {
    const std::string arrow = format_condition_arrow(result.condition);
    std::vector<std::string> lines;

    for (const auto& reaction : result.reactions) {
        // 将反应物或生成物一侧格式化为 HTML 片段，非 1 系数沿用原 Qt 界面蓝色高亮样式。
        auto format_side = [](const std::vector<domain::BalancedTerm>& terms) {
            std::vector<std::string> rendered;
            rendered.reserve(terms.size());
            for (const auto& term : terms) {
                std::string piece;
                if (term.coefficient != math::Rational{1}) {
                    piece += "<span style=\"background-color: #3c9eef;\">";
                    piece += term.coefficient.to_string();
                    piece += "</span>";
                }
                piece += format_substance_html(term.substance);
                rendered.push_back(std::move(piece));
            }
            return rendered;
        };

        lines.push_back(
            join(format_side(reaction.reactants), " + ") +
            arrow +
            join(format_side(reaction.products), " + "));

        if (reaction.thermodynamics.has_value()) {
            const auto& thermo = *reaction.thermodynamics;
            // 使用 C++20 std::format 替代繁琐的 stringstream 拼接与 setprecision 状态管理。
            std::string thermo_line = std::format("\xCE\x94H=<u>{:.2f}</u>kJ/mol", thermo.delta_h_kj);
            if (thermo.delta_s_j_per_k.has_value() && thermo.delta_g_kj.has_value()) {
                thermo_line += std::format(
                    " \xCE\x94S=<u>{:.2f}</u>J/(molK) \xCE\x94G=<u>{:.2f}</u>kJ/mol",
                    *thermo.delta_s_j_per_k,
                    *thermo.delta_g_kj);
            }
            lines.push_back(std::move(thermo_line));
        }
    }

    if (!result.non_participating.empty()) {
        std::vector<std::string> items;
        items.reserve(result.non_participating.size());
        for (const auto& sub : result.non_participating) {
            items.push_back(format_substance_html(sub));
        }
        lines.push_back("\xE5\x8F\xAF\xE8\x83\xBD\xE6\x9C\xAA\xE5\x8F\x82\xE4\xB8\x8E\xE7\x89\xA9\xE8\xB4\xA8:" + join(items, " "));
    }

    if (!result.thermodynamics_complete) {
        std::string msg = "\xE6\x97\xA0\xE6\xB3\x95\xE8\xAE\xA1\xE7\xAE\x97\xE7\x86\xB5\xE7\x84\x93:\xE6\x9C\xAA\xE6\x8C\x87\xE5\xAE\x9A\xE7\x89\xA9\xE6\x80\x81\xE6\x88\x96\xE6\x9C\xAA\xE6\x90\x9C\xE5\xAF\xBB\xE5\x88\xB0\xE6\x95\xB0\xE6\x8D\xAE";
        if (!result.missing_thermo_substances.empty()) {
            msg += " (";
            msg += escape_html(join(result.missing_thermo_substances, ", "));
            msg += ")";
        }
        lines.push_back(std::move(msg));
    }

    return join(lines, "<br>");
}

std::string HtmlResultFormatter::format_error(const Error& error) const {
    return "[\xE9\x94\x99\xE8\xAF\xAF]" + escape_html(error.message);
}

} // namespace chem::presentation
