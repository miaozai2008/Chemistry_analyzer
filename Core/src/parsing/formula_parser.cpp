#include "chem/parsing/formula_parser.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace chem::parsing {

namespace {

// 匿名命名空间（Anonymous Namespace）：
// 将仅供本翻译单元内部使用的辅助函数限制为内部链接（替代 C 风格的 static 函数），
// 保持头文件干净、减少对外暴露符号。

constexpr std::string_view kMiddleDotUtf8 = "\xC2\xB7"; // U+00B7 ·
constexpr std::string_view kBulletUtf8 = "\xE2\x80\xA2";    // U+2022 •
constexpr std::size_t kMaxNumberDigits = 9;                 // 限制单个数字位数，防止构造超大系数

[[nodiscard]] bool is_ascii_space(char ch) noexcept {
    return ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n';
}

[[nodiscard]] bool is_ascii_digit(char ch) noexcept {
    return ch >= '0' && ch <= '9';
}

[[nodiscard]] bool is_ascii_upper(char ch) noexcept {
    return ch >= 'A' && ch <= 'Z';
}

[[nodiscard]] bool is_ascii_lower(char ch) noexcept {
    return ch >= 'a' && ch <= 'z';
}

// 零拷贝去除首尾 ASCII 空白：利用 std::string_view 仅移动指针与长度，无堆内存分配。
[[nodiscard]] std::string_view trim(std::string_view sv) noexcept {
    while (!sv.empty() && is_ascii_space(sv.front())) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && is_ascii_space(sv.back())) {
        sv.remove_suffix(1);
    }
    return sv;
}

// 使用 C++17/20 `std::from_chars` 解析正整数：不依赖全局 locale、不抛异常、无需构造临时 std::string。
[[nodiscard]] Expected<std::int64_t> parse_positive_int(std::string_view digits, std::size_t pos) {
    if (digits.empty() || digits.size() > kMaxNumberDigits) {
        return make_error(ErrorCode::InvalidNumber, "Invalid or out-of-range integer", pos);
    }
    if (digits[0] == '0') {
        return make_error(ErrorCode::InvalidNumber, "Integer coefficient cannot have leading zero", pos);
    }
    std::int64_t value = 0;
    const auto [ptr, ec] = std::from_chars(digits.data(), digits.data() + digits.size(), value);
    if (ec != std::errc{} || ptr != digits.data() + digits.size() || value <= 0) {
        return make_error(ErrorCode::InvalidNumber, "Invalid positive integer", pos);
    }
    return value;
}

// 将整数或小数（如 "0.5"、"2.5"、"12"）精确转换为有理数（如 1/2、5/2、12/1），绝不引入浮点误差。
[[nodiscard]] Expected<math::Rational> parse_decimal_or_int(std::string_view text, std::size_t pos) {
    const auto dot = text.find('.');
    if (dot == std::string_view::npos) {
        auto val = parse_positive_int(text, pos);
        if (!val) {
            return Unexpected<Error>{val.error()};
        }
        return math::Rational{*val};
    }

    const std::string_view int_part = text.substr(0, dot);
    const std::string_view frac_part = text.substr(dot + 1);
    if (int_part.empty() || frac_part.empty() || frac_part.find('.') != std::string_view::npos) {
        return make_error(ErrorCode::InvalidNumber, "Malformed decimal number", pos);
    }
    if (int_part.size() + frac_part.size() > kMaxNumberDigits) {
        return make_error(ErrorCode::InvalidNumber, "Decimal number has too many digits", pos);
    }
    if (int_part.size() > 1 && int_part[0] == '0') {
        return make_error(ErrorCode::InvalidNumber, "Decimal number has leading zero", pos);
    }

    std::int64_t whole = 0;
    std::int64_t frac = 0;
    {
        const auto [p1, ec1] = std::from_chars(int_part.data(), int_part.data() + int_part.size(), whole);
        const auto [p2, ec2] = std::from_chars(frac_part.data(), frac_part.data() + frac_part.size(), frac);
        if (ec1 != std::errc{} || p1 != int_part.data() + int_part.size() ||
            ec2 != std::errc{} || p2 != frac_part.data() + frac_part.size()) {
            return make_error(ErrorCode::InvalidNumber, "Invalid decimal number", pos);
        }
    }

    std::int64_t scale = 1;
    for (std::size_t i = 0; i < frac_part.size(); ++i) {
        scale *= 10;
    }

    const std::int64_t numerator = whole * scale + frac;
    if (numerator <= 0) {
        return make_error(ErrorCode::InvalidNumber, "Stoichiometric count must be positive", pos);
    }
    return math::Rational(numerator, scale);
}

// 前置倍数解析结果（用于反应项前的锁定系数如 1/3H2O，或结晶水前的倍数如 0.5H2O、8/3H2O）。
struct MultiplierParse {
    math::Rational value{1};
    std::string raw_text;
    std::size_t consumed{0}; // 消耗的字节数；为 0 表示没有显式前置倍数
};

[[nodiscard]] Expected<MultiplierParse> parse_leading_multiplier(
    std::string_view input,
    bool allow_decimal,
    std::size_t base_pos) {
    MultiplierParse result;
    if (input.empty() || !is_ascii_digit(input[0])) {
        return result;
    }

    std::size_t i = 0;
    while (i < input.size() && is_ascii_digit(input[i])) {
        ++i;
    }

    // 情况 1：分数形式 a/b（如 1/2、8/3）
    if (i < input.size() && input[i] == '/') {
        const std::string_view num_str = input.substr(0, i);
        ++i; // 跳过 '/'
        const std::size_t den_start = i;
        while (i < input.size() && is_ascii_digit(input[i])) {
            ++i;
        }
        if (i == den_start) {
            return make_error(ErrorCode::InvalidNumber, "Missing denominator after '/'", base_pos + den_start);
        }
        auto num = parse_positive_int(num_str, base_pos);
        if (!num) return Unexpected<Error>{num.error()};
        auto den = parse_positive_int(input.substr(den_start, i - den_start), base_pos + den_start);
        if (!den) return Unexpected<Error>{den.error()};
        result.value = math::Rational(*num, *den);
        result.raw_text = std::string(input.substr(0, i));
        result.consumed = i;
        return result;
    }

    // 情况 2：小数形式 a.b（如 0.5H2O）
    if (allow_decimal && i < input.size() && input[i] == '.') {
        ++i; // 跳过 '.'
        const std::size_t frac_start = i;
        while (i < input.size() && is_ascii_digit(input[i])) {
            ++i;
        }
        if (i == frac_start) {
            return make_error(ErrorCode::InvalidNumber, "Missing fractional digits after '.'", base_pos + frac_start);
        }
        auto val = parse_decimal_or_int(input.substr(0, i), base_pos);
        if (!val) return Unexpected<Error>{val.error()};
        result.value = *val;
        result.raw_text = std::string(input.substr(0, i));
        result.consumed = i;
        return result;
    }

    // 情况 3：正整数形式（如 2H2O、12H2O）
    auto num = parse_positive_int(input.substr(0, i), base_pos);
    if (!num) return Unexpected<Error>{num.error()};
    result.value = math::Rational(*num);
    result.raw_text = std::string(input.substr(0, i));
    result.consumed = i;
    return result;
}

// 剥离末尾可选的物态标识，例如 "(l)"、"(aq)"、"(s graphite)"、"(s alpha-corundum)"。
// 关键判定规则：
//   化学基团括号内首字符必然是大写元素字母（如 "(OH)"、"(NH4)"），
//   而物态描述首字符恒为小写字母（如 "(s)"、"(aq)"、"(s graphite)"），
//   因此仅检查末尾无嵌套括号且以小写字母开头即可做到 100% 无歧义区分。
[[nodiscard]] std::optional<std::string> strip_trailing_state(std::string_view& text) {
    if (text.size() < 3 || text.back() != ')') {
        return std::nullopt;
    }
    const std::size_t open = text.rfind('(');
    if (open == std::string_view::npos || open + 1 >= text.size() - 1) {
        return std::nullopt;
    }
    const std::string_view inner = text.substr(open + 1, text.size() - open - 2);
    if (inner.empty() || !is_ascii_lower(inner.front())) {
        return std::nullopt;
    }
    if (inner.find('(') != std::string_view::npos || inner.find(')') != std::string_view::npos) {
        return std::nullopt;
    }
    text = trim(text.substr(0, open));
    return std::string(inner);
}

// 剥离末尾可选的离子电荷标记：兼容原版 <+> / <-> / <2+> / <3-> 及直觉写法 <+2> / <-3>。
[[nodiscard]] Expected<std::int64_t> strip_trailing_charge(std::string_view& text, std::size_t base_pos) {
    if (text.empty() || text.back() != '>') {
        return std::int64_t{0};
    }
    const std::size_t open = text.rfind('<');
    if (open == std::string_view::npos) {
        return make_error(ErrorCode::UnmatchedBracket, "Unmatched '>' in charge specification", base_pos + text.size() - 1);
    }

    const std::string_view inner = text.substr(open + 1, text.size() - open - 2);
    if (inner.empty()) {
        return make_error(ErrorCode::InvalidFormula, "Empty charge specification '<>'", base_pos + open);
    }

    int sign = 0;
    std::string_view magnitude_str;
    if (inner.back() == '+' || inner.back() == '-') {
        sign = (inner.back() == '+') ? 1 : -1;
        magnitude_str = inner.substr(0, inner.size() - 1);
    } else if (inner.front() == '+' || inner.front() == '-') {
        sign = (inner.front() == '+') ? 1 : -1;
        magnitude_str = inner.substr(1);
    } else {
        return make_error(ErrorCode::InvalidFormula, "Charge must contain '+' or '-'", base_pos + open);
    }

    std::int64_t magnitude = 1;
    if (!magnitude_str.empty()) {
        auto parsed = parse_positive_int(magnitude_str, base_pos + open + 1);
        if (!parsed) {
            return Unexpected<Error>{parsed.error()};
        }
        magnitude = *parsed;
    }

    text = trim(text.substr(0, open));
    return sign * magnitude;
}

// 判断 text[pos..] 是否匹配 UTF-8 编码的水合物点号 '·' 或 '•'。
[[nodiscard]] bool matches_adduct_dot(std::string_view text, std::size_t pos, std::size_t& dot_len) noexcept {
    if (text.substr(pos).starts_with(kMiddleDotUtf8)) {
        dot_len = kMiddleDotUtf8.size();
        return true;
    }
    if (text.substr(pos).starts_with(kBulletUtf8)) {
        dot_len = kBulletUtf8.size();
        return true;
    }
    return false;
}

// 判断整体是否被外层方括号 [...] 专用于包裹水合物（兼容旧写法 [KAl(SO4)2·12H2O]）：
// 只有当首尾 '[' 与 ']' 互相配对且内部深度 1 处存在加合物点号时才视为外层包裹，
// 从而避免误拆配合物本身的内层方括号（如 [Fe(CN)6] 或 Ca[Mg(CO3)2]）。
[[nodiscard]] bool is_outer_adduct_brackets(std::string_view text) noexcept {
    if (text.size() < 3 || text.front() != '[' || text.back() != ']') {
        return false;
    }
    int depth = 0;
    bool has_dot_at_depth_one = false;
    for (std::size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '[' || text[i] == '(') {
            ++depth;
        } else if (text[i] == ']' || text[i] == ')') {
            --depth;
            if (depth == 0 && i + 1 < text.size()) {
                return false; // 首部 '[' 在字符串结束前已闭合，说明不是整体外括号
            }
        } else if (depth == 1) {
            std::size_t dot_len = 0;
            if (matches_adduct_dot(text, i, dot_len)) {
                has_dot_at_depth_one = true;
                i += dot_len - 1;
            }
        }
    }
    return depth == 0 && has_dot_at_depth_one;
}

// 在括号深度为 0 的顶层按 '·' 或 '•' 切分加合物各组分。
[[nodiscard]] Expected<std::vector<std::string_view>> split_adduct_components(
    std::string_view text,
    std::size_t base_pos) {
    std::vector<std::string_view> parts;
    int depth = 0;
    std::size_t start = 0;

    for (std::size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '(' || text[i] == '[') {
            ++depth;
        } else if (text[i] == ')' || text[i] == ']') {
            --depth;
            if (depth < 0) {
                return make_error(ErrorCode::UnmatchedBracket, "Unmatched closing bracket", base_pos + i);
            }
        } else if (depth == 0) {
            std::size_t dot_len = 0;
            if (matches_adduct_dot(text, i, dot_len)) {
                parts.push_back(trim(text.substr(start, i - start)));
                i += dot_len - 1;
                start = i + 1;
            }
        }
    }
    if (depth != 0) {
        return make_error(ErrorCode::UnmatchedBracket, "Unclosed opening bracket", base_pos);
    }
    parts.push_back(trim(text.substr(start)));
    return parts;
}

// ============================================================================
// ComponentParser：单组分化学式的手写递归下降解析器
// ----------------------------------------------------------------------------
// 文法定义（EBNF）：
//   Formula := Item+
//   Item    := ( '(' Formula ')' | '[' Formula ']' | Element ) Count?
//   Element := [A-Z][a-z]?
//   Count   := 正整数 | 正小数
// 相比原版从右向左逆序扫描并维护倍乘栈，自顶向下递归下降在括号配对校验、
// 错误位置报告与未来文法扩展上都要清晰得多。
// ============================================================================
class ComponentParser {
public:
    ComponentParser(std::string_view text, std::size_t base_pos)
        : text_(text), base_pos_(base_pos) {}

    [[nodiscard]] Expected<domain::Composition> parse() {
        auto comp = parse_sequence('\0');
        if (!comp) {
            return Unexpected<Error>{comp.error()};
        }
        if (pos_ != text_.size()) {
            return make_error(ErrorCode::InvalidFormula, "Unexpected trailing character in formula", base_pos_ + pos_);
        }
        if (comp->empty()) {
            return make_error(ErrorCode::EmptySubstance, "Formula component cannot be empty", base_pos_);
        }
        return comp;
    }

private:
    // 解析一段元素/分组序列，直到遇到期望的闭合括号 closing_bracket（顶层为 '\0'）或输入末尾。
    [[nodiscard]] Expected<domain::Composition> parse_sequence(char closing_bracket) {
        domain::Composition total;
        std::size_t item_count = 0;

        while (pos_ < text_.size()) {
            const char ch = text_[pos_];
            if (ch == ')' || ch == ']') {
                if (ch == closing_bracket) {
                    break;
                }
                return make_error(ErrorCode::UnmatchedBracket, "Mismatched closing bracket", base_pos_ + pos_);
            }

            // 分支 1：嵌套括号分组 (...) 或 [...]
            if (ch == '(' || ch == '[') {
                const char expected_close = (ch == '(') ? ')' : ']';
                const std::size_t open_pos = pos_;
                ++pos_;

                auto inner = parse_sequence(expected_close);
                if (!inner) {
                    return Unexpected<Error>{inner.error()};
                }
                if (pos_ >= text_.size() || text_[pos_] != expected_close) {
                    return make_error(ErrorCode::UnmatchedBracket, "Unclosed bracket in formula", base_pos_ + open_pos);
                }
                ++pos_; // 消耗闭合括号

                auto mult = parse_optional_count();
                if (!mult) {
                    return Unexpected<Error>{mult.error()};
                }
                total.merge(*inner, *mult);
                ++item_count;
                continue;
            }

            // 分支 2：化学元素符号 [A-Z][a-z]? + 可选下标
            if (is_ascii_upper(ch)) {
                const std::size_t sym_start = pos_;
                ++pos_;
                if (pos_ < text_.size() && is_ascii_lower(text_[pos_])) {
                    ++pos_;
                }
                const std::string_view sym_view = text_.substr(sym_start, pos_ - sym_start);
                auto elem = domain::ElementSymbol::create(sym_view);
                if (!elem) {
                    return Unexpected<Error>{elem.error()};
                }
                auto mult = parse_optional_count();
                if (!mult) {
                    return Unexpected<Error>{mult.error()};
                }
                total.add_element(*elem, *mult);
                ++item_count;
                continue;
            }

            return make_error(
                ErrorCode::InvalidElement,
                std::string("Unexpected character '") + ch + "' in chemical formula",
                base_pos_ + pos_);
        }

        if (item_count == 0) {
            return make_error(ErrorCode::InvalidFormula, "Empty group in chemical formula", base_pos_ + pos_);
        }
        return total;
    }

    // 解析元素或括号后的可选下标（默认为 1）。
    [[nodiscard]] Expected<math::Rational> parse_optional_count() {
        if (pos_ >= text_.size() || !is_ascii_digit(text_[pos_])) {
            return math::Rational{1};
        }
        const std::size_t start = pos_;
        while (pos_ < text_.size() && is_ascii_digit(text_[pos_])) {
            ++pos_;
        }
        if (pos_ < text_.size() && text_[pos_] == '.') {
            ++pos_;
            while (pos_ < text_.size() && is_ascii_digit(text_[pos_])) {
                ++pos_;
            }
        }
        return parse_decimal_or_int(text_.substr(start, pos_ - start), base_pos_ + start);
    }

    std::string_view text_;
    std::size_t base_pos_{0};
    std::size_t pos_{0};
};

} // namespace

Expected<domain::ReactionTerm> FormulaParser::parse_term(
    std::string_view input,
    domain::ReactionSide side) const {
    const std::string_view trimmed = trim(input);
    if (trimmed.empty()) {
        return make_error(ErrorCode::EmptySubstance, "Substance cannot be empty");
    }

    // 第 1 步：解析反应项前的可选用户锁定系数（整数或分数，如 2H2O、1/3H2O）。
    auto leading = parse_leading_multiplier(trimmed, /*allow_decimal=*/false, 0);
    if (!leading) {
        return Unexpected<Error>{leading.error()};
    }

    std::optional<math::Rational> fixed_coeff;
    std::string_view remainder = trimmed;
    if (leading->consumed > 0) {
        fixed_coeff = leading->value;
        remainder = trim(trimmed.substr(leading->consumed));
    }

    // 第 2 步：解析剩余的纯化学物质部分。
    auto substance = parse_substance(remainder);
    if (!substance) {
        return Unexpected<Error>{substance.error()};
    }

    return domain::ReactionTerm{
        std::move(*substance),
        side,
        fixed_coeff,
    };
}

Expected<domain::ChemicalSubstance> FormulaParser::parse_substance(std::string_view input) const {
    std::string_view text = trim(input);
    if (text.empty()) {
        return make_error(ErrorCode::EmptySubstance, "Substance formula cannot be empty");
    }

    // 由外向内逐层剥离：先物态 (...)，再电荷 <...>，最后解析化学式主体。
    auto state = strip_trailing_state(text);
    if (text.empty()) {
        return make_error(ErrorCode::EmptySubstance, "Substance formula cannot be empty");
    }

    auto charge = strip_trailing_charge(text, 0);
    if (!charge) {
        return Unexpected<Error>{charge.error()};
    }
    if (text.empty()) {
        return make_error(ErrorCode::EmptySubstance, "Substance formula cannot be empty");
    }

    // 剥离合法末尾电荷后，化学式主体中不应再残留任何 '<' 或 '>'。
    if (text.find('<') != std::string_view::npos || text.find('>') != std::string_view::npos) {
        return make_error(ErrorCode::InvalidFormula, "Unexpected '<' or '>' in chemical formula");
    }

    // 特例处理：自由电子 "e<->"，不含任何原子但携带 -1 电荷，用于电化学半反应配平。
    if (text == "e") {
        if (*charge != -1) {
            return make_error(ErrorCode::InvalidElement, "Electron must have charge '<->' (e<->)");
        }
        domain::Composition comp;
        comp.set_charge(-1);
        std::vector<domain::FormulaComponent> components;
        components.push_back(domain::FormulaComponent{"", "e"});
        return domain::ChemicalSubstance(std::move(components), std::move(comp), std::move(state), false, true);
    }

    // 若为外层 [] 包裹的水合物（如 [KAl(SO4)2·12H2O]），记录标记并剥离外层 []。
    const bool bracketed_adduct = is_outer_adduct_brackets(text);
    if (bracketed_adduct) {
        text = trim(text.substr(1, text.size() - 2));
    }

    auto parts = split_adduct_components(text, 0);
    if (!parts) {
        return Unexpected<Error>{parts.error()};
    }

    domain::Composition total_composition;
    total_composition.set_charge(*charge);

    std::vector<domain::FormulaComponent> components;
    components.reserve(parts->size());

    // 逐段解析各加合物组分并按倍率合并进总化学组成。
    for (std::size_t idx = 0; idx < parts->size(); ++idx) {
        std::string_view part = (*parts)[idx];
        if (part.empty()) {
            return make_error(ErrorCode::InvalidFormula, "Empty component in hydrate/adduct formula");
        }

        math::Rational component_mult{1};
        std::string mult_text;
        // 水合物/加合物各分段允许前置整数、分数或小数倍率（如 5H2O、0.5H2O、8/3H2O）。
        if (parts->size() > 1) {
            auto parsed_mult = parse_leading_multiplier(part, /*allow_decimal=*/true, 0);
            if (!parsed_mult) {
                return Unexpected<Error>{parsed_mult.error()};
            }
            if (parsed_mult->consumed > 0) {
                component_mult = parsed_mult->value;
                mult_text = std::move(parsed_mult->raw_text);
                part = trim(part.substr(parsed_mult->consumed));
            }
        }

        if (part.empty()) {
            return make_error(ErrorCode::InvalidFormula, "Missing formula after adduct multiplier");
        }

        ComponentParser parser(part, 0);
        auto comp = parser.parse();
        if (!comp) {
            return Unexpected<Error>{comp.error()};
        }
        total_composition.merge(*comp, component_mult);
        components.push_back(domain::FormulaComponent{std::move(mult_text), std::string(part)});
    }

    return domain::ChemicalSubstance(
        std::move(components),
        std::move(total_composition),
        std::move(state),
        bracketed_adduct,
        /*is_electron=*/false);
}

} // namespace chem::parsing
