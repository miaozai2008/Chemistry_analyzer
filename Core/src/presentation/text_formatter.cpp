#include "chem/presentation/text_formatter.hpp"

#include <format>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace chem::presentation {

namespace {

[[nodiscard]] std::string join(const std::vector<std::string>& items, std::string_view delimiter) {
    if (items.empty()) {
        return {};
    }
    std::string out = items.front();
    for (std::size_t i = 1; i < items.size(); ++i) {
        out += delimiter;
        out += items[i];
    }
    return out;
}

[[nodiscard]] std::string format_arrow(const domain::ReactionCondition& cond) {
    std::string inner;
    if (!cond.is_standard_temperature()) {
        inner += std::format("{:.2f}K", cond.temperature_k);
    }
    if (!cond.is_standard_pressure()) {
        if (!inner.empty()) {
            inner += ", ";
        }
        inner += std::format("{:.2f}kPa", cond.pressure_kpa);
    }
    if (inner.empty()) {
        return " == ";
    }
    return " ==[" + inner + "]== ";
}

} // namespace

std::string PlainTextResultFormatter::format(const domain::AnalysisResult& result) const {
    std::ostringstream oss;
    const std::string arrow = format_arrow(result.condition);

    for (std::size_t idx = 0; idx < result.reactions.size(); ++idx) {
        const auto& reaction = result.reactions[idx];
        auto render_side = [](const std::vector<domain::BalancedTerm>& terms) {
            std::vector<std::string> parts;
            parts.reserve(terms.size());
            for (const auto& term : terms) {
                std::string piece;
                if (term.coefficient != math::Rational{1}) {
                    piece += term.coefficient.to_string();
                    piece.push_back(' ');
                }
                piece += term.substance.display_formula();
                parts.push_back(std::move(piece));
            }
            return join(parts, " + ");
        };

        if (idx > 0) {
            oss << '\n';
        }
        oss << render_side(reaction.reactants) << arrow << render_side(reaction.products);

        if (reaction.thermodynamics.has_value()) {
            const auto& thermo = *reaction.thermodynamics;
            oss << '\n' << std::format("  dH = {:.2f} kJ/mol", thermo.delta_h_kj);
            if (thermo.delta_s_j_per_k.has_value() && thermo.delta_g_kj.has_value()) {
                oss << std::format(
                    " | dS = {:.2f} J/(mol*K) | dG = {:.2f} kJ/mol",
                    *thermo.delta_s_j_per_k,
                    *thermo.delta_g_kj);
            }
        }
    }

    if (!result.non_participating.empty()) {
        std::vector<std::string> names;
        names.reserve(result.non_participating.size());
        for (const auto& sub : result.non_participating) {
            names.push_back(sub.display_formula());
        }
        oss << "\nNon-participating: " << join(names, ", ");
    }

    if (!result.thermodynamics_complete) {
        oss << "\nThermodynamics unavailable (missing state or data";
        if (!result.missing_thermo_substances.empty()) {
            oss << ": " << join(result.missing_thermo_substances, ", ");
        }
        oss << ")";
    }

    return oss.str();
}

std::string PlainTextResultFormatter::format_error(const Error& error) const {
    if (error.position.has_value()) {
        return std::format("[Error @{}] {}", *error.position, error.message);
    }
    return "[Error] " + error.message;
}

} // namespace chem::presentation
