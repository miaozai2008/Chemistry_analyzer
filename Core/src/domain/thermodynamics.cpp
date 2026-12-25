#include "chem/domain/thermodynamic_calculator.hpp"

#include <algorithm>
#include <unordered_set>

namespace chem::domain {

ThermodynamicEvaluation ThermodynamicCalculator::evaluate(
    const BalancedReaction& reaction,
    const ReactionCondition& condition,
    const ports::IThermodynamicRepository& repository) {
    ThermodynamicEvaluation evaluation;
    // 用集合去重，避免同一缺失物质在结果提示中重复出现。
    std::unordered_set<std::string> seen_missing;

    auto record_missing = [&](const ChemicalSubstance& sub) {
        std::string label = sub.display_formula();
        if (seen_missing.insert(label).second) {
            evaluation.missing_substances.push_back(std::move(label));
        }
    };

    // 盖斯定律（Hess's Law）：
    //   ΔrH° = Σ(ν_产物 * ΔfH°_产物) - Σ(ν_反应物 * ΔfH°_反应物)
    //   ΔrS° = Σ(ν_产物 * S°_产物)   - Σ(ν_反应物 * S°_反应物)
    double delta_h = 0.0;
    double delta_s = 0.0;

    // 即使遇到某个物质缺失数据，也继续扫描剩余项，以便一次性向用户报告所有缺失物质。
    for (const auto& term : reaction.reactants) {
        const auto data = repository.find(term.substance);
        if (!data.has_value()) {
            record_missing(term.substance);
            continue;
        }
        const double coeff = term.coefficient.to_double();
        delta_h -= coeff * data->enthalpy_kj_per_mol;
        delta_s -= coeff * data->entropy_j_per_mol_k;
    }

    for (const auto& term : reaction.products) {
        const auto data = repository.find(term.substance);
        if (!data.has_value()) {
            record_missing(term.substance);
            continue;
        }
        const double coeff = term.coefficient.to_double();
        delta_h += coeff * data->enthalpy_kj_per_mol;
        delta_s += coeff * data->entropy_j_per_mol_k;
    }

    if (!evaluation.missing_substances.empty()) {
        return evaluation;
    }

    ThermodynamicResult thermo;
    thermo.delta_h_kj = delta_h;
    // 熵变与吉布斯自由能变受压强（尤其是气体分压）影响显著，
    // 按原项目物理假设仅在标准压强下直接套用标准摩尔熵估算 ΔG = ΔH - T·ΔS/1000。
    if (condition.is_standard_pressure()) {
        thermo.delta_s_j_per_k = delta_s;
        thermo.delta_g_kj = delta_h - (delta_s * condition.temperature_k) / 1000.0;
    }
    evaluation.result = thermo;
    return evaluation;
}

} // namespace chem::domain
