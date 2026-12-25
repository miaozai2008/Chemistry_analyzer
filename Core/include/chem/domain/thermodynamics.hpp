#pragma once

#include <optional>

namespace chem::domain {

// 单一物质的标准摩尔热力学基础数据（来源通常为 298.15 K、标准压下的标准生成焓与标准熵表）。
struct ThermodynamicData {
    double enthalpy_kj_per_mol{0.0}; // 标准摩尔生成焓 ΔfH° (kJ/mol)
    double entropy_j_per_mol_k{0.0}; // 标准摩尔熵 S° (J/(mol·K))

    [[nodiscard]] bool operator==(const ThermodynamicData&) const = default;
};

// 单个已配平化学反应的热力学计算结果。
// 设计要点：用 std::optional 显式表达“仅在标准大气压下才计算 ΔS 与 ΔG”的业务语义，
// 避免用 0.0 或 NaN 作为哨兵值引起误解。
struct ThermodynamicResult {
    double delta_h_kj{0.0};                  // 反应焓变 ΔrH (kJ/mol)
    std::optional<double> delta_s_j_per_k{}; // 反应熵变 ΔrS (J/(mol·K))，非标压时为空
    std::optional<double> delta_g_kj{};      // 吉布斯自由能变 ΔrG = ΔrH - T·ΔrS/1000 (kJ/mol)

    [[nodiscard]] bool operator==(const ThermodynamicResult&) const = default;
};

} // namespace chem::domain
