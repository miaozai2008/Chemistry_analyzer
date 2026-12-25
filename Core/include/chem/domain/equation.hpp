#pragma once

#include "chem/common/expected.hpp"
#include "chem/domain/substance.hpp"
#include "chem/domain/thermodynamics.hpp"
#include "chem/math/rational.hpp"

#include <cmath>
#include <optional>
#include <string>
#include <vector>

namespace chem::domain {

// 物质在化学方程式中所处的侧别（反应物 / 生成物）。
// 使用强类型枚举 enum class 替代原版的 `bool reversed`，大幅提升代码可读性并杜绝参数传反。
enum class ReactionSide {
    Reactant, // 反应物（左侧）
    Product,  // 生成物（右侧）
};

// ============================================================================
// ReactionCondition：反应热力学条件（温度与压强）
// ----------------------------------------------------------------------------
// 通过工厂方法 create() 校验物理合法性（非负且为有限浮点数），
// 并使用容差 kTolerance 替代浮点直接相等判断（避免 25 + 273.15 与 298.15 的精度陷阱）。
// ============================================================================
struct ReactionCondition {
    static constexpr double kStandardTemperatureK = 298.15; // 标准温度 25°C (298.15 K)
    static constexpr double kStandardPressureKPa = 101.0;   // 与原项目约定一致的标准压强 101 kPa
    static constexpr double kTolerance = 1e-6;

    double temperature_k{kStandardTemperatureK};
    double pressure_kpa{kStandardPressureKPa};

    [[nodiscard]] static Expected<ReactionCondition> create(double temperature_k, double pressure_kpa) {
        if (!std::isfinite(temperature_k) || !std::isfinite(pressure_kpa) ||
            temperature_k < 0.0 || pressure_kpa < 0.0) {
            return make_error(ErrorCode::InvalidCondition, "Invalid temperature or pressure");
        }
        return ReactionCondition{temperature_k, pressure_kpa};
    }

    [[nodiscard]] bool is_standard_temperature() const noexcept {
        return std::abs(temperature_k - kStandardTemperatureK) <= kTolerance;
    }

    [[nodiscard]] bool is_standard_pressure() const noexcept {
        return std::abs(pressure_kpa - kStandardPressureKPa) <= kTolerance;
    }

    [[nodiscard]] bool operator==(const ReactionCondition&) const = default;
};

// 未配平的方程式单项：包含物质本身、所在侧别、以及用户可选锁定的化学计量数（如 1/3H2O）。
struct ReactionTerm {
    ChemicalSubstance substance;
    ReactionSide side{ReactionSide::Reactant};
    std::optional<math::Rational> fixed_coefficient{};

    [[nodiscard]] bool operator==(const ReactionTerm&) const = default;
};

// 解析后的未配平化学方程式（纯数据结构，不含求解状态）。
struct ReactionEquation {
    std::vector<ReactionTerm> terms;

    [[nodiscard]] bool empty() const noexcept { return terms.empty(); }
    [[nodiscard]] bool operator==(const ReactionEquation&) const = default;
};

// 已配平反应中的单项：系数保证严格为正，若求解结果为负则自动翻转到对侧。
struct BalancedTerm {
    ChemicalSubstance substance;
    math::Rational coefficient{1}; // 严格正有理数
    ReactionSide side{ReactionSide::Reactant};

    [[nodiscard]] bool operator==(const BalancedTerm&) const = default;
};

// 单个已配平的独立基反应，附带可选的热力学计算结果。
struct BalancedReaction {
    std::vector<BalancedTerm> reactants;
    std::vector<BalancedTerm> products;
    std::optional<ThermodynamicResult> thermodynamics{};

    [[nodiscard]] bool operator==(const BalancedReaction&) const = default;
};

// 配平选项（配置对象模式：后续增加新选项时无需破坏既有函数签名）。
struct BalanceOptions {
    bool normalize_to_integers{true}; // true：化为最简整数比；false：尽量保留用户锁定的分数系数
};

// 配平阶段的输出：包含所有线性无关的基反应，以及在所有基解中系数均为 0 的未参与物质。
struct BalanceResult {
    std::vector<BalancedReaction> reactions;
    std::vector<ChemicalSubstance> non_participating;
};

// 完整分析用例的最终领域输出（完全与 UI 无关，可交给任意格式化器或上层调用方消费）。
struct AnalysisResult {
    ReactionCondition condition;
    std::vector<BalancedReaction> reactions;
    std::vector<ChemicalSubstance> non_participating;
    std::vector<std::string> missing_thermo_substances; // 记录具体缺失物态或查无数据的物质名
    bool thermodynamics_complete{false};
};

} // namespace chem::domain
