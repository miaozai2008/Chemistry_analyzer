#pragma once

#include "chem/ports/equation_balancer.hpp"

namespace chem::balancing {

// ============================================================================
// NullspaceBalancer：基于线性代数右零空间的化学方程式配平器
// ----------------------------------------------------------------------------
// 核心思想：
// 将“各元素原子守恒 + 净电荷守恒”转化为齐次线性方程组 A * x = 0，
// 借助纯数学层 `math::compute_nullspace_basis` 一次性求出所有线性无关的独立基反应，
// 天然支持：
//   - 普通反应与复杂氧化还原反应；
//   - 离子方程式与含自由电子 e<-> 的半反应；
//   - 多独立反应耦合体系（零空间维数 > 1）；
//   - 用户锁定部分物质比例（如 1/3H2O(l) + Cl2(g) -- ...）；
//   - 自动识别未参与反应的惰性/旁观物质。
// ============================================================================
class NullspaceBalancer final : public ports::IEquationBalancer {
public:
    [[nodiscard]] Expected<domain::BalanceResult> balance(
        const domain::ReactionEquation& equation,
        domain::BalanceOptions options = {}) const override;
};

} // namespace chem::balancing
