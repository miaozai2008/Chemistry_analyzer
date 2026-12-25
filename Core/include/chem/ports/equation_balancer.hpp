#pragma once

#include "chem/common/expected.hpp"
#include "chem/domain/equation.hpp"

namespace chem::ports {

// 方程式配平器抽象端口：隔离具体数学配平算法（如零空间法、氧化数法等）与上层业务编排。
class IEquationBalancer {
public:
    virtual ~IEquationBalancer() = default;

    [[nodiscard]] virtual Expected<domain::BalanceResult> balance(
        const domain::ReactionEquation& equation,
        domain::BalanceOptions options = {}) const = 0;
};

} // namespace chem::ports
