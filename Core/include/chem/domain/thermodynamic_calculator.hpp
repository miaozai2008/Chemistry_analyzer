#pragma once

#include "chem/domain/equation.hpp"
#include "chem/domain/thermodynamics.hpp"
#include "chem/ports/thermo_repository.hpp"

#include <optional>
#include <string>
#include <vector>

namespace chem::domain {

// 单条反应的热力学评估结果：要么得到完整计算结果，要么列出缺失数据的物质清单。
struct ThermodynamicEvaluation {
    std::optional<ThermodynamicResult> result;
    std::vector<std::string> missing_substances;
};

// ============================================================================
// ThermodynamicCalculator：无状态热力学领域服务（Domain Service）
// ----------------------------------------------------------------------------
// 架构要点：
// 该计算跨越了“反应方程”、“温度压强条件”和“物质热力学数据”多个概念，
// 不应硬塞进单一实体类（例如原版塞在 equation::print() 中一边算一边拼 HTML）。
// 它只依赖抽象端口 `ports::IThermodynamicRepository`，因此测试时可注入内存假数据，
// 完全脱离 datas.txt 文件。
// ============================================================================
class ThermodynamicCalculator {
public:
    [[nodiscard]] static ThermodynamicEvaluation evaluate(
        const BalancedReaction& reaction,
        const ReactionCondition& condition,
        const ports::IThermodynamicRepository& repository);
};

} // namespace chem::domain
