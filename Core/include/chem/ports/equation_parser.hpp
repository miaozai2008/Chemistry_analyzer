#pragma once

#include "chem/common/expected.hpp"
#include "chem/domain/equation.hpp"

#include <string_view>

namespace chem::ports {

// ============================================================================
// 解析器抽象端口（Ports）—— 依赖倒置原则（DIP）
// ----------------------------------------------------------------------------
// 说明：
// 高层用例（ReactionAnalyzer）只依赖这里的抽象接口，不依赖具体的解析实现。
// 将“单物质解析”和“整条方程式解析”拆分为两个细粒度接口（接口隔离原则 ISP），
// 未来若想新增 SMILES/LaTeX/其他输入方言，只需实现新适配器并注入即可，
// 核心配平与热力学代码一行无需改动（开闭原则 OCP）。
// ============================================================================

class ISubstanceParser {
public:
    virtual ~ISubstanceParser() = default;

    [[nodiscard]] virtual Expected<domain::ReactionTerm> parse_term(
        std::string_view input,
        domain::ReactionSide side) const = 0;
};

class IEquationParser {
public:
    virtual ~IEquationParser() = default;

    [[nodiscard]] virtual Expected<domain::ReactionEquation> parse(std::string_view input) const = 0;
};

} // namespace chem::ports
