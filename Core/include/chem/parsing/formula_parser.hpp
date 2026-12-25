#pragma once

#include "chem/common/expected.hpp"
#include "chem/ports/equation_parser.hpp"

#include <string_view>

namespace chem::parsing {

// ============================================================================
// FormulaParser：手写递归下降化学式解析器（实现 ISubstanceParser 端口）
// ----------------------------------------------------------------------------
// 为什么放弃 std::regex 改用手写递归下降解析器？
// 1. 嵌套括号（如 Ca[Mg(CO3)2]）本质上是上下文无关文法，正则表达式不擅长处理；
// 2. 手写解析器无正则编译开销、性能高出一个数量级，且能精确指出出错字节偏移位置；
// 3. 逻辑自顶向下清晰可读，容易扩展新语法规则。
//
// 支持的化学物质语法：
//   - 可选前置有理数系数：2H2O、1/2O2、1/3 H2O(l)
//   - 元素符号、任意层 () 与 [] 嵌套、整数/小数下标（如 Fe0.95O）
//   - 结晶水/加合物分隔符 '·' (U+00B7) 与 '•' (U+2022)，支持带或不带外层 []
//   - 自由电子：e<->
//   - 离子电荷：<+>、<->、<2+>、<3->、<+2>、<-3>
//   - 聚集态与晶型说明：(s)、(l)、(g)、(aq)、(s graphite)、(s alpha-corundum)
// ============================================================================
class FormulaParser final : public ports::ISubstanceParser {
public:
    [[nodiscard]] Expected<domain::ReactionTerm> parse_term(
        std::string_view input,
        domain::ReactionSide side) const override;

    // 仅解析纯化学物质（不含前置反应系数），可供外部直接复用或单元测试单独调用。
    [[nodiscard]] Expected<domain::ChemicalSubstance> parse_substance(std::string_view input) const;
};

} // namespace chem::parsing
