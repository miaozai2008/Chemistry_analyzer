#pragma once

#include "chem/common/expected.hpp"
#include "chem/ports/equation_parser.hpp"

#include <memory>
#include <string_view>

namespace chem::parsing {

// ============================================================================
// EquationParser：整条化学方程式解析器（实现 IEquationParser 端口）
// ----------------------------------------------------------------------------
// 组合优于继承（Composition over Inheritance）：
// EquationParser 只负责识别反应分隔符（"--"、"->"、"=="、"=>"）和按 '+' 切分左右各项，
// 单个物质的具体解析委托给通过构造函数注入的 `ISubstanceParser`，两者职责彻底分离。
// ============================================================================
class EquationParser final : public ports::IEquationParser {
public:
    explicit EquationParser(std::shared_ptr<const ports::ISubstanceParser> substance_parser);

    [[nodiscard]] Expected<domain::ReactionEquation> parse(std::string_view input) const override;

private:
    std::shared_ptr<const ports::ISubstanceParser> substance_parser_;
};

} // namespace chem::parsing
