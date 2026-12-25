#pragma once

#include "chem/common/expected.hpp"
#include "chem/domain/equation.hpp"
#include "chem/ports/equation_balancer.hpp"
#include "chem/ports/equation_parser.hpp"
#include "chem/ports/thermo_repository.hpp"

#include <memory>
#include <string_view>

namespace chem::application {

// ============================================================================
// ReactionAnalyzer：应用层用例编排器（Application Service / Use Case）
// ----------------------------------------------------------------------------
// 架构要点：
// 1. 构造函数依赖注入（Constructor Dependency Injection）：
//    所需协作组件全部通过构造函数以 `std::shared_ptr<const Port>` 形式注入，
//    类内部绝不 `new` 具体实现（例如不直接实例化 FormulaParser 或 FileThermodynamicRepository）。
// 2. 只依赖抽象接口（ports）：
//    因此它既能在生产环境驱动真实文件与解析器，也能在测试中任意替换 Mock 实现。
// 3. 职责单一且清晰：
//    只负责串联“解析 -> 配平 -> 热力学评估”三条业务流水线，不涉及任何命令行、Qt 或 HTML。
// ============================================================================
class ReactionAnalyzer {
public:
    ReactionAnalyzer(
        std::shared_ptr<const ports::IEquationParser> parser,
        std::shared_ptr<const ports::IEquationBalancer> balancer,
        std::shared_ptr<const ports::IThermodynamicRepository> thermo_repository);

    [[nodiscard]] Expected<domain::AnalysisResult> analyze(
        std::string_view equation_text,
        const domain::ReactionCondition& condition,
        domain::BalanceOptions options = {}) const;

private:
    // 使用 `const` 修饰被指向接口，表达“协作组件是只读无状态/线程安全的服务”。
    std::shared_ptr<const ports::IEquationParser> parser_;
    std::shared_ptr<const ports::IEquationBalancer> balancer_;
    std::shared_ptr<const ports::IThermodynamicRepository> thermo_repository_;
};

} // namespace chem::application
