#include "chem/application/reaction_analyzer.hpp"

#include "chem/domain/thermodynamic_calculator.hpp"

#include <stdexcept>
#include <unordered_set>

namespace chem::application {

ReactionAnalyzer::ReactionAnalyzer(
    std::shared_ptr<const ports::IEquationParser> parser,
    std::shared_ptr<const ports::IEquationBalancer> balancer,
    std::shared_ptr<const ports::IThermodynamicRepository> thermo_repository)
    : parser_(std::move(parser))
    , balancer_(std::move(balancer))
    , thermo_repository_(std::move(thermo_repository)) {
    // 在入口处校验注入依赖非空，确保对象一旦构造完成即处于有效状态。
    if (!parser_ || !balancer_ || !thermo_repository_) {
        throw std::invalid_argument("ReactionAnalyzer requires non-null parser, balancer, and repository");
    }
}

Expected<domain::AnalysisResult> ReactionAnalyzer::analyze(
    std::string_view equation_text,
    const domain::ReactionCondition& condition,
    domain::BalanceOptions options) const {
    // 阶段 1：词法/语法解析（通过抽象接口 IEquationParser）
    auto parsed = parser_->parse(equation_text);
    if (!parsed) {
        return Unexpected<Error>{parsed.error()};
    }

    // 阶段 2：化学计量配平（通过抽象接口 IEquationBalancer）
    auto balanced = balancer_->balance(*parsed, options);
    if (!balanced) {
        return Unexpected<Error>{balanced.error()};
    }

    // 阶段 3：逐条评估独立基反应的热力学性质（通过领域服务 + 抽象仓储 IThermodynamicRepository）
    domain::AnalysisResult result;
    result.condition = condition;
    result.reactions = std::move(balanced->reactions);
    result.non_participating = std::move(balanced->non_participating);

    std::unordered_set<std::string> seen_missing;
    bool all_complete = !result.reactions.empty();

    for (auto& reaction : result.reactions) {
        auto eval = domain::ThermodynamicCalculator::evaluate(reaction, condition, *thermo_repository_);
        if (eval.result.has_value()) {
            reaction.thermodynamics = *eval.result;
        } else {
            all_complete = false;
            for (auto& missing : eval.missing_substances) {
                if (seen_missing.insert(missing).second) {
                    result.missing_thermo_substances.push_back(std::move(missing));
                }
            }
        }
    }

    result.thermodynamics_complete = all_complete;
    return result;
}

} // namespace chem::application
