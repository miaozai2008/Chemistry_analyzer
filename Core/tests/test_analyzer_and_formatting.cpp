#include "test_framework.hpp"

#include "chem/application/reaction_analyzer.hpp"
#include "chem/balancing/nullspace_balancer.hpp"
#include "chem/infrastructure/memory_thermo_repository.hpp"
#include "chem/parsing/equation_parser.hpp"
#include "chem/parsing/formula_parser.hpp"
#include "chem/presentation/html_formatter.hpp"
#include "chem/presentation/text_formatter.hpp"

#include <memory>

using chem::application::ReactionAnalyzer;
using chem::balancing::NullspaceBalancer;
using chem::domain::ReactionCondition;
using chem::domain::ThermodynamicData;
using chem::infrastructure::InMemoryThermodynamicRepository;
using chem::parsing::EquationParser;
using chem::parsing::FormulaParser;
using chem::presentation::HtmlResultFormatter;
using chem::presentation::PlainTextResultFormatter;

// 端到端测试：验证 ReactionAnalyzer 编排结果可无缝交由 HTML 与纯文本两套表现层适配器渲染。
CHEM_TEST(reaction_analyzer_end_to_end_and_swappable_formatters) {
    auto fp = std::make_shared<FormulaParser>();
    auto ep = std::make_shared<EquationParser>(fp);
    auto balancer = std::make_shared<NullspaceBalancer>();
    auto repo = std::make_shared<InMemoryThermodynamicRepository>();
    repo->upsert("H2(g)", ThermodynamicData{0.0, 130.587});
    repo->upsert("O2(g)", ThermodynamicData{0.0, 205.029});
    repo->upsert("H2O(l)", ThermodynamicData{-285.830, 69.915});

    ReactionAnalyzer analyzer(ep, balancer, repo);
    auto cond = ReactionCondition::create(298.15, 101.0);
    CHEM_EXPECT(cond.has_value());

    auto result = analyzer.analyze("H2(g) + O2(g) -- H2O(l)", *cond);
    CHEM_EXPECT(result.has_value());
    CHEM_EXPECT(result->thermodynamics_complete);
    CHEM_EXPECT(result->missing_thermo_substances.empty());

    // 同一份领域结果分别渲染为 HTML（Qt 界面）与纯文本（CLI），业务逻辑零改动。
    HtmlResultFormatter html_fmt;
    const std::string html = html_fmt.format(*result);
    CHEM_EXPECT(html.find("H<sub>2</sub>(g)") != std::string::npos);
    CHEM_EXPECT(html.find("background-color: #3c9eef;") != std::string::npos);
    CHEM_EXPECT(html.find("\xCE\x94H=<u>-571.66</u>kJ/mol") != std::string::npos);
    CHEM_EXPECT(html.find("\xCE\x94G=<u>") != std::string::npos);

    PlainTextResultFormatter text_fmt;
    const std::string text = text_fmt.format(*result);
    CHEM_EXPECT(text.find("2 H2(g) + O2(g) == 2 H2O(l)") != std::string::npos);
    CHEM_EXPECT(text.find("dH = -571.66 kJ/mol") != std::string::npos);
}

// 测试缺失热力学数据时仍正常给出配平结果，并准确列出所有缺失数据的物质。
CHEM_TEST(reaction_analyzer_reports_missing_thermodynamic_substances) {
    auto fp = std::make_shared<FormulaParser>();
    auto ep = std::make_shared<EquationParser>(fp);
    auto balancer = std::make_shared<NullspaceBalancer>();
    auto empty_repo = std::make_shared<InMemoryThermodynamicRepository>();

    ReactionAnalyzer analyzer(ep, balancer, empty_repo);
    auto cond = ReactionCondition::create(298.15, 101.0);
    auto result = analyzer.analyze("Fe + O2 -- Fe2O3", *cond);
    CHEM_EXPECT(result.has_value());
    CHEM_EXPECT(!result->thermodynamics_complete);
    CHEM_EXPECT(result->missing_thermo_substances.size() == 3);

    PlainTextResultFormatter text_fmt;
    const std::string text = text_fmt.format(*result);
    CHEM_EXPECT(text.find("4 Fe + 3 O2 == 2 Fe2O3") != std::string::npos);
    CHEM_EXPECT(text.find("Thermodynamics unavailable") != std::string::npos);
}
