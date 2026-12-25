#include "test_framework.hpp"

#include "chem/balancing/nullspace_balancer.hpp"
#include "chem/parsing/equation_parser.hpp"
#include "chem/parsing/formula_parser.hpp"

#include <memory>

using chem::ErrorCode;
using chem::balancing::NullspaceBalancer;
using chem::domain::BalanceOptions;
using chem::math::Rational;
using chem::parsing::EquationParser;
using chem::parsing::FormulaParser;

namespace {

chem::Expected<chem::domain::BalanceResult> parse_and_balance(
    std::string_view text,
    BalanceOptions options = {}) {
    auto fp = std::make_shared<FormulaParser>();
    EquationParser ep(fp);
    auto eq = ep.parse(text);
    CHEM_EXPECT(eq.has_value());
    NullspaceBalancer balancer;
    return balancer.balance(*eq, options);
}

} // namespace

// 测试基础化合反应与经典复杂氧化还原反应配平。
CHEM_TEST(balancer_simple_and_redox_equations) {
    // 2 H2 + O2 == 2 H2O
    auto r1 = parse_and_balance("H2(g) + O2(g) -- H2O(l)");
    CHEM_EXPECT(r1.has_value());
    CHEM_EXPECT(r1->reactions.size() == 1);
    CHEM_EXPECT(r1->reactions[0].reactants.size() == 2);
    CHEM_EXPECT(r1->reactions[0].reactants[0].coefficient == Rational(2));
    CHEM_EXPECT(r1->reactions[0].reactants[1].coefficient == Rational(1));
    CHEM_EXPECT(r1->reactions[0].products[0].coefficient == Rational(2));

    // 经典氧化还原：2 KMnO4 + 16 HCl == 2 KCl + 2 MnCl2 + 5 Cl2 + 8 H2O
    auto r2 = parse_and_balance("KMnO4 + HCl -- KCl + MnCl2 + Cl2 + H2O");
    CHEM_EXPECT(r2.has_value());
    CHEM_EXPECT(r2->reactions.size() == 1);
    CHEM_EXPECT(r2->reactions[0].reactants[0].coefficient == Rational(2));
    CHEM_EXPECT(r2->reactions[0].reactants[1].coefficient == Rational(16));
    CHEM_EXPECT(r2->reactions[0].products[0].coefficient == Rational(2));
    CHEM_EXPECT(r2->reactions[0].products[1].coefficient == Rational(2));
    CHEM_EXPECT(r2->reactions[0].products[2].coefficient == Rational(5));
    CHEM_EXPECT(r2->reactions[0].products[3].coefficient == Rational(8));
}

// 测试离子与自由电子共同参与的电化学半反应（原子守恒 + 电荷守恒）。
CHEM_TEST(balancer_ionic_and_electron_half_reaction) {
    // MnO4<-> + 8 H<+> + 5 e<-> == Mn<2+> + 4 H2O
    auto res = parse_and_balance("MnO4<-> + H<+> + e<-> -- Mn<2+> + H2O");
    CHEM_EXPECT(res.has_value());
    CHEM_EXPECT(res->reactions.size() == 1);
    const auto& rxn = res->reactions[0];
    CHEM_EXPECT(rxn.reactants[0].coefficient == Rational(1));
    CHEM_EXPECT(rxn.reactants[1].coefficient == Rational(8));
    CHEM_EXPECT(rxn.reactants[2].coefficient == Rational(5));
    CHEM_EXPECT(rxn.products[0].coefficient == Rational(1));
    CHEM_EXPECT(rxn.products[1].coefficient == Rational(4));
}

// 测试用户锁定系数在“整数化模式”与“保留分数模式”下的不同表现。
CHEM_TEST(balancer_fixed_coefficients_and_fractional_mode) {
    // 氯气歧化反应中用户指定 1/3H2O(l)
    auto int_res = parse_and_balance("1/3H2O(l)+Cl2(g)--H<+>(aq)+Cl<->(aq)+HClO(aq)", BalanceOptions{true});
    CHEM_EXPECT(int_res.has_value());
    CHEM_EXPECT(int_res->reactions.size() == 1);
    CHEM_EXPECT(int_res->reactions[0].reactants[0].coefficient == Rational(1));
    CHEM_EXPECT(int_res->reactions[0].reactants[1].coefficient == Rational(1));

    // 关闭整数化时，严格保留用户锁定的 1/3 系数
    auto frac_res = parse_and_balance("1/3H2O(l)+Cl2(g)--H<+>(aq)+Cl<->(aq)+HClO(aq)", BalanceOptions{false});
    CHEM_EXPECT(frac_res.has_value());
    CHEM_EXPECT(frac_res->reactions[0].reactants[0].coefficient == Rational(1, 3));
    CHEM_EXPECT(frac_res->reactions[0].reactants[1].coefficient == Rational(1, 3));
}

// 测试多独立反应（零空间维数 > 1）、未参与惰性物质检测以及无解方程式报错。
CHEM_TEST(balancer_multi_dimensional_nullspace_and_non_participating) {
    // 含 2 组独立基反应：过氧化氢分解 + 高锰酸钾氧化过氧化氢
    auto multi = parse_and_balance("H2O2 + KMnO4 + H2SO4 -- O2 + MnSO4 + K2SO4 + H2O");
    CHEM_EXPECT(multi.has_value());
    CHEM_EXPECT(multi->reactions.size() == 2);

    // 单侧出现惰性气体 He，应被自动识别为未参与物质
    auto with_inert = parse_and_balance("H2 + O2 + He -- H2O");
    CHEM_EXPECT(with_inert.has_value());
    CHEM_EXPECT(with_inert->reactions.size() == 1);
    CHEM_EXPECT(with_inert->non_participating.size() == 1);
    CHEM_EXPECT(with_inert->non_participating[0].display_formula() == "He");

    // 违反元素守恒（碳元素凭空产生），应返回 NoBalancedSolution
    auto impossible = parse_and_balance("H2 + O2 -- CO2");
    CHEM_EXPECT(!impossible.has_value());
    CHEM_EXPECT(impossible.error().code == ErrorCode::NoBalancedSolution);
}
