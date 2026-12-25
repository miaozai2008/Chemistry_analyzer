#include "test_framework.hpp"

#include "chem/parsing/equation_parser.hpp"
#include "chem/parsing/formula_parser.hpp"

#include <memory>

using chem::ErrorCode;
using chem::domain::ElementSymbol;
using chem::domain::ReactionSide;
using chem::math::Rational;
using chem::parsing::EquationParser;
using chem::parsing::FormulaParser;

// 测试嵌套括号、带空格的多词物态以及规范热力学查询键生成。
CHEM_TEST(formula_parser_nested_brackets_and_counts) {
    FormulaParser parser;
    auto term = parser.parse_term("Ca[Mg(CO3)2](s dolomite)", ReactionSide::Reactant);
    CHEM_EXPECT(term.has_value());
    CHEM_EXPECT(!term->fixed_coefficient.has_value());
    CHEM_EXPECT(term->substance.state() == "s dolomite");

    const auto& comp = term->substance.composition();
    CHEM_EXPECT(comp.count_of(*ElementSymbol::create("Ca")) == Rational(1));
    CHEM_EXPECT(comp.count_of(*ElementSymbol::create("Mg")) == Rational(1));
    CHEM_EXPECT(comp.count_of(*ElementSymbol::create("C")) == Rational(2));
    CHEM_EXPECT(comp.count_of(*ElementSymbol::create("O")) == Rational(6));
    CHEM_EXPECT(term->substance.thermodynamic_key() == "Ca[Mg(CO3)2](s dolomite)");
}

// 测试结晶水/加合物（含旧版外层方括号、'·' 与 '•'、小数及分数倍结晶水）。
CHEM_TEST(formula_parser_hydrates_and_fractional_multipliers) {
    FormulaParser parser;

    // 兼容旧版外层 [] + 中点 U+00B7 写法：[KAl(SO4)2·12H2O](s)
    auto alum = parser.parse_substance("[KAl(SO4)2\xC2\xB7""12H2O](s)");
    CHEM_EXPECT(alum.has_value());
    CHEM_EXPECT(alum->is_bracketed_adduct());
    CHEM_EXPECT(alum->composition().count_of(*ElementSymbol::create("K")) == Rational(1));
    CHEM_EXPECT(alum->composition().count_of(*ElementSymbol::create("Al")) == Rational(1));
    CHEM_EXPECT(alum->composition().count_of(*ElementSymbol::create("S")) == Rational(2));
    CHEM_EXPECT(alum->composition().count_of(*ElementSymbol::create("O")) == Rational(20));
    CHEM_EXPECT(alum->composition().count_of(*ElementSymbol::create("H")) == Rational(24));
    // 规范键自动剥离外层 [] 并统一为 datas.txt 所用的圆点 U+2022
    CHEM_EXPECT(alum->thermodynamic_key() == "KAl(SO4)2\xE2\x80\xA2""12H2O(s)");

    // datas.txt 中的半水石膏小数结晶水：CaSO4•0.5H2O(s beta micro)
    auto plaster = parser.parse_substance("CaSO4\xE2\x80\xA2""0.5H2O(s beta micro)");
    CHEM_EXPECT(plaster.has_value());
    CHEM_EXPECT(plaster->composition().count_of(*ElementSymbol::create("H")) == Rational(1));
    CHEM_EXPECT(plaster->composition().count_of(*ElementSymbol::create("O")) == Rational(9, 2));

    // datas.txt 中的分数结晶水：CdSO4•8/3H2O(s)
    auto cd = parser.parse_substance("CdSO4\xE2\x80\xA2""8/3H2O(s)");
    CHEM_EXPECT(cd.has_value());
    CHEM_EXPECT(cd->composition().count_of(*ElementSymbol::create("H")) == Rational(16, 3));
    CHEM_EXPECT(cd->composition().count_of(*ElementSymbol::create("O")) == Rational(20, 3));
}

// 测试自由电子 e<->、离子电荷及前置锁定分数系数。
CHEM_TEST(formula_parser_ions_electrons_and_fixed_coefficients) {
    FormulaParser parser;

    auto electron = parser.parse_term("e<->", ReactionSide::Reactant);
    CHEM_EXPECT(electron.has_value());
    CHEM_EXPECT(electron->substance.is_electron());
    CHEM_EXPECT(electron->substance.charge() == -1);
    CHEM_EXPECT(electron->substance.composition().elements().empty());

    auto ion = parser.parse_term("1/3 SO4<2->(aq)", ReactionSide::Product);
    CHEM_EXPECT(ion.has_value());
    CHEM_EXPECT(ion->fixed_coefficient == Rational(1, 3));
    CHEM_EXPECT(ion->substance.charge() == -2);
    CHEM_EXPECT(ion->substance.thermodynamic_key() == "SO4-2(aq)");
}

// 测试整条方程式拆分（含离子正号 <+> 与箭头 ->）及精准语法错误诊断。
CHEM_TEST(equation_parser_splits_ions_and_reports_errors) {
    auto formula_parser = std::make_shared<FormulaParser>();
    EquationParser parser(formula_parser);

    auto eq = parser.parse("1/3H2O(l)+Cl2(g)--H<+>(aq)+Cl<->(aq)+HClO(aq)");
    CHEM_EXPECT(eq.has_value());
    CHEM_EXPECT(eq->terms.size() == 5);
    CHEM_EXPECT(eq->terms[0].fixed_coefficient == Rational(1, 3));
    CHEM_EXPECT(eq->terms[2].substance.charge() == 1);
    CHEM_EXPECT(eq->terms[3].substance.charge() == -1);

    auto eq_arrow = parser.parse("Fe<2+> -> Fe<3+> + e<->");
    CHEM_EXPECT(eq_arrow.has_value());
    CHEM_EXPECT(eq_arrow->terms.size() == 3);

    auto bad_sep = parser.parse("H2 + O2");
    CHEM_EXPECT(!bad_sep.has_value());
    CHEM_EXPECT(bad_sep.error().code == ErrorCode::InvalidSyntax);

    auto bad_bracket = parser.parse("Ca(OH2 -- CaO + H2O");
    CHEM_EXPECT(!bad_bracket.has_value());
    CHEM_EXPECT(bad_bracket.error().code == ErrorCode::UnmatchedBracket);

    auto bad_zero = parser.parse("0H2O -- H2 + O2");
    CHEM_EXPECT(!bad_zero.has_value());
    CHEM_EXPECT(bad_zero.error().code == ErrorCode::InvalidNumber);
}
