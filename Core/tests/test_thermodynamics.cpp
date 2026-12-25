#include "test_framework.hpp"

#include "chem/balancing/nullspace_balancer.hpp"
#include "chem/domain/thermodynamic_calculator.hpp"
#include "chem/infrastructure/file_thermo_repository.hpp"
#include "chem/infrastructure/memory_thermo_repository.hpp"
#include "chem/parsing/equation_parser.hpp"
#include "chem/parsing/formula_parser.hpp"

#include <memory>

using chem::balancing::NullspaceBalancer;
using chem::domain::ReactionCondition;
using chem::domain::ThermodynamicCalculator;
using chem::domain::ThermodynamicData;
using chem::infrastructure::FileThermodynamicRepository;
using chem::infrastructure::InMemoryThermodynamicRepository;
using chem::parsing::EquationParser;
using chem::parsing::FormulaParser;

// 演示依赖倒置带来的可测试性：注入内存仓储即可在不接触磁盘文件的情况下精确测试热力学公式。
CHEM_TEST(thermodynamics_with_in_memory_mock_repository) {
    InMemoryThermodynamicRepository repo;
    repo.upsert("H2(g)", ThermodynamicData{0.0, 130.587});
    repo.upsert("O2(g)", ThermodynamicData{0.0, 205.029});
    repo.upsert("H2O(l)", ThermodynamicData{-285.830, 69.915});

    auto fp = std::make_shared<FormulaParser>();
    EquationParser ep(fp);
    NullspaceBalancer balancer;

    auto eq = ep.parse("H2(g) + O2(g) -- H2O(l)");
    CHEM_EXPECT(eq.has_value());
    auto bal = balancer.balance(*eq);
    CHEM_EXPECT(bal.has_value());

    // 2 H2(g) + O2(g) == 2 H2O(l)
    // ΔH = 2 * (-285.830) = -571.660 kJ/mol
    // ΔS = 2 * 69.915 - (2 * 130.587 + 205.029) = -326.373 J/(mol·K)
    // ΔG = ΔH - T * ΔS / 1000
    auto stp = ReactionCondition::create(298.15, 101.0);
    CHEM_EXPECT(stp.has_value());
    auto eval = ThermodynamicCalculator::evaluate(bal->reactions[0], *stp, repo);
    CHEM_EXPECT(eval.result.has_value());
    CHEM_EXPECT_NEAR(eval.result->delta_h_kj, -571.660, 1e-3);
    CHEM_EXPECT(eval.result->delta_s_j_per_k.has_value());
    CHEM_EXPECT_NEAR(*eval.result->delta_s_j_per_k, -326.373, 1e-3);
    CHEM_EXPECT(eval.result->delta_g_kj.has_value());
    CHEM_EXPECT_NEAR(*eval.result->delta_g_kj, -571.660 - (-326.373 * 298.15 / 1000.0), 1e-3);

    // 非标准压强下应省略 ΔS 与 ΔG（仅保留 ΔH）
    auto high_p = ReactionCondition::create(298.15, 200.0);
    CHEM_EXPECT(high_p.has_value());
    auto eval_hp = ThermodynamicCalculator::evaluate(bal->reactions[0], *high_p, repo);
    CHEM_EXPECT(eval_hp.result.has_value());
    CHEM_EXPECT(!eval_hp.result->delta_s_j_per_k.has_value());
    CHEM_EXPECT(!eval_hp.result->delta_g_kj.has_value());
}

// 集成测试：验证真实 datas.txt 的全部 1,164 条记录加载、BOM 剥离、多词物态与点号归一化查表。
CHEM_TEST(file_repository_loads_real_datas_txt) {
#ifdef CHEM_TEST_DATA_PATH
    auto loaded = FileThermodynamicRepository::load_from_file(CHEM_TEST_DATA_PATH);
    CHEM_EXPECT(loaded.has_value());
    CHEM_EXPECT(loaded->size() == 1164);

    // 首条记录验证：确认文件头 UTF-8 BOM 已被正确剥离
    auto first = loaded->find_by_key("(NH4)2O(l)");
    CHEM_EXPECT(first.has_value());
    CHEM_EXPECT_NEAR(first->enthalpy_kj_per_mol, -430.70096, 1e-4);

    // 多词晶型物态查询
    auto graphite = loaded->find_by_key("C(s graphite)");
    CHEM_EXPECT(graphite.has_value());
    CHEM_EXPECT_NEAR(graphite->enthalpy_kj_per_mol, 0.0, 1e-6);

    // 使用中点 U+00B7 查询应自动命中 datas.txt 中的圆点 U+2022 记录
    auto alum = loaded->find_by_key("KAl(SO4)2\xC2\xB7""12H2O(s)");
    CHEM_EXPECT(alum.has_value());
    CHEM_EXPECT_NEAR(alum->enthalpy_kj_per_mol, -6057.34416, 1e-4);
#endif
}
