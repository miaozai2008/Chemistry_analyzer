#include "test_framework.hpp"

#include "chem/math/linear_solver.hpp"
#include "chem/math/matrix.hpp"
#include "chem/math/rational.hpp"

#include <stdexcept>

using chem::math::Matrix;
using chem::math::Rational;

// 测试有理数编译期 constexpr 求值、自动约分与符号归一化。
CHEM_TEST(rational_constexpr_and_normalization) {
    constexpr Rational a(6, -8);
    static_assert(a.numerator() == -3 && a.denominator() == 4);
    constexpr Rational b(0, 42);
    static_assert(b.numerator() == 0 && b.denominator() == 1);
    constexpr Rational sum = Rational(1, 6) + Rational(1, 3);
    static_assert(sum == Rational(1, 2));
    constexpr Rational prod = Rational(2, 3) * Rational(9, 4);
    static_assert(prod == Rational(3, 2));
    constexpr Rational quot = Rational(3, 4) / Rational(9, 8);
    static_assert(quot == Rational(2, 3));

    CHEM_EXPECT(a.to_string() == "-3/4");
    CHEM_EXPECT(Rational(5, 1).to_string() == "5");
    CHEM_EXPECT(abs(a) == Rational(3, 4));
}

// 测试连分数无溢出精确比较与分母为零时的异常保护。
CHEM_TEST(rational_ordering_and_zero_division) {
    CHEM_EXPECT(Rational(-3, 2) < Rational(-1, 2));
    CHEM_EXPECT(Rational(-1, 2) < Rational(0));
    CHEM_EXPECT(Rational(1, 3) < Rational(1, 2));
    CHEM_EXPECT(Rational(999999999LL, 1000000000LL) < Rational(1, 1));

    bool threw = false;
    try {
        (void)Rational(1, 0);
    } catch (const std::domain_error&) {
        threw = true;
    }
    CHEM_EXPECT(threw);
}

// 测试基础 RREF 与零空间求解（对应 H2 + O2 -> H2O 的守恒矩阵）。
CHEM_TEST(linear_solver_rref_and_nullspace) {
    // H 原子守恒：2*c0 + 0*c1 - 2*c2 = 0
    // O 原子守恒：0*c0 + 2*c1 - 1*c2 = 0
    Matrix<Rational> mat{
        {Rational(2), Rational(0), Rational(-2)},
        {Rational(0), Rational(2), Rational(-1)},
    };

    const auto basis = chem::math::compute_nullspace_basis(mat);
    CHEM_EXPECT(basis.size() == 1);
    // 自由变量 c2 = 1 => 解得 c0 = 1, c1 = 1/2
    CHEM_EXPECT(basis[0][0] == Rational(1));
    CHEM_EXPECT(basis[0][1] == Rational(1, 2));
    CHEM_EXPECT(basis[0][2] == Rational(1));
}

// 测试含全零列与多维零空间时的通用性与正交验证（回归原版 matrix.h 主元推进与重排缺陷）。
CHEM_TEST(linear_solver_handles_zero_columns_and_multi_dim_nullspace) {
    // 2x4 矩阵，包含全零列（第 1 列）及 2 个自由变量。
    Matrix<Rational> mat{
        {Rational(1), Rational(0), Rational(2), Rational(0)},
        {Rational(0), Rational(0), Rational(0), Rational(3)},
    };

    const auto basis = chem::math::compute_nullspace_basis(mat);
    CHEM_EXPECT(basis.size() == 2);

    // 验证所有基向量 v 均严格满足 mat * v == 0。
    for (const auto& v : basis) {
        for (std::size_t r = 0; r < mat.rows(); ++r) {
            Rational dot(0);
            for (std::size_t c = 0; c < mat.cols(); ++c) {
                dot += mat(r, c) * v[c];
            }
            CHEM_EXPECT(dot.is_zero());
        }
    }
}
