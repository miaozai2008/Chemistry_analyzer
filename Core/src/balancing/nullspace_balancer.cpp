#include "chem/balancing/nullspace_balancer.hpp"

#include "chem/math/linear_solver.hpp"
#include "chem/math/matrix.hpp"
#include "chem/math/rational.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <set>
#include <vector>

namespace chem::balancing {

namespace {

// 符号约定：反应物取 +1，生成物取 -1，于是物质守恒等价于齐次方程 A * x = 0。
[[nodiscard]] math::Rational side_sign(domain::ReactionSide side) noexcept {
    return side == domain::ReactionSide::Reactant ? math::Rational{1} : math::Rational{-1};
}

[[nodiscard]] domain::ReactionSide flip_side(domain::ReactionSide side) noexcept {
    return side == domain::ReactionSide::Reactant
        ? domain::ReactionSide::Product
        : domain::ReactionSide::Reactant;
}

// 将一组有理数系数缩放为最简整数比：
//   设所有非零分子绝对值的最大公约数为 g，所有分母的最小公倍数为 L，
//   每项同乘 (L / g) 后，所有项均变为整数且互质。
void normalize_to_smallest_integers(std::vector<math::Rational>& coeffs) {
    std::int64_t num_gcd = 0;
    std::int64_t den_lcm = 1;

    for (const auto& c : coeffs) {
        if (c.is_zero()) {
            continue;
        }
        const std::int64_t abs_num = c.numerator() < 0 ? -c.numerator() : c.numerator();
        num_gcd = (num_gcd == 0) ? abs_num : std::gcd(num_gcd, abs_num);
        den_lcm = std::lcm(den_lcm, c.denominator());
    }

    if (num_gcd == 0) {
        return;
    }

    const math::Rational scale(den_lcm, num_gcd);
    for (auto& c : coeffs) {
        c *= scale;
    }
}

// 规范化反应方向：确保第一个非零系数为正，使输出结果确定且尽量维持用户输入的左右顺序。
void canonicalize_direction(std::vector<math::Rational>& coeffs) {
    for (const auto& c : coeffs) {
        if (!c.is_zero()) {
            if (c.sign() < 0) {
                for (auto& entry : coeffs) {
                    entry = -entry;
                }
            }
            return;
        }
    }
}

} // namespace

Expected<domain::BalanceResult> NullspaceBalancer::balance(
    const domain::ReactionEquation& equation,
    domain::BalanceOptions options) const {
    if (equation.terms.empty()) {
        return make_error(ErrorCode::InvalidArgument, "Cannot balance an empty equation");
    }

    // 第 1 步：收集所有守恒量（方程中出现的所有元素种类 + 若存在带电粒子则追加 1 行电荷守恒）。
    std::set<domain::ElementSymbol> elements;
    bool has_charge = false;
    for (const auto& term : equation.terms) {
        for (const auto& [elem, _] : term.substance.composition().elements()) {
            elements.insert(elem);
        }
        if (term.substance.charge() != 0) {
            has_charge = true;
        }
    }

    std::vector<domain::ElementSymbol> element_list(elements.begin(), elements.end());
    const std::size_t num_rows = element_list.size() + (has_charge ? 1 : 0);

    // 第 2 步：将物质划分为“待求系数项（free）”与“用户锁定比例项（fixed）”。
    // 数学技巧：所有用户指定了固定系数的物质按固定比例捆绑成“一个合并未知数 t”（矩阵最后一列），
    // 这样它们之间严格保持用户输入比例，同时整体仍作为齐次方程组求解。
    std::vector<std::size_t> free_indices;
    std::vector<std::size_t> fixed_indices;
    for (std::size_t i = 0; i < equation.terms.size(); ++i) {
        if (equation.terms[i].fixed_coefficient.has_value()) {
            fixed_indices.push_back(i);
        } else {
            free_indices.push_back(i);
        }
    }

    const bool has_fixed = !fixed_indices.empty();
    const std::size_t num_cols = free_indices.size() + (has_fixed ? 1 : 0);

    // 第 3 步：组装化学计量守恒矩阵 A（行数 = 守恒量个数，列数 = 独立未知数个数）。
    math::Matrix<math::Rational> matrix(num_rows, num_cols, math::Rational{0});

    for (std::size_t row = 0; row < element_list.size(); ++row) {
        const auto& elem = element_list[row];
        for (std::size_t col = 0; col < free_indices.size(); ++col) {
            const auto& term = equation.terms[free_indices[col]];
            const math::Rational count = term.substance.composition().count_of(elem);
            if (!count.is_zero()) {
                matrix(row, col) = count * side_sign(term.side);
            }
        }
        if (has_fixed) {
            math::Rational combined{0};
            for (const std::size_t idx : fixed_indices) {
                const auto& term = equation.terms[idx];
                combined += (*term.fixed_coefficient) * term.substance.composition().count_of(elem) * side_sign(term.side);
            }
            matrix(row, free_indices.size()) = combined;
        }
    }

    if (has_charge) {
        const std::size_t charge_row = element_list.size();
        for (std::size_t col = 0; col < free_indices.size(); ++col) {
            const auto& term = equation.terms[free_indices[col]];
            if (term.substance.charge() != 0) {
                matrix(charge_row, col) = math::Rational{term.substance.charge()} * side_sign(term.side);
            }
        }
        if (has_fixed) {
            math::Rational combined_charge{0};
            for (const std::size_t idx : fixed_indices) {
                const auto& term = equation.terms[idx];
                combined_charge += (*term.fixed_coefficient) * math::Rational{term.substance.charge()} * side_sign(term.side);
            }
            matrix(charge_row, free_indices.size()) = combined_charge;
        }
    }

    // 第 4 步：调用纯数学层求解右零空间基（A * x = 0）。
    const auto basis = math::compute_nullspace_basis(matrix);
    if (basis.empty()) {
        if (free_indices.empty()) {
            return make_error(ErrorCode::AllCoefficientsFixed, "All coefficients are fixed and equation is not balanced");
        }
        return make_error(ErrorCode::NoBalancedSolution, "No non-trivial balanced solution exists");
    }

    // 若用户锁定了某些物质的系数，但这些合并项在所有基解中的倍数 t 均为 0，
    // 说明用户给定的锁定比例无法满足任何守恒配平。
    if (has_fixed) {
        const bool fixed_participates = std::any_of(basis.begin(), basis.end(), [](const auto& vec) {
            return !vec.back().is_zero();
        });
        if (!fixed_participates) {
            return make_error(ErrorCode::NoBalancedSolution, "Fixed coefficients cannot be satisfied in any balanced solution");
        }
    }

    // 第 5 步：将每个基向量展开回原始全部物质，归一化并按系数正负归类到反应物/生成物侧。
    std::vector<bool> participates(equation.terms.size(), false);
    domain::BalanceResult result;
    result.reactions.reserve(basis.size());

    for (const auto& basis_vec : basis) {
        std::vector<math::Rational> full_coeffs(equation.terms.size(), math::Rational{0});
        for (std::size_t col = 0; col < free_indices.size(); ++col) {
            full_coeffs[free_indices[col]] = basis_vec[col];
        }
        if (has_fixed) {
            const math::Rational fixed_scale = basis_vec.back();
            for (const std::size_t idx : fixed_indices) {
                full_coeffs[idx] = (*equation.terms[idx].fixed_coefficient) * fixed_scale;
            }
        }

        if (options.normalize_to_integers) {
            normalize_to_smallest_integers(full_coeffs);
            canonicalize_direction(full_coeffs);
        } else if (has_fixed && !basis_vec.back().is_zero()) {
            // 保留分数模式：同除以固定块的缩放因子 t，使用户输入的锁定系数（如 1/3）原样保留。
            const math::Rational fixed_scale = basis_vec.back();
            for (auto& c : full_coeffs) {
                c /= fixed_scale;
            }
        } else {
            canonicalize_direction(full_coeffs);
        }

        domain::BalancedReaction reaction;
        for (std::size_t i = 0; i < equation.terms.size(); ++i) {
            if (full_coeffs[i].is_zero()) {
                continue;
            }
            participates[i] = true;

            // 若求解得到的系数为负，说明该物质实际应处于方程式另一侧，自动翻转侧别并取绝对值。
            const domain::ReactionSide effective_side =
                full_coeffs[i].sign() > 0 ? equation.terms[i].side : flip_side(equation.terms[i].side);
            domain::BalancedTerm balanced_term{
                equation.terms[i].substance,
                abs(full_coeffs[i]),
                effective_side,
            };

            if (effective_side == domain::ReactionSide::Reactant) {
                reaction.reactants.push_back(std::move(balanced_term));
            } else {
                reaction.products.push_back(std::move(balanced_term));
            }
        }

        if (!reaction.reactants.empty() || !reaction.products.empty()) {
            result.reactions.push_back(std::move(reaction));
        }
    }

    if (result.reactions.empty()) {
        return make_error(ErrorCode::NoBalancedSolution, "No non-trivial balanced solution exists");
    }

    // 第 6 步：收集在所有基反应中系数均为 0 的物质（例如惰性气体 He）。
    for (std::size_t i = 0; i < equation.terms.size(); ++i) {
        if (!participates[i]) {
            result.non_participating.push_back(equation.terms[i].substance);
        }
    }

    return result;
}

} // namespace chem::balancing
