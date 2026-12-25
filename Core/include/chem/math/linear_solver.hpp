#pragma once

#include "chem/math/matrix.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace chem::math {

// ============================================================================
// 线性代数求解算法（自由函数，与 Matrix 数据结构解耦）
// ----------------------------------------------------------------------------
// 架构要点：
// 将算法实现为独立于容器的纯函数（Non-Member Non-Friend Functions），
// 遵循 Scott Meyers 提倡的“用非成员函数增强封装性”原则：
// 1. 算法只通过 Matrix 的公开接口操作数据，不破坏输入矩阵（按值传参或 const 引用）；
// 2. 彻底消除原版 `matrix.h` 在类内部做破坏性就地修改且耦合具体业务类型的缺陷。
// ============================================================================

template <FieldElement T>
struct RrefResult {
    Matrix<T> rref;                        // 简化行阶梯形矩阵（Reduced Row Echelon Form）
    std::vector<std::size_t> pivot_columns; // 各主元所在列号（严格递增）
};

// 高斯-若尔当消元法（Gauss-Jordan Elimination）：
// 将矩阵化为简化行阶梯形（RREF）：
//   - 每个非零行的首个非零元（主元）为 1；
//   - 主元所在列的其余所有元素（主元上方和下方）均为 0；
//   - 全零行位于矩阵底部。
// 关键修正：独立维护 `pivot_row` 与当前扫描列 `col`，即使遇到全零列也能正确推进。
template <FieldElement T>
[[nodiscard]] RrefResult<T> compute_rref(Matrix<T> matrix) {
    const std::size_t rows = matrix.rows();
    const std::size_t cols = matrix.cols();
    std::vector<std::size_t> pivot_columns;
    pivot_columns.reserve(std::min(rows, cols));

    const T zero{0};
    const T one{1};
    std::size_t pivot_row = 0;

    for (std::size_t col = 0; col < cols && pivot_row < rows; ++col) {
        // 1. 在当前列 [pivot_row, rows) 范围内寻找第一个非零元素作为主元。
        std::size_t candidate = pivot_row;
        while (candidate < rows && matrix(candidate, col) == zero) {
            ++candidate;
        }
        if (candidate == rows) {
            // 整列下方全为 0，说明该列是自由列（Free Column），跳过继续检查下一列。
            continue;
        }

        // 2. 将主元行交换到 pivot_row 位置。
        if (candidate != pivot_row) {
            matrix.swap_rows(pivot_row, candidate);
        }

        // 3. 将主元归一化为 1（主元左侧全为 0，因此只需从 col 开始遍历）。
        const T pivot_value = matrix(pivot_row, col);
        if (pivot_value != one) {
            for (std::size_t c = col; c < cols; ++c) {
                matrix(pivot_row, c) = matrix(pivot_row, c) / pivot_value;
            }
        }

        // 4. 消去该列除 pivot_row 外的所有非零元素（向上和向下同时消元）。
        for (std::size_t r = 0; r < rows; ++r) {
            if (r == pivot_row) {
                continue;
            }
            const T factor = matrix(r, col);
            if (factor == zero) {
                continue;
            }
            for (std::size_t c = col; c < cols; ++c) {
                matrix(r, c) = matrix(r, c) - factor * matrix(pivot_row, c);
            }
        }

        pivot_columns.push_back(col);
        ++pivot_row;
    }

    return RrefResult<T>{std::move(matrix), std::move(pivot_columns)};
}

// 求解齐次线性方程组 A * x = 0 的右零空间（Nullspace / Kernel）的一组基。
// 数学原理：
//   设 R = RREF(A)，主元列集合为 P，其余列为自由列 F。
//   对每个自由列 f ∈ F，令自由变量 x_f = 1、其余自由变量为 0；
//   由 R * x = 0 的第 r 行方程：1 * x_{P[r]} + R(r, f) * 1 = 0，
//   直接解得每个主元变量 x_{P[r]} = -R(r, f)。
//   这样构造出的 |F| 个向量天然线性无关，且无需任何易错的“行重排”操作。
template <FieldElement T>
[[nodiscard]] std::vector<std::vector<T>> compute_nullspace_basis(const Matrix<T>& matrix) {
    const std::size_t cols = matrix.cols();
    if (cols == 0) {
        return {};
    }

    const auto [rref, pivot_columns] = compute_rref(matrix);

    // 标记哪些列是主元列，其余列即为自由列。
    std::vector<bool> is_pivot(cols, false);
    for (const std::size_t col : pivot_columns) {
        is_pivot[col] = true;
    }

    std::vector<std::size_t> free_columns;
    free_columns.reserve(cols - pivot_columns.size());
    for (std::size_t col = 0; col < cols; ++col) {
        if (!is_pivot[col]) {
            free_columns.push_back(col);
        }
    }

    std::vector<std::vector<T>> basis;
    basis.reserve(free_columns.size());

    const T zero{0};
    const T one{1};

    // 每个自由列对应零空间中的一个独立基向量（在化学中即对应一个独立反应）。
    for (const std::size_t free_col : free_columns) {
        std::vector<T> vec(cols, zero);
        vec[free_col] = one;
        for (std::size_t pivot_row = 0; pivot_row < pivot_columns.size(); ++pivot_row) {
            const std::size_t pivot_col = pivot_columns[pivot_row];
            const T coeff = rref(pivot_row, free_col);
            if (coeff != zero) {
                vec[pivot_col] = -coeff;
            }
        }
        basis.push_back(std::move(vec));
    }

    return basis;
}

} // namespace chem::math
