#pragma once

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <initializer_list>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace chem::math {

// ============================================================================
// FieldElement 概念（C++20 Concept）
// ----------------------------------------------------------------------------
// 用数学上的“域（Field）”性质约束矩阵元素类型：支持加减乘除、取负以及零元/单位元。
// 这样 Matrix 与线性求解算法既可用于精确有理数 Rational，也可复用于 double 等类型，
// 并且在类型不满足要求时在编译期给出清晰诊断信息。
// ============================================================================
template <typename T>
concept FieldElement = std::regular<T> && requires(T a, T b) {
    { a + b } -> std::convertible_to<T>;
    { a - b } -> std::convertible_to<T>;
    { a * b } -> std::convertible_to<T>;
    { a / b } -> std::convertible_to<T>;
    { -a } -> std::convertible_to<T>;
    { T{0} } -> std::convertible_to<T>;
    { T{1} } -> std::convertible_to<T>;
};

// ============================================================================
// Matrix<T>：纯通用二维矩阵容器（数据与算法解耦）
// ----------------------------------------------------------------------------
// 架构对比：
// 1. 单一职责：只负责二维数据的存储与基础索引/行交换/转置操作，不包含任何
//    高斯消元或化学配平逻辑（这些算法放在独立的 linear_solver.hpp 中）。
// 2. 内存布局：采用一维连续数组（行主序 Row-Major）替代原来的 vector<vector<T>>，
//    避免二次指针解引用与堆内存碎片，提升 CPU 缓存局部性。
// 3. 零拷贝视图：通过 C++20 `std::span` 暴露单行数据视图，既安全又无拷贝开销。
// ============================================================================
template <FieldElement T>
class Matrix {
public:
    using value_type = T;

    Matrix() = default;

    Matrix(std::size_t rows, std::size_t cols, const T& initial = T{0})
        : rows_(rows), cols_(cols), data_(rows * cols, initial) {}

    // 支持嵌套花括号初始化：Matrix<Rational>{{1, 2}, {3, 4}}，方便测试与构造小矩阵。
    Matrix(std::initializer_list<std::initializer_list<T>> init) {
        rows_ = init.size();
        if (rows_ == 0) {
            return;
        }
        cols_ = init.begin()->size();
        data_.reserve(rows_ * cols_);
        for (const auto& row : init) {
            if (row.size() != cols_) {
                throw std::invalid_argument("Matrix rows must all have the same length");
            }
            data_.insert(data_.end(), row.begin(), row.end());
        }
    }

    [[nodiscard]] std::size_t rows() const noexcept { return rows_; }
    [[nodiscard]] std::size_t cols() const noexcept { return cols_; }
    [[nodiscard]] bool empty() const noexcept { return rows_ == 0 || cols_ == 0; }

    // 惯用 C++ 矩阵下标运算符：operator()(row, col) 比 matrix[r][c] 更容易在单维数组中高效实现。
    [[nodiscard]] T& operator()(std::size_t row, std::size_t col) noexcept {
        return data_[row * cols_ + col];
    }

    [[nodiscard]] const T& operator()(std::size_t row, std::size_t col) const noexcept {
        return data_[row * cols_ + col];
    }

    // 带越界检查的安全访问器。
    [[nodiscard]] T& at(std::size_t row, std::size_t col) {
        if (row >= rows_ || col >= cols_) {
            throw std::out_of_range("Matrix index out of range");
        }
        return (*this)(row, col);
    }

    [[nodiscard]] const T& at(std::size_t row, std::size_t col) const {
        if (row >= rows_ || col >= cols_) {
            throw std::out_of_range("Matrix index out of range");
        }
        return (*this)(row, col);
    }

    // 返回第 r 行的非拥有连续视图（std::span），不分配内存、不拷贝元素。
    [[nodiscard]] std::span<T> row(std::size_t r) {
        if (r >= rows_) {
            throw std::out_of_range("Matrix row index out of range");
        }
        return std::span<T>(data_.data() + r * cols_, cols_);
    }

    [[nodiscard]] std::span<const T> row(std::size_t r) const {
        if (r >= rows_) {
            throw std::out_of_range("Matrix row index out of range");
        }
        return std::span<const T>(data_.data() + r * cols_, cols_);
    }

    // 初等行变换：交换两行数据。
    void swap_rows(std::size_t r1, std::size_t r2) {
        if (r1 >= rows_ || r2 >= rows_) {
            throw std::out_of_range("Matrix swap_rows index out of range");
        }
        if (r1 == r2) {
            return;
        }
        auto span1 = row(r1);
        auto span2 = row(r2);
        std::swap_ranges(span1.begin(), span1.end(), span2.begin());
    }

    [[nodiscard]] Matrix transpose() const {
        Matrix result(cols_, rows_);
        for (std::size_t r = 0; r < rows_; ++r) {
            for (std::size_t c = 0; c < cols_; ++c) {
                result(c, r) = (*this)(r, c);
            }
        }
        return result;
    }

    [[nodiscard]] bool operator==(const Matrix&) const = default;

private:
    std::size_t rows_{0};
    std::size_t cols_{0};
    std::vector<T> data_;
};

} // namespace chem::math
