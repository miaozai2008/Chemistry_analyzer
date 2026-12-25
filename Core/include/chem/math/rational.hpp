#pragma once

#include <compare>
#include <concepts>
#include <cstdint>
#include <limits>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <string>

namespace chem::math {

// ============================================================================
// BasicRational<Int>：精确有理数（分数）值类型
// ----------------------------------------------------------------------------
// 设计要点：
// 1. 为什么化学配平必须用精确有理数而不是 double？
//    高斯消元过程中浮点数会累积舍入误差，导致“是否为 0”的主元判定失真，
//    而分数运算能保证线性方程组零空间求解 100% 精确。
// 2. 类不变量（Class Invariant）：
//    - denominator_ 恒大于 0（符号永远归一化到 numerator_ 上）；
//    - gcd(|numerator_|, denominator_) == 1（始终保持最简分数）；
//    - 当 numerator_ == 0 时，denominator_ 恒为 1。
//    所有构造函数与运算结果都维护上述不变量，因此比较相等直接用 `= default` 即可。
// 3. C++20 特性：
//    - 使用 `std::signed_integral` 概念（Concept）约束模板参数；
//    - 全量支持 `constexpr`，允许编译期常量计算与 `static_assert` 校验；
//    - 使用三路比较运算符 `<=>` 一次性提供 <, <=, >, >=。
// 4. 溢出防护：
//    - 相比原版 32 位 int，默认使用 std::int64_t；
//    - 乘/除前先交叉约分，加/减前先除以分母最大公约数，大幅压低中间结果数量级；
//    - 算术运算内置溢出检测，避免未定义行为（Signed Integer Overflow UB）。
// ============================================================================
template <std::signed_integral Int = std::int64_t>
class BasicRational {
public:
    using value_type = Int;

    constexpr BasicRational() noexcept = default;

    // 允许从整数隐式构造（如 Rational{1}、matrix(r, c) = 0），便于代数表达式书写。
    constexpr BasicRational(Int numerator) noexcept : numerator_(numerator), denominator_(1) {}

    constexpr BasicRational(Int numerator, Int denominator) : numerator_(numerator), denominator_(denominator) {
        normalize();
    }

    // 只读访问器替代原版 MSVC 专属的非标准扩展 `__readonly`，保持完全跨平台。
    [[nodiscard]] constexpr Int numerator() const noexcept { return numerator_; }
    [[nodiscard]] constexpr Int denominator() const noexcept { return denominator_; }
    [[nodiscard]] constexpr bool is_zero() const noexcept { return numerator_ == 0; }
    [[nodiscard]] constexpr bool is_integer() const noexcept { return denominator_ == 1; }
    [[nodiscard]] constexpr int sign() const noexcept {
        return (numerator_ > 0) - (numerator_ < 0);
    }

    [[nodiscard]] constexpr double to_double() const noexcept {
        return static_cast<double>(numerator_) / static_cast<double>(denominator_);
    }

    [[nodiscard]] std::string to_string() const {
        if (denominator_ == 1) {
            return std::to_string(numerator_);
        }
        return std::to_string(numerator_) + "/" + std::to_string(denominator_);
    }

    [[nodiscard]] constexpr BasicRational operator+() const noexcept { return *this; }

    [[nodiscard]] constexpr BasicRational operator-() const {
        if (numerator_ == std::numeric_limits<Int>::min()) {
            throw std::overflow_error("Rational negation overflow");
        }
        BasicRational result;
        result.numerator_ = -numerator_;
        result.denominator_ = denominator_;
        return result;
    }

    [[nodiscard]] constexpr BasicRational operator+(const BasicRational& rhs) const {
        // 先提取分母公因子 g，将 a/b + c/d 化为 (a*(d/g) + c*(b/g)) / ((b/g)*d)，防止过早溢出。
        const Int g = std::gcd(denominator_, rhs.denominator_);
        const Int lhs_scale = rhs.denominator_ / g;
        const Int rhs_scale = denominator_ / g;
        const Int num = checked_add(checked_mul(numerator_, lhs_scale), checked_mul(rhs.numerator_, rhs_scale));
        const Int den = checked_mul(denominator_ / g, rhs.denominator_);
        return BasicRational(num, den);
    }

    [[nodiscard]] constexpr BasicRational operator-(const BasicRational& rhs) const {
        const Int g = std::gcd(denominator_, rhs.denominator_);
        const Int lhs_scale = rhs.denominator_ / g;
        const Int rhs_scale = denominator_ / g;
        const Int num = checked_sub(checked_mul(numerator_, lhs_scale), checked_mul(rhs.numerator_, rhs_scale));
        const Int den = checked_mul(denominator_ / g, rhs.denominator_);
        return BasicRational(num, den);
    }

    [[nodiscard]] constexpr BasicRational operator*(const BasicRational& rhs) const {
        if (numerator_ == 0 || rhs.numerator_ == 0) {
            return BasicRational(0);
        }
        // 交叉约分：在高斯消元中可显著抑制分子分母膨胀。
        const Int g1 = std::gcd(abs_checked(numerator_), rhs.denominator_);
        const Int g2 = std::gcd(abs_checked(rhs.numerator_), denominator_);
        const Int num = checked_mul(numerator_ / g1, rhs.numerator_ / g2);
        const Int den = checked_mul(denominator_ / g2, rhs.denominator_ / g1);
        return BasicRational(num, den);
    }

    [[nodiscard]] constexpr BasicRational operator/(const BasicRational& rhs) const {
        if (rhs.numerator_ == 0) {
            throw std::domain_error("Rational division by zero");
        }
        if (numerator_ == 0) {
            return BasicRational(0);
        }
        // (n1/d1) / (n2/d2) = (n1/n2) * (d2/d1)，同样先交叉约分。
        const Int g1 = std::gcd(abs_checked(numerator_), abs_checked(rhs.numerator_));
        const Int g2 = std::gcd(denominator_, rhs.denominator_);
        const Int num = checked_mul(numerator_ / g1, rhs.denominator_ / g2);
        const Int den = checked_mul(denominator_ / g2, rhs.numerator_ / g1);
        return BasicRational(num, den);
    }

    constexpr BasicRational& operator+=(const BasicRational& rhs) {
        *this = *this + rhs;
        return *this;
    }

    constexpr BasicRational& operator-=(const BasicRational& rhs) {
        *this = *this - rhs;
        return *this;
    }

    constexpr BasicRational& operator*=(const BasicRational& rhs) {
        *this = *this * rhs;
        return *this;
    }

    constexpr BasicRational& operator/=(const BasicRational& rhs) {
        *this = *this / rhs;
        return *this;
    }

    // 由于对象始终保持最简规范化形式，按成员比较即可精确判定数值相等。
    [[nodiscard]] constexpr bool operator==(const BasicRational& rhs) const noexcept = default;

    // 无溢出精确比较：相比直接交叉相乘 (n1*d2 <=> n2*d1)，永远不会因 int64 乘积溢出而出错。
    [[nodiscard]] constexpr std::strong_ordering operator<=>(const BasicRational& rhs) const noexcept {
        const int lhs_sign = sign();
        const int rhs_sign = rhs.sign();
        if (lhs_sign != rhs_sign) {
            return lhs_sign <=> rhs_sign;
        }
        if (lhs_sign == 0) {
            return std::strong_ordering::equal;
        }
        if (lhs_sign > 0) {
            return compare_positive(numerator_, denominator_, rhs.numerator_, rhs.denominator_);
        }
        // 两者均为负时：-a/b <=> -c/d 等价于 c/d <=> a/b。
        return compare_positive(-rhs.numerator_, rhs.denominator_, -numerator_, denominator_);
    }

    // 隐藏友元（Hidden Friend）：支持 ADL（参数依赖查找），例如直接写 abs(r)。
    [[nodiscard]] friend constexpr BasicRational abs(const BasicRational& value) {
        return value.numerator_ < 0 ? -value : value;
    }

    friend std::ostream& operator<<(std::ostream& os, const BasicRational& value) {
        return os << value.to_string();
    }

private:
    static constexpr Int abs_checked(Int x) {
        if (x == std::numeric_limits<Int>::min()) {
            throw std::overflow_error("Rational absolute value overflow");
        }
        return x < 0 ? -x : x;
    }

    static constexpr Int checked_add(Int a, Int b) {
        if ((b > 0 && a > std::numeric_limits<Int>::max() - b) ||
            (b < 0 && a < std::numeric_limits<Int>::min() - b)) {
            throw std::overflow_error("Rational addition overflow");
        }
        return a + b;
    }

    static constexpr Int checked_sub(Int a, Int b) {
        if ((b < 0 && a > std::numeric_limits<Int>::max() + b) ||
            (b > 0 && a < std::numeric_limits<Int>::min() + b)) {
            throw std::overflow_error("Rational subtraction overflow");
        }
        return a - b;
    }

    static constexpr Int checked_mul(Int a, Int b) {
        if (a == 0 || b == 0) {
            return 0;
        }
        if (a == -1 && b == std::numeric_limits<Int>::min()) {
            throw std::overflow_error("Rational multiplication overflow");
        }
        if (b == -1 && a == std::numeric_limits<Int>::min()) {
            throw std::overflow_error("Rational multiplication overflow");
        }
        const Int max_val = std::numeric_limits<Int>::max();
        const Int min_val = std::numeric_limits<Int>::min();
        if (a > 0) {
            if (b > 0 && a > max_val / b) throw std::overflow_error("Rational multiplication overflow");
            if (b < 0 && b < min_val / a) throw std::overflow_error("Rational multiplication overflow");
        } else {
            if (b > 0 && a < min_val / b) throw std::overflow_error("Rational multiplication overflow");
            if (b < 0 && a < max_val / b) throw std::overflow_error("Rational multiplication overflow");
        }
        return a * b;
    }

    // 利用连分数展开（欧几里得除法）精确比较两个正分数 n1/d1 与 n2/d2：
    // 先比整数商 q1 与 q2；若相等，则取余数倒数继续比（每次取倒数比较方向翻转一次）。
    // 全程仅做除法和取模，无需宽整数（如 __int128），可在 MSVC constexpr 下安全运行。
    static constexpr std::strong_ordering compare_positive(Int n1, Int d1, Int n2, Int d2) noexcept {
        bool flipped = false;
        while (true) {
            const Int q1 = n1 / d1;
            const Int q2 = n2 / d2;
            if (q1 != q2) {
                return flipped ? (q2 <=> q1) : (q1 <=> q2);
            }
            const Int r1 = n1 % d1;
            const Int r2 = n2 % d2;
            if (r1 == 0 && r2 == 0) {
                return std::strong_ordering::equal;
            }
            if (r1 == 0) {
                return flipped ? std::strong_ordering::greater : std::strong_ordering::less;
            }
            if (r2 == 0) {
                return flipped ? std::strong_ordering::less : std::strong_ordering::greater;
            }
            n1 = d1;
            d1 = r1;
            n2 = d2;
            d2 = r2;
            flipped = !flipped;
        }
    }

    // 维护有理数规范化不变量：分母非零且为正、约去最大公约数。
    constexpr void normalize() {
        if (denominator_ == 0) {
            throw std::domain_error("Rational denominator cannot be zero");
        }
        if (numerator_ == 0) {
            denominator_ = 1;
            return;
        }
        if (denominator_ < 0) {
            if (numerator_ == std::numeric_limits<Int>::min() ||
                denominator_ == std::numeric_limits<Int>::min()) {
                throw std::overflow_error("Rational normalization overflow");
            }
            numerator_ = -numerator_;
            denominator_ = -denominator_;
        }
        const Int divisor = std::gcd(abs_checked(numerator_), denominator_);
        numerator_ /= divisor;
        denominator_ /= divisor;
    }

    Int numerator_{0};
    Int denominator_{1};
};

using Rational = BasicRational<std::int64_t>;

} // namespace chem::math
