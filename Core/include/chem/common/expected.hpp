#pragma once

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

namespace chem {

// ============================================================================
// 错误码与结构化错误信息
// ----------------------------------------------------------------------------
// 架构要点：
// 原项目使用 `throw L"..."` / `throw wstring(...)` 抛出原始字符串异常，
// 调用方既难以区分错误种类，也容易漏捕获。
// 现代 C++ 业务逻辑倾向于用「强类型错误码 + 结构化信息 + Expected 返回值」
// 显式表达可预期的业务失败（例如用户输入语法错误、方程无解、文件缺失），
// 而将异常保留给不可恢复的程序契约违背（例如传入空指针、除零逻辑错误）。
// ============================================================================

enum class ErrorCode {
    InvalidArgument,       // 非法函数参数
    InvalidCondition,      // 无效的温度或压强条件（如负值、NaN、无穷大）
    InvalidSyntax,         // 方程式整体语法错误（如缺少或重复分隔符 "--"）
    InvalidFormula,        // 化学式结构错误（如空括号、非法电荷格式）
    InvalidElement,        // 无法识别的元素符号或非法字符
    UnmatchedBracket,      // 圆括号 ()、方括号 [] 或尖括号 <> 未正确闭合/配对
    InvalidNumber,         // 非法数字（前导零、溢出、缺少分母等）
    EmptySubstance,        // 空白物质项（如 "H2 + + O2"）
    AllCoefficientsFixed,  // 所有物质系数均被用户锁定，且现有系数不满足守恒
    NoBalancedSolution,    // 化学方程式不存在非零配平解（或与锁定系数矛盾）
    DataSourceUnavailable, // 热力学数据文件不存在或无法读取
    MalformedDataRecord,   // 热力学数据文件中存在格式错误的行
};

// 结构化错误值对象：除可读提示外，还可附带出错位置（列号或行号）便于前端高亮定位。
struct Error {
    ErrorCode code{ErrorCode::InvalidArgument};
    std::string message;
    std::optional<std::size_t> position{};

    // C++20 defaulted operator==：编译器自动按成员逐一比较，免去手写样板代码。
    [[nodiscard]] bool operator==(const Error&) const = default;
};

// Unexpected<E> 包装器：用于在构造 Expected<T, E> 时明确区分“成功值”与“错误值”
// （尤其是当 T 与 E 类型相同或可隐式转换时避免歧义）。
template <typename E>
class Unexpected {
public:
    explicit constexpr Unexpected(E error) noexcept(std::is_nothrow_move_constructible_v<E>)
        : error_(std::move(error)) {}

    // 通过引用限定符（const& / & / &&）区分左值访问与右值移动，避免不必要的拷贝。
    [[nodiscard]] constexpr const E& value() const& noexcept { return error_; }
    [[nodiscard]] constexpr E& value() & noexcept { return error_; }
    [[nodiscard]] constexpr E&& value() && noexcept { return std::move(error_); }

private:
    E error_;
};

// C++17/20 类模板参数推导指引（CTAD），允许直接写 Unexpected{err} 而无需显式指定 <E>。
template <typename E>
Unexpected(E) -> Unexpected<E>;

// ============================================================================
// Expected<T, E>：轻量级、零第三方依赖的结果类型（类似 C++23 的 std::expected）
// ----------------------------------------------------------------------------
// 基于 std::variant<T, E> 实现：同一时刻要么持有合法结果 T（索引 0），
// 要么持有错误信息 E（索引 1）。
// 将失败可能编码进函数返回类型后，调用方必须先检查状态才能取值，
// 显著降低了跨层调用时“静默吞错”或“未知异常泄漏”的风险。
// ============================================================================
template <typename T, typename E = Error>
class Expected {
public:
    using value_type = T;
    using error_type = E;

    // 使用 std::in_place_index 原位构造，避免先默认构造再赋值的开销。
    constexpr Expected(const T& value) : storage_(std::in_place_index<0>, value) {}
    constexpr Expected(T&& value) noexcept(std::is_nothrow_move_constructible_v<T>)
        : storage_(std::in_place_index<0>, std::move(value)) {}
    constexpr Expected(const Unexpected<E>& unexpected)
        : storage_(std::in_place_index<1>, unexpected.value()) {}
    constexpr Expected(Unexpected<E>&& unexpected) noexcept(std::is_nothrow_move_constructible_v<E>)
        : storage_(std::in_place_index<1>, std::move(unexpected).value()) {}

    [[nodiscard]] constexpr bool has_value() const noexcept { return storage_.index() == 0; }
    // explicit operator bool 允许在 if (auto res = foo(); res) 中判断，同时防止隐式转为 int。
    [[nodiscard]] constexpr explicit operator bool() const noexcept { return has_value(); }

    [[nodiscard]] constexpr T& value() & {
        if (!has_value()) {
            throw std::logic_error("Expected does not hold a value");
        }
        return std::get<0>(storage_);
    }

    [[nodiscard]] constexpr const T& value() const& {
        if (!has_value()) {
            throw std::logic_error("Expected does not hold a value");
        }
        return std::get<0>(storage_);
    }

    [[nodiscard]] constexpr T&& value() && {
        if (!has_value()) {
            throw std::logic_error("Expected does not hold a value");
        }
        return std::get<0>(std::move(storage_));
    }

    [[nodiscard]] constexpr E& error() & {
        if (has_value()) {
            throw std::logic_error("Expected does not hold an error");
        }
        return std::get<1>(storage_);
    }

    [[nodiscard]] constexpr const E& error() const& {
        if (has_value()) {
            throw std::logic_error("Expected does not hold an error");
        }
        return std::get<1>(storage_);
    }

    [[nodiscard]] constexpr E&& error() && {
        if (has_value()) {
            throw std::logic_error("Expected does not hold an error");
        }
        return std::get<1>(std::move(storage_));
    }

    [[nodiscard]] constexpr T& operator*() & { return value(); }
    [[nodiscard]] constexpr const T& operator*() const& { return value(); }
    [[nodiscard]] constexpr T&& operator*() && { return std::move(*this).value(); }

    [[nodiscard]] constexpr T* operator->() { return &value(); }
    [[nodiscard]] constexpr const T* operator->() const { return &value(); }

    // 若成功则返回值，否则返回调用方提供的默认值。
    template <typename U>
    [[nodiscard]] constexpr T value_or(U&& fallback) const& {
        return has_value() ? std::get<0>(storage_) : static_cast<T>(std::forward<U>(fallback));
    }

private:
    std::variant<T, E> storage_;
};

// Expected<void, E> 特化：用于“无返回值但可能失败”的操作（底层仅需一个 std::optional<E>）。
template <typename E>
class Expected<void, E> {
public:
    using value_type = void;
    using error_type = E;

    constexpr Expected() noexcept = default;
    constexpr Expected(const Unexpected<E>& unexpected) : error_(unexpected.value()) {}
    constexpr Expected(Unexpected<E>&& unexpected) noexcept(std::is_nothrow_move_constructible_v<E>)
        : error_(std::move(unexpected).value()) {}

    [[nodiscard]] constexpr bool has_value() const noexcept { return !error_.has_value(); }
    [[nodiscard]] constexpr explicit operator bool() const noexcept { return has_value(); }

    [[nodiscard]] constexpr const E& error() const& {
        if (has_value()) {
            throw std::logic_error("Expected<void> does not hold an error");
        }
        return *error_;
    }

    [[nodiscard]] constexpr E&& error() && {
        if (has_value()) {
            throw std::logic_error("Expected<void> does not hold an error");
        }
        return *std::move(error_);
    }

private:
    std::optional<E> error_;
};

// 便捷工厂函数：构造返回给 Expected 的错误对象，减少调用处的模板噪声。
[[nodiscard]] inline Unexpected<Error> make_error(
    ErrorCode code,
    std::string message,
    std::optional<std::size_t> position = std::nullopt) {
    return Unexpected<Error>{Error{code, std::move(message), position}};
}

} // namespace chem
