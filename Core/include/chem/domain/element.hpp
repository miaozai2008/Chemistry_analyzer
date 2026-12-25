#pragma once

#include "chem/common/expected.hpp"
#include "chem/math/rational.hpp"

#include <compare>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>

namespace chem::domain {

// ============================================================================
// ElementSymbol：强类型元素符号值对象（Value Object）
// ----------------------------------------------------------------------------
// 架构要点：
// 1. 取代原版将字母位压缩进 `short`、并用 `-1` 作为电荷魔数的脆弱做法，
//    让代码直接用领域语言（Ubiquitous Language）表达“化学元素”。
// 2. 通过私有构造函数 + 静态工厂 `create()` 实现“构造即合法”（Make Illegal States
//    Unrepresentable）：一旦拿到非空 ElementSymbol，即可确信它符合 [A-Z][a-z]? 规则。
// ============================================================================
class ElementSymbol {
public:
    ElementSymbol() = default;

    [[nodiscard]] static Expected<ElementSymbol> create(std::string_view symbol);
    [[nodiscard]] static bool is_valid(std::string_view symbol) noexcept;

    [[nodiscard]] std::string_view str() const noexcept { return symbol_; }
    [[nodiscard]] bool empty() const noexcept { return symbol_.empty(); }

    // 支持直接作为 std::map / std::set 的键，且默认按字典序稳定排序。
    [[nodiscard]] auto operator<=>(const ElementSymbol&) const = default;
    [[nodiscard]] bool operator==(const ElementSymbol&) const = default;

private:
    explicit ElementSymbol(std::string symbol) : symbol_(std::move(symbol)) {}

    std::string symbol_;
};

// ============================================================================
// Composition：化学物质的组成（元素计量映射 + 净电荷）
// ----------------------------------------------------------------------------
// 设计要点：
// 1. 元素计数使用精确有理数 `math::Rational` 而非 `int`，从而原生支持非整数结晶水
//    或非整比化合物（如 datas.txt 中的 CaSO4•0.5H2O 与 CdSO4•8/3H2O）。
// 2. 将净电荷（charge_）作为显式字段管理，与原子集合彻底分离，消除特殊键值 hack。
// ============================================================================
class Composition {
public:
    using ElementMap = std::map<ElementSymbol, math::Rational>;

    Composition() = default;

    // 累加指定元素的化学计量数；若累加后归零则自动移除该条目，保持表示规范。
    void add_element(const ElementSymbol& element, const math::Rational& count);

    // 将另一个化学组成按倍数 multiplier 合并进当前组成（用于括号嵌套与水合物展开）。
    void merge(const Composition& other, const math::Rational& multiplier = math::Rational{1});

    void set_charge(std::int64_t charge) noexcept { charge_ = charge; }
    [[nodiscard]] std::int64_t charge() const noexcept { return charge_; }

    [[nodiscard]] const ElementMap& elements() const noexcept { return elements_; }
    [[nodiscard]] math::Rational count_of(const ElementSymbol& element) const noexcept;
    [[nodiscard]] bool empty() const noexcept { return elements_.empty() && charge_ == 0; }

    [[nodiscard]] bool operator==(const Composition&) const = default;

private:
    ElementMap elements_;
    std::int64_t charge_{0};
};

} // namespace chem::domain
