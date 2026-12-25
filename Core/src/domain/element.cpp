#include "chem/domain/element.hpp"

#include <cctype>

namespace chem::domain {

bool ElementSymbol::is_valid(std::string_view symbol) noexcept {
    // IUPAC 化学元素符号规则：1 个大写 ASCII 字母，后可跟 0 或 1 个小写 ASCII 字母（如 H、Fe、Cl）。
    if (symbol.empty() || symbol.size() > 2) {
        return false;
    }
    const auto first = static_cast<unsigned char>(symbol[0]);
    if (first < 'A' || first > 'Z') {
        return false;
    }
    if (symbol.size() == 2) {
        const auto second = static_cast<unsigned char>(symbol[1]);
        if (second < 'a' || second > 'z') {
            return false;
        }
    }
    return true;
}

Expected<ElementSymbol> ElementSymbol::create(std::string_view symbol) {
    if (!is_valid(symbol)) {
        return make_error(ErrorCode::InvalidElement, "Invalid element symbol: '" + std::string(symbol) + "'");
    }
    return ElementSymbol(std::string(symbol));
}

void Composition::add_element(const ElementSymbol& element, const math::Rational& count) {
    if (count.is_zero()) {
        return;
    }
    auto& entry = elements_[element];
    entry += count;
    // 若累加后某元素计量数恰好抵消为 0，则从映射中移除，保证两个化学组成等价时 map 结构完全一致。
    if (entry.is_zero()) {
        elements_.erase(element);
    }
}

void Composition::merge(const Composition& other, const math::Rational& multiplier) {
    if (multiplier.is_zero()) {
        return;
    }
    for (const auto& [element, count] : other.elements_) {
        add_element(element, count * multiplier);
    }
    // 仅当倍数为整数时按比例缩放电荷（常规括号分组不会出现小数电荷）。
    if (other.charge_ != 0 && multiplier.is_integer()) {
        charge_ += other.charge_ * multiplier.numerator();
    }
}

math::Rational Composition::count_of(const ElementSymbol& element) const noexcept {
    const auto it = elements_.find(element);
    return it == elements_.end() ? math::Rational{0} : it->second;
}

} // namespace chem::domain
