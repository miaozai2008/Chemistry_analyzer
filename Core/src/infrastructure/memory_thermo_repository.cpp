#include "chem/infrastructure/memory_thermo_repository.hpp"

#include <string>

namespace chem::infrastructure {

namespace {

constexpr std::string_view kMiddleDotUtf8 = "\xC2\xB7"; // U+00B7 ·
constexpr std::string_view kBulletUtf8 = "\xE2\x80\xA2";    // U+2022 •

// 与文件仓储保持一致的点号归一化规则，确保内存替身与真实仓储的行为完全契合（里氏替换原则 LSP）。
[[nodiscard]] std::string normalize_key(std::string_view raw) {
    std::string result;
    result.reserve(raw.size());
    for (std::size_t i = 0; i < raw.size();) {
        if (raw.substr(i).starts_with(kMiddleDotUtf8)) {
            result += kBulletUtf8;
            i += kMiddleDotUtf8.size();
        } else {
            result.push_back(raw[i]);
            ++i;
        }
    }
    return result;
}

} // namespace

void InMemoryThermodynamicRepository::upsert(std::string canonical_key, domain::ThermodynamicData data) {
    records_.insert_or_assign(normalize_key(canonical_key), data);
}

std::optional<domain::ThermodynamicData> InMemoryThermodynamicRepository::find_by_key(
    std::string_view canonical_key) const {
    const auto it = records_.find(normalize_key(canonical_key));
    if (it == records_.end()) {
        return std::nullopt;
    }
    return it->second;
}

} // namespace chem::infrastructure
