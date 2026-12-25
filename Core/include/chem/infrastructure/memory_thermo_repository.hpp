#pragma once

#include "chem/ports/thermo_repository.hpp"

#include <string>
#include <unordered_map>

namespace chem::infrastructure {

// ============================================================================
// InMemoryThermodynamicRepository：内存热力学数据仓储适配器
// ----------------------------------------------------------------------------
// 用途：
// 1. 单元测试中的轻量级替身（Fake / In-Memory Double），使测试零磁盘 I/O、极速稳定；
// 2. 当运行时找不到 datas.txt 时，可作为空仓储优雅降级（保证方程式配平功能依然可用）；
// 3. 方便上层程序以编程方式动态注入自定义热力学数据。
// ============================================================================
class InMemoryThermodynamicRepository final : public ports::IThermodynamicRepository {
public:
    void upsert(std::string canonical_key, domain::ThermodynamicData data);

    [[nodiscard]] std::optional<domain::ThermodynamicData> find_by_key(
        std::string_view canonical_key) const override;

    [[nodiscard]] std::size_t size() const noexcept { return records_.size(); }

private:
    std::unordered_map<std::string, domain::ThermodynamicData> records_;
};

} // namespace chem::infrastructure
