#pragma once

#include "chem/domain/substance.hpp"
#include "chem/domain/thermodynamics.hpp"

#include <optional>
#include <string_view>

namespace chem::ports {

// ============================================================================
// 热力学数据仓储抽象端口（Repository Pattern）
// ----------------------------------------------------------------------------
// 架构要点：
// 屏蔽底层数据存储方式（TSV 文本文件、SQLite 数据库、远程 HTTP API 或单元测试内存表）。
// 领域层与用例层只向该接口查询数据，彻底消除原版 `substance::search()` 中的
// 硬编码文件路径与全局 `static` 缓存。
// ============================================================================
class IThermodynamicRepository {
public:
    virtual ~IThermodynamicRepository() = default;

    // 按规范键（如 "H2O(l)"、"SO4-2(aq)"）查询标准摩尔生成焓与标准摩尔熵。
    [[nodiscard]] virtual std::optional<domain::ThermodynamicData> find_by_key(
        std::string_view canonical_key) const = 0;

    // 便捷非虚模板方法（NVI 风格）：统一从领域对象提取规范键并委托给子类实现，
    // 避免每个仓储实现类都重复写“检查物态并提取 key”的逻辑。
    [[nodiscard]] std::optional<domain::ThermodynamicData> find(
        const domain::ChemicalSubstance& substance) const {
        const auto key = substance.thermodynamic_key();
        if (!key.has_value()) {
            return std::nullopt;
        }
        return find_by_key(*key);
    }
};

} // namespace chem::ports
