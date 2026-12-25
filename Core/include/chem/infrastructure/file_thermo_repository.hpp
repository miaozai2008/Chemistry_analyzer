#pragma once

#include "chem/common/expected.hpp"
#include "chem/ports/thermo_repository.hpp"

#include <filesystem>
#include <string>
#include <unordered_map>

namespace chem::infrastructure {

// ============================================================================
// FileThermodynamicRepository：基于 TSV 文本文件（如 datas.txt）的热力学仓储适配器
// ----------------------------------------------------------------------------
// 架构要点：
// 1. 静态工厂加载（Static Factory）：load_from_file() 在构造前完成全部磁盘 I/O 与格式校验，
//    加载失败时通过 Expected 返回清晰错误（含行号），成功则得到一个不可变的完整对象。
// 2. 彻底消灭全局 static 状态：对象生命周期由组合根管理，无隐藏单例、无全局初始化顺序陷阱，
//    多线程并发只读查询天然安全。
// 3. 纯 UTF-8 二进制流解析：规避 Windows 下 std::wifstream 的 locale/codecvt 乱码坑，
//    自动处理 UTF-8 BOM、CRLF 换行，并将 '·' 与 '•' 统一归一化以便准确查表。
// ============================================================================
class FileThermodynamicRepository final : public ports::IThermodynamicRepository {
public:
    [[nodiscard]] static Expected<FileThermodynamicRepository> load_from_file(
        const std::filesystem::path& path);

    [[nodiscard]] std::optional<domain::ThermodynamicData> find_by_key(
        std::string_view canonical_key) const override;

    [[nodiscard]] std::size_t size() const noexcept { return records_.size(); }

private:
    explicit FileThermodynamicRepository(std::unordered_map<std::string, domain::ThermodynamicData> records)
        : records_(std::move(records)) {}

    std::unordered_map<std::string, domain::ThermodynamicData> records_;
};

} // namespace chem::infrastructure
