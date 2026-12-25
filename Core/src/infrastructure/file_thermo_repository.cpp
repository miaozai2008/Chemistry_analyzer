#include "chem/infrastructure/file_thermo_repository.hpp"

#include <charconv>
#include <fstream>
#include <string>
#include <string_view>

namespace chem::infrastructure {

namespace {

constexpr std::string_view kUtf8Bom = "\xEF\xBB\xBF";       // UTF-8 字节序标记（datas.txt 文件首部包含此 BOM）
constexpr std::string_view kMiddleDotUtf8 = "\xC2\xB7";     // U+00B7 ·
constexpr std::string_view kBulletUtf8 = "\xE2\x80\xA2";    // U+2022 •

// 将键中的所有中点 '·' 统一归一化为圆点 '•'，保证用户无论输入哪种点号都能命中 datas.txt。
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

// 使用 std::from_chars 解析浮点数：比 std::stod 更快、不分配临时字符串，且不受系统 locale 小数点影响。
[[nodiscard]] bool parse_double(std::string_view field, double& out) noexcept {
    if (field.empty()) {
        return false;
    }
    const auto [ptr, ec] = std::from_chars(field.data(), field.data() + field.size(), out);
    return ec == std::errc{} && ptr == field.data() + field.size();
}

} // namespace

Expected<FileThermodynamicRepository> FileThermodynamicRepository::load_from_file(
    const std::filesystem::path& path) {
    // 以二进制方式读取原始 UTF-8 字节流，规避文本模式和宽字符流（wifstream）的跨平台编码陷阱。
    std::ifstream input(path, std::ios::binary);
    if (!input.is_open()) {
        return make_error(
            ErrorCode::DataSourceUnavailable,
            "Thermodynamic data file not found or unreadable: " + path.string());
    }

    std::unordered_map<std::string, domain::ThermodynamicData> records;
    std::string line;
    std::size_t line_number = 0;

    // 逐行解析 TSV 记录：<化学式规范键>\t<标准生成焓 H>\t<标准摩尔熵 S>
    while (std::getline(input, line)) {
        ++line_number;
        // 剥离第 1 行可能存在的 UTF-8 BOM，避免首条记录 "(NH4)2O(l)" 被污染而查不到。
        if (line_number == 1 && line.starts_with(kUtf8Bom)) {
            line.erase(0, kUtf8Bom.size());
        }
        // 兼容 Windows CRLF (\r\n) 换行符。
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }

        const std::string_view view(line);
        const std::size_t tab1 = view.find('\t');
        if (tab1 == std::string_view::npos) {
            return make_error(
                ErrorCode::MalformedDataRecord,
                "Malformed thermodynamic record (missing tab delimiter)",
                line_number);
        }
        const std::size_t tab2 = view.find('\t', tab1 + 1);
        if (tab2 == std::string_view::npos || view.find('\t', tab2 + 1) != std::string_view::npos) {
            return make_error(
                ErrorCode::MalformedDataRecord,
                "Malformed thermodynamic record (expected exactly 3 tab-separated fields)",
                line_number);
        }

        const std::string_view key_field = view.substr(0, tab1);
        const std::string_view h_field = view.substr(tab1 + 1, tab2 - tab1 - 1);
        const std::string_view s_field = view.substr(tab2 + 1);

        double enthalpy = 0.0;
        double entropy = 0.0;
        if (key_field.empty() || !parse_double(h_field, enthalpy) || !parse_double(s_field, entropy)) {
            return make_error(
                ErrorCode::MalformedDataRecord,
                "Malformed thermodynamic values in data file",
                line_number);
        }

        records.insert_or_assign(
            normalize_key(key_field),
            domain::ThermodynamicData{enthalpy, entropy});
    }

    return FileThermodynamicRepository(std::move(records));
}

std::optional<domain::ThermodynamicData> FileThermodynamicRepository::find_by_key(
    std::string_view canonical_key) const {
    const auto it = records_.find(normalize_key(canonical_key));
    if (it == records_.end()) {
        return std::nullopt;
    }
    return it->second;
}

} // namespace chem::infrastructure
