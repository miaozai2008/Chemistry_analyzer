#pragma once

#include "chem/domain/element.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace chem::domain {

// 化学式中的一个加合物/水合物分段（例如 "CuSO4·5H2O" 拆为 {"", "CuSO4"} 与 {"5", "H2O"}）。
// 保留结构化分段而非直接存 HTML 字符串，使得 HTML 格式化器能准确区分“水合物前缀倍数 5”
// 与“元素下标 2”，同时让纯文本、LaTeX、JSON 等任意展示形式都能自由渲染。
struct FormulaComponent {
    std::string multiplier_text; // 前置倍数文本（隐式 1 时为空）
    std::string body;            // 主体化学式（如 "CuSO4"、"H2O"、"KAl(SO4)2"、"e"）

    [[nodiscard]] bool operator==(const FormulaComponent&) const = default;
};

// ============================================================================
// ChemicalSubstance：纯领域化学物质值对象（分子、离子、配合物、水合物或自由电子）
// ----------------------------------------------------------------------------
// 架构对比（低耦合的关键范例）：
// 原项目的 `substance` 类同时承担了：① 字符串解析；② HTML 生成；③ 磁盘读取 datas.txt。
// 重构后，ChemicalSubstance 只保存客观化学事实（结构分段、元素组成、电荷、物态）：
//   - 不知道自己是怎么从文本解析出来的（解析职责归 parsing 层）；
//   - 不知道自己会被渲染成 HTML 还是纯文本（展示职责归 presentation 层）；
//   - 不知道热力学数据存在文件还是内存里（读取职责归 ports/infrastructure 层）。
// ============================================================================
class ChemicalSubstance {
public:
    ChemicalSubstance() = default;

    ChemicalSubstance(
        std::vector<FormulaComponent> components,
        Composition composition,
        std::optional<std::string> state = std::nullopt,
        bool bracketed_adduct = false,
        bool is_electron = false);

    [[nodiscard]] const std::vector<FormulaComponent>& components() const noexcept { return components_; }
    [[nodiscard]] const Composition& composition() const noexcept { return composition_; }
    [[nodiscard]] std::int64_t charge() const noexcept { return composition_.charge(); }
    [[nodiscard]] const std::optional<std::string>& state() const noexcept { return state_; }
    [[nodiscard]] bool has_state() const noexcept { return state_.has_value(); }
    [[nodiscard]] bool is_adduct() const noexcept { return components_.size() > 1; }
    [[nodiscard]] bool is_bracketed_adduct() const noexcept { return bracketed_adduct_; }
    [[nodiscard]] bool is_electron() const noexcept { return is_electron_; }

    // 生成用于查询热力学数据库的标准规范键（Canonical Key），
    // 如 "H2O(l)"、"SO4-2(aq)"、"CuSO4•5H2O(s)"、"C(s graphite)"。
    // 若用户未指定物态，返回 std::nullopt（热力学数据强依赖聚集态）。
    [[nodiscard]] std::optional<std::string> thermodynamic_key() const;

    // 生成简洁的纯文本显示式（如 "H2O(l)"、"SO4<2->(aq)"、"e<->"），便于日志与纯文本输出。
    [[nodiscard]] std::string display_formula() const;

    [[nodiscard]] bool operator==(const ChemicalSubstance&) const = default;

private:
    std::vector<FormulaComponent> components_;
    Composition composition_;
    std::optional<std::string> state_;
    bool bracketed_adduct_{false}; // 记录用户输入是否用外层 [] 包裹加合物（如 [KAl(SO4)2·12H2O]）
    bool is_electron_{false};      // 标记是否为自由电子 e<->
};

} // namespace chem::domain
