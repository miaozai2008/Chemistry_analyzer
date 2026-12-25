#include "chem/domain/substance.hpp"

#include <cmath>
#include <cstdlib>

namespace chem::domain {

namespace {
// 统一使用显式 UTF-8 字节序列常量，避免因源文件编辑器编码差异造成字符失真：
// - kBulletUtf8：U+2022 '•'，与 datas.txt 热力学数据表中的水合物分隔符保持一致；
// - kMiddleDotUtf8：U+00B7 '·'，用于面向用户展示的化学式文本。
constexpr std::string_view kBulletUtf8 = "\xE2\x80\xA2";
constexpr std::string_view kMiddleDotUtf8 = "\xC2\xB7";
} // namespace

ChemicalSubstance::ChemicalSubstance(
    std::vector<FormulaComponent> components,
    Composition composition,
    std::optional<std::string> state,
    bool bracketed_adduct,
    bool is_electron)
    : components_(std::move(components))
    , composition_(std::move(composition))
    , state_(std::move(state))
    , bracketed_adduct_(bracketed_adduct)
    , is_electron_(is_electron) {}

std::optional<std::string> ChemicalSubstance::thermodynamic_key() const {
    // 未指明物态（s/l/g/aq 等）时，热力学性质不确定，直接返回空。
    if (!state_.has_value() || state_->empty()) {
        return std::nullopt;
    }

    // 按 datas.txt 的规范格式拼装查询键：
    //   1) 加合物各段以 U+2022 '•' 连接，且不包含外层方括号（例如 KAl(SO4)2•12H2O(s)）；
    //   2) 离子电荷紧跟化学式主体后且显式带数字（例如 Ag+1(aq)、SO4-2(aq)）；
    //   3) 末尾附加括号包裹的物态描述（例如 (l)、(s graphite)）。
    std::string key;
    for (std::size_t i = 0; i < components_.size(); ++i) {
        if (i > 0) {
            key += kBulletUtf8;
        }
        key += components_[i].multiplier_text;
        key += components_[i].body;
    }

    const std::int64_t q = charge();
    if (q != 0) {
        key += (q > 0 ? "+" : "");
        key += std::to_string(q);
    }

    key.push_back('(');
    key += *state_;
    key.push_back(')');
    return key;
}

std::string ChemicalSubstance::display_formula() const {
    std::string text;
    if (bracketed_adduct_) {
        text.push_back('[');
    }
    for (std::size_t i = 0; i < components_.size(); ++i) {
        if (i > 0) {
            text += kMiddleDotUtf8;
        }
        text += components_[i].multiplier_text;
        text += components_[i].body;
    }
    if (bracketed_adduct_) {
        text.push_back(']');
    }

    // 电荷采用用户熟悉的 <+> / <-> / <2+> / <3-> 记法展示。
    const std::int64_t q = charge();
    if (q != 0) {
        text.push_back('<');
        const auto abs_q = std::llabs(q);
        if (abs_q != 1) {
            text += std::to_string(abs_q);
        }
        text.push_back(q > 0 ? '+' : '-');
        text.push_back('>');
    }

    if (state_.has_value()) {
        text.push_back('(');
        text += *state_;
        text.push_back(')');
    }
    return text;
}

} // namespace chem::domain
