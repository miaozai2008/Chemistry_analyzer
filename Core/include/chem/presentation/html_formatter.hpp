#pragma once

#include "chem/ports/result_formatter.hpp"

#include <string>

namespace chem::presentation {

// ============================================================================
// HtmlResultFormatter：HTML 表现层适配器（兼容既有 Qt QTextBrowser 前端）
// ----------------------------------------------------------------------------
// 所有 HTML 细节（<sub>、<sup>、<span style="...">、<br>、HTML 转义）全部收敛于此，
// 领域层与配平层对 HTML 一无所知。
// ============================================================================
class HtmlResultFormatter final : public ports::IResultFormatter {
public:
    [[nodiscard]] std::string format(const domain::AnalysisResult& result) const override;
    [[nodiscard]] std::string format_error(const Error& error) const override;

    // 将单个纯领域物质对象渲染为带上下标的 HTML 片段。
    [[nodiscard]] static std::string format_substance_html(const domain::ChemicalSubstance& substance);
};

} // namespace chem::presentation
