#pragma once

#include "chem/ports/result_formatter.hpp"

namespace chem::presentation {

// PlainTextResultFormatter：纯文本表现层适配器（适用于命令行终端、日志与自动化脚本）。
// 通过与 HtmlResultFormatter 并存，直观演示“零修改业务逻辑即可切换输出表现层”。
class PlainTextResultFormatter final : public ports::IResultFormatter {
public:
    [[nodiscard]] std::string format(const domain::AnalysisResult& result) const override;
    [[nodiscard]] std::string format_error(const Error& error) const override;
};

} // namespace chem::presentation
