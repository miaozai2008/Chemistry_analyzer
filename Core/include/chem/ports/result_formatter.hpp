#pragma once

#include "chem/common/expected.hpp"
#include "chem/domain/equation.hpp"

#include <string>

namespace chem::ports {

// ============================================================================
// 结果格式化器抽象端口（策略模式 Strategy Pattern）
// ----------------------------------------------------------------------------
// 将“业务计算结果”与“外部展示格式”彻底解耦：
// 同一份 domain::AnalysisResult 可无缝交给 HTML（供 Qt QTextBrowser）、
// PlainText（供终端 CLI）、或未来扩展的 JSON / Markdown / LaTeX 格式化器。
// ============================================================================
class IResultFormatter {
public:
    virtual ~IResultFormatter() = default;

    [[nodiscard]] virtual std::string format(const domain::AnalysisResult& result) const = 0;
    [[nodiscard]] virtual std::string format_error(const Error& error) const = 0;
};

} // namespace chem::ports
