#include "chem/application/reaction_analyzer.hpp"
#include "chem/balancing/nullspace_balancer.hpp"
#include "chem/domain/equation.hpp"
#include "chem/infrastructure/file_thermo_repository.hpp"
#include "chem/infrastructure/memory_thermo_repository.hpp"
#include "chem/parsing/equation_parser.hpp"
#include "chem/parsing/formula_parser.hpp"
#include "chem/presentation/html_formatter.hpp"
#include "chem/presentation/text_formatter.hpp"
#include "encoding_win.hpp"

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>

// ============================================================================
// Composition Root（组合根）与进程入口
// ----------------------------------------------------------------------------
// 架构要点：
// 在依赖注入架构中，所有“选择哪个具体实现类”的决策都集中收口到最外层的组合根（main.cpp）：
//   - 核心库内部只看见抽象端口（ports），彼此完全解耦；
//   - main.cpp 根据命令行参数一次性装配所有具体适配器，并注入到 ReactionAnalyzer 中运行。
//   - 同时兼容两种运行模式：
//       1) 无参默认模式：严格遵循原 Qt QProcess 的 stdin/stdout 交互协议（HTML 输出 + [exit] 退出）；
//       2) 命令行单次求值模式：支持 --eval / --text / --fractions / --data 等选项，便于脚本和调试。
// ============================================================================

namespace {

struct CliOptions {
    bool plain_text{false};
    bool utf8_io{false};
    bool keep_fractions{false};
    std::optional<std::filesystem::path> data_path;
    std::optional<std::string> eval_equation;
    double temperature_k{chem::domain::ReactionCondition::kStandardTemperatureK};
    double pressure_kpa{chem::domain::ReactionCondition::kStandardPressureKPa};
    bool show_help{false};
};

void print_usage() {
    std::cout
        << "Chemistry Analyzer Core (C++20)\n"
        << "Usage:\n"
        << "  Core.exe                         Interactive / Qt IPC mode (HTML output, stdin protocol)\n"
        << "  Core.exe --eval \"H2(g)+O2(g)--H2O(l)\" [options]\n\n"
        << "Options:\n"
        << "  --eval <eq>       Analyze a single equation and exit\n"
        << "  --temp <K>        Temperature in Kelvin (default: 298.15)\n"
        << "  --pressure <kPa>  Pressure in kPa (default: 101.0)\n"
        << "  --text            Use plain text formatter instead of HTML\n"
        << "  --html            Use HTML formatter (default)\n"
        << "  --fractions       Keep exact fractions instead of integer normalization\n"
        << "  --utf8            Read/write raw UTF-8 instead of system local codepage\n"
        << "  --data <path>     Path to thermodynamic data file (default: datas.txt)\n"
        << "  --help            Show this message\n";
}

[[nodiscard]] bool parse_args(int argc, char* argv[], CliOptions& opts) {
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--help" || arg == "-h") {
            opts.show_help = true;
            return true;
        } else if (arg == "--text") {
            opts.plain_text = true;
        } else if (arg == "--html") {
            opts.plain_text = false;
        } else if (arg == "--utf8") {
            opts.utf8_io = true;
        } else if (arg == "--fractions") {
            opts.keep_fractions = true;
        } else if (arg == "--data" && i + 1 < argc) {
            opts.data_path = std::filesystem::path(argv[++i]);
        } else if (arg == "--eval" && i + 1 < argc) {
            opts.eval_equation = argv[++i];
        } else if (arg == "--temp" && i + 1 < argc) {
            opts.temperature_k = std::strtod(argv[++i], nullptr);
        } else if (arg == "--pressure" && i + 1 < argc) {
            opts.pressure_kpa = std::strtod(argv[++i], nullptr);
        } else {
            std::cerr << "Unknown or incomplete option: " << arg << '\n';
            return false;
        }
    }
    return true;
}

// 按优先级定位热力学数据文件：命令行显式指定 > 当前工作目录 > 可执行文件同级目录 > 上级目录。
[[nodiscard]] std::optional<std::filesystem::path> resolve_data_path(
    const CliOptions& opts,
    const char* argv0) {
    if (opts.data_path.has_value()) {
        return opts.data_path;
    }

    const std::filesystem::path cwd_candidate = std::filesystem::current_path() / "datas.txt";
    if (std::filesystem::exists(cwd_candidate)) {
        return cwd_candidate;
    }

    if (argv0 != nullptr && *argv0 != '\0') {
        std::error_code ec;
        const auto exe_dir = std::filesystem::weakly_canonical(std::filesystem::path(argv0), ec).parent_path();
        if (!ec && !exe_dir.empty()) {
            const auto exe_candidate = exe_dir / "datas.txt";
            if (std::filesystem::exists(exe_candidate)) {
                return exe_candidate;
            }
            const auto parent_candidate = exe_dir.parent_path() / "datas.txt";
            if (std::filesystem::exists(parent_candidate)) {
                return parent_candidate;
            }
        }
    }

    return std::nullopt;
}

} // namespace

int main(int argc, char* argv[]) {
    CliOptions options;
    if (!parse_args(argc, argv, options)) {
        print_usage();
        return 1;
    }
    if (options.show_help) {
        print_usage();
        return 0;
    }

    // ------------------------------------------------------------------------
    // 组合根装配阶段：实例化具体适配器并通过抽象接口注入
    // ------------------------------------------------------------------------
    auto substance_parser = std::make_shared<chem::parsing::FormulaParser>();
    auto equation_parser = std::make_shared<chem::parsing::EquationParser>(substance_parser);
    auto balancer = std::make_shared<chem::balancing::NullspaceBalancer>();

    // 策略模式：按运行选项决定使用 HTML 还是纯文本格式化器，后续主循环完全无感知。
    std::unique_ptr<chem::ports::IResultFormatter> formatter;
    if (options.plain_text) {
        formatter = std::make_unique<chem::presentation::PlainTextResultFormatter>();
    } else {
        formatter = std::make_unique<chem::presentation::HtmlResultFormatter>();
    }

    // 统一在输出边界做编码转换，内部始终传递 UTF-8。
    auto write_output = [&](const std::string& utf8_text) {
        if (options.utf8_io) {
            std::cout << utf8_text << std::endl;
        } else {
            std::cout << chem::app::utf8_to_local(utf8_text) << std::endl;
        }
    };

    // 加载热力学数据仓储；若未找到 datas.txt，优雅降级为空内存仓储，确保配平功能不受影响。
    std::shared_ptr<const chem::ports::IThermodynamicRepository> thermo_repo;
    if (const auto data_path = resolve_data_path(options, argc > 0 ? argv[0] : nullptr); data_path.has_value()) {
        auto loaded = chem::infrastructure::FileThermodynamicRepository::load_from_file(*data_path);
        if (!loaded) {
            write_output(formatter->format_error(loaded.error()));
            if (options.eval_equation.has_value()) {
                return 1;
            }
            thermo_repo = std::make_shared<chem::infrastructure::InMemoryThermodynamicRepository>();
        } else {
            thermo_repo = std::make_shared<chem::infrastructure::FileThermodynamicRepository>(std::move(*loaded));
        }
    } else {
        thermo_repo = std::make_shared<chem::infrastructure::InMemoryThermodynamicRepository>();
    }

    // 将装配好的三大端口注入应用用例服务。
    chem::application::ReactionAnalyzer analyzer(equation_parser, balancer, thermo_repo);
    const chem::domain::BalanceOptions balance_opts{!options.keep_fractions};

    auto run_single = [&](const std::string& equation_utf8, double temp_k, double pressure_kpa) -> bool {
        auto cond = chem::domain::ReactionCondition::create(temp_k, pressure_kpa);
        if (!cond) {
            write_output(formatter->format_error(cond.error()));
            return false;
        }
        auto result = analyzer.analyze(equation_utf8, *cond, balance_opts);
        if (!result) {
            write_output(formatter->format_error(result.error()));
            return false;
        }
        write_output(formatter->format(*result));
        return true;
    };

    // 模式 1：命令行单次执行并退出。
    if (options.eval_equation.has_value()) {
        const std::string eq_utf8 = options.utf8_io
            ? *options.eval_equation
            : chem::app::local_to_utf8(*options.eval_equation);
        return run_single(eq_utf8, options.temperature_k, options.pressure_kpa) ? 0 : 1;
    }

    // 模式 2：兼容既有 Qt 前端的标准输入/输出交互协议：
    //   第 1 行：化学方程式字符串（收到 "[exit]" 时退出进程）
    //   第 2~3 行：温度（开尔文 K）与压强（千帕 kPa）
    std::string formula_line;
    bool first_line = true;
    while (std::getline(std::cin, formula_line)) {
        if (first_line) {
            first_line = false;
            // 防御性剥离外部管道（如 PowerShell / .NET）可能注入的 UTF-8 BOM。
            if (formula_line.starts_with("\xEF\xBB\xBF")) {
                formula_line.erase(0, 3);
            }
        }
        if (!formula_line.empty() && formula_line.back() == '\r') {
            formula_line.pop_back();
        }
        if (formula_line.empty()) {
            continue;
        }
        if (formula_line == "[exit]") {
            break;
        }

        double temp_k = 0.0;
        double pressure_kpa = 0.0;
        if (!(std::cin >> temp_k >> pressure_kpa)) {
            break;
        }
        // 吃掉数字行末尾换行符，避免下一轮 std::getline 读到空行。
        std::string discard;
        std::getline(std::cin, discard);

        const std::string eq_utf8 = options.utf8_io
            ? formula_line
            : chem::app::local_to_utf8(formula_line);
        run_single(eq_utf8, temp_k, pressure_kpa);
    }

    return 0;
}
