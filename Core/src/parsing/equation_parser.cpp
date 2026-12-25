#include "chem/parsing/equation_parser.hpp"

#include <stdexcept>
#include <string>
#include <vector>

namespace chem::parsing {

namespace {

[[nodiscard]] bool is_ascii_space(char ch) noexcept {
    return ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n';
}

[[nodiscard]] std::string_view trim(std::string_view sv) noexcept {
    while (!sv.empty() && is_ascii_space(sv.front())) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && is_ascii_space(sv.back())) {
        sv.remove_suffix(1);
    }
    return sv;
}

struct SeparatorSpan {
    std::size_t pos{0};
    std::size_t len{0};
};

// 在整条方程式中查找唯一位于所有括号 () / [] / <> 外部的反应分隔符（"--"、"->"、"=="、"=>"）。
// 使用显式栈同步校验整句括号配对，这样像 "Ca(OH2 -- CaO + H2O" 这类错误能精准报出
// UnmatchedBracket 及未闭合 '(' 的位置，而不会误报“缺少分隔符”。
[[nodiscard]] Expected<SeparatorSpan> find_reaction_separator(std::string_view input) {
    std::vector<std::pair<char, std::size_t>> bracket_stack;
    std::optional<SeparatorSpan> found;

    for (std::size_t i = 0; i < input.size(); ++i) {
        const char ch = input[i];
        if (ch == '(' || ch == '[' || ch == '<') {
            bracket_stack.emplace_back(ch, i);
        } else if (ch == ')' || ch == ']' || ch == '>') {
            const char expected_open = (ch == ')') ? '(' : (ch == ']' ? '[' : '<');
            if (bracket_stack.empty() || bracket_stack.back().first != expected_open) {
                return make_error(ErrorCode::UnmatchedBracket, "Mismatched closing bracket in equation", i);
            }
            bracket_stack.pop_back();
        } else if (bracket_stack.empty() && i + 1 < input.size()) {
            const std::string_view pair = input.substr(i, 2);
            if (pair == "--" || pair == "->" || pair == "==" || pair == "=>") {
                if (found.has_value()) {
                    return make_error(ErrorCode::InvalidSyntax, "Reaction separator appears more than once", i);
                }
                found = SeparatorSpan{i, 2};
                ++i; // 同时消耗分隔符的第 2 个字符（因此 "->" 中的 '>' 不会误触发尖括号检查）
            }
        }
    }

    if (!bracket_stack.empty()) {
        return make_error(ErrorCode::UnmatchedBracket, "Unclosed bracket in equation", bracket_stack.back().second);
    }
    if (!found.has_value()) {
        return make_error(ErrorCode::InvalidSyntax, "Missing reaction separator ('--' or '->')");
    }
    return *found;
}

// 仅在所有括号与 <...> 电荷标记外部按 '+' 切分单侧物质项。
// 相比原版正则负向前瞻 `\+(?!\>)`，状态机扫描能正确应对 <+2>、带 '+' 的物态注释等任意情形。
[[nodiscard]] std::vector<std::string_view> split_side_terms(std::string_view side_text) {
    std::vector<std::string_view> parts;
    int paren_depth = 0;
    int bracket_depth = 0;
    int angle_depth = 0;
    std::size_t start = 0;

    for (std::size_t i = 0; i < side_text.size(); ++i) {
        const char ch = side_text[i];
        if (ch == '(') {
            ++paren_depth;
        } else if (ch == ')') {
            if (paren_depth > 0) --paren_depth;
        } else if (ch == '[') {
            ++bracket_depth;
        } else if (ch == ']') {
            if (bracket_depth > 0) --bracket_depth;
        } else if (ch == '<') {
            ++angle_depth;
        } else if (ch == '>') {
            if (angle_depth > 0) --angle_depth;
        } else if (ch == '+' && paren_depth == 0 && bracket_depth == 0 && angle_depth == 0) {
            parts.push_back(trim(side_text.substr(start, i - start)));
            start = i + 1;
        }
    }

    parts.push_back(trim(side_text.substr(start)));
    return parts;
}

} // namespace

EquationParser::EquationParser(std::shared_ptr<const ports::ISubstanceParser> substance_parser)
    : substance_parser_(std::move(substance_parser)) {
    // 构造契约检查：注入空依赖属于编程错误，立即 fail-fast 抛出逻辑异常。
    if (!substance_parser_) {
        throw std::invalid_argument("EquationParser requires a non-null ISubstanceParser");
    }
}

Expected<domain::ReactionEquation> EquationParser::parse(std::string_view input) const {
    const std::string_view trimmed = trim(input);
    if (trimmed.empty()) {
        return make_error(ErrorCode::InvalidSyntax, "Equation cannot be empty");
    }

    auto separator = find_reaction_separator(trimmed);
    if (!separator) {
        return Unexpected<Error>{separator.error()};
    }

    const std::string_view lhs = trim(trimmed.substr(0, separator->pos));
    const std::string_view rhs = trim(trimmed.substr(separator->pos + separator->len));
    if (lhs.empty() || rhs.empty()) {
        return make_error(ErrorCode::InvalidSyntax, "Both sides of the reaction must contain at least one substance", separator->pos);
    }

    domain::ReactionEquation equation;
    std::size_t term_index = 0;

    // 复用局部 lambda 解析反应物侧与生成物侧，并将出错物质序号包装进可读错误消息。
    auto parse_side = [&](std::string_view side_text, domain::ReactionSide side) -> Expected<void> {
        for (const std::string_view token : split_side_terms(side_text)) {
            ++term_index;
            auto term = substance_parser_->parse_term(token, side);
            if (!term) {
                return make_error(
                    term.error().code,
                    "Substance #" + std::to_string(term_index) + ": " + term.error().message,
                    term.error().position);
            }
            equation.terms.push_back(std::move(*term));
        }
        return {};
    };

    if (auto ok = parse_side(lhs, domain::ReactionSide::Reactant); !ok) {
        return Unexpected<Error>{ok.error()};
    }
    if (auto ok = parse_side(rhs, domain::ReactionSide::Product); !ok) {
        return Unexpected<Error>{ok.error()};
    }

    return equation;
}

} // namespace chem::parsing
