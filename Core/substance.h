#pragma once
#include "rat.h"
#include <fstream>
#include <map>
#include <regex>
#include <stack>
#include <string>
#include <unordered_map>
#include <cwctype>
#include <filesystem>
#include <ranges>

class substance {
private:
    std::wstring formula;//物质化学式
    using _Cwit = std::wstring::const_iterator;

    [[nodiscard]] static inline std::map<short, int> dispose(_Cwit begin, _Cwit end) {
        if (iswlower(*begin))throw L"无效元素";
        std::map<short, int> elems;
        std::stack<int> amps;
        int amp_ = 1, value = 0;//当前倍数 最近读入数字
        for (_Cwit it = end - 1;; it--) {
            for (int pow = 1; iswdigit(*it); it--, pow *= 10) {
                value += (*it - L'0') * pow;
            }
            if (*it == L'(' || *it == L'[') {
                amp_ /= amps.top();
                amps.pop();
            }
            else {
                if (!value)value = 1;
                amps.push(value);
                amp_ *= value;
                value = 0;
                if (*it == L')' || *it == L']')continue;
                if (iswupper(*it))elems[*it - L'A'] += amp_;
                else if (iswlower(*it)) {
                    short key = (*it - L'a' + 1) << 5;
                    it--;
                    if (!iswupper(*it))throw L"无效元素";
                    elems[(*it - L'A') | key] += amp_;
                }
                else throw L"未知符号";
                amp_ /= amps.top();
                amps.pop();
            }
            if (it == begin)return elems;
        }
    }

public:
    __readonly std::wstring html;//对外显示化学式
    __readonly rat count = 0;//用户定义系数
    __readonly std::map<short, int> elements; //元素及个数列表
    __readonly double h = 0;//焓 kJ
    __readonly double s = 0;//熵 J

    explicit substance(_Cwit begin, _Cwit end) {
        std::wsmatch match;
        //分离状态
        std::wstring state;
        static const std::wregex form_reg(L"(\\([a-z]+\\))$");
        bool has_state = true;
        if (std::regex_search(begin, end, match, form_reg)) {
            state = match[1];
            end -= match.length();
        }
        else has_state = false;
        //是否为空 检查括号是否匹配 数字超过8位
        if (begin == end)throw L"物质不能为空";
        else {
            int x = 0, y = 0, cnt = 0;
            for (_Cwit it = begin; it < end; it++)
                if (iswdigit(*it)) {
                    if (*it == L'0' && cnt == 0)throw L"非法数字";
                    else cnt++;
                }
                else {
                    if (*it == L'(')x++;
                    else if (*it == L')')x--;
                    else if (*it == L'[') {
                        if (x > 0)throw L"括号嵌套错误";
                        y++;
                    }
                    else if (*it == L']') {
                        if (x > 0)throw L"括号嵌套错误";
                        y--;
                    }
                    if (cnt > 8 || x < 0 || y < 0)throw L"数字过大或括号不匹配";
                    cnt = 0;
                }
            if (x != 0 || y != 0 || cnt > 8)throw L"数字过大或括号不匹配";
        }
        //分离系数
        static const std::wregex rat_reg(L"^(\\d+)/?(\\d+)?");
        if (std::regex_search(begin, end, match, rat_reg)) {
            count = rat(std::stoi(std::wstring(match[1].first, match[1].second)), (match.length(2) ? std::stoi(std::wstring(match[2].first, match[2].second)) : 1));
            begin += match.length();
        }
        //分离电荷数
        int cnum = 0;
        static const std::wregex charge_reg(L"<(\\d*)(\\+|\\-)>$");
        if (std::regex_search(begin, end, match, charge_reg)) {
            cnum = (match.length(1) ? std::stoi(std::wstring(match[1].first, match[1].second)) : 1) * (match[2] == L'-' ? -1 : 1);
            end -= match.length();
        }
        //填写formula
        if (has_state)
            formula = std::wstring(begin, end) + (cnum ? (cnum > 0 ? L"+" : L"") + std::to_wstring(cnum) : L"") + state;
        //判断是否空 ·的存在 临时变量
        if (begin == end)throw L"物质不能为空";
        html.assign(begin, end);
        bool has_dot = std::ranges::find(html, L'·') != html.end();
        //分离出元素和对应个数 支持·
        if (!has_dot)elements = dispose(begin, end);
        else {
            if (*begin != L'[' || *(end - 1) != L']')throw L"物质格式错误，首尾应有[]";
            begin++;
            end--;
            static const std::wregex split_reg(L"·"), num_reg(L"^(\\d*)");
            static const std::wsregex_token_iterator it_end;
            for (std::wsregex_token_iterator it(begin, end, split_reg, -1); it != it_end; it++) {
                std::regex_search(it->first, it->second, match, num_reg);
                const int num = match[1].length() ? std::stoi(std::wstring(match[1].first, match[1].second)) : 1;
                if (match[1].second == it->second)throw L"物质格式错误，不能为空";
                for (const auto& [elem, count] : dispose(match[1].second, it->second))
                    elements[elem] += num * count;
            }
        }
        if (cnum != 0)elements.emplace(-1, cnum);
        // 将表达式 html 化 — 使用安全构造避免在原字符串中插入导致索引错误
        {
            std::wstring formatted;
            formatted.reserve(html.size() + 16);
            for (size_t i = 0; i < html.size(); ) {
                wchar_t ch = html[i];
                if (i > 0 && iswdigit(ch) && html[i - 1] != L'·') {
                    formatted += L"<sub>";
                    size_t j = i;
                    while (j < html.size() && iswdigit(html[j])) {
                        formatted.push_back(html[j]);
                        ++j;
                    }
                    formatted += L"</sub>";
                    i = j;
                } else {
                    formatted.push_back(ch);
                    ++i;
                }
            }
            html = std::move(formatted);
        }
        if (cnum) {
            if (abs(cnum) == 1)  html += L"<sup>" + std::wstring(cnum < 0 ? L"-" : L"+") + L"</sup>";
            else  html += L"<sup>" + std::to_wstring(std::abs(cnum)) + (cnum < 0 ? L"-" : L"+") + L"</sup>";
        }
        if (has_dot)html = L'[' + html + L']';
        if (has_state)html += state;
    }

    [[nodiscard]] bool search() {//查询txt文件找熵焓
        if (formula.empty())return false;
        static std::unordered_map<std::wstring, std::pair<double, double>> datas;//物质 H S
        if (datas.empty()) {
            std::filesystem::path data_path = std::filesystem::current_path() / "datas.txt";
            std::wifstream input(data_path);
            if (!input.is_open() || !std::filesystem::exists(data_path)) throw std::wstring(std::wstring(L"datas.txt未找到: ") + data_path.wstring());
            std::wstring line;
            std::wregex reg(L"(.+?)\t(.+?)\t(.+?)");
            std::wsmatch match;
            while (std::getline(input, line)) {
                if (!std::regex_match(line, match, reg))throw std::wstring(L"datas.txt格式错误");
                datas.emplace(match[1], std::make_pair(std::stod(std::wstring(match[2].first, match[2].second)), std::stod(std::wstring(match[3].first, match[3].second))));
            }
        }
        decltype(datas)::const_iterator it = datas.find(formula);
        if (it == datas.cend())return false;
        h = it->second.first;
        s = it->second.second;
        return true;
    }

    inline substance(const substance&)noexcept = default;
    inline substance(substance&&)noexcept = default;
    inline ~substance() noexcept = default;
};