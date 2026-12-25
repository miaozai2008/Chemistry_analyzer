#pragma once

#include <string>
#include <string_view>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace chem::app {

// ============================================================================
// 操作系统编码适配层（严格隔离在 app 进程边界）
// ----------------------------------------------------------------------------
// 架构要点：
// 核心库（chemistry_core）全链路只处理跨平台的 UTF-8 std::string，
// 绝不包含 <windows.h> 或 locale("zh_CN")。
// 仅在进程出入口处做一次“系统本地代码页 (ACP/GBK) <-> UTF-8”转换，
// 既保持了核心业务纯净，又无缝兼容旧 Qt 前端 QProcess 的 toLocal8Bit()/QStringDecoder::System 协议。
// ============================================================================

inline std::string local_to_utf8(std::string_view local_text) {
#ifdef _WIN32
    if (local_text.empty()) {
        return {};
    }
    const int wide_len = MultiByteToWideChar(
        CP_ACP, 0, local_text.data(), static_cast<int>(local_text.size()), nullptr, 0);
    if (wide_len <= 0) {
        return std::string(local_text);
    }
    std::wstring wide(static_cast<std::size_t>(wide_len), L'\0');
    MultiByteToWideChar(
        CP_ACP, 0, local_text.data(), static_cast<int>(local_text.size()), wide.data(), wide_len);

    const int utf8_len = WideCharToMultiByte(
        CP_UTF8, 0, wide.data(), wide_len, nullptr, 0, nullptr, nullptr);
    if (utf8_len <= 0) {
        return std::string(local_text);
    }
    std::string utf8(static_cast<std::size_t>(utf8_len), '\0');
    WideCharToMultiByte(
        CP_UTF8, 0, wide.data(), wide_len, utf8.data(), utf8_len, nullptr, nullptr);
    return utf8;
#else
    return std::string(local_text);
#endif
}

inline std::string utf8_to_local(std::string_view utf8_text) {
#ifdef _WIN32
    if (utf8_text.empty()) {
        return {};
    }
    const int wide_len = MultiByteToWideChar(
        CP_UTF8, 0, utf8_text.data(), static_cast<int>(utf8_text.size()), nullptr, 0);
    if (wide_len <= 0) {
        return std::string(utf8_text);
    }
    std::wstring wide(static_cast<std::size_t>(wide_len), L'\0');
    MultiByteToWideChar(
        CP_UTF8, 0, utf8_text.data(), static_cast<int>(utf8_text.size()), wide.data(), wide_len);

    const int local_len = WideCharToMultiByte(
        CP_ACP, 0, wide.data(), wide_len, nullptr, 0, nullptr, nullptr);
    if (local_len <= 0) {
        return std::string(utf8_text);
    }
    std::string local(static_cast<std::size_t>(local_len), '\0');
    WideCharToMultiByte(
        CP_ACP, 0, wide.data(), wide_len, local.data(), local_len, nullptr, nullptr);
    return local;
#else
    return std::string(utf8_text);
#endif
}

} // namespace chem::app
