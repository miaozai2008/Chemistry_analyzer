#pragma once

#include <cmath>
#include <exception>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace chem::test {

// ============================================================================
// 零第三方依赖轻量级测试框架
// ----------------------------------------------------------------------------
// 原理：
// 利用静态对象的构造期自注册（Static Initialization Auto-Registration），
// 每个 CHEM_TEST(name) 宏自动把测试函数注册到全局函数表 registry() 中，
// main() 只需调用 run_all() 即可自动发现并执行所有测试文件里的用例。
// ============================================================================

struct TestCase {
    std::string name;
    std::function<void()> fn;
};

// Meyer's Singleton：函数内局部静态变量保证在首次访问前已完成初始化，规避跨文件静态初始化顺序灾难。
inline std::vector<TestCase>& registry() {
    static std::vector<TestCase> cases;
    return cases;
}

struct Registrar {
    Registrar(std::string name, std::function<void()> fn) {
        registry().push_back(TestCase{std::move(name), std::move(fn)});
    }
};

class AssertionError final : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

inline void fail(const char* expr, const char* file, int line) {
    std::ostringstream oss;
    oss << file << ":" << line << ": assertion failed: " << expr;
    throw AssertionError(oss.str());
}

inline int run_all() {
    int passed = 0;
    int failed = 0;
    for (const auto& tc : registry()) {
        try {
            tc.fn();
            ++passed;
            std::cout << "[PASS] " << tc.name << '\n';
        } catch (const std::exception& ex) {
            ++failed;
            std::cerr << "[FAIL] " << tc.name << " -> " << ex.what() << '\n';
        } catch (...) {
            ++failed;
            std::cerr << "[FAIL] " << tc.name << " -> unknown exception\n";
        }
    }
    std::cout << "\nSummary: " << passed << " passed, " << failed << " failed.\n";
    return failed == 0 ? 0 : 1;
}

} // namespace chem::test

#define CHEM_TEST(name)                                                               \
    static void chem_test_fn_##name();                                                \
    static const ::chem::test::Registrar chem_test_reg_##name(#name, chem_test_fn_##name); \
    static void chem_test_fn_##name()

#define CHEM_EXPECT(expr)                                                             \
    do {                                                                              \
        if (!(expr)) {                                                                \
            ::chem::test::fail(#expr, __FILE__, __LINE__);                            \
        }                                                                             \
    } while (false)

#define CHEM_EXPECT_NEAR(a, b, eps)                                                   \
    do {                                                                              \
        if (std::abs((a) - (b)) > (eps)) {                                            \
            ::chem::test::fail("abs(" #a " - " #b ") <= " #eps, __FILE__, __LINE__);  \
        }                                                                             \
    } while (false)
