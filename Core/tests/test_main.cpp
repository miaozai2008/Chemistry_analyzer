#include "test_framework.hpp"

// 测试入口：执行所有通过 CHEM_TEST 宏自动注册的单元与集成测试用例。
int main() {
    return chem::test::run_all();
}
