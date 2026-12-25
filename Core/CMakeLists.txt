cmake_minimum_required(VERSION 3.20)
project(ChemistryAnalyzerCore LANGUAGES CXX)

# 统一强制使用标准 C++20，并关闭编译器专有扩展（保证跨编译器可移植性）。
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ============================================================================
# 目标 1：chemistry_core（静态库）
# 现代 CMake 推荐“面向目标（Target-based）”的模块化拆分：
# 将纯业务逻辑编译为独立静态库，供命令行程序、单元测试乃至未来的 GUI/Web 后端复用。
# ============================================================================
add_library(chemistry_core STATIC
    src/domain/element.cpp
    src/domain/substance.cpp
    src/domain/thermodynamics.cpp
    src/parsing/formula_parser.cpp
    src/parsing/equation_parser.cpp
    src/balancing/nullspace_balancer.cpp
    src/infrastructure/file_thermo_repository.cpp
    src/infrastructure/memory_thermo_repository.cpp
    src/application/reaction_analyzer.cpp
    src/presentation/html_formatter.cpp
    src/presentation/text_formatter.cpp
)

# PUBLIC 修饰头文件路径与编译特性，所有链接 chemistry_core 的下游目标会自动继承这些设置。
target_include_directories(chemistry_core
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_compile_features(chemistry_core PUBLIC cxx_std_20)

# 开启高警告级别与严格标准一致性（/W4 /permissive- /utf-8），尽早在编译期暴露隐患。
if(MSVC)
    target_compile_options(chemistry_core PUBLIC /W4 /permissive- /utf-8)
else()
    target_compile_options(chemistry_core PUBLIC -Wall -Wextra -Wpedantic)
endif()

# ============================================================================
# 目标 2：Core（可执行文件 / Composition Root）
# ============================================================================
add_executable(Core
    app/main.cpp
)

target_link_libraries(Core PRIVATE chemistry_core)

# 构建完成后自动同步 datas.txt 到可执行文件目录，确保开箱即用。
add_custom_command(TARGET Core POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_SOURCE_DIR}/datas.txt"
        "$<TARGET_FILE_DIR:Core>/datas.txt"
)

# ============================================================================
# 目标 3：core_tests（零第三方依赖单元与集成测试，接入 CTest）
# ============================================================================
include(CTest)
if(BUILD_TESTING)
    add_executable(core_tests
        tests/test_main.cpp
        tests/test_math.cpp
        tests/test_parsing.cpp
        tests/test_balancing.cpp
        tests/test_thermodynamics.cpp
        tests/test_analyzer_and_formatting.cpp
    )

    target_link_libraries(core_tests PRIVATE chemistry_core)
    target_compile_definitions(core_tests PRIVATE
        CHEM_TEST_DATA_PATH="${CMAKE_CURRENT_SOURCE_DIR}/datas.txt"
    )

    add_test(NAME chemistry_core_tests COMMAND core_tests)
endif()
