# C++ Build Tools Upgrade - Plan

## Overview

**Target**: Modernize the Chemistry_analyzer solution's C++ codebase to C++20 idioms and language features.
**Scope**: Small-to-medium codebase (single solution). Focus on modernizing project settings, core headers, and key modules (Core\substance.h and closely-related files). This is a semantic modernization (refactor and idiomatic improvements) rather than build-fix work.

## Tasks

### 01-update-project-settings: Enable C++20 in project settings

Description:
Update all project (.vcxproj) language standard settings to use the C++20 standard (e.g., set <LanguageStandard>stdcpp20</LanguageStandard> where appropriate), ensure platform/toolset compatibility, and verify project properties (exception model, coroutine flags, precompiled headers) remain consistent with source usage.

Done when:
- All projects target C++20 in their project files and the solution builds cleanly after the change.

---

### 02-modernize-headers-and-includes: Clean up headers and include patterns

Description:
Normalize header guards (prefer #pragma once), replace legacy C headers with <cstdint>, <cstdlib> where appropriate, use <string_view> for non-owning string parameters, and reduce unnecessary transitive includes (forward-declare where feasible).

Done when:
- Key headers (including Core\substance.h) are modernized with clear include semantics and the build remains clean.

---

### 03-refactor-core-substance: Modernize Core\substance.h and related implementation

Description:
Refactor the substance class/struct to use C++20 idioms: strong typing, default member initializers, explicit constructors, rule-of-zero (use smart pointers instead of raw where ownership is needed), replace C-style arrays with std::vector/std::array, and prefer std::string_view for parameter passing where lifetime permits.

Done when:
- Core\substance.h and corresponding .cpp (if any) compile without errors and unit scenarios that exercise substance behavior still build.

---

### 04-adopt-std-filesystem-and-paths: Replace ad-hoc file/path code

Description:
Replace custom file/path handling with std::filesystem where applicable, update code to use std::filesystem::path, and adapt serialization/load/save code accordingly.

Done when:
- Code using file paths compiles and basic file operations behave as before.

---

### 05-modernize-algorithms-and-ranges: Use algorithms and ranges where beneficial

Description:
Replace manual loops and hand-rolled algorithms with std::ranges/std::views and standard algorithms (std::transform, std::erase_if, etc.) when doing so improves clarity and correctness without large rewrites.

Done when:
- Selected sites are modernized, compile, and unit behavior preserved.

---

### 06-constexpr-and-compile-time-improvements

Description:
Convert pure computation functions and constant expressions to constexpr/constinit where safe to enable better compile-time guarantees and potential performance improvement.

Done when:
- Functions marked constexpr compile under C++20 and tests pass.

---

### 07-static-analysis-and-warnings: Clean remaining warnings and run static checks

Description:
Resolve any warnings introduced or revealed by C++20, run a local static analysis/linter where available, and ensure no new warnings are introduced by our changes.

Done when:
- Solution builds with zero warnings (for modified projects) and static analysis flags do not report new critical issues.

---

### 08-integration-rebuild-and-validation

Description:
Perform full rebuilds after each major task group, validate program runs on basic sample inputs, and ensure no runtime regressions introduced by refactors.

Done when:
- Final full rebuild passes and smoke-run (if applicable) behaves as expected.
