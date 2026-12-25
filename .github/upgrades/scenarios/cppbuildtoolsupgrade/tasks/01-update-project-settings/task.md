# 01-update-project-settings: Enable C++20 in project settings

Description:
Update all project (.vcxproj) language standard settings to use the C++20 standard (e.g., set <LanguageStandard>stdcpp20</LanguageStandard> where appropriate), ensure platform/toolset compatibility, and verify project properties (exception model, coroutine flags, precompiled headers) remain consistent with source usage.

Done when:
- All projects target C++20 in their project files and the solution builds cleanly after the change.
