# 03-refactor-core-substance: Modernize Core\substance.h and related implementation

Description:
Refactor the substance class/struct to use C++20 idioms: strong typing, default member initializers, explicit constructors, rule-of-zero (use smart pointers instead of raw where ownership is needed), replace C-style arrays with std::vector/std::array, and prefer std::string_view for parameter passing where lifetime permits.

Done when:
- Core\substance.h and corresponding .cpp (if any) compile without errors and unit scenarios that exercise substance behavior still build.
