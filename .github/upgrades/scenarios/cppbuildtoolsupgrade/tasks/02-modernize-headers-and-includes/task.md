# 02-modernize-headers-and-includes: Clean up headers and include patterns

Description:
Normalize header guards (prefer #pragma once), replace legacy C headers with <cstdint>, <cstdlib> where appropriate, use <string_view> for non-owning string parameters, and reduce unnecessary transitive includes (forward-declare where feasible).

Done when:
- Key headers (including Core\substance.h) are modernized with clear include semantics and the build remains clean.
