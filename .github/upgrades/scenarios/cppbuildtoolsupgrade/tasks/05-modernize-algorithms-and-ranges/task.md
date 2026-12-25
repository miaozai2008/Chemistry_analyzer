# 05-modernize-algorithms-and-ranges: Use algorithms and ranges where beneficial

Description:
Replace manual loops and hand-rolled algorithms with std::ranges/std::views and standard algorithms (std::transform, std::erase_if, etc.) when doing so improves clarity and correctness without large rewrites.

Done when:
- Selected sites are modernized, compile, and unit behavior preserved.
