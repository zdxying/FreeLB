# xcore MemoryPool design

Status: current as of 2026-10-31 | Exit: obsolete when `MemoryPool` is replaced or its allocation/reclamation policy changes.

`xcore::MemoryPool` is a single-threaded pool allocator for frequently created temporary objects;
it trades bounded retained memory for fast, cache-friendly reuse.

- Requests up to 1 MB round up to one of 18 power-of-two classes (8 B … 1 MB). Each class owns
  super blocks split into equal chunks targeting ~64 KB; free chunks form an intrusive free list
  (the link lives in the chunk), so there is no per-chunk metadata.
- A big request (>1 MB, or over-aligned) gets one aligned `operator new`; freed big blocks stay on
  `_big_free` for reuse at equal-or-smaller size. `shrink()` and
  `set_auto_release_threshold(bytes)` return memory to the OS.
- Alignment is folded into class selection, not stored in headers.
- Region lookup is a binary search over sorted bases with a last-touched hint.
- `PoolAllocator<T>` adapts the pool to the standard allocator interface; `MemoryPoolTracker`
  records per-scope totals only under `MEMPOOL_TRACK`, which xcore defines only for `DEBUG=1`.
  FreeLB links the release library, so tracking is off by default.

No memory-pool benchmark exists in this tree, so these are code-level claims.
Rejected: returning fully free super blocks to the OS immediately — repeated alloc/free would
thrash `mmap`/`munmap`; blocks are retired for reuse and released explicitly.

The implementation and all allocation/reclamation details are in `memoryPool.cpp` /
`memoryPool.h`.
