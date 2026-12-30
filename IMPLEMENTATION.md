# Implementation notes

## Function-name mapping: TRF 4.10.0 → TRFx

The manuscript uses the TRF 4.10.0 function names throughout, including for the four steps of the redundancy-filtering stage. The corresponding symbols in the TRFx source are:

| Manuscript / TRF 4.10.0 | TRFx source | Change |
|---|---|---|
| `GetTopPeriods` | `get_top_periods` | rename; index-linked history replaced by a dense occurrence table, with a period-result cache at the call site and an optional GPU histogram kernel (`trf_gpu.cu`) that returns the same candidate periods (§2.3) |
| `narrowbandwrap` | `narrowband_wrap` | rename; implementation-level rewrite of how each row of the banded recurrence is evaluated, for periods above `SMALLDISTANCE` (§2.4.2) |
| `newwrap` | `new_wrap` | rename; full-width DP evaluated from flattened `diag` / `up` / `pbuf` arrays for periods at or below `SMALLDISTANCE`, with no band re-centring; TRF's intermediate forward scan is omitted because its results are unused by the accurate-alignment pass (§2.4) |
| `TRFClean` | — (no separate function) | its four list-processing steps are expanded in place at the call site, in the same order |
| `RemoveBySize` | `remove_by_size` | rename; first of the four steps (§2.5.1) |
| `SortByIndex` | `sort_by_index` | rename; bubble sort replaced by a stable array-based sort (ordered-input skip, insertion sort for short lists, radix sort otherwise; stable merge-sort fallback) |
| `RemoveRedundancy` | `remove_redundancy` | rename; floating-point divisions for the two intervals replaced by integer comparisons, and pointer-to-pointer bookkeeping (`ipp`, `jpp`) in place of hand-maintained predecessors |
| `SortByCount` | `sort_by_count` | rename; bubble sort replaced by a stable array-based sort with the same three branches and fallback as `sort_by_index` |
