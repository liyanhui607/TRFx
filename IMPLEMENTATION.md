# Implementation notes

## Function-name mapping: TRF 4.10.0 → TRFx

The manuscript uses the TRF 4.10.0 function names throughout, including for the four steps of the redundancy-filtering stage. The corresponding symbols in the TRFx source are:

| Manuscript / TRF 4.10.0 | TRFx source | Change |
|---|---|---|
| `narrowbandwrap` | `narrowband_wrap` | rename only |
| `GetTopPeriods` | `get_top_periods` | rename only |
| `TRFClean` | — (no separate function) | its four list-processing steps are expanded in place at the call site, in the same order |
| `RemoveBySize` | `remove_by_size` | rename; first of the four steps (§2.5.1) |
| `SortByIndex` | `sort_by_index` | rename; bubble sort replaced by a linear-time stable sort |
| `RemoveRedundancy` | `remove_redundancy` | rename; floating-point division replaced by an integer comparison |
| `SortByCount` | `sort_by_count` | rename; bubble sort replaced by a linear-time stable sort |
