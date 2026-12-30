# Licenses and Copyright Notices

TRFx is distributed under the **GNU Affero General Public License, version 3 or later** (`AGPL-3.0-or-later`). The complete license text is provided in [`COPYING`](COPYING).

This project incorporates code from the **Tandem Repeats Finder (TRF)** (AGPL-3.0-or-later; Copyright (C) 1999-2020 Gary Benson) and from **klib** (the MIT License): `kseq.h`, `kthread.c`, `kthread.h`, and a modified klib-derived batch FASTA/FASTQ reader `bseq.c` / `bseq.h`. The C sources are distributed without inline comments; the copyright and license notices that originally appeared at the top of four upstream files are therefore reproduced **verbatim below** and distributed with the project, satisfying the attribution and text-inclusion requirements of AGPL-3.0 and the MIT License.

> This file and `COPYING` must be distributed together with the source code. Do not remove them from any distribution package.

## Attribution Summary

| Original file | License | Copyright holder | Lines in original notice |
|---|---|---|---:|
| `tr30dat.c` | GNU Affero General Public License v3 **or later** | Copyright (C) 1999-2020 Gary Benson | 19 |
| `tr30dat.h` | GNU Affero General Public License v3 **or later** | Copyright (C) 1999-2020 Gary Benson | 17 |
| `trfrun.h` | GNU Affero General Public License v3 **or later** | Copyright (C) 1999-2020 Gary Benson | 19 |
| `kseq.h` | The MIT License | `Copyright (c) 2008, 2009, 2011 Attractive Chaos <attractor@live.co.uk>` | 24 |
| `kthread.c`, `kthread.h` | The MIT License (klib) | Attractive Chaos <attractor@live.co.uk> | no header notice in upstream |

Notes:

- The three AGPL notices carry the same terms. The notices in `tr30dat.c` and `trfrun.h` are byte-for-byte identical (including two blank lines); `tr30dat.h` contains the same notice in a compact layout (without those two blank lines). All three are reproduced verbatim below on a per-file basis.
- The header comment of `kseq.h` is the **full text of the MIT License** (including its conditions and warranty disclaimer), not a summary. Section 4 below therefore satisfies the MIT requirement to include the copyright notice and the permission notice in all copies. `kthread.c` and `kthread.h` are also klib components under the same MIT License; upstream carries no per-file header notice, so the notice reproduced in Section 4 covers them as well. `bseq.c` and `bseq.h` are the klib-derived batch reader built on `kseq.h`, with project modifications.
- The **full AGPL-3.0 license text** is provided in `COPYING` in this directory (taken from the SPDX official license text, `AGPL-3.0-or-later.txt`; it contains sections 0-17, END OF TERMS AND CONDITIONS, and the "How to Apply These Terms to Your New Programs" appendix). The same text is published by the FSF at the link below.

## Notice of Modifications

The TRF-derived source files have been modified as follows. All changes are **output-neutral** for supported invocations: stdout, generated files and exit codes are unchanged; stderr diagnostic lines were consolidated as noted below.

- **Naming and declaration style.** Unified function and variable naming to snake_case; corrected declaration style (explicit `(void)` parameter lists, storage-class ordering, function prototypes); split concatenated lowercase identifiers and normalized indentation.
- **Dead-code removal.** Removed the unreachable `#if WEIGHTCONSENSUS` branch, the two-level alignment-cache branches in `narrowband_wrap`, the unused `align_cache_t` data structure with its fields, initializer and reference sites, unused declarations, the unused CUDA index-initialization chain, unused list types and macros, and the ineffective `-DNO_GPU` define.
- **Comment removal.** Comments and commented-out code were removed from the C sources; all copyright and license notices are preserved verbatim in this file instead.
- **Compiler-warning cleanup.** Added `const` to two message functions, gave internal functions internal linkage, removed unused macros, variables and dead functions, fixed signedness and variable-shadowing warnings, parenthesized ternary maximum macro arguments, made library includes explicit and guarded a list tail pointer. No output change.
- **Bounds-checked output paths.** Replaced four unbounded `sprintf` calls used to build output file names with `snprintf`. Behavior is unchanged for paths that fit; overly long paths now produce an explicit error instead of a buffer overflow.
- **Translation-unit layout.** Source files no longer include other source files; `trfrun.h` holds declarations only and its implementations live in `trfrun.c`; `misc.h`, `kthread.h`, `map.h` and `trf_gpu.h` hold cross-module declarations; the `max` / `min` / `max3` / `max4` helpers were renamed with a project prefix; the period-count constant was unified into `trf_params.h`. All function bodies are unchanged.
- **Build system.** A project `Makefile` is provided. It builds at `-O2` by default, auto-detects CUDA availability and falls back to a CPU-only build; `make gpu` reports explicitly when no GPU toolkit is found. Build configuration and program output are unchanged.
- **Robustness checks.** Corrected the reported sequence length in `remove_spaces()` and added return-value checks for CUDA runtime calls and for `malloc` / `calloc` / `realloc` in project files.
- **Diagnostic output.** The startup banner, the per-sequence debug line and the internal debug-message function were consolidated: the message function is a no-op and stderr carries a fixed set of startup lines. stdout, generated files and exit codes are unchanged.
- **Header organisation.** Added `map.h` for `map.c`, moved the three `init_*` declarations into `tr30dat.h`, and reduced `trfx.h` to a pure type-definition header. Function bodies, build configuration and program output are unchanged.

### The klib-derived files

The klib-derived files have also been modified. `kseq.h`, `kthread.c` and `kthread.h` were reduced to their implementation (comments and commented-out code removed), and `kthread.c` allocates its worker arrays on the stack and no longer keeps a single-thread fast path. In `bseq.c` and `bseq.h`, the batch reader built on `kseq.h` was modified to reconstruct the full FASTA header from the name and comment fields, to normalise sequence letters and to check allocation results. These changes make the header lines of the TRF-native `.dat`, `.mask` and `.ngs` files agree with TRF 4.10.0; they are not covered by the output-neutrality statement above, which concerns the TRF-derived files only. The MIT License does not require a prominent notice of modifications; this section records them voluntarily. The requirements of section 5 of AGPL-3.0 are addressed by the preceding paragraph.

Output equivalence was verified by comparing the annotation files produced by successive builds across multiple inputs and option combinations.

Under section 5 of AGPL-3.0, modified files should carry prominent notices. Because the source files are distributed without inline comments, that notice is recorded here instead. If the source code is modified further, please update this section accordingly.

---

## 1. Original notice from `tr30dat.c`

```c
/*
Tandem Repeats Finder
Copyright (C) 1999-2020 Gary Benson

This file is part of the Tandem Repeats Finder (TRF) program.

TRF is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

TRF is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See
the GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public
License along with TRF.  If not, see <https://www.gnu.org/licenses/>.
*/
```

## 2. Original notice from `tr30dat.h`

```c
/*
Tandem Repeats Finder
Copyright (C) 1999-2020 Gary Benson
This file is part of the Tandem Repeats Finder (TRF) program.
TRF is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

TRF is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See
the GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public
License along with TRF.  If not, see <https://www.gnu.org/licenses/>.
*/
```

## 3. Original notice from `trfrun.h`

```c
/*
Tandem Repeats Finder
Copyright (C) 1999-2020 Gary Benson

This file is part of the Tandem Repeats Finder (TRF) program.

TRF is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

TRF is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See
the GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public
License along with TRF.  If not, see <https://www.gnu.org/licenses/>.
*/
```

## 4. Original notice and full MIT License from `kseq.h`

```c
/* The MIT License

   Copyright (c) 2008, 2009, 2011 Attractive Chaos <attractor@live.co.uk>

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.
*/
```

---

## Official Links

- GNU Affero General Public License v3: <https://www.gnu.org/licenses/agpl-3.0.txt>
- SPDX license text data: <https://github.com/spdx/license-list-data/tree/main/text>
- klib (upstream of `kseq.h`, `kthread.c` and `kthread.h`): <https://github.com/attractivechaos/klib>
