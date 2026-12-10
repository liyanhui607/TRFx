# Licenses and Copyright Notices

This project incorporates code from the **Tandem Repeats Finder (TRF)** and from **klib / kseq.h**. At the request of the user, all comments were removed from the source files and the code files are kept comment-free. The copyright and license notices that originally appeared at the top of four source files were therefore removed from the code, and their **complete, verbatim text is preserved in this file** and distributed with the project, in order to satisfy the attribution and text-inclusion requirements of AGPL-3.0 and the MIT License.

> This file and `COPYING` must be distributed together with the source code. Do not remove them from any distribution package.

## Attribution Summary

| Original file | License | Copyright holder | Lines in original notice |
|---|---|---|---:|
| `tr30dat.c` | GNU Affero General Public License v3 **or later** | Copyright (C) 1999-2020 Gary Benson | 19 |
| `tr30dat.h` | GNU Affero General Public License v3 **or later** | Copyright (C) 1999-2020 Gary Benson | 17 |
| `trfrun.h` | GNU Affero General Public License v3 **or later** | Copyright (C) 1999-2020 Gary Benson | 19 |
| `kseq.h` | The MIT License | `Copyright (c) 2008, 2009, 2011 Attractive Chaos <attractor@live.co.uk>` | 24 |

Notes:

- The three AGPL notices carry the same terms. The notices in `tr30dat.c` and `trfrun.h` are byte-for-byte identical (including two blank lines); `tr30dat.h` contains the same notice in a compact layout (without those two blank lines). All three are reproduced verbatim below on a per-file basis.
- The header comment of `kseq.h` is the **full text of the MIT License** (including its conditions and warranty disclaimer), not a summary. Section 4 below therefore satisfies the MIT requirement to include the copyright notice and the permission notice in all copies.
- The **full AGPL-3.0 license text** is provided in `COPYING` in this directory (taken from the SPDX official license text, `AGPL-3.0-or-later.txt`; it contains sections 0-17, END OF TERMS AND CONDITIONS, and the "How to Apply These Terms to Your New Programs" appendix). The same text is published by the FSF at the link below.

## Notice of Modifications

The source code in this project has been modified as follows (2026-11-09). All changes are **non-functional**:

- Unified function and variable naming to snake_case; corrected declaration style (explicit `(void)` parameter lists, storage-class ordering, function prototypes).
- Removed unreachable code: dead `#if WEIGHTCONSENSUS` branch, dead two-level alignment-cache branches in `narrowband_wrap`, the unused `align_cache_t` data structure and its field / initialization / dead reference sites, unused declarations.
- Removed all comments and commented-out code from the 12 source files.
- Applied strict compiler-warning cleanup with no output change: added `const` to two message functions, gave internal functions internal linkage, removed unused macros / variables / dead functions, and fixed signedness and variable-shadowing warnings.
- Replaced four unbounded `sprintf` calls used to build output file names with bounds-checked `snprintf` (a security fix; behavior is unchanged for paths that fit, and overly long paths now produce an explicit error instead of a buffer overflow).
- Applied the Group C architectural refactor: source files are no longer included into other source files; `trfrun.h` now contains declarations only and its implementations live in `trfrun.c`; new `misc.h`, `kthread.h` and `trf_gpu.h` headers hold cross-module declarations; the lowercase `max` / `min` / `max3` / `max4` helpers were renamed with a project prefix; leading indentation was normalized. All function bodies are unchanged and program output is identical.
- Added the project Makefile to both delivery packages, adapted only where the translation-unit layout or the CUDA source filename required it; build configuration and program output are unchanged.
- Applied the output-neutral group-D fixes: corrected the reported sequence length in `remove_spaces()`, and added return-value checks for CUDA runtime calls and for `malloc` / `calloc` / `realloc` in project files. Items that would change stderr output (removing the per-sequence debug line, restoring the empty debug-message function) were deferred at that time and are applied in Round 18.
- Applied the Round 17 cleanup: fixed two stray space-indented lines, parenthesized the ternary maximum macro arguments, removed the unused CUDA index-initialization chain and an unused list type / struct field, made library includes explicit, guarded a list tail pointer, removed the ineffective -DNO_GPU define, unified the period-count constant into trf_params.h, and fixed the make gpu fallback. Program output for supported inputs is unchanged.
- Applied the Round 18 changes requested by the user: make gpu now prints an explicit message that no GPU was found and a CPU-only build was provided; the per-sequence seq_name debug line and its unused variables were removed; trf_message() was restored to emit its 89 debug messages. stdout and generated files are unchanged, stderr changes as authorized.
- Applied the Round 19 change requested by the user: trf_message() is an empty implementation again and the gpu_min_pattern_len debug line was removed, so ACGTcount, Found at i and gpu_min_pattern_len lines no longer appear on stderr. stdout, generated files and exit codes are unchanged.
- Applied the Round 20 change requested by the user: removed the "full version" startup line from stderr, leaving exactly four startup lines. stdout, generated files and exit codes are unchanged.
- Applied the Round 21 header cleanup: added map.h for map.c, moved the three init_* declarations into tr30dat.h, and returned trfx.h to a pure type-definition header. Function bodies, build configuration and program output are unchanged.
- Applied the Round 22 naming and formatting re-audit: split seven concatenated lowercase variable / parameter / field names, normalized the indentation of nine trf_opt_t fields, and wrapped four overlong debug calls. No function was renamed; program output is unchanged.

Algorithm logic and program output for supported invocations are unchanged; this was verified by comparing the output of binaries built before and after each round of changes over multiple inputs and option combinations.

Under section 5 of AGPL-3.0, modified files should carry prominent notices. Because the code files are kept comment-free as requested, that notice is recorded here instead. If the source code is modified further, please update this section accordingly.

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
- klib (upstream of `kseq.h`): <https://github.com/attractivechaos/klib>
