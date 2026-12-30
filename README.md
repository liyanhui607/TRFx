# TRFx

TRFx is a faster implementation of [Tandem Repeats Finder (TRF 4.10.0)](https://github.com/Benson-Genomics-Lab/TRF). Given the same FASTA and the same parameter set, the two programs write byte-identical annotation files.

The speed-up comes only from semantics-preserving rewrites of three hotspot functions, from parallelism across whole sequences, and from an optional GPU histogram kernel. No evaluation of a candidate period is removed; only its cost and which worker performs it change.

This matters because TRF is used as a component: downstream tools invoke it, parse its output format, or run a second TRF pass explicitly. Coordinates, period size, consensus, copy number, score and file layout are all part of that contract, so a byte-for-byte `diff` is the check we require.

---

## Requirements

- GCC, GNU make, zlib (`-lz`), pthreads (`-lpthread`), libm.
- Optional: an NVIDIA driver plus the CUDA toolkit (`nvcc`, CUDA headers, `libcudart`). GPU support is detected at build time; when it is absent, a CPU-only build (`TRFx-CPU`) is produced that emits exactly the same annotation files.
- A server-class machine: peak resident memory reached 83.3 GB at 16 threads in our runs. Reduce `-t` on machines with less RAM.

No GPU is required to build or run TRFx.

---

## Build

```bash
make            # -O2; this is the configuration used for every figure in the manuscript
make cpu        # force a CPU-only build
make gpu        # request the GPU build; falls back to CPU-only if detection fails
make opt        # -O3 -march=native; faster, NOT the paper configuration
make info       # show compiler flags and CUDA detection results
make gpu-info   # GPU diagnosis
make test       # smoke test on a tiny synthetic FASTA (not a paper measurement)
make clean
make install    # copy trfx to /usr/local/bin
```

All source files and the `Makefile` are in the repository root; run `make` in that directory. The default `-O2` build (`CC = gcc`, `OPTFLAGS ?= -O2`) is the configuration used for every measurement in the manuscript, taken on Ubuntu 20.04.6 LTS with GCC 9.4.0, GNU Make 4.2.1 and CUDA 12.8.

---

## Usage

```
trfx [options] <in.fa>
```

Run `./trfx` with no arguments to print the full option list. The defaults are the MP 500 parameter set used in the manuscript: match 2, mismatch 7, indel 7, PM 80, PI 10, minscore 30, MaxPeriod 500, `-l 12` (expected maximum repeat length 12 million bases), and 8 threads.

| Option | Meaning | Default |
|---|---|---|
| `-a` / `-A` | matching weight | 2 |
| `-b` / `-B` | mismatching penalty | 7 |
| `-g` / `-G` | indel penalty | 7 |
| `-k` / `-K` | match probability (75 or 80) | 80 |
| `-i` / `-I` | indel probability (10 or 20) | 10 |
| `-s` / `-S` | minimum alignment score to report | 30 |
| `-p` / `-P` | maximum period size, 1–2000 | 500 |
| `-l` / `-L` | maximum TR length expected, in millions | 12 |
| `-t` / `-T` | number of threads | 8 |
| `-Z` / `-z` | pattern-length threshold for GPU offloading, in bp | 4000 |
| `-d` / `-m` / `-n` | also write the TRF-native `.dat` / `.mask` / `.ngs` files | off |
| `-r` | do not eliminate redundancy | off |
| `-v` | print version | — |

The default output is BED, with columns:

```
ctg  start  end  period  copyNum  fracMatch  fracGap  score  entropy  pattern
```

(The pattern length may differ from the period.) With `-n`, TRF's NGS format is written as well:

```
start  end  period  copyNum  patLen  %Match  %Gap  score  %A  %C  %G  %T  entropy  pattern  seq
```

`-d`, `-m` and `-n` write the three TRF-native files; their names and the byte-for-byte check are given in TRF-native output files below.

**Examples**:

```bash
# MP 500 — no options needed (default parameter set, 8 threads)
./trfx assembly.fa

# MP 2000
./trfx -p 2000 assembly.fa

# 16 threads, MP 500, with all TRF-native outputs for a diff
./trfx -t 16 -d -m -n assembly.fa

# CPU-only build (build once with `make cpu`, then run as usual)
./trfx -t 16 assembly.fa
```

For a quick first run, the [`test/cmd`](test/cmd) script in the `test/` directory builds TRFx and runs a bundled example in one step:

```bash
cd test
bash cmd
```

It cleans and rebuilds (`make clean`, then `make` in the repository root), then runs the bundled `input.fasta` (a small chrM sequence) with the MP 500 parameter set at 8 threads. BED goes to `test/output.bed` and `-d -m -n` also produce the three TRF-native files described below. No separate `make` is needed beforehand; edit the single `cmd` file to try your own FASTA or parameter set.

---

## TRF-native output files

BED is written by default, to standard output; redirect it if you want a file. To also write the three TRF 4.10.0-native files, pass `-d` (`.dat`), `-m` (`.mask`) and `-n` (`.ngs`):

```bash
./trfx -d -m -n assembly.fa
```

The three files are named from the input file and the seven-number parameter string, in the same way as TRF 4.10.0:

```
assembly.fa.2.7.7.80.10.30.500.dat
assembly.fa.2.7.7.80.10.30.500.mask
assembly.fa.2.7.7.80.10.30.500.ngs
```

With `-p 2000` the last number in the string is 2000 instead of 500. Under the parameter sets below, all three are byte-identical to the corresponding TRF 4.10.0 files; the `diff` commands in Output equivalence show how to check them.

---

## Output equivalence

The two parameter sets used throughout are:

```
2 7 7 80 10 30 500  -l 12      (MP 500)
2 7 7 80 10 30 2000 -l 12      (MP 2000)
```

They differ only in MaxPeriod. MP 2000 is the upper limit TRF supports and is required when centromeric satellite repeats are present; MP 500 is the setting in common use in the literature and is also the default of [TRF-mod](https://github.com/lh3/TRF-mod).

To verify equivalence on any input:

```bash
diff trf_output.dat    trfx_output.dat
diff trf_output.mask   trfx_output.mask
diff trf_output.ngs    trfx_output.ngs
diff trfmod_output.bed trfx_output.bed
```

(Replace the placeholders with the files written by the two programs on the same input; the TRFx names are shown above.)

[TRF 4.10.0](https://github.com/Benson-Genomics-Lab/TRF) does not emit BED, so the BED stream is compared against [TRF-mod](https://github.com/lh3/TRF-mod), which retains TRF's algorithm unchanged and adds that output format; run with no arguments on the same input, TRFx and TRF-mod emit the same default BED output.

---

## Performance

All times are end-to-end wall-clock measurements on one machine (2× Intel Xeon Silver 4210R, 256 GB RAM, NVIDIA RTX 3090 24 GB). The comparison is like-for-like: single-threaded TRF against single-threaded TRFx.

The headline result on T2T-CHM13 v2.0 is 5.44× single-threaded at MP 500 (14.70 h → 2.70 h) and 5.75× at MP 2000 (58.57 h → 10.18 h); with sixteen threads the times fall to 0.56 h (26.3× against single-threaded TRF) and 5.38 h (1.89× over its own single-threaded time).

The full six-assembly comparisons are given below. At MP 2000 several inputs show a sharp runtime rise concentrated on a single sequence; because a sequence is never split, that sequence sets the parallel ceiling.

**Whole-assembly runtime on the six assemblies at MP 500 (wall-clock hours).** `TRF` and `TRFx(1)` are single-threaded; `TRFx(16)` uses sixteen threads; `TRFx-CPU(16)` is the 16-thread result on the build without the kernel. Speed-up is `TRF/TRFx(1)`; both use a single CPU thread. At this setting TRF completes all six inputs, including the assembly on which it fails at MP 2000, and the annotation files are byte-identical on all six, hence only one repeat count is listed — the number of records in that file. Wall-clock times are rounded to two decimals.

| Assembly | TRF | TRFx(1) | Speed-up | TRFx(16) | TRFx-CPU(16) | Repeats |
|---|---|---|---|---|---|---|
| T2T-CHM13 v2.0 | 14.70 | 2.70 | 5.44× | 0.56 | 1.20 | 4,473,265 |
| GRCh38, no-alt analysis set | 2.38 | 0.79 | 3.01× | 0.09 | 0.09 | 3,776,752 |
| HG002, maternal | 9.12 | 1.85 | 4.93× | 0.42 | 0.94 | 4,062,653 |
| HG002, paternal | 10.90 | 2.02 | 5.40× | 0.48 | 0.58 | 4,256,843 |
| HG005, maternal | 6.78 | 1.53 | 4.43× | 0.25 | 0.49 | 4,091,771 |
| HG005, paternal | 9.09 | 2.04 | 4.46× | 0.41 | 0.91 | 4,019,028 |

**Whole-assembly runtime on the six assemblies at MP 2000 (wall-clock hours).** The only input excluded from the identity conclusion is HG002 paternal, where TRF returned no output: the count there is TRFx's alone, and no comparison was possible; on the other five inputs the annotation files are byte-identical, hence only one repeat count is listed.

| Assembly | TRF | TRFx(1) | Speed-up | TRFx(16) | TRFx-CPU(16) | Repeats |
|---|---|---|---|---|---|---|
| T2T-CHM13 v2.0 | 58.57 | 10.18 | 5.75× | 5.38 | 5.66 | 4,474,941 |
| GRCh38, no-alt analysis set | 92.65 | 17.62 | 5.26× | 16.67 | 17.12 | 3,778,047 |
| HG002, maternal | 12.94 | 2.78 | 4.65× | 0.54 | 1.08 | 4,064,118 |
| HG002, paternal | aborted at 46.13 h | 12.14 | > 3.80× | 9.47 | 9.93 | 4,258,353 |
| HG005, maternal | 13.72 | 3.04 | 4.51× | 0.73 | 0.75 | 4,093,002 |
| HG005, paternal | 12.30 | 2.80 | 4.39× | 0.53 | 1.06 | 4,020,272 |

Profiling attributes 94.02–96.66 % of runtime to `GetTopPeriods`, `narrowbandwrap` and `TRFClean`, addressed respectively by a dense occurrence table with an optional GPU histogram kernel, a semantics-preserving rewrite of the banded recurrence, and stable array-based sorts in place of two quadratic ones.

### What the GPU kernel contributes

The two builds differ by one compilation flag and emit identical files. On T2T-CHM13 v2.0, single-threaded whole-assembly times for TRFx-CPU vs TRFx are 4.54 h vs 2.70 h at MP 500 (1.68×) and 12.76 h vs 10.18 h at MP 2000 (1.25×); at 16 threads they are 1.20 h vs 0.56 h (2.14×) and 5.66 h vs 5.38 h (1.05×). Across all six inputs at matched thread counts the ratio ranges 1.00×–2.24× at MP 500 (median 2.05×) and 1.03×–2.00× at MP 2000 (median 1.05×). The GPU's contribution depends on the input, the MP setting and the core count; it is not a constant of the program.

---

## Implementation notes

The function-name mapping referenced from §2.2 of the manuscript is in [IMPLEMENTATION.md](IMPLEMENTATION.md).

---

## Frequently asked questions

**Do I need an NVIDIA GPU?**
No. GPU support is detected at build time; without a driver or CUDA toolkit the build falls back to a CPU-only executable (TRFx-CPU) that emits exactly the same annotation files. With a GPU, the kernel's contribution depends on the input, MP setting and thread count (1.00×–2.24× at MP 500 and 1.03×–2.00× at MP 2000); it is not a fixed factor of the program.

**Why require byte-identical output instead of a faster, approximate annotation?**
TRF is used as a component: RepeatMasker, the UCSC Genome Browser, Ensembl, Straglr and Galaxy invoke it; TRAL, BioPerl and tandem-genotypes parse its output format; some pipelines run an explicit second TRF pass. Coordinates, period, consensus, copy number, score and file layout are all part of that contract, so a plain `diff` is the check we require. Every candidate TRF evaluates is still evaluated; the gain comes only from lowering the cost of each evaluation and from distributing whole sequences across workers.

**Why is the BED output compared against TRF-mod rather than TRF 4.10.0?**
TRF 4.10.0 does not emit BED. TRF-mod retains TRF's algorithm unchanged and adds a BED-like output format; run with no arguments on the same input, TRFx and TRF-mod emit the same default BED output. The TRF-native `.dat`, `.mask` and `.ngs` files are compared directly against TRF 4.10.0.

**Why do 16 threads give only 1.89× on the main benchmark at MP 2000?**
Sequences are never split, so parallelism is across whole sequences and the slowest one sets the wall clock. At MP 2000 the runtime on several inputs is concentrated on a single sequence — chromosome 15 of T2T-CHM13 v2.0 rises from 0.71 h to 33.22 h — so extra threads bring little return. Reducing `-t` also lowers memory use.

**Which inputs are supported?**
Any FASTA of whole sequences, chromosomes or contigs. The reported measurements use six assembly-level whole-genome inputs of roughly 3 Gbp each (the HG005 inputs retain 29 contigs of at least 10 Mb each and GRCh38 uses the no-alt analysis set). Each sequence is processed as a unit with private state, and results are concatenated in input order.

**How much memory do I need?**
Peak resident memory reached 83.3 GB at 16 threads and grows approximately linearly with thread count. On machines with less RAM, reduce `-t`.

**How do I reproduce the reported timings?**
Use a plain `make` (default `-O2`) and compile TRF 4.10.0 at the same optimisation level, on comparable hardware; all reported times are end-to-end wall clock. The two parameter sets and the default GPU offloading threshold of 4000 bp are listed above.

**What licence applies, and can I redistribute the source?**
AGPL-3.0-or-later. TRFx incorporates TRF code (Copyright © 1999–2020 Gary Benson) and klib code (MIT): `kseq.h`, `kthread.c` and `kthread.h`, together with a modified klib-derived batch FASTA/FASTQ reader `bseq.c` and `bseq.h`. `LICENSES.md` and `COPYING` carry the verbatim notices and must be distributed with the source.

---

## License and attribution

TRFx is distributed under the GNU Affero General Public License v3 or later (AGPL-3.0-or-later). It incorporates code from TRF (Copyright © 1999–2020 Gary Benson, AGPL-3.0-or-later) and from klib (MIT License, Copyright © 2008, 2009, 2011 Attractive Chaos): `kseq.h`, `kthread.c` and `kthread.h` are klib components, and `bseq.c` and `bseq.h` form the klib-derived batch FASTA/FASTQ layer built on `kseq.h`, with project modifications. The verbatim copyright and license notices, the full AGPL text and the notice of modifications are in `LICENSES.md` and `COPYING`; both must be distributed with the source.

---

## Citation

The accompanying manuscript is *TRFx: An Output-Identical Accelerator for Tandem Repeats Finder* (under revision at *Briefings in Bioinformatics*). Full citation details will be added here on acceptance. If you use the software in the meantime, please cite this repository and the manuscript.

---

## Contact

Please use the GitHub issue tracker for bug reports and questions. Corresponding author: Dr Yan-Hui Li, <liyanhui@hsc.pku.edu.cn>.
