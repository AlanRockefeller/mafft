# Exact speedups

This branch makes MAFFT 7.526 faster without changing its output. For the same input, the same
options and the same compiler and flags, every alignment is **byte-identical** to the one the
unmodified program writes.

**The idea is Josh Walker's:** make MAFFT faster under one rule, that its output must not change,
so that analyses calibrated on MAFFT alignments stay valid. He started the work and directed its
first rounds; Alan Rockefeller directed the later ones. The code was written and tested with AI
coding assistants ([credits](#credits)). MAFFT itself is by Kazutaka Katoh and colleagues; please
cite MAFFT as its authors ask.

## Results

Single thread, CPU time, against MAFFT 7.526 (`0a2319b`) built with the same compiler and flags
(gcc 16.2, Linux, Intel Core i7-10875H). The inputs are public and are listed in
[Benchmark inputs](#benchmark-inputs). "x" is the original's CPU time divided by the new one.

| strategy | DNA, `-O3` | DNA, AVX2 | protein, `-O3` | protein, AVX2 |
|---|---|---|---|---|
| L-INS-i (`--localpair --maxiterate 1000`) | 2.3x | 9.5x | 2.5x | 4.9x |
| L-INS-i with `--adjustdirection` | 2.2x | 7.2x | – | – |
| G-INS-i (`--globalpair --maxiterate 1000`) | 2.0x | 2.4x | 2.3x | 2.9x |
| E-INS-i (`--genafpair --maxiterate 1000`) | 2.0x | 2.6x | 2.6x | 3.1x |
| FFT-NS-i (`--retree 2 --maxiterate 1000`) | 2.0x | 3.6x | 1.8x | 2.4x |
| FFT-NS-2 (`--retree 2`) | 1.1x | 2.1x | 1.2x | 1.5x |
| L-INS-1 (`--localpair`) | 1.6x | 17.8x | 1.5x | 8.2x |
| G-INS-1 (`--globalpair`) | 1.00x | 1.02x | 1.01x | 1.01x |
| `--auto` | 1.8x | 5.0x | 1.7x | 3.2x |

`-O3` is the default `make`; AVX2 is `-O3 -march=native -ffp-contract=off` on the same machine.
Each cell is the total over the inputs of that kind (four DNA sets of 112 to 300 sequences,
three protein sets of 60 to 250). Every output was identical to the original's.

L-INS-i per input, original to new, AVX2 build:

| input | sequences | original | new | |
|---|---|---|---|---|
| its-russula | 112 | 45.9 s | 5.9 s | 7.8x |
| its-amanita | 147 | 133.6 s | 18.4 s | 7.3x |
| its-mixed | 200 | 157.1 s | 20.7 s | 7.6x |
| its-cortinarius | 300 | 308.4 s | 23.2 s | 13.3x |
| aa-cyp450-human | 60 | 13.2 s | 3.3 s | 4.0x |
| aa-sdr-mammal | 208 | 77.1 s | 17.2 s | 4.5x |
| aa-globin250 | 250 | 51.3 s | 8.1 s | 6.3x |

Nothing measured became slower. G-INS-1 is unchanged because almost all of its time is the
all-pairs global alignment, which this series does not change. The measurements are from a
laptop, medians of two to five runs with the builds in rotating order. The per-commit table
below and the G-INS-1 row were measured with three runs at a time and typically repeat within
2 % (a few single runs were off by up to 20 %); the other rows with eight at a time, where the
processor throttles, and repeat within about 10 %, with somewhat longer absolute times.

The work was done for L-INS-i (`--localpair --maxiterate 1000`) on DNA. The gain is largest
where local pairwise alignment dominates (L-INS-1, L-INS-i) and absent where global pairwise
alignment does (G-INS-1; `Galign11.c` is not changed). On x86-64 a large part of the gain needs
AVX2, which the default `make` (`-O3`) does not enable; see [Building](#building).

## What is guaranteed

- **One thread** (`--thread 1`, `--thread 0` or no `--thread` option): the output equals the
  original program's.
- **Several threads**: stages that are reproducible in the original program stay equal to it.
  Iterative refinement with several threads is not reproducible in the original (the result
  depends on the timing of the threads); the last commit of the series changes that, see
  commit 11 below.
- **Same compiler and flags.** MAFFT's results depend on how the compiler evaluates `a*b+c`:
  clang fuses it into one operation where the processor has such an instruction (always on
  arm64), gcc with `-std=c99` does not. The original program therefore gives slightly different
  alignments on different platforms, and this code reproduces the original *of the same build*.
  `mafft_simd.h` selects the matching arithmetic (`MAFFT_CONTRACT_FMA`, see
  [Building](#building)).

Every change keeps the original arithmetic: the same floating-point operations on the same
values in the same order and the same tie-breaking, with integer arithmetic only where all the
values are integers and their range is checked first. Each new routine has a comment that
states why its result is the same, and each declines (the original code then runs) when its
preconditions do not hold.

## Checking it yourself

1. **The check of MAFFT's own README** (section CHECK): the six `test/sample.*` reference
   alignments are reproduced.
2. **Old against new**, with any inputs:

       test/compare-builds.sh /path/to/original/bin/mafft /path/to/new/bin/mafft [inputs...]

   runs both programs with sixteen option sets and reports every output that differs.
3. **Self-check build**: `make CFLAGS="-O3 -DMAFFT_SELFCHECK=1"`. The accelerated routines then
   also run the code they replace, and the program stops at the first result that differs in any
   bit. It is several times slower and meant for testing. What it compares:

   | part | compared with the original code |
   |---|---|
   | gap counts, gap-column removal, pair scores | every call |
   | group-to-group score | every call; the bit-mask and table versions also against each other |
   | all-pairs local alignment | every pair: original fill, integer fill and banded fill (score, offsets, both aligned strings); the score-only path; every result taken from the identical-pair table |
   | `A__align` | match-score rows, each row of the dynamic programming (values and traceback), every cell of the importance matrix |
   | `partA__align` | the importance rows and the traceback output against the original; the AVX2 row against the portable row |
   | `alignableReagion` | every site score |
   | k-mer and pairwise distances | every pair |

   Not compared inside the program, and so covered only by comparing whole runs: the portable
   row of `partA__align` and the block loop of `cpmx_calc_new` against the loops they replace,
   and the two additions of commit 11.

What we ran on the final tree (gcc 16.2 and clang 23.1, x86-64 Linux):

- the six references of `README.md`;
- an option matrix of 675 cases against the original (every strategy, some thirty option sets,
  DNA and protein inputs made to hit special cases, one to four threads): all identical;
- a shorter matrix of 163 cases for each of gcc and clang, with `-O3`, `-O3 -march=native`
  and `-O3 -march=x86-64-v3`, with fused multiply-add on and off, and as self-check builds: all
  identical; with the rounding set wrong on purpose the same matrix reports differences;
- 62 real data sets from a production server (fungal barcode sequences, 10 to 184 sequences
  of up to 4,400 bases) with the options the server uses for them: identical for the final tree
  and for each of the eleven commits in turn (AVX2 build), and for commits 4, 7 and 11 as
  default builds and 4, 5 and 11 as self-check builds;
- every benchmark run above: identical;
- AVX-512 has had one small run: built with gcc 16 and `-O3 -march=native -ffp-contract=off`
  on a Tiger Lake processor (AVX-512 with VBMI2), `test/compare-builds.sh` on one protein and
  one DNA input, one thread: 32 cases identical, as an ordinary and as a self-check build;
- the arm64, SVE and macOS code of this tree was type-checked for those targets with cross
  compilers but not run. It has to be run there, with the checks above, before it is relied
  on, and so has AVX-512 beyond that one run.

## The changes

Eleven commits. Each builds without new warnings, leaves the output identical, and needs only
the commits before it. The cumulative columns are L-INS-i on the three DNA inputs with at most
200 sequences: the original's CPU time divided by the CPU time after that commit.

| # | commit | lines added | cumulative, `-O3` | cumulative, AVX2 |
|---|---|---|---|---|
| 1 | `mafft_simd.h`, `MAFFT_SELFCHECK`, this document | 570 | 1.00x | 1.00x |
| 2 | Gap counts by runs, gap-column removal by rows, direct pair scores | 423 | 1.00x | 1.00x |
| 3 | `intergroup_score()` in closed form | 1444 | 1.03x | 1.10x |
| 4 | `L__align11()`: integer fills | 1874 | 1.14x | 1.66x |
| 5 | `L__align11()`: exact banded fill (AVX2) | 1189 | 1.14x | 1.68x |
| 6 | `pairalign()`: identical pairs aligned once | 214 | 1.14x | 1.66x |
| 7 | `A__align()`: row kernels, match-score reuse, importance matrix | 2105 | 1.14x | 1.65x |
| 8 | `partA__align()`: row kernel, importance rows, traceback | 1966 | 2.1x | 6.5x |
| 9 | `alignableReagion()`: column profiles by sequence | 650 | 2.2x | 7.4x |
| 10 | `disttbfast`: six-mer histograms built once | 311 | 2.2x | 7.3x |
| 11 | Iterative refinement: repeated rejections, ordered commits | 335 | 2.2x | 7.4x |

Rows that differ by two percent or less are equal within the measurement.

L-INS-i does not show what every commit is for:

- commit 5 saves 14 % of the all-pairs stage on the four DNA sets (`--localpair --maxiterate 0`),
  which is a few percent of a whole L-INS-i run. On twelve of the real data sets mentioned
  under [Checking it yourself](#checking-it-yourself) (not public) it saves 31 % of that stage;
- commit 6 only matters for inputs that contain identical sequences; the DNA reference sets
  have at most one duplicate each. On the twelve real data sets it saves a further 17 % of the
  stage;
- commit 7 is the gain of the progressive methods: FFT-NS-2 on the seven inputs goes from 1.03x
  after commit 6 to 1.8x after commit 7 (AVX2);
- commit 4 alone is most of the gain of L-INS-1: on the three DNA inputs 1.0x after commit 3,
  11x after commit 4 and 13x after commit 7 (AVX2);
- commit 10 matters for many sequences: FFT-NS-2 on 2000 ITS sequences takes 26.7 s in the
  original, 14.3 s after commit 9 and 12.3 s after commit 10 (AVX2).

### 1. Feature-test header and self-check switch

`mafft_simd.h` decides once, at compile time, which vector code the build contains
(`MAFFT_AVX2`, `MAFFT_AVX512`, `MAFFT_A64`, `MAFFT_SVE`, `MAFFT_SSE41`) and how `a*b+c` is
rounded. There is no run-time dispatch and no environment variable. `mltaln.h` gets
`MAFFT_SELFCHECK`. No function changes.

### 2. Gap counts, gap-column removal, pair scores (`mltaln9.c`)

`new_OpeningGapCount`, `new_FinalGapCount` and `gapcountf` visit the gap runs of each row
instead of every column of every row; `commongappick_record` moves each row by itself;
`naivepairscore11` and its relatives read the two rows directly instead of copying them first.
Portable C, no vector code required. Each original function calls its replacement in its first
line.

### 3. Group-to-group score in closed form (`mltaln9.c`, `tditeration.c`)

`intergroup_score` is the largest single cost of iterative refinement. For an integral scoring
matrix (the built-in ones) the score of a pair of rows is a sum of integers, so it can be
computed from the gap stretches and column sums in any order, and only the final weighted sum
has to keep the original order. Between refinement attempts the pair scores of unchanged rows
are kept (used only with a symmetric matrix). On macOS the column sums of large groups use one
matrix product from Accelerate, which adds `-framework Accelerate` to the link line there.

### 4. All-pairs local alignment: integer fills (`Lalign11.c`, `l11_avx2.h`)

With the default parameters every number in the fill of `L__align11` is an integer far inside
2^53, so an `int32` recurrence makes the same comparisons and gives the same maximum, end point
and traceback. `lfill_prepare` tests this for every pair; otherwise, and with `--allowshift` or
`--unalignlevel` (`trywarp`), the original code runs. The rows are computed several cells at a time: a striped layout with AVX2
or AVX-512, NEON or SVE on arm64, SSE4.1 or plain C elsewhere. The original function is
unchanged apart from the calls.

### 5. All-pairs local alignment: exact banded fill (`l11_avx2.h`, AVX2 only)

For long, similar sequences only a band of diagonals is filled. The band is used only when a
lower bound on the score, taken from a first narrow band, proves that no cell outside it can
reach the maximum or its traceback; the argument is written out at the top of the section.
Otherwise the whole matrix is filled as in commit 4. This is the least conventional part of
the series and can be left out without touching anything else.

### 6. All-pairs local alignment: identical pairs (`paircache.h`, `pairlocalalign.c`)

When the input contains identical sequences, the same ordered pair of strings is aligned many
times. The first result is kept and copied. Sequences count as identical only if `strcmp` says
so. Memory is bounded (64 MiB), and nothing is kept when no two sequences are identical. Not
compiled on macOS yet, where it has not been run.

### 7. Progressive alignment: `A__align` (`Salignmm.c`, `rawrowcache.h`, `mltaln9.c`, `tddis.c`)

- The inner loop over a row is split into a running maximum and independent cell updates, which
  can be computed four or eight cells at a time; comparisons and tie-breaking are the original
  ones.
- Match-score rows skip the letters that do not occur in a profile and are reused for profile
  columns that are equal in every bit.
- The importance matrix (`fillimp`) is filled in an order that keeps memory accesses together,
  with every cell receiving its additions in the original order; the callers keep it zero
  between calls instead of clearing all of it each time.
- The matrix is allocated as one block (`AllocateFloatMtxBlock` in `mtxutl.c`).

### 8. Iterative refinement: `partA__align` (`partSalignmm.c`)

The same row split as in commit 7 for the routine that iterative refinement spends most of its
time in, the same treatment of the importance matrix, and a traceback that writes one sequence
at a time instead of one column at a time.

### 9. FFT anchoring: `alignableReagion` (`fftFunctions.c`, `Falign.c`, `Falign_localhom.c`)

The column profiles of both groups are built for all columns first, one sequence at a time,
and reused by the next stage. Work strings that are always written before they are read are no
longer cleared.

### 10. k-mer distances (`disttbfast.c`, `dense_kmer.h`)

For DNA the six-mer histogram of each sequence is built once instead of once per pair, and the
shared six-mers of two sequences are counted with AVX2. Used for up to 4096 sequences;
otherwise the original code runs. On macOS the pairwise scores of a distance matrix computed from
an alignment are integer sums taken with Accelerate.

### 11. Iterative refinement: rejected attempts and ordered commits (`tditeration.c`)

Two additions, both limited to the configuration that L-INS-i, G-INS-i and E-INS-i use for
nucleotide sequences, and both resting on one property that is argued at the top of the
section: there, the outcome of a refinement attempt depends only on the branch and on the
alignment it started from.

- *Rejected attempts are not repeated.* The last pass of a refinement only confirms that no
  attempt is accepted any more; attempts that were already rejected on the same alignment are
  skipped and their recorded score is reused.
- *Ordered commits.* With several threads the original accepts results in the order in which the
  threads happen to finish. Here a result takes effect only when all earlier branches of the
  pass are complete, and is recomputed if one of them changed the alignment. The result with
  any number of threads is then the result of `--thread 1`. This is the one deliberate change
  of behaviour in the series: multi-threaded refinement becomes reproducible. It prints one
  line on standard error and can be switched off with `-DMAFFT_ORDERED_REFINE=0`.

This commit is optional; the ten before it do not depend on it.

## Building

`make` works as before and needs nothing new on Linux. The build decides at compile time what
it contains:

| build | vector code |
|---|---|
| `make` on x86-64 (`-O3`) | none beyond what the compiler generates |
| `make CFLAGS="-O3 -march=x86-64-v3"` (or `-march=native` on a processor from 2013 or later) | AVX2 |
| `make CFLAGS="-O3 -march=x86-64-v4"` | AVX-512 |
| `make` on arm64 | NEON; SVE with `-march=...+sve` |

A binary built with `-march=...` needs a processor that has those instructions, as with any
program. Choosing the code at run time, so that one binary serves every processor, is possible
but is not part of this series.

`a*b+c`: the rewritten code has to round like the original built with the same options.
`MAFFT_CONTRACT_FMA` says whether the compiler fuses `a*b+c`; its default follows each
compiler's own default (gcc with the Makefile's `-std=c99`: no; clang: yes where the processor
has the instruction). Only a build that overrides that default has to say so:
`-DMAFFT_CONTRACT_FMA=1` with gcc and `-ffp-contract=fast`, `-DMAFFT_CONTRACT_FMA=0` with clang
and `-ffp-contract=off`. A self-check build reports a wrong value at once.

Other switches, all at compile time: `-DMAFFT_SELFCHECK=1` (above), `-DMAFFT_ORDERED_REFINE=0`
(commit 11), and `-DMAFFT_ORDERED_TEST`, a test build of commit 11 that reads one environment
variable to force its fallback paths.

## Not included

These exist on the fork (https://github.com/AlanRockefeller/mafft) and are not part of this
series:

- the all-pairs stage on GPUs (Metal on Apple silicon, CUDA). It is kept as a branch on top of
  this code, for anyone who wants it, with its own description and status:
  https://github.com/AlanRockefeller/mafft/blob/opt10-gpu/GPU.md
- a faster `mafft` launcher script (the script starts about a hundred helper processes per run,
  0.1 s, which matters for many small jobs);
- an optional banded refinement that is faster still but not always byte-identical;
- the research harnesses, benchmark records and reports behind each change, including what was
  tried and rejected.

## Benchmark inputs

DNA: fungal ITS reference sequences from NCBI RefSeq Targeted Loci (BioProject PRJNA177353),
selected by organism and sorted by accession. Protein: reviewed UniProtKB entries.

| name | sequences | longest | selection |
|---|---|---|---|
| its-russula | 112 | 756 | *Russula*, all |
| its-amanita | 147 | 1016 | *Amanita*, all |
| its-mixed | 200 | 817 | the first 200 of the project |
| its-cortinarius | 300 | 797 | *Cortinarius*, the first 300 |
| its-2000 | 2000 | 1381 | the first 2000 of the project (commit 10 only) |
| aa-cyp450-human | 60 | 544 | cytochrome P450 family, human |
| aa-sdr-mammal | 208 | 736 | short-chain dehydrogenases/reductases family, mammals |
| aa-globin250 | 250 | 1667 | globin family, the first 250 |

The accession lists and the script that downloads the sequences:
https://github.com/AlanRockefeller/mafft/tree/upstream-bench-inputs

## Credits

- **Josh Walker** had the idea, set the direction of the first rounds (the portable rewrites,
  Apple silicon, arm64 and AVX-512 code) and verified them on Apple silicon and AWS machines.
- **Alan Rockefeller** directed the AVX2 work for the Dikarya server (https://dikarya.us), the
  later rounds and the preparation of this series.
- The code was designed, written, tested and benchmarked by AI coding assistants under their
  direction:
  - **Claude** (Anthropic; Claude Opus 5.5 and Claude Fable 5.2, in Claude Code): the first
    rounds on every architecture, ordered refinement, the reworked all-pairs band, the
    importance-matrix fill, the refinement row kernel, orchestration of the final round, and
    this cleanup;
  - **Codex** (OpenAI; GPT-6.2-Astra in the final round): the striped AVX2 all-pairs fill, the
    score-only kernels, refinement reuse and other parts of the largest single step, the first
    banded fill (with Claude), and an independent audit of the band that found two defects;
  - **Gemini** (Google; Gemini-4-Neon, in the final round): the refinement and progressive-stage
    kernels, and an independent audit of the importance-matrix fill.
- MAFFT is the work of **Kazutaka Katoh** and colleagues.

The changes are offered under MAFFT's own license (`license`).
