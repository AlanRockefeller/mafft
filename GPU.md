# The all-pairs stage on a GPU (branch `opt10-gpu`)

This branch is MAFFT 7.526 with the exact speedups described in [SPEEDUPS.md](SPEEDUPS.md)
(labelled `v7.526-opt10`) plus an optional GPU version of one stage: the all-pairs local
alignments with which L-INS-i starts (`pairalign()` in `pairlocalalign.c`). It is not part of
what is offered to upstream MAFFT; it is kept here for anyone who wants it.

**Status, stated plainly.** The GPU code itself (`l11gpu.m`, `l11gpu.metal`, `l11gpu.cu`,
`l11gpu.h`, `mkmetallib.sh`) is byte-for-byte that of `v7.526-opt9m`, which ran on an Apple M1;
the CUDA file last ran on NVIDIA hardware as of `v7.526-opt8` and has since only gained
out-of-memory handling. The few lines that connect it to the rest (`gpupairs.h`) were ported
onto the present code on a machine **without a GPU**. So on this branch **nothing has run
on a GPU yet**, and no speed is claimed for it. [What was checked](#what-was-checked) lists what
could be verified without one, and [Checking it on your machine](#checking-it-on-your-machine)
is the one command that verifies the rest.

## What it does

Before the pair loop starts, `gpupairs_prepare()` sends every pair of sequences that qualifies
to `l11gpu_align()`, which runs the integer dynamic programming and traceback of
`L__align11()` on the GPU, many pairs at a time. The pair loop then takes each stored result
instead of calling `L__align11()`. Everything else (distances, local homology, the progressive
alignment, iterative refinement) runs on the CPU as described in `SPEEDUPS.md`.

The output is meant to be identical to the CPU's, and therefore to unmodified MAFFT's: the GPU
kernel uses integer arithmetic only, with the comparisons and tie-breaking of the CPU code.
Pairs are sent only when the scoring matrix and penalties are integers and the scores fit in
32 bits; any pair that does not qualify, or that the GPU did not do, is aligned on the CPU.
With no usable GPU at run time every pair is aligned on the CPU.

## Building

| target | command | needs |
|---|---|---|
| macOS (Metal) | `make` in `core/` | Xcode command-line tools; the GPU path is always built on macOS |
| Linux with an NVIDIA GPU | `make CUDA=1` | `nvcc`; `CUDA_HOME`, `NVCC` and `CUDA_ARCH` can be overridden |
| anything else | `make` | nothing; the result is the CPU version |

Without Metal or CUDA, `gpupairs.h` reduces to three macros and the compiled programs are
byte-for-byte those of the CPU version.

At run time the GPU build reads these environment variables. None of them changes the output.

| variable | effect |
|---|---|
| `MAFFT_NOGPU=1` | align every pair on the CPU |
| `MAFFT_GPU_MAXMB=N` | host memory, in MiB, that the stored results may take (default 1024); above it every pair stays on the CPU |
| `L11GPU_VERBOSE=1` | diagnostics from the GPU code |
| `L11GPU_LOG=file` (CUDA) | one line of timing per call, appended to the file |
| `MAFFT_GPU_SOURCE=1` (Metal) | compile the kernel from its source at run time instead of using the built-in library |

## Checking it on your machine

    make clean && make CFLAGS="-O3 -DMAFFT_SELFCHECK=1"        # add CUDA=1 on Linux
    mafft --localpair --maxiterate 1000 input.fasta > /dev/null

In a self-check build `L__align11()` also runs on the CPU for every pair the GPU answered, and
the program stops with "the GPU alignment of pair i,j differs" at the first difference in the
score, the offsets or either aligned string. A run that finishes means every GPU result of
that run equalled the CPU's. `L11GPU_VERBOSE=1` shows whether the GPU was used at all.

Then compare an ordinary GPU build with a CPU build over whole runs:

    test/compare-builds.sh /path/to/cpu/bin/mafft /path/to/gpu/bin/mafft [inputs...]

## What was checked

On x86-64 Linux with gcc 16.2, without a GPU:

- **A build without Metal or CUDA is the CPU version**: all 34 compiled programs are
  byte-identical to those of the commit before the GPU code, built with the same flags.
- **The hooks, with a stand-in for the GPU.** `test/gpu/l11gpu_stub.c` implements
  `l11gpu_align()` on the CPU by calling `L__align11()`; `test/gpu/stub-build.sh` builds
  with it. That exercises which pairs are sent, the result table, the lookup in the pair loop
  (with the pair cache and with threads) and the release of memory, but not the GPU kernels.
  With it, 62 real data sets (10 to 184 sequences, up to 16,836 pairs each) give the alignment
  of unmodified MAFFT with one thread, as an ordinary and as a self-check build; the 61
  L-INS-i sets also with two threads (the remaining one runs as FFT-NS-i, where the GPU path
  is not used and two-thread results vary in unmodified MAFFT too).
- **A wrong result is noticed**: with the stand-in changed to add 1 to every score, the
  self-check build stops at the first pair.
- **Memory**: three of the data sets under AddressSanitizer, one and two threads, no report.
- **Other targets**: `pairlocalalign.c` with the hooks type-checks for arm64 macOS; `make -n
  CUDA=1` resolves the CUDA rules.

Not checked: the Metal and CUDA kernels themselves on this branch, memory use and speed with a
GPU, and macOS builds (type-checked only).

## Credits

**The GPU all-pairs stage is Josh Walker's work**: the Metal version (September 2026, release
`v7.526-opt3`, tuned in `opt4`) and the CUDA version (October 2026, `v7.526-opt7`), as is the
idea behind all of this, to make MAFFT faster without changing its output. Alan Rockefeller
added the out-of-memory handling and re-attached the stage to the present code. The work was
done with AI coding assistants, as described in [SPEEDUPS.md](SPEEDUPS.md#credits). MAFFT
itself is by Kazutaka Katoh and colleagues.
