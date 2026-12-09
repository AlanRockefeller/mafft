#!/bin/bash
# test/gpu/stub-build.sh NAME SRCREPO PREFIXROOT [CFLAGS]: build SRCREPO's core/ with the GPU hooks of
# gpupairs.h compiled in and l11gpu_stub.c in place of the Metal or CUDA code.  Installs into
# PREFIXROOT/inst/NAME.  For testing the hooks on a machine without a GPU; see l11gpu_stub.c.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)
name=$1; repo=$2; root=$3; flags=${4:--O3 -march=native -ffp-contract=off}
src=$root/src/$name; prefix=$root/inst/$name
rm -rf "$src" "$prefix"; mkdir -p "$src/binaries" "$src/scripts"
(cd "$repo" && git ls-files -z --cached core scripts | xargs -0 tar cf -) | tar xf - -C "$src"
cp "$here/l11gpu_stub.c" "$src/core/"
args=(CFLAGS="$flags -DMAFFT_CUDA" GPUOBJ=l11gpu_stub.o GPULIBS= PREFIX="$prefix")
(cd "$src/core" && make -j8 "${args[@]}" >../build.log 2>&1 && make install "${args[@]}" >>../build.log 2>&1) ||
  { tail -30 "$src/build.log"; echo "build of $name failed" >&2; exit 2; }
echo "$prefix/bin/mafft"
