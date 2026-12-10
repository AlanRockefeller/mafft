#!/bin/sh
# compare-builds.sh: run two installed MAFFT builds on the same inputs and options and report
# every output that differs.
#
#   test/compare-builds.sh ORIGINAL/bin/mafft NEW/bin/mafft [input.fasta ...]
#
# Without inputs it uses test/sample (protein).  Both builds must have been made with the same
# compiler and flags: MAFFT's floating-point results depend on them.  Each case is run with
# --thread 1, because multi-threaded iterative refinement is not reproducible in the original
# program.  Exit status: 0 if every output is identical, 1 otherwise.

if [ $# -lt 2 ]; then
	echo "usage: $0 ORIGINAL/bin/mafft NEW/bin/mafft [input.fasta ...]" >&2
	exit 2
fi
old=$1
new=$2
shift 2
here=$(cd "$(dirname "$0")" && pwd)
[ $# -eq 0 ] && set -- "$here/sample"

tmp=$(mktemp -d "${TMPDIR:-/tmp}/mafft-compare.XXXXXX") || exit 2
trap 'rm -rf "$tmp"' EXIT HUP INT TERM

cases=0
bad=0
for input in "$@"; do
	while IFS= read -r opts; do
		[ -n "$opts" ] || continue
		cases=$((cases + 1))
		# $opts is split into words on purpose
		"$old" --thread 1 $opts "$input" > "$tmp/old" 2> /dev/null
		rc_old=$?
		"$new" --thread 1 $opts "$input" > "$tmp/new" 2> /dev/null
		rc_new=$?
		if [ $rc_old -ne $rc_new ] || ! cmp -s "$tmp/old" "$tmp/new"; then
			bad=$((bad + 1))
			echo "DIFFERENT: mafft --thread 1 $opts $input (exit status $rc_old, $rc_new)"
		fi
	done <<EOF
--retree 1
--retree 2
--maxiterate 100
--globalpair
--globalpair --maxiterate 100
--localpair
--localpair --maxiterate 100
--localpair --maxiterate 1000
--genafpair --maxiterate 100
--auto
--localpair --maxiterate 100 --op 2.0 --ep 0.1
--localpair --maxiterate 100 --lop -1.0 --lexp -0.3
--localpair --maxiterate 100 --reorder
--localpair --maxiterate 100 --clustalout
--6merpair --maxiterate 100
--parttree --retree 1
EOF
done

echo "$cases cases, $bad different"
[ $bad -eq 0 ]
