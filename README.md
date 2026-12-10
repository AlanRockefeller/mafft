# Benchmark inputs for the exact MAFFT speedups

The public sequence sets behind the timing tables of `SPEEDUPS.md` in the exact-speedups
series for MAFFT 7.526. This branch holds only the accession lists and the script that
downloads the sequences; it has no MAFFT code.

| list | sequences | longest | selection |
|---|---|---|---|
| `its-russula` | 112 | 756 | *Russula*, all |
| `its-amanita` | 147 | 1016 | *Amanita*, all |
| `its-mixed` | 200 | 817 | the first 200 of the project |
| `its-cortinarius` | 300 | 797 | *Cortinarius*, the first 300 |
| `its-2000` | 2000 | 1381 | the first 2000 of the project |
| `aa-cyp450-human` | 60 | 544 | cytochrome P450 family, human |
| `aa-sdr-mammal` | 208 | 736 | short-chain dehydrogenases/reductases family, mammals |
| `aa-globin250` | 250 | 1667 | globin family, the first 250 |

DNA: fungal ITS reference sequences from NCBI RefSeq Targeted Loci (BioProject PRJNA177353),
selected by organism and taken in order of accession. Protein: reviewed UniProtKB entries.

    ./fetch-public.sh [OUTDIR]

writes `NAME.fasta` for each list into `OUTDIR` (default `./sequences`) and says whether the
accessions that arrived are those of the list. It repeats the database searches by which the
sets were chosen. Both databases grow, so a search may return other records in the future; the
lists are the record of what was measured. Last run on 2026-12-09: all eight sets as listed.
