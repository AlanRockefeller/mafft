#!/bin/bash
# fetch-public.sh [OUTDIR]: download the benchmark inputs of SPEEDUPS.md into OUTDIR (default
# ./sequences) and compare what arrived with the accession lists next to this script.
#   DNA:     fungal ITS reference sequences, NCBI RefSeq Targeted Loci (BioProject PRJNA177353)
#   protein: reviewed UniProtKB entries of three families
# The searches below are how the inputs were chosen.  Both databases grow, so a search can
# return other records later; the lists are the record of what was measured, and a set whose
# accessions no longer match its list is reported.  Needs curl and python3.
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "${1:-sequences}" && cd "${1:-sequences}" || exit 2
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
get() { # curl arguments; an HTTP error is retried (both servers limit the request rate) and never saved as data
  curl -sS -f --retry 6 --retry-delay 5 -A curl "$@" || { echo "download failed: $*" >&2; exit 2; }
}
its() { # name, search term, number of sequences (taken in order of accession)
  get --max-time 60 "$E/esearch.fcgi?db=nuccore&term=$2&retmax=$3&retmode=json&sort=accession" -o $1.ids.json
  : > $1.fasta
  for i in $(seq 0 500 $(($3 - 1))); do # at most 500 in one request
    ids=$(python3 -I -c "import json,sys; print(','.join(json.load(open(sys.argv[1]))['esearchresult']['idlist'][int(sys.argv[2]):int(sys.argv[2])+500]))" $1.ids.json $i)
    [ -n "$ids" ] || break
    sleep 1
    get --max-time 180 -d "db=nuccore&rettype=fasta&retmode=text&id=$ids" "$E/efetch.fcgi" >> $1.fasta
  done
  sleep 1
  rm -f $1.ids.json
}
prot() { # name, UniProt query
  get --max-time 120 "https://rest.uniprot.org/uniprotkb/stream?query=$2&format=fasta" -o $1.fasta
  sleep 2
}
its its-amanita     "Amanita%5BOrganism%5D+AND+PRJNA177353%5BBioProject%5D" 300
its its-russula     "Russula%5BOrganism%5D+AND+PRJNA177353%5BBioProject%5D" 300
its its-cortinarius "Cortinarius%5BOrganism%5D+AND+PRJNA177353%5BBioProject%5D" 300
its its-mixed       "PRJNA177353%5BBioProject%5D" 200
its its-2000        "PRJNA177353%5BBioProject%5D" 2000
prot aa-globin       "family:%22globin+family%22+AND+reviewed:true"
prot aa-cyp450-human "family:%22cytochrome+P450+family%22+AND+reviewed:true+AND+taxonomy_id:9606"
prot aa-sdr-mammal   "family:%22short-chain+dehydrogenases/reductases+(SDR)+family%22+AND+reviewed:true+AND+taxonomy_id:40674"
awk '/^>/{n++} n<=250' aa-globin.fasta > aa-globin250.fasta && rm aa-globin.fasta
status=0
for f in *.fasta; do
  n=${f%.fasta}
  grep ">" $f | sed 's/^>//; s/ .*//; s/^sp|\([^|]*\)|.*/\1/' > $n.accessions.txt
  if cmp -s $n.accessions.txt "$here/$n.accessions.txt"; then list="same accessions as the list"
  else list="NOT the accessions of the list"; status=1; fi
  printf "%-18s n=%-4s longest=%-5s %s\n" $n $(grep -c ">" $f) \
    $(awk '/^>/{if(l>m)m=l;l=0;next}{l+=length($0)}END{if(l>m)m=l;print m}' $f) "$list"
done
exit $status
