#!/usr/bin/env bash
# Build the A/B regression datasets: <dir>/fa/<name>_{A,B,Q}.fa (see README.md for what they are).
#
#   datasets.sh <dir>        # needs curl, gzip, awk, python3; ~180 MB downloaded, ~700 MB on disk
#
# Raw downloads are kept in <dir>/raw and reused. Everything is deterministic: the result is checked
# against datasets.sha256.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
S="$HERE/.."
D="${1:?usage: datasets.sh <dir>}"; mkdir -p "$D/raw" "$D/fa"; cd "$D"

ncbi() { [[ -s raw/$1.fa ]] || { curl -sSfL --retry 4 -o "raw/$1.fa.tmp" \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$1&rettype=fasta&retmode=text"
    mv "raw/$1.fa.tmp" "raw/$1.fa"; sleep 1; }; }
ucsc() { [[ -s raw/$1.fa ]] || { curl -sSfL --retry 4 "https://hgdownload.soe.ucsc.edu/goldenPath/$2" \
    | gzip -dc > "raw/$1.fa.tmp"; mv "raw/$1.fa.tmp" "raw/$1.fa"; }; }
# First 300,000 reads of an ENA FASTQ: the first 36 MB are enough, so the file is not fetched whole.
reads() { [[ -s raw/$1.fa ]] || {
    [[ -s raw/$1.fq.gz ]] || curl -sSfL --retry 4 -r 0-35999999 -o "raw/$1.fq.gz" "http://ftp.sra.ebi.ac.uk/vol1/fastq/$2"
    { gzip -dc "raw/$1.fq.gz" 2>/dev/null || true; } \
    | awk 'NR>1200000 {exit} NR%4==1 {print ">" substr($1,2)} NR%4==2' > "raw/$1.fa.tmp"; mv "raw/$1.fa.tmp" "raw/$1.fa"; }; }
sanitize() { local t="raw/cat.tmp"; cat "$@" > "$t"; python3 "$S/e2e_helpers.py" sanitize "$t"; rm "$t"; }
mutate() { python3 "$S/mutate.py" "$1" "$2" 1; }

K12=NC_000913.3 O157=NC_002695.2
PAN_A="$K12 NC_004431.1 NC_009800.1 NC_011415.1 NC_011751.1 NC_012971.2"   # K12 CFT073 HS SE11 UMN026 BL21
PAN_B="$O157 NC_008253.1 NC_007946.1 NC_009801.1 NC_011741.1 NC_011742.1"  # O157 536 UTI89 E24377A IAI1 S88
for a in NC_045512.2 $PAN_A $PAN_B; do ncbi "$a"; done
ucsc sacCer3 sacCer3/bigZips/sacCer3.fa.gz
ucsc chr21 hg38/chromosomes/chr21.fa.gz
ucsc ce11 ce11/bigZips/ce11.fa.gz
reads SRR2584863 SRR258/003/SRR2584863/SRR2584863_1.fastq.gz
reads SRR2589044 SRR258/004/SRR2589044/SRR2589044_1.fastq.gz

files() { local a; for a in "$@"; do echo "raw/$a.fa"; done; }
sanitize raw/NC_045512.2.fa > fa/virus_A.fa;  mutate fa/virus_A.fa 0.01 > fa/virus_B.fa
sanitize raw/$K12.fa > fa/bacteria_A.fa;      sanitize raw/$O157.fa > fa/bacteria_B.fa
sanitize raw/sacCer3.fa > fa/yeast_A.fa;      mutate fa/yeast_A.fa 0.01 > fa/yeast_B.fa
sanitize raw/SRR2584863.fa > fa/reads_A.fa;   sanitize raw/SRR2589044.fa > fa/reads_B.fa
# shellcheck disable=SC2046,SC2086
{ sanitize $(files $PAN_A) > fa/pangenome_A.fa; sanitize $(files $PAN_B) > fa/pangenome_B.fa; }
sanitize raw/chr21.fa > fa/human_A.fa;        mutate fa/human_A.fa 0.001 > fa/human_B.fa
sanitize raw/ce11.fa > fa/worm_A.fa;          cp fa/human_A.fa fa/worm_B.fa
for x in virus:30000 bacteria:3000000 yeast:3000000 reads:3000000 pangenome:3000000 human:2000000 worm:2000000; do
    python3 "$S/e2e_helpers.py" prefix "fa/${x%:*}_B.fa" "${x#*:}" > "fa/${x%:*}_Q.fa"
done
sha256sum -c --quiet "$HERE/datasets.sha256" && echo "datasets ready in $PWD/fa"
