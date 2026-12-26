#!/usr/bin/env bash
# Build the large real datasets: <dir>/fa/<name>_{A,B,Q}.fa (see README.md for what they are).
#
#   datasets_big.sh <dir> [name...]      # names: gut soil rnaseq wgs ont hifi amplicon genome
#
# Needs curl, gzip, awk. About 6 GB downloaded and 8 GB on disk for all of them; only the head of
# each public file is fetched. A dataset already built is kept. Set BASES to change the size of the
# lists (default 500000000 sequenced bases each); datasets_big.sha256 pins the default size.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
D="${1:?usage: datasets_big.sh <dir> [name...]}"; shift; mkdir -p "$D/raw" "$D/fa"; cd "$D"
NAMES=${*:-gut soil rnaseq wgs ont hifi amplicon genome}
N=${BASES:-500000000}
ENA=http://ftp.sra.ebi.ac.uk/vol1/fastq
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath

# FASTQ on stdin -> FASTA cut at non-ACGT characters, stopping after n sequenced bases.
fq2fa() { awk -v n="$1" 'NR%4==2 { c = split(toupper($0), p, /[^ACGT]+/)
    for (i = 1; i <= c; i++) if (p[i] != "") print ">r" NR "_" i "\n" p[i]
    if ((t += length($0)) >= n) exit }'; }

# Fetch at least the first <bytes> of <url> (or all of it) into <out>, resuming dropped connections.
fetch() { local url=$1 out=$2 want=$3 total size tries=0
    total=$(curl -sSfIL --retry 4 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {l = $2} END {print l}')
    (( want > total )) && want=$total
    while size=$(stat -c %s "$out" 2>/dev/null || echo 0); (( size < want )); do
        (( ++tries < 200 )) || { echo "giving up on $url" >&2; return 1; }
        curl -sSf -r "$size-$((want - 1))" "$url" >> "$out" || sleep 5
    done; }

# The first N bases of an ENA FASTQ. <ratio> = compressed bytes to fetch per base, with margin.
reads() { local out=$1 path=$2 ratio=$3 gz; gz=raw/$(basename "$path")
    [[ -s $out ]] && return
    fetch "$ENA/$path" "$gz" $(( N / 100 * ratio ))
    { gzip -dc "$gz" 2>/dev/null || true; } | fq2fa "$N" > "$out.tmp"
    local got; got=$(awk '!/^>/ {t += length($0)} END {printf "%.0f", t}' "$out.tmp")
    (( got > N / 100 * 99 )) || { echo "$out: only $got bases, raise the ratio of $path" >&2; return 1; }
    mv "$out.tmp" "$out"; rm "$gz"; }

# Assembled chromosomes: one record per run of A, C, G, T.
split_acgt() { awk 'function flush(   c, p, i) { c = split(s, p, /[^ACGT]+/)
        for (i = 1; i <= c; i++) if (p[i] != "") print ">" h "_" i "\n" p[i]; s = "" }
    /^>/ { if (h != "") flush(); h = substr($1, 2); next } { s = s toupper($0) } END { if (h != "") flush() }'; }

pair() { local name=$1; case $name in
    gut)    reads fa/gut_A.fa DRR100/000/DRR1005450/DRR1005450_1.fastq.gz 70
            reads fa/gut_B.fa DRR100/002/DRR1005452/DRR1005452_1.fastq.gz 70;;
    soil)   reads fa/soil_A.fa DRR100/006/DRR1002326/DRR1002326_1.fastq.gz 80
            reads fa/soil_B.fa DRR100/006/DRR1002336/DRR1002336_1.fastq.gz 80;;
    rnaseq) reads fa/rnaseq_A.fa ERR188/ERR188021/ERR188021_1.fastq.gz 110
            reads fa/rnaseq_B.fa ERR188/ERR188022/ERR188022_1.fastq.gz 110;;
    wgs)    reads fa/wgs_A.fa SRR236/083/SRR23616483/SRR23616483_1.fastq.gz 90
            reads fa/wgs_B.fa SRR236/091/SRR23616491/SRR23616491_1.fastq.gz 90;;
    ont)    reads fa/ont_A.fa SRR151/037/SRR15107937/SRR15107937_1.fastq.gz 120
            reads fa/ont_B.fa SRR862/001/SRR8627921/SRR8627921_1.fastq.gz 120;;
    hifi)   reads fa/hifi_A.fa SRR103/044/SRR10382244/SRR10382244_subreads.fastq.gz 100
            reads fa/hifi_B.fa SRR103/045/SRR10382245/SRR10382245_subreads.fastq.gz 100;;
    amplicon) # 16S, small by nature: both mates of a few runs, far below N.
            local side run m
            for side in "A DRR050737 DRR050749" "B DRR095155 DRR095156"; do
                set -- $side; local out=fa/amplicon_$1.fa; shift
                [[ -s $out ]] && continue
                : > "$out.tmp"
                for run in "$@"; do for m in 1 2; do
                    local p=${run:0:6}/$run/${run}_$m.fastq.gz
                    fetch "$ENA/$p" "raw/${run}_$m.gz" 1000000000
                    gzip -dc "raw/${run}_$m.gz" | fq2fa "$N" | sed "s/^>/>${run}_$m./" >> "$out.tmp"
                    rm "raw/${run}_$m.gz"
                done; done
                mv "$out.tmp" "$out"
            done;;
    genome) # human chr1 + chr2: hg38 against the T2T-CHM13 assembly (hs1).
            if [[ ! -s fa/genome_A.fa ]]; then
                fetch "$UCSC/hg38/chromosomes/chr1.fa.gz" raw/hg38.chr1.gz 1000000000
                fetch "$UCSC/hg38/chromosomes/chr2.fa.gz" raw/hg38.chr2.gz 1000000000
                gzip -dc raw/hg38.chr1.gz raw/hg38.chr2.gz | split_acgt > fa/genome_A.tmp
                mv fa/genome_A.tmp fa/genome_A.fa
            fi
            if [[ ! -s fa/genome_B.fa ]]; then
                fetch "$UCSC/hs1/bigZips/hs1.fa.gz" raw/hs1.fa.gz 2000000000
                gzip -dc raw/hs1.fa.gz | awk '/^>/ {keep = ($1 == ">chr1" || $1 == ">chr2")} keep' | split_acgt > fa/genome_B.tmp
                mv fa/genome_B.tmp fa/genome_B.fa
            fi;;
    *) echo "unknown dataset: $name" >&2; return 1;;
    esac
    # Queries: the first 20 Mb of B (the last record is cut: a chromosome can be one line).
    [[ -s fa/${name}_Q.fa ]] || { awk '!/^>/ { if (t + length($0) > 2e7) $0 = substr($0, 1, 2e7 - t); t += length($0) }
        {print} t >= 2e7 {exit}' "fa/${name}_B.fa" > "fa/${name}_Q.tmp"; mv "fa/${name}_Q.tmp" "fa/${name}_Q.fa"; }
    echo "$name ready"; }

# Four downloads at a time.
pids=(); for n in $NAMES; do
    while (( $(jobs -rp | wc -l) >= 4 )); do wait -n || true; done
    pair "$n" & pids+=($!)
done
failed=0; for p in "${pids[@]}"; do wait "$p" || failed=1; done
(( ! failed )) || { echo "some datasets failed: run again to resume" >&2; exit 1; }
[[ -n ${BASES:-} || ! -s $HERE/datasets_big.sha256 ]] ||
    for n in $NAMES; do grep "  fa/${n}_" "$HERE/datasets_big.sha256"; done | sha256sum -c --quiet
