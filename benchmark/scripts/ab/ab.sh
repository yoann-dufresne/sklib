#!/usr/bin/env bash
# Time two (or more) builds of sklib against each other, one thread, alternating their order.
#
#   ab.sh <datasets dir> <dataset> <passes> [ops] > times.txt
#
#   V="main new"   names of the builds: <datasets dir>/bin/<name>.sskm and <name>.union_bench
#   KM="15,7 31,21 63,31"   CORE=2 (taskset)   OUT=/dev/shm/sklib-ab (scratch)
#   ops: construct query union intersection xor multi count (default: all)
#
# One line per measurement: <build> <dataset> <k> <op> <seconds>. Summarize with ab_table.py.
# Lists are built once with the first build of V and kept in <datasets dir>/idx: delete that
# directory if the list format changes. Run on an otherwise idle machine.
set -euo pipefail
D="$(cd "$1" && pwd)"; j=$2; R=$3; OPS=${4:-construct query union intersection xor multi count}
V=${V:-main new}; KM=${KM:-15,7 31,21 63,31}; OUT=${OUT:-/dev/shm/sklib-ab}
I=$D/idx/$j; mkdir -p "$D/idx" "$OUT"; trap 'rm -rf "$OUT"' EXIT
n=1; [[ $j == virus ]] && n=20      # a single process is too short to time
case $j in virus) ub="--warmup 20 --reps 80";; bacteria|yeast) ub="--warmup 1 --reps 3";; *) ub="--warmup 0 --reps 1";; esac
for km in $KM; do for x in A B; do f=$I.$x.${km%,*}
    [[ -s $f ]] || "$D/bin/${V%% *}.sskm" construct -k "${km%,*}" -m "${km#*,}" -t 4 -f "$D/fa/${j}_$x.fa" -o "$f" 2>/dev/null
done; done
wall() { local a=$EPOCHREALTIME b i; for ((i = 0; i < n; i++)); do taskset -c "${CORE:-2}" "$@" >/dev/null 2>&1; done
         b=$EPOCHREALTIME; awk -v d=$(( ${b/[.,]/} - ${a/[.,]/} )) -v n=$n 'BEGIN {print d / 1e6 / n}'; }
cat "$I".* "$D"/bin/* "$D/fa/${j}_A.fa" "$D/fa/${j}_Q.fa" > /dev/null    # warm cache, else the first build pays the disk
for ((r = 0; r < R; r++)); do
    ord=$V; ((r % 2)) && ord=$(tr ' ' '\n' <<<"$V" | tac)
    for km in $KM; do k=${km%,*}; for op in $OPS; do for v in $ord; do
        case $op in
            construct) t=$(wall "$D/bin/$v.sskm" construct -k "$k" -m "${km#*,}" -t 1 -f "$D/fa/${j}_A.fa" -o "$OUT/c");;
            query)     t=$(wall "$D/bin/$v.sskm" query -l "$I.A.$k" -i "$D/fa/${j}_Q.fa" -t 1);;
            *) # shellcheck disable=SC2086
               t=$(taskset -c "${CORE:-2}" "$D/bin/$v.union_bench" --a "$I.A.$k" --b "$I.B.$k" --op "$op" $ub --out "$OUT/o" 2>/dev/null \
                   | grep -o 'median_s=[0-9.e-]*' | cut -d= -f2);;
        esac
        echo "$v $j $k $op $t"
    done; done; done
done
