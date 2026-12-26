#!/usr/bin/env bash
# Time two (or more) builds of sklib against each other, alternating their order.
#
#   ab.sh <datasets dir> "<dataset>..." <passes> [ops] >> times.txt
#
#   V="main new"      names of the builds: <datasets dir>/bin/<name>.sskm
#   T="1 4"           thread counts (default 1); one thread is pinned to CPU $CORE (2)
#   KM="15,7 31,21 63,31"
#   IDX=<dir>         where the A and B lists are built once, with the first build of V (default
#                     <datasets dir>/idx). Delete it if the list format changes.
#   OUT=/dev/shm      where the outputs go: use a disk if they do not fit in RAM
#   SUMS=<file>       also write a checksum of every output, to check that the builds agree
#   ops: construct query union intersection xor multi count (default: all)
#
# One line per measurement: <build> <dataset> <k> <op>[-t<threads>] <seconds> <peak kB>. The passes are
# the outer loop: an interrupted run still covers every case. Summarize with ab_table.py.
# Needs GNU time in /usr/bin. Run on an otherwise idle machine.
set -euo pipefail
D="$(cd "$1" && pwd)"; J=$2; R=$3; OPS=${4:-construct query union intersection xor multi count}
V=${V:-main new}; KM=${KM:-15,7 31,21 63,31}; T=${T:-1}; IDX=${IDX:-$D/idx}
mkdir -p "$IDX"; W=$(mktemp -d "${OUT:-/dev/shm}/sklib-ab.XXXXXX"); trap 'rm -rf "$W"' EXIT

# run <build> <threads> <op>: set cmd (the sskm command line) and in (the files it reads).
run() { local bin=$D/bin/$1.sskm A=$IDX/$j.A.$k B=$IDX/$j.B.$k
    in=("$A" "$B"); cmd=("$bin" setop -a "$A" -b "$B" -t "$2")
    case $3 in
        construct) in=("$D/fa/${j}_A.fa"); cmd=("$bin" construct -k "$k" -m "$m" -t "$2" -f "${in[0]}" -o "$W/c");;
        query)     in=("$A" "$D/fa/${j}_Q.fa"); cmd=("$bin" query -l "$A" -i "${in[1]}" -t "$2" -o "$W/q");;
        multi)     cmd+=(--inter-out "$W/i" --union-out "$W/u" --diff-ab-out "$W/ab" --diff-ba-out "$W/ba");;
        count)     cmd+=(--sizes);;
        *)         cmd+=(--op "$3" -o "$W/o");;
    esac; }

for ((r = 0; r < R; r++)); do
    ord=$V; ((r % 2)) && ord=$(tr ' ' '\n' <<<"$V" | tac)
    for j in $J; do
        n=1; [[ $j == virus ]] && n=20      # a single process is too short to time
        for km in $KM; do k=${km%,*}; m=${km#*,}
            for x in A B; do [[ -s $IDX/$j.$x.$k ]] ||
                "$D/bin/${V%% *}.sskm" construct -k "$k" -m "$m" -t 4 -f "$D/fa/${j}_$x.fa" -o "$IDX/$j.$x.$k" 2>/dev/null
            done
            for t in $T; do for op in $OPS; do for v in $ord; do
                run "$v" "$t" "$op"; label=$op; ((t == 1)) || label=$op-t$t
                pin=(); ((t > 1)) || pin=(taskset -c "${CORE:-2}")
                cat "$D/bin/$v.sskm" "${in[@]}" > /dev/null    # warm cache, else the first build pays the disk
                sync                                           # and no write-back of the previous outputs
                a=$EPOCHREALTIME
                for ((i = 0; i < n; i++)); do "${pin[@]}" /usr/bin/time -f %M -o "$W/rss" "${cmd[@]}" >"$W/std" 2>"$W/err" ||
                    { echo "failed: ${cmd[*]}" >&2; cat "$W/err" >&2; exit 1; }; done
                b=$EPOCHREALTIME
                echo "$v $j $k $label $(awk -v d=$(( ${b/[.,]/} - ${a/[.,]/} )) -v n=$n 'BEGIN {print d / 1e6 / n}') $(<"$W/rss")"
                if [[ -n ${SUMS:-} ]] && ((r == 0)); then
                    echo "$v $j $k $label $( (cd "$W" && rm -f rss err && cksum -- *) | tr '\n' ' ')" >> "$SUMS"
                fi
                rm -f "$W"/*
            done; done; done
        done
    done
done
