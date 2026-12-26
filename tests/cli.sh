#!/bin/bash
# End-to-end checks of the sskm command line: exit codes, messages, files left on disk.
# Usage: cli.sh <path to sskm>      (run by ctest as sskm:cli)
SSKM=$(realpath "$1"); W=$(mktemp -d); trap 'rm -rf "$W"' EXIT; cd "$W" || exit 1
failures=0
bad() { echo "FAIL: $*"; failures=$((failures + 1)); }
# expect <exit code> <sskm arguments...>: stdout goes to ./out, stderr to ./err
expect() {
    local want=$1 rc; shift
    timeout 60 "$SSKM" "$@" >out 2>err; rc=$?
    [ "$rc" = "$want" ] || bad "sskm $*: exit code $rc instead of $want ($(head -c 200 err))"
    [ "$want" = 0 ] || [ -s err ] || bad "sskm $*: fails without a message"
}
same() { cmp -s "$1" "$2" || bad "$3"; }

A=CTTTGCAAAGGCCTAACCGATACGGATTTACGCATTGACCA
B=CTTTGCAAAGGCCTAACCGATACGGTTTTTTTTTTACGACG
printf '>a\n%s\n' $A >a.fa; printf '>b\n%s\n' $B >b.fa
expect 0 construct -k 21 -m 11 -f a.fa -o A
expect 0 construct -k 21 -m 11 -f b.fa -o B
cp A A.ref; cp B B.ref

# ---- an output that is also an input is refused, and the input kept ----
for op in intersection union diff xor; do expect 1 setop --op $op -a A -b B -o A; done
expect 1 setop -a A -b B --sizes --inter-out i --union-out ./B
[ -e i ] && bad "refused setop left an output behind"
expect 1 query -l A -i b.fa -o A
cp b.fa b.ref
expect 1 query -l A -i b.fa -o b.fa
expect 1 construct -k 21 -m 11 -f b.fa -o b.fa
same A A.ref "list A modified"; same B B.ref "list B modified"; same b.fa b.ref "FASTA input modified"

# ---- values of a query follow the order of its k-mers ----
# b = 25 bases of a, then something else: only its k-mers 1 to 5 are in A.
for q in "-i b.fa -t 1" "-i b.fa -t 4" "$B"; do
    expect 0 query -l A $q
    [ "$(tr -d ',\n' <out)" = 111110000000000000000 ] || bad "query $q: values out of order: $(tr '\n' ' ' <out)"
done

# ---- unreadable inputs and unwritable outputs are errors ----
{ echo '>r'; for i in $(seq 3000); do echo $A$RANDOM$B; done; } | tr 0-9 ACGTACGTAC | gzip >all.gz
head -c $(($(stat -c %s all.gz) / 2)) all.gz >cut.gz
echo previous >kept
for input in absent.fa . cut.gz; do
    for options in "-t 1" "-t 4" "--max-ram 1G" "--ascii"; do
        rm -f X; expect 1 construct -k 21 -m 11 $options -f $input -o X
        [ -e X ] && bad "construct $options -f $input left an output behind"
    done
    expect 1 query -t 1 -l A -i $input
    expect 1 query -t 4 -l A -i $input
done
expect 1 query -l A -i absent.fa -o kept
[ "$(cat kept)" = previous ] || bad "query with a missing input erased its output"
expect 1 query -l absent.sskm $A
expect 1 setop --op union -a A -b absent.sskm -o X
for output in . nodir/x; do expect 1 construct -k 21 -m 11 --ascii -f a.fa -o $output; done
expect 1 construct -k 21 -m 11 -f a.fa -o .
if [ -e /dev/full ]; then
    expect 1 construct -k 21 -m 11 --ascii -f a.fa -o /dev/full
    expect 1 query -l A -i a.fa -o /dev/full
    expect 1 setop --op union -a A -b B -o /dev/full
    "$SSKM" construct -k 21 -m 11 -f a.fa >/dev/full 2>err && bad "construct to a full stdout succeeds"
    "$SSKM" query -l A -i a.fa >/dev/full 2>err && bad "query to a full stdout succeeds"
    "$SSKM" setop -a A -b B --sizes >/dev/full 2>err && bad "setop --sizes to a full stdout succeeds"
fi
# Pipes stay usable, and an empty file is a valid input without any k-mer.
"$SSKM" construct -k 21 -m 11 -o P <a.fa || bad "construct from stdin fails"
same A P "construct from stdin differs"
"$SSKM" construct -k 21 -m 11 -f <(gzip -c a.fa) -o P || bad "construct from a pipe fails"
same A P "construct from a pipe differs"
: >empty.fa; expect 0 construct -k 21 -m 11 -f empty.fa -o E; expect 0 query -l A -i empty.fa

# ---- a k-mer holding N does not exist ----
printf '>n\n%sN%s\n' $A $B >n.fa; printf '>a\n%s\n>b\n%s\n' $A $B >ab.fa
expect 0 construct -k 21 -m 11 -f n.fa -o N; expect 0 construct -k 21 -m 11 -f ab.fa -o AB
same N AB "a sequence with N differs from its two halves"
expect 0 query -l A ${A}N$A
[ "$(tr -d ',\n' <out)" = "$(printf '%021d%021d%021d' 0 0 0 | sed -E 's/^0{21}(0{21})0{21}$/111111111111111111111\1111111111111111111111/')" ] \
    || bad "query across N: $(tr '\n' ' ' <out)"

# ---- a query writes its result and nothing else ----
expect 0 query -l A $A -o result
[ -s out ] || [ -s err ] && bad "query -o writes to the terminal: $(cat out err)"
[ "$(tr -d ',\n' <result)" = 111111111111111111111 ] || bad "query -o: unexpected result"
expect 0 query -l A $A; [ -s err ] && bad "query writes to stderr: $(cat err)"
expect 1 query -l A ACGT -o result                    # shorter than k
[ -s out ] && bad "a query shorter than k writes to stdout"
[ -s result ] || bad "a query shorter than k erased its output"
printf '>short\nACGT\n' >short.fa
expect 0 query -l A -i short.fa; [ -s out ] || [ -s err ] && bad "short records are not ignored"

# ---- end ----
[ $failures = 0 ] && echo "all command line checks passed"
exit $((failures > 0))
