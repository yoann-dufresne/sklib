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

# ---- end ----
[ $failures = 0 ] && echo "all command line checks passed"
exit $((failures > 0))
