#!/bin/bash
# Builds qgen v7 (src/archive/qgen_v7.cpp, the version used for the paper) and the current src/qgen.cpp,
# runs both with identical arguments and compares every output line (runs and STATS; timings removed).
#   tests/compare_v7_v8.sh          # quick set, a few minutes on 2 cores
#   tests/compare_v7_v8.sh full     # adds two L = 41 portions at X = 6e8 and 1e9 (about 15 more minutes)
set -u; cd "$(dirname "$0")/.."; T=$(mktemp -d)
g++ -O3 -march=native -std=c++17 -pthread src/archive/qgen_v7.cpp -o $T/qgen7 2>/dev/null
g++ -O3 -march=native -std=c++17 -pthread src/qgen.cpp -o $T/qgen8 2>/dev/null
fail=0
cmp_run(){ $T/qgen7 "$@" 2>/dev/null | sed 's/seconds=[0-9.]*//' | sort > $T/a; $T/qgen8 "$@" 2>/dev/null | sed 's/seconds=[0-9.]*//' | sort > $T/b
  if cmp -s $T/a $T/b; then echo "SAME  $(grep -c '^run' $T/a) runs | $*"; else echo "DIFF  | $*"; diff $T/a $T/b | head -5; fail=1; fi; }
cmp_run search --L 20 --X 30000
cmp_run search --L 16 --X 10000
cmp_run search --L 8 --X 3000
cmp_run search --L 24 --X 100000
cmp_run all --L 22 --X 20000
cmp_run anchor --L 30 --X 300000
cmp_run search --L 30 --X 300000
cmp_run search --L 20 --X 30000 --sign pos --dlo 5555555 --dhi 6666666
cmp_run search --L 20 --X 30000 --sign neg --dlo 777777
cmp_run top --L 24 --X 200000 --score 2.5 --dlo 100000000 --dhi 400000000
cmp_run top --L 24 --X 200000 --score 2.5 --score-max 3.0
cmp_run top --L 24 --X 200000 --top 3 --rank pair
cmp_run top --L 30 --X 3000000 --score 2.9 --dlo 0 --dhi 3000000000
cmp_run search --L 37 --X 80000                                                   # finds the 37-block
cmp_run search --L 39 --X 24009847 --sign neg --dlo 135529000000 --dhi 135530000000   # finds the 39-block
if [ "${1:-}" = full ]; then
  cmp_run top --L 41 --X 600000000 --score 3.147771 --dlo 40000000000000 --dhi 40000100000000
  cmp_run top --L 41 --X 1000000000 --score 3.059513 --dlo 7000000000000 --dhi 7000050000000
fi
rm -rf $T; [ $fail = 0 ] && echo "ALL OUTPUTS IDENTICAL"; exit $fail
