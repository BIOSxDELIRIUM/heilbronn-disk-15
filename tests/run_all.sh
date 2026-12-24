#!/bin/bash
# spoil the proofs and expect a refusal every time; run from the package root after build.sh and (for the second part) after replay.sh has filled work/enum
# usage: bash tests/run_all.sh COPIES SEED JOBS
C=${1:-8}; S=${2:-1}; J=${3:-4}; mkdir -p tests/logs
for a in "4 286 11 60 7" "5 340 77 600 2" "6 371 3 1500 0" "6 371 940 1500 0" "7 385 301 800 0" "8 375 21 60 0"; do echo "== hull, cap (tenths), part, parts, level: $a"; python3 tests/corrupt_stream.py $a $C $S 2>&1; done | tee tests/logs/corrupt_stream.log
if [ -s work/enum/joined14 ]; then for a in "9 40961" "10 41455" "11 40455"; do set -- $a; echo "== words of 14 points, hull $1"; python3 tests/corrupt_words.py work/enum/joined14 14 $1 d15c14 $2 18548 12740712 $C $S 2>&1; done | tee tests/logs/corrupt_words.log; fi
for f in data/table0.json.gz data/table1.json.gz; do echo "== $f"; PYTHONPATH=last python3 tests/corrupt_last.py $f $C $J $S 2>&1; done | tee tests/logs/corrupt_last.log
