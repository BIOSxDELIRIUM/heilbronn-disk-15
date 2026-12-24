#!/bin/bash
# The whole proof, from nothing: bash replay.sh JOBS      about 17 core-hours, almost all of it in step 3; every step stops the script if it fails
set -e; cd "$(dirname "$0")"; J=${1:-8}; bash build.sh
echo "1. constants";            bash check/constants.sh
echo "2. bounds";               (cd check && python3 caps.py)
echo "3. enumeration";          python3 check/run_enumeration.py work/enum --jobs $J
echo "4. the list for 15 points equals data/list15.txt"; cmp <(sort work/enum/list15) <(sort data/list15.txt)
echo "5. the arrangement";      python3 last/local_exact.py data/n15.json work/reference15.json; cmp work/reference15.json last/reference15.json
echo "6. the last three tables"; python3 last/check.py --words data/list15.txt --jobs 3 --boxes work/box.json data/table0.json.gz data/table1.json.gz data/table2.json.gz | tee work/check.txt; grep -q "ALL WORDS CLOSED EXCEPT THE BOXES" work/check.txt
python3 last/final15.py work/box.json last/reference15.json
echo "PROOF REPLAYED"
