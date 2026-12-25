# Fifteen points in a disk: proof package

The optimum of Heilbronn's triangle problem for 15 points in a disk. The statement and the argument are in `NOTE.md`; this package lets anyone replay the proof.

    bash replay.sh 16          # everything from nothing, about 17 core-hours on AMD EPYC 7B13
    bash build.sh && bash check/constants.sh && (cd check && python3 caps.py)          # seconds
    python3 last/local_exact.py data/n15.json work/reference15.json                    # half a minute
    python3 last/check.py --words data/list15.txt --jobs 3 --boxes work/box.json data/table?.json.gz && python3 last/final15.py work/box.json last/reference15.json     # a minute

Needs Linux or macOS, g++ with C++20 and Python 3.9 or later. The checkers use the standard library only. Making new certificates also needs numpy, scipy, highspy and rustc; `tests/real_configurations.py` needs numpy.

## What has to be trusted

| step | program | what it proves |
|---|---|---|
| constants | `check/constants.sh` with `check/verify_stream.cpp` | least area of a triangle with 2 to 7 points inside; 11 and 12 points in convex position |
| bounds | `check/caps.py` | every numerical bound handed to the search, in fractions |
| enumeration | `check/verify_stream.cpp`, `check/run_enumeration.py` | the lists of sign tables of peeled subsets (NOTE, section 2) of 11, 12, 13, 14 and 15 points are complete |
| gluing | `check/glue_again.cpp` | every table of n points with all its hull deletions in the list for n-1 is found |
| the arrangement | `last/local_exact.py` | the known arrangement exists, its value, and that it is alone in a ball |
| the last tables | `last/check.py`, `last/final15.py` | two of the three tables are impossible, the third one leaves only that ball |

Besides these programs there are the compiler and the machine; nothing else has to be trusted. The search (`search/`) and the generator of the last certificates (`last/gen.py`, `close_word.py`, `bounds.rs`, `compress.py`) only propose; the checkers share no code with them. If the search skips a case, the checker stops: it generates the starting cases itself and follows every split.

## Tests of the checkers

`tests/corrupt_stream.py`, `corrupt_words.py` and `corrupt_last.py` spoil a proof in many ways and expect a refusal every time. `tests/real_configurations.py` takes real configurations (the arrangement, its peeled subsets, random walks) and makes sure that none of them was thrown out. The logs of our runs are in `tests/logs`; all 1,035 spoiled proofs were refused.

## Data

`data/list15.txt`: the three tables that survive the enumeration (hull size, signs of the 455 triples in lexicographic order). `data/table0..2.json.gz`: their certificates. `data/n15.json`: starting values for `local_exact.py`, taken from github.com/tejstead/heilbronn-site; nothing depends on their accuracy. `data/circle-n15/coordinates.txt`: the arrangement to 60 decimals.

## Also here

`DISK_11_TO_14.md`: an independent check of Rhys Chappell's theorems for 11, 12, 13 and 14 points in a disk, made with the same programs. All four are confirmed.

## Credits and licence

The arrangement was found by David Cantrell (2006-2007). The method and the search program are Rhys Chappell's: *Optimal Heilbronn configurations*, December 2026, https://doi.org/10.5281/zenodo.25134829, MIT licence (`search/LICENSE.chappell`). We added the bounds for this case, the inequalities of the disk at every level, and the proof stream. The checkers, the gluing program and the treatment of the last three tables are ours. BIOSxDELIRIUM lab, with Claude Opus 5.6, December 2026. MIT licence.
