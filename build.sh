#!/bin/bash
# needs g++ (C++20); rustc only for making new certificates, not for checking the proof
set -e; cd "$(dirname "$0")"; mkdir -p build work; CXX="${CXX:-g++} -O3 -march=native -std=c++20"
$CXX -Isearch search/search_stream.cpp -o build/search_stream; $CXX -Isearch search/search_words.cpp -o build/search_words
$CXX -pthread check/verify_stream.cpp -o build/verify_stream; $CXX -Wno-stringop-overflow -pthread check/glue_again.cpp -o build/glue_again
if command -v rustc >/dev/null; then rustc --edition 2021 -C opt-level=3 -C target-cpu=native last/bounds.rs -o build/bounds; else echo "no rustc: build/bounds is not built (needed only for new certificates)"; fi
ls build
