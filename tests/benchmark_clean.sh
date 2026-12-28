#!/bin/bash

set -e
set -u

thisDir=$(dirname $0);
source "$thisDir/lib/benchmark.sh";
export PATH=$thisDir/../target/release:$PATH

# This is a very fast command and so for this one command,
# let's increase the magnitude of tests.
more_runs=$(($num_runs * 10))

hyperfine --export-json=$reportsDir/clean.json --warmup 2 --shell $SHELL --runs $more_runs \
  -n "fasten_clean" "cat $large_R1 | fasten_clean --min-length 0 --min-trim-quality 5" \
  -n "seqtk trimfq" "cat $large_R1 | seqtk trimfq -q 0.1 -"

plot_whisker.py --title "Clean (reps=$num_runs)" --output $reportsDir/clean.json.png $reportsDir/clean.json

