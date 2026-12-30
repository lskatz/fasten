#!/usr/bin/env bash

set -eo pipefail

THIS_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THIS_SCRIPT_NAME=$(basename "$0" .sh)
source "${THIS_SCRIPT_DIR}/test_functions.sh" --tap

INPUT="${THIS_SCRIPT_DIR}/../testdata/four_reads.pe.fastq"
METRICS="${THIS_SCRIPT_DIR}/../target/debug/fasten_metrics"
TRIM="${THIS_SCRIPT_DIR}/../target/debug/fasten_trim"

original_reads=$(< "$INPUT")
result=$("$DEB_BIN" --paired-end < "$INPUT")
equal "$result" "$original_reads" "Preserve paired reads with default settings"

result=$(
  "$DEB_BIN" --paired-end --min-trim-quality 30 --min-length 94 < "$INPUT" |
    "$METRICS" --each-read | tail -n 1
)
equal "$result" $'read3/2\t94\t8.20' "Report the expected length and quality for the last cleaned read"

result=$(printf '@read1\nACGT\n+\n!!!!\n' |
  "$DEB_BIN" --min-trim-quality 20)
equal "$result" "" "Discard an entirely low-quality read"

result=$(printf '@read1\nACGT\n+\n!II!\n' |
  "$DEB_BIN" --min-trim-quality 20)
equal "$result" $'@read1\nCG\n+\nII' "Trim both ends and keep bases aligned with quality scores"

result=$(printf '@read1/1\nACGT\n+\nIIII\n@read1/2\nACGT\n+\n!!!!\n' |
  "$DEB_BIN" --paired-end --min-trim-quality 20)
equal "$result" "" "Discard both mates when one is fully trimmed"

# Q0 and Q40 give arithmetic Q20 but transformed Q3.01.
result=$(printf '@read1\nAC\n+\n!I\n' |
  "$DEB_BIN" --min-avg-quality 10)
equal "$result" "" "Filter by the Phred score of the mean error probability"


done_testing
