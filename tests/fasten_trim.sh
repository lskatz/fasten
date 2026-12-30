#!/usr/bin/env bash

set -eo pipefail

THIS_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THIS_SCRIPT_NAME=$(basename "$0" .sh)
source "${THIS_SCRIPT_DIR}/test_functions.sh" --tap

INPUT="${THIS_SCRIPT_DIR}/../testdata/four_reads.pe.fastq"
METRICS="${THIS_SCRIPT_DIR}/../target/debug/fasten_metrics"

original_ids=$(perl -lane 'print $F[0] if $. % 4 == 1' "$INPUT")
trimmed_ids=$(
  "$DEB_BIN" --first-base 3 < "$INPUT" |
    perl -lane 'print $F[0] if $. % 4 == 1'
)
equal "$trimmed_ids" "$original_ids" "Preserve FASTQ identifiers when trimming"

# Report malformed records through TAP so the remaining checks still run.
errors=$(
  "$DEB_BIN" --first-base 3 < "$INPUT" |
    perl -lne '
      if ($. % 4 == 1) {
        print "Missing \@ at line $." unless /^@/;
      }
      elsif ($. % 4 == 2) {
        $length = length($_);
      }
      elsif ($. % 4 == 3) {
        print "Missing + at line $." unless /^\+/;
      }
      else {
        print "Sequence/quality length mismatch at line $."
          unless length($_) == $length;
      }
      END {
        print "No FASTQ records" unless $.;
        print "Incomplete FASTQ record" if $. % 4;
      }
    '
)
equal "$errors" "" "Produce complete FASTQ records with matching sequence and quality lengths"

errors=$(
  "$DEB_BIN" < "$INPUT" |
    perl -lne '
      print "Missing \@ at line $." if $. % 4 == 1 && !/^@/;
      END { print "No FASTQ records" unless $. }
    '
)
equal "$errors" "" "Keep the leading @ on FASTQ identifiers with default settings"

onebase=$(
  "$DEB_BIN" --first-base 3 --last-base 4 < "$INPUT" |
    perl -lane 'push @bases, $F[0] if $. % 4 == 2; END { print join "_", @bases }'
)
equal "$onebase" "T_T_G_A_C_A_C_A" "Keep only the fourth base of each read"

last_read_length=$(
  "$DEB_BIN" --first-base 53 < "$INPUT" |
    "$METRICS" --each-read | tail -n 1 | cut -f 2
)
equal "$last_read_length" "47" "Keep the last 47 bases after removing the first 53"

first_read_length=$(
  head -n 4 "$INPUT" |
    "$DEB_BIN" --adapterseqs <(printf '>test\nCTTT\n') |
    "$METRICS" --each-read | tail -n 1 | cut -f 2
)
equal "$first_read_length" "96" "Remove the four-base CTTT adapter from the first read"

result=$(printf '@read1\nACGT\n+\nIIII\n' |
  "$DEB_BIN" --first-base 4 2>&1)
equal "$result" "" "Silently discard a read trimmed to zero bases"

result=$(printf '@read1\nACGTACGT\n+\nIIIIIIII\n' |
  "$DEB_BIN" -f 6 -l 3 2>&1)
equal "$result" "" "Silently discard a read when the start exceeds the end"

result=$(printf '@read1\nACGT\n+\nIIII\n' |
  "$DEB_BIN" -f 100 2>&1)
equal "$result" "" "Silently discard a read when the start exceeds its length"

result=$(printf '@read1\nGGTTTT\n+\nIIIIII\n' |
  "$DEB_BIN" --adapterseqs <(printf '>adapter\nAAAA\n') |
  perl -lne 'print if $. == 2 || $. == 4')
equal "$result" $'GG\nII' "Remove the reverse adapter and its quality scores"

result=$(printf '@read1\nAC\n+\nII\n@read2\nACGT\n+\nIIII\n' |
  "$DEB_BIN" -f 2 |
  perl -lane 'print $F[0] if $. % 4 == 1')
equal "$result" "@read2" "Keep the next read after discarding the first"

result=$(printf '@read1\nAAAA\n+\nIIII\n' |
  "$DEB_BIN" --adapterseqs <(printf '>adapter\nAAAA\n') 2>&1)
equal "$result" "" "Silently discard a read consisting entirely of an adapter"

done_testing
