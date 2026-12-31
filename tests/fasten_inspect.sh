#!/usr/bin/env bash

set -eo pipefail

THIS_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THIS_SCRIPT_NAME=$(basename "$0" .sh)
source "$THIS_SCRIPT_DIR/test_functions.sh" --tap

MISEQ="$THIS_SCRIPT_DIR/../testdata/miseq.pe.fastq"

# Verify both MiSeq records against the original fixture.
# Both reads are 36 bases with arithmetic mean quality 25.17.
once=$("$DEB_BIN" --paired-end < "$MISEQ")

expected=$(perl -pe '
    if ($. % 4 == 1) {
        chomp;
        my $mate = $. % 8 == 1 ? 1 : 2;
        $_ .= " id-at:1 seq-length:36 seq-invalid-chars: id-plus:1" .
              " qual-invalid-chars: avg-qual:25.17 qual-length:36 read-pair:$mate\n";
    }
' "$MISEQ")

equal "$once" "$expected" \
    "Preserve both MiSeq records and assign mate numbers"

# Reinspection should produce identical results.
twice=$(
    printf '%s\n' "$once" |
        "$DEB_BIN" --paired-end
)

equal "$twice" "$once" \
    "Inspecting the same pair twice gives identical output"

# Replace stale and duplicate inspection annotations.
# Preserve tab-separated instrument metadata.
# Normalize CRLF line endings and optional plus-line metadata.
input=$'@r seq-length:999\tbarcode:AC avg-qual:1 seq-length:9  \r\nAC\r\n+r\r\n!I\r\n'

result=$(
    printf '%s' "$input" |
        "$DEB_BIN"
)

expected=$'@r barcode:AC id-at:1 seq-length:2 seq-invalid-chars: id-plus:1 qual-invalid-chars: avg-qual:20.00 qual-length:2 read-pair:1\nAC\n+\n!I'

equal "$result" "$expected" \
    "Replace stale fields, preserve barcode and normalize the plus line"

# Test a literal %20, space, colon, plus, UTF-8 é and a quality tab.
# Follow the invalid record with a valid record to verify buffer reuse.
input=$'@bad sample:%20\nA%20 :+\xC3\xA9\n+\nI\tIIIIIII\n@ok\nA\n+\nI\n'

once=$(
    printf '%s' "$input" |
        "$DEB_BIN"
)

expected='@bad sample:%20 id-at:1 seq-length:9 seq-invalid-chars:%2520%20:+%C3%A9 id-plus:1 qual-invalid-chars:%09 avg-qual:-1.00 qual-length:9 read-pair:1'

expected+=$'\nA%20 :+\xC3\xA9\n+\nI\tIIIIIII\n'

expected+=$'@ok id-at:1 seq-length:1 seq-invalid-chars: id-plus:1 qual-invalid-chars: avg-qual:40.00 qual-length:1 read-pair:1\nA\n+\nI'

equal "$once" "$expected" \
    "Encode diagnostic fields only and clear them for the next read"

# Existing percent-encoded values should not be encoded again.
twice=$(
    printf '%s\n' "$once" |
        "$DEB_BIN"
)

equal "$twice" "$once" \
    "Reinspection does not double-encode percent signs"

# Preserve malformed markers so that another inspection
# can detect the same problems.
once=$(
    printf ' @bad\nAC\n-\nII\n' |
        "$DEB_BIN"
)

expected=$' @bad id-at:0 seq-length:2 seq-invalid-chars: id-plus:0 qual-invalid-chars: avg-qual:40.00 qual-length:2 read-pair:1\nAC\n-\nII'

equal "$once" "$expected" \
    "Preserve misplaced or missing FASTQ markers"

twice=$(
    printf '%s\n' "$once" |
        "$DEB_BIN"
)

equal "$twice" "$once" \
    "Reinspection preserves marker errors"

done_testing