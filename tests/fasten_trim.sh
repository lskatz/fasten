#!/bin/bash

set -e

INPUT=testdata/four_reads.pe.fastq;

# Verify that FASTQ identifiers retain their leading @
./target/debug/fasten_trim < "$INPUT" | \
  perl -ne 'if ($. % 4 == 1 && !/^@/) {
    print STDERR "ERROR: missing @ on line $.\n";
    exit 1;
  }'

onebase=$(./target/debug/fasten_trim --first-base 3 --last-base 4 < "$INPUT" | \
  perl -lane 'push @bases, $F[0] if $. % 4 == 2; END { print join "_", @bases }')
shouldbe="T_T_G_A_C_A_C_A"
if [ "$onebase" != "$shouldbe" ]; then
  echo "ERROR trimming to the third base"
  exit 1
fi

last_read_length=$(./target/debug/fasten_trim --first-base 53 < $INPUT | ./target/debug/fasten_metrics --each-read | tail -n 1 | cut -f 2)
if [ "$last_read_length" -ne 47 ]; then
  echo "ERROR trimming to the last 47 bp of the reads"
  exit 1
fi

# Test adapters: trim the first four bp from the first read which are exactly CTTT
first_read_length=$(head testdata/four_reads.pe.fastq -n 4 | ./target/debug/fasten_trim --adapterseqs <(echo -e ">test\nCTTT") | ./target/debug/fasten_metrics --each-read | tail -n 1 | cut -f 2 -d $'\t')
if [ "$first_read_length" -ne 96 ]; then
  echo "ERROR trimming a four-bp adapter from the first read"
  exit 1
fi

echo "$0 passed";
