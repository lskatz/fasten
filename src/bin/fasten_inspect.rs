//! Marks up your reads with useful information like read length
//! 
//! # Examples
//! 
//! ## Quick validation with stderr message
//! ```bash
//! cat file.fastq | fasten_inspect > markedup.fastq
//! cat file.fastq | fasten_inspect --paired-end > markedup-paired.fastq
//! ```
//!
//! The resulting marked-up fastq file will have deflines like
//!
//! ```text
//! @read0/1 id-at:1 seq-length:100 seq-invalid-chars: id-plus:1 qual-invalid-chars: avg-qual:20.93 qual-length:100 read-pair:1
//! ```
//!
//! # Usage
//! 
//! ```text
//!fasten_inspect: Marks up your reads with useful information like read length
//!
//!Usage: fasten_inspect [-h] [-n INT] [-p] [--verbose] [--version]
//!
//!Options:
//!    -h, --help          Print this help menu.
//!    -n, --numcpus INT   Number of CPUs (default: 1)
//!    -p, --paired-end    The input reads are interleaved paired-end
//!        --verbose       Print more status messages
//!        --version       Print the version of Fasten and exit
//!
//! ```
//!
//! # Inspection annotations
//!
//! Inspection annotations are appended to the FASTQ identifier as
//! whitespace-delimited key-value pairs.
//!
//! Existing Fasten inspection annotations are removed before new
//! annotations are calculated. Other identifier metadata is retained.
//!
//! Repeated inspection with the same options should produce identical
//! output.
//!
//! | Key | Type | Example | Description |
//! | --- | ---- | ------- | ----------- |
//! | id-at | integer | 1 | Whether the original identifier begins with `@` (1 = yes, 0 = no). |
//! | seq-length | integer | 100 | Observed sequence length in bytes, including invalid characters. |
//! | seq-invalid-chars | string | `1%202` | Nonalphabetic sequence characters, in order of occurrence. |
//! | id-plus | integer | 1 | Whether the original third line begins with `+` (1 = yes, 0 = no). |
//! | qual-invalid-chars | string | `%20` | Quality characters outside the printable Phred+33 range. |
//! | avg-qual | float | 20.93 | Arithmetic mean Phred quality, rounded to two decimal places. |
//! | qual-length | integer | 100 | Observed quality string length in bytes. |
//! | read-pair | integer | 1 | Read position in the input (1 = single-end or R1, 2 = R2). |
//!
//! An average quality of -1.00 indicates an empty or invalid quality
//! string. Empty invalid-character fields indicate that no invalid
//! characters were detected.
//!
//! ## Percent encoding
//!
//! The `seq-invalid-chars` and `qual-invalid-chars` annotation values
//! use URI-style percent encoding to prevent invalid characters from
//! interfering with whitespace-delimited FASTQ metadata.
//!
//! Whitespace, control characters, literal percent signs and non-ASCII
//! bytes are represented as `%HH`, where HH is the uppercase hexadecimal
//! representation of a UTF-8 byte.
//!
//! Other printable ASCII characters are preserved.
//!
//! | Character | Encoded representation |
//! | --------- | ---------------------- |
//! | Space | `%20` |
//! | Tab | `%09` |
//! | Percent sign | `%25` |
//! | Colon | `:` |
//! | Plus sign | `+` |
//! | é | `%C3%A9` |
//!
//! For example, the invalid characters in the sequence `AC1 2GT`
//! produce the annotation `seq-invalid-chars:1%202`.
//!
//! Decode annotation values exactly once. A literal `%20` is encoded
//! as `%2520` and must decode back to the three characters `%20`.
//!
//! Percent encoding applies only to invalid-character annotations.
//! The original sequence, quality string and unrelated identifier
//! metadata are not percent encoded.
//!
//! ## FASTQ normalization
//!
//! Trailing identifier whitespace and optional metadata following a
//! valid `+` marker are removed. Malformed FASTQ markers are preserved
//! for subsequent inspection.

extern crate getopts;
extern crate fasten;
extern crate regex;

use std::io::{self, BufRead, BufWriter, Write};
use std::fmt::Write as _;

use regex::Regex;

use fasten::fasten_base_options;
use fasten::fasten_base_options_matches;
use fasten::io::inspection::strip_inspections;
use fasten::io::seq::{chomp, Seq};

fn main() -> io::Result<()> {
    let opts = fasten_base_options();

    let matches = fasten_base_options_matches(
        "Marks up your reads with useful information like read length",
        opts,
    );

    let paired_end = matches.opt_present("paired-end");

    // Lock stdin and buffer stdout for streaming FASTQ processing.
    let stdin = io::stdin();
    let stdout = io::stdout();

    let mut input = stdin.lock();
    let mut output = BufWriter::new(stdout.lock());

    inspect_reads(&mut input, &mut output, paired_end)?;

    output.flush()?;

    if matches.opt_present("verbose") {
        fasten::logmsg("Finished inspecting reads");
    }

    Ok(())
}

/// Read one FASTQ line into a reusable string buffer.
///
/// Return the number of bytes consumed, including line endings.
/// A return value of zero indicates end of input.
/// Retains allocated capacity and preserves potentially invalid whitespace for inspection.
fn read_field<R: BufRead>(
    input: &mut R,
    buffer: &mut String,
) -> io::Result<usize> {
    buffer.clear();

    let bytes_read = input.read_line(buffer)?;

    // Remove line endings without reallocating the buffer.
    let content_length = chomp(buffer).len();
    buffer.truncate(content_length);

    Ok(bytes_read)
}

/// Collect invalid characters in their original order.
///
/// Percent-encode whitespace, control characters, percent signs,
/// and non-ASCII bytes to preserve whitespace-delimited annotations.
fn collect_invalid_chars(
    text: &str,
    invalid_regex: &Regex,
    buffer: &mut String,
) {
    buffer.clear();

    for matched in invalid_regex.find_iter(text) {
        for byte in matched.as_str().bytes() {
            if byte.is_ascii_graphic() && byte != b'%' {
                buffer.push(byte as char);
            } else {
                write!(buffer, "%{:02X}", byte)
                    .expect("Could not percent-encode character");
            }
        }
    }
}

/// Inspect FASTQ records and annotate their identifiers.
///
/// Process one read at a time, reusing allocated buffers
/// throughout the input stream.
fn inspect_reads<R: BufRead, W: Write>(
    input: &mut R,
    output: &mut W,
    paired_end: bool,
) -> io::Result<()> {
    // Compile regular expressions once for the input stream.

    // Preserve the existing sequence validation criterion:
    // uppercase and lowercase ASCII letters are accepted.
    let seq_regex = Regex::new(r"[^a-zA-Z]")
        .expect("Malformed sequence regex");

    // Accept printable Phred+33 quality characters (Q0 through Q93).
    let qual_regex = Regex::new(r"[^\x21-\x7E]")
        .expect("Malformed quality regex");

    // Preserve original FASTQ markers for inspection.
    let mut header_line = String::new();
    let mut plus_line = String::new();

    // Reuse the sequence and quality buffers across records.
    let mut read = Seq::blank();

    // Reuse the invalid-character annotation buffers.
    let mut invalid_seq_chars = String::new();
    let mut invalid_qual_chars = String::new();

    // Single-end reads are always R1.
    // Interleaved paired-end reads alternate between R1 and R2.
    let mut read_pair: u8 = 1;

    loop {
        // Stop when there are no more FASTQ identifiers.
        if read_field(input, &mut header_line)? == 0 {
            break;
        }

        // Missing trailing fields remain empty so that inspection
        // can report them to fasten_repair.
        read_field(input, &mut read.seq)?;
        read_field(input, &mut plus_line)?;
        read_field(input, &mut read.qual)?;

        // Examine the original FASTQ markers before normalization.
        let id_at = header_line.starts_with('@');
        let id_plus = plus_line.starts_with('+');

        // Remove existing Fasten annotations while retaining
        // sequencing-machine identifiers and unrelated metadata.
        let original_id = strip_inspections(&header_line);

        // Identify invalid sequence characters.
        collect_invalid_chars(
            &read.seq,
            &seq_regex,
            &mut invalid_seq_chars,
        );

        // Use the shared Seq implementation for average quality.
        // Retain arithmetic mean Phred until H4.
        let avg_qual = read.arithmetic_mean_phred();

        // The average quality calculation already checks quality
        // validity. Run the regex only when individual invalid
        // characters need to be identified.
        if avg_qual.is_none() {
            collect_invalid_chars(
                &read.qual,
                &qual_regex,
                &mut invalid_qual_chars,
            );
        } else {
            invalid_qual_chars.clear();
        }

        // Use a negative sentinel when quality is unavailable.
        let reported_avg_qual = avg_qual.unwrap_or(-1.0);

        // Remove optional plus-line metadata, but preserve
        // malformed markers for subsequent inspection.
        let output_plus = if id_plus {
            "+"
        } else {
            plus_line.as_str()
        };

        // Removing interspersed annotations must not accidentally
        // turn a misplaced @ into a valid leading marker.
        if !id_at && original_id.starts_with('@') {
            output.write_all(b" ")?;
        }

        // Write the annotated FASTQ record in one formatting
        // operation without constructing an intermediate string.
        writeln!(
            output,
            concat!(
                "{} id-at:{}",
                " seq-length:{}",
                " seq-invalid-chars:{}",
                " id-plus:{}",
                " qual-invalid-chars:{}",
                " avg-qual:{:.2}",
                " qual-length:{}",
                " read-pair:{}",
                "\n{}\n{}\n{}"
            ),
            original_id,
            u8::from(id_at),
            read.len(),
            invalid_seq_chars,
            u8::from(id_plus),
            invalid_qual_chars,
            reported_avg_qual,
            read.qual.len(),
            read_pair,
            read.seq,
            output_plus,
            read.qual,
        )?;

        // Advance to the next mate for paired-end input.
        read_pair = if paired_end && read_pair == 1 {
            2
        } else {
            1
        };
    }

    Ok(())
}


