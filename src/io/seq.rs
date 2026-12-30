use std::collections::HashMap;
use std::fmt;
use std::io::{self, Write};

/// Error probabilities for Phred scores 0-93.
/// Computed at compile time.
pub const PHRED_ERROR_PROBABILITIES: [f64; 94] =
    generate_phred_error_probabilities();

/// Generate a lookup table where P(Q) = 10^(-Q/10).
const fn generate_phred_error_probabilities() -> [f64; 94] {
    let mut probabilities = [0.0; 94];

    // 10^(-1/10)
    let factor = 0.7943282347242815;

    probabilities[0] = 1.0;

    let mut q = 1;
    while q < probabilities.len() {
        probabilities[q] = probabilities[q - 1] * factor;
        q += 1;
    }

    probabilities
}

/// Thresholds for high-quality sequence filtering.
const HIGH_QUALITY_MIN_AVG_QUAL: f32 = 20.0;
const HIGH_QUALITY_MIN_LENGTH: f32 = 100.0;
const HIGH_QUALITY_MIN_TRIM_QUAL: f32 = 20.0;

#[test]
/// Preserve MiSeq identifiers and internal header metadata.
fn test_miseq_identifier() {
    let id = "@SIM:1:FCX:1:15:6329:1045 1:N:0:2";

    let read = Seq::new(id, "ACGT", "IIII");

    assert_eq!(
        read.id,
        "SIM:1:FCX:1:15:6329:1045 1:N:0:2"
    );

    assert_eq!(
        read.to_string(),
        "@SIM:1:FCX:1:15:6329:1045 1:N:0:2\nACGT\n+\nIIII"
    );
}

#[test]
/// Normalize FASTQ headers and remove redundant plus-line metadata.
fn test_fastq_normalization() {
    let fastq = concat!(
        "@read1  sample:A:B  \r\n",
        "ACGT\r\n",
        "+read1  sample:A:B  \r\n",
        "IIII\r\n"
    );

    let read = Seq::from_str(fastq);

    // Preserve internal whitespace but remove trailing whitespace.
    assert_eq!(read.id, "read1  sample:A:B");

    // Discard the optional repeated identifier on the plus line.
    assert_eq!(
        read.to_string(),
        "@read1  sample:A:B\nACGT\n+\nIIII"
    );
}

#[test]
/// Remove line endings without removing other whitespace.
fn test_chomp() {
    assert_eq!(chomp("ACGT\n"), "ACGT");
    assert_eq!(chomp("ACGT\r\n"), "ACGT");
    assert_eq!(chomp("ACGT  \n"), "ACGT  ");
    assert_eq!(chomp("  ACGT\t\r\n"), "  ACGT\t");
    assert_eq!(chomp(""), "");
}

#[test]
/// Verify consistent FASTQ serialization across output methods.
fn test_fastq_serialization() {
    let read = Seq::new("read1", "ACGT", "IIII");

    let expected = "@read1\nACGT\n+\nIIII";

    // Standalone formatting function.
    assert_eq!(
        format_fastq("read1", "ACGT", "IIII"),
        expected
    );

    // Display implementation.
    assert_eq!(format!("{}", read), expected);

    // Automatically provided ToString implementation.
    assert_eq!(read.to_string(), expected);

    // Write a complete record into an in-memory buffer.
    let mut buffer = Vec::new();
    read.write_fastq(&mut buffer).unwrap();

    assert_eq!(
        String::from_utf8(buffer).unwrap(),
        "@read1\nACGT\n+\nIIII\n"
    );
}

#[test]
/// Verify exactly one newline separates consecutive records.
fn test_multiple_fastq_records() {
    let read1 = Seq::new("read1", "ACGT", "IIII");
    let read2 = Seq::new("read2", "TGCA", "!!!!");

    let mut buffer = Vec::new();

    read1.write_fastq(&mut buffer).unwrap();
    read2.write_fastq(&mut buffer).unwrap();

    assert_eq!(
        String::from_utf8(buffer).unwrap(),
        "@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\n!!!!\n"
    );
}

#[test]
/// Verify the lookup table against the Phred formula.
fn test_phred_error_probabilities() {
    for q in 0..94 {
        let expected = 10.0_f64.powf(-(q as f64) / 10.0);
        let observed = PHRED_ERROR_PROBABILITIES[q];

        let relative_error = ((observed - expected) / expected).abs();

        assert!(
            relative_error < 1e-12,
            "Incorrect probability for Q{}: expected {}, observed {}",
            q, expected, observed
        );
    }
}

#[test]
/// Test whether a cleanable sequence is instantiated
fn test_new_seq() {
    let id   = "MY_ID";
    let seq  = "AATNGGCC";
    let qual = "#ABCDE!!";
    let cleanable = Seq::new(&id,&seq,&qual);
    
    let formatted = format!("@{}\n{}\n+\n{}", &id, &seq, &qual);
    assert_eq!(cleanable.to_string(), formatted);
}
#[test]
/// Test whether a cleanable sequence can be cleaned
fn test_cleanable() {
    let id   = "MY_ID";
    let seq  = "AATNGGCC";
    let qual = "#ABCDE!!";
    let mut cleanable = Seq::new(&id,&seq,&qual);
    cleanable.set_high_quality_thresholds();
    
    cleanable.lower_ambiguity_q();
    cleanable.trim();
    assert!(cleanable.to_string() == "@MY_ID\nATNGG\n+\nAB!DE");
}

#[test]
/// Test arithmetic and probability-based average qualities
fn test_average_quality() {
    let read = Seq::new("read1", "AC", "!I");

    // Q0 and Q40
    assert_eq!(read.arithmetic_mean_phred(), Some(20.0));

    let avg = read.phred_of_mean_error().unwrap();
    assert!((avg - 3.00986568387).abs() < 1e-8);

    // Uniform quality scores should give the same result
    let read = Seq::new("read2", "ACGT", "IIII");

    assert_eq!(read.arithmetic_mean_phred(), Some(40.0));
    assert!((read.phred_of_mean_error().unwrap() - 40.0).abs() < 1e-8);

    // Empty read
    let read = Seq::new("read3", "", "");

    assert_eq!(read.arithmetic_mean_phred(), None);
    assert_eq!(read.phred_of_mean_error(), None);

    // Invalid quality character (space)
    let read = Seq::new("read4", "AC", "I ");

    assert_eq!(read.arithmetic_mean_phred(), None);
    assert_eq!(read.phred_of_mean_error(), None);
}

#[test]
/// Test if a single leading `@` symbols and whitespaces in ID are stripped
fn test_sanitize_id() {
    assert_eq!(Seq::sanitize_id("@MY_ID"), "MY_ID");
    // no change for id without leading `@`
    assert_eq!(Seq::sanitize_id("MY_ID"), "MY_ID");
    // should only strip one instance
    assert_eq!(Seq::sanitize_id("@@MY_ID"), "@MY_ID");
    // should trim whitespaces
    assert_eq!(Seq::sanitize_id("@MY_ID\n"), "MY_ID");
    assert_eq!(Seq::sanitize_id("@\n\n  MY_ID  \n"), "MY_ID");
}

#[test]
/// Testing if several different fastq entries format 
/// correctly with the format_fastq() function
fn test_format_fastq() {
    // An unexciting read
    assert_eq!(
        format_fastq("read1/1", "ACGT", "IIII"),
        "@read1/1\nACGT\n+\nIIII"
    );
    // An unexciting read with slightly different bases/quals
    assert_eq!(
        format_fastq("read1/1", "ACGGT", "II#II"),
        "@read1/1\nACGGT\n+\nII#II"
    );

    // Identifier with metadata
    assert_eq!(
        format_fastq("read1/1 trimmed_left=2", "GT", "II"),
        "@read1/1 trimmed_left=2\nGT\n+\nII"
    );

    // Trailing newlines from read_line()
    assert_eq!(
        format_fastq("read1/1", "ACGT\n", "IIII\n"),
        "@read1/1\nACGT\n+\nIIII"
    );

    // Windows line endings
    assert_eq!(
        format_fastq("read1/1", "ACGT\r\n", "IIII\r\n"),
        "@read1/1\nACGT\n+\nIIII"
    );
}
#[test]
/// See if we can format a read and it comes back the same way
fn test_fastq_round_trip() {
    let fastq = "@read1/1\nACGT\n+\nIIII";
    let seq = Seq::from_str(fastq);

    assert_eq!(seq.to_string(), fastq);
}

#[test]
/// See what happens with low scoring or invalid Q scores
fn test_lower_ambiguity_q() {
    let mut read = Seq::new("read1", "ACGTNn", "I!\" II");

    read.lower_ambiguity_q();

    assert_eq!(read.seq, "ANGNNN");
    assert_eq!(read.qual, "I!\"!!!");
}

/// A sequence struct that contains the ID, sequence, and quality cigar line
#[derive(Debug, Clone)]
pub struct Seq {
  /// id: No leading FASTQ marker, no trailing newline
  pub id:     String,
  /// seq: No trailing newline or carriage return
  /// seq.len() represents the number of bases
  /// seq coordinates are zero-based, half-open intervals
  pub seq:    String,
  /// qual: No trailing newline or carriage return
  /// qual scores are phred + 33 encoded
  /// qual.len() represents the number of quality scores (should equal seq.len())
  pub qual:   String,
  /// follows the same convention as id
  pub pairid: String,
  pub thresholds: HashMap<String,f32>,
}

/// Seq implementation: construction and inspection
impl Seq {
    pub fn new (id: &str, seq: &str, qual: &str) -> Self{

        return Seq{
            id:     Self::sanitize_id(id),
            seq:    chomp(seq).to_string(),
            qual:   chomp(qual).to_string(),
            pairid: String::new(),
            thresholds: HashMap::new(),
        };
    }
    /// Return the number of bases in this read.
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// Determine whether the sequence is empty.
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Check whether sequence and quality lengths agree.
    pub fn has_matching_lengths(&self) -> bool {
        self.seq.len() == self.qual.len()
    }

    /// Check for printable Phred+33 quality characters.
    pub fn has_valid_qualities(&self) -> bool {
        self.qual.bytes().all(|q| (33..=126).contains(&q))
    }
    /// Read an identifier and return a cleaned version
    /// while preserving internal whitespace, colons, and other metadata,
    /// e.g., removing @ in a fastq identifier
    /// or, e.g., removing trailing whitespace which does
    /// not have any meaning and would take extra space.
    pub fn sanitize_id(id: &str) -> String {
        id.strip_prefix('@').unwrap_or(id).trim().to_string()
    }
    /// Make a blank sequence object.
    pub fn blank () -> Seq{
        return Seq::new("","","");
    }
    /// Determine if it is a blank sequence.
    pub fn is_blank (&self) -> bool {
        self.is_empty() && self.qual.is_empty()
    }
}

/// Seq implementation: cleaning and trimming
impl Seq {


    /// Replace ambiguous nucleotides with uppercase N and
    /// assign them a Phred quality score of zero.
    pub fn lower_ambiguity_q(&mut self) {
        // Each nucleotide must have a corresponding quality score.
        assert!(
            self.has_matching_lengths(),
            "Sequence and quality lengths differ"
        );

        // We will be working with individual bytes, so ensure
        // each character occupies exactly one byte.
        assert!(
            self.seq.is_ascii() && self.qual.is_ascii(),
            "Expected ASCII sequence and quality"
        );

        // Phred+33 encoding represents a quality score of zero as '!'.
        const ZERO_QUALITY: u8 = b'!';

        // Take ownership of the existing strings and convert them
        // into mutable byte vectors without copying their contents.
        let mut sequence = std::mem::take(&mut self.seq).into_bytes();
        let mut qualities = std::mem::take(&mut self.qual).into_bytes();

        // Examine each nucleotide and its corresponding quality score.
        for (nucleotide, quality) in sequence.iter_mut().zip(qualities.iter_mut()) {

            // Identify ambiguous nucleotides or qualities below Q0.
            let is_ambiguous = *nucleotide == b'N' || *nucleotide == b'n';
            let is_low_quality = *quality <= ZERO_QUALITY;

            // Normalize the nucleotide and assign a quality score of zero.
            if is_ambiguous || is_low_quality {
                *nucleotide = b'N';
                *quality = ZERO_QUALITY;
            }
        }

        // Convert the modified byte vectors back into strings.
        // This reuses the original memory allocations.
        self.seq = String::from_utf8(sequence)
            .expect("Invalid UTF-8 in sequence");
        self.qual = String::from_utf8(qualities)
            .expect("Invalid UTF-8 in quality string");
    }

    /// Trim the ends of reads with low quality
    pub fn trim(&mut self) {
        let min_qual = self.thresholds
            .get("min_trim_qual")
            .copied()
            .unwrap_or(0.0) as u8;

        self.trim_quality(min_qual);
    }

    /// extract the interval from a sequence and its corresponding quality string.
    pub fn trim_to(&mut self, start: usize, end: usize) {
        assert!(self.has_matching_lengths(),
                "Sequence and quality lengths differ");

        assert!(start <= end && end <= self.len(),
                "Invalid trimming coordinates");

        assert!(self.seq.is_ascii() && self.qual.is_ascii(),
                "Expected ASCII sequence and quality");

        self.seq.truncate(end);
        self.qual.truncate(end);

        self.seq.drain(..start);
        self.qual.drain(..start);
    }

    /// Trim low-quality bases from both ends of a read.
    pub fn trim_quality(&mut self, min_qual: u8) {
        assert!(min_qual <= 93, "Invalid Phred quality: {}", &min_qual);

        let cutoff = min_qual + 33;
        let qualities = self.qual.as_bytes();

        let start = qualities.iter()
            .position(|&q| q >= cutoff);

        let end = qualities.iter()
            .rposition(|&q| q >= cutoff);

        match (start, end) {
            (Some(start), Some(end)) => {
                self.trim_to(start, end + 1);
            },
            _ => {
                self.trim_to(0, 0);
            }
        }
    }

    // This is how we'll move from the Cleanable constructor to just Seq.
    /// Set thresholds for high-quality sequence filtering.
    /// Standards set are HIGH_QUALITY_MIN_AVG_QUAL, HIGH_QUALITY_MIN_LENGTH, HIGH_QUALITY_MIN_TRIM_QUAL
    pub fn set_high_quality_thresholds(&mut self) {
        self.thresholds.insert(
            "min_avg_qual".to_string(),
            HIGH_QUALITY_MIN_AVG_QUAL
        );
        self.thresholds.insert(
            "min_length".to_string(),
            HIGH_QUALITY_MIN_LENGTH
        );
        self.thresholds.insert(
            "min_trim_qual".to_string(),
            HIGH_QUALITY_MIN_TRIM_QUAL
        );
    }
}

/// Seq implementation: quality calculations
impl Seq {
    /// Arithmetic mean of individual Phred quality scores.
    /// Returns None for empty or invalid quality strings.
    pub fn arithmetic_mean_phred(&self) -> Option<f64> {
        if self.qual.is_empty() || !self.has_valid_qualities() {
            return None;
        }

        let total: u64 = self.qual.bytes()
            .map(|q| (q - 33) as u64)
            .sum();

        Some(total as f64 / self.qual.len() as f64)
    }

    /// Phred-scaled mean error probability.
    /// Converts each Phred score to an error probability,
    /// averages the probabilities, and converts back to Phred.
    /// Returns None for empty or invalid quality strings.
    pub fn phred_of_mean_error(&self) -> Option<f64> {
        if self.qual.is_empty() || !self.has_valid_qualities() {
            return None;
        }

        let total_error: f64 = self.qual.bytes()
            .map(|q| PHRED_ERROR_PROBABILITIES[(q - 33) as usize])
            .sum();

        let mean_error = total_error / self.qual.len() as f64;

        Some(-10.0 * mean_error.log10())
    }


    /// Reports bool whether the read passes thresholds.
    pub fn is_high_quality(&self) -> bool {
        let min_length = self.thresholds
            .get("min_length")
            .copied()
            .unwrap_or(0.0);

        let min_qual = self.thresholds
            .get("min_avg_qual")
            .copied()
            .unwrap_or(0.0);

        if (self.len() as f32) < min_length {
            return false;
        }

        if !self.has_matching_lengths() {
            return false;
        }

        match self.phred_of_mean_error() {
            Some(avg) => avg + 1e-12 >= min_qual as f64,
            None => false,
        }
    }
}

/// Seq implementation: input/output
impl Seq {
    /// Write a complete FASTQ record, including its final newline.
    ///
    /// # Examples
    ///
    /// ```rust
    /// use fasten::io::seq::Seq;
    /// use std::io::{self, Write};
    ///
    /// let reads = vec![
    ///     Seq::new("read1", "ACGT", "IIII"),
    ///     Seq::new("read2", "TGCA", "!!!!"),
    /// ];
    ///
    /// let stdout = io::stdout();
    /// let mut writer = io::BufWriter::new(stdout.lock());
    ///
    /// for read in reads {
    ///     read.write_fastq(&mut writer)?;
    /// }
    ///
    /// writer.flush()?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn write_fastq<W: Write>(
        &self,
        writer: &mut W,
    ) -> io::Result<()> {
        writeln!(writer, "{}", self)
    }
    /// Create a sequence object from a string.
    /// TODO make a 'careful' version to take care of, e.g., >4 lined entries.
    pub fn from_str (seq_str: &str) -> Seq {
        let mut lines = seq_str.lines();
        let id = lines.next().expect("Could not parse ID");
        let seq = lines.next().expect("Could not parse sequence");
        let _plus= lines.next().expect("Could not parse +");
        let qual = lines.next().expect("Could not parse quality");
        
        return Self::new(id, seq, qual);
    }

    pub fn print(&self) -> () {
        println!("{}",self);
    }



} 

/// Display a sequence as a four-line FASTQ record.
/// Internally, redirects to format_fastq_into()
impl fmt::Display for Seq {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        format_fastq_into(
            formatter,
            &self.id,
            &self.seq,
            &self.qual,
        )
    }
}

/// Remove trailing line endings without allocating another string.
/// This is just like the perl function chomp except that
/// perl would remove just one trailing whitespace recognized as the newline 
/// character and this function removes all trailing newline characters 
#[inline]
pub fn chomp(s: &str) -> &str {
    s.trim_end_matches(&['\r', '\n'][..])
}

/// Format a FASTQ entry from an identifier, sequence, and quality string.
///
/// The identifier must not include the FASTQ @ prefix.
/// Returns a four-line FASTQ entry without a trailing newline.
pub fn format_fastq(id: &str, seq: &str, qual: &str) -> String {
    // Reserve space for the record and its FASTQ formatting.
    // The 5 additional bytes are for @, +, and three newline characters.
    let mut record = String::with_capacity(
        id.len() + seq.len() + qual.len() + 5
    );
    format_fastq_into(&mut record, id, seq, qual)
        .expect("Could not format FASTQ record");
    
    return record;
}

/// Format a FASTQ record into a text destination.
///
/// The identifier excludes the leading FASTQ @ marker,
/// but this function brings it back in.
/// The record does not include a final newline.
fn format_fastq_into<W: fmt::Write>(
    writer: &mut W,
    id: &str,
    seq: &str,
    qual: &str,
) -> fmt::Result {
    write!(
        writer,
        "@{}\n{}\n+\n{}",
        id,
        chomp(seq),
        chomp(qual)
    )
}