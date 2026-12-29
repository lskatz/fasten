use std::collections::HashMap;
//use std::io;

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

/// Seq implementation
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

    /* TODO
    /// Write one FASTQ record, including its final newline. E.g.,
    /// 
    /// ```rust
    /// let stdout = io::stdout();
    /// let mut writer = io::BufWriter::new(stdout.lock());
    /// for seq in fastq_reader {
    ///     seq.write_fastq(&mut writer)?;
    /// }
    /// writer.flush()?;
    /// ```
    /// 
    pub fn write_fastq<W: Write>(
        &self,
        writer: &mut W,
    ) -> io::Result<()> {
        writeln!(
            writer,
            "@{}\n{}\n+\n{}",
            self.id,
            self.seq,
            self.qual
        )
    }
    */
}

/// A sequence that can be cleaned
pub trait Cleanable{
    /// Make a blank sequence object.
    fn blank () -> Seq;
    /// Determine if it is a blank sequence.
    fn is_blank (&self) -> bool;
    /// Make a seq object from a String.
    fn from_str (seq_str: &str) -> Seq;
    /// sanitize an identifier string
    fn sanitize_id(id: &str) -> String;
    /// lower any low quality base to a zero and "N"
    fn lower_ambiguity_q(&mut self) -> ();
    /// Trim sequences based on quality
    fn trim(&mut self)  -> ();
    /// Reports bool whether the read passes thresholds.
    fn is_high_quality(&mut self) -> bool; 
    /// Make a String object
    fn to_string(&self) -> String;
    /// Print the result of to_string()
    fn print(&self)     -> ();
}

impl Cleanable for Seq {
    /// Make a blank sequence object.
    fn blank () -> Seq{
        return Seq::new("","","");
    }
    /// Determine if it is a blank sequence.
    fn is_blank (&self) -> bool {
        if self.seq.len() == 0 && self.qual.len() == 0 {
            return true;
        }
        return false;
    }
    /// Create a sequence object from a string.
    /// TODO make a 'careful' version to take care of, e.g., >4 lined entries.
    fn from_str (seq_str: &str) -> Seq {
        let mut lines = seq_str.lines();
        let id = lines.next().expect("Could not parse ID");
        let seq = lines.next().expect("Could not parse sequence");
        let _plus= lines.next().expect("Could not parse +");
        let qual = lines.next().expect("Could not parse quality");
        
        return Self::new(id, seq, qual);
    }

    /// Read an identifier and return a cleaned version,
    /// e.g., removing @ in a fastq identifier.
    fn sanitize_id(id: &str) -> String {
        id.strip_prefix('@').unwrap_or(id).trim().to_string()
    }
        

    /// Alter any ambiguity site with a quality=0
    fn lower_ambiguity_q(&mut self){
        let zero_score:char  = 33 as char;
        let low_score :char  = (33 + 0) as u8 as char;

        let mut low_qual_idx = vec![false; self.seq.len()];
        // First find the indices b/c it is so slow to
        // edit a string in-place one char at a time.
        for (i,nt) in self.seq.chars().enumerate(){
            if nt == 'N' || nt == 'n' || self.qual.chars().nth(i).expect("Expected a char") < low_score {
                low_qual_idx[i] = true;
            }
        }
        
        let mut new_seq =String::new();
        let mut new_qual=String::new();
        for (i,nt) in self.seq.chars().enumerate(){
            if low_qual_idx[i] {
                new_seq.push('N');
                new_qual.push(zero_score);
            } else{
                new_seq.push(nt);
                new_qual.push_str(&self.qual[i..i+1]);
            }
        }

        self.seq=new_seq;
        self.qual=new_qual;
    }

    /// Trim the ends of reads with low quality
    fn trim(&mut self) {
        let min_qual = self.thresholds
            .get("min_trim_qual")
            .copied()
            .unwrap_or(0.0) as u8;

        self.trim_quality(min_qual);
    }

    /// Reports bool whether the read passes thresholds.
    fn is_high_quality(&mut self) -> bool {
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

    fn to_string(&self) -> String {
        format_fastq(&self.id, &self.seq, &self.qual)
    }
    fn print(&self) -> () {
        println!("{}",self.to_string());
    }
} 

/// Remove trailing line endings without allocating another string.
/// This is just like the perl function chomp.
#[inline]
fn chomp(s: &str) -> &str {
    s.trim_end_matches(&['\r', '\n'][..])
}

/// Format a FASTQ entry from an identifier, sequence, and quality string.
///
/// The identifier must not include the FASTQ @ prefix.
/// Returns a four-line FASTQ entry without a trailing newline.
pub fn format_fastq(id: &str, seq: &str, qual: &str) -> String {
    format!("@{}\n{}\n+\n{}", id, chomp(seq), chomp(qual))
}
