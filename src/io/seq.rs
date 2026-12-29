use std::collections::HashMap;
use std::clone::Clone;
//use std::io;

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
    
    cleanable.lower_ambiguity_q();
    cleanable.trim();
    assert!(cleanable.to_string() == "@MY_ID\nATNGG\n+\nAB!DE");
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
#[derive(Debug)]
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
        //assert!(min_qual <= 93, &format!("Invalid Phred quality: {}", &min_qual));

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
    /// new sequence object
    fn new (id: &str, seq: &str, qual: &str) -> Seq;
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
    /// Make a new cleanable sequence object
    fn new (id: &str, seq: &str, qual: &str) -> Seq{
        let mut thresholds = HashMap::new();
        thresholds.insert("min_avg_qual".to_string(),20.0);
        thresholds.insert("min_length".to_string(),100.0);
        thresholds.insert("min_trim_qual".to_string(),20.0);

        return Seq{
            id:     Self::sanitize_id(id),
            seq:    chomp(seq).to_string(),
            qual:   chomp(qual).to_string(),
            pairid: String::new(),
            thresholds: thresholds,
        };
    }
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
        let min_qual = *self.thresholds.entry("min_trim_qual".to_string())
            .or_insert(0.0) as u8;

        let mut trim5=0;
        let mut trim3=&self.qual.len()-0;
        
        // 5'
        for qual in self.qual.chars(){
            if qual as u8 - 33 < min_qual {
                trim5+=1;
            } else {
                break;
            }
        }

        // 3'
        for qual in self.qual.chars().rev() {
            if qual as u8  - 33 < min_qual {
                trim3-=1;
            } else {
                break;
            }
        }
        
        if trim5 >= trim3 {
            self.qual = String::new();
            self.seq  = String::new();
        } else {
            self.qual = self.qual[trim5..trim3].to_string();
            self.seq  = self.seq[trim5..trim3].to_string();
        }
    }

    /// Reports bool whether the read passes thresholds.
    fn is_high_quality(&mut self) -> bool {
        // fail if seq len is short
        let min_length = self.thresholds.get(&"min_length".to_string()).expect("min_length does not look like a number");
        let seq_len = self.seq.len() as f32;
        if seq_len < *min_length {
            //.parse::<i32>().unwrap();
            return false;
        }

        let mut total_qual = 0;
        for qual in self.qual.chars() {
            total_qual += qual as u32;
        }

        // fail if qual is low
        let avg_qual = (total_qual as f32/seq_len) - 33.0;
        let min_qual = self.thresholds.get(&"min_avg_qual".to_string()).expect("min_avg_qual does not look like a number");
        if avg_qual < *min_qual {
            return false;
        }

        return true;
    }

    fn to_string(&self) -> String {
        format_fastq(&self.id, &self.seq, &self.qual)
    }
    fn print(&self) -> () {
        println!("{}",self.to_string());
    }
} 

impl Clone for Seq {
    fn clone(&self) -> Seq {
        return Seq{
            id:     self.id.clone(),
            seq:    self.seq.clone(),
            qual:   self.qual.clone(),
            pairid: self.pairid.clone(),
            thresholds: self.thresholds.clone(),
        }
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
    let seq = seq.trim_end_matches(&['\r', '\n'][..]);
    let qual = qual.trim_end_matches(&['\r', '\n'][..]);

    format!("@{}\n{}\n+\n{}", id, seq, qual)
}
