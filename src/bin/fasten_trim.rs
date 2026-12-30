//! Trims reads using 0-based coordinates
//! 
//! # Examples
//! 
//! ## Adapters
//! 
//! ### Download the adapter files
//! 
//! ```bash
//! mkdir -pv $HOME/db
//! pushd $HOME/db # step into the db directory
//! git clone https://github.com/lskatz/adapterseqs
//! ADAPTERS=$(find $HOME/db/adapterseqs -name '*.fa')
//! popd # return to the original directory
//! ```
//! 
//! ### Trim the adapters
//! 
//! ```bash
//! cat file.fastq | \
//!   fasten_trim --adapterseqs <(echo -e ">test\nCTTT") > trimmed.fastq
//! 
//! cat $HOME/db/adapterseqs/adapters/*.fa > ./adapters.fasta
//! cat file.fastq | \
//!   fasten_trim --adapterseqs ./adapters.fasta > trimmed.fastq
//! ```
//! 
//! ## Blunt-end trim five bases from the right side
//! 
//! ```bash
//! cat file.fastq | fasten_trim -l -5 > trimmed.fastq
//! ```
//! 
//! ## Retain at most the first 100 bases
//!
//! ```bash
//! fasten_trim -l 100 < file.fastq > trimmed.fastq
//! ```
//!
//! ## Remove five bases from the left
//!
//! ```bash
//! fasten_trim -f 5 < file.fastq > trimmed.fastq
//! ```
//!
//! Reads with no remaining nucleotides are silently discarded.
//! 
//! # Usage
//! 
//! ```text
//! Usage: fasten_trim [-h] [-n INT] [-p] [-v] [-f INT] [-l INT]
//! 
//! Options:
//!     -h, --help          Print this help menu.
//!     -n, --numcpus INT   Number of CPUs (default: 1)
//!     -p, --paired-end    The input reads are interleaved paired-end
//!     -v, --verbose       Print more status messages
//!     -f, --first-base INT
//!                         The first base to keep (default: 0)
//!     -l, --last-base INT The last base to keep. (default: 0)
//!     -a, --adapterseqs path/to/file.fa
//!                         fasta file of adapters
//! ```
//! 
//! # Notes
//! 
//! The algorithm is as follows:
//! 
//! 1. marks the first and last bases for trimming as 0 and the last base, respectively
//! 2. if an adapter is found at the beginning of the sequence, then move the marker for where it will be trimmed.
//!   * If the revcom is found at the end, then the marker will be moved from the right side also.
//!   * Adapters will tried to be compared in a sliding window from left to right (fwd adapter) and in a sliding window from right to left (revcom, rev adapter)
//! 3. Compare the blunt end suggested trimming against where an adapter might be found and move the marker as the most inward possible
//! 4. Trim the sequence and quality strings
//! 
//! Making the output more explicit while combining both algorithms can involve a two step process:
//! 
//! ```bash
//! cat file.fastq | \
//!   fasten_trim --adapterseqs ./adapters.fasta | \
//!   fasten_trim -f 4 -l 99 > trimmed.fastq
//! ```
//! 
//! # Output
//! 
//! The deflines will be altered with a description of the trimming using key=value syntax, separated by spaces, e.g.,  
//! `@M03235:53:000000000-AHLTD:1:1101:1826:14428 trimmed_adapter_rev=TT trimmed_left=0 trimmed_right=249`  
//! or for a forward adapter,  
//! `@M03235:53:000000000-AHLTD:1:1101:1758:14922 trimmed_adapter_fwd=AA trimmed_left=2 trimmed_right=251`

extern crate fasten;
extern crate statistical;
extern crate getopts;
extern crate threadpool;

use std::fs::File;
use std::cmp::{min,max};
use std::process::exit;

use std::collections::HashMap;

use fasten::fasten_base_options;
use fasten::fasten_base_options_matches;
use fasten::logmsg;
use fasten::reverse_complement;
use fasten::io::fastq;
use fasten::io::seq::Seq;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

fn main(){
    let mut opts = fasten_base_options();

    // script-specific options
    opts.optopt("f","first-base","The first base to keep, zero-based inclusive (default: 0)","INT");
    opts.optopt("l","last-base","Exclusive right boundary. Zero means end of read (default: 0)","INT");
    opts.optopt("a","adapterseqs","fasta file of adapters","path/to/file.fa");

    let matches = fasten_base_options_matches("Blunt-end trims using 0-based coordinates", opts);

    let adapterseqs:String = {
        if matches.opt_present("adapterseqs") {
            matches.opt_str("adapterseqs")
                .expect("ERROR: could not understand parameter --adapterseqs")
        } else {
            "".to_string()
        }
    };

    // store the adapter sequences as a vector of strings
    let mut adapters:Vec<String> = Vec::new();
    if matches.opt_present("adapterseqs") && adapterseqs.len() > 0 {
        // check that the file path exists
        // if not, exit with an error
        if !std::path::Path::new(&adapterseqs).exists() {
            logmsg(format!("ERROR: adapter file {} does not exist", &adapterseqs));
            exit(1);
        }

        // read the adapter sequences from the fasta file
        adapters = read_fasta(&adapterseqs)
            .into_values()
            .collect();

        // Ensure that the analysis is reproducible by a simple sort.
        adapters.sort();
    }
    
    //if matches.opt_present("verbose") { 
    //    //logmsg(&adapters); 
    //    eprintln!("Adapters: {:?}", adapters);
    //    exit(3); 
    //}

    let first_base:usize ={
        if matches.opt_present("first-base") {
            matches.opt_str("first-base")
                .expect("ERROR: could not understand parameter --first-base")
                .parse()
                .expect("ERROR: --first-base is not an INT")
        } else {
            0
        }
    };

    let last_base:usize ={
        if matches.opt_present("last-base") {
            matches.opt_str("last-base")
                .expect("ERROR: could not understand parameter --last-base")
                .parse()
                .expect("ERROR: --last-base is not an INT")
        } else {
            0
        }
    };

    let _num_cpus:usize = {
      if matches.opt_present("numcpus") {
        /*
        matches.opt_str("numcpus")
            .expect("ERROR: could not understand parameter --numcpus")
            .parse()
            .expect("ERROR: --numcpus is not an INT");
        */
        logmsg("Warning: multithreading this script currently slows it down. Resetting to 1 cpu.  Avoid this warning by not using --numcpus");
        1 as usize
      } else {
        1 as usize
      }
    };
    
    // Read from stdin
    let my_file = File::open("/dev/stdin").expect("Could not open file");
    let my_buffer=BufReader::new(my_file);
    let fastq_reader = fastq::FastqReader::new(my_buffer);

    // Buffer fastq output
    let stdout  = io::stdout();
    let mut writer = BufWriter::new(stdout.lock());

    for seq in fastq_reader {
        // Pay attention to reads that are at least one nt long
        if let Some(trimmed) = trim_worker(
            seq,
            first_base,
            last_base,
            &adapters,
        ) {
            trimmed.write_fastq(&mut writer)
                .expect("ERROR: Could not write fastq entry");
        }
    }

    writer.flush()
        .expect("ERROR: could not flush fastq output");

}

/// Trim adapters and blunt ends from a FASTQ record.
///
/// Coordinates are zero-based and half-open [first_base, last_base).
/// A suggested last base of zero means no right-hand restriction.
///
/// Returns None if trimming removes the entire sequence.
fn trim_worker(
    mut seq: Seq,
    suggested_first_base: usize,
    suggested_last_base: usize,
    adapters: &[String],
) -> Option<Seq> {

    // Initially retain the entire sequence.
    let mut first_base = 0;
    let mut last_base = seq.len();

    // Record trimming information for the FASTQ header.
    let mut description = String::new();

    // Identify adapter trimming coordinates.
    for adapter in adapters {
        let adapter_length = adapter.len();

        // Ignore empty adapters and adapters longer than the read.
        if adapter_length == 0 || adapter_length > seq.len() {
            continue;
        }

        // An adapter spanning the entire read leaves nothing to retain.
        if adapter_length == seq.len() && seq.seq == *adapter {
            return None;
        }

        // Search for forward adapters, retaining the most
        // inward trimming coordinate across all matches.
        for position in 0..seq.len() - adapter_length {
            let adapter_end = position + adapter_length;

            if &seq.seq[position..adapter_end] == adapter {
                first_base = max(first_base, adapter_end);

                description.push_str(
                    &format!(" trimmed_adapter_fwd={}", adapter)
                );
            }
        }

        // Check whether the reverse complement is a suffix.
        let revcom = reverse_complement(adapter);

        if seq.seq.ends_with(&revcom) {
            let adapter_start = seq.len() - adapter_length;

            last_base = min(last_base, adapter_start);

            description.push_str(
                &format!(" trimmed_adapter_rev={}", revcom)
            );
        }
    }

    // Apply the requested left-hand trimming coordinate.
    first_base = max(first_base, suggested_first_base);

    // Apply the requested right-hand trimming coordinate.
    // Zero retains the existing convention of no restriction.
    if suggested_last_base > 0 {
        last_base = min(last_base, suggested_last_base);
    }

    // Silently discard reads with no remaining nucleotides.
    // This also handles overlapping adapters, crossed coordinates,
    // empty sequences and excessive left-hand trimming.
    if first_base >= last_base {
        return None;
    }

    // Record the inclusive coordinates of the retained bases.
    description.push_str(
        &format!(
            " trimmed_left={} trimmed_right={}",
            first_base,
            last_base - 1
        )
    );

    // Trim sequence and quality together using Seq.
    seq.trim_to(first_base, last_base);

    // Append trimming information to the existing identifier.
    seq.id.push_str(&description);

    Some(seq)
}

// Taken from https://medium.com/bioinformatics-with-rust/how-to-read-a-fasta-file-9472b77589f7
/// Read a fasta file and return a HashMap of the sequences
fn read_fasta(file_path: &str) -> HashMap<String, String> {
    let mut data = HashMap::new();
    let file = File::open(file_path).expect("Invalid filepath");
    let reader = BufReader::new(file);
    
    let mut seq_id = String::new();

    for line in reader.lines() {
        let line = line.unwrap();
        
        // Check if the line starts with '>' (indicating a sequence ID or header)
        if line.starts_with('>') {
            seq_id = line.trim_start_matches('>').to_string();
        } else {
            // If it's a DNA sequence line, insert or update the HashMap entry
            // If seq_id is not present, insert a new entry with an empty String
            // Then append the current line to the existing DNA sequence
            data.entry(seq_id.clone()).or_insert_with(String::new).push_str(&line);
        }
    }
    
    data
}

