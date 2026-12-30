//! Trim and filter reads
//! # Examples
//! 
//! ```bash
//! cat testdata/four_lines.fastq | \
//!   fasten_clean > out.fastq
//! ```
//! ## more options
//! ```bash
//! cat testdata | \
//!   fasten_clean --min-avg-quality 25 --min-trim-quality 25 \
//!   > out.fastq
//! 
//! ```
//! 
//! # Usage
//! ```text
//! Usage: fasten_clean [-h] [-n INT] [-p] [-v] [--min-length INT] [--min-avg-quality FLOAT] [--min-trim-quality INT]
//!
//!    Options:
//!        -h, --help          Print this help menu.
//!        -n, --numcpus INT   Number of CPUs (default: 1)
//!        -p, --paired-end    The input reads are interleaved paired-end
//!        -v, --verbose       Print more status messages
//!            --min-length INT
//!                            Minimum length for each read in bp
//!            --min-avg-quality FLOAT
//!                            Minimum average quality for each read
//!            --min-trim-quality INT
//!                            Trim the edges of each read until a nucleotide of at
//!                            least X quality is found
//! ```

extern crate getopts;
extern crate fasten;

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};

use fasten::fasten_base_options;
use fasten::fasten_base_options_matches;
use fasten::io::fastq;
//use fasten::logmsg;
use fasten::io::seq::Seq;

fn main(){
    let mut opts = fasten_base_options();

    // script-specific options
    opts.optopt("","min-length","Minimum length for each read in bp","INT");
    opts.optopt("","min-avg-quality","Minimum average quality for each read","FLOAT");
    opts.optopt("","min-trim-quality","Trim the edges of each read until a nucleotide of at least X quality is found","INT");

    let matches = fasten_base_options_matches("Trims and filters reads", opts);

    let mut min_length :usize = 0;
    if matches.opt_present("min-length") {
        min_length = matches.opt_str("min-length")
            .expect("ERROR: could not read the minimum length parameter")
            .parse()
            .expect("ERROR: min-length is not an integer");
    }

    let mut min_avg_qual :f64 = 0.0;
    if matches.opt_present("min-avg-quality") {
        min_avg_qual = matches.opt_str("min-avg-quality")
            .expect("ERROR: could not read the minimum average quality parameter")
            .parse()
            .expect("ERROR: min-avg-qual is not an integer");
    }

    let mut min_trim_qual :u8 = 0;
    if matches.opt_present("min-trim-quality") {
        min_trim_qual = matches.opt_str("min-trim-quality")
            .expect("ERROR: could not read the minimum trim quality parameter")
            .parse()
            .expect("ERROR: min-trim-qual is not an integer");
    }

    let paired_end:bool = matches.opt_present("paired-end");

    let _num_cpus:usize = {
        if matches.opt_present("numcpus") {
            matches.opt_str("numcpus").expect("ERROR parsing --numcpus")
                .parse()
                .expect("ERROR: numcpus is not an integer")
        } else {
            1
        }
    };

    // Read the file and send seqs to threads
    let my_file = File::open("/dev/stdin").expect("Could not open file");
    let my_buffer=BufReader::new(my_file);
    let fastq_reader = fastq::FastqReader::new(my_buffer);
    let fastq_iter = fastq_reader.into_iter();

    // Buffer fastq output to reduce system calls
    let stdout = io::stdout();
    let mut writer = BufWriter::new(stdout.lock());

    // Process either one read or one pair at a time.
    let group_size = if paired_end { 2 } else { 1 };
    let mut reads: Vec<Seq> = Vec::with_capacity(group_size);

    for mut read in fastq_iter {
        // Trim sequence and quality together
        read.trim_quality(min_trim_qual);

        // Collect the read and potentially wait for its mate
        reads.push(read);
        if reads.len() < group_size {
            continue;
        }

        // Every read in the group must pass all filters.
        let passed = reads.iter().all(|read| {
            // Discard if either of the reads is empty esp from trimming
            if read.is_empty() {
                return false;
            }
            // Check min length
            if read.len() < min_length {
                return false;
            }

            // Check average quality after trimming.
            match read.phred_of_mean_error() {
                // Return true (passing) if the average quality is over zero
                // but at least 1e-12 given rounding errors
                Some(avg) => avg + 1e-12 >= min_avg_qual,
                None => false,
            }
        });
        
        // Output the entire group only if all reads passed.
        if passed {
            for read in &reads {
                read.write_fastq(&mut writer)
                    .expect("ERROR: Could not write FASTQ record");
            }
        }

        // Clear the buffer for the next set of read(s)
        reads.clear();
    }

    // Detect an incomplete final pair
    if !reads.is_empty() { 
        panic!("ERROR: Missing mate for read {}", reads[0].id);
    }

    writer.flush().expect("ERROR: Could not flush fastq output to stdout");

}

