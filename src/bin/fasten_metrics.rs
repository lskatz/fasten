//! Gives read metrics on a read set.
//! Values are given in a column delimited stdout.

//! # Examples

//! ```bash
//! cat testdata/four_reads.fastq | fasten_metrics | column -t
//! ```

//! # Usage
//! ```text

//! Usage: fasten_metrics [-h] [-n INT] [-p] [-v] [--each-read]

//! Options:
//!    -h, --help          Print this help menu.
//!    -n, --numcpus INT   Number of CPUs (default: 1)
//!    -p, --paired-end    The input reads are interleaved paired-end
//!    -v, --verbose       Print more status messages
//!        --each-read     Print the metrics for each read. This creates very
//!                        large output
//! ```
    
extern crate fasten;
extern crate statistical;
extern crate getopts;
extern crate threadpool;

use std::collections::BTreeMap;
use std::fs::File;
use std::io::BufReader;
use std::io::BufRead;
use std::io;
//use std::f32;
use std::f64;
use std::sync::mpsc::channel;

use threadpool::ThreadPool;
use fasten::fasten_base_options;
use fasten::fasten_base_options_matches;
use fasten::logmsg;

fn main(){
    let mut opts = fasten_base_options();

    // script-specific options
    opts.optflag("","each-read","Print the metrics for each read. This creates very large output");

    let matches = fasten_base_options_matches("Gives read metrics on a read set.", opts);

    if matches.opt_present("paired-end") {
        logmsg("WARNING: --paired-end is not utilized in this script");
    }

    let each_read :bool=matches.opt_present("each-read");
    let num_cpus:usize = {
        let requested_cpus:usize = if matches.opt_present("numcpus") {
            matches.opt_str("numcpus")
                .expect("ERROR parsing --numcpus")
                .parse()
                .expect("ERROR: numcpus is not an integer")
        } else {
            1
        };
        if requested_cpus == 0 {
            logmsg("WARNING: --numcpus cannot be 0. Resetting to 1.");
            1
        } else {
            requested_cpus
        }
    };

    let filename = "/dev/stdin";
    
    // Header
    if each_read {
        each_read_metrics(&filename, num_cpus);
    } else {
        summary_metrics(&filename, num_cpus);
    }
}

fn each_read_metrics(filename: &str, num_cpus: usize) {
    println!("readID\treadLength\tavgQual");
    
    // read the file
    let my_file = File::open(&filename).expect("Could not open file");
    let my_buffer=BufReader::new(my_file);
    let mut buffer_iter = my_buffer.lines();

    if num_cpus <= 1 {
        while let Some((id, seq, qual)) = next_fastq_record(&mut buffer_iter) {
            let read_id = id.strip_prefix('@').unwrap_or(&id);
            let my_avg_qual = avg_qual(qual.as_bytes(), 33);
            println!("{}\t{}\t{:.2}", read_id, seq.len(), my_avg_qual);
        };
        return;
    }

    let pool = ThreadPool::new(num_cpus);
    let (tx, rx) = channel::<(u64, String, usize, f64)>();
    let mut read_index: u64 = 0;

    while let Some((id, seq, qual)) = next_fastq_record(&mut buffer_iter) {
        let tx2 = tx.clone();
        let this_read_index = read_index;
        read_index += 1;
        pool.execute(move || {
            let read_id = id.strip_prefix('@').unwrap_or(&id).to_string();
            let my_avg_qual = avg_qual(qual.as_bytes(), 33);
            tx2.send((this_read_index, read_id, seq.len(), my_avg_qual))
                .expect("ERROR: could not send each-read metrics from worker");
        });
    }

    pool.join();
    drop(tx);

    let mut results_by_index: BTreeMap<u64, (String, usize, f64)> = BTreeMap::new();
    let mut next_index_to_print: u64 = 0;
    for (read_idx, read_id, read_length, my_avg_qual) in rx {
        results_by_index.insert(read_idx, (read_id, read_length, my_avg_qual));
        while let Some((id, len, avgq)) = results_by_index.remove(&next_index_to_print) {
            println!("{}\t{}\t{:.2}", id, len, avgq);
            next_index_to_print += 1;
        }
    }
}

fn summary_metrics(filename: &str, num_cpus: usize) {
    println!("totalReadLength\tnumReads\tavgReadLength\tavgQual");
    
    // read the file
    let my_file = File::open(&filename).expect("Could not open file");
    let my_buffer=BufReader::new(my_file);
    let mut buffer_iter = my_buffer.lines();

    if num_cpus <= 1 {
        let mut read_length :Vec<f64> = vec![];
        let mut read_qual   :Vec<u8>  = vec![];

        while let Some((_id, seq, qual)) = next_fastq_record(&mut buffer_iter) {
            read_length.push(seq.len() as f64);
            read_qual.extend(qual.into_bytes().into_iter());
        }
        let num_reads = read_length.len() as u64;
        let total_length = read_length.iter().fold(0.0,|a,&b| a+b);
        let avg_read_length = if num_reads == 0 {0.0} else {total_length as f64 / num_reads as f64};
        println!("{}\t{}\t{}\t{:.2}", total_length, num_reads, avg_read_length, avg_qual(&read_qual, 33));
        return;
    }

    let pool = ThreadPool::new(num_cpus);
    let (tx, rx) = channel::<(u64, f64, u64)>();
    let mut num_reads:u64 = 0;

    while let Some((_id, seq, qual)) = next_fastq_record(&mut buffer_iter) {
        num_reads += 1;
        let tx2 = tx.clone();
        pool.execute(move || {
            tx2.send((seq.len() as u64, sum_qual_error_probability(qual.as_bytes(), 33), qual.len() as u64))
                .expect("ERROR: could not send summary metrics from worker");
        });
    }

    pool.join();
    drop(tx);

    let mut total_length:u64 = 0;
    let mut total_qual_error_probability:f64 = 0.0;
    let mut total_qual_bases:u64 = 0;
    for (read_length, qual_error_probability, qual_len) in rx {
        total_length += read_length;
        total_qual_error_probability += qual_error_probability;
        total_qual_bases += qual_len;
    }

    let avg_read_length = if num_reads == 0 {0.0} else {total_length as f64 / num_reads as f64};
    let avg_qual_score = avg_qual_from_error_probability_sum(total_qual_error_probability, total_qual_bases);
    println!("{}\t{}\t{}\t{:.2}", total_length, num_reads, avg_read_length, avg_qual_score);
}

fn next_fastq_record<I>(buffer_iter: &mut I) -> Option<(String, String, String)>
where
    I: Iterator<Item = io::Result<String>>,
{
    let id = match buffer_iter.next() {
        Some(line) => line.expect("Expected an ID line"),
        None => return None,
    };

    let seq = buffer_iter
        .next()
        .expect("Expected a sequence line")
        .expect("Expected a sequence line");
    buffer_iter
        .next()
        .expect("Expected a plus line")
        .expect("Expected a plus line");
    let qual = buffer_iter
        .next()
        .expect("Expected a qual line")
        .expect("Expected a qual line");

    Some((id, seq, qual))
}

fn avg_qual_from_error_probability_sum(sum_error_probability: f64, total_bases: u64) -> f64 {
    if total_bases == 0 {
        return 0.0;
    }
    let avg_error_probability = sum_error_probability / total_bases as f64;
    -10.0 * avg_error_probability.log10()
}

fn sum_qual_error_probability(qual: &[u8], ascii_base: u8) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }

    let ten: f64 = 10.0;
    let mut prob: [f64; 256] = [0.0; 256];
    for byte_value in (ascii_base as usize)..256 {
        let phred: f64 = (byte_value - ascii_base as usize) as f64;
        prob[byte_value] = ten.powf(-phred / 10.0);
    }

    qual.iter().map(|&q| prob[q as usize]).sum()
}

/// Calculates average quality value from a vector of quality bytes
fn avg_qual(qual: &[u8], ascii_base: u8) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    
    // Precompute Phred => probability (P = 10^(-Q/10)) once per call
    // instead of calling powf for every base
    let ten: f64 = 10.0;
    let mut prob: [f64; 256] = [0.0; 256];
    for byte_value in (ascii_base as usize)..256 {
        let phred: f64 = (byte_value - ascii_base as usize) as f64;
        prob[byte_value] = ten.powf(-phred / 10.0);
    }

    let sum: f64 = qual.iter().map(|&q| prob[q as usize]).sum();
    let avg_prob = sum / qual.len() as f64;
    
    // Convert average probability back to Phred score
    -10.0 * avg_prob.log10()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_avg_qual() {
        // 'I' is Phred 40; a uniform quality string averages to itself
        let easy_qual = "IIIIIIIIIIII";
        let obs = avg_qual(easy_qual.as_bytes(), 33);
        assert!((obs - 40.0).abs() < 1e-9, "Tried to calculate average quality for {}", easy_qual);

        // first read in four_reads.fastq
        let hard_qual = "8AB*2D>C1'02C+=I@IEFHC7&-E5',I?E*33E/@3#68B%\"!B-/2%(G=*@D052IA!('7-*$+A6>.$89,-CG71=AGAE3&&#=2B.+I<E";
        let hard = avg_qual(hard_qual.as_bytes(), 33);
        assert!(hard > 0.0 && hard < 40.0, "got {}", hard);

        assert_eq!(avg_qual(b"", 33), 0.0);
    }
}
