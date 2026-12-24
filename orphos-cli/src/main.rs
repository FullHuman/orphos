//! # Orphos CLI - Command-Line Gene Finder
//!
//! A command-line interface for the Orphos prokaryotic gene finding algorithm.
//!
//! ## Usage
//!
//! ```bash
//! # Basic gene prediction
//! orphos-cli -i genome.fasta -o genes.gbk
//!
//! # Output in GFF format
//! orphos-cli -i genome.fasta -f gff -o genes.gff
//!
//! # Metagenomic mode for short contigs
//! orphos-cli -i contigs.fasta -p meta -o genes.gff
//!
//! # Closed ends for complete genomes
//! orphos-cli -i genome.fasta -c -o genes.gbk
//! ```
//!
//! ## Options
//!
//! - `-i, --input <FILE>`: Input FASTA file (default: stdin)
//! - `-o, --output <FILE>`: Output file (default: stdout)
//! - `-f, --format <FORMAT>`: Output format: gbk, gff, sco, gca, bed (default: gbk)
//! - `-p, --mode <MODE>`: Analysis mode: single or meta (default: single)
//! - `-c, --closed`: Closed ends (no genes off edges)
//! - `-r, --circular`: Circular sequences (find genes across the origin, none off edges)
//! - `-m, --mask`: Mask runs of N's
//! - `-q, --quiet`: Suppress progress messages
//! - `-g, --translation-table <TABLE>`: Translation table 1-25 (default: auto)
//! - `-a, --proteins <FILE>`: Also write the protein translations of the genes (FASTA)
//! - `-d, --nucleotides <FILE>`: Also write the nucleotide sequences of the genes (FASTA)
//!
//! ## Examples
//!
//! ### Single Genome Analysis
//!
//! ```bash
//! orphos-cli -i ecoli.fasta -f gff -o ecoli.gff
//! ```
//!
//! ### Metagenomic Assembly
//!
//! ```bash
//! orphos-cli -i metagenome.fasta -p meta -f gff -o predictions.gff
//! ```
//!
//! ### Complete Circular Genome
//!
//! ```bash
//! orphos-cli -i plasmid.fasta -r -o plasmid.gbk
//! ```
//!
//! ```bash
//! orphos-cli -i plasmid.fasta -r -f gff -o plasmid.gff
//! ```

use clap::{Arg, ArgAction, Command};
use orphos_core::config::{OrphosConfig, OutputFormat};
use orphos_core::output::{write_all_results, write_nucleotides_format, write_proteins_format};
use orphos_core::*;
use std::fs::File;
use std::io::{self, BufWriter, Write};

/// Stack size for the analysis thread.
///
/// Gene finding keeps a few large tables on the stack; the main thread's
/// default stack (1 MiB on Windows) is too small for them.
const ANALYSIS_STACK_SIZE: usize = 64 * 1024 * 1024;

/// Main entry point for the Orphos CLI application.
///
/// Runs [`run`] on a thread with a large stack and reports its error.
fn main() {
    let worker = std::thread::Builder::new()
        .name("orphos".to_string())
        .stack_size(ANALYSIS_STACK_SIZE)
        .spawn(|| run().map_err(|error| error.to_string()))
        .expect("failed to spawn the analysis thread");
    match worker.join() {
        Ok(Ok(())) => {}
        Ok(Err(message)) => {
            eprintln!("Error: {message}");
            std::process::exit(1);
        }
        Err(_) => std::process::exit(101),
    }
}

/// Parses command-line arguments, configures Orphos, analyzes input sequences,
/// and writes results in the requested format.
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let matches = Command::new("orphos")
        .version(env!("CARGO_PKG_VERSION"))
        .about("Prokaryotic gene finding algorithm")
        .arg(
            Arg::new("input")
                .short('i')
                .long("input")
                .value_name("FILE")
                .help("Input FASTA file (default: stdin)"),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .value_name("FILE")
                .help("Output file (default: stdout)"),
        )
        .arg(
            Arg::new("format")
                .short('f')
                .long("format")
                .value_name("FORMAT")
                .help("Output format: gbk, gff, sco, gca, bed")
                .default_value("gbk"),
        )
        .arg(
            Arg::new("mode")
                .short('p')
                .long("mode")
                .value_name("MODE")
                .help("Analysis mode: single or meta")
                .default_value("single"),
        )
        .arg(
            Arg::new("closed")
                .short('c')
                .long("closed")
                .action(ArgAction::SetTrue)
                .help("Closed ends (no genes off edges)"),
        )
        .arg(
            Arg::new("circular")
                .short('r')
                .long("circular")
                .action(ArgAction::SetTrue)
                .help("Circular sequences (find genes across the origin, none off edges)"),
        )
        .arg(
            Arg::new("mask")
                .short('m')
                .long("mask")
                .action(ArgAction::SetTrue)
                .help("Mask runs of N's"),
        )
        .arg(
            Arg::new("quiet")
                .short('q')
                .long("quiet")
                .action(ArgAction::SetTrue)
                .help("Quiet mode"),
        )
        .arg(
            Arg::new("training")
                .short('t')
                .long("training")
                .value_name("FILE")
                .help("Training file"),
        )
        .arg(
            Arg::new("proteins")
                .short('a')
                .long("proteins")
                .value_name("FILE")
                .help("Also write the protein translations of the genes (FASTA)"),
        )
        .arg(
            Arg::new("nucleotides")
                .short('d')
                .long("nucleotides")
                .value_name("FILE")
                .help("Also write the nucleotide sequences of the genes (FASTA)"),
        )
        .arg(
            Arg::new("translation-table")
                .short('g')
                .long("translation-table")
                .value_name("TABLE")
                .help("Translation table (1-25)"),
        )
        .get_matches();

    // Parse options
    let mut options = OrphosConfig {
        metagenomic: matches.get_one::<String>("mode").map(|s| s.as_str()) == Some("meta"),
        closed_ends: matches.get_flag("closed"),
        circular: matches.get_flag("circular"),
        mask_n_runs: matches.get_flag("mask"),
        quiet: matches.get_flag("quiet"),
        // training_file: matches.get_one::<String>("training").cloned(),
        ..Default::default()
    };

    if options.circular && options.closed_ends {
        return Err("Cannot use --circular together with --closed".into());
    }

    if let Some(tt_str) = matches.get_one::<String>("translation-table") {
        let tt: u8 = tt_str
            .parse()
            .map_err(|_| "Invalid translation table number")?;
        if !(1..=25).contains(&tt) || tt == 7 || tt == 8 || (17..=20).contains(&tt) {
            return Err("Invalid translation table specified".into());
        }
        options.translation_table = Some(tt);
    }

    options.output_format = match matches.get_one::<String>("format").unwrap().as_str() {
        "gbk" | "genbank" => OutputFormat::Genbank,
        "gff" => OutputFormat::Gff,
        "sco" => OutputFormat::Sco,
        "gca" => OutputFormat::Gca,
        "bed" => OutputFormat::Bed,
        _ => return Err("Invalid output format".into()),
    };

    let orphos = OrphosAnalyzer::new(options);
    let proteins_path = matches.get_one::<String>("proteins");
    let nucleotides_path = matches.get_one::<String>("nucleotides");
    // The bases are kept only when a FASTA output needs them.
    let (results, sequences) = if let Some(input_file) = matches.get_one::<String>("input") {
        let records = sequence::io::read_fasta_sequences(input_file)?;
        let kept = (proteins_path.is_some() || nucleotides_path.is_some()).then(|| records.clone());
        (orphos.analyze_sequences(records)?, kept)
    } else {
        unimplemented!("Reading from stdin is not yet implemented");
    };

    // Write output
    let mut writer: Box<dyn Write> = if let Some(output_file) = matches.get_one::<String>("output")
    {
        Box::new(BufWriter::new(File::create(output_file)?))
    } else {
        Box::new(BufWriter::new(io::stdout()))
    };

    write_all_results(&mut writer, &results, orphos.config.output_format)?;

    if let Some(sequences) = &sequences {
        if let Some(path) = proteins_path {
            let mut file = BufWriter::new(File::create(path)?);
            for (result, (_, _, bases)) in results.iter().zip(sequences) {
                write_proteins_format(&mut file, result, bases)?;
            }
            file.flush()?;
        }
        if let Some(path) = nucleotides_path {
            let mut file = BufWriter::new(File::create(path)?);
            for (result, (_, _, bases)) in results.iter().zip(sequences) {
                write_nucleotides_format(&mut file, result, bases)?;
            }
            file.flush()?;
        }
    }

    if !matches.get_flag("quiet") {
        eprintln!(
            "Analysis complete! Found {} genes in {} sequences.",
            results.iter().map(|r| r.genes.len()).sum::<usize>(),
            results.len()
        );
        // Debug: show total dicodons if available
        let total_dicodons: u32 = results.iter().map(|r| r.training_used.total_dicodons).sum();
        if total_dicodons > 0 {
            eprintln!("Total dicodons counted: {}", total_dicodons);
        }
    }

    Ok(())
}
