//! Circular mode (`-r`) on a genome whose record begins elsewhere.
//!
//! Prodigal has no circular mode, so the reference is the genome itself: its
//! genes are the same ones wherever on the chromosome the record begins.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

use assert_cmd::Command;
use tempfile::TempDir;

/// A complete, circular chromosome.
const GENOME: &str = "tests/data/single/NC_008512.1.fasta";

/// Begin and end, counted from 1, and strand. A gene across the origin begins
/// after it ends.
type Location = (usize, usize, char);

struct Output {
    gff: String,
    /// The CDS locations of the GenBank output.
    genbank: BTreeSet<String>,
    /// Sequence of the protein at every location.
    proteins: BTreeMap<Location, String>,
}

fn read_genome() -> String {
    fs::read_to_string(Path::new(GENOME))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect()
}

fn run(sequence: &str, options: &[&str]) -> Output {
    let directory = TempDir::new().unwrap();
    let path = |name: &str| directory.path().join(name).to_str().unwrap().to_string();
    fs::write(path("genome.fasta"), format!(">genome\n{sequence}\n")).unwrap();
    for format in ["gff", "gbk"] {
        Command::cargo_bin("orphos")
            .unwrap()
            .args(["-q", "-i", &path("genome.fasta"), "-f", format])
            .args(["-o", &path(format), "-a", &path("proteins")])
            .args(options)
            .assert()
            .success();
    }

    let proteins = fs::read_to_string(path("proteins"))
        .unwrap()
        .split('>')
        .skip(1)
        .map(|record| {
            let (header, protein) = record.split_once('\n').unwrap();
            let fields: Vec<&str> = header.split(" # ").collect();
            let strand = if fields[3] == "1" { '+' } else { '-' };
            let location = (
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
                strand,
            );
            (location, protein.replace('\n', ""))
        })
        .collect();
    let genbank = fs::read_to_string(path("gbk"))
        .unwrap()
        .lines()
        .filter_map(|line| line.trim().strip_prefix("CDS "))
        .map(|location| location.trim().to_string())
        .collect();
    Output {
        gff: fs::read_to_string(path("gff")).unwrap(),
        genbank,
        proteins,
    }
}

/// The GenBank location of a gene in a genome of `length` bases.
fn genbank_location((begin, end, strand): Location, length: usize) -> String {
    let location = match (begin > end, strand) {
        (false, _) => format!("{begin}..{end}"),
        (true, _) => format!("join({begin}..{length},1..{end})"),
    };
    match strand {
        '-' => format!("complement({location})"),
        _ => location,
    }
}

fn assert_rotation_keeps_the_genes(options: &[&str]) {
    let genome = read_genome();
    let options = [&["-r"], options].concat();
    for trimmed in 0..3 {
        let genome = &genome[..genome.len() - trimmed];
        let length = genome.len();
        let expected = run(genome, &options).proteins;
        assert!(expected.len() > 150, "{} genes", expected.len());

        for strand in ['+', '-'] {
            let &(begin, end, _) = expected
                .keys()
                .find(|gene| gene.2 == strand && gene.0 > 40_000 && gene.0 + 600 < gene.1)
                .unwrap();
            // The origin inside of the gene, in each of its reading frames,
            // and right before and after it.
            for origin in [begin - 1, begin, begin + 299, begin + 301, end - 1, end] {
                let rotated = format!("{}{}", &genome[origin..], &genome[..origin]);
                let actual = run(&rotated, &options);

                let moved = |position: usize| (position + length - origin - 1) % length + 1;
                let expected: BTreeMap<Location, String> = expected
                    .iter()
                    .map(|(gene, protein)| {
                        ((moved(gene.0), moved(gene.1), gene.2), protein.clone())
                    })
                    .collect();
                let context = format!("{options:?}, length {length}, origin {origin}");
                assert_eq!(actual.proteins, expected, "{context}");

                let gene = (moved(begin), moved(end), strand);
                assert!(actual.proteins.contains_key(&gene), "{context}");
                let is_across = (begin..end).contains(&origin);
                assert_eq!(gene.0 > gene.1, is_across, "{context}");
                // Two lines for each gene across the origin.
                assert_eq!(
                    actual.gff.matches("circular_wrap=1").count(),
                    2 * expected.keys().filter(|gene| gene.0 > gene.1).count(),
                    "{context}"
                );
                assert_eq!(
                    actual.genbank,
                    expected
                        .keys()
                        .map(|&gene| genbank_location(gene, length))
                        .collect(),
                    "{context}"
                );
            }
        }
    }
}

#[test]
fn rotated_genome_has_the_same_genes_in_single_mode() {
    assert_rotation_keeps_the_genes(&[]);
}

#[test]
fn rotated_genome_has_the_same_genes_in_meta_mode() {
    assert_rotation_keeps_the_genes(&["-p", "meta"]);
}
