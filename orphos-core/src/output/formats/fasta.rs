use std::io::Write;

use bio::bio_types::strand::Strand;

use crate::{
    results::OrphosResults,
    sequence::genetic_code::{codon_index, genetic_code},
    types::{Gene, OrphosError, StartType},
};

/// Residues per line of a protein record, as Prodigal writes them.
const PROTEIN_LINE_WIDTH: usize = 60;

/// Bases per line of a nucleotide record, as Prodigal writes them.
const NUCLEOTIDE_LINE_WIDTH: usize = 70;

/// Write the protein translations of the genes of one sequence, as Prodigal's
/// `-a` option does. `sequence` is the bases of the sequence the results are for.
pub fn write_proteins_format<W: Write>(
    writer: &mut W,
    results: &OrphosResults,
    sequence: &[u8],
) -> Result<(), OrphosError> {
    let table = results.training_used.translation_table;
    let code = genetic_code(table).ok_or_else(|| {
        OrphosError::InvalidSequence(format!("no genetic code for translation table {table}"))
    })?;
    for (i, gene) in results.genes.iter().enumerate() {
        let bases = gene_bases(gene, sequence);
        let mut protein: Vec<u8> = bases
            .chunks_exact(3)
            .map(|codon| {
                codon_index(codon[0], codon[1], codon[2]).map_or(b'X', |index| code[index])
            })
            .collect();
        // Prodigal writes the first residue of a gene that starts with GTG or
        // TTG as M, whatever the table says about that codon. A gene that
        // starts at the sequence edge has no start codon, so it keeps its
        // translation.
        let first = protein
            .first_mut()
            .filter(|_| !matches!(gene.annotation.start_type, StartType::Edge));
        if let Some(first) = first {
            *first = b'M';
        }
        write_record_header(writer, results, gene, i)?;
        write_wrapped(writer, &protein, PROTEIN_LINE_WIDTH)?;
    }
    Ok(())
}

/// Write the nucleotide sequences of the genes of one sequence, as Prodigal's
/// `-d` option does. Genes on the reverse strand are written as their reverse
/// complement. `sequence` is the bases of the sequence the results are for.
pub fn write_nucleotides_format<W: Write>(
    writer: &mut W,
    results: &OrphosResults,
    sequence: &[u8],
) -> Result<(), OrphosError> {
    for (i, gene) in results.genes.iter().enumerate() {
        write_record_header(writer, results, gene, i)?;
        write_wrapped(writer, &gene_bases(gene, sequence), NUCLEOTIDE_LINE_WIDTH)?;
    }
    Ok(())
}

/// The bases of a gene on its coding strand, from the start codon to the
/// stop codon, as Prodigal writes them: in upper case, and N for every letter
/// other than A, C, G and T. A gene that wraps the origin of a circular
/// sequence (`begin > end`) is read across the origin.
fn gene_bases(gene: &Gene, sequence: &[u8]) -> Vec<u8> {
    let begin = gene.coordinates.begin;
    let end = gene.coordinates.end;
    let mut bases: Vec<u8> = if begin > end {
        [&sequence[begin - 1..], &sequence[..end]].concat()
    } else {
        sequence[begin - 1..end].to_vec()
    };
    for base in &mut bases {
        *base = match base.to_ascii_uppercase() {
            base @ (b'A' | b'C' | b'G' | b'T') => base,
            _ => b'N',
        };
    }
    match gene.coordinates.strand {
        Strand::Reverse => reverse_complement(&bases),
        Strand::Forward | Strand::Unknown => bases,
    }
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|base| match *base {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        })
        .collect()
}

/// Write the header of the record of a gene, in Prodigal's form:
/// `>{sequence}_{number} # {begin} # {end} # {strand} # {annotation}`. The
/// annotation is the `ID=...` part of the GFF attributes, without the scores.
fn write_record_header<W: Write>(
    writer: &mut W,
    results: &OrphosResults,
    gene: &Gene,
    index: usize,
) -> Result<(), OrphosError> {
    let strand = match gene.coordinates.strand {
        Strand::Reverse => -1,
        Strand::Forward | Strand::Unknown => 1,
    };
    writeln!(
        writer,
        ">{}_{} # {} # {} # {} # {}",
        results.sequence_info.header,
        index + 1,
        gene.coordinates.begin,
        gene.coordinates.end,
        strand,
        gene.annotation
    )?;
    Ok(())
}

fn write_wrapped<W: Write>(
    writer: &mut W,
    residues: &[u8],
    line_width: usize,
) -> Result<(), OrphosError> {
    for line in residues.chunks(line_width) {
        writer.write_all(line)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use bio::bio_types::strand::Strand;

    use crate::{
        results::{OrphosResults, SequenceInfo},
        types::{Gene, GeneAnnotation, GeneCoordinates, StartType, Training},
    };

    use super::*;

    /// Results of one sequence of the given length holding the given genes.
    fn results_with(genes: Vec<Gene>, translation_table: i32) -> OrphosResults {
        OrphosResults {
            genes,
            sequence_info: SequenceInfo {
                number: 1,
                header: "seq".to_string(),
                length: 0,
                description: None,
                gc_content: 0.5,
                num_genes: 1,
            },
            training_used: Training {
                translation_table,
                ..Training::default()
            }
            .into(),
            metagenomic_model: None,
        }
    }

    /// A gene from 1-based `begin` to `end`, with the given start type and
    /// edge flags.
    fn gene(
        begin: usize,
        end: usize,
        strand: Strand,
        start_type: StartType,
        partial_left: bool,
    ) -> Gene {
        Gene {
            coordinates: GeneCoordinates {
                begin,
                end,
                strand,
                ..Default::default()
            },
            annotation: GeneAnnotation {
                identifier: "1_1".to_string(),
                is_partial_left: partial_left,
                start_type,
                ..Default::default()
            },
            ..Default::default()
        }
    }

    type Writer = fn(&mut Vec<u8>, &OrphosResults, &[u8]) -> Result<(), OrphosError>;

    fn render(write: Writer, results: &OrphosResults, sequence: &[u8]) -> String {
        let mut buffer = Vec::new();
        write(&mut buffer, results, sequence).unwrap();
        String::from_utf8(buffer).unwrap()
    }

    fn proteins(results: &OrphosResults, sequence: &[u8]) -> String {
        render(write_proteins_format, results, sequence)
    }

    fn nucleotides(results: &OrphosResults, sequence: &[u8]) -> String {
        render(write_nucleotides_format, results, sequence)
    }

    #[test]
    fn test_minus_strand_gene_is_reverse_complemented_and_translated() {
        // The coding strand of the gene is ATG GCT TAA (M A *). On the forward
        // strand it is the reverse complement, at 1-based positions 4 to 12.
        let sequence = b"CCCTTAAGCCATCCC";
        let results = results_with(
            vec![gene(4, 12, Strand::Reverse, StartType::Atg, false)],
            11,
        );

        let nucleotide_output = nucleotides(&results, sequence);
        assert_eq!(nucleotide_output.lines().nth(1), Some("ATGGCTTAA"));

        let protein_output = proteins(&results, sequence);
        let mut lines = protein_output.lines();
        assert!(
            lines
                .next()
                .unwrap()
                .starts_with(">seq_1 # 4 # 12 # -1 # ID=1_1;partial=00;start_type=ATG;")
        );
        assert_eq!(lines.next(), Some("MA*"));
    }

    #[test]
    fn test_ambiguous_bases_are_written_as_n_on_both_strands() {
        // Prodigal knows no base but A, C, G and T, and writes any other as N.
        let forward = results_with(vec![gene(1, 9, Strand::Forward, StartType::Atg, false)], 11);
        let output = nucleotides(&forward, b"atgRCTTAA");
        assert_eq!(output.lines().nth(1), Some("ATGNCTTAA"));
        assert_eq!(proteins(&forward, b"atgRCTTAA").lines().nth(1), Some("MX*"));

        let reverse = results_with(vec![gene(1, 9, Strand::Reverse, StartType::Atg, false)], 11);
        let output = nucleotides(&reverse, b"TTAAGRCAT");
        assert_eq!(output.lines().nth(1), Some("ATGNCTTAA"));
    }

    #[test]
    fn test_alternative_start_codon_is_written_as_met() {
        // GTG is Val in the standard code, but Prodigal writes the first
        // residue of a gene with a start codon as M.
        let sequence = b"GTGTAA";
        let results = results_with(vec![gene(1, 6, Strand::Forward, StartType::Gtg, false)], 11);
        assert_eq!(proteins(&results, sequence).lines().nth(1), Some("M*"));
    }

    #[test]
    fn test_gene_running_off_the_left_edge_keeps_its_first_codon() {
        // A gene that starts at the sequence edge has no start codon, so its
        // first residue is translated as it is.
        let sequence = b"GCTTAA";
        let results = results_with(vec![gene(1, 6, Strand::Forward, StartType::Edge, true)], 11);
        assert_eq!(proteins(&results, sequence).lines().nth(1), Some("A*"));
    }

    #[test]
    fn test_translation_uses_the_table_in_use() {
        // TGA is a stop codon in the standard code and Trp in table 4.
        let sequence = b"ATGTGATAA";
        let standard = results_with(vec![gene(1, 9, Strand::Forward, StartType::Atg, false)], 11);
        let table_4 = results_with(vec![gene(1, 9, Strand::Forward, StartType::Atg, false)], 4);
        assert_eq!(proteins(&standard, sequence).lines().nth(1), Some("M**"));
        assert_eq!(proteins(&table_4, sequence).lines().nth(1), Some("MW*"));
    }

    #[test]
    fn test_records_wrap_proteins_at_60_and_nucleotides_at_70() {
        // 150 codons of Ala, then a stop codon: 151 residues.
        let mut sequence = b"ATG".to_vec();
        for _ in 0..149 {
            sequence.extend_from_slice(b"GCT");
        }
        sequence.extend_from_slice(b"TAA");
        let length = sequence.len();
        let results = results_with(
            vec![gene(1, length, Strand::Forward, StartType::Atg, false)],
            11,
        );

        let protein_lines: Vec<usize> = proteins(&results, &sequence)
            .lines()
            .skip(1)
            .map(str::len)
            .collect();
        assert_eq!(protein_lines, vec![60, 60, 31]);

        let nucleotide_lines: Vec<usize> = nucleotides(&results, &sequence)
            .lines()
            .skip(1)
            .map(str::len)
            .collect();
        let mut expected = vec![70; 6];
        expected.push(33);
        assert_eq!(nucleotide_lines, expected);
    }
}
