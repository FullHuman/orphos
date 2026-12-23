use std::io::Write;

use bio::bio_types::strand::Strand;

use crate::{
    results::OrphosResults,
    types::{Gene, OrphosError},
};

/// Write results in GenBank format
pub fn write_gbk_format<W: Write>(
    writer: &mut W,
    results: &OrphosResults,
) -> Result<(), OrphosError> {
    for (i, gene) in results.genes.iter().enumerate() {
        writeln!(
            writer,
            "     CDS             {}",
            gbk_location(gene, results.sequence_info.length)
        )?;
        writeln!(
            writer,
            "                     /locus_tag=\"{}_{}\"",
            results.sequence_info.header,
            i + 1
        )?;
        writeln!(
            writer,
            "                     /confidence={:.2}",
            gene.score.confidence
        )?;
    }
    Ok(())
}

/// The GenBank location of a gene, written as Prodigal writes it.
///
/// Coordinates are 1-based and inclusive, as they are in the GFF output, so
/// they are written as they are. A reverse-strand gene is wrapped in
/// `complement(...)`, and a gene running off the sequence edge gets `<` at
/// its start or `>` at its end, in forward coordinates. A gene that wraps the
/// origin of a circular sequence (`begin > end`) is written as a join of its
/// two segments, which carries no edge markers.
fn gbk_location(gene: &Gene, sequence_length: usize) -> String {
    let begin = gene.coordinates.begin;
    let end = gene.coordinates.end;
    let location = if begin > end {
        format!("join({begin}..{sequence_length},1..{end})")
    } else {
        let left = if gene.annotation.is_partial_left {
            "<"
        } else {
            ""
        };
        let right = if gene.annotation.is_partial_right {
            ">"
        } else {
            ""
        };
        format!("{left}{begin}..{right}{end}")
    };
    match gene.coordinates.strand {
        Strand::Reverse => format!("complement({location})"),
        Strand::Forward | Strand::Unknown => location,
    }
}

#[cfg(test)]
mod tests {
    use bio::bio_types::strand::Strand;

    use crate::{
        results::{OrphosResults, SequenceInfo},
        types::{Gene, GeneAnnotation, GeneCoordinates, GeneScore, Training},
    };

    use super::*;

    #[test]
    fn test_write_gbk_format_empty_genes() {
        let mut buffer = Vec::new();
        let results = OrphosResults {
            genes: vec![],
            sequence_info: SequenceInfo {
                number: 1,
                header: "test_seq".to_string(),
                length: 1000,
                description: Some("Test sequence".to_string()),
                gc_content: 12.0,
                num_genes: 25,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };

        let result = write_gbk_format(&mut buffer, &results);
        assert!(result.is_ok());
        assert_eq!(String::from_utf8(buffer).unwrap(), "");
    }

    #[test]
    fn test_write_gbk_format_single_gene() {
        let mut buffer = Vec::new();
        let gene = Gene {
            coordinates: GeneCoordinates {
                begin: 100, // 1-based, as in the GFF output
                end: 300,
                ..Default::default()
            },
            score: GeneScore {
                confidence: 85.75,
                ..Default::default()
            },
            ..Default::default()
        };
        let results = OrphosResults {
            genes: vec![gene],
            sequence_info: SequenceInfo {
                number: 1,
                header: "sequence1".to_string(),
                length: 1000,
                description: Some("Test sequence".to_string()),
                gc_content: 12.0,
                num_genes: 25,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };

        let result = write_gbk_format(&mut buffer, &results);
        assert!(result.is_ok());

        let output = String::from_utf8(buffer).unwrap();
        assert!(output.contains("     CDS             100..300"));
        assert!(output.contains("/locus_tag=\"sequence1_1\""));
        assert!(output.contains("/confidence=85.75"));
    }

    #[test]
    fn test_write_gbk_format_multiple_genes() {
        let mut buffer = Vec::new();
        let genes = vec![
            Gene {
                coordinates: GeneCoordinates {
                    begin: 1,
                    end: 101,
                    ..Default::default()
                },
                score: GeneScore {
                    confidence: 90.50,
                    ..Default::default()
                },
                ..Default::default()
            },
            Gene {
                coordinates: GeneCoordinates {
                    begin: 201,
                    end: 401,
                    strand: Strand::Forward,
                    start_index: 0,
                    stop_index: 0,
                },
                score: GeneScore {
                    confidence: 75.25,
                    ..Default::default()
                },
                ..Default::default()
            },
        ];
        let results = OrphosResults {
            genes,
            sequence_info: SequenceInfo {
                number: 1,
                header: "multi_gene_seq".to_string(),
                length: 500,
                description: Some("Test sequence".to_string()),
                gc_content: 12.0,
                num_genes: 25,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };

        let result = write_gbk_format(&mut buffer, &results);
        assert!(result.is_ok());

        let output = String::from_utf8(buffer).unwrap();
        assert!(output.contains("     CDS             1..101"));
        assert!(output.contains("/locus_tag=\"multi_gene_seq_1\""));
        assert!(output.contains("/confidence=90.50"));
        assert!(output.contains("     CDS             201..401"));
        assert!(output.contains("/locus_tag=\"multi_gene_seq_2\""));
        assert!(output.contains("/confidence=75.25"));
    }

    #[test]
    fn test_write_gbk_format_special_characters_in_header() {
        let mut buffer = Vec::new();
        let gene = Gene {
            coordinates: GeneCoordinates {
                begin: 10,
                end: 50,
                ..Default::default()
            },
            score: GeneScore {
                confidence: 95.0,
                ..Default::default()
            },
            ..Default::default()
        };
        let results = OrphosResults {
            genes: vec![gene],
            sequence_info: SequenceInfo {
                number: 1,
                header: "seq_with-special.chars".to_string(),
                length: 100,
                description: Some("Test sequence".to_string()),
                gc_content: 12.0,
                num_genes: 25,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };

        let result = write_gbk_format(&mut buffer, &results);
        assert!(result.is_ok());

        let output = String::from_utf8(buffer).unwrap();
        assert!(output.contains("/locus_tag=\"seq_with-special.chars_1\""));
    }

    #[test]
    fn test_write_gbk_format_confidence_formatting() {
        let mut buffer = Vec::new();
        let gene = Gene {
            coordinates: GeneCoordinates {
                begin: 0,
                end: 10,
                strand: Strand::Forward,
                start_index: 2,
                stop_index: 10,
            },
            score: GeneScore {
                confidence: 99.999,
                total_score: 45.0,
                coding_score: 30.0,
                start_score: 15.0,
                ribosome_binding_score: 10.0,
                upstream_score: 5.0,
                type_score: 20.0,
            },
            ..Default::default()
        };
        let results = OrphosResults {
            genes: vec![gene],
            sequence_info: SequenceInfo {
                number: 1,
                header: "test".to_string(),
                length: 20,
                description: Some("Test sequence".to_string()),
                gc_content: 12.0,
                num_genes: 25,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };

        let result = write_gbk_format(&mut buffer, &results);
        assert!(result.is_ok());

        let output = String::from_utf8(buffer).unwrap();
        assert!(output.contains("/confidence=100.00"));
    }

    #[test]
    fn test_write_gbk_format_wrapped_gene_join_notation() {
        let mut buffer = Vec::new();
        let gene = Gene {
            coordinates: GeneCoordinates {
                begin: 900,
                end: 100,
                ..Default::default()
            },
            score: GeneScore {
                confidence: 90.0,
                ..Default::default()
            },
            ..Default::default()
        };
        let results = OrphosResults {
            genes: vec![gene],
            sequence_info: SequenceInfo {
                number: 1,
                header: "circular_seq".to_string(),
                length: 1000,
                description: None,
                gc_content: 12.0,
                num_genes: 1,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };

        let result = write_gbk_format(&mut buffer, &results);
        assert!(result.is_ok());

        let output = String::from_utf8(buffer).unwrap();
        assert!(output.contains("CDS             join(900..1000,1..100)"));
    }

    /// Renders one gene of a sequence of the given length as GenBank.
    fn gbk_for(gene: Gene, length: usize) -> String {
        let results = OrphosResults {
            genes: vec![gene],
            sequence_info: SequenceInfo {
                number: 1,
                header: "seq".to_string(),
                length,
                description: None,
                gc_content: 0.5,
                num_genes: 1,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };
        let mut buffer = Vec::new();
        write_gbk_format(&mut buffer, &results).unwrap();
        String::from_utf8(buffer).unwrap()
    }

    /// The location of the first CDS feature, which is the first line of
    /// the output.
    fn first_location(output: &str) -> &str {
        output.lines().next().unwrap()
    }

    #[test]
    fn test_write_gbk_format_reverse_strand_is_complement_of_gff_coordinates() {
        let gene = Gene {
            coordinates: GeneCoordinates {
                begin: 164,
                end: 979,
                strand: Strand::Reverse,
                ..Default::default()
            },
            ..Default::default()
        };
        let gbk = gbk_for(gene.clone(), 300_349);
        assert_eq!(
            first_location(&gbk),
            "     CDS             complement(164..979)"
        );

        let results = OrphosResults {
            genes: vec![gene],
            sequence_info: SequenceInfo {
                number: 1,
                header: "seq".to_string(),
                length: 300_349,
                description: None,
                gc_content: 0.5,
                num_genes: 1,
            },
            training_used: Training::default().into(),
            metagenomic_model: None,
        };
        let mut gff = Vec::new();
        super::super::gff::write_gff_format(&mut gff, &results).unwrap();
        let gff = String::from_utf8(gff).unwrap();
        assert!(
            gff.lines()
                .any(|line| line.contains("\t164\t979\t") && line.contains("\t-\t")),
            "GFF line for the same gene: {gff}"
        );
    }

    #[test]
    fn test_write_gbk_format_partial_gene_marks_edge_with_angle_brackets() {
        // Forward-strand gene running off the left edge of the sequence.
        let left = Gene {
            coordinates: GeneCoordinates {
                begin: 1,
                end: 500,
                strand: Strand::Forward,
                ..Default::default()
            },
            annotation: GeneAnnotation {
                is_partial_left: true,
                ..Default::default()
            },
            ..Default::default()
        };
        assert_eq!(
            first_location(&gbk_for(left, 1000)),
            "     CDS             <1..500"
        );

        // Reverse-strand gene running off the right edge of the sequence: the
        // edge is the end of the location, as Prodigal writes it.
        let right = Gene {
            coordinates: GeneCoordinates {
                begin: 299_327,
                end: 300_349,
                strand: Strand::Reverse,
                ..Default::default()
            },
            annotation: GeneAnnotation {
                is_partial_right: true,
                ..Default::default()
            },
            ..Default::default()
        };
        assert_eq!(
            first_location(&gbk_for(right, 300_349)),
            "     CDS             complement(299327..>300349)"
        );

        // Forward-strand gene running off the right edge of the sequence.
        let forward_right = Gene {
            coordinates: GeneCoordinates {
                begin: 500,
                end: 1000,
                strand: Strand::Forward,
                ..Default::default()
            },
            annotation: GeneAnnotation {
                is_partial_right: true,
                ..Default::default()
            },
            ..Default::default()
        };
        assert_eq!(
            first_location(&gbk_for(forward_right, 1000)),
            "     CDS             500..>1000"
        );

        // Reverse-strand gene running off the left edge of the sequence.
        let reverse_left = Gene {
            coordinates: GeneCoordinates {
                begin: 1,
                end: 500,
                strand: Strand::Reverse,
                ..Default::default()
            },
            annotation: GeneAnnotation {
                is_partial_left: true,
                ..Default::default()
            },
            ..Default::default()
        };
        assert_eq!(
            first_location(&gbk_for(reverse_left, 1000)),
            "     CDS             complement(<1..500)"
        );
    }

    #[test]
    fn test_write_gbk_format_wrapped_reverse_gene_is_complement_of_join() {
        let gene = Gene {
            coordinates: GeneCoordinates {
                begin: 900,
                end: 100,
                strand: Strand::Reverse,
                ..Default::default()
            },
            ..Default::default()
        };
        assert_eq!(
            first_location(&gbk_for(gene, 1000)),
            "     CDS             complement(join(900..1000,1..100))"
        );
    }
}
