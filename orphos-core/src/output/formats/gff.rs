use std::io::Write;

use bio::bio_types::strand::Strand;

use crate::{OrphosError, constants::VERSION, results::OrphosResults};

/// Write results in GFF format
pub fn write_gff_format<W: Write>(
    writer: &mut W,
    results: &OrphosResults,
) -> Result<(), OrphosError> {
    write_gff_version(writer)?;
    write_gff_sequence(writer, results)
}

/// Write the line that opens a GFF file.
pub fn write_gff_version<W: Write>(writer: &mut W) -> Result<(), OrphosError> {
    writeln!(writer, "##gff-version  3")?;
    Ok(())
}

/// Write the part of a GFF file that belongs to one sequence: its header
/// lines and its genes.
pub fn write_gff_sequence<W: Write>(
    writer: &mut W,
    results: &OrphosResults,
) -> Result<(), OrphosError> {
    // Add header comments like original Orphos
    if let Some(desc) = &results.sequence_info.description {
        writeln!(
            writer,
            "# Sequence Data: seqnum={};seqlen={};seqhdr=\"{} {}\"",
            results.sequence_info.number,
            results.sequence_info.length,
            results.sequence_info.header,
            desc
        )?;
    } else {
        writeln!(
            writer,
            "# Sequence Data: seqnum={};seqlen={};seqhdr=\"{}\"",
            results.sequence_info.number,
            results.sequence_info.length,
            results.sequence_info.header
        )?;
    }
    writeln!(
        writer,
        "# Model Data: version=Orphos.v{};run_type={};model=\"{}\";gc_cont={:.2};transl_table={};uses_sd={}",
        VERSION,
        if results.metagenomic_model.is_some() {
            "Metagenomic"
        } else {
            "Single"
        },
        results.metagenomic_model.as_deref().unwrap_or("Ab initio"),
        results.training_used.gc_content * 100.0,
        results.training_used.translation_table,
        if results.training_used.uses_shine_dalgarno {
            1
        } else {
            0
        }
    )?;

    for gene in results.genes.iter() {
        let strand_char = match gene.coordinates.strand {
            Strand::Forward => '+',
            Strand::Reverse => '-',
            Strand::Unknown => '.',
        };

        // Use display_score if available (from re-scoring in meta mode),
        // otherwise fall back to the original total score
        let column6_score = gene
            .display_score
            .unwrap_or(gene.score.coding_score + gene.score.start_score);

        if gene.coordinates.begin > gene.coordinates.end {
            // Wrapped circular gene: emit two valid GFF3 CDS segments. The
            // one the gene begins in is in phase; in the other one, the
            // first bases may belong to a codon that begins before it.
            let phase_after = |length: usize| (3 - length % 3) % 3;
            let (left_phase, right_phase) = match gene.coordinates.strand {
                Strand::Reverse => (phase_after(gene.coordinates.end), 0),
                _ => (
                    0,
                    phase_after(results.sequence_info.length + 1 - gene.coordinates.begin),
                ),
            };
            writeln!(
                writer,
                "{}\tOrphos_v{}\tCDS\t{}\t{}\t{:.1}\t{}\t{}\t{};{};circular_wrap=1;part=1/2;",
                results.sequence_info.header,
                VERSION,
                gene.coordinates.begin,
                results.sequence_info.length,
                column6_score,
                strand_char,
                left_phase,
                gene.annotation,
                gene.score
            )?;
            writeln!(
                writer,
                "{}\tOrphos_v{}\tCDS\t{}\t{}\t{:.1}\t{}\t{}\t{};{};circular_wrap=1;part=2/2;",
                results.sequence_info.header,
                VERSION,
                1,
                gene.coordinates.end,
                column6_score,
                strand_char,
                right_phase,
                gene.annotation,
                gene.score
            )?;
        } else {
            writeln!(
                writer,
                "{}\tOrphos_v{}\tCDS\t{}\t{}\t{:.1}\t{}\t0\t{};{};",
                results.sequence_info.header,
                VERSION,
                gene.coordinates.begin,
                gene.coordinates.end,
                column6_score,
                strand_char,
                gene.annotation,
                gene.score
            )?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::results::{OrphosResults, SequenceInfo};
    use crate::types::*;
    use bio::bio_types::strand::Strand;

    fn create_test_results() -> OrphosResults {
        let sequence_info = SequenceInfo {
            number: 1,
            header: "test_sequence".to_string(),
            description: Some("Test sequence for unit tests".to_string()),
            length: 1000,
            gc_content: 0.45,
            num_genes: 2,
        };

        let training = Training {
            translation_table: 11,
            uses_shine_dalgarno: true,
            gc_content: 0.45,
            ..Default::default()
        };

        let gene1 = Gene {
            coordinates: GeneCoordinates {
                begin: 100,
                end: 300,
                strand: Strand::Forward,
                start_index: 100,
                stop_index: 300,
            },
            score: GeneScore {
                confidence: 95.5,
                total_score: 12.5,
                coding_score: 8.2,
                start_score: 4.3,
                ribosome_binding_score: 3.1,
                upstream_score: 2.8,
                type_score: 1.9,
            },
            annotation: GeneAnnotation::new(
                "gene_1".to_string(),
                false,
                false,
                StartType::Atg,
                0.42,
            )
            .with_rbs("AGGAG".to_string(), "5".to_string()),
            display_score: None,
        };

        let gene2 = Gene {
            coordinates: GeneCoordinates {
                begin: 400,
                end: 600,
                strand: Strand::Reverse,
                start_index: 600,
                stop_index: 400,
            },
            score: GeneScore {
                confidence: 87.3,
                total_score: 10.8,
                coding_score: 7.1,
                start_score: 3.7,
                ribosome_binding_score: 2.9,
                upstream_score: 2.1,
                type_score: 1.2,
            },
            annotation: GeneAnnotation::new(
                "gene_2".to_string(),
                true,
                false,
                StartType::Gtg,
                0.38,
            ),
            display_score: None,
        };

        OrphosResults {
            sequence_info,
            training_used: training.into(),
            genes: vec![gene1, gene2],
            metagenomic_model: None,
        }
    }

    #[test]
    fn test_gff_header_with_description() {
        let results = create_test_results();
        let mut output = Vec::new();

        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        assert!(gff_output.starts_with("##gff-version  3\n"));
        assert!(gff_output.contains("# Sequence Data: seqnum=1;seqlen=1000;seqhdr=\"test_sequence Test sequence for unit tests\""));
        assert!(gff_output.contains("# Model Data: version=Orphos.v"));
        assert!(gff_output.contains("run_type=Single"));
        assert!(gff_output.contains("model=\"Ab initio\""));
        assert!(gff_output.contains("gc_cont=45.00"));
        assert!(gff_output.contains("transl_table=11"));
        assert!(gff_output.contains("uses_sd=1"));
    }

    #[test]
    fn test_gff_header_without_description() {
        let mut results = create_test_results();
        results.sequence_info.description = None;
        let mut output = Vec::new();

        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        assert!(
            gff_output.contains("# Sequence Data: seqnum=1;seqlen=1000;seqhdr=\"test_sequence\"")
        );
        assert!(!gff_output.contains("Test sequence for unit tests"));
    }

    #[test]
    fn test_gff_metagenomic_model() {
        let mut results = create_test_results();
        results.metagenomic_model = Some("Meta_model_v1".to_string());
        let mut output = Vec::new();

        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        assert!(gff_output.contains("run_type=Meta"));
        assert!(gff_output.contains("model=\"Meta_model_v1\""));
    }

    #[test]
    fn test_gff_gene_entries() {
        let results = create_test_results();
        let mut output = Vec::new();

        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        // Check forward strand gene
        assert!(gff_output.contains("test_sequence\tOrphos_v"));
        assert!(gff_output.contains("\tCDS\t100\t300\t12.5\t+\t0\t"));

        // Check reverse strand gene
        assert!(gff_output.contains("\tCDS\t400\t600\t10.8\t-\t0\t"));

        // Check that gene annotations are included
        assert!(gff_output.contains("ID=gene_1"));
        assert!(gff_output.contains("ID=gene_2"));
    }

    #[test]
    fn test_gff_strand_characters() {
        let mut results = create_test_results();
        results.genes[0].coordinates.strand = Strand::Forward;
        results.genes[1].coordinates.strand = Strand::Reverse;

        // Add unknown strand gene
        let mut unknown_gene = results.genes[0].clone();
        unknown_gene.coordinates.strand = Strand::Unknown;
        unknown_gene.annotation.identifier = "gene_3".to_string();
        results.genes.push(unknown_gene);

        let mut output = Vec::new();
        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        assert!(gff_output.contains("\t+\t"));
        assert!(gff_output.contains("\t-\t"));
        assert!(gff_output.contains("\t.\t"));
    }

    #[test]
    fn test_gff_no_shine_dalgarno() {
        let mut results = create_test_results();
        std::sync::Arc::make_mut(&mut results.training_used).uses_shine_dalgarno = false;
        let mut output = Vec::new();

        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        assert!(gff_output.contains("uses_sd=0"));
    }

    #[test]
    fn test_gff_empty_genes() {
        let mut results = create_test_results();
        results.genes.clear();
        let mut output = Vec::new();

        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        // Should still have headers but no gene entries
        assert!(gff_output.starts_with("##gff-version  3\n"));
        assert!(gff_output.contains("# Sequence Data:"));
        assert!(gff_output.contains("# Model Data:"));
        assert!(!gff_output.contains("\tCDS\t"));
    }

    /// The phase is the number of bases before the first whole codon of the
    /// segment, read in the direction of the gene.
    #[test]
    fn test_gff_wrapped_gene_segments_have_their_phase() {
        // 300 bases, 101 of them before the origin and 199 after it.
        for (strand, left_phase, right_phase) in [(Strand::Forward, 0, 1), (Strand::Reverse, 2, 0)]
        {
            let mut results = create_test_results();
            results.sequence_info.length = 1000;
            results.genes = vec![Gene {
                coordinates: GeneCoordinates {
                    begin: 900,
                    end: 199,
                    strand,
                    ..Default::default()
                },
                ..Default::default()
            }];

            let mut output = Vec::new();
            write_gff_format(&mut output, &results).unwrap();
            let gff_output = String::from_utf8(output).unwrap();

            let phases: Vec<&str> = gff_output
                .lines()
                .filter(|line| !line.starts_with('#'))
                .map(|line| line.split('\t').nth(7).unwrap())
                .collect();
            assert_eq!(
                phases,
                [left_phase.to_string(), right_phase.to_string()],
                "{strand:?}"
            );
        }
    }

    #[test]
    fn test_gff_wrapped_gene_outputs_two_segments() {
        let mut results = create_test_results();
        results.sequence_info.length = 1000;
        results.genes = vec![Gene {
            coordinates: GeneCoordinates {
                begin: 900,
                end: 100,
                strand: Strand::Forward,
                ..Default::default()
            },
            annotation: GeneAnnotation::new(
                "wrapped_gene".to_string(),
                false,
                false,
                StartType::Atg,
                0.5,
            ),
            score: GeneScore::default(),
            display_score: None,
        }];

        let mut output = Vec::new();
        write_gff_format(&mut output, &results).unwrap();
        let gff_output = String::from_utf8(output).unwrap();

        assert!(gff_output.contains("\tCDS\t900\t1000\t"));
        assert!(gff_output.contains("\tCDS\t1\t100\t"));
        assert!(gff_output.contains("circular_wrap=1;part=1/2;"));
        assert!(gff_output.contains("circular_wrap=1;part=2/2;"));
    }
}
