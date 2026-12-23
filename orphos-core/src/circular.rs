//! Prediction on circular sequences.
//!
//! Where the record of a circular sequence begins is arbitrary, and the
//! prediction, like Prodigal, works on linear sequences. So a circular
//! sequence is cut open far from any open reading frame, predicted as a linear
//! sequence with closed ends, and the genes are put back on the coordinates of
//! the record. Genes across the origin of the record need nothing of their own.
//!
//! On many small circles, such as plasmids, there is no such place. There the
//! linear sequence goes on past the cut on both sides, and only the genes that
//! begin within one turn are kept.
//!
//! The cut depends on the bases of the circle alone, not on where its record
//! begins, so the prediction does not depend on it either.

use std::cmp::Ordering;

use bio::bio_types::strand::Strand;

use crate::{
    constants::{
        CODON_LENGTH, MAXIMUM_OPPOSITE_OVERLAP, MAXIMUM_SAME_OVERLAP, MINIMUM_GENE_LENGTH,
        OPERON_DISTANCE, READING_FRAMES, STOP_CODON_OFFSET,
    },
    node::CodonTables,
    sequence::{encoded::EncodedSequence, encoded_base_code},
    types::{Gene, Training},
};

/// The part of a circular sequence that an open reading frame, from its first
/// start codon to its stop codon, or a gene takes on either strand.
struct CodingRegion {
    /// First base, in the forward direction.
    begin: usize,
    length: usize,
}

/// A run of neighbouring places to cut the circle at. Place `n` is before
/// base `n`; the run may go on past the last base.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Gap {
    begin: usize,
    width: usize,
}

/// Where to cut a circular sequence open.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Cut {
    /// The base of the sequence to begin the linear sequence at.
    pub position: usize,
    /// Whether the linear sequence can stand for the circle: no open reading
    /// frame long enough for a gene crosses the cut or begins or ends so close
    /// to it that its score depends on the bases, or on a gene of the same
    /// operon, on the other side.
    ///
    /// What is lost is the small penalty that a gene has for a neighbour that
    /// is far away or on the other strand, if that is across the cut.
    pub is_clean: bool,
}

/// Width of a gap that can be cut in the middle: more than what the score of a
/// start codon depends on is left on either side, the bases upstream of it
/// ([`UPSTREAM_SCAN_RANGE`]) and a gene of the same operon.
///
/// [`UPSTREAM_SCAN_RANGE`]: crate::constants::UPSTREAM_SCAN_RANGE
const CLEAN_GAP_WIDTH: usize = 2 * OPERON_DISTANCE as usize;

/// Finds the cut in the middle of the widest stretch that no open reading
/// frame long enough for a gene crosses.
///
/// If open reading frames cover the whole circle, the shortest ones are given
/// up until they do not.
///
/// The open reading frames are those under each of `translation_tables`. The
/// first one counts most: the others only decide between places that are
/// equally good under those before them.
pub(crate) fn cut_between_reading_frames(sequence: &[u8], translation_tables: &[i32]) -> Cut {
    let sequence_length = sequence.len();
    if sequence_length < CODON_LENGTH {
        return Cut {
            position: 0,
            is_clean: true,
        };
    }

    // With the first two bases repeated, a codon can be read at every base.
    let encoded =
        EncodedSequence::without_masking(&[sequence, &sequence[..CODON_LENGTH - 1]].concat());

    let mut kept = Vec::new();
    let mut breaks_none = true;
    for &translation_table in translation_tables {
        let frames = open_reading_frames(&encoded, sequence_length, translation_table);
        breaks_none &= keep_longest(&mut kept, frames, sequence_length);
    }
    // Gaps of the same width are told apart by their distance from a base that
    // is the same one wherever the record begins.
    let reference = least_rotation(sequence);
    if kept.is_empty() {
        return Cut {
            position: reference,
            is_clean: breaks_none,
        };
    }
    let distance = |position: usize| (position + sequence_length - reference) % sequence_length;
    let (position, width) = gaps(&kept, sequence_length)
        .into_iter()
        .map(|gap| ((gap.begin + gap.width / 2) % sequence_length, gap.width))
        .max_by_key(|&(position, width)| (width, std::cmp::Reverse(distance(position))))
        .unwrap_or((reference, 0));
    Cut {
        position,
        is_clean: breaks_none && width >= CLEAN_GAP_WIDTH,
    }
}

/// Adds the longest of `regions` to `kept`, as many as leave a gap in the
/// circle. Returns whether that is all of them.
fn keep_longest(
    kept: &mut Vec<CodingRegion>,
    mut regions: Vec<CodingRegion>,
    sequence_length: usize,
) -> bool {
    regions.sort_unstable_by_key(|region| std::cmp::Reverse(region.length));
    let leaves_gap =
        |count: usize| !gaps(kept.iter().chain(&regions[..count]), sequence_length).is_empty();
    let all = regions.len();
    let count = if leaves_gap(all) {
        all
    } else {
        // Leaving out one region more never closes a gap.
        let (mut fits, mut covers) = (0, all);
        while covers - fits > 1 {
            let count = usize::midpoint(fits, covers);
            if leaves_gap(count) {
                fits = count;
            } else {
                covers = count;
            }
        }
        // Regions of the same length are in no particular order: all or none.
        let too_long = regions[fits].length;
        regions.partition_point(|region| region.length > too_long)
    };
    regions.truncate(count);
    kept.append(&mut regions);
    count == all
}

/// `sequence` read around the circle from base `cut`.
pub(crate) fn cut_open(sequence: &[u8], cut: usize) -> Vec<u8> {
    [&sequence[cut..], &sequence[..cut]].concat()
}

/// Most bases of the circle repeated on either side by [`with_flanks`]: more
/// than the prediction of a gene depends on.
const MAX_FLANK_LENGTH: usize = 100_000;

/// `sequence` read around the circle from base `position`, with the bases
/// before and after repeated on either side, up to a whole turn. Returns the
/// length of the flanks as well.
pub(crate) fn with_flanks(sequence: &[u8], position: usize) -> (Vec<u8>, usize) {
    let circle = cut_open(sequence, position);
    let flank = circle.len().min(MAX_FLANK_LENGTH);
    let flanked = [&circle[circle.len() - flank..], &circle, &circle[..flank]].concat();
    (flanked, flank)
}

/// The genes of the circle, given those of [`with_flanks`]: the ones that begin
/// on the circle itself, and not on the `flank` bases on either side, on its
/// coordinates. The last genes may end past the last base.
///
/// Where many open reading frames exclude each other, the best genes of one
/// turn need not be those of the next. The genes are then those of the turn
/// with the highest score, wherever it begins.
pub(crate) fn remove_flanks(genes: &[Gene], flank: usize, sequence_length: usize) -> Vec<Gene> {
    let circle = flank + 1;
    let mut best = genes_of_turn(genes, circle, sequence_length);
    if stops_across(genes, circle) != stops_across(genes, circle + sequence_length) {
        let score = |turn: &[Gene]| -> f64 { turn.iter().map(|gene| gene.score.total_score).sum() };
        let begins = genes.iter().map(|gene| gene.coordinates.begin);
        for begin in begins.take_while(|&begin| begin <= 2 * flank + 1) {
            let turn = genes_of_turn(genes, begin, sequence_length);
            if score(&turn) > score(&best) {
                best = turn;
            }
        }
    }

    for gene in &mut best {
        let coordinates = &mut gene.coordinates;
        let length = coordinates.end - coordinates.begin;
        coordinates.begin = (coordinates.begin + sequence_length - circle) % sequence_length + 1;
        coordinates.end = coordinates.begin + length;
    }
    best.sort_by_key(|gene| gene.coordinates.begin);
    best
}

/// The genes that begin within one turn from base `begin`, without those that
/// exclude a better one across the end of the turn.
fn genes_of_turn(genes: &[Gene], begin: usize, sequence_length: usize) -> Vec<Gene> {
    let turn = begin..begin + sequence_length;
    let mut genes: Vec<Gene> = genes
        .iter()
        .filter(|gene| turn.contains(&gene.coordinates.begin))
        .cloned()
        .collect();
    while let Some((first, last)) = excluding_pair(&genes, sequence_length) {
        let is_first_better = genes[first].score.total_score >= genes[last].score.total_score;
        genes.remove(if is_first_better { last } else { first });
    }
    genes
}

/// Two of the genes of one turn, the second of them going on into the next
/// turn, that overlap there although the prediction lets no such genes
/// overlap, or not as much.
fn excluding_pair(genes: &[Gene], sequence_length: usize) -> Option<(usize, usize)> {
    genes.iter().enumerate().find_map(|(last, last_gene)| {
        let end = last_gene.coordinates.end.checked_sub(sequence_length)?;
        let first = genes.iter().position(|first_gene| {
            let first = &first_gene.coordinates;
            let most = match (&last_gene.coordinates.strand, &first.strand) {
                // The limit is between the first bases of two codons.
                (last, first) if last == first => MAXIMUM_SAME_OVERLAP + STOP_CODON_OFFSET,
                // Only the ends of two genes can overlap, not their starts.
                (Strand::Forward, _) => MAXIMUM_OPPOSITE_OVERLAP as usize - 1,
                _ => 0,
            };
            end >= first.begin + most || end >= first.end
        })?;
        Some((first, last))
    })
}

/// Strand and distance to the stop codon of the genes across `place`, the place
/// before that base.
fn stops_across(genes: &[Gene], place: usize) -> Vec<(bool, usize)> {
    genes
        .iter()
        .map(|gene| &gene.coordinates)
        .filter(|gene| gene.begin < place && gene.end >= place)
        .map(|gene| match gene.strand {
            Strand::Reverse => (true, place - gene.begin),
            _ => (false, gene.end - place),
        })
        .collect()
}

/// Puts the genes of the sequence cut open at base `cut` on the coordinates
/// of the circular sequence: in the order of their first base, and numbered in
/// that order. A gene across the origin begins after it ends.
pub(crate) fn restore_origin(
    genes: &mut [Gene],
    cut: usize,
    sequence_length: usize,
    sequence_number: usize,
) {
    // The genes from the one that begins at the origin or after it come first.
    let origin = sequence_length - cut;
    let first = genes
        .iter()
        .position(|gene| gene.coordinates.begin > origin)
        .unwrap_or(genes.len());
    genes.rotate_left(first);

    for (index, gene) in genes.iter_mut().enumerate() {
        let coordinates = &mut gene.coordinates;
        for position in [&mut coordinates.begin, &mut coordinates.end] {
            *position = (*position - 1 + cut) % sequence_length + 1;
        }
        gene.annotation.identifier = format!("{sequence_number}_{}", index + 1);
    }
}

/// The base from which reading `sequence` around the circle gives the first
/// sequence in alphabetical order.
fn least_rotation(sequence: &[u8]) -> usize {
    let sequence_length = sequence.len();
    let base = |position: usize| sequence[position % sequence_length].to_ascii_uppercase();
    // The two best candidates, equal over `matching` bases. The bases before
    // `first` or `second` that were skipped begin no smaller sequence.
    let (mut first, mut second, mut matching) = (0, 1, 0);
    while first < sequence_length && second < sequence_length && matching < sequence_length {
        match base(first + matching).cmp(&base(second + matching)) {
            Ordering::Equal => {
                matching += 1;
                continue;
            }
            Ordering::Greater => first += matching + 1,
            Ordering::Less => second += matching + 1,
        }
        if first == second {
            second += 1;
        }
        matching = 0;
    }
    first.min(second)
}

/// The open reading frames long enough for a gene, for every stop codon of
/// both strands of the circle the longest one. None is longer than the circle.
///
/// `encoded` is the sequence with its first two bases repeated at its end.
fn open_reading_frames(
    encoded: &EncodedSequence,
    sequence_length: usize,
    translation_table: i32,
) -> Vec<CodingRegion> {
    let codon_tables = CodonTables::new(&Training {
        translation_table,
        ..Training::default()
    });
    let mut frames = Vec::new();
    scan_strand(
        &encoded.forward_sequence,
        sequence_length,
        &codon_tables,
        |begin, length| {
            frames.push(CodingRegion {
                begin: begin % sequence_length,
                length,
            });
        },
    );
    // Base `n` of the reverse complement is base `last - n` of the forward
    // strand, with the two repeated bases.
    let last = sequence_length + CODON_LENGTH - 2;
    scan_strand(
        &encoded.reverse_complement_sequence,
        sequence_length,
        &codon_tables,
        |begin, length| {
            let end = begin + length - 1;
            frames.push(CodingRegion {
                begin: (last + 2 * sequence_length - end) % sequence_length,
                length,
            });
        },
    );
    frames
}

/// Calls `found` with the first base and the length of the open reading
/// frames of one strand.
///
/// The strand is read backwards, twice around: a reading frame goes on in
/// another one past the origin, unless the length is a multiple of three. The
/// stop codons are those of the second turn, so that each is seen once.
fn scan_strand(
    encoded_sequence: &[u8],
    sequence_length: usize,
    codon_tables: &CodonTables,
    mut found: impl FnMut(usize, usize),
) {
    // For every reading frame, the stop codon it was last read at and the
    // farthest start codon before it.
    let mut stops: [Option<usize>; READING_FRAMES] = [None; READING_FRAMES];
    let mut starts: [Option<usize>; READING_FRAMES] = [None; READING_FRAMES];

    for position in (0..2 * sequence_length).rev() {
        let base = |offset: usize| {
            usize::from(encoded_base_code(
                encoded_sequence,
                position % sequence_length + offset,
            ))
        };
        let codon = (base(0) << 4) | (base(1) << 2) | base(2);
        let frame = position % READING_FRAMES;

        if codon_tables.is_stop[codon] {
            report(stops[frame], starts[frame].take(), &mut found);
            stops[frame] = (position >= sequence_length).then_some(position);
        } else if codon_tables.start_type[codon].is_some()
            && stops[frame].is_some_and(|stop| stop + CODON_LENGTH - position <= sequence_length)
        {
            starts[frame] = Some(position);
        }
        if position < sequence_length && stops.iter().all(Option::is_none) {
            break;
        }
    }
    for (stop, start) in stops.into_iter().zip(starts) {
        report(stop, start, &mut found);
    }
}

fn report(stop: Option<usize>, start: Option<usize>, found: &mut impl FnMut(usize, usize)) {
    if let (Some(stop), Some(start)) = (stop, start) {
        let length = stop + CODON_LENGTH - start;
        if length >= MINIMUM_GENE_LENGTH {
            found(start, length);
        }
    }
}

/// The runs of places to cut the circle at without breaking one of `regions`.
fn gaps<'a>(
    regions: impl IntoIterator<Item = &'a CodingRegion>,
    sequence_length: usize,
) -> Vec<Gap> {
    // The places inside each region, as the first one and the one
    // after the last one.
    let mut broken: Vec<(usize, usize)> = regions
        .into_iter()
        .map(|region| (region.begin + 1, region.begin + region.length))
        .collect();
    broken.sort_unstable();
    let Some(&(first, _)) = broken.first() else {
        return vec![Gap {
            begin: 0,
            width: sequence_length,
        }];
    };

    // Once around the circle from the first region, which the regions across
    // the origin may reach into.
    let last = broken.iter().map(|&(_, end)| end).max().unwrap_or(first);
    let mut free_from = first.max(last.saturating_sub(sequence_length));
    let mut gaps = Vec::new();
    for (begin, end) in broken
        .into_iter()
        .chain([(first + sequence_length, first + sequence_length)])
    {
        if begin > free_from {
            gaps.push(Gap {
                begin: free_from,
                width: begin - free_from,
            });
        }
        free_from = free_from.max(end);
    }
    gaps
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use super::*;
    use crate::test_random::XorShift;

    fn random_sequence(random: &mut XorShift, length: usize) -> Vec<u8> {
        (0..length)
            .map(|_| b"ACGT"[(random.next() % 4) as usize])
            .collect()
    }

    fn encoded_circle(sequence: &[u8]) -> EncodedSequence {
        EncodedSequence::without_masking(&[sequence, &sequence[..2]].concat())
    }

    /// First base and length of the open reading frame of every stop codon,
    /// found by reading the circle codon by codon from each of its bases.
    fn frames_reading_from_every_base(
        sequence: &[u8],
        translation_table: i32,
    ) -> BTreeSet<(usize, usize)> {
        let length = sequence.len();
        let is_stop = |codon: &[u8]| match codon {
            b"TAA" | b"TAG" => true,
            b"TGA" => translation_table != 4,
            _ => false,
        };
        let complement: Vec<u8> = sequence
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();

        let mut frames = BTreeSet::new();
        for (strand, is_reverse) in [(sequence, false), (&complement, true)] {
            // The longest open reading frame of every stop codon.
            let mut longest = vec![0; length];
            for begin in 0..length {
                let codon =
                    |offset: usize| [0, 1, 2].map(|base| strand[(begin + offset + base) % length]);
                if !matches!(&codon(0), b"ATG" | b"GTG" | b"TTG") {
                    continue;
                }
                let stop = (0..)
                    .step_by(3)
                    .take_while(|offset| offset + 3 <= length)
                    .find(|&offset| is_stop(&codon(offset)));
                if let Some(offset) = stop {
                    let longest = &mut longest[(begin + offset) % length];
                    *longest = offset.saturating_add(3).max(*longest);
                }
            }
            for (stop, &frame_length) in longest.iter().enumerate() {
                if frame_length >= MINIMUM_GENE_LENGTH {
                    let end = stop + 2;
                    let begin = if is_reverse {
                        2 * length - 1 - end
                    } else {
                        end + 1 + length - frame_length
                    };
                    frames.insert((begin % length, frame_length));
                }
            }
        }
        frames
    }

    #[test]
    fn open_reading_frames_are_those_read_from_every_base() {
        let mut random = XorShift(0x9E37_79B9_7F4A_7C15);
        let mut across_origin = 0;
        for length in [95, 200, 301, 302, 900, 1000, 1001] {
            for translation_table in [11, 4] {
                for _ in 0..20 {
                    let sequence = random_sequence(&mut random, length);
                    let found: BTreeSet<(usize, usize)> =
                        open_reading_frames(&encoded_circle(&sequence), length, translation_table)
                            .iter()
                            .map(|frame| (frame.begin, frame.length))
                            .collect();
                    assert_eq!(
                        found,
                        frames_reading_from_every_base(&sequence, translation_table),
                        "length {length}, table {translation_table}"
                    );
                    across_origin += found
                        .iter()
                        .filter(|frame| frame.0 + frame.1 > length)
                        .count();
                }
            }
        }
        assert!(across_origin > 50, "only {across_origin} across the origin");
    }

    #[test]
    fn gaps_are_the_places_no_region_crosses() {
        let mut random = XorShift(0xD1B5_4A32_D192_ED03);
        for _ in 0..500 {
            let length = 50;
            let regions: Vec<CodingRegion> = (0..random.next() % 5)
                .map(|_| CodingRegion {
                    begin: (random.next() % 50) as usize,
                    length: 1 + (random.next() % 50) as usize,
                })
                .collect();
            let is_free = |place: usize| {
                regions.iter().all(|region| {
                    let bases_before = (place + length - region.begin) % length;
                    bases_before == 0 || bases_before >= region.length
                })
            };
            let expected: BTreeSet<usize> = (0..length).filter(|&place| is_free(place)).collect();
            let gaps = gaps(&regions, length);
            let found: Vec<usize> = gaps
                .iter()
                .flat_map(|gap| gap.begin..gap.begin + gap.width)
                .map(|place| place % length)
                .collect();
            assert_eq!(found.len(), expected.len(), "a place is in two gaps");
            assert_eq!(found.into_iter().collect::<BTreeSet<_>>(), expected);
        }
    }

    #[test]
    fn least_rotation_is_the_first_in_alphabetical_order() {
        let mut random = XorShift(0x94D0_49BB_1331_11EB);
        for length in 1..40 {
            let sequence: Vec<u8> = (0..length)
                .map(|_| b"AC"[(random.next() % 2) as usize])
                .collect();
            let least = (0..length).map(|cut| cut_open(&sequence, cut)).min();
            assert_eq!(Some(cut_open(&sequence, least_rotation(&sequence))), least);
        }
        assert_eq!(least_rotation(b"CCaC"), 2);
    }

    /// The bases after the cut are the same ones wherever the record begins.
    #[test]
    fn cut_does_not_depend_on_where_the_record_begins() {
        let mut random = XorShift(0xBF58_476D_1CE4_E5B9);
        for length in [90, 400, 1001, 2000] {
            let sequence = random_sequence(&mut random, length);
            let cut = cut_between_reading_frames(&sequence, &[11, 4]);
            let opened = cut_open(&sequence, cut.position);
            for origin in (0..length).step_by(length / 30) {
                let rotated = cut_open(&sequence, origin);
                let rotated_cut = cut_between_reading_frames(&rotated, &[11, 4]);
                assert_eq!(rotated_cut.is_clean, cut.is_clean);
                assert_eq!(cut_open(&rotated, rotated_cut.position), opened);
            }
        }
    }

    /// Open reading frames of the same length that cover the circle together
    /// leave none to go by. They do on small circles, and always on circles
    /// that repeat themselves.
    #[test]
    fn cut_does_not_depend_on_where_the_record_begins_if_reading_frames_tie() {
        let mut random = XorShift(0x2545_F491_4F6C_DD1D);
        let mut none_kept = 0;
        for _ in 0..300 {
            let unit: Vec<u8> = (0..100 + random.next() % 300)
                .map(|_| b"ACGCGT"[(random.next() % 6) as usize])
                .collect();
            let sequence = unit.repeat(2);
            let cut = cut_between_reading_frames(&sequence, &[11]);
            none_kept += usize::from(cut.position == least_rotation(&sequence) && !cut.is_clean);
            let opened = cut_open(&sequence, cut.position);
            for origin in [1, unit.len() / 3, unit.len() / 2, unit.len() + 7] {
                let rotated = cut_open(&sequence, origin);
                let rotated_cut = cut_between_reading_frames(&rotated, &[11]);
                assert_eq!(cut_open(&rotated, rotated_cut.position), opened);
            }
        }
        assert!(none_kept > 20, "only {none_kept} without a frame to go by");
    }

    /// An open reading frame that only one of the translation tables has is not
    /// cut either, and the cut stays away from its ends.
    #[test]
    fn cut_minds_the_reading_frames_of_every_translation_table() {
        // There is no start codon in it on either strand.
        let spacer = |length: usize| vec![b'C'; length];
        // TGA is a stop codon of table 11 but not of table 4.
        let frame = [&b"GTG"[..], &b"GCCTGACCC".repeat(100), b"TAA"].concat();
        let sequence = [spacer(100), frame.clone(), spacer(200)].concat();

        let cut = cut_between_reading_frames(&sequence, &[11, 4]);
        assert!(cut.is_clean);
        let after = 100 + frame.len();
        // The gap goes on from the last bases to the first ones.
        assert_eq!(cut.position, after + 300 / 2);

        // 119 bases are 120 places to cut at.
        for (width, is_clean) in [(118, false), (119, true)] {
            let sequence = [frame.clone(), spacer(width)].concat();
            let cut = cut_between_reading_frames(&sequence, &[11, 4]);
            assert_eq!(cut.is_clean, is_clean, "gap of {width} bases");
        }
    }

    #[test]
    fn cut_of_sequences_without_open_reading_frames() {
        for sequence in [&b""[..], b"A", b"AT", b"ATG", &[b'C'; 500]] {
            let cut = cut_between_reading_frames(sequence, &[11]);
            assert!(cut.is_clean);
            assert_eq!(cut_open(sequence, cut.position).len(), sequence.len());
        }
    }

    fn genes(coordinates: &[(usize, usize)]) -> Vec<Gene> {
        coordinates
            .iter()
            .map(|&(begin, end)| {
                let mut gene = Gene::default();
                gene.coordinates.begin = begin;
                gene.coordinates.end = end;
                gene.coordinates.strand = Strand::Forward;
                gene
            })
            .collect()
    }

    fn coordinates(genes: &[Gene]) -> Vec<(usize, usize)> {
        genes
            .iter()
            .map(|gene| (gene.coordinates.begin, gene.coordinates.end))
            .collect()
    }

    #[test]
    fn restore_origin_orders_and_numbers_the_genes() {
        // Base 1 of the sequence cut open is base 701 of the circle, and its
        // base 301 is base 1.
        let mut found = genes(&[
            (1, 90),
            (201, 300),
            (250, 340),
            (300, 389),
            (301, 400),
            (900, 1000),
        ]);
        restore_origin(&mut found, 700, 1000, 7);

        assert_eq!(
            coordinates(&found),
            [
                (1, 100),
                (600, 700),
                (701, 790),
                (901, 1000),
                (950, 40),
                (1000, 89)
            ]
        );
        let identifiers: Vec<&str> = found
            .iter()
            .map(|gene| gene.annotation.identifier.as_str())
            .collect();
        assert_eq!(identifiers, ["7_1", "7_2", "7_3", "7_4", "7_5", "7_6"]);
    }

    #[test]
    fn remove_flanks_leaves_the_genes_of_one_turn() {
        let (flanked, flank) = with_flanks(b"CGTA", 3);
        assert_eq!((flanked.as_slice(), flank), (&b"ACGTACGTACGT"[..], 4));

        let found = genes(&[
            (950, 1000),
            (1001, 1200),
            (1950, 2050),
            (2000, 2060),
            (2001, 2200),
        ]);
        assert_eq!(
            coordinates(&remove_flanks(&found, 1000, 1000)),
            [(1, 200), (950, 1050), (1000, 1060)]
        );
        // A whole turn is the longest a gene can be.
        let found = remove_flanks(&genes(&[(500, 1499), (1500, 2499)]), 1000, 1000);
        assert_eq!(coordinates(&found), [(500, 1499)]);
    }

    fn scored(genes_found: &[(usize, usize, Strand, f64)]) -> Vec<Gene> {
        let positions: Vec<_> = genes_found.iter().map(|gene| (gene.0, gene.1)).collect();
        let mut found = genes(&positions);
        for (gene, &(_, _, strand, score)) in found.iter_mut().zip(genes_found) {
            gene.coordinates.strand = strand;
            gene.score.total_score = score;
        }
        found
    }

    #[test]
    fn remove_flanks_leaves_no_genes_that_exclude_each_other() {
        use Strand::{Forward, Reverse};
        let (first, middle) = ((301, 600), (650, 750));
        // Most bases that the last gene and the first one can overlap.
        for (last_strand, first_strand, most) in [
            (Forward, Forward, 62),
            (Reverse, Reverse, 62),
            (Forward, Reverse, 199),
            (Reverse, Forward, 0),
        ] {
            let left = |overlap: usize, last_score: f64| {
                let found = scored(&[
                    (1301, 1600, first_strand, 10.0),
                    (1650, 1750, Forward, 1.0),
                    (1800, 2300 + overlap, last_strand, last_score),
                ]);
                coordinates(&genes_of_turn(&found, 1001, 1000))
                    .iter()
                    .map(|&(begin, end)| (begin - 1000, end - 1000))
                    .collect::<Vec<_>>()
            };
            let last = |overlap: usize| (800, 1300 + overlap);
            assert_eq!(left(most, 5.0), [first, middle, last(most)]);
            assert_eq!(left(most + 1, 5.0), [first, middle]);
            assert_eq!(left(most + 1, 15.0), [middle, last(most + 1)]);
        }
        // A short gene cannot lie within the last one, on either strand.
        let found = scored(&[(1301, 1390, Reverse, 1.0), (1800, 2390, Forward, 5.0)]);
        assert_eq!(
            coordinates(&genes_of_turn(&found, 1001, 1000)),
            [(1800, 2390)]
        );
    }

    /// The genes of a turn that exclude those of the next one can leave few
    /// that begin on the circle itself, or none.
    #[test]
    fn remove_flanks_takes_the_best_turn_if_they_differ() {
        use Strand::{Forward, Reverse};
        let found = scored(&[
            (204, 809, Reverse, 52.5),
            (806, 1401, Reverse, 52.0),
            (2340, 2945, Reverse, 52.6),
            (2942, 3121, Reverse, 5.2),
        ]);
        // The third gene begins too late for a whole turn after it.
        let circle = remove_flanks(&found, 1068, 1068);
        assert_eq!(coordinates(&circle), [(204, 809)]);

        // The same genes in every turn are taken from the circle itself.
        let turns = scored(&[
            (100, 1050, Forward, 9.0),
            (1100, 2050, Forward, 3.0),
            (2100, 2999, Forward, 9.0),
        ]);
        let circle = remove_flanks(&turns, 1000, 1000);
        assert_eq!(coordinates(&circle), [(100, 1050)]);
        assert_eq!(circle[0].score.total_score, 3.0);
    }
}
