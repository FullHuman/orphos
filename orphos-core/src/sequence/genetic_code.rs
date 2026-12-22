//! Genetic codes for translating predicted genes into proteins.
//!
//! Each table gives the amino acid of every codon, with `*` for a stop codon.
//! The tables are the NCBI genetic codes, as Biopython's `CodonTable` lists
//! them. Only the tables that the command line accepts are here.

/// Index of a codon in a genetic code table: the bases are read in the order
/// T, C, A, G at each position, so `TTT` is 0 and `GGG` is 63. Returns `None`
/// for a codon with a base other than A, C, G or T.
#[must_use]
pub const fn codon_index(first: u8, second: u8, third: u8) -> Option<usize> {
    match (base_index(first), base_index(second), base_index(third)) {
        (Some(a), Some(b), Some(c)) => Some(16 * a + 4 * b + c),
        _ => None,
    }
}

const fn base_index(base: u8) -> Option<usize> {
    match base {
        b'T' | b't' => Some(0),
        b'C' | b'c' => Some(1),
        b'A' | b'a' => Some(2),
        b'G' | b'g' => Some(3),
        _ => None,
    }
}

/// The amino acid of every codon under a translation table, in the order of
/// [`codon_index`], or `None` if there is no such table in Orphos.
#[must_use]
pub const fn genetic_code(table: i32) -> Option<&'static [u8; 64]> {
    Some(match table {
        1 => b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        2 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        3 => b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        4 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        5 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        6 => b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        9 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        10 => b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        11 => b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        12 => b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        13 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
        14 => b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        15 => b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        16 => b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        21 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        22 => b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        23 => b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        24 => b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        25 => b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn amino_acid(table: i32, codon: &[u8; 3]) -> u8 {
        let code = genetic_code(table).unwrap();
        code[codon_index(codon[0], codon[1], codon[2]).unwrap()]
    }

    #[test]
    fn test_codon_index_orders_bases_t_c_a_g() {
        assert_eq!(codon_index(b'T', b'T', b'T'), Some(0));
        assert_eq!(codon_index(b'G', b'G', b'G'), Some(63));
        assert_eq!(codon_index(b'A', b'T', b'G'), Some(2 * 16 + 3));
        assert_eq!(codon_index(b'a', b'c', b'g'), codon_index(b'A', b'C', b'G'));
        assert_eq!(codon_index(b'A', b'N', b'G'), None);
    }

    #[test]
    fn test_standard_code_translates_start_and_stops() {
        assert_eq!(amino_acid(11, b"ATG"), b'M');
        assert_eq!(amino_acid(11, b"TGG"), b'W');
        assert_eq!(amino_acid(11, b"TAA"), b'*');
        assert_eq!(amino_acid(11, b"TAG"), b'*');
        assert_eq!(amino_acid(11, b"TGA"), b'*');
    }

    #[test]
    fn test_table_4_reads_tga_as_tryptophan() {
        assert_eq!(amino_acid(4, b"TGA"), b'W');
        assert_eq!(amino_acid(4, b"TAA"), b'*');
    }

    #[test]
    fn test_table_6_reads_tag_and_taa_as_glutamine() {
        assert_eq!(amino_acid(6, b"TAA"), b'Q');
        assert_eq!(amino_acid(6, b"TGA"), b'*');
    }

    #[test]
    fn test_unsupported_table_has_no_code() {
        assert!(genetic_code(7).is_none());
        assert!(genetic_code(0).is_none());
        assert!(genetic_code(26).is_none());
    }
}
