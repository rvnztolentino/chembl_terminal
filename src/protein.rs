//! Placing ChEMBL's mutation strings onto a protein sequence.
//!
//! ChEMBL writes a mutant form as `T315I`: the residue it replaces, the
//! position, and the residue put there. Several mutations in one assay are
//! comma-joined, as in `V559D,T670I`.
//!
//! Rules this module keeps:
//!
//! * A mutation is placed on a sequence only when the residue the sequence
//!   actually holds at that position is the one ChEMBL names. Papers
//!   sometimes number from a different isoform (EGFR `L834R` is the same
//!   residue as `L858R` in UniProt's numbering), and a position that does not
//!   agree is reported as unplaced rather than highlighted somewhere wrong.
//! * Anything that is not a plain substitution is kept verbatim and reported
//!   as unparsed. Nothing is guessed from its shape.
//! * `UNDEFINED MUTATION` means ChEMBL knows a mutant was used but not which,
//!   so it has no position at all.

use crate::analysis::UNSPECIFIED_VARIANT;

/// One substitution, and whether it fits the sequence it was checked against.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Substitution {
    /// As ChEMBL writes it, e.g. `T315I`.
    pub label: String,
    /// Residue ChEMBL says is replaced.
    pub from: char,
    /// 1-based position in the sequence.
    pub position: usize,
    /// Residue ChEMBL says is put there.
    pub to: char,
}

impl Substitution {
    /// Parse one substitution, e.g. `T315I`. `None` for anything else.
    pub fn parse(text: &str) -> Option<Self> {
        let trimmed = text.trim();
        let mut chars = trimmed.chars();
        let from = chars.next()?.to_ascii_uppercase();
        let to = chars.next_back()?.to_ascii_uppercase();
        let digits: String = chars.collect();
        if !from.is_ascii_alphabetic() || !to.is_ascii_alphabetic() || digits.is_empty() {
            return None;
        }
        if !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let position: usize = digits.parse().ok()?;
        if position == 0 {
            return None;
        }
        Some(Self {
            label: trimmed.to_ascii_uppercase(),
            from,
            position,
            to,
        })
    }

    /// The residue `sequence` holds at this position, if it has one.
    pub fn residue_in(&self, sequence: &str) -> Option<char> {
        sequence
            .as_bytes()
            .get(self.position - 1)
            .map(|byte| byte.to_ascii_uppercase() as char)
    }

    /// True when the sequence holds the residue ChEMBL says is replaced.
    pub fn fits(&self, sequence: &str) -> bool {
        self.residue_in(sequence) == Some(self.from)
    }

    /// `T315I: threonine 315 replaced by isoleucine`.
    pub fn describe(&self) -> String {
        format!(
            "{}: {} {} replaced by {}",
            self.label,
            amino_acid_name(self.from),
            self.position,
            amino_acid_name(self.to)
        )
    }
}

/// Why a mutation could not be marked on the sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Unplaced {
    /// ChEMBL records a mutant but not which one.
    Unspecified,
    /// Not written as a substitution, so its position is unknown.
    Unparsed(String),
    /// Parsed, but the sequence holds a different residue there.
    Mismatch {
        substitution: Substitution,
        found: char,
    },
    /// Parsed, but the sequence is only `length` residues long.
    PastEnd {
        substitution: Substitution,
        length: usize,
    },
}

impl Unplaced {
    pub fn describe(&self) -> String {
        match self {
            Self::Unspecified => {
                format!("{UNSPECIFIED_VARIANT}: ChEMBL does not say which residue changed")
            }
            Self::Unparsed(text) => {
                format!("{text}: not written as a single substitution, so it has no position here")
            }
            Self::Mismatch {
                substitution,
                found,
            } => format!(
                "{}: this sequence has {} at {}, not {}, so it is not marked (the paper may number another isoform)",
                substitution.label,
                amino_acid_name(*found),
                substitution.position,
                amino_acid_name(substitution.from)
            ),
            Self::PastEnd {
                substitution,
                length,
            } => format!(
                "{}: position {} is past the end of this {} residue sequence, so it is not marked",
                substitution.label, substitution.position, length
            ),
        }
    }
}

/// Mutations of one protein, sorted and checked against its sequence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Mutations {
    /// Substitutions the sequence agrees with, by position.
    pub placed: Vec<Substitution>,
    /// Everything that could not be marked, and why.
    pub unplaced: Vec<Unplaced>,
}

impl Mutations {
    pub fn is_empty(&self) -> bool {
        self.placed.is_empty() && self.unplaced.is_empty()
    }

    /// 1-based positions that are marked on the sequence.
    pub fn positions(&self) -> Vec<usize> {
        let mut positions: Vec<usize> = self.placed.iter().map(|s| s.position).collect();
        positions.sort_unstable();
        positions.dedup();
        positions
    }
}

/// Split one ChEMBL mutation string into its parts, e.g. `V559D,T670I`.
pub fn split_variant(variant: &str) -> Vec<String> {
    variant
        .split(',')
        .map(|part| part.trim())
        .filter(|part| !part.is_empty())
        .map(str::to_string)
        .collect()
}

/// Check every mutation string in `variants` against `sequence`.
///
/// Duplicates are collapsed, so a mutant tested in twenty assays is one
/// marking on the sequence.
pub fn place(variants: &[String], sequence: &str) -> Mutations {
    let mut placed: Vec<Substitution> = Vec::new();
    let mut unplaced: Vec<Unplaced> = Vec::new();

    for variant in variants {
        if variant.trim().eq_ignore_ascii_case(UNSPECIFIED_VARIANT) {
            if !unplaced.contains(&Unplaced::Unspecified) {
                unplaced.push(Unplaced::Unspecified);
            }
            continue;
        }
        for part in split_variant(variant) {
            match Substitution::parse(&part) {
                Some(substitution) if substitution.fits(sequence) => {
                    if !placed.contains(&substitution) {
                        placed.push(substitution);
                    }
                }
                Some(substitution) => {
                    let entry = match substitution.residue_in(sequence) {
                        Some(found) => Unplaced::Mismatch {
                            substitution,
                            found,
                        },
                        None => Unplaced::PastEnd {
                            substitution,
                            length: sequence.chars().count(),
                        },
                    };
                    if !unplaced.contains(&entry) {
                        unplaced.push(entry);
                    }
                }
                None => {
                    let entry = Unplaced::Unparsed(part.clone());
                    if !unplaced.contains(&entry) {
                        unplaced.push(entry);
                    }
                }
            }
        }
    }

    placed.sort_by(|a, b| a.position.cmp(&b.position).then_with(|| a.to.cmp(&b.to)));
    Mutations { placed, unplaced }
}

/// Drop a parenthesised group that is nothing but citations.
///
/// UniProt marks its evidence inline, as in `(PubMed:22810897, ECO:0000269)`
/// or `(By similarity)`. Removing those leaves the sentence itself untouched;
/// a parenthesis that says anything else, such as `(Microbial infection)`, is
/// kept.
pub fn strip_citations(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(open) = rest.find('(') {
        let Some(close) = rest[open..].find(')').map(|at| open + at) else {
            break;
        };
        let inside = &rest[open + 1..close];
        let is_citation = !inside.is_empty()
            && inside.split(',').map(str::trim).all(|part| {
                part.eq_ignore_ascii_case("by similarity")
                    || part.eq_ignore_ascii_case("probable")
                    || part.eq_ignore_ascii_case("potential")
                    || part.starts_with("PubMed:")
                    || part.starts_with("ECO:")
                    || part.starts_with("Ref.")
            });
        out.push_str(&rest[..open]);
        if !is_citation {
            out.push_str(&rest[open..=close]);
        }
        rest = &rest[close + 1..];
    }
    out.push_str(rest);
    // Removing a citation can leave a space before the full stop.
    out.split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .replace(" .", ".")
}

/// The opening sentences of a description, up to about `max_chars`.
///
/// Returns the text and whether anything was left out, so the screen can say
/// that there is more rather than implying UniProt said only this.
pub fn short_description(text: &str, max_chars: usize) -> (String, bool) {
    let text = strip_citations(text);
    let trimmed = text.trim();
    if trimmed.chars().count() <= max_chars {
        return (trimmed.to_string(), false);
    }

    // Sentence ends are ". " — abbreviations such as "E.coli" carry no space.
    let mut taken = String::new();
    for sentence in trimmed.split_inclusive(". ") {
        if !taken.is_empty() && taken.chars().count() + sentence.chars().count() > max_chars {
            break;
        }
        taken.push_str(sentence);
        if taken.chars().count() >= max_chars {
            break;
        }
    }
    let taken = taken.trim();
    if taken.is_empty() || taken.chars().count() > max_chars * 2 {
        // One very long sentence: cut it at a word rather than mid-word.
        let mut cut = String::new();
        for word in trimmed.split_whitespace() {
            if cut.chars().count() + word.chars().count() + 1 > max_chars {
                break;
            }
            if !cut.is_empty() {
                cut.push(' ');
            }
            cut.push_str(word);
        }
        return (format!("{cut}…"), true);
    }
    (taken.to_string(), taken.len() < trimmed.len())
}

/// Full name of an amino-acid letter, for text a reader can follow.
///
/// Letters IUPAC leaves ambiguous keep their own meaning: `X` is any residue,
/// `B` is asparagine or aspartate, `Z` glutamine or glutamate.
pub fn amino_acid_name(letter: char) -> String {
    let name = match letter.to_ascii_uppercase() {
        'A' => "alanine",
        'R' => "arginine",
        'N' => "asparagine",
        'D' => "aspartate",
        'C' => "cysteine",
        'Q' => "glutamine",
        'E' => "glutamate",
        'G' => "glycine",
        'H' => "histidine",
        'I' => "isoleucine",
        'L' => "leucine",
        'K' => "lysine",
        'M' => "methionine",
        'F' => "phenylalanine",
        'P' => "proline",
        'S' => "serine",
        'T' => "threonine",
        'W' => "tryptophan",
        'Y' => "tyrosine",
        'V' => "valine",
        'U' => "selenocysteine",
        'O' => "pyrrolysine",
        'B' => "asparagine or aspartate",
        'Z' => "glutamine or glutamate",
        'X' => "any residue",
        '*' => "a stop",
        _ => return letter.to_string(),
    };
    format!("{name} ({})", letter.to_ascii_uppercase())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first 60 residues of ABL1 (UniProt P00519).
    const ABL1_START: &str = "MLEICLKLVGCKSKKGLSSSSSCYLEEALQRPVASDFEPQGLSEAARWNSKENLLAGPSE";

    #[test]
    fn citations_go_but_the_sentence_stays() {
        assert_eq!(
            strip_citations(
                "Phosphorylates TP73 (PubMed:28428613, ECO:0000269) and CASP9 (By similarity)."
            ),
            "Phosphorylates TP73 and CASP9."
        );
        assert_eq!(
            strip_citations("(Microbial infection) Acts as a receptor for HCV"),
            "(Microbial infection) Acts as a receptor for HCV",
            "a parenthesis that is not a citation is kept"
        );
        assert_eq!(strip_citations("No citations here."), "No citations here.");
        assert_eq!(
            strip_citations("Unclosed (PubMed:1 and more"),
            "Unclosed (PubMed:1 and more",
            "nothing is dropped when the text is not as expected"
        );
    }

    #[test]
    fn a_long_description_is_cut_at_a_sentence_and_says_so() {
        let text = "First sentence about the kinase. Second sentence with more detail. \
                    Third sentence nobody asked for.";
        let (short, shortened) = short_description(text, 60);
        assert_eq!(short, "First sentence about the kinase.");
        assert!(shortened);

        let (whole, shortened) = short_description("Short enough.", 60);
        assert_eq!(whole, "Short enough.");
        assert!(!shortened, "nothing was left out");

        // A single sentence longer than the limit is cut at a word.
        let (cut, shortened) = short_description(&"word ".repeat(40), 20);
        assert!(cut.ends_with('…'), "{cut}");
        assert!(cut.chars().count() <= 21, "{cut}");
        assert!(shortened);
    }

    #[test]
    fn a_substitution_is_read_exactly_as_chembl_writes_it() {
        let parsed = Substitution::parse("T315I").expect("parses");
        assert_eq!(parsed.from, 'T');
        assert_eq!(parsed.position, 315);
        assert_eq!(parsed.to, 'I');
        assert_eq!(
            parsed.describe(),
            "T315I: threonine (T) 315 replaced by isoleucine (I)"
        );
        assert_eq!(
            Substitution::parse(" m351t ").expect("parses").label,
            "M351T"
        );
        assert_eq!(
            Substitution::parse("M1250T").expect("parses").position,
            1250
        );
    }

    #[test]
    fn anything_that_is_not_a_substitution_is_not_invented() {
        for bad in [
            "UNDEFINED MUTATION",
            "T315",
            "315I",
            "315",
            "",
            "T0I",
            "delE746_A750",
            "T3-15I",
        ] {
            assert!(Substitution::parse(bad).is_none(), "`{bad}` must not parse");
        }
    }

    #[test]
    fn a_mutation_is_marked_only_where_the_sequence_agrees() {
        // ABL1 starts M L E I C, so M1V fits and L2V does too; M2V does not.
        let placed = place(&["M1V".to_string(), "L2V".to_string()], ABL1_START);
        assert_eq!(placed.positions(), vec![1, 2]);
        assert!(placed.unplaced.is_empty());

        let wrong = place(&["M2V".to_string()], ABL1_START);
        assert!(wrong.placed.is_empty(), "{wrong:?}");
        assert_eq!(
            wrong.unplaced,
            vec![Unplaced::Mismatch {
                substitution: Substitution::parse("M2V").expect("parses"),
                found: 'L',
            }]
        );
        assert!(
            wrong.unplaced[0]
                .describe()
                .contains("has leucine (L) at 2"),
            "{}",
            wrong.unplaced[0].describe()
        );
    }

    #[test]
    fn a_position_past_the_end_is_reported_not_clamped() {
        let placed = place(&["T315I".to_string()], ABL1_START);
        assert!(placed.placed.is_empty());
        assert_eq!(
            placed.unplaced,
            vec![Unplaced::PastEnd {
                substitution: Substitution::parse("T315I").expect("parses"),
                length: ABL1_START.len(),
            }]
        );
        let message = placed.unplaced[0].describe();
        let length = format!("this {} residue sequence", ABL1_START.len());
        assert!(
            message.contains("position 315 is past the end") && message.contains(&length),
            "{message}"
        );
    }

    #[test]
    fn combined_and_repeated_mutants_become_one_marking_each() {
        let variants = vec![
            "M1V,L2V".to_string(),
            "M1V".to_string(),
            "UNDEFINED MUTATION".to_string(),
            "UNDEFINED MUTATION".to_string(),
            "deletion".to_string(),
        ];
        let placed = place(&variants, ABL1_START);
        assert_eq!(placed.positions(), vec![1, 2]);
        assert_eq!(
            placed.unplaced,
            vec![
                Unplaced::Unspecified,
                Unplaced::Unparsed("deletion".to_string())
            ]
        );
    }

    #[test]
    fn two_different_residues_at_one_position_are_both_kept() {
        let placed = place(&["M1V".to_string(), "M1T".to_string()], ABL1_START);
        assert_eq!(placed.placed.len(), 2);
        assert_eq!(placed.positions(), vec![1], "one highlighted position");
    }
}
