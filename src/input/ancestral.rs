//! Polarisation by the ancestral allele in INFO/AA.

/// How a row's alleles relate to its ancestral allele.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Polarity {
    /// Not asked for: `1` (ALT) is taken as derived.
    Unread,
    /// AA is REF: `1` is derived already.
    AsIs,
    /// AA is ALT: the alleles are swapped so that `1` is derived.
    Flip,
    /// No AA, or AA unknown (`.`, `-`, `N`, `?`, empty).
    Missing,
    /// AA is a sequence, but neither REF nor ALT.
    Mismatch,
}

/// The polarity of a row from its REF, ALT and INFO fields. AA is compared
/// without regard to case (1000 Genomes writes low-confidence calls in lower
/// case), and only up to a `|` (1000 Genomes: `AA=A|||`).
pub(super) fn polarity(reference: &[u8], alt: &[u8], info: &[u8]) -> Polarity {
    let Some(aa) = info
        .split(|&b| b == b';')
        .find_map(|kv| kv.strip_prefix(b"AA="))
    else {
        return Polarity::Missing;
    };
    let aa = aa.split(|&b| b == b'|').next().unwrap_or_default();
    if aa.is_empty() || matches!(aa, b"." | b"-" | b"N" | b"n" | b"?") {
        return Polarity::Missing;
    }
    if aa.eq_ignore_ascii_case(reference) {
        Polarity::AsIs
    } else if aa.eq_ignore_ascii_case(alt) {
        Polarity::Flip
    } else {
        Polarity::Mismatch
    }
}

#[cfg(test)]
mod tests {
    use super::Polarity::*;
    use super::*;

    #[test]
    fn reads_the_ancestral_allele() {
        let p =
            |r: &str, a: &str, info: &str| polarity(r.as_bytes(), a.as_bytes(), info.as_bytes());
        assert_eq!(p("A", "C", "AA=A"), AsIs);
        assert_eq!(p("A", "C", "DP=10;AA=C;AF=0.1"), Flip);
        assert_eq!(p("A", "C", "AA=c|||"), Flip); // 1000 Genomes, low confidence
        assert_eq!(p("A", "C", "AA=G"), Mismatch);
        assert_eq!(p("AT", "A", "AA=AT"), AsIs);
        for info in [
            "DP=10", ".", "AA=.", "AA=-", "AA=N", "AA=", "AA=?|||", "XAA=A",
        ] {
            assert_eq!(p("A", "C", info), Missing, "{info}");
        }
    }
}
