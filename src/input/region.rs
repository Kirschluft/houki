//! Which part of the input to scan: whole chromosomes, or one stretch of each.

use std::fmt;
use std::str::FromStr;

/// One chromosome, or the stretch of it from `start` to `end`, in bp,
/// 1-based and inclusive, as samtools and bcftools write regions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Region {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
}

impl Region {
    /// The whole of `chrom`.
    pub fn chrom(chrom: &str) -> Region {
        Region {
            chrom: chrom.to_string(),
            start: 1,
            end: u64::MAX,
        }
    }

    pub fn is_whole(&self) -> bool {
        self.start <= 1 && self.end == u64::MAX
    }

    pub fn contains(&self, pos: u64) -> bool {
        self.start <= pos && pos <= self.end
    }
}

/// `CHR`, `CHR:START-END`, `CHR:START-` or `CHR:POS`; thousands separators
/// (`1,000,000`) are allowed. A name that contains `:` (HLA contigs) goes in
/// braces, as with samtools: `{HLA-A*01:01}` or `{HLA-A*01:01}:10-20`; without
/// them, a `:` followed by something that is not a range is part of the name.
impl FromStr for Region {
    type Err = String;

    fn from_str(s: &str) -> Result<Region, String> {
        let num = |t: &str| -> Option<u64> { t.replace(',', "").parse().ok() };
        if s.is_empty() {
            return Err("an empty region".into());
        }
        if let Some(rest) = s.strip_prefix('{') {
            let Some((chrom, range)) = rest.split_once('}') else {
                return Err(format!("region {s:?} has no closing brace"));
            };
            if chrom.is_empty() {
                return Err(format!("region {s:?} has no name between the braces"));
            }
            return match range.strip_prefix(':') {
                None if range.is_empty() => Ok(Region::chrom(chrom)),
                Some(range) => format!("x:{range}").parse::<Region>().map(|r| Region {
                    chrom: chrom.to_string(),
                    ..r
                }),
                None => Err(format!("region {s:?} is not {{NAME}}:START-END")),
            };
        }
        let Some((chrom, range)) = s.rsplit_once(':') else {
            return Ok(Region::chrom(s));
        };
        let (start, end) = match range.split_once('-') {
            Some((a, "")) => (num(a), Some(u64::MAX)),
            Some((a, b)) => (num(a), num(b)),
            None => (num(range), num(range)),
        };
        let (Some(start), Some(end)) = (start, end) else {
            // Not a range: a contig name with a colon in it.
            return Ok(Region::chrom(s));
        };
        if chrom.is_empty() || start == 0 || end < start {
            return Err(format!(
                "region {s:?} is not CHR:START-END, 1-based with START <= END"
            ));
        }
        Ok(Region {
            chrom: chrom.to_string(),
            start,
            end,
        })
    }
}

impl fmt::Display for Region {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let chrom = if self.chrom.contains(':') {
            format!("{{{}}}", self.chrom)
        } else {
            self.chrom.clone()
        };
        match (self.is_whole(), self.end) {
            (true, _) => write!(f, "{chrom}"),
            (false, u64::MAX) => write!(f, "{chrom}:{}-", self.start),
            (false, end) => write!(f, "{chrom}:{}-{end}", self.start),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_regions() {
        let r = |s: &str| s.parse::<Region>();
        let at = |c: &str, a, b| {
            Ok(Region {
                chrom: c.into(),
                start: a,
                end: b,
            })
        };
        assert_eq!(r("chr1"), Ok(Region::chrom("chr1")));
        assert_eq!(r("1:1000-2000"), at("1", 1000, 2000));
        assert_eq!(r("1:1,000,000-2,000,000"), at("1", 1_000_000, 2_000_000));
        assert_eq!(r("Z:5000-"), at("Z", 5000, u64::MAX));
        assert_eq!(r("1:1500"), at("1", 1500, 1500));
        // A colon in the name: braces, or a tail that is not a range.
        assert_eq!(r("{HLA-A*01:01}"), Ok(Region::chrom("HLA-A*01:01")));
        assert_eq!(r("{HLA-A*01:01}:10-20"), at("HLA-A*01:01", 10, 20));
        assert_eq!(r("HLA-A*01:01:10-20"), at("HLA-A*01:01", 10, 20));
        assert_eq!(r("chrUn:abc"), Ok(Region::chrom("chrUn:abc")));
        // Without braces a numeric tail is a position, as samtools reads it.
        assert_eq!(r("HLA-A*01:01"), at("HLA-A*01", 1, 1));
        for bad in [
            "", "1:0-5", "1:20-10", ":1-5", "{HLA", "{x}y", "{x}:9-1", "{}", "{}:1-5",
        ] {
            assert!(r(bad).is_err(), "{bad:?}");
        }
        for s in ["chr1", "1:1000-2000", "Z:5000-", "{HLA-A*01:01}:10-20"] {
            assert_eq!(r(s).unwrap().to_string(), s);
        }
    }
}
