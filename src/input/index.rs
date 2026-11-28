//! Reading a tabix (`.tbi`) or CSI (`.csi`) index of a bgzip-compressed VCF,
//! as `bcftools index` and `tabix` write them, to find where in the file a
//! stretch of a chromosome begins. houki never writes an index.
//!
//! Both formats are BGZF-compressed and little-endian (SAMv1 section 5 and
//! the CSI and tabix specifications of hts-specs). Only what a forward read
//! needs is kept: per chromosome, the offset of its first record, and a
//! lower bound on the offset of the records from a position on -- tabix's
//! linear index (one offset per 16 kb), or CSI's per-bin `loffset`.
//!
//! Offsets are BGZF virtual offsets: the file offset of a block in the upper
//! 48 bits, the offset within its decompressed text in the lower 16.

use std::collections::HashMap;
use std::io::Read;

/// The metadata pseudo-bin of a tabix index (htslib: `META_BIN`).
const TBI_META_BIN: u32 = 37450;
/// tabix's linear index: one entry per 2^14 bp.
const TBI_SHIFT: u32 = 14;
/// The `format` value of a VCF index (htslib: `TBX_VCF`).
const FORMAT_VCF: i32 = 2;

/// One chromosome's part of an index.
#[derive(Debug, Default)]
struct RefIndex {
    /// The smallest offset of a chunk: the chromosome's first record. None
    /// if the index holds no record of it.
    start: Option<u64>,
    /// tabix: per 16 kb window, the offset of the first record that overlaps
    /// it (or, for a window without records, of a neighbouring one).
    linear: Vec<u64>,
    /// CSI: per bin, the offset of the first record that overlaps the bin's
    /// start or lies after it.
    loffset: HashMap<u32, u64>,
}

/// A parsed index.
#[derive(Debug)]
pub struct Index {
    names: Vec<String>,
    refs: Vec<RefIndex>,
    /// CSI: (min_shift, depth); None for tabix.
    csi: Option<(u32, u32)>,
}

fn bad(what: impl std::fmt::Display) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, format!("index: {what}"))
}

/// Little-endian fields read off a byte slice.
struct Fields<'a>(&'a [u8]);

impl<'a> Fields<'a> {
    fn take(&mut self, n: usize) -> std::io::Result<&'a [u8]> {
        if self.0.len() < n {
            return Err(bad("it ends early"));
        }
        let (a, b) = self.0.split_at(n);
        self.0 = b;
        Ok(a)
    }
    fn i32(&mut self) -> std::io::Result<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u32(&mut self) -> std::io::Result<u32> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn u64(&mut self) -> std::io::Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    /// A count, which must not be negative.
    fn count(&mut self) -> std::io::Result<usize> {
        usize::try_from(self.i32()?).map_err(|_| bad("a negative count"))
    }
}

impl Index {
    /// The index file next to `vcf`, if there is one: `<vcf>.tbi`, else
    /// `<vcf>.csi`.
    pub fn beside(vcf: &str) -> Option<String> {
        [".tbi", ".csi"]
            .iter()
            .map(|ext| format!("{vcf}{ext}"))
            .find(|p| std::path::Path::new(p).is_file())
    }

    /// Read the index at `path`, told apart by its magic bytes.
    pub fn read(path: &str) -> std::io::Result<Index> {
        let mut bytes = Vec::new();
        crate::textio::open_input(path)?.read_to_end(&mut bytes)?;
        Index::parse(&bytes)
    }

    /// Parse a decompressed index.
    pub fn parse(bytes: &[u8]) -> std::io::Result<Index> {
        let mut f = Fields(bytes);
        match f.take(4)? {
            b"TBI\x01" => {
                let n_ref = f.count()?;
                let names = tabix_header(&mut f, n_ref)?;
                // Each sequence takes at least 4 bytes: a corrupt count
                // must not size the allocation.
                let mut refs = Vec::with_capacity(n_ref.min(bytes.len() / 4));
                for _ in 0..n_ref {
                    let mut r = RefIndex::default();
                    for _ in 0..f.count()? {
                        let bin = f.u32()?;
                        chunks(&mut f, bin != TBI_META_BIN, &mut r)?;
                    }
                    let n_intv = f.count()?;
                    r.linear = (0..n_intv).map(|_| f.u64()).collect::<Result<_, _>>()?;
                    refs.push(r);
                }
                Ok(Index {
                    names,
                    refs,
                    csi: None,
                })
            }
            b"CSI\x01" => {
                let min_shift = f.i32()?;
                let depth = f.i32()?;
                if !(1..=30).contains(&min_shift) || !(1..=10).contains(&depth) {
                    return Err(bad(format!("min_shift {min_shift}, depth {depth}")));
                }
                let (min_shift, depth) = (min_shift as u32, depth as u32);
                let l_aux = f.count()?;
                let mut aux = Fields(f.take(l_aux)?);
                // The auxiliary data of a tabix-style CSI index is the tabix
                // header less its magic and n_ref.
                if l_aux < 28 {
                    return Err(bad(
                        "a CSI index without tabix's header (not made for a VCF)",
                    ));
                }
                let names = tabix_header(&mut aux, usize::MAX)?;
                let n_ref = f.count()?;
                let meta_bin = (((1u64 << (3 * (depth + 1))) - 1) / 7 + 1) as u32;
                // Each sequence takes at least 4 bytes: a corrupt count
                // must not size the allocation.
                let mut refs = Vec::with_capacity(n_ref.min(bytes.len() / 4));
                for _ in 0..n_ref {
                    let mut r = RefIndex::default();
                    for _ in 0..f.count()? {
                        let bin = f.u32()?;
                        let loffset = f.u64()?;
                        if bin != meta_bin {
                            r.loffset.insert(bin, loffset);
                        }
                        chunks(&mut f, bin != meta_bin, &mut r)?;
                    }
                    refs.push(r);
                }
                if names.len() != n_ref {
                    return Err(bad("the names and the chromosomes differ in number"));
                }
                Ok(Index {
                    names,
                    refs,
                    csi: Some((min_shift, depth)),
                })
            }
            _ => Err(bad("neither a tabix (.tbi) nor a CSI (.csi) index")),
        }
    }

    /// Every chromosome the index names, in file order.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The index's number of chromosome `name`.
    pub fn tid(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|n| n == name)
    }

    /// The offset of the first record of chromosome `tid`; None if the index
    /// has no record of it.
    pub fn start(&self, tid: usize) -> Option<u64> {
        self.refs[tid].start
    }

    /// An offset at or before every record of chromosome `tid` whose POS is
    /// `pos` (1-based) or more, and not before the chromosome's first record.
    /// None if the index has no record of the chromosome.
    pub fn before(&self, tid: usize, pos: u64) -> Option<u64> {
        let r = &self.refs[tid];
        let start = r.start?;
        let p = pos.saturating_sub(1); // 0-based
        let found = match self.csi {
            None => {
                let w = (p >> TBI_SHIFT).min(r.linear.len().saturating_sub(1) as u64);
                r.linear.get(w as usize).copied()
            }
            Some((min_shift, depth)) => {
                // The smallest bin that holds the position and is in the
                // index, from the deepest level up: its start is at or
                // before the position, and so is its loffset's record.
                (0..=depth).rev().find_map(|level| {
                    let shift = min_shift + 3 * (depth - level);
                    let first = ((1u64 << (3 * level)) - 1) / 7; // bins above this level
                    let k = (p >> shift).min((1u64 << (3 * level)) - 1);
                    r.loffset.get(&((first + k) as u32)).copied()
                })
            }
        };
        // An entry of 0, or one before the chromosome (htslib writes 0 where
        // it has nothing), means: from the chromosome's first record.
        Some(found.map_or(start, |v| v.max(start)))
    }
}

/// The tabix header after `n_ref`: format, columns, meta, skip, names.
/// Returns the names; `n_ref` is how many to expect (`usize::MAX`: any).
fn tabix_header(f: &mut Fields, n_ref: usize) -> std::io::Result<Vec<String>> {
    let format = f.i32()?;
    if format & 0xffff != FORMAT_VCF {
        return Err(bad(format!("not made for a VCF (format {format})")));
    }
    f.take(5 * 4)?; // col_seq, col_beg, col_end, meta, skip
    let l_nm = f.count()?;
    let nm = f.take(l_nm)?;
    let names: Vec<String> = nm
        .split(|&b| b == 0)
        .filter(|n| !n.is_empty())
        .map(|n| String::from_utf8_lossy(n).into_owned())
        .collect();
    if n_ref != usize::MAX && names.len() != n_ref {
        return Err(bad("the names and the chromosomes differ in number"));
    }
    Ok(names)
}

/// A bin's chunk list; a real bin's chunk starts lower the chromosome's start.
fn chunks(f: &mut Fields, real: bool, r: &mut RefIndex) -> std::io::Result<()> {
    for _ in 0..f.count()? {
        let beg = f.u64()?;
        f.u64()?; // end
        if real {
            r.start = Some(r.start.map_or(beg, |s| s.min(beg)));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{IndexKind, bgzf_indexed, rows_vcf};

    /// Rows on two chromosomes, 1 kb to 400 kb apart.
    fn fixture() -> Vec<(&'static str, u32)> {
        let mut rows = Vec::new();
        for i in 0..300u32 {
            rows.push(("1", 1000 + i * 1000));
        }
        rows.push(("1", 700_000));
        for i in 0..50u32 {
            rows.push(("2", 5_000_000 + i * 20_000));
        }
        rows
    }

    #[test]
    fn offsets_bound_the_records_from_a_position_on() {
        let rows = fixture();
        let vcf = rows_vcf(&rows);
        for kind in [IndexKind::Tbi, IndexKind::Csi] {
            let (_, offsets, index) = bgzf_indexed(vcf.as_bytes(), 700, kind);
            let idx = Index::parse(&index).unwrap();
            assert_eq!(idx.names(), ["1", "2"]);
            assert_eq!(idx.tid("2"), Some(1));
            assert_eq!(idx.tid("3"), None);
            for (tid, chrom) in ["1", "2"].iter().enumerate() {
                let of: Vec<(u64, u64)> = rows
                    .iter()
                    .zip(&offsets)
                    .filter(|(r, _)| r.0 == *chrom)
                    .map(|(r, &o)| (r.1 as u64, o))
                    .collect();
                assert_eq!(idx.start(tid), Some(of[0].1), "{kind:?} {chrom}");
                let mut tight = 0;
                for pos in (1..6_100_000u64).step_by(7_919) {
                    let got = idx.before(tid, pos).unwrap();
                    assert!(got >= of[0].1);
                    // At or before the first record from `pos` on ...
                    if let Some(&(_, first)) = of.iter().find(|(p, _)| *p >= pos) {
                        assert!(got <= first, "{kind:?} {chrom}:{pos}");
                        // ... and not the chromosome's start when records
                        // lie more than a few windows before it.
                        let far = of.iter().filter(|(p, _)| *p + 200_000 < pos).count();
                        tight += (far > 0 && got > of[0].1) as usize;
                    }
                }
                assert!(tight > 0, "{kind:?} {chrom}: the index never skips ahead");
            }
        }
    }

    #[test]
    fn bad_indexes_are_named() {
        let err = |b: &[u8]| Index::parse(b).unwrap_err().to_string();
        assert!(err(b"BAI\x01").contains("neither"));
        assert!(err(b"TBI\x01\x01\0\0\0").contains("ends early"));
        // A tabix index of a BED file (format 0x10000: generic, ucsc).
        let mut bed = b"TBI\x01".to_vec();
        bed.extend(1i32.to_le_bytes());
        bed.extend(0x10000i32.to_le_bytes());
        bed.extend([0u8; 64]);
        assert!(err(&bed).contains("not made for a VCF"));
        // A count of sequences far beyond the file (found by fuzzing: it
        // sized an allocation).
        let mut many = b"TBI\x01".to_vec();
        many.extend(i32::MAX.to_le_bytes());
        many.extend(2i32.to_le_bytes());
        many.extend([0u8; 64]);
        assert!(Index::parse(&many).is_err());
    }
}
