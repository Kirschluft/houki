//! Genetic maps (`--map`): the genetic position of each site, from a map in
//! selscan's format.

use crate::panel::Panel;
use crate::runlog::Report;
use crate::textio::{Table, open_input};
use std::collections::HashMap;
use std::io::BufRead;

/// Map positions per chromosome: (bp, cM), sorted by bp, no bp twice.
pub struct GeneticMap {
    chroms: HashMap<String, Vec<(u64, f64)>>,
}

/// How a panel's sites got their genetic positions.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Placement {
    /// At a position the map lists.
    pub exact: usize,
    /// Between two map positions, linearly.
    pub interpolated: usize,
    /// Before the first or after the last map position, at the rate of the
    /// nearest map interval.
    pub extrapolated: usize,
}

impl GeneticMap {
    /// Read a map, plain or gzip: one line per position, `CHR ID CM BP`
    /// separated by whitespace (selscan's and PLINK's .map format). Lines
    /// that are empty or start with `#` are skipped, and so is a first line
    /// whose CM and BP are not numbers (a header). Positions must ascend
    /// within a chromosome with CM never falling; a position listed twice
    /// must have the same CM.
    pub fn read(path: &str) -> std::io::Result<GeneticMap> {
        GeneticMap::parse(open_input(path)?, path)
    }

    fn parse(r: impl BufRead, path: &str) -> std::io::Result<GeneticMap> {
        let bad = |line: usize, msg: String| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("{path}, line {line}: {msg}"),
            )
        };
        let mut chroms: HashMap<String, Vec<(u64, f64)>> = HashMap::new();
        for (i, line) in r.lines().enumerate() {
            let line = line?;
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.is_empty() || f[0].starts_with('#') {
                continue;
            }
            if f.len() != 4 {
                return Err(bad(
                    i + 1,
                    format!("{} columns; want CHR ID CM BP", f.len()),
                ));
            }
            let (cm, bp) = (f[2].parse::<f64>(), f[3].parse::<u64>());
            let (Ok(cm), Ok(bp)) = (cm, bp) else {
                if i == 0 {
                    continue; // a header
                }
                return Err(bad(
                    i + 1,
                    format!("CM {:?} or BP {:?} is not a number", f[2], f[3]),
                ));
            };
            if !cm.is_finite() {
                return Err(bad(i + 1, format!("CM {cm} is not finite")));
            }
            let points = chroms.entry(f[0].to_string()).or_default();
            if let Some(&(last_bp, last_cm)) = points.last() {
                if bp < last_bp {
                    return Err(bad(
                        i + 1,
                        format!(
                            "{}:{bp} follows {bp_prev}; sort the map",
                            f[0],
                            bp_prev = last_bp
                        ),
                    ));
                }
                if bp == last_bp {
                    if cm != last_cm {
                        return Err(bad(
                            i + 1,
                            format!("{}:{bp} listed again with another CM", f[0]),
                        ));
                    }
                    continue;
                }
                if cm < last_cm {
                    return Err(bad(
                        i + 1,
                        format!("CM falls at {}:{bp} ({cm} after {last_cm})", f[0]),
                    ));
                }
            }
            points.push((bp, cm));
        }
        Ok(GeneticMap { chroms })
    }

    /// Place every panel's sites (see `place`).
    pub fn place_all(&self, panels: &mut [Panel]) -> Result<MapReport, String> {
        let chroms = panels
            .iter_mut()
            .map(|p| Ok((p.chrom.clone(), self.place(p)?)))
            .collect::<Result<_, String>>()?;
        Ok(MapReport { chroms })
    }

    /// Give every site of `panel` its genetic position. A chromosome the map
    /// lacks, or has fewer than two positions for, is an error.
    pub fn place(&self, panel: &mut Panel) -> Result<Placement, String> {
        let Some(points) = self.chroms.get(&panel.chrom) else {
            return Err(format!(
                "the map has no positions on chromosome {}",
                panel.chrom
            ));
        };
        let mut placed = Placement::default();
        let mut genetic = Vec::with_capacity(panel.nsites());
        for &pos in &panel.pos {
            let k = points.partition_point(|&(bp, _)| bp < pos);
            let cm = if points.get(k).is_some_and(|&(bp, _)| bp == pos) {
                placed.exact += 1;
                points[k].1
            } else {
                if points.len() < 2 {
                    return Err(format!(
                        "the map has one position on chromosome {}; at least two are needed \
                         to place sites between or beyond them",
                        panel.chrom
                    ));
                }
                // The interval around pos, or the nearest one at either end.
                let j = k.clamp(1, points.len() - 1);
                let ((b0, c0), (b1, c1)) = (points[j - 1], points[j]);
                if k == 0 || k == points.len() {
                    placed.extrapolated += 1;
                } else {
                    placed.interpolated += 1;
                }
                c0 + (c1 - c0) * (pos as f64 - b0 as f64) / (b1 as f64 - b0 as f64)
            };
            genetic.push(cm);
        }
        panel.genetic = Some(genetic);
        Ok(placed)
    }
}

/// How every chromosome's sites were placed on the map.
pub struct MapReport {
    pub chroms: Vec<(String, Placement)>,
}

impl MapReport {
    pub fn total(&self) -> Placement {
        let mut t = Placement::default();
        for (_, p) in &self.chroms {
            t.exact += p.exact;
            t.interpolated += p.interpolated;
            t.extrapolated += p.extrapolated;
        }
        t
    }
}

impl MapReport {
    /// The Input section's row: how the sites were placed.
    pub fn rows(&self, b: &mut crate::runlog::Block) {
        let t = self.total();
        let n = crate::runlog::thousands;
        b.row(
            "genetic map",
            n(t.exact as u64),
            format!(
                "at a map position; {} between, {} beyond its ends",
                n(t.interpolated as u64),
                n(t.extrapolated as u64)
            ),
        );
    }
}

impl Report for MapReport {
    fn warnings(&self) -> Vec<String> {
        // Beyond the map, the rate of its last interval is a guess.
        let t = self.total();
        let n = t.exact + t.interpolated + t.extrapolated;
        if 100 * t.extrapolated > n {
            vec![format!(
                "{} of {n} sites lie beyond the ends of the map and were placed at the rate \
                 of its nearest interval; check that the map covers the chromosomes",
                t.extrapolated
            )]
        } else {
            Vec::new()
        }
    }

    fn detail(&self) -> Option<(String, Table)> {
        let mut t = Table::new(&["chrom", "exact", "interpolated", "extrapolated"]);
        for (chrom, p) in &self.chroms {
            let counts = [p.exact, p.interpolated, p.extrapolated];
            t.row(std::iter::once(chrom.clone()).chain(counts.map(|n| n.to_string())));
        }
        Some(("genetic map placement, per chromosome".into(), t))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::{VcfFilter, parse_vcf};
    use crate::testutil::rows_vcf;

    fn map(text: &str) -> std::io::Result<GeneticMap> {
        GeneticMap::parse(text.as_bytes(), "test.map")
    }

    #[test]
    fn places_sites_exactly_between_and_beyond() {
        let m = map("chr id cM bp\n\
                     1 a 1.0 2000\n\
                     1 b 1.0 2000\n\
                     1 c 3.0 4000\n\
                     # comment\n\
                     1 d 4.0 6000\n")
        .unwrap();
        let vcf = rows_vcf(&[
            ("1", 1000),
            ("1", 2000),
            ("1", 3000),
            ("1", 5000),
            ("1", 8000),
        ]);
        let mut p = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.0))
            .unwrap()
            .panels
            .remove(0);
        let placed = m.place(&mut p).unwrap();
        // 1000: before the map, at the first interval's rate (1 cM / kb);
        // 8000: after it, at the last's (0.5 cM / kb).
        assert_eq!(p.genetic.unwrap(), [0.0, 1.0, 2.0, 3.5, 5.0]);
        assert_eq!(
            placed,
            Placement {
                exact: 1,
                interpolated: 2,
                extrapolated: 2
            }
        );
    }

    #[test]
    fn bad_maps_are_rejected() {
        for (text, why) in [
            ("1 a 1 2000\n1 b 2 1000\n", "sort the map"),
            ("1 a 2 1000\n1 b 1 2000\n", "CM falls"),
            ("1 a 1 1000\n1 b 2 1000\n", "another CM"),
            ("1 a 1 1000 x\n", "5 columns"),
            ("1 a 1 1000\n1 b x 2000\n", "not a number"),
        ] {
            let e = map(text).err().unwrap();
            assert!(e.to_string().contains(why), "{text:?}: {e}");
        }
        let vcf = rows_vcf(&[("2", 1000), ("2", 2000)]);
        let mut p = parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.0))
            .unwrap()
            .panels
            .remove(0);
        let e = map("1 a 1 1000\n1 b 2 2000\n")
            .unwrap()
            .place(&mut p)
            .unwrap_err();
        assert!(e.contains("no positions on chromosome 2"), "{e}");
    }
}
