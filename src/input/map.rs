//! Genetic maps (`--map`): the genetic position of each site, from a map in
//! selscan's format.

use crate::panel::Panel;
use crate::runlog::Report;
use crate::textio::{Table, open_input};
use std::collections::HashMap;
use std::io::BufRead;

/// Map positions per chromosome.
pub struct GeneticMap {
    chroms: HashMap<String, Chrom>,
}

/// One chromosome of the map: its positions (bp, cM), sorted by bp and with
/// no bp twice.
struct Chrom {
    points: Vec<(u64, f64)>,
    /// Interval i, between points i and i + 1, was raised by `--map-floor`;
    /// empty without it.
    raised: Vec<bool>,
}

/// An error from opening or reading the map, which does not say which file.
fn named(path: &str, e: std::io::Error) -> std::io::Error {
    std::io::Error::new(e.kind(), format!("{path}: {e}"))
}

/// cM per bp between two map positions.
fn rate(a: (u64, f64), b: (u64, f64)) -> f64 {
    (b.1 - a.1) / (b.0 - a.0) as f64
}

/// cM per bp between a chromosome's first and last position; 0 where it has
/// no span in bp.
fn mean_rate(points: &[(u64, f64)]) -> f64 {
    match (points.first(), points.last()) {
        (Some(&a), Some(&b)) if b.0 > a.0 => rate(a, b),
        _ => 0.0,
    }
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
    /// In an interval `--map-floor` raised, the nearest interval counting
    /// for a site beyond the map's ends; 0 without it.
    pub raised: usize,
}

impl GeneticMap {
    /// Read a map, plain or gzip: one line per position, `CHR ID CM BP`
    /// separated by whitespace (selscan's and PLINK's .map format). Lines
    /// that are empty or start with `#` are skipped, and so is a first line
    /// whose CM and BP are both not numbers (a header). Positions must ascend
    /// within a chromosome with CM never falling; a position listed twice
    /// must have the same CM. Every error names the file.
    pub fn read(path: &str) -> std::io::Result<GeneticMap> {
        let input = open_input(path).map_err(|e| named(path, e))?;
        GeneticMap::parse(input, path)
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
            let line = line.map_err(|e| named(path, e))?;
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.is_empty() || f[0].starts_with('#') {
                continue;
            }
            if f.len() != 4 {
                let s = if f.len() == 1 { "" } else { "s" };
                return Err(bad(
                    i + 1,
                    format!("{} column{s} instead of four (CHR ID CM BP)", f.len()),
                ));
            }
            let (cm, bp) = (f[2].parse::<f64>(), f[3].parse::<u64>());
            let (cm, bp) = match (cm, bp) {
                (Ok(cm), Ok(bp)) => (cm, bp),
                // A header has neither number. With one of the two, the
                // line is a position with a mistake in it.
                (Err(_), Err(_)) if i == 0 => continue,
                _ => {
                    return Err(bad(
                        i + 1,
                        format!("CM {:?} or BP {:?} is not a number", f[2], f[3]),
                    ));
                }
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
                            "{}:{bp} follows {bp_prev}. Sort the map",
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
        Ok(GeneticMap {
            chroms: chroms
                .into_iter()
                .map(|(name, points)| {
                    let raised = Vec::new();
                    (name, Chrom { points, raised })
                })
                .collect(),
        })
    }

    /// Raise every interval below `factor` times its chromosome's mean rate
    /// to that floor, and scale the other intervals so that the chromosome
    /// keeps its total cM (`--map-floor`): the floored map and what it did.
    /// Each chromosome's first and last position keep their cM exactly. A
    /// chromosome with fewer than two positions or no span is left as it is
    /// and named in the report.
    pub fn floored(mut self, factor: f64) -> (GeneticMap, FloorReport) {
        let mut counts = HashMap::new();
        let mut skipped = Vec::new();
        for (name, c) in self.chroms.iter_mut() {
            let mean = mean_rate(&c.points);
            if c.points.len() < 2 || mean <= 0.0 {
                skipped.push(name.clone());
                continue;
            }
            let lengths: Vec<f64> = c
                .points
                .windows(2)
                .map(|w| (w[1].0 - w[0].0) as f64)
                .collect();
            let mut rates: Vec<f64> = c.points.windows(2).map(|w| rate(w[0], w[1])).collect();
            let raised = floor_rates(&lengths, &mut rates, factor * mean);
            let last = c.points[c.points.len() - 1].1;
            let mut cm = c.points[0].1;
            for i in 1..c.points.len() {
                cm += lengths[i - 1] * rates[i - 1];
                c.points[i].1 = cm;
            }
            // Rebuilding the column accumulates rounding, so the last
            // position keeps the cM the map gave it.
            c.points.last_mut().expect("at least two positions").1 = last;
            counts.insert(
                name.clone(),
                FloorCounts {
                    intervals: rates.len(),
                    raised: raised.iter().filter(|&&r| r).count(),
                },
            );
            c.raised = raised;
        }
        skipped.sort();
        (
            self,
            FloorReport {
                factor,
                chroms: counts,
                skipped,
            },
        )
    }

    /// Place every panel's sites (see `place`).
    pub fn place_all(&self, panels: &mut [Panel]) -> Result<MapReport, String> {
        let chroms = panels
            .iter_mut()
            .map(|p| Ok((p.chrom.clone(), self.place(p)?)))
            .collect::<Result<_, String>>()?;
        Ok(MapReport {
            chroms,
            floor: None,
        })
    }

    /// Give every site of `panel` its genetic position. A chromosome the map
    /// lacks, or has fewer than two positions for, is an error.
    pub fn place(&self, panel: &mut Panel) -> Result<Placement, String> {
        let Some(chrom) = self.chroms.get(&panel.chrom) else {
            return Err(format!(
                "the map has no positions on chromosome {}",
                panel.chrom
            ));
        };
        let points = &chrom.points;
        let mut placed = Placement::default();
        let mut genetic = Vec::with_capacity(panel.nsites());
        for &pos in &panel.pos {
            let k = points.partition_point(|&(bp, _)| bp < pos);
            // The interval the site falls in, for the count below: a site
            // at a map position takes the interval that starts there, or
            // the one that ends there at the last position.
            let mut interval = k.min(points.len().saturating_sub(2));
            let cm = if points.get(k).is_some_and(|&(bp, _)| bp == pos) {
                placed.exact += 1;
                points[k].1
            } else {
                if points.len() < 2 {
                    return Err(format!(
                        "the map has one position on chromosome {}. At least two are needed \
                         to place sites between or beyond them",
                        panel.chrom
                    ));
                }
                // The interval around pos, or the nearest one at either end.
                let j = k.clamp(1, points.len() - 1);
                interval = j - 1;
                let ((b0, c0), (b1, c1)) = (points[j - 1], points[j]);
                if k == 0 || k == points.len() {
                    placed.extrapolated += 1;
                } else {
                    placed.interpolated += 1;
                }
                c0 + (c1 - c0) * (pos as f64 - b0 as f64) / (b1 as f64 - b0 as f64)
            };
            if chrom.raised.get(interval) == Some(&true) {
                placed.raised += 1;
            }
            genetic.push(cm);
        }
        panel.genetic = Some(genetic);
        Ok(placed)
    }
}

/// Every rate at least `floor`, with the rest scaled so that the total
/// genetic distance (the sum of length x rate) is kept: which intervals were
/// raised. Scaling the rest can push another interval below the floor, so
/// the raised set grows until it settles, as `floor_rates` in
/// prototype/evaluation/chicken/chicken_map.py does.
fn floor_rates(lengths: &[f64], rates: &mut [f64], floor: f64) -> Vec<bool> {
    let given = rates.to_vec();
    let total: f64 = lengths.iter().zip(&given).map(|(l, r)| l * r).sum();
    let mut low = vec![false; rates.len()];
    // The set only grows, so it settles in at most one round per interval.
    for _ in 0..=rates.len() {
        let (mut fixed, mut free) = (0.0, 0.0);
        for (i, (&l, &r)) in lengths.iter().zip(&given).enumerate() {
            if low[i] {
                fixed += l * floor;
            } else {
                free += l * r;
            }
        }
        // The mean rate is the mean weighted by length, so below it at
        // least one interval is at or above the floor and `free` is
        // positive. A floor at or above the mean is not reachable through
        // the command line.
        if free <= 0.0 {
            break;
        }
        let scale = (total - fixed) / free;
        let mut again = false;
        for i in 0..rates.len() {
            rates[i] = if low[i] { floor } else { given[i] * scale };
            if !low[i] && rates[i] < floor {
                low[i] = true;
                again = true;
            }
        }
        if !again {
            break;
        }
    }
    low
}

/// How many intervals of one chromosome `--map-floor` raised.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FloorCounts {
    pub intervals: usize,
    pub raised: usize,
}

/// What `--map-floor` did to the map.
pub struct FloorReport {
    /// The share of the mean rate every interval was raised to.
    pub factor: f64,
    pub chroms: HashMap<String, FloorCounts>,
    /// Chromosomes left as they are: fewer than two positions or no span.
    pub skipped: Vec<String>,
}

impl FloorReport {
    /// The intervals of every chromosome, and how many were raised.
    fn total(&self) -> FloorCounts {
        let mut t = FloorCounts::default();
        for c in self.chroms.values() {
            t.intervals += c.intervals;
            t.raised += c.raised;
        }
        t
    }
}

/// How every chromosome's sites were placed on the map.
pub struct MapReport {
    pub chroms: Vec<(String, Placement)>,
    /// What `--map-floor` did, when it was given.
    pub floor: Option<FloorReport>,
}

impl MapReport {
    pub fn total(&self) -> Placement {
        let mut t = Placement::default();
        for (_, p) in &self.chroms {
            t.exact += p.exact;
            t.interpolated += p.interpolated;
            t.extrapolated += p.extrapolated;
            t.raised += p.raised;
        }
        t
    }

    /// The sites placed on the map.
    fn sites(&self) -> usize {
        let t = self.total();
        t.exact + t.interpolated + t.extrapolated
    }
}

impl MapReport {
    /// The Input section's rows: how the sites were placed, and what the
    /// floor did.
    pub fn rows(&self, b: &mut crate::runlog::Block) {
        let t = self.total();
        let n = crate::runlog::thousands;
        b.row(
            "genetic map",
            n(t.exact as u64),
            format!(
                "at a map position, {} between positions and {} beyond the map's ends",
                n(t.interpolated as u64),
                n(t.extrapolated as u64)
            ),
        );
        if let Some(f) = &self.floor {
            let c = f.total();
            b.row(
                "  raised",
                n(c.raised as u64),
                format!(
                    "of {} intervals, holding {} sites, to {} of the chromosome's \
                     mean rate (--map-floor)",
                    n(c.intervals as u64),
                    n(t.raised as u64),
                    f.factor
                ),
            );
        }
    }
}

impl Report for MapReport {
    fn warnings(&self) -> Vec<String> {
        let mut out = Vec::new();
        // Beyond the map, the rate of its last interval is a guess.
        let t = self.total();
        let n = self.sites();
        if 100 * t.extrapolated > n {
            out.push(format!(
                "{} of {n} sites lie beyond the ends of the map and were placed at \
                 the rate of its nearest interval.\n\
                 Check that the map covers the chromosomes.",
                t.extrapolated
            ));
        }
        if let Some(f) = &self.floor {
            // Only the chromosomes the run read: a map may list others.
            let left: Vec<&str> = f
                .skipped
                .iter()
                .filter(|c| self.chroms.iter().any(|(name, _)| name == *c))
                .map(String::as_str)
                .collect();
            if !left.is_empty() {
                out.push(format!(
                    "--map-floor left {} as {} is, for fewer than two map positions \
                     or no span in cM.",
                    left.join(", "),
                    if left.len() == 1 { "it" } else { "they" }
                ));
            }
        }
        out
    }

    fn detail(&self) -> Option<(String, Table)> {
        let mut head = vec!["chrom", "exact", "interpolated", "extrapolated"];
        if self.floor.is_some() {
            head.extend(["intervals", "raised", "sites_raised"]);
        }
        let mut t = Table::new(&head);
        for (chrom, p) in &self.chroms {
            let mut cells = vec![
                chrom.clone(),
                p.exact.to_string(),
                p.interpolated.to_string(),
                p.extrapolated.to_string(),
            ];
            if let Some(f) = &self.floor {
                let c = f.chroms.get(chrom).copied().unwrap_or_default();
                cells.extend([
                    c.intervals.to_string(),
                    c.raised.to_string(),
                    p.raised.to_string(),
                ]);
            }
            t.row(cells);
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
                extrapolated: 2,
                ..Default::default()
            }
        );
    }

    /// A chromosome's positions, for the tests.
    fn points(m: &GeneticMap, chrom: &str) -> Vec<(u64, f64)> {
        m.chroms[chrom].points.clone()
    }

    #[test]
    fn the_floor_keeps_the_total_and_raises_every_low_rate() {
        // The rule itself, as floor_rates in chicken_map.py: one bin raised
        // and the rest scaled, and a case where scaling pushes a second bin
        // under the floor.
        let lengths = [1.0, 1.0, 2.0];
        let mut rates = [0.0, 1.0, 1.0];
        let raised = floor_rates(&lengths, &mut rates, 0.3);
        let total: f64 = lengths.iter().zip(&rates).map(|(l, r)| l * r).sum();
        assert_eq!(raised, [true, false, false]);
        assert!((total - 3.0).abs() < 1e-12, "{rates:?}");
        assert!(rates.iter().all(|&r| r >= 0.3), "{rates:?}");
        let mut rates = [0.0, 0.32, 2.68];
        let raised = floor_rates(&[1.0, 1.0, 1.0], &mut rates, 0.3);
        assert_eq!(raised, [true, true, false]);
        assert!(
            rates
                .iter()
                .zip([0.3, 0.3, 2.4])
                .all(|(a, b)| (a - b).abs() < 1e-12),
            "{rates:?}"
        );
    }

    #[test]
    fn the_floor_rebuilds_the_map_and_keeps_its_cm() {
        // chr 1: a first interval without a crossover, then two equal ones.
        // At 30% of the mean rate (2 cM over 3 kb) the first interval takes
        // 0.2 cM and the others give it up in proportion.
        let m = map("1 a 0.0 0\n1 b 0.0 1000\n1 c 1.0 2000\n1 d 2.0 3000\n").unwrap();
        let (m, floor) = m.floored(0.3);
        let got = points(&m, "1");
        assert!(
            got.iter()
                .zip([(0, 0.0), (1000, 0.2), (2000, 1.1), (3000, 2.0)])
                .all(|(&(bp, cm), (b, c))| bp == b && (cm - c).abs() < 1e-12),
            "{got:?}"
        );
        assert_eq!(
            floor.chroms["1"],
            FloorCounts {
                intervals: 3,
                raised: 1
            }
        );
        assert!(floor.skipped.is_empty() && floor.factor == 0.3);
        // Two rounds: raising the first interval pushes the second under the
        // floor (0.3 cM per kb), so it is raised too.
        let m = map("1 a 0.0 0\n1 b 0.0 1000\n1 c 0.32 2000\n1 d 3.0 3000\n").unwrap();
        let (m, floor) = m.floored(0.3);
        let got = points(&m, "1");
        for (&(bp, cm), (want_bp, want_cm)) in
            got.iter()
                .zip([(0, 0.0), (1000, 0.3), (2000, 0.6), (3000, 3.0)])
        {
            assert_eq!(bp, want_bp);
            assert!((cm - want_cm).abs() < 1e-12, "{got:?}");
        }
        assert_eq!(floor.chroms["1"].raised, 2);
        // The cM column never falls, and the last position keeps its cM.
        assert!(got.windows(2).all(|w| w[1].1 >= w[0].1), "{got:?}");
        assert_eq!(got.last().unwrap().1, 3.0);
    }

    #[test]
    fn the_floor_leaves_a_map_that_is_already_above_it() {
        let text = "1 a 0.0 0\n1 b 1.0 1000\n1 c 1.9 2000\n1 d 3.0 3000\n";
        let (m, floor) = map(text).unwrap().floored(0.5);
        assert_eq!(points(&m, "1"), points(&map(text).unwrap(), "1"));
        assert_eq!(floor.chroms["1"].raised, 0);
    }

    #[test]
    fn the_floor_skips_a_chromosome_without_a_span() {
        // One position, and a chromosome whose cM never rises: nothing to
        // scale, so both are left as they are and named.
        let (m, floor) = map("1 a 1.0 1000\n2 a 2.0 1000\n2 b 2.0 9000\n")
            .unwrap()
            .floored(0.5);
        assert_eq!(floor.skipped, ["1", "2"]);
        assert!(floor.chroms.is_empty());
        assert_eq!(points(&m, "2"), [(1000, 2.0), (9000, 2.0)]);
    }

    #[test]
    fn sites_in_raised_intervals_are_counted() {
        // The first of four 1 kb intervals has no crossover.
        let text = "1 a 0.0 0\n1 b 0.0 1000\n1 c 1.0 2000\n1 d 2.0 3000\n1 e 3.0 4000\n";
        let vcf = rows_vcf(&[
            ("1", 500),  // in the flat interval
            ("1", 1000), // at its end: the interval that starts there
            ("1", 2500), // in a normal interval
            ("1", 4000), // at the last position: the interval before it
            ("1", 5000), // beyond the map, at the last interval's rate
        ]);
        let panel = || {
            parse_vcf(vcf.as_bytes(), &VcfFilter::maf(0.0))
                .unwrap()
                .panels
                .remove(0)
        };
        let mut p = panel();
        let placed = map(text).unwrap().place(&mut p).unwrap();
        assert_eq!(placed.raised, 0);
        // With the floor, the site in the raised interval is counted.
        let (m, _) = map(text).unwrap().floored(0.05);
        let mut p = panel();
        let placed = m.place(&mut p).unwrap();
        assert_eq!(placed.raised, 1);
        // Sites before the map's first position take its first interval's
        // rate, so they count with it.
        let early = "1 a 0.0 2000\n1 b 0.0 3000\n1 c 1.0 4000\n1 d 2.0 5000\n";
        let mut q = parse_vcf(
            rows_vcf(&[("1", 500), ("1", 1000)]).as_bytes(),
            &VcfFilter::maf(0.0),
        )
        .unwrap()
        .panels
        .remove(0);
        let (m, _) = map(early).unwrap().floored(0.05);
        let placed = m.place(&mut q).unwrap();
        assert_eq!((placed.extrapolated, placed.raised), (2, 2));
    }

    #[test]
    fn the_report_says_what_the_floor_raised() {
        let placed = |raised| Placement {
            exact: 100,
            raised,
            ..Default::default()
        };
        // Without the floor the map's rates are not judged.
        let mut r = MapReport {
            chroms: vec![("1".into(), placed(0))],
            floor: None,
        };
        assert!(r.warnings().is_empty() && r.hints().is_empty());
        let mut b = crate::runlog::Block::new();
        r.rows(&mut b);
        assert_eq!(b.lines().len(), 1, "{:?}", b.lines());
        // With it, the Input rows say what it raised.
        r.chroms = vec![("1".into(), placed(2))];
        r.floor = Some(FloorReport {
            factor: 0.05,
            chroms: HashMap::from([(
                "1".to_string(),
                FloorCounts {
                    intervals: 40,
                    raised: 3,
                },
            )]),
            skipped: vec!["2".into()],
        });
        assert!(r.warnings().is_empty() && r.hints().is_empty());
        let mut b = crate::runlog::Block::new();
        r.rows(&mut b);
        let lines = b.lines().join("\n");
        assert!(
            lines.contains("raised       3  of 40 intervals, holding 2 sites, to 0.05 of the"),
            "{lines}"
        );
        assert!(
            lines.contains("chromosome's mean rate (--map-floor)"),
            "{lines}"
        );
        let detail = r.detail().unwrap().1.to_string();
        assert!(
            detail.contains("extrapolated\tintervals\traised\tsites_raised"),
            "{detail}"
        );
        // A chromosome the floor could not scale is named, if the run read it.
        r.chroms.push(("2".into(), placed(0)));
        assert!(
            r.warnings()[0].contains("--map-floor left 2 as it is"),
            "{:?}",
            r.warnings()
        );
    }

    #[test]
    fn errors_name_the_file_once() {
        let e = map("1 a 1 1000\n1 b x 2000\n").err().unwrap();
        assert_eq!(
            e.to_string(),
            "test.map, line 2: CM \"x\" or BP \"2000\" is not a number"
        );
        // An error from opening or reading does not carry the name itself.
        let e = GeneticMap::read("no-such.map").err().unwrap();
        assert_eq!(e.kind(), std::io::ErrorKind::NotFound);
        assert_eq!(e.to_string().matches("no-such.map").count(), 1, "{e}");
        let e = GeneticMap::parse(&b"\xff\n"[..], "test.map").err().unwrap();
        assert_eq!(e.kind(), std::io::ErrorKind::InvalidData);
        assert!(e.to_string().starts_with("test.map: "), "{e}");
    }

    #[test]
    fn a_header_is_a_first_line_without_numbers() {
        let m = map("chr id cM bp\n1 a 0.0 1000\n1 b 1.0 2000\n").unwrap();
        assert_eq!(points(&m, "1"), [(1000, 0.0), (2000, 1.0)]);
        // One number of the two: a bad line, not a header.
        for (text, why) in [
            ("1 a 0.0 1e0\n1 b 1.0 2000\n", "CM \"0.0\" or BP \"1e0\""),
            ("1 a x 100\n1 b 1.0 2000\n", "CM \"x\" or BP \"100\""),
        ] {
            let e = map(text).err().expect(text);
            assert_eq!(
                e.to_string(),
                format!("test.map, line 1: {why} is not a number")
            );
        }
    }

    #[test]
    fn bad_maps_are_rejected() {
        for (text, why) in [
            ("1 a 1 2000\n1 b 2 1000\n", "Sort the map"),
            ("1 a 2 1000\n1 b 1 2000\n", "CM falls"),
            ("1 a 1 1000\n1 b 2 1000\n", "another CM"),
            ("1 a 1 1000 x\n", "line 1: 5 columns"),
            ("1\n", "line 1: 1 column instead"),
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
