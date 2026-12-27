//! BGZF blocks of a table inflated straight into alleles (`Route::Table`)
//! against the same blocks inflated as text, and against the text itself: the
//! same panels and report, or the same error.
//!
//! The input is a list of steps that write a table and the DEFLATE symbols of
//! its blocks at once: rows and parts of rows, any bytes, matches at any
//! distance, and the end of a block anywhere. A stream of any bytes would
//! hardly ever hold a row; what a bad one does is for the target `inflate`.
#![no_main]
use houki::{
    Populations, Region, Route, Sites, Vcf, VcfFilter, bgzf, parse_bgzf, parse_vcf_many,
};
use libfuzzer_sys::fuzz_target;

/// The most text of a block here. A block of fixed codes also has to fit.
const TEXT: usize = 50_000;

/// A block's text, and its DEFLATE stream: one block of fixed codes.
struct Block {
    text: Vec<u8>,
    out: Vec<u8>,
    bits: usize,
}

impl Block {
    fn new() -> Block {
        let mut b = Block {
            text: Vec::new(),
            out: Vec::new(),
            bits: 0,
        };
        b.put(0b011, 3);
        b
    }

    fn put(&mut self, value: usize, n: usize) {
        for i in 0..n {
            if self.bits % 8 == 0 {
                self.out.push(0);
            }
            *self.out.last_mut().unwrap() |= ((value >> i & 1) as u8) << (self.bits % 8);
            self.bits += 1;
        }
    }

    /// A Huffman code, highest bit first.
    fn code(&mut self, code: usize, n: usize) {
        for i in (0..n).rev() {
            self.put(code >> i, 1);
        }
    }

    fn literal_or_length(&mut self, symbol: usize) {
        match symbol {
            0..=143 => self.code(0x30 + symbol, 8),
            144..=255 => self.code(0x190 + symbol - 144, 9),
            256..=279 => self.code(symbol - 256, 7),
            _ => self.code(0xC0 + symbol - 280, 8),
        }
    }

    fn literals(&mut self, bytes: &[u8]) {
        for &b in bytes {
            if self.text.len() < TEXT {
                self.literal_or_length(b as usize);
                self.text.push(b);
            }
        }
    }

    /// A match, as far as the text allows one.
    fn repeat(&mut self, dist: usize, mut len: usize) {
        if dist == 0 || dist > self.text.len().min(32_768) {
            return;
        }
        len = len.min(TEXT - self.text.len());
        while len >= 3 {
            let n = len.min(258);
            // Base and extra bits of the symbol, from the two highest bits.
            if n == 258 {
                self.literal_or_length(285);
            } else {
                let v = n - 3;
                let extra = if v < 8 { 0 } else { v.ilog2() as usize - 2 };
                self.literal_or_length(257 + 4 * extra + (v >> extra));
                self.put(v, extra);
            }
            let v = dist - 1;
            let extra = if v < 4 { 0 } else { v.ilog2() as usize - 1 };
            self.code(2 * extra + (v >> extra), 5);
            self.put(v, extra);
            for _ in 0..n {
                self.text.push(self.text[self.text.len() - dist]);
            }
            len -= n;
        }
    }

    /// As a BGZF block.
    fn finish(mut self) -> (Vec<u8>, Vec<u8>) {
        self.literal_or_length(256);
        let mut crc = flate2::Crc::new();
        crc.update(&self.text);
        let mut z = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0];
        z.extend((self.out.len() as u16 + 25).to_le_bytes());
        z.extend(&self.out);
        z.extend(crc.sum().to_le_bytes());
        z.extend((self.text.len() as u32).to_le_bytes());
        (z, self.text)
    }
}

/// Everything a parse returns, or its error.
fn key(r: std::io::Result<Vec<Vcf>>) -> String {
    match r {
        Ok(all) => all
            .iter()
            .map(|v| {
                let panels: String = v
                    .panels
                    .iter()
                    .map(|p| {
                        let rows: Vec<&[u64]> = (0..p.nsites()).map(|s| p.row(s)).collect();
                        format!("{} {:?} {:?} {rows:?} {}\n", p.chrom, p.pos, p.n1, p.first_id)
                    })
                    .collect();
                format!("{panels}{} {:?}\n", v.samples_in_file, v.report)
            })
            .collect(),
        Err(e) => format!("{:?} {e}", e.kind()),
    }
}

fn filters(flags: u8) -> Vec<VcfFilter> {
    let mut f = VcfFilter::maf(if flags & 1 != 0 { 0.05 } else { 0.0 });
    f.strict = flags & 2 != 0;
    f.unphased = flags & 4 != 0;
    f.ancestral = flags & 8 != 0;
    if flags & 16 != 0 {
        f.regions = vec![Region {
            chrom: "1".into(),
            start: 100,
            end: 5000,
        }];
        f.flank_bp = Some(1000);
    }
    let mut both = vec![f];
    if flags & 32 != 0 {
        let pop = |pop: &[&str]| Populations {
            pop: pop.iter().map(|s| s.to_string()).collect(),
            ref_pop: Vec::new(),
            named: None,
        };
        both[0].populations = Some(pop(&["s1", "s0"]));
        let mut second = both[0].clone();
        second.populations = Some(pop(&["s0"]));
        second.sites = Sites::Polymorphic;
        both.push(second);
    }
    both
}

fuzz_target!(|data: &[u8]| {
    let [flags, samples, merge, steps @ ..] = data else {
        return;
    };
    let n = [2, 3, 12, 31, 32, 33, 64, 65, 130, 700][*samples as usize % 10];
    let mut blocks = vec![Block::new()];
    let names: String = (0..n).map(|s| format!("\ts{s}")).collect();
    let header = format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT{names}\n");
    blocks[0].literals(header.as_bytes());
    blocks.push(Block::new());

    // Bytes of the row's genotypes written, the length of the last whole row,
    // and the position.
    let (mut q, mut row, mut pos) = (0, 0, 0u32);
    let (mut steps, mut total) = (steps.iter().map(|&b| b as usize), 0);
    let mut start = 0;
    while let (Some(step), true) = (steps.next(), total < 1 << 18) {
        let mut arg = || steps.next().unwrap_or(0);
        let b = blocks.last_mut().unwrap();
        let before = b.text.len();
        match step % 8 {
            // Any byte.
            0 => b.literals(&[arg() as u8]),
            // Any match; its lengths up to a few times the longest.
            1 => {
                let (d, len) = (arg() + 256 * arg(), 3 + 5 * arg());
                b.repeat(1 + d % b.text.len().max(1), len);
            }
            // To the same place of a field, near.
            2 => {
                let (d, len) = (4 * (1 + arg()), 3 + 3 * arg());
                b.repeat(d, len);
            }
            // The fields before the genotypes.
            3 => {
                let (a, k) = (arg(), arg());
                pos += (a % 16) as u32 * 20;
                let chrom = 1 + a / 250;
                let info = &"AA=C;AA=A;X=abcdefghijklmnopqrstuvwxyz"[k % 8..][..k % 30];
                let fields = format!("{chrom}\t{pos}\t.\tA\tC\t.\tPASS\t{info}\tGT\t");
                b.literals(fields.as_bytes());
                q = 0;
            }
            // Genotypes from here on, alleles from a few bits, to the row's
            // end at most.
            4 => {
                let (count, bits) = (4 * arg() + step / 8 % 4, arg());
                let clean = |q: usize| match q % 4 {
                    1 => b'|',
                    3 if q + 1 == 4 * n => b'\n',
                    3 => b'\t',
                    _ => b'0' + (bits >> (q / 2 % 8) & 1) as u8,
                };
                let to = 4 * n;
                let some: Vec<u8> = (q.min(to)..(q + count).min(to)).map(clean).collect();
                b.literals(&some);
                q += some.len();
            }
            // The row before again, or its start.
            5 => {
                let len = [row, arg() * 4, arg() * 64][step / 8 % 3].min(row);
                b.repeat(row, len);
            }
            // As 4, by a match with the genotypes just before.
            6 => {
                let len = (4 * arg()).min((4 * n - 1).saturating_sub(q));
                b.repeat(4 * (1 + step / 8 % 4), len);
                q += len / 258 * 258 + if len % 258 >= 3 { len % 258 } else { 0 };
            }
            // The end of a block; of an empty one, now and then.
            _ => {
                total += b.text.len();
                start = 0;
                row = 0;
                blocks.push(Block::new());
                continue;
            }
        }
        if let Some(i) = b.text[before..].iter().rposition(|&c| c == b'\n') {
            row = before + i + 1 - start;
            start = before + i + 1;
        }
    }

    let (mut z, mut other, mut text) = (Vec::new(), Vec::new(), Vec::new());
    for b in blocks {
        let (block, t) = b.finish();
        z.extend(block);
        other.extend(bgzf(&t));
        text.extend(t);
    }
    let filters = filters(*flags);
    let bytes = [1, 300, 1 << 18][*merge as usize % 3];
    let want = key(parse_vcf_many(&text[..], &filters, 1, bytes));
    for (z, route) in [(&z, Route::Text), (&z, Route::Table), (&other, Route::Table)] {
        let got = key(parse_bgzf(z, &filters, bytes, route));
        assert!(got == want, "{route:?}\n{got}\nfrom text\n{want}");
    }
});
