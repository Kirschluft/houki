//! The command line. Whatever the arguments, checking them and building the
//! run's spec ends in a usage or file error or a spec, never a panic. An
//! argument is an option of houki's own command (its names are read from
//! it), a value from a list of edge cases and real files, or any text.
#![no_main]
use clap::CommandFactory;
use houki::cores::Cores;
use libfuzzer_sys::arbitrary::{self, Arbitrary};
use libfuzzer_sys::fuzz_target;
use std::sync::OnceLock;

#[allow(dead_code)]
#[path = "../../src/main.rs"]
mod cli;

#[derive(Arbitrary, Debug)]
enum Token {
    Opt(u16),
    OptEq(u16, u8),
    Value(u8),
    Text(String),
}

#[derive(Arbitrary, Debug)]
struct Line {
    norm: bool,
    tokens: Vec<Token>,
}

struct Setup {
    options: Vec<String>,
    values: Vec<String>,
    cores: Cores,
}

fn setup() -> &'static Setup {
    static SETUP: OnceLock<Setup> = OnceLock::new();
    SETUP.get_or_init(|| {
        let dir = format!("/dev/shm/houki-fuzz-cli-{}", std::process::id());
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str, text: &str| {
            let path = format!("{dir}/{name}");
            std::fs::write(&path, text).unwrap();
            path
        };
        let mut values: Vec<String> = [
            "0",
            "1",
            "2",
            "-1",
            "0.5",
            "0.05",
            "1.5",
            "100",
            "1e-300",
            "1e308",
            "inf",
            "-inf",
            "nan",
            "-0",
            "65535",
            "4294967295",
            "4294967296",
            "18446744073709551615",
            "18446744073709551616",
            "-9223372036854775808",
            "",
            " ",
            ",",
            "0,0",
            "1,2",
            "100,1",
            "1:2",
            "chr1",
            "chr1:1-2",
            "chr1:2-1",
            "chr1:0-0",
            "{a:b}:1-",
            "x.vcf",
            "x.vcf.gz",
            "out",
            "out.gz",
            "out.out",
            "/",
            "mean",
            "median",
            "sd",
            "mad",
            "bh",
            "bonferroni",
            "right",
            "left",
            "two-sided",
            "plain",
            "detail",
            "norm",
            "--",
            "-",
        ]
        .map(String::from)
        .to_vec();
        values.push(file("pop", "s0\ns1\n"));
        values.push(file("ref", "s2\ns3\n"));
        values.push(file("empty", "# nothing\n\n"));
        values.push(file("map", "chr1 1 0.0 1\n"));
        values.push(format!("{dir}/missing"));
        values.push(dir.clone());
        let mut options = Vec::new();
        let command = cli::Args::command();
        for c in std::iter::once(&command).chain(command.get_subcommands()) {
            for a in c.get_arguments() {
                options.extend(a.get_long().map(|l| format!("--{l}")));
                options.extend(a.get_short().map(|s| format!("-{s}")));
            }
        }
        options.sort();
        options.dedup();
        Setup {
            options,
            values,
            cores: Cores::detect(),
        }
    })
}

fuzz_target!(|line: Line| {
    let s = setup();
    let pick = |list: &Vec<String>, i: usize| list[i % list.len()].clone();
    let mut argv = vec!["houki".to_string()];
    if line.norm {
        argv.push("norm".into());
    }
    for t in line.tokens {
        argv.push(match t {
            Token::Opt(i) => pick(&s.options, i.into()),
            Token::OptEq(i, v) => format!(
                "{}={}",
                pick(&s.options, i.into()),
                pick(&s.values, v.into())
            ),
            Token::Value(v) => pick(&s.values, v.into()),
            Token::Text(t) => t,
        });
    }
    let outcome = cli::dry_start(&argv, &s.cores);
    if std::env::var_os("HOUKI_FUZZ_OUTCOME").is_some() {
        eprintln!("outcome: {outcome}");
    }
});
