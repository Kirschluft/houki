//! houki's DEFLATE decoder over arbitrary bytes as a raw stream. It must not
//! panic, and must agree with flate2 on whether the stream is good and fits,
//! and on its text; so must the form of it for any processor.
#![no_main]
use flate2::{Decompress, FlushDecompress, Status};
use houki::inflate::{Inflater, MARGIN};
use libfuzzer_sys::fuzz_target;

/// The most text a BGZF block holds, and the decoder's room past it.
const ROOM: usize = (1 << 16) + MARGIN;

fuzz_target!(|data: &[u8]| {
    let mut out = vec![0; ROOM];
    let got = Inflater::new().inflate(data, &mut out);
    let mut any = vec![0; ROOM];
    assert_eq!(Inflater::portable().inflate(data, &mut any), got);
    assert!(got.is_err() || out[..got.unwrap()] == any[..got.unwrap()]);

    let mut want = vec![0; ROOM];
    let mut z = Decompress::new(false);
    let status = z.decompress(data, &mut want, FlushDecompress::Finish);
    match (got, status) {
        (Ok(n), Ok(Status::StreamEnd)) => {
            assert_eq!(n as u64, z.total_out(), "the texts' lengths differ");
            assert!(out[..n] == want[..n], "the texts differ");
        }
        (Ok(n), status) => panic!("flate2 refuses what gave {n} bytes: {status:?}"),
        (Err(e), Ok(Status::StreamEnd)) => panic!("flate2 takes what gave {e:?}"),
        (Err(_), _) => {}
    }
});
