#!/usr/bin/env python3
"""Shared machine-state checks for the benchmark scripts.

The workstation is shared, and a benchmark started while something else is
running measures that something else. The bench scripts wait for the machine
to go quiet first, and start every timed run from a flushed disk, so both
checks live here rather than in any one of them.
"""

import os
import sys
import time

# How often to re-read the load average while waiting.
POLL_SECONDS = 15

# Defaults: 8 is low enough to keep a one-thread measurement honest on an
# 88-thread machine, and 600 s is long enough for a previous benchmark of this
# suite to decay -- its own 88-thread cases leave the 1-minute average above 50.
MAX_LOAD = 8.0
WAIT_LOAD = 600


def flush_disk() -> None:
    """Block until everything written so far is on disk.

    A run that writes gigabytes while the output of the run before it is still
    being written to hard drives takes about twice as long, whichever binary
    it is. Every timed run of every bench script starts with this. With
    nothing to write it returns in under a millisecond.
    """
    os.sync()


def add_arguments(ap) -> None:
    """Add the load-check flags to an argparse parser."""
    ap.add_argument("--max-load", type=float, default=MAX_LOAD,
                    help="do not start above this 1-minute load average")
    ap.add_argument("--wait-load", type=int, default=WAIT_LOAD,
                    help="seconds to wait for the load to fall before giving up")
    ap.add_argument("--force", action="store_true",
                    help="measure whatever the load")


def wait_for_quiet(args) -> float:
    """Block until the 1-minute load average is at or below --max-load.

    Waiting rather than refusing, because the 1-minute average lags: a run of
    this suite at 88 threads leaves the load above the threshold for minutes
    afterwards, so two runs in a row would otherwise never both start.
    """
    waited = 0
    while True:
        load = os.getloadavg()[0]
        if load <= args.max_load or args.force:
            return load
        if waited >= args.wait_load:
            sys.exit(
                f"1-minute load average is {load:.2f}, above --max-load "
                f"{args.max_load}, after waiting {waited} s; the machine is "
                "shared -- wait longer (--wait-load) or pass --force"
            )
        if not waited:
            print(
                f"load average {load:.2f} is above {args.max_load}; "
                f"waiting up to {args.wait_load} s for it to settle",
                flush=True,
            )
        time.sleep(POLL_SECONDS)
        waited += POLL_SECONDS
