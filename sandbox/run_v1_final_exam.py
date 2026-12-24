"""Single-shot Damask v1.0 final exam wrapper (DO NOT RUN before overseer approval).

Run once after Opus checks frozen code and this script:
    PYTHONPATH=src .venv/bin/python sandbox/run_v1_final_exam.py --confirm-single-shot
"""

from __future__ import annotations

import argparse
import sys

from v1_exam_suite import main as suite_main


def main() -> int:
    p = argparse.ArgumentParser(description="Single-shot Damask v1.0 final exam wrapper.")
    p.add_argument("--confirm-single-shot", action="store_true", required=False)
    args = p.parse_args()
    if not args.confirm_single_shot:
        print(
            "STOP: final exam is single-shot (n_rep=2000, seed_base=9000000) and requires "
            "overseer approval. Pass --confirm-single-shot to execute.",
            file=sys.stderr,
        )
        return 2
    return suite_main([
        "--mode", "final",
        "--n-rep", "2000",
        "--seed-base", "9000000",
        "--i-am-ready-for-single-final-exam",
    ])


if __name__ == "__main__":
    raise SystemExit(main())
