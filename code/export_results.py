#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""Write every computed table to results/ as CSV, with a provenance manifest.

    python export_results.py ../data/benchmark.xlsx
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crbench as cb  # noqa: E402
import tables  # noqa: E402

BOOTSTRAP_SEED = cb.BOOTSTRAP_SEED
BOOTSTRAP_REPS = cb.BOOTSTRAP_REPS

def export_results(workbook, output_dir) -> None:
    wb = cb.load(workbook)
    output_dir.mkdir(parents=True, exist_ok=True)

    counts = {}
    for stem, builder in sorted(tables.BUILDERS.items()):
        header, rows = builder(wb)
        path = output_dir / f"{stem}.csv"
        with path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        counts[path.name] = len(rows)
        print(f"wrote {path} ({len(rows)} rows)")

    _, beta_m, beta_f = cb.calibration(wb)
    manifest = {
        "source_workbook": workbook.name,
        "source_sha256": cb.sha256(workbook),
        "bootstrap_seed": BOOTSTRAP_SEED,
        "bootstrap_resamples": BOOTSTRAP_REPS,
        "coefficients": {
            "male": round(beta_m, 4),
            "female": round(beta_f, 4),
            "mixed_pooled": cb.beta_for("Mixed", beta_m, beta_f),
        },
        "generated_tables": counts,
    }
    path = output_dir / "analysis_manifest.json"
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {path}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workbook", type=Path)
    ap.add_argument("--output-dir", type=Path,
                    default=Path(__file__).resolve().parent.parent / "results")
    args = ap.parse_args()
    if not args.workbook.is_file():
        ap.error(f"workbook not found: {args.workbook}")
    export_results(args.workbook, args.output_dir)


if __name__ == "__main__":
    main()
