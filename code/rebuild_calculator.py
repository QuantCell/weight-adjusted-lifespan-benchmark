#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""Rewrite the data block embedded in residual_calculator.html from the workbook.

    python rebuild_calculator.py ../data/benchmark.xlsx

The calculator carries its own copy of the positive-lifespan arms so that it works
offline, plus the SHA-256 of the workbook it was built from. Both go stale the moment
the workbook changes, and validate_repository.py fails until they are refreshed. Only
the object assigned to `const D` is rewritten; the surrounding markup and the SPDX
snippet markers are left untouched.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crbench as cb  # noqa: E402

CALCULATOR = Path(__file__).resolve().parent.parent / "residual_calculator.html"
BLOCK = re.compile(r"const D = (\{.*?\]\});", re.S)


def embed(arm):
    """One arm, in the field order the calculator and the validator both expect."""
    sex = str(arm["gender"]).strip()
    year = arm["Year"]
    return [
        round(-float(arm["weight_change_percent"]), 1),
        round(float(arm["lifespan_change_percent"]), 1),
        {"Male": "M", "Female": "F"}.get(sex, "X"),
        1 if str(arm["ITP"]).strip().lower() == "yes" else 0,
        str(arm["Intervention"]),
        str(arm["dosage"] or ""),
        str(arm["strain"] or ""),
        str(arm["first_author"] or "").strip(),
        int(year) if isinstance(year, (int, float)) else None,
    ]


def calculator_data(workbook):
    wb = cb.load(workbook)
    _, beta_m, beta_f = cb.calibration(wb)
    positive = [a for a in cb.sample(wb)
                if isinstance(a["lifespan_change_percent"], (int, float))
                and a["lifespan_change_percent"] > 0
                and isinstance(a["weight_change_percent"], (int, float))]

    return {
        "sourceSha256": cb.sha256(workbook),
        "betaM": round(beta_m, 4),
        "betaF": round(beta_f, 4),
        "betaX": cb.beta_for("Mixed", beta_m, beta_f),
        "arms": [embed(a) for a in positive],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workbook", type=Path)
    args = ap.parse_args()
    if not args.workbook.is_file():
        ap.error(f"workbook not found: {args.workbook}")
    payload = calculator_data(args.workbook)
    html = CALCULATOR.read_text(encoding="utf-8")
    if not BLOCK.search(html):
        raise SystemExit(f"could not find the data block in {CALCULATOR.name}")
    serialised = json.dumps(payload, separators=(",", ":"), ensure_ascii=False)
    html = BLOCK.sub(lambda _: f"const D = {serialised};", html, count=1)
    CALCULATOR.write_text(html, encoding="utf-8")

    print(f"embedded {len(payload['arms'])} arms in {CALCULATOR.name}")
    print(f"  coefficients   male {payload['betaM']}, female {payload['betaF']}")
    print(f"  workbook sha   {payload['sourceSha256']}")


if __name__ == "__main__":
    main()
