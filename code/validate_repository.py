#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 Paul-Edouard Bouvet

"""Check the deposit and optionally render the manuscript figures in a fresh directory."""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from PIL import Image

import crbench as cb
from export_results import export_results
from rebuild_calculator import BLOCK, calculator_data
from write_manifest import MANIFEST, ROOT, release_files


WORKBOOK = ROOT / "data" / "benchmark.xlsx"
FIGURES = {
    "Figure_1_attribution_routes.png",
    "Figure_2_CR_ratios.png",
    "Figure_3_CR_benchmark.png",
    "Figure_4_weight_loss_and_correlations.png",
    "Figure_5_multi_laboratory_residuals.png",
    "Appendix_S1_PRISMA_flow.png",
}


def verify_manifest():
    entries = {}
    for line in MANIFEST.read_text(encoding="utf-8").splitlines():
        digest, relative_path = line.split("  ", 1)
        path = ROOT / relative_path
        if path in entries:
            raise ValueError(f"Duplicate manifest entry: {relative_path}")
        entries[path] = digest
    expected = set(release_files())
    if entries.keys() != expected:
        raise ValueError("The manifest file list differs from the release directory")
    for path, digest in entries.items():
        if cb.sha256(path) != digest:
            raise ValueError(f"Manifest checksum differs for {path.relative_to(ROOT)}")


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle))


def equal_value(left, right):
    if left == right:
        return True
    try:
        return math.isclose(float(left), float(right), rel_tol=1e-10, abs_tol=1e-12)
    except ValueError:
        return False


def verify_tables(directory):
    export_results(WORKBOOK, directory)
    shipped = ROOT / "results"
    if {p.name for p in directory.glob("*.csv")} != {p.name for p in shipped.glob("*.csv")}:
        raise ValueError("The release source tables differ from the export list")
    for fresh in directory.glob("*.csv"):
        expected, observed = read_csv(fresh), read_csv(shipped / fresh.name)
        if len(expected) != len(observed) or any(
            len(a) != len(b) or any(not equal_value(x, y) for x, y in zip(a, b))
            for a, b in zip(expected, observed)
        ):
            raise ValueError(f"Regenerated source data differ for {fresh.name}")
    provenance = "analysis_manifest.json"
    if json.loads((directory / provenance).read_text(encoding="utf-8")) != json.loads(
        (shipped / provenance).read_text(encoding="utf-8")
    ):
        raise ValueError("The analysis manifest differs from the regenerated manifest")

    sensitivity = read_csv(directory / "extended_data_3_headline_sensitivity.csv")
    fields = sensitivity[0]
    primary = dict(zip(fields, sensitivity[1]))
    restored = dict(zip(fields, sensitivity[-1]))
    for row, expected in ((primary, ("141", "83", "12")), (restored, ("152", "88", "15"))):
        labels = ("weight_lowering_n", "weight_lowering_at_or_below_n",
                  "interventions_exceeding_five_points_n")
        if tuple(row[key] for key in labels) != expected:
            raise ValueError("The headline sensitivity counts differ from the manuscript")


def verify_figures(directory):
    if {p.name for p in directory.iterdir() if p.is_file()} != FIGURES:
        raise ValueError(f"Figure file set differs in {directory}")
    for name in sorted(FIGURES):
        with Image.open(directory / name) as figure:
            if figure.format != "PNG" or min(figure.size) < 1:
                raise ValueError(f"Invalid figure: {name}")
            figure.verify()


def verify_inputs():
    workbook = cb.load(WORKBOOK)
    methods = ROOT / "methods"
    flow = [[str(value) if value is not None else "" for value in row]
            for row in workbook["PRISMA flow"].values]
    if flow != read_csv(methods / "prisma_flow.csv"):
        raise ValueError("The deposited PRISMA flow differs from the workbook")
    ledger = read_csv(methods / "prisma_screening_ledger.csv")
    if len(ledger) - 1 != 2488:
        raise ValueError("Final screening ledger count differs from the PRISMA records")
    html = (ROOT / "residual_calculator.html").read_text(encoding="utf-8")
    embedded = BLOCK.search(html)
    if not embedded or json.loads(embedded[1]) != calculator_data(WORKBOOK):
        raise ValueError("Calculator data differ from the workbook")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--render", action="store_true", help="render the final figures to a temporary directory")
    args = parser.parse_args()
    verify_manifest()
    verify_inputs()
    verify_figures(ROOT / "figures")
    with TemporaryDirectory() as scratch:
        location = Path(scratch)
        verify_tables(location / "results")
        if args.render:
            figures = location / "figures"
            subprocess.run(
                [sys.executable, "-B", str(ROOT / "code" / "reproduce_manuscript_figures.py"),
                 str(WORKBOOK), "--output-dir", str(figures), "--dpi", "600"],
                check=True,
            )
            verify_figures(figures)
    print("Repository validation passed.")


if __name__ == "__main__":
    main()
