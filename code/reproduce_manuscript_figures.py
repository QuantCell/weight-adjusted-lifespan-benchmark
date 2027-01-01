#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""Reproduce the five manuscript figures and Appendix S1 flow diagram as PNG files.

    python code/reproduce_manuscript_figures.py data/benchmark.xlsx --output-dir figures --dpi 600

Add --no-shade to drop the region shading on Figure 3. Editorial selections live
in ../config.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from matplotlib.lines import Line2D
from matplotlib.patheffects import withStroke
from matplotlib.patches import Ellipse, FancyBboxPatch, Patch, Polygon, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crbench as cb  # noqa: E402
import mice  # noqa: E402
import tables  # noqa: E402

# One typeface for every figure; the fallbacks cover systems without Arial.
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]

# --------------------------------------------------------------------- constants
BLUE, ORANGE, PURPLE = "#1f77b4", "#ff7f0e", "#7b4ea3"
GOOD, POOR = "#2ca02c", "#c0392b"       # above / at or below the reference
OBSERVED = "#9a9a9a"                    # neutral, so colour is left to the residual
ENVELOPE = "#87aecd"
INK, GREY = "#1a1a1a", "#555555"       # schematic rule and secondary text
MINUS = "\u2212"
# Figure 1 colours the route through lower intake blue, with a pale fill for its boxes, and the
# direct attribution orange.
ROUTE1, ROUTE1_FILL = "#3f709b", "#e6eff7"
ROUTE2 = "#c75d0a"
# what can lower intake when a compound is given in food or water, as the Introduction lists it
INTAKE_CAUSES = ("Poor palatability", "Appetite suppression", "Impaired absorption",
                 "Other formulation effects")

COLOURS = {"Male": BLUE, "Female": ORANGE, "Mixed": PURPLE}
MARKERS = {"Male": "o", "Female": "s", "Mixed": "D"}
SEX_LABEL = {"Male": "Male", "Female": "Female", "Mixed": "Mixed/pooled"}


N_REPS, SEED = cb.BOOTSTRAP_REPS, cb.BOOTSTRAP_SEED

# The calibration labels are derived from the Baseline sheet (first author, year, sex). The
# map below covers only labels the sheet cannot produce, such as a name carrying accents.
# Named for what it labels, not for a figure number that renumbering would leave stale.
CALIBRATION_LABEL_OVERRIDES = {
    (35511946, "Male"): "Acosta-Rodríguez 2022 (M)",
    (25313149, "Male"): "López-Domínguez 2015 (M)",
}


def calibration_labels(wb):
    """(pubmed_id, sex) -> 'Author Year (M|F)', read off the Baseline sheet."""
    idx, rows = cb._records(wb[cb.BASELINE_SHEET])
    out = {}
    for r in rows:
        rec = {k: r[i] for k, i in idx.items()}
        pmid, year = rec.get("pubmed_id"), rec.get("Year")
        author = str(rec.get("First author") or "").strip()
        sex = str(rec.get("gender") or "").strip().title()
        if not isinstance(pmid, (int, float)) or sex not in ("Male", "Female") or not author:
            continue
        key = (int(pmid), sex)
        yr = "" if year in (None, "") else " %s" % str(year).strip()
        out[key] = CALIBRATION_LABEL_OVERRIDES.get(key, "%s%s (%s)" % (author, yr, sex[0]))
    return out

# Figure numbering lives here; change these stems if the manuscript renumbers.
FIGURE_STEMS = {
    "interpretation": "Figure_1_attribution_routes",
    "calibration": "Figure_2_CR_ratios",
    "benchmark": "Figure_3_CR_benchmark",
    "weight_loss": "Figure_4_weight_loss_and_correlations",
    "multi_laboratory": "Figure_5_multi_laboratory_residuals",
    "prisma": "Appendix_S1_PRISMA_flow",
}

CONFIG = Path(__file__).resolve().parent.parent / "config"


def read_config(name: str, column: str = "intervention") -> list:
    path = CONFIG / name
    if not path.exists():
        raise SystemExit(f"missing configuration file: {path}")
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return [r[column] for r in rows] if column else rows


# ------------------------------------------------------------------------- output
def save_outputs(fig, stem: Path, dpi: int) -> list[Path]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    png = stem.with_suffix(".png")
    fig.savefig(png, dpi=dpi, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    return [png]



# Student's t quantile, for the optional regression band.
def _betacf(a, b, x, itmax=300, eps=3e-16):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < 1e-300: d = 1e-300
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300: d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300: c = 1e-300
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300: d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300: c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _betainc(a, b, x):
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbeta + a * math.log(x) + b * math.log1p(-x)) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbeta + b * math.log1p(-x) + a * math.log(x)) * _betacf(b, a, 1.0 - x) / b


def t_ppf(q, df):
    def cdf(t):
        p = 0.5 * _betainc(0.5 * df, 0.5, df / (df + t * t))
        return 1.0 - p if t > 0 else p
    lo, hi = -300.0, 300.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if cdf(mid) < q: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- data
def read_calibration(wb):
    """Publication-level ratios, plotting order and the two coefficients.

    Delegates to crbench, which recomputes the ratios from the Baseline sheet. Reading
    column N directly fails on a workbook written by these scripts, because openpyxl
    writes formulas without cached values and every formula cell then reads as None.
    """
    units, beta_m, beta_f = cb.calibration(wb)
    ratios, order = {}, []
    for unit in units:
        key = (int(unit["pmid"]), unit["sex"])
        ratios[key] = float(unit["ratio"])
        order.append(key)
    return ratios, order, beta_m, beta_f


def read_sample(wb):
    ws = wb["Sample"]
    rows = list(ws.iter_rows(values_only=True))
    idx = {c: i for i, c in enumerate(rows[0]) if c}
    out = []
    for r in rows[1:]:
        if r[idx["Intervention"]] is None:
            continue
        out.append({k: r[i] for k, i in idx.items()})
    return out


def read_ranking(wb, beta_m, beta_f):
    """Intervention-level mean lifespan change and mean residual.

    Recomputed from the Sample sheet by grouping arms on '_group', which is a literal
    column. The Intervention Ranking sheet holds the same quantities as formulas, so
    reading it fails on a workbook written by these scripts. Cached values are checked
    against the recomputed ones where they are present.
    """
    groups = {}
    for arm in cb.sample(wb):
        if not (isinstance(arm["lifespan_change_percent"], (int, float))
                and isinstance(arm["weight_change_percent"], (int, float))):
            continue
        groups.setdefault(str(arm["_group"]), []).append(arm)
    table = {
        name: {"observed": float(np.mean([a["lifespan_change_percent"] for a in g])),
               "residual": float(np.mean([cb.residual(a, beta_m, beta_f) for a in g]))}
        for name, g in groups.items()
    }

    ws = wb["Intervention Ranking"]
    rows = list(ws.iter_rows(values_only=True))
    head = next((i for i, r in enumerate(rows) if r and r[0] == "Rank"), None)
    if head is None:
        return table
    idx = {c: i for i, c in enumerate(rows[head]) if c}
    for r in rows[head + 1:]:
        if not isinstance(r[0], (int, float)):
            continue
        name = str(r[idx["Intervention"]])
        cached = (r[idx["Avg lifespan %"]], r[idx["Residual (avg)"]])
        if name not in table or not all(isinstance(v, (int, float)) for v in cached):
            continue
        for value, key, label in ((cached[0], "observed", "mean lifespan change"),
                                  (cached[1], "residual", "mean residual")):
            if abs(float(value) - table[name][key]) > 5e-7:
                raise SystemExit(
                    f"Intervention Ranking gives {label} {float(value):.6f} for {name!r}, "
                    f"but the Sample sheet gives {table[name][key]:.6f}."
                )
    return table


def eligible_arms(sample, positive_only=False):
    """Net weight loss; with positive_only, a positive lifespan change as well."""
    arms = []
    for r in sample:
        lifespan, weight = r["lifespan_change_percent"], r["weight_change_percent"]
        if not isinstance(lifespan, (int, float)) or not isinstance(weight, (int, float)):
            continue
        if weight >= 0 or (positive_only and lifespan <= 0):
            continue
        sex = str(r["gender"]).strip()
        arms.append({
            "group": str(r["_group"]),
            "sex": "Mixed" if sex in ("Mixed", "Pooled") else sex,
            "itp": str(r["ITP"]).strip().lower() == "yes",
            "weight_loss": -float(weight),
            "lifespan_gain": float(lifespan),
            "dosage": str(r["dosage"] or ""),
        })
    return arms


def bootstrap_bounds(ratios, order, reps=N_REPS, seed=SEED):
    male = np.array([ratios[k] for k in order if k[1] == "Male"])
    female = np.array([ratios[k] for k in order if k[1] == "Female"])
    rng = np.random.default_rng(seed)
    mb = np.median(rng.choice(male, size=(reps, male.size), replace=True), axis=1)
    fb = np.median(rng.choice(female, size=(reps, female.size), replace=True), axis=1)
    mlo, mhi = np.quantile(mb, [0.025, 0.975])
    flo, fhi = np.quantile(fb, [0.025, 0.975])
    return min(mlo, flo), max(mhi, fhi)


def find_annotated_arm(arms, spec):
    sex = {"Male": "Male", "Female": "Female"}.get(spec["sex"], "Mixed")
    dose = re.compile(rf"(^|\D){re.escape(spec['dosage_pattern'])}")
    hits = [a for a in arms
            if a["sex"] == sex
            and a["group"].strip().lower() == spec["intervention"].strip().lower()
            and dose.search(a["dosage"].lower())]
    return max(hits, key=lambda a: a["lifespan_gain"]) if hits else None


# ------------------------------------------- Figure 1: what the benchmark is for
def worked_example():
    """The two illustrative drug arms of Figure 1, from ../config."""
    out = []
    for r in read_config("figure_1_worked_example.csv", column=None):
        out.append({"label": r["label"], "sex": r["sex"],
                    "weight_change": float(r["weight_change"]),
                    "lifespan_gain": float(r["lifespan_gain"])})
    if len({c["sex"] for c in out}) != 1:
        raise SystemExit("the worked example mixes sexes, so one coefficient cannot "
                         "label both rows")
    return out


def signed(value):
    """A signed percentage with a typographic minus, as the manuscript sets it."""
    return ("+%g%%" % value) if value >= 0 else ("%s%g%%" % (MINUS, abs(value)))


def figure_interpretation(cases, beta, stem, dpi):
    """Three arms with the same lifespan extension, read through intake and body weight.

    Drugs A and B are the pair read from ../config; CR alone sits at the weight deficit at which
    the benchmark predicts the same gain. Each split into a CR reference and a residual is
    computed here from the deposited coefficient, never written into the drawing.
    """
    for c in cases:
        c["component"] = beta * abs(c["weight_change"])
        c["residual"] = c["lifespan_gain"] - c["component"]
    a, b = cases
    # The same gain reached by CR alone: the weight deficit at which the benchmark predicts it,
    # so the whole gain is the reference and the residual is zero by construction.
    cr = {"label": "CR alone", "weight_change": -round(a["lifespan_gain"] / beta, 1),
          "lifespan_gain": a["lifespan_gain"], "component": a["lifespan_gain"],
          "residual": 0.0}

    def drug_row(arm):
        # one row per arm: its title, what the direct arrow says, what lowers its intake, its
        # intake (None if unchanged) and its drawing
        if arm["weight_change"] == 0:
            return (arm, "%s leaves intake and body weight unchanged" % arm["label"],
                    "Possible direct drug effect", (), None, "eating")
        return (arm, "%s lowers intake and body weight" % arm["label"],
                "Direct attribution alone ignores the route below", INTAKE_CAUSES,
                "Lower intake\nor absorption", "off_food")

    rows = [drug_row(a), drug_row(b),
            (cr, "Caloric restriction (CR) alone reaches the same gain", None,
             ("Restricted ration",), "Lower intake", "restricted")]

    # Layout in inches, measured down from the top of the figure.
    W = 7.2
    INTERVENTION, CAUSES, INTAKE, WEIGHT, GAIN = ((0.16, 1.58), (1.84, 3.32), (3.60, 4.56),
                                                  (4.76, 5.42), (5.66, 7.04))
    TITLE, BODY, HEAD = 9.8, 8.4, 8.2
    box_h, cause_h, cause_gap, pad = 0.44, 0.29, 0.07, 0.12
    scene_w, scene_h = mice.SIZE
    # each row: its top, the lane the direct arrow takes (if any), then the block the CR-like
    # route runs through, centred on its lane
    tops, y = [], 0.34
    for arm, title, direct, causes, intake, scene in rows:
        head = 0.44 if direct else 0.0
        block = max(len(causes) * cause_h + (len(causes) - 1) * cause_gap, box_h,
                    scene_h + 0.32 - head)
        tops.append((y, head, block))
        y += 0.42 + head + block + pad + 0.10
    H = y - 0.06

    with plt.rc_context({"font.family": "sans-serif", "font.size": BODY}):
        fig = plt.figure(figsize=(W, H))
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set_xlim(0, W)
        ax.set_ylim(0, H)
        ax.axis("off")

        def at(t):
            return H - t

        def rounded(x0, x1, yc, h, fill, edge, lw=0.9, ls="-", r=0.06, z=2):
            ax.add_patch(FancyBboxPatch((x0, at(yc) - h / 2), x1 - x0, h,
                                        boxstyle="round,pad=0,rounding_size=%g" % r,
                                        facecolor=fill, edgecolor=edge, lw=lw, ls=ls,
                                        zorder=z))

        def text(x, yc, s, **kw):
            ax.text(x, at(yc), s, ha=kw.pop("ha", "center"), va=kw.pop("va", "center"),
                    fontsize=kw.pop("size", BODY), color=kw.pop("colour", INK), zorder=6, **kw)

        def arrow(x0, x1, yc, colour, ls="-"):
            # a level arrow: the shaft in its own style, then a solid head ending at x1
            tip = 0.075
            ax.plot([x0, x1 - tip], [at(yc)] * 2, color=colour, lw=1.3, ls=ls, zorder=4,
                    solid_capstyle="butt", dash_capstyle="butt")
            ax.add_patch(Polygon([(x1, at(yc)), (x1 - tip, at(yc) + 0.036),
                                  (x1 - tip, at(yc) - 0.036)], closed=True, facecolor=colour,
                                 edgecolor="none", zorder=4))

        def bend(x0, y0, x1, y1, colour):
            # a smooth S from (x0, y0) to (x1, y1), level at both ends
            t = np.linspace(0, 1, 40)
            ax.plot(x0 + (x1 - x0) * t, at(y0 + (y1 - y0) * (3 * t ** 2 - 2 * t ** 3)),
                    color=colour, lw=1.3, solid_capstyle="round", zorder=4)

        for name, span in (("Intervention", INTERVENTION), ("Energy intake", INTAKE),
                           ("Body weight", WEIGHT), ("Median lifespan", GAIN)):
            text(sum(span) / 2, 0.18, name, size=HEAD, weight="bold", colour=GREY)

        for letter, (row, (top, head, block)) in zip("abc", zip(rows, tops)):
            arm, title, direct, causes, intake, scene = row
            card = 0.42 + head + block + pad
            rounded(0.04, W - 0.04, top + card / 2, card, "#f4f3f0", "none", r=0.12, z=1)
            text(0.16, top + 0.21, letter, ha="left", size=11.5, weight="bold")
            text(0.40, top + 0.21, title, ha="left", size=TITLE, weight="bold")
            text(GAIN[1], top + 0.21, "+%g%% lifespan" % arm["lifespan_gain"], ha="right",
                 size=TITLE, weight="bold")

            first = top + 0.42
            direct_y = first + 0.28
            lane = first + head + block / 2
            frame_h = head + block
            middle = first + frame_h / 2

            # the arm itself: its mouse, framed, with its name beneath
            rounded(INTERVENTION[0], INTERVENTION[1], middle, frame_h, "white", "#8a8f96",
                    r=0.08)
            mice.draw(ax, scene, sum(INTERVENTION) / 2 - scene_w / 2,
                      at(middle - 0.11 + scene_h / 2))
            text(sum(INTERVENTION) / 2, middle - 0.11 + scene_h / 2 + 0.12, arm["label"],
                 size=TITLE - 0.4, weight="bold")

            # the outcome: one bar for the whole gain, split into the reference and the residual
            rounded(GAIN[0], GAIN[1], middle, frame_h, "white", "#8a8f96", r=0.08)
            left, right = GAIN[0] + 0.11, GAIN[1] - 0.11
            split = left + (right - left) * arm["component"] / arm["lifespan_gain"]
            for x0, x1, colour in ((left, split, ROUTE1), (split, right, ROUTE2)):
                if x1 > x0:
                    ax.add_patch(Rectangle((x0, at(lane) - 0.085), x1 - x0, 0.17,
                                           facecolor=colour, edgecolor="none", zorder=3))
            for dy, name, value, colour in (
                    (-0.20, "CR reference", "%.1f" % arm["component"], ROUTE1),
                    (0.20, "Residual", ("+%.1f" if arm["residual"] > 0 else "%.1f")
                     % arm["residual"], ROUTE2)):
                shown = colour if float(value) else GREY
                text(left, lane + dy, name, ha="left", colour=shown)
                text(right, lane + dy, value, ha="right", weight="bold", colour=shown)

            # the direct attribution
            if direct:
                shift = arm["weight_change"] != 0
                arrow(INTERVENTION[1], GAIN[0], direct_y, ROUTE2,
                      (0, (4, 2.4)) if shift else "-")
                text((INTERVENTION[1] + GAIN[0]) / 2, direct_y - 0.17, direct, colour=ROUTE2)
                if shift:
                    doubt = sum(WEIGHT) / 2
                    ax.add_patch(Ellipse((doubt, at(direct_y)), 0.22, 0.22, facecolor="#f4f3f0",
                                         edgecolor=ROUTE2, lw=1.1, zorder=5))
                    text(doubt, direct_y, "?", weight="bold", colour=ROUTE2)

            if intake is None:
                # no CR-like route: intake and weight unchanged, nothing for the benchmark
                quiet = "#8a8f96"
                for x0, x1 in ((INTERVENTION[1], INTAKE[0]), (INTAKE[1], WEIGHT[0]),
                               (WEIGHT[1], GAIN[0])):
                    ax.plot([x0, x1], [at(lane)] * 2, color=quiet, lw=1.1, ls=(0, (1, 2)),
                            zorder=1.5)
                for span, words in ((INTAKE, "Unchanged"), (WEIGHT, "0%")):
                    rounded(span[0], span[1], lane, box_h, "white", quiet, lw=1.0,
                            ls=(0, (3, 2)))
                    text(sum(span) / 2, lane, words, colour=GREY)
                continue

            # the CR-like route: what lowers intake, the intake, the body weight
            stack = len(causes) * cause_h + (len(causes) - 1) * cause_gap
            meet = INTAKE[0] - 0.13
            for i, cause in enumerate(causes):
                cy = lane - stack / 2 + cause_h / 2 + i * (cause_h + cause_gap)
                rounded(CAUSES[0], CAUSES[1], cy, cause_h, "white", ROUTE1, r=0.06)
                text(sum(CAUSES) / 2, cy, cause)
                bend(INTERVENTION[1], lane, CAUSES[0] - 0.09, cy, ROUTE1)
                arrow(CAUSES[0] - 0.09, CAUSES[0], cy, ROUTE1)
                bend(CAUSES[1], cy, meet, lane, ROUTE1)
            arrow(meet, INTAKE[0], lane, ROUTE1)
            rounded(INTAKE[0], INTAKE[1], lane, box_h, ROUTE1_FILL, ROUTE1)
            text(sum(INTAKE) / 2, lane, intake, linespacing=1.2)
            arrow(INTAKE[1], WEIGHT[0], lane, ROUTE1)
            rounded(WEIGHT[0], WEIGHT[1], lane, box_h, ROUTE1_FILL, ROUTE1)
            text(sum(WEIGHT) / 2, lane, signed(arm["weight_change"]), size=BODY + 0.4,
                 weight="bold")
            arrow(WEIGHT[1], GAIN[0], lane, ROUTE1)

        print("  interpretation: %s %s weight -> %.1f CR reference + %.1f residual; "
              "%s %s -> %.1f + %.1f; %s %s"
              % (a["label"], signed(a["weight_change"]), a["component"], a["residual"],
                 b["label"], signed(b["weight_change"]), b["component"], b["residual"],
                 cr["label"], signed(cr["weight_change"])))
        return save_outputs(fig, stem, dpi)


# ------------------------------------------------------- Figure 2: calibration

def prisma_counts(wb):
    """Read the flow counts from the workbook's own PRISMA sheet, keyed on the row label."""
    ws = wb["PRISMA flow"]
    out = {}
    for row in ws.iter_rows(values_only=True):
        if row and isinstance(row[0], str) and len(row) > 1 and isinstance(row[1], (int, float)):
            out[row[0].strip()] = int(row[1])
    return out



def prisma_flow_block(wb, heading):
    """Read the consecutive count rows after a named block heading."""
    counts = {}
    in_block = False
    for label, count, *_ in wb["PRISMA flow"].iter_rows(values_only=True):
        if not in_block:
            in_block = isinstance(label, str) and label.strip() == heading
            continue
        if not isinstance(label, str) or not isinstance(count, (int, float)):
            break
        counts[label.strip()] = int(count)
    return counts


def prisma_exclusion_reasons(wb, top=6):
    """Publication-level full-text exclusion reasons.

    The counts come from the flow sheet, which spells each reason once. The register is read only
    to check that it itemises the same number of publications the flow counts: when the two were
    tallied separately they agreed on the total of 74 while disagreeing on six labels, because the
    register records the reason as written on the arm and the flow sheet records it canonicalised.
    One source for the numbers, the other for the cross-check.
    """
    ws = wb["Excluded Studies"]
    hdr = [c.value for c in ws[2]]
    ix = {v: i for i, v in enumerate(hdr) if v}
    seen, tally = set(), {}
    for r in ws.iter_rows(min_row=3, values_only=True):
        if not any(r) or str(r[ix["prisma_flow_box"]]).strip() != "Reports excluded, with reasons":
            continue
        # A publication is identified by its PubMed ID where it has one and by the identifier the
        # register records otherwise. Keying on the PubMed ID alone counts every publication without
        # one as a single publication, because they all read as the same empty value.
        pm = str(r[ix["pubmed_id"]] or "").strip() or str(r[ix["original_identifier"]] or "").strip()
        if not pm:
            raise SystemExit("a row in the 'Reports excluded, with reasons' box carries neither a "
                             "PubMed ID nor an original_identifier, so it cannot be counted as a "
                             "publication")
        if pm in seen:
            continue
        seen.add(pm)
        k = str(r[ix["exclusion_category"]]).strip()
        tally[k] = tally.get(k, 0) + 1
    counts = prisma_flow_block(wb, "Full-text exclusion reasons")
    if not counts:
        raise SystemExit("the PRISMA flow sheet carries no full-text exclusion reason breakdown")
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    head = ranked[:top]
    rest = sum(v for _, v in ranked[top:])
    if sum(counts.values()) != len(seen):
        raise SystemExit("the flow sheet breaks %d full-text exclusions down by reason while the "
                         "register itemises %d publications"
                         % (sum(counts.values()), len(seen)))
    return head, rest, len(seen)


def figure_prisma_flow(wb, stem, dpi):
    """PRISMA 2020 flow, drawn from the workbook counts.

    Single column, with the four identification streams itemised inside the first box rather than
    given columns of their own, because every stream feeds one deduplicated set that was screened
    against one set of criteria. Where the sought reports entered is itemised in the retrieval box,
    so the reports sought reconcile with the number the screen forwarded.

    Records removed by the keyword triage and the publication-type filter are shown in their own box
    rather than folded into the title-and-abstract exclusions, because no reviewer read them.
    """
    c = prisma_counts(wb)
    g = lambda k, d=0: c.get(k, d)
    db = g("Records identified from PubMed")
    epmc = g("Records identified from Europe PMC")
    openalex = g("Records identified from OpenAlex")
    cites = g("Records identified by citation searching")
    identified = g("Total records identified")
    duplicates = g("Duplicate records removed")
    unique = g("Records after duplicates removed")
    automated = g("Records marked ineligible by automation tools")
    screened = g("Records screened")
    excluded = g("Records excluded at title / abstract")
    sought = g("Reports sought for retrieval")
    notret = g("Reports not retrieved")
    assessed = g("Reports assessed for eligibility")
    exc_ft = g("Reports excluded, with reasons")
    included = g("Studies included in the benchmark")
    arms = g("Experiments included (publication × sex × dose)",
             g("Arms (publication x sex x dose) included"))
    chased = g("Identified by citation checking: reports sought")
    # The ledger separates reports forwarded from those sought after abstract exclusion.
    forwarded = g("...forwarded by the screen")
    reconsidered = g("...sought after abstract exclusion")
    if forwarded + reconsidered + chased != sought:
        raise SystemExit("the reports sought (%d) do not split into forwarded (%d), sought after "
                         "abstract exclusion (%d) and citation checking (%d)"
                         % (sought, forwarded, reconsidered, chased))

    head, rest, n_reports = prisma_exclusion_reasons(wb)
    if n_reports != exc_ft:
        raise SystemExit("PRISMA flow says %d reports were excluded with reasons but the register "
                         "carries %d; the two have drifted apart" % (exc_ft, n_reports))
    if db + epmc + openalex + cites != identified:
        raise SystemExit("the four identification streams (%d + %d + %d + %d) do not sum to the "
                         "records identified (%d)" % (db, epmc, openalex, cites, identified))
    if identified - duplicates != unique:
        raise SystemExit("records identified less duplicates removed (%d - %d) does not equal the "
                         "records after deduplication (%d)" % (identified, duplicates, unique))
    direct = g("Reports entering at the retrieval stage without title / abstract screening")
    if automated + screened + direct != unique:
        raise SystemExit("records marked ineligible by automation, records screened and reports "
                         "entering at retrieval (%d + %d + %d) do not equal the records after "
                         "deduplication (%d)" % (automated, screened, direct, unique))

    fig, ax = plt.subplots(figsize=(7.4, 9.9))
    ax.set_xlim(0, 10)
    ax.set_ylim(0.9, 15.4)
    ax.axis("off")

    def box(x, y, w, h, lines, size=7.4):
        ax.add_patch(Rectangle((x, y), w, h, fill=False, lw=0.8, ec="black"))
        ax.text(x + 0.18, y + h - 0.2, "\n".join(lines), ha="left", va="top",
                fontsize=size, linespacing=1.4)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", lw=0.8, color="black"))

    def band(y, label):
        ax.text(0.12, y, label, rotation=90, ha="center", va="center",
                fontsize=7.6, weight="bold")

    band(12.9, "Identification")
    band(7.55, "Screening")
    band(2.45, "Included")

    box(0.9, 13.0, 4.2, 1.9, ["Records identified (n = %s)" % f"{identified:,}",
                              "    PubMed query  %s" % f"{db:,}",
                              "    Europe PMC  %s" % f"{epmc:,}",
                              "    OpenAlex  %s" % f"{openalex:,}",
                              "    citation searching  %d" % cites])
    box(5.6, 13.4, 3.8, 1.0, ["Duplicate records removed",
                              "(n = %s)" % f"{duplicates:,}"])
    arrow(5.1, 13.9, 5.6, 13.9)
    arrow(3.0, 13.0, 3.0, 12.4)

    box(0.9, 11.3, 4.2, 1.1, ["Records after duplicates",
                              "removed (n = %s)" % f"{unique:,}"])
    box(5.6, 11.3, 3.8, 1.1, ["Records marked ineligible by",
                              "automation tools (n = %s)" % f"{automated:,}"])
    arrow(5.1, 11.85, 5.6, 11.85)
    arrow(3.0, 11.3, 3.0, 10.7)

    box(0.9, 9.6, 4.2, 1.1, ["Records screened", "(n = %s)" % f"{screened:,}"])
    box(5.6, 9.6, 3.8, 1.1, ["Records excluded at title",
                             "or abstract (n = %s)" % f"{excluded:,}"])
    arrow(5.1, 10.15, 5.6, 10.15)
    arrow(3.0, 9.6, 3.0, 8.1)

    box(0.9, 6.6, 4.2, 1.5, ["Reports sought for retrieval (n = %d)" % sought,
                             "    forwarded by the screen  %d" % forwarded,
                             "    sought after abstract exclusion  %d" % reconsidered,
                             "    citation checking  %d" % chased])
    box(5.6, 6.85, 3.8, 1.0, ["Reports not retrieved", "(n = %d)" % notret])
    arrow(5.1, 7.35, 5.6, 7.35)
    arrow(3.0, 6.6, 3.0, 6.0)

    box(0.9, 5.0, 4.2, 1.0, ["Reports assessed for", "eligibility (n = %d)" % assessed])
    lines = ["Reports excluded (n = %d):" % exc_ft]
    def short(k, n=32):
        # trim on a word boundary; a label cut mid-word reads as a rendering fault
        return k if len(k) <= n else k[:n].rsplit(" ", 1)[0]
    lines += ["    %s  %d" % (short(k), v) for k, v in head]
    if rest:
        lines.append("    other recorded reasons  %d" % rest)
    box(5.6, 3.4, 3.8, 2.6, lines, size=7.0)
    arrow(5.1, 5.5, 5.6, 5.5)
    arrow(3.0, 5.0, 3.0, 3.0)

    box(0.9, 2.0, 4.2, 1.0, ["Studies included (n = %d)" % included,
                             "Experiments included (n = %d)" % arms])

    ax.text(0.9, 1.75,
            "Counts are read from the PRISMA flow sheet of the deposited workbook.\n"
            "Reports reached by citation checking were not title-and-abstract screened.\n"
            "The protocol was not prospectively registered.",
            fontsize=6.8, va="top", color="#333333", linespacing=1.5)
    print("  PRISMA flow: %s identified, %s duplicates, %s unique, %s by automation, %s screened, "
          "%d sought (%d forwarded + %d after abstract exclusion + %d chased), %d not retrieved, %d assessed, "
          "%d included"
          % (f"{identified:,}", f"{duplicates:,}", f"{unique:,}", f"{automated:,}",
             f"{screened:,}", sought, forwarded, reconsidered, chased, notret, assessed, included))
    return save_outputs(fig, stem, dpi)


def figure_calibration(ratios, order, beta_m, beta_f, stem, dpi, label_map):
    missing = [k for k in order if k not in label_map]
    if missing:
        raise ValueError(f"no display label for {missing}")
    # Display order only: males then females, each from the lowest ratio to the highest.
    order = sorted(order, key=lambda k: (k[1] != "Male", ratios[k]))
    labels = [label_map[k] for k in order]
    values = np.array([ratios[k] for k in order])
    sexes = np.array([k[1] for k in order])
    y = np.arange(len(order))

    with plt.rc_context({"font.family": "sans-serif", "font.size": 8,
                         "axes.labelsize": 9, "xtick.labelsize": 8,
                         "ytick.labelsize": 7, "legend.fontsize": 7}):
        fig, ax = plt.subplots(figsize=(6.5, 4.27))
        male = sexes == "Male"
        pts_m = ax.scatter(values[male], y[male], s=28, marker="o", color=BLUE,
                           edgecolors="none", label="Male", zorder=3)
        pts_f = ax.scatter(values[~male], y[~male], s=28, marker="s", color=ORANGE,
                           edgecolors="none", label="Female", zorder=3)
        line_m = ax.axvline(beta_m, color=BLUE, linestyle="--", linewidth=1.0,
                            label=f"Male coefficient {beta_m:.2f}", zorder=2)
        line_f = ax.axvline(beta_f, color=ORANGE, linestyle=":", linewidth=1.2,
                            label=f"Female coefficient {beta_f:.2f}", zorder=2)
        ax.set_yticks(y, labels)
        ax.invert_yaxis()
        # Limits derived from the data, not fixed. They were hardcoded to (0.30, 1.50), which
        # suited the register when this was written; two publication-sex units now sit above 1.5
        # and were drawn off-canvas, leaving a labelled row with no marker and no error. Padding
        # is a twentieth of the range at each end, and the assertion below makes silent clipping
        # impossible rather than merely unlikely.
        lo_v, hi_v = float(values.min()), float(values.max())
        pad = max(0.05, 0.05 * (hi_v - lo_v))
        x_lo = min(0.30, lo_v - pad)
        x_hi = max(1.50, hi_v + pad)
        ax.set_xlim(x_lo, x_hi)
        first_tick = min(0.4, 0.2 * math.ceil(x_lo / 0.2))
        ax.set_xticks(np.arange(first_tick, x_hi + 1e-9, 0.2))
        assert lo_v >= x_lo and hi_v <= x_hi, "a calibration ratio falls outside the axis"
        ax.set_xlabel("Lifespan gain per 1% body-weight loss")
        ax.grid(axis="x", color="#b0b0b0", alpha=0.30, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.legend(handles=[pts_m, pts_f, line_m, line_f], loc="upper right",
                  frameon=True, borderpad=0.55, handlelength=2.0)
        fig.subplots_adjust(left=0.32, right=0.98, bottom=0.18, top=0.97)
        return save_outputs(fig, stem, dpi)


# --------------------------------------------------------- Figure 5: intervention-level results
def residual_bars(names, observed, residual, stem, dpi, heading=None):
    """Observed lifespan change above its residual, one pair of bars per intervention.

    The heading, if given, stands above the names.
    """
    y = np.arange(len(names))
    height = 0.38
    lo = 5 * math.floor((min(observed + residual + [0]) - 2.5) / 5.0)
    hi = 5 * math.ceil((max(observed + residual) + 2.5) / 5.0)

    with plt.rc_context({"font.family": "sans-serif", "font.size": 8,
                         "axes.labelsize": 9, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "legend.fontsize": 8}):
        fig, ax = plt.subplots(figsize=(5.93, 0.9 + 0.325 * len(names)))
        # The residual bar takes its colour from its sign, as the shading does in Figure 3.
        # Position carries the same information, so colour is never the only cue.
        ax.barh(y - height / 2, observed, height, color=OBSERVED)
        # Bars at or below the benchmark are hatched as well as coloured, so the two classes
        # stay distinct without colour vision; each residual is also printed at its bar.
        bars = ax.barh(y + height / 2, residual, height,
                       color=[GOOD if r > 0 else POOR for r in residual])
        for bar, r in zip(bars, residual):
            if r <= 0:
                bar.set_hatch("////")
                bar.set_edgecolor("white")
                bar.set_linewidth(0)
            text = (f"{r:+.1f}" if abs(r) >= 0.1 else f"{r:+.2f}").replace("-", "\u2212")
            ax.text(r + (0.5 if r > 0 else -0.5), bar.get_y() + bar.get_height() / 2, text,
                    ha="left" if r > 0 else "right", va="center", fontsize=8, color="#222222")
        ax.axvline(0, color="#333333", linewidth=0.9)
        ax.set_yticks(y, names)
        ax.invert_yaxis()
        ax.set_xlim(lo, hi)
        ax.set_xlabel("Lifespan change (%)")
        ax.grid(axis="x", color="#b0b0b0", alpha=0.30, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.legend(handles=[
            Patch(facecolor=OBSERVED, label="Observed lifespan change"),
            Patch(facecolor=GOOD, label="Residual above the CR benchmark"),
            Patch(facecolor=POOR, hatch="////", edgecolor="white", linewidth=0,
                  label="Residual at or below the CR benchmark"),
        ], loc="upper left", frameon=True)
        if heading:
            ax.annotate(heading, xy=(0, 1), xycoords="axes fraction", xytext=(-6.5, 0),
                        textcoords="offset points", ha="right", va="top", fontsize=8,
                        fontweight="bold", linespacing=1.15)
        fig.tight_layout()
        return save_outputs(fig, stem, dpi)


def display_labels():
    return {r["intervention"]: r["label"]
            for r in read_config("itp_figure_labels.csv", column=None)}


def figure_multi_laboratory(wb, stem, dpi):
    """Plot means for interventions tested by the ITP or reported in multiple publications."""
    header, rows = tables.interventions_by_replication(wb)
    col = {name: i for i, name in enumerate(header)}
    rows = [r for r in rows if r[col["itp_or_multiple_publications"]] == "yes"]
    labels = display_labels()
    names = [f"{labels.get(r[col['intervention']], r[col['intervention']])} ({r[col['experiments']]})"
             for r in rows]
    paths = residual_bars(names, [r[col["mean_lifespan_change_percent"]] for r in rows],
                          [r[col["mean_residual_points"]] for r in rows], stem, dpi,
                          heading="Intervention\n(number of experiments)")
    print(f"  ITP or multiple publications: {len(names)} interventions")
    return paths


# ------------------------------------------------------------- Figures 3 and 4: shared pieces
TWO_COLUMN_RC = {"font.size": 6.5, "axes.labelsize": 7, "xtick.labelsize": 6.5,
                 "ytick.labelsize": 6.5, "legend.fontsize": 6.2, "axes.linewidth": 0.6,
                 "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                 "xtick.major.size": 2.5, "ytick.major.size": 2.5}


def spread(values, step, gap):
    """Offsets that keep points with near-equal values from covering one another."""
    placed, out = [], [0.0] * len(values)
    for i in np.argsort(values, kind="stable"):
        k = 0
        while True:
            offset = ((k + 1) // 2) * step * (1 if k % 2 else -1)
            if all(abs(values[i] - v) >= gap or abs(offset - o) >= step * 0.99
                   for v, o in placed):
                break
            k += 1
        placed.append((values[i], offset))
        out[i] = offset
    return np.array(out)


# ------------------------------------------------------------------ Figure 3: benchmark
def figure_benchmark(arms, beta_m, beta_f, lo, hi, stem, dpi, shade=True):
    with plt.rc_context({"font.size": 13, "axes.titlesize": 19, "axes.labelsize": 14,
                         "legend.fontsize": 12.5, "xtick.labelsize": 13,
                         "ytick.labelsize": 13}):
        fig, ax = plt.subplots(figsize=(11.2, 8.5))
        ax.set_facecolor("white")
        ax.grid(True, color="#c8c8c8", linewidth=0.9, alpha=0.55)
        ax.set_axisbelow(True)

        x = np.linspace(0, 50, 400)
        upper, lower = max(beta_m, beta_f), min(beta_m, beta_f)
        floor = min(0.0, 5 * np.floor((min(a["lifespan_gain"] for a in arms) - 2.5) / 5.0))
        if shade:
            # Direction of merit. Colour is redundant with the legend text below,
            # so it is never the sole cue.
            ax.fill_between(x, upper * x, 50, color=GOOD, alpha=0.07, lw=0, zorder=0)
            ax.fill_between(x, floor, lower * x, color=POOR, alpha=0.07, lw=0, zorder=0)
        if floor < 0:
            ax.axhline(0, color="#555555", lw=1.0, zorder=1)
        if shade:
            ax.plot(x, lo * x, color="#7a7a7a", lw=1.1, ls=(0, (4, 3)), zorder=1)
            ax.plot(x, hi * x, color="#7a7a7a", lw=1.1, ls=(0, (4, 3)), zorder=1)
        else:
            ax.fill_between(x, lo * x, hi * x, color=ENVELOPE, alpha=0.28, lw=0, zorder=1)
        ax.plot(x, beta_m * x, color=BLUE, lw=2.6, zorder=2)
        ax.plot(x, beta_f * x, color=ORANGE, lw=2.6, ls="--", zorder=2)

        for sex in ("Male", "Female", "Mixed"):
            for itp in (True, False):
                sub = [a for a in arms if a["sex"] == sex and a["itp"] is itp]
                if not sub:
                    continue
                ax.scatter([a["weight_loss"] for a in sub],
                           [a["lifespan_gain"] for a in sub],
                           s=95, marker=MARKERS[sex],
                           facecolors=COLOURS[sex] if itp else "white",
                           edgecolors=COLOURS[sex], linewidths=1.6,
                           alpha=0.9, zorder=3)

        n_above = sum(a["lifespan_gain"] > cb.beta_for(a["sex"], beta_m, beta_f) * a["weight_loss"]
                      for a in arms)

        for spec in read_config("figure_3_annotations.csv", column=None):
            arm = find_annotated_arm(arms, spec)
            if arm is None:
                continue
            textxy = (float(spec["text_x"]), float(spec["text_y"]))
            ax.annotate(spec["label"],
                        xy=(arm["weight_loss"], arm["lifespan_gain"]),
                        xytext=textxy, textcoords="data",
                        arrowprops=dict(arrowstyle="->", lw=1.4, color="black",
                                        shrinkA=2, shrinkB=4),
                        ha="left", va="center", fontsize=14, zorder=4)

        ax.set_xlabel("Body-weight reduction relative to control (%)")
        ax.set_ylabel("Reported lifespan change (%)")
        ax.set_xlim(0, 50)
        ax.set_ylim(floor, 50)

        handles = []
        for sex in ("Male", "Female", "Mixed"):
            for itp, tag in ((True, "ITP"), (False, "non-ITP")):
                if not any(a["sex"] == sex and a["itp"] is itp for a in arms):
                    continue
                handles.append(Line2D([0], [0], marker=MARKERS[sex], linestyle="",
                                      markersize=10,
                                      markerfacecolor=COLOURS[sex] if itp else "white",
                                      markeredgecolor=COLOURS[sex], markeredgewidth=1.6,
                                      label=f"{SEX_LABEL[sex]} {tag}"))
        if shade:
            handles += [
                Patch(facecolor=GOOD, alpha=0.30, edgecolor="none",
                      label=f"Exceeds CR reference ({n_above} experiments)"),
                Patch(facecolor=POOR, alpha=0.30, edgecolor="none",
                      label=f"At or below ({len(arms) - n_above} experiments)"),
            ]
        handles += [
            Line2D([0], [0], color=BLUE, lw=2.6, label=f"Male CR benchmark ({beta_m:.2f})"),
            Line2D([0], [0], color=ORANGE, lw=2.6, ls="--",
                   label=f"Female CR benchmark ({beta_f:.2f})"),
            (Line2D([0], [0], color="#7a7a7a", lw=1.1, ls=(0, (4, 3)),
                    label="Calibration bootstrap 95% bounds") if shade else
             Patch(facecolor=ENVELOPE, alpha=0.28, edgecolor="none",
                   label="Calibration bootstrap 95% envelope")),
        ]
        # Below the axes: the plotted range now runs below zero and the points fill the panel.
        leg = ax.legend(handles=handles, ncol=3, loc="upper center",
                        bbox_to_anchor=(0.5, -0.115), frameon=True,
                        fancybox=False, framealpha=1.0, borderpad=0.7,
                        handlelength=1.9, columnspacing=1.8, labelspacing=0.6)
        leg.get_frame().set_facecolor("white")
        leg.get_frame().set_edgecolor("#c2c2c2")
        leg.get_frame().set_linewidth(1.0)
        fig.tight_layout()
        paths = save_outputs(fig, stem, dpi)
    print(f"  benchmark: {len(arms)} experiments, {n_above} above / {len(arms) - n_above} at or below")
    return paths


# ------------------------------------------- Figure 4: weight-loss categories and correlations
PAGE_WIDTH = 6.63                      # inches, the width of the manuscript page
GAP, TRACK, AT_OR_BELOW = "#e9e2f1", "#efefef", "#c0504d"
DEEP_PURPLE, PALE_PURPLE = "#6a3d9a", "#9a86ba"


def p_text(p):
    """A P value to two significant figures, as the text prints it."""
    if p >= 0.1:
        return f"{p:.2f}"
    if p >= 0.001:
        return f"{p:.3f}"
    mantissa, exponent = f"{p:.1e}".split("e")
    return rf"{mantissa} × $10^{{{MINUS}{abs(int(exponent))}}}$"


def panel_gain_and_residual(ax, wb, rows, names, beta_m, beta_f):
    """Mean observed change and mean residual by weight loss, over the single experiments."""
    arms = tables._eligible(wb, beta_m, beta_f)
    x = np.arange(len(rows))
    observed = np.array([r["mean_raw_lifespan_gain_percent"] for r in rows])
    residual = np.array([r["mean_residual_points"] for r in rows])
    ax.plot([-0.5, 3.5], [0, 0], color="#4d4d4d", lw=0.7, zorder=1)
    ax.fill_between(x, residual, observed, color=GAP, lw=0, zorder=0)
    for i, (_, keep) in enumerate(tables.BINS):
        sub = [a for a in arms if keep(a["weight_change_percent"])]
        for values, centre, colour in (
                ([float(a["lifespan_change_percent"]) for a in sub], i - 0.29, "#8c8c8c"),
                ([cb.residual(a, beta_m, beta_f) for a in sub], i + 0.29, DEEP_PURPLE)):
            ax.scatter(centre + spread(values, 0.05, 0.9), values, s=10, color=colour,
                       alpha=0.34, lw=0, zorder=2)
    for means, colour, offsets in ((observed, INK, (3.4, 3.4, 3.4, 3.4)),
                                   (residual, DEEP_PURPLE, (-3.4, -4.8, -3.6, -3.6))):
        ax.plot(x, means, color=colour, lw=1.7, zorder=4)
        ax.scatter(x, means, s=34, color=colour, edgecolor="white", lw=0.9, zorder=5)
        for i, mean in enumerate(means):
            ax.text(i, mean + offsets[i], f"{mean:+.1f}".replace("-", MINUS), ha="center",
                    va="center", color=colour, fontweight="bold", fontsize=8, zorder=6,
                    path_effects=[withStroke(linewidth=2.2, foreground="white")])
    for y, label, colour in (
            (observed[-1], "Observed\nlifespan change", INK),
            ((observed[-1] + residual[-1]) / 2, "CR-associated\ncomponent", PALE_PURPLE),
            (residual[-1], "Residual after\nCR benchmark", DEEP_PURPLE)):
        ax.text(3.58, y, label, color=colour, va="center")
    ax.set(xlim=(-0.5, 4.75), ylim=(-22, 28), ylabel="Lifespan change (%)")
    ax.set_yticks(range(-20, 21, 10), [str(t).replace("-", MINUS) for t in range(-20, 21, 10)])
    ax.set_xticks(x, names)
    ax.spines["bottom"].set_bounds(-0.5, 3.5)
    ax.set_xlabel("Body-weight reduction (%)", x=0.38)
    return len(arms)


def panel_at_or_below(ax, rows, names):
    """Share of the same experiments at or below the benchmark."""
    x = np.arange(len(rows))
    share = [r["at_or_below_percent"] for r in rows]
    ax.bar(x, 100, 0.66, color=TRACK, lw=0)
    ax.bar(x, share, 0.66, color=AT_OR_BELOW, lw=0)
    for i, value in enumerate(share):
        ax.text(i, value + 3, f"{value:.0f}%", ha="center", va="bottom", fontweight="bold",
                fontsize=8, color=INK)
    ax.set(xlim=(-0.5, 3.5), ylim=(0, 104), ylabel="At or below CR benchmark (%)",
           xlabel="Body-weight reduction (%)")
    ax.set_yticks(range(0, 101, 25))
    ax.set_xticks(x, [f"{n}\n{r['at_or_below_n']}/{r['n']}" for n, r in zip(names, rows)],
                  linespacing=1.35)


def panel_correlation(ax, arms, title, colour):
    """Lifespan change against weight change, with a linear fit and its 95% confidence band."""
    x = np.array([float(a["weight_change_percent"]) for a in arms])
    y = np.array([float(a["lifespan_change_percent"]) for a in arms])
    n, stats = len(x), cb.correlate(list(x), list(y))
    line = np.polyfit(x, y, 1)
    grid = np.linspace(x.min(), x.max(), 100)
    error = np.sqrt(((y - np.polyval(line, x)) ** 2).sum() / (n - 2)
                    * (1 / n + (grid - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum()))
    fit, half = np.polyval(line, grid), t_ppf(0.975, n - 2) * error
    ax.plot([0, 0], [0, 24], color="#c4c4c4", lw=0.6, zorder=0)
    ax.scatter(x, y, s=13, color=colour, alpha=0.45, lw=0, zorder=2)
    ax.fill_between(grid, fit - half, fit + half, color="#7f7f7f", alpha=0.22, lw=0, zorder=1)
    ax.plot(grid, fit, color="#3a3a3a", lw=1.3, zorder=3)
    ax.set_title(f"{title} ($n$ = {n})", fontsize=8, color=INK, pad=5)
    ax.text(0.98, 0.97, f"$r$ = {stats['pearson']:.2f}".replace("-", MINUS)
            + f"\n$P$ = {p_text(stats['p_pearson'])}", transform=ax.transAxes, ha="right",
            va="top", linespacing=1.4)
    ax.set(xlim=(-37, 24), ylim=(0, 31))
    ax.set_xticks([-30, -15, 0, 15], [f"{MINUS}30", f"{MINUS}15", "0", "15"])
    ax.set_yticks([0, 10, 20, 30])
    return n


def figure_weight_loss(wb, stem, dpi):
    """Gain, residual and share at or below by weight loss, then the weight correlations."""
    _, beta_m, beta_f = cb.calibration(wb)
    header, rows = tables.figure_3b(wb)
    printed = {r[0]: dict(zip(header, r)) for r in rows}
    rows = [printed[label] for label, _ in tables.BINS]
    names = [label.replace(" to ", "\u2013").replace("%", "") for label, _ in tables.BINS]
    positive = [a for a in cb.sample(wb) if cb.is_drugage(a)
                and isinstance(a["lifespan_change_percent"], (int, float))
                and a["lifespan_change_percent"] > 0
                and isinstance(a["weight_change_percent"], (int, float))]
    style = {**TWO_COLUMN_RC, "font.size": 8, "axes.labelsize": 9, "xtick.labelsize": 8,
             "ytick.labelsize": 8, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
             "mathtext.it": "Arial:italic", "axes.linewidth": 0.7, "xtick.major.width": 0.7,
             "ytick.major.width": 0.7, "xtick.major.size": 2.8, "ytick.major.size": 2.8}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(PAGE_WIDTH, 5.0))
        a = fig.add_axes([0.082, 0.583, 0.545, 0.372])
        b = fig.add_axes([0.722, 0.583, 0.272, 0.372])
        n = panel_gain_and_residual(a, wb, rows, names, beta_m, beta_f)
        panel_at_or_below(b, rows, names)
        shown, axes = 0, [a, b]
        for j, (programme, sex) in enumerate((("ITP", "Male"), ("ITP", "Female"),
                                              ("Non-ITP", "Male"), ("Non-ITP", "Female"))):
            ax = fig.add_axes([0.082 + j * 0.2347, 0.098, 0.207, 0.292])
            arms = [k for k in positive if cb.is_itp(k) == (programme == "ITP")
                    and str(k["gender"]).strip() == sex]
            shown += panel_correlation(ax, arms, f"{programme}, {sex.lower()}", COLOURS[sex])
            if j:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel("Lifespan change (%)")
            axes.append(ax)
        for ax in axes:
            ax.spines[["top", "right"]].set_visible(False)
        fig.text(0.535, 0.005, "Body-weight change (%)", ha="center", va="bottom", fontsize=9)
        for x, y, letter in ((0.006, 0.993, "a"), (0.63, 0.993, "b"), (0.006, 0.462, "c")):
            fig.text(x, y, letter, fontsize=11, fontweight="bold", va="top")
        paths = save_outputs(fig, stem, dpi)
    print(f"  weight loss: {n} experiments by weight reduction; "
          f"{shown} of {len(positive)} experiments in the correlation panels")
    return paths


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workbook", type=Path)
    ap.add_argument("--output-dir", type=Path, default=Path("figures"))
    ap.add_argument("--dpi", type=int, default=600,
                    help="resolution for the PNG files (default 600)")
    ap.add_argument("--no-shade", action="store_true",
                    help="show the calibration envelope without above/below shading in Figure 3")
    args = ap.parse_args()
    if not args.workbook.exists():
        ap.error(f"workbook not found: {args.workbook}")

    wb = openpyxl.load_workbook(args.workbook, data_only=True)
    ratios, order, beta_m, beta_f = read_calibration(wb)
    read_ranking(wb, beta_m, beta_f)      # checks the ranking sheet against the Sample sheet
    sample = read_sample(wb)
    arms = eligible_arms(sample)
    lo, hi = bootstrap_bounds(ratios, order)

    print(f"coefficients: male {beta_m:.4f}, female {beta_f:.4f}")
    print(f"envelope slopes: {lo:.3f} to {hi:.3f}")

    stem = lambda key: args.output_dir / FIGURE_STEMS[key]

    cases = worked_example()
    written = []
    written += figure_interpretation(cases,
                                     cb.beta_for(cases[0]["sex"], beta_m, beta_f),
                                     stem("interpretation"), args.dpi)
    written += figure_calibration(ratios, order, beta_m, beta_f,
                                  stem("calibration"), args.dpi, calibration_labels(wb))
    written += figure_benchmark(arms, beta_m, beta_f, lo, hi,
                                stem("benchmark"), args.dpi, shade=not args.no_shade)
    written += figure_weight_loss(wb, stem("weight_loss"), args.dpi)
    written += figure_multi_laboratory(wb, stem("multi_laboratory"), args.dpi)
    written += figure_prisma_flow(wb, stem("prisma"), args.dpi)

    print()
    for path in written:
        print(f"wrote {path}")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="backslashreplace")
    main()
