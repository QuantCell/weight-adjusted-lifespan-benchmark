# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""Resample the calibration publications and write the Bootstrap uncertainty tab.

    python bootstrap_calibration.py ../data/benchmark.xlsx --out check.xlsx
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import openpyxl
from openpyxl.styles import Font, Alignment

sys.path.insert(0, str(Path(__file__).resolve().parent))
import crbench as cb  # noqa: E402

N_REPS = cb.BOOTSTRAP_REPS
SEED = cb.BOOTSTRAP_SEED


# ----------------------------------------------------------------------------- inputs
def read_calibration(wb):
    """Publication-level ratios from the Baseline sheet, in calibration-sheet order."""
    units, _, _ = cb.calibration(wb)
    out = {"male": [], "female": []}
    for unit in units:
        out[unit["sex"].lower()].append(
            {"pmid": unit["pmid"], "study": unit["study"], "ratio": unit["ratio"]})
    if not out["male"] or not out["female"]:
        raise SystemExit(
            f"Both sexes must contribute calibration ratios; found "
            f"{len(out['male'])} male and {len(out['female'])} female."
        )
    return out


def read_coefficients(wb):
    """The two operational coefficients, derived from the Baseline sheet."""
    _, beta_m, beta_f = cb.calibration(wb)
    return beta_m, beta_f


def read_application_sample(wb, positive_only=True):
    """Weight-lowering experiments from the Sample sheet.

    With positive_only=False, include experiments regardless of lifespan change.
    """
    ws = wb["Sample"]
    rows = list(ws.iter_rows(values_only=True))
    idx = {c: i for i, c in enumerate(rows[0]) if c}
    L, W, sex = [], [], []
    for r in rows[1:]:
        if r[idx["Intervention"]] is None:
            continue
        l = r[idx["lifespan_change_percent"]]
        w = r[idx["weight_change_percent"]]
        if not isinstance(l, (int, float)) or not isinstance(w, (int, float)):
            continue
        if w < 0 and (l > 0 or not positive_only):
            L.append(float(l))
            W.append(-float(w))            # weight-loss magnitude, positive
            sex.append(str(r[idx["gender"]]).lower())
    return np.array(L), np.array(W), np.array(sex)


# ----------------------------------------------------------------------------- stats
def headline(L, W, sex, beta_m, beta_f):
    """Return the percentage of eligible arms at or below the benchmark."""
    beta = np.where(sex == "male", beta_m,
                    np.where(sex == "female", beta_f, (beta_m + beta_f) / 2))
    resid = L - beta * W
    return 100.0 * np.mean(resid <= 0)


def bootstrap(male, female, L, W, sex, reps=N_REPS, seed=SEED):
    """Resample publication-level values and propagate to the headline figures."""
    rng = np.random.default_rng(seed)
    m = np.array([p["ratio"] for p in male])
    f = np.array([p["ratio"] for p in female])

    bm = np.empty(reps); bf = np.empty(reps)
    frac = np.empty(reps)
    for i in range(reps):
        bm[i] = np.median(rng.choice(m, m.size, replace=True))
        bf[i] = np.median(rng.choice(f, f.size, replace=True))
        frac[i] = headline(L, W, sex, bm[i], bf[i])
    return {"beta_male": bm, "beta_female": bf, "at_or_below": frac}


def propagate(res, L, W, sex):
    """The at-or-below share of another set of arms under the same resampled coefficients."""
    return np.array([headline(L, W, sex, m, f)
                     for m, f in zip(res["beta_male"], res["beta_female"])])


def pct(a):
    return np.percentile(a, 2.5), float(np.median(a)), np.percentile(a, 97.5)


# ----------------------------------------------------------------------------- output
# Layout constants for the source sheets, used to build live cross-tab formulas.
CR = "'CR Ratio Computation'"
CAL_FIRST, CAL_LAST = 5, 16          # fallback; the real span is read from the sheet


def cal_layout(wb):
    """Find the bounds and columns of the publication-level calibration data."""
    from openpyxl.utils import get_column_letter
    ws = wb[CR.strip("'")]
    rows, _ = cb.calibration_layout(ws)
    c_pmid, c_study, c_sex, c_ratio = cb._unit_columns(ws)
    first, last = min(r for r, _ in rows), max(r for r, _ in rows)
    return first, last, {k: get_column_letter(v) for k, v in
                         (("pmid", c_pmid), ("study", c_study),
                          ("sex", c_sex), ("ratio", c_ratio))}


def last_row(ws, col=1):
    """Last row of the sheet holding a value, so formula ranges follow the data."""
    for r in range(ws.max_row, 1, -1):
        if ws.cell(row=r, column=col).value is not None:
            return r
    return 1


def write_sheet(wb, unw, losing=None):
    """Write the results tab, linking every derivable number to its source sheet."""
    SAMP_LAST = last_row(wb["Sample"], 3)     # column C, Intervention
    if "Bootstrap uncertainty" in wb.sheetnames:
        del wb["Bootstrap uncertainty"]
    ws = wb.create_sheet("Bootstrap uncertainty")
    bold, small, title = Font(bold=True), Font(size=9), Font(bold=True, size=12)

    def put(row, col, value, font=None, fmt=None):
        c = ws.cell(row=row, column=col, value=value)
        if font: c.font = font
        if fmt: c.number_format = fmt
        return c

    put(1, 1, "Bootstrap uncertainty in the CR benchmark calibration", title)
    put(2, 1, f"Inputs and point estimates are live formulas referencing the other tabs. "
              f"Bootstrap percentiles are simulation output from bootstrap_calibration.py "
              f"({N_REPS:,} resamples, seed {SEED}) and cannot be expressed as formulas.", small)

    # ---- calibration inputs, linked row by row to CR Ratio Computation ----------
    CAL_A, CAL_Z, COLS = cal_layout(wb)
    r = 4
    put(r, 1, "Calibration inputs (linked to CR Ratio Computation and Baseline)", bold); r += 1
    for j, h in enumerate(["Sex", "Study", "PubMed ID", "Paper-level ratio"], start=1):
        put(r, j, h, bold)
    r += 1
    top = r
    n_rows = CAL_Z - CAL_A + 1
    for k in range(n_rows):
        src = CAL_A + k
        row = top + k
        put(row, 1, f"={CR}!{COLS['sex']}{src}")
        put(row, 2, f"={CR}!{COLS['study']}{src}")
        put(row, 3, f"={CR}!{COLS['pmid']}{src}")
        put(row, 4, f"={CR}!{COLS['ratio']}{src}", fmt="0.0000")
    bottom = top + n_rows - 1

    # ---- point estimates, computed live from Sample --------------------------
    r = bottom + 2
    put(r, 1, "Point estimates (live from CR Ratio Computation and Sample)", bold); r += 1
    put(r, 1, "Quantity", bold); put(r, 2, "Value", bold); r += 1
    # The residual column is found by its header, so the count follows the sheet layout.
    from openpyxl.utils import get_column_letter
    _head = [c.value for c in wb["Sample"][1]]
    RES = get_column_letter(_head.index("_residArm") + 1)
    elig = (f'COUNTIFS(Sample!$J$2:$J${SAMP_LAST},">0",Sample!$M$2:$M${SAMP_LAST},"<0")')
    nonpos = (f'COUNTIFS(Sample!$J$2:$J${SAMP_LAST},">0",Sample!$M$2:$M${SAMP_LAST},"<0",'
              f'Sample!${RES}$2:${RES}${SAMP_LAST},"<=0")')
    _cells = cb.calibration_layout(wb[CR.strip(chr(39))])[1]
    put(r, 1, "Male coefficient")
    put(r, 2, f"={CR}!${_cells['Male'][0]}${_cells['Male'][1:]}", fmt="0.00"); r += 1
    put(r, 1, "Female coefficient")
    put(r, 2, f"={CR}!${_cells['Female'][0]}${_cells['Female'][1:]}", fmt="0.00"); r += 1
    lose = f'COUNTIFS(Sample!$M$2:$M${SAMP_LAST},"<0")'
    lose_nonpos = (f'COUNTIFS(Sample!$M$2:$M${SAMP_LAST},"<0",'
                   f'Sample!${RES}$2:${RES}${SAMP_LAST},"<=0")')
    put(r, 1, "Weight-lowering experiments"); put(r, 2, f"={lose}", fmt="0"); r += 1
    put(r, 1, "Weight-lowering experiments at or below benchmark (%)")
    put(r, 2, f"=100*{lose_nonpos}/{lose}", fmt="0.0"); r += 1
    put(r, 1, "Weight-lowering experiments with positive lifespan change"); put(r, 2, f"={elig}", fmt="0"); r += 1
    put(r, 1, "Of those, at or below benchmark (%)"); put(r, 2, f"=100*{nonpos}/{elig}", fmt="0.0"); r += 1

    # ---- bootstrap results (static simulation output) ------------------------
    r += 1
    put(r, 1, "Bootstrap results (simulation output, not formulas)", bold); r += 1
    for j, h in enumerate(["Scheme", "Quantity", "2.5th pct", "Median", "97.5th pct"], start=1):
        put(r, j, h, bold)
    r += 1
    for scheme, res in (("Equal weighting", unw),):
        series = [("beta_male", "Male coefficient", "0.000"),
                  ("beta_female", "Female coefficient", "0.000")]
        if losing is not None:
            res = dict(res, at_or_below_weight_losing=losing)
            series.append(("at_or_below_weight_losing",
                           "Weight-lowering experiments at or below benchmark (%)", "0.0"))
        series.append(("at_or_below",
                       "Positive-lifespan weight-lowering experiments at or below benchmark (%)", "0.0"))
        for key, label, fmt in series:
            lo, md, hi = pct(res[key])
            put(r, 1, scheme); put(r, 2, label)
            put(r, 3, round(lo, 4), fmt=fmt); put(r, 4, round(md, 4), fmt=fmt); put(r, 5, round(hi, 4), fmt=fmt)
            r += 1

    # ---- notes ---------------------------------------------------------------
    r += 1
    put(r, 1, "Notes", bold); r += 1
    for note in [
        "Publication-level ratios are resampled separately by sex with equal probability.",
        "The intervals propagate calibration uncertainty conditional on the fixed application dataset.",
    ]:
        c = put(r, 1, note, small)
        c.alignment = Alignment(wrap_text=False, vertical="top")
        ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=7)
        ws.row_dimensions[r].height = 30
        r += 1

    return ws


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workbook")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    wb_vals = openpyxl.load_workbook(args.workbook, data_only=True)
    cal = read_calibration(wb_vals)
    L, W, sex = read_application_sample(wb_vals)
    La, Wa, sexa = read_application_sample(wb_vals, positive_only=False)

    beta_m, beta_f = read_coefficients(wb_vals)
    point = headline(L, W, sex, beta_m, beta_f)
    unw = bootstrap(cal["male"], cal["female"], L, W, sex)
    losing = propagate(unw, La, Wa, sexa)
    unw_all = dict(unw, at_or_below_weight_losing=losing)

    print(f"Weight-lowering experiments: {La.size}; with positive lifespan change: {L.size}")
    print(f"coefficients from workbook: male {beta_m:.4g}, female {beta_f:.4g}")
    print(f"POINT: at/below {headline(La, Wa, sexa, beta_m, beta_f):.1f}% of weight-lowering experiments, "
          f"{point:.1f}% of those with positive lifespan change")
    for name, res in (("equal", unw_all),):
        print(f"\n[{name}]")
        for k, lbl in [("beta_male", "male coef"), ("beta_female", "female coef"),
                       ("at_or_below_weight_losing", "at/below %, all"),
                       ("at_or_below", "at/below %, L>0")]:
            lo, md, hi = pct(res[k])
            print(f"  {lbl:<16} 2.5%={lo:8.3f}  median={md:8.3f}  97.5%={hi:8.3f}")

    # write into a copy that preserves the existing formulas
    wb = openpyxl.load_workbook(args.workbook, data_only=False)
    write_sheet(wb, unw, losing)
    wb.calculation.fullCalcOnLoad = True
    out = args.out or args.workbook.replace(".xlsx", "_bootstrap.xlsx")
    wb.save(out)
    print(f"\nwritten: {out}")


if __name__ == "__main__":
    main()
