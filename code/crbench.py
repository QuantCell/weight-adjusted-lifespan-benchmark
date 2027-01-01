# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""Workbook access, residual definition and the statistics the manuscript reports.

Statistics are implemented here rather than taken from SciPy to keep dependencies to
numpy, matplotlib, openpyxl and pillow. Checked against scipy.stats to ~1e-14.
"""
from __future__ import annotations

import hashlib
import math
import decimal
import statistics
from fractions import Fraction
from pathlib import Path

import numpy as np
import openpyxl

# ------------------------------------------------------------------ workbook layout
CAL_SHEET = "CR Ratio Computation"
BASELINE_SHEET = "Baseline"
COL_PMID, COL_STUDY, COL_SEX, COL_RATIO = 10, 11, 12, 14   # J, K, L, N - fallback only

# The unit block is located from its own header row rather than by fixed column letters, so the
# block can be extended without breaking the readers. The literals above apply only when no
# header row is found.
UNIT_HEADERS = ("PubMed ID", "Study", "Sex", "Paper-level median")


def _unit_columns(ws):
    """Column numbers for the publication-level unit block, found by its header row.

    Anchored on "Paper-level median", which appears once, and then searched leftward. A plain
    left-to-right scan for the four headers picks up the wrong block: the header row carries the
    arm listing's own "PubMed ID", "Study" and "Sex" in columns B, C and D, well to the left of
    the unit block, so the first match for three of the four names is the wrong one.
    """
    def head(r, c):
        v = ws.cell(row=r, column=c).value
        return v.strip().lower() if isinstance(v, str) else ""

    for r in range(1, min(ws.max_row, 12) + 1):
        for anchor in range(ws.max_column, 0, -1):
            if not head(r, anchor).startswith("paper-level median"):
                continue
            want = {"pubmed id": None, "study": None, "sex": None}
            for c in range(anchor - 1, max(anchor - 8, 0), -1):
                h = head(r, c)
                for key in want:
                    if want[key] is None and h.startswith(key):
                        want[key] = c
            if all(v is not None for v in want.values()):
                return want["pubmed id"], want["study"], want["sex"], anchor
    return COL_PMID, COL_STUDY, COL_SEX, COL_RATIO


def _header_row(ws):
    """The row carrying the column headers, or None if none can be identified."""
    for r in range(1, min(ws.max_row, 12) + 1):
        for c in range(1, ws.max_column + 1):
            v = ws.cell(row=r, column=c).value
            if isinstance(v, str) and v.strip().lower().startswith("paper-level median"):
                return r
    return None

# The calibration block is located by its own contents rather than by fixed row
# numbers, so the module stays correct when publications enter or leave the register
# and the block changes length. A publication-level unit is a row carrying a numeric
# PubMed ID in column J, with its sex in column L. The two coefficient rows carry no
# PubMed ID and hold the literal label "Male" or "Female" in column K, with the
# rounded median in column L.

# Publication-level ratios are recomputed from the Baseline sheet rather than read
# from column N, which is a formula. openpyxl writes formulas without cached values,
# so a workbook last written by these scripts returns None for every formula cell.
# Columns J, K and L are literals and still supply the publication list and the row
# order the manuscript figures and tables use.
RATIO_TOL = 1e-9      # agreement required against a cached column N value


# Shared analysis constants. Defined once so that a change cannot land in one script
# and not another; the scripts import these rather than restating them.
FIELD_MEAN_G = 15.6      # adult free-living house mouse, cited in the manuscript
BOOTSTRAP_REPS = 10_000
BOOTSTRAP_SEED = 20_260_722


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(path: Path):
    return openpyxl.load_workbook(path, data_only=True)


def _records(ws):
    rows = list(ws.iter_rows(values_only=True))
    idx = {c: i for i, c in enumerate(rows[0]) if c}
    return idx, rows[1:]


def _num(x):
    return isinstance(x, (int, float))


# ------------------------------------------------------------------------ calibration
def baseline_paper_ratios(wb):
    """Publication-by-sex median arm ratios computed from the Baseline sheet.

    An eligible calibration arm has a numeric lifespan change and a strictly negative
    body-weight change. The arm ratio is the lifespan change divided by the absolute
    weight change; arms sharing a publication and sex are collapsed by their median.
    """
    idx, rows = _records(wb[BASELINE_SHEET])
    groups: dict[tuple[str, str], list[float]] = {}
    for r in rows:
        rec = {k: r[i] for k, i in idx.items()}
        pmid = rec.get("pubmed_id")
        sex = str(rec.get("gender") or "").strip().title()
        L, W = rec.get("lifespan_change_percent"), rec.get("weight_change_percent")
        if pmid is None or sex not in ("Male", "Female"):
            continue
        if not _num(L) or not _num(W) or float(W) >= 0:
            continue
        groups.setdefault((str(pmid), sex), []).append(float(L) / abs(float(W)))
    return ({k: statistics.median(v) for k, v in groups.items()},
            {k: len(v) for k, v in groups.items()})


def calibration_layout(ws):
    """Locate the publication-level unit rows and the two coefficient cells."""
    c_pmid, c_study, c_sex, _c_ratio = _unit_columns(ws)
    units, coeff = [], {}
    for r in range(1, ws.max_row + 1):
        pmid = ws.cell(row=r, column=c_pmid).value
        sex = ws.cell(row=r, column=c_sex).value
        if isinstance(pmid, (int, float)) or (isinstance(pmid, str) and pmid.strip().isdigit()):
            if str(sex).strip() in ("Male", "Female"):
                units.append((r, str(sex).strip()))
    # The coefficient cells stay at K20/L20 and K21/L21, because the Sample and Residual
    # calculator sheets point at those absolute addresses. They are found by scanning for the
    # bare label with a value beside it, anywhere OUTSIDE the unit block's own columns. The test
    # has to be on columns rather than rows: the unit block now runs to row 31, so rows 20 and 21
    # carry a female unit in columns P-T at the same time as the coefficient labels in K and L.
    # A coefficient label sits outside every table on the sheet, so its column carries no header.
    # That is what separates it from the "Male" in the arm listing's own Sex column, which the
    # column-range test alone does not exclude.
    hr = _header_row(ws)
    block = range(min(c_pmid, c_study, c_sex, _c_ratio),
                  max(c_pmid, c_study, c_sex, _c_ratio) + 1)
    for r in range(1, ws.max_row + 1):
        for c in range(1, ws.max_column):
            if c in block or c + 1 in block:
                continue
            if hr is not None and (ws.cell(row=hr, column=c).value is not None
                                   or ws.cell(row=hr, column=c + 1).value is not None):
                continue
            label = ws.cell(row=r, column=c).value
            # Deliberately not conditioned on the cell beside it holding a value. These sheets
            # are written by openpyxl, which stores formulas without cached results, so with
            # data_only=True the coefficient cell reads back as None - which is exactly how the
            # scripts open the workbook.
            if isinstance(label, str) and label.strip() in ("Male", "Female"):
                if label.strip() not in coeff:
                    coeff[label.strip()] = ws.cell(row=r, column=c + 1).coordinate
    # In the deposited workbook the unit block sits at J-N and the coefficient labels sit inside
    # it, in column K, so the column test above finds nothing. There the original rule applies:
    # the label is in the study column on a row that carries no PubMed ID.
    if len(coeff) < 2:
        for r in range(1, ws.max_row + 1):
            if ws.cell(row=r, column=c_pmid).value is not None:
                continue
            label = ws.cell(row=r, column=c_study).value
            if isinstance(label, str) and label.strip() in ("Male", "Female"):
                coeff.setdefault(label.strip(), ws.cell(row=r, column=c_sex).coordinate)
    missing = [s for s in ("Male", "Female") if s not in coeff]
    if missing:
        raise SystemExit(
            f"{CAL_SHEET}: could not find the {', '.join(missing)} coefficient row. "
            f"Expected the label in column {chr(64 + COL_STUDY)} with column "
            f"{chr(64 + COL_PMID)} empty."
        )
    for sex in ("Male", "Female"):
        if not any(s == sex for _, s in units):
            raise SystemExit(f"{CAL_SHEET}: no {sex} publication-level unit rows found.")
    return units, coeff


def calibration(wb):
    """Publication-level ratios and the two operational coefficients.

    Ratios are recomputed from the Baseline sheet so that the function works on a
    workbook written by these scripts, which carries no cached formula values. The
    publication list and its order come from columns J, K and L of the calibration
    sheet, which are literals. Cached values, where present, are checked against the
    recomputed ones.
    """
    ws = wb[CAL_SHEET]
    paper, n_arms = baseline_paper_ratios(wb)
    unit_rows, coeff_cells = calibration_layout(ws)
    c_pmid, c_study, _c_sex, c_ratio = _unit_columns(ws)
    units, mismatch = [], []
    if True:
        for r, sex in unit_rows:
            pmid = ws.cell(row=r, column=c_pmid).value
            if pmid is None:
                continue
            key = (str(pmid), sex)
            if key not in paper:
                raise SystemExit(
                    f"{CAL_SHEET} row {r} names PubMed ID {pmid} ({sex}), which has no "
                    f"eligible arm on the {BASELINE_SHEET} sheet."
                )
            cached = ws.cell(row=r, column=c_ratio).value
            if _num(cached) and abs(float(cached) - paper[key]) > RATIO_TOL:
                mismatch.append(f"  row {r}  {pmid} {sex}: sheet {float(cached):.10f}, "
                                f"Baseline {paper[key]:.10f}")
            units.append({
                "pmid": str(pmid),
                "study": ws.cell(row=r, column=c_study).value,
                "sex": sex,
                "ratio": paper[key],
                "contributing_arms": n_arms[key],
            })
    if mismatch:
        raise SystemExit("Calibration ratios on {} disagree with the {} sheet:\n{}".format(
            CAL_SHEET, BASELINE_SHEET, "\n".join(mismatch)))
    if len(units) != len(unit_rows):
        raise SystemExit(
            f"{CAL_SHEET} declares {len(unit_rows)} publication-sex unit rows but only "
            f"{len(units)} could be resolved against {BASELINE_SHEET}."
        )


    # The workbook rounds each sex-specific median to two decimal places before applying
    # it to intervention arms, so the operational coefficients are the rounded medians
    # rather than the unrounded ones. Downstream residuals depend on the rounded values.
    raw_m = statistics.median([u["ratio"] for u in units if u["sex"] == "Male"])
    raw_f = statistics.median([u["ratio"] for u in units if u["sex"] == "Female"])
    beta_m, beta_f = round_half_up(raw_m, 2), round_half_up(raw_f, 2)

    # The mixed/pooled coefficient is the midpoint of the two medians at full precision, rounded
    # once. Averaging the rounded pair instead put a 5 in the third decimal of a two-decimal
    # quantity - 0.835 - which no tie-break rule resolves without an arbitrary choice.
    # beta_for() computes its default from the rounded pair because threading the value through
    # every residual() call would be a large edit; the two must agree, so that is checked here
    # rather than trusted.
    honest_mixed = round_half_up((raw_m + raw_f) / 2.0, 2)
    if abs(mixed_beta(beta_m, beta_f) - honest_mixed) > 1e-9:
        raise SystemExit(
            f"the mixed/pooled coefficient depends on where the rounding happens: "
            f"{honest_mixed} from the unrounded medians ({raw_m:.6f}, {raw_f:.6f}) against "
            f"{mixed_beta(beta_m, beta_f)} from the rounded pair ({beta_m}, {beta_f}). "
            f"beta_for() must be given the value explicitly rather than deriving it."
        )
    for cell, derived, label in ((coeff_cells["Male"], beta_m, "male"),
                                 (coeff_cells["Female"], beta_f, "female")):
        cached = ws[cell].value
        if _num(cached) and abs(float(cached) - derived) > RATIO_TOL:
            raise SystemExit(
                f"{CAL_SHEET}!{cell} holds {float(cached)} but the {label} coefficient "
                f"derived from {BASELINE_SHEET} is {derived}."
            )
    return units, beta_m, beta_f


def round_half_up(value: float, places: int = 2) -> float:
    """Round halves away from zero, the way a reader doing it by hand would.

    round() is half-to-even and operates on the binary float, so an exact 0.845 goes down to 0.84
    and 0.835 goes down to 0.83. Both are defensible in isolation and neither is what a printed
    coefficient means.
    """
    q = decimal.Decimal(1).scaleb(-places)
    return float(decimal.Decimal(repr(float(value))).quantize(q, rounding=decimal.ROUND_HALF_UP))


def mixed_beta(beta_m: float, beta_f: float) -> float:
    """The coefficient applied to an arm whose sex is mixed or pooled."""
    return round_half_up((beta_m + beta_f) / 2.0, 2)


# The whole vocabulary of the sex column, lower-cased, mapped to the coefficient it selects.
# Anything outside it is a data error rather than a fourth category.
SEX_LABELS = {"male": "male", "female": "female", "mixed": "mixed", "pooled": "mixed"}


def beta_for(sex: str, beta_m: float, beta_f: float, *, beta_mixed: float | None = None) -> float:
    """The coefficient for one arm's sex. An unrecognised label stops the run.

    This used to return the mixed/pooled coefficient for anything that was not exactly "Male"
    or "Female", so a blank cell, an abbreviation or a misspelling would be scored at the
    midpoint - a value that looks reasonable, raises nothing, and is wrong. The register holds
    only Male, Female, Mixed and Pooled, so no result changes; what changes is that a fifth
    value would announce itself instead of being absorbed into the mixed category.
    """
    key = SEX_LABELS.get((sex or "").strip().lower())
    if key is None:
        raise SystemExit(
            f"unrecognised sex label {sex!r}: expected one of "
            f"{', '.join(sorted(SEX_LABELS))}. An arm whose sex cannot be read cannot be "
            f"given a coefficient, and must not be scored as mixed by default.")
    if key == "male":
        return beta_m
    if key == "female":
        return beta_f
    return mixed_beta(beta_m, beta_f) if beta_mixed is None else beta_mixed


# ------------------------------------------------------------------ application sample
def sample(wb):
    idx, rows = _records(wb["Sample"])
    out = []
    for r in rows:
        if r[idx["Intervention"]] is None:
            continue
        out.append({k: r[i] for k, i in idx.items()})
    return out


COMPARATOR_SHEET = "Dietary comparators"


def comparators(wb):
    """The non-CR dietary comparators, which take no part in the application results."""
    idx, rows = _records(wb[COMPARATOR_SHEET])
    return [{k: r[i] for k, i in idx.items()} for r in rows if r[idx["Intervention"]] is not None]


def is_weight_losing(arm) -> bool:
    """Lower treatment-group body weight, whatever the lifespan change."""
    L, W = arm["lifespan_change_percent"], arm["weight_change_percent"]
    return _num(L) and _num(W) and W < 0


def is_eligible(arm) -> bool:
    """Positive lifespan change and lower treatment-group body weight."""
    L, W = arm["lifespan_change_percent"], arm["weight_change_percent"]
    return _num(L) and _num(W) and L > 0 and W < 0


def residual(arm, beta_m: float, beta_f: float, *, beta_mixed: float | None = None) -> float:
    """R = L - beta_s * max(0, -W). Weight gain contributes no predicted component."""
    L, W = float(arm["lifespan_change_percent"]), float(arm["weight_change_percent"])
    return L - beta_for(arm["gender"], beta_m, beta_f, beta_mixed=beta_mixed) * max(0.0, -W)


def classify(r: float) -> str:
    return "At or below" if r <= 0 else ("Marginal" if r <= 5 else "Exceeds")


def is_itp(arm) -> bool:
    return str(arm.get("ITP", "")).strip().lower() == "yes"


def is_drugage(arm) -> bool:
    return "drugage" in str(arm.get("source", "")).lower()


# --------------------------------------------------------------------------- statistics
def _betacf(a, b, x, itmax=300, eps=3e-16):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < 1e-300:
        d = 1e-300
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbeta + a * math.log(x) + b * math.log1p(-x)) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbeta + b * math.log1p(-x) + a * math.log(x)) * _betacf(b, a, 1.0 - x) / b


def t_sf2(t, df):
    if df <= 0:
        return float("nan")
    return betainc(0.5 * df, 0.5, df / (df + t * t))


def t_ppf(q, df):
    def cdf(t):
        p = 0.5 * betainc(0.5 * df, 0.5, df / (df + t * t))
        return 1.0 - p if t > 0 else p
    lo, hi = -300.0, 300.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if cdf(mid) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _rank_average(v):
    v = np.asarray(v, float)
    order = np.argsort(v, kind="mergesort")
    ranks = np.empty(len(v), float)
    sv = v[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def correlate(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    if n < 3:
        return dict(n=n, pearson=float("nan"), p_pearson=float("nan"),
                    spearman=float("nan"), p_spearman=float("nan"))

    def _pearson(a, b):
        r = float(np.corrcoef(a, b)[0, 1])
        r = max(-1.0, min(1.0, r))
        if abs(r) >= 1.0:
            return r, 0.0
        t = r * math.sqrt((n - 2) / (1 - r * r))
        return r, t_sf2(t, n - 2)

    r, pr = _pearson(x, y)
    rho, prho = _pearson(_rank_average(x), _rank_average(y))
    return dict(n=n, pearson=r, p_pearson=pr, spearman=rho, p_spearman=prho)


def fmt_p(p):
    """Two significant figures, scientific notation below 1e-4."""
    if p != p:
        return "n/a"
    if p >= 1e-4:
        return f"{p:.2g}"
    exponent = int(math.floor(math.log10(p)))
    return f"{p / 10 ** exponent:.1f} x 10^{exponent}"
