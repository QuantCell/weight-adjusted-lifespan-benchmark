# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (C) 2026 the authors

"""Workbook-derived source tables for the manuscript and figures."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import statistics

import numpy as np

import crbench as cb

CONFIG = Path(__file__).resolve().parent.parent / "config"

# Upper bound inclusive: an arm losing exactly 5% falls in the first bin.
BINS = [(">0 to 5%", lambda w: -5 <= w < 0),
        (">5 to 10%", lambda w: -10 <= w < -5),
        (">10 to 20%", lambda w: -20 <= w < -10),
        (">20%", lambda w: w < -20)]

FIELD_MEAN_G = cb.FIELD_MEAN_G
AGES = [("w6", "6 months"), ("w12", "12 months"), ("w18", "18 months"), ("w24", "24 months")]


def read_selection(name: str) -> list[dict]:
    path = CONFIG / name
    if not path.exists():
        raise SystemExit(f"missing configuration file: {path}")
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _eligible(wb, bm, bf):
    arms = [a for a in cb.sample(wb) if cb.is_eligible(a)]
    for a in arms:
        a["_r"] = cb.residual(a, bm, bf)
    return arms


# ------------------------------------------------------------------------- Extended Data Table 1
def _unit_year(wb):
    """Publication year per publication-sex unit.

    The deposited table named publications by surname alone, so it carried two rows called "Yu"
    and two called "Mitchell" - different papers, a decade apart, indistinguishable in the column
    a reader would join on. The printed table has always said "Yu 1982" and "Yu 2019"; the file
    now says the same, so the two can be matched row for row.
    """
    idx, rows = (lambda ws: ({c: i for i, c in enumerate(list(ws.iter_rows(values_only=True))[0]) if c},
                             list(ws.iter_rows(values_only=True))[1:]))(wb["Baseline"])
    out = {}
    for r in rows:
        if r[idx["Intervention"]] is None:
            continue
        key = (str(r[idx["pubmed_id"]]), str(r[idx["gender"]]))
        year = str(r[idx["Year"]] or "").strip()
        if not year:
            continue
        if out.setdefault(key, year) != year:
            raise SystemExit(
                "Baseline gives two years for %s %s: %r and %r"
                % (key[0], key[1], out[key], year))
    return out


def _unit_species(wb):
    """Species per publication-sex unit, from the arms the unit is built from.

    A mouse benchmark calibrated partly on rats should say which units are which, and the
    deposited table could not: it named the publication and the ratio and left the reader to join
    on PubMed ID in the workbook. Arms of one unit must agree, and a disagreement raises rather
    than silently taking the first, because that would be a register error worth seeing.
    """
    idx, rows = (lambda ws: ({c: i for i, c in enumerate(list(ws.iter_rows(values_only=True))[0]) if c},
                             list(ws.iter_rows(values_only=True))[1:]))(wb["Baseline"])
    out = {}
    for r in rows:
        if r[idx["Intervention"]] is None:
            continue
        key = (str(r[idx["pubmed_id"]]), str(r[idx["gender"]]))
        name = str(r[idx["species"]] or "").strip()
        if not name:
            continue
        if out.setdefault(key, name) != name:
            raise SystemExit(
                "Baseline gives two species for %s %s: %r and %r"
                % (key[0], key[1], out[key], name))
    return out


def extended_data_1(wb):
    """Extended Data Table 1 as printed: the publication-sex units in calibration-sheet order,
    followed by the two sex medians and the mixed/pooled operational value."""
    units, bm, bf = cb.calibration(wb)
    species = _unit_species(wb)
    year = _unit_year(wb)
    # The unit's coordinates are published beside its ratio so that the through-origin slope in
    # Extended Data Table 3 can be recomputed from this table rather than only from the workbook.
    # Medians, matching the collapse the Methods describe: the ratio in the next column is the
    # median of the arm ratios, not the ratio of these two medians, and for a publication with
    # more than one arm the two differ.
    coords = _unit_coordinates(wb)
    header = ["publication", "sex", "pubmed_id", "species", "contributing_arms",
              "median_weight_loss_percent", "median_lifespan_change_percent",
              "paper_level_ratio", "role"]
    rows = []
    for u in units:
        w, l = coords.get((u["pmid"], u["sex"]), ("", ""))
        label = u["study"]
        stamp = year.get((u["pmid"], u["sex"]), "")
        if stamp and not label.endswith(stamp):
            label = f"{label} {stamp}"
        rows.append([label, u["sex"], u["pmid"], species.get((u["pmid"], u["sex"]), ""),
                     u["contributing_arms"], w, l, u["ratio"], "Benchmark input"])
    for sex, beta, label in (("Male", bm, "Primary male coefficient"),
                             ("Female", bf, "Primary female coefficient")):
        sub = [u for u in units if u["sex"] == sex]
        kinds = sorted({species.get((u["pmid"], u["sex"]), "") for u in sub} - {""})
        rows.append([f"{sex} median", sex, "", " and ".join(kinds),
                     f"{len(sub)} papers", "", "", beta, label])
    rows.append(["Mixed/pooled operational value", "Mixed/pooled", "", "", "Not applicable",
                 "", "", cb.beta_for("Mixed", bm, bf), "Primary for mixed/pooled arms"])
    return header, rows


# ------------------------------------------------------------------------- Figure 3b
def figure_3b(wb):
    _, bm, bf = cb.calibration(wb)
    arms = _eligible(wb, bm, bf)
    header = ["weight_reduction_bin", "n", "mean_raw_lifespan_gain_percent",
              "mean_residual_points", "at_or_below_n", "at_or_below_percent"]
    rows = []
    for label, keep in BINS:
        sub = [a for a in arms if keep(a["weight_change_percent"])]
        k = sum(1 for a in sub if a["_r"] <= 0)
        rows.append([label, len(sub),
                     float(np.mean([a["lifespan_change_percent"] for a in sub])),
                     float(np.mean([a["_r"] for a in sub])), k, 100 * k / len(sub)])
    k = sum(1 for a in arms if a["_r"] <= 0)
    rows.append(["All eligible", len(arms),
                 float(np.mean([a["lifespan_change_percent"] for a in arms])),
                 float(np.mean([a["_r"] for a in arms])), k, 100 * k / len(arms)])
    # Every weight-losing arm, whatever its lifespan change: the set that does not select on
    # the outcome.
    losing = [a for a in cb.sample(wb) if cb.is_weight_losing(a)]
    res = [cb.residual(a, bm, bf) for a in losing]
    k = sum(1 for r in res if r <= 0)
    rows.append(["All weight-losing, any lifespan change", len(losing),
                 float(np.mean([a["lifespan_change_percent"] for a in losing])),
                 float(np.mean(res)), k, 100 * k / len(losing)])
    return header, rows


def weight_loss_depth(wb):
    """Weight-loss bins for all weight-lowering experiments and for the positive-lifespan subset."""
    header, rows = figure_3b(wb)
    _, bm, bf = cb.calibration(wb)
    losing = [a for a in cb.sample(wb) if cb.is_weight_losing(a)]
    header = ["sample", *header]
    rows = [["Positive lifespan change", *row] for row in rows[:-1]]
    for label, keep in [*BINS, ("All weight-lowering", lambda w: w < 0)]:
        group = [a for a in losing if keep(a["weight_change_percent"])]
        residuals = [cb.residual(a, bm, bf) for a in group]
        n = len(group)
        at_or_below = sum(r <= 0 for r in residuals)
        rows.append(["Any lifespan change", label, n,
                     statistics.mean(a["lifespan_change_percent"] for a in group),
                     statistics.mean(residuals), at_or_below, 100 * at_or_below / n])
    return header, rows


# ------------------------------------------------------------------------- Extended Data Table 4
def extended_data_4(wb):
    def sex(a):
        return str(a["gender"]).strip()

    strata = [
        ("All positive-lifespan arms", lambda a: True),
        ("Female", lambda a: sex(a) == "Female"),
        ("Male", lambda a: sex(a) == "Male"),
        ("Non-ITP", lambda a: not cb.is_itp(a)),
        ("ITP", lambda a: cb.is_itp(a)),
        ("Non-ITP female", lambda a: not cb.is_itp(a) and sex(a) == "Female"),
        ("Non-ITP male", lambda a: not cb.is_itp(a) and sex(a) == "Male"),
        ("ITP female", lambda a: cb.is_itp(a) and sex(a) == "Female"),
        ("ITP male", lambda a: cb.is_itp(a) and sex(a) == "Male"),
    ]
    arms = [a for a in cb.sample(wb)
            if cb.is_drugage(a)
            and isinstance(a["lifespan_change_percent"], (int, float))
            and a["lifespan_change_percent"] > 0
            and isinstance(a["weight_change_percent"], (int, float))]
    header = ["stratum", "n", "pearson_r", "pearson_p", "spearman_rho", "spearman_p"]
    rows = []
    for name, keep in strata:
        sub = [a for a in arms if keep(a)]
        st = cb.correlate([a["weight_change_percent"] for a in sub],
                          [a["lifespan_change_percent"] for a in sub])
        rows.append([name, st["n"], st["pearson"], st["p_pearson"],
                     st["spearman"], st["p_spearman"]])
    return header, rows


# ------------------------------------------------------------------------- Figure 4
def figure_4(wb):
    """ITP residuals by sex: every ITP arm, then the interventions of itp_groups, ordered by mean
    male residual."""
    _, bm, bf = cb.calibration(wb)
    arms = [a for a in cb.sample(wb)
            if cb.is_itp(a)
            and isinstance(a["lifespan_change_percent"], (int, float))
            and isinstance(a["weight_change_percent"], (int, float))]
    for a in arms:
        a["_r"] = cb.residual(a, bm, bf)

    header = ["intervention", "male_arms", "male_mean_residual", "male_at_or_below_n",
              "male_at_or_below_percent", "female_arms", "female_mean_residual",
              "female_at_or_below_n", "female_at_or_below_percent"]

    def row(label, subset):
        out = [label]
        for sex in ("Male", "Female"):
            g = [a for a in subset if str(a["gender"]).strip() == sex]
            if not g:
                out += ["", "", "", ""]
                continue
            k = sum(1 for a in g if a["_r"] <= 0)
            out += [len(g), float(np.mean([a["_r"] for a in g])), k, 100 * k / len(g)]
        return out

    shown = [row(name, [a for a in arms if str(a["_group"]) == name]) for name in itp_groups(wb)]
    return header, [row("All ITP arms", arms)] + sorted(shown, key=lambda r: (-r[2], r[0]))


# ------------------------------------------------------------------------- Extended Data Table 5
def extended_data_5(wb):
    _, bm, bf = cb.calibration(wb)
    groups = defaultdict(list)
    for a in cb.sample(wb):
        if isinstance(a["lifespan_change_percent"], (int, float)) and \
           isinstance(a["weight_change_percent"], (int, float)):
            a["_r"] = cb.residual(a, bm, bf)
            groups[str(a["_group"])].append(a)
    # The CR-associated component is carried explicitly so a reader can check the arithmetic of
    # the row: residual = mean lifespan change - CR-associated component. Without it the column
    # can only be reproduced by knowing which of the three coefficients each intervention's arms
    # attracted, which is a property of their sexes and is not otherwise in the table.
    header = ["intervention", "experiments", "mean_lifespan_change_percent",
              "mean_weight_change_percent", "mean_cr_associated_component_points",
              "mean_residual_points", "verdict", "evidence_base", "evidence_note"]
    rows = []
    for selected in read_selection("extended_data_4_interventions.csv"):
        name = selected["intervention"]
        if name not in groups:
            raise SystemExit(f"Extended Data Table 4: no experiments named {name!r} in the workbook")
        g = groups[name]
        r = float(np.mean([a["_r"] for a in g]))
        component = float(np.mean([
            cb.beta_for(a["gender"], bm, bf) * max(0.0, -float(a["weight_change_percent"]))
            for a in g]))
        publications = len({str(a["pubmed_id"]) for a in g})
        if any(cb.is_itp(a) for a in g):
            evidence = "Coordinated multi-site ITP"
        else:
            evidence = "Multiple publications" if publications > 1 else "Single publication"
        rows.append([name, len(g),
                     float(np.mean([a["lifespan_change_percent"] for a in g])),
                     float(np.mean([a["weight_change_percent"] for a in g])),
                     component, r, cb.classify(r), evidence, selected["evidence_note"]])
    return header, rows


# ------------------------------------------------------------------------- ITP interventions
def itp_groups(wb):
    """ITP arms of each ITP intervention with a significant lifespan increase.

    An intervention enters if at least one of its ITP arms carries DrugAge's significance flag
    together with a positive lifespan change.
    """
    groups = defaultdict(list)
    for a in cb.sample(wb):
        if cb.is_itp(a) and isinstance(a["lifespan_change_percent"], (int, float)) and \
           isinstance(a["weight_change_percent"], (int, float)):
            groups[str(a["_group"])].append(a)
    kept = {name: g for name, g in groups.items()
            if any(str(a.get("lifespan_significance") or "").strip() == "S"
                   and a["lifespan_change_percent"] > 0 for a in g)}
    if not kept:
        raise SystemExit("no ITP intervention carries a significant lifespan increase; "
                         "the Sample sheet may lack its lifespan_significance column")
    return kept


def itp_interventions(wb):
    """Source data for the pooled ITP figure.

    Means over the ITP arms of each intervention of itp_groups with both sexes pooled, from the
    largest observed lifespan change down.
    """
    _, bm, bf = cb.calibration(wb)
    header = ["intervention", "itp_arms", "mean_lifespan_change_percent",
              "mean_weight_change_percent", "mean_cr_associated_component_points",
              "mean_residual_points"]
    rows = []
    for name, g in itp_groups(wb).items():
        rows.append([name, len(g),
                     float(np.mean([a["lifespan_change_percent"] for a in g])),
                     float(np.mean([a["weight_change_percent"] for a in g])),
                     float(np.mean([cb.beta_for(a["gender"], bm, bf)
                                    * max(0.0, -float(a["weight_change_percent"])) for a in g])),
                     float(np.mean([cb.residual(a, bm, bf) for a in g]))])
    rows.sort(key=lambda r: (-r[2], r[0]))
    return header, rows


def interventions_by_replication(wb):
    """Interventions with a significant lifespan increase, by their evidence base.

    An intervention enters if at least one experiment has a positive lifespan change flagged
    as significant in DrugAge. ITP interventions and interventions in more than one publication
    are grouped together. Means use all experiments for each intervention.
    """
    _, bm, bf = cb.calibration(wb)
    header = ["intervention", "itp_or_multiple_publications", "itp_experiments", "publications", "experiments",
              "mean_lifespan_change_percent", "mean_weight_change_percent",
              "mean_cr_associated_component_points", "mean_residual_points"]
    groups = defaultdict(list)
    for a in cb.sample(wb):
        groups[str(a["_group"])].append(a)
    rows = []
    for name, g in groups.items():
        if not any(str(a.get("lifespan_significance") or "").strip() == "S"
                   and a["lifespan_change_percent"] > 0 for a in g):
            continue
        itp = sum(1 for a in g if cb.is_itp(a))
        publications = len({str(a["pubmed_id"]) for a in g})
        rows.append([name, "yes" if itp or publications > 1 else "no", itp, publications, len(g),
                     float(np.mean([a["lifespan_change_percent"] for a in g])),
                     float(np.mean([a["weight_change_percent"] for a in g])),
                     float(np.mean([cb.beta_for(a["gender"], bm, bf)
                                    * max(0.0, -float(a["weight_change_percent"])) for a in g])),
                     float(np.mean([cb.residual(a, bm, bf) for a in g]))])
    rows.sort(key=lambda r: (r[1] != "yes", -r[5], r[0]))
    return header, rows


# ------------------------------------------------------- calibration coordinates
def _unit_coordinates(wb):
    """Each publication-sex unit as one (weight loss, lifespan gain) point.

    The medians of the unit's arm weight losses and lifespan changes, from the Baseline sheet,
    keyed by (PubMed ID, sex). Only arms that enter a ratio count: a numeric lifespan change
    and a strictly negative weight change.
    """
    idx, rows = cb._records(wb[cb.BASELINE_SHEET])
    groups = defaultdict(list)
    for r in rows:
        rec = {k: r[i] for k, i in idx.items()}
        sex = str(rec.get("gender") or "").strip().title()
        L, W = rec.get("lifespan_change_percent"), rec.get("weight_change_percent")
        if rec.get("pubmed_id") is None or sex not in ("Male", "Female"):
            continue
        if not cb._num(L) or not cb._num(W) or float(W) >= 0:
            continue
        groups[(str(rec["pubmed_id"]), sex)].append((abs(float(W)), float(L)))
    return {k: (statistics.median([w for w, _ in v]), statistics.median([l for _, l in v]))
            for k, v in groups.items()}


def _coordinates_by_sex(wb):
    """The same points grouped by sex, which is what a fit over the units needs."""
    units, _, _ = cb.calibration(wb)
    coords = _unit_coordinates(wb)
    out = defaultdict(list)
    for u in units:
        out[u["sex"]].append(coords[(u["pmid"], u["sex"])])
    return out


def _through_origin(points):
    """Least-squares slope with the intercept fixed at zero."""
    return sum(w * l for w, l in points) / sum(w * w for w, _ in points)


def _at_or_below(arms, bm, bf, keep=cb.is_eligible):
    chosen = [a for a in arms if keep(a)]
    return 100.0 * sum(cb.residual(a, bm, bf) <= 0 for a in chosen) / len(chosen)


def _include_short_controls(wb, experiments):
    by_name = {str(a["Intervention"]).strip().casefold(): a["_group"] for a in experiments}
    columns, rows = cb._records(wb["Application exclusions"])
    added = []
    for row in rows:
        record = {key: row[index] for key, index in columns.items()}
        name = record["Intervention"]
        if name:
            record["_group"] = by_name.get(str(name).strip().casefold(), name)
            added.append(record)
    return experiments + added


def _sensitivity_row(label, experiments, male, female, mixed):
    positive = [a for a in experiments if a["lifespan_change_percent"] > 0]
    correlation = cb.correlate([a["weight_change_percent"] for a in positive],
                               [a["lifespan_change_percent"] for a in positive])
    by_intervention = defaultdict(list)
    for a in experiments:
        by_intervention[a["_group"]].append(cb.residual(a, male, female, beta_mixed=mixed))
    exceeding = sorted(name for name, residuals in by_intervention.items()
                       if statistics.mean(residuals) > 5)
    row = [label, male, female, mixed]
    for keep in (cb.is_weight_losing, cb.is_eligible):
        chosen = [a for a in experiments if keep(a)]
        n = len(chosen)
        count = sum(cb.residual(a, male, female, beta_mixed=mixed) <= 0 for a in chosen)
        row.extend([n, count, 100 * count / n])
    return [*row, len(positive), correlation["pearson"], len(by_intervention),
            len(exceeding), "; ".join(exceeding)]


# ------------------------------------------------------- Extended Data Table 3
def extended_data_3(wb):
    """Recompute the headline for alternative calibrations and without the control-lifespan floor."""
    units, bm, bf = cb.calibration(wb)
    arms = cb.sample(wb)
    species = _unit_species(wb)
    by_sex = _coordinates_by_sex(wb)

    def ratios(sex, keep=lambda u: True):
        return [u["ratio"] for u in units if u["sex"] == sex and keep(u)]

    mouse = lambda u: species.get((u["pmid"], u["sex"]), "") == "Mus musculus"
    if any(species.get((u["pmid"], u["sex"]), "") == "" for u in units):
        raise SystemExit("Extended Data Table 3: a calibration unit has no species on Baseline")
    raw = [
        ("Paper median (primary)",
         statistics.median(ratios("Male")), statistics.median(ratios("Female"))),
        ("Through-origin slope",
         _through_origin(by_sex["Male"]), _through_origin(by_sex["Female"])),
        ("Mean of paper ratios",
         statistics.mean(ratios("Male")), statistics.mean(ratios("Female"))),
        ("Paper median, mouse-only calibration",
         statistics.median(ratios("Male", mouse)), statistics.median(ratios("Female", mouse))),
    ]
    header = ["benchmark_summary", "male_coefficient", "female_coefficient",
              "mixed_pooled_coefficient", "weight_lowering_n", "weight_lowering_at_or_below_n",
              "weight_lowering_at_or_below_percent", "positive_lifespan_weight_lowering_n",
              "positive_lifespan_weight_lowering_at_or_below_n",
              "positive_lifespan_weight_lowering_at_or_below_percent",
              "positive_lifespan_experiments_n", "positive_lifespan_pearson_r",
              "interventions_n", "interventions_exceeding_five_points_n",
              "interventions_exceeding_five_points"]
    rows = []
    for label, m, f in raw:
        m2, f2 = cb.round_half_up(m, 2), cb.round_half_up(f, 2)
        rows.append(_sensitivity_row(label, arms, m2, f2, cb.round_half_up((m + f) / 2.0, 2)))
    rows.append(_sensitivity_row("Paper median, including controls below 500 days",
                                 _include_short_controls(wb, arms), bm, bf, cb.beta_for("Mixed", bm, bf)))
    return header, rows


# ------------------------------------------------------- Extended Data Table 2
def extended_data_2(wb, reps=cb.BOOTSTRAP_REPS, seed=cb.BOOTSTRAP_SEED):
    """Calibration bootstrap; percentiles depend on the seed."""
    import bootstrap_calibration as bc
    _, bm, bf = cb.calibration(wb)
    cal = bc.read_calibration(wb)
    L, W, sex = bc.read_application_sample(wb)
    res = bc.bootstrap(cal["male"], cal["female"], L, W, sex, reps=reps, seed=seed)
    res["at_or_below_weight_losing"] = bc.propagate(
        res, *bc.read_application_sample(wb, positive_only=False))
    header = ["quantity", "point_estimate", "bootstrap_median", "p2_5", "p97_5"]
    rows = []
    for label, point, key in (("Male coefficient", bm, "beta_male"),
                              ("Female coefficient", bf, "beta_female"),
                              ("Weight-lowering experiments at or below benchmark (%)",
                               _at_or_below(cb.sample(wb), bm, bf, cb.is_weight_losing),
                               "at_or_below_weight_losing"),
                              ("Positive-lifespan weight-lowering experiments at or below benchmark (%)",
                               _at_or_below(cb.sample(wb), bm, bf), "at_or_below")):
        lo, md, hi = bc.pct(res[key])
        rows.append([label, point, float(md), float(lo), float(hi)])
    return header, rows


# ------------------------------------------------------- Extended Data Table 6
def extended_data_6(wb):
    """The non-CR dietary comparators, with the benchmark residual for each row.

    The rows are named in ../config/extended_data_5_comparators.csv by intervention, sex and
    PubMed ID, and are read from the 'Dietary comparators' sheet. A row marked "study median"
    collapses every matching arm of one publication as the calibration does: the medians of the
    arm lifespan changes, weight changes and residuals, with the range of the arm residuals.
    """
    _, bm, bf = cb.calibration(wb)
    arms = cb.comparators(wb)
    header = ["intervention", "sex", "pubmed_id", "species", "experiments", "lifespan_change_percent",
              "weight_change_percent", "residual_points", "residual_min", "residual_max"]
    rows, used = [], 0
    with open(CONFIG / "extended_data_5_comparators.csv", newline="", encoding="utf-8") as fh:
        specs = list(csv.DictReader(fh))
    for spec in specs:
        hits = [a for a in arms
                if str(a["Intervention"]) == spec["intervention"]
                and str(a["gender"]) == spec["sex"]
                and str(a["pubmed_id"]).split(".")[0] == spec["pubmed_id"]]
        collapse = spec["summary"] == "study median"
        if not hits or (len(hits) != 1 and not collapse):
            raise SystemExit(
                "Extended Data Table 5: %d rows match %r (%s, PMID %s)"
                % (len(hits), spec["intervention"], spec["sex"], spec["pubmed_id"]))
        used += len(hits)
        res = [cb.residual(a, bm, bf) for a in hits]
        a = hits[0]
        rows.append([a["Intervention"], a["gender"], a["pubmed_id"], a["species"], len(hits),
                     statistics.median(float(h["lifespan_change_percent"]) for h in hits),
                     statistics.median(float(h["weight_change_percent"]) for h in hits),
                     statistics.median(res),
                     min(res) if collapse else "", max(res) if collapse else ""])
    if used != len(arms):
        raise SystemExit("Extended Data Table 5: %d of %d comparator rows are named in the configuration"
                         % (used, len(arms)))
    return header, rows


BUILDERS = {
    "extended_data_2_bootstrap": extended_data_2,
    "extended_data_1_cr_calibration": extended_data_1,
    "figure_4_weight_loss_depth": weight_loss_depth,
    "figure_4_drugage_correlations": extended_data_4,
    "itp_sex_residuals": figure_4,
    "extended_data_4_selected_interventions": extended_data_5,
    "extended_data_3_headline_sensitivity": extended_data_3,
    "extended_data_5_dietary_comparators": extended_data_6,
    "interventions_by_replication": interventions_by_replication,
}
