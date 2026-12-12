#!/usr/bin/env python3
"""Summarize endolysin retention and marker detection across prophage completeness."""

from argparse import ArgumentParser
from math import exp, floor, log, log1p, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.ndimage import gaussian_filter1d
from scipy.special import betaln
from scipy.stats import linregress, t

ROOT = Path(__file__).resolve().parents[2]
MARKERS = [
    "intact_endolysin", "major_head", "terL", "transcriptional_repressor",
    "integrase", "replication_helicase",
]


def read_cohort(path):
    df = pd.read_csv(path, sep="\t", keep_default_na=False)
    ids = df["prophage_id"].str.strip()
    if ids.eq("").any() or ids.duplicated().any():
        raise ValueError("Expected one record per prophage.")
    if not df[MARKERS].isin([0, 1]).all().all():
        raise ValueError("Marker calls must be 0 or 1.")
    df["length_kb"] = pd.to_numeric(df["length_bp"]) / 1000
    df["checkv_completeness_pct"] = pd.to_numeric(df["checkv_completeness_pct"])
    if not (np.isfinite(df.length_kb) & df.length_kb.gt(0)).all():
        raise ValueError("Prophage lengths must be finite and positive.")
    if not df.checkv_completeness_pct.between(0, 100).all():
        raise ValueError("CheckV completeness must be between 0 and 100.")
    return df


def summarize(df):
    """Use the full cohort for medians and the plotted ranges for densities."""
    rows, profiles = [], []
    for state, group in df.groupby("intact_endolysin", sort=False):
        rows.append(dict(intact_endolysin=state, n=len(group), percent=100*len(group)/len(df),
                         median_length_kb=group.length_kb.median(),
                         median_completeness_pct=group.checkv_completeness_pct.median()))
        for variable in ("length_kb", "checkv_completeness_pct"):
            shown = group.loc[group[variable].between(0, 100), variable]
            hist, edges = np.histogram(shown, bins=300, range=(0, 100), density=True)
            profiles.append(pd.DataFrame(dict(
                intact_endolysin=state, variable=variable, n_displayed=len(shown),
                x=(edges[:-1] + edges[1:]) / 2,
                density=gaussian_filter1d(hist, sigma=2, mode="reflect"))))
    return pd.DataFrame(rows), pd.concat(profiles, ignore_index=True)


def log_p_two_sided(r, n):
    """Log of the two-sided slope-test P value for simple linear regression.

    The t test gives I_z(a, 1/2) with z = 1 - r^2 and a = (n - 2)/2.
    Substitute u = z exp(-s/a) in the incomplete beta integral. Factoring
    out z^a before integration keeps very small probabilities representable.
    """
    a = (n - 2) / 2
    z = 1 - r*r

    def integrand(s):
        return exp(-s) / sqrt(1 - z*exp(-s/a))

    integral, _ = quad(integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12)
    return a*log1p(-r*r) - log(a) - betaln(a, 0.5) + log(integral)


def adjust_bh(log_p):
    """Apply the Benjamini–Hochberg correction in log space."""
    order = np.argsort(log_p)
    ranked = log_p[order] + np.log(len(order) / np.arange(1, len(order) + 1))
    adjusted = np.empty_like(ranked)
    adjusted[order] = np.minimum(0, np.minimum.accumulate(ranked[::-1])[::-1])
    return adjusted


def scientific(log_p):
    """Format small probabilities directly from their logarithms."""
    power = floor(log_p / log(10))
    mantissa = round(exp(log_p - power*log(10)), 7)
    if mantissa >= 10:
        mantissa, power = 1, power + 1
    return f"{mantissa:.7f}e{power:+d}"


def marker_retention(df):
    eligible = df.loc[df.length_kb.le(100)]
    x = eligible.checkv_completeness_pct.to_numpy(dtype=float)
    n = len(x)
    bins = np.minimum(99, np.floor(x).astype(int))
    grid = np.linspace(0, 100, 401)
    leverage = 1/n + (grid - x.mean())**2 / np.sum((x - x.mean())**2)
    critical = t.ppf(0.975, n - 2)
    models, points, curves, log_p = [], [], [], []
    for marker in MARKERS:
        y = 100 * eligible[marker].to_numpy(dtype=float)
        fit = linregress(x, y)
        models.append(dict(marker=marker, n=n, beta=fit.slope,
                           intercept=fit.intercept, r=fit.rvalue))
        log_p.append(log_p_two_sided(fit.rvalue, n))

        fitted = fit.intercept + fit.slope * grid
        resid = y - (fit.intercept + fit.slope * x)
        half_width = critical * np.sqrt(np.dot(resid, resid) / (n - 2) * leverage)
        curves.append(pd.DataFrame(dict(marker=marker, completeness_pct=grid,
                                        fitted_pct=fitted, ci95_low=fitted-half_width,
                                        ci95_high=fitted+half_width)))

        # One-percentage-point bins summarize the observations for display.
        local = pd.DataFrame(dict(bin_start=bins, x=x, y=y)).groupby("bin_start").agg(
            n=("y", "size"), mean_completeness_pct=("x", "mean"), retention_pct=("y", "mean"))
        local.insert(0, "marker", marker)
        points.append(local.loc[local.n >= 30].reset_index())

    stats = pd.DataFrame(models)
    for key, values in [("p", np.asarray(log_p)), ("p_adj_bh", adjust_bh(np.asarray(log_p)))]:
        stats[key] = [scientific(value) for value in values]
        stats["log10_" + key] = values / log(10)
    return stats.sort_values("beta", ascending=False), pd.concat(points), pd.concat(curves)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/prophage_retention/prophage_retention.tsv.gz")
    parser.add_argument("--out", type=Path, default=ROOT / "results/prophage_retention")
    args = parser.parse_args()
    cohort = read_cohort(args.input)
    summary, densities = summarize(cohort)
    stats, points, curves = marker_retention(cohort)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, table in [("endolysin_status", summary), ("density_profiles", densities),
                        ("marker_regression", stats), ("marker_bins", points),
                        ("marker_fits", curves)]:
        table.to_csv(args.out / f"{name}.tsv", sep="\t", index=False, float_format="%.15g")
    print(summary.to_string(index=False))
    print(stats[["marker", "n", "beta", "r", "p_adj_bh"]].to_string(index=False))
    print(f"Results written to {args.out}")


if __name__ == "__main__":
    main()
