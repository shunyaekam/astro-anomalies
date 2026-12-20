#!/usr/bin/env python3
"""Plot the Spitzer reference-clock audit and echo sensitivity."""

import argparse
import csv
from datetime import datetime, timedelta
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np


def rows(directory, name):
    with (directory / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def observation_date(mjd):
    return (datetime(1858, 11, 17) + timedelta(days=float(mjd))).strftime("%Y-%m-%d")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    directory = args.results
    proof = rows(directory, "synchronized_light_curves.csv")
    summary = rows(directory, "reference_reconstruction_summary.csv")
    injections = rows(directory, "injection_recovery.csv")
    lag_scan = rows(directory, "lag_scan.csv")

    blue, orange, green, ink, grid = "#125872", "#B34721", "#3F7353", "#16252F", "#DCE6EB"
    plt.rcParams.update({
        "font.size": 10.5, "text.color": ink, "axes.labelcolor": ink,
        "axes.titlecolor": ink, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#8BA1AD", "xtick.color": ink, "ytick.color": ink,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.6), layout="constrained")
    fig.suptitle("A timing error in archival Spitzer data for Sagittarius A*", fontsize=18, weight="bold")
    for ax in axes.flat:
        ax.grid(color=grid, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)

    ax = axes[0, 0]
    published = np.array([float(row["published_minute_center"]) for row in proof])/60
    original = np.array([float(row["published_reference_true_hmjd"])-float(row["epoch_hmjd"])
                         for row in proof])*24
    ax.plot([0, 24], [0, 24], "--", color="#71838C", label="Correctly aligned clocks")
    ax.scatter(published[::6], original[::6], s=5, color=orange, rasterized=True,
               label="Exact matches across five visits")
    ax.annotate("~3.4 h of readings span\n~24 h in the table", xy=(23.35, 3.25), xytext=(13, 8),
                arrowprops={"arrowstyle": "-", "color": orange}, color=orange)
    ax.set(xlim=(0, 25), ylim=(0, 25), xlabel="Elapsed time on 2021 table (h)",
           ylabel="Elapsed time of original sample (h)")
    ax.set_title("A  Reference-pixel timestamps", loc="left", weight="bold")
    ax.legend(frameon=False, loc="upper left", fontsize=9)

    ax = axes[0, 1]
    date_keys = list(dict.fromkeys(row["epoch"] for row in summary))
    target_release, corrected = [], []
    for date in date_keys:
        pair = [row for row in summary if row["epoch"] == date]
        target_release.append(np.mean([float(row["published_rho"]) for row in pair]))
        corrected.append(np.mean([float(row["synchronized_rho"]) for row in pair]))
    x = np.arange(len(date_keys))
    ax.axhline(0, color="#71838C", linewidth=0.9)
    ax.bar(x-0.17, target_release, 0.34, color=orange, label="As published")
    ax.bar(x+0.17, corrected, 0.34, color=blue, label="Synchronized reference")
    ax.set_ylim(-0.082, 0.145)
    ax.set_xticks(x, [observation_date(date)[2:].replace("-", "/") for date in date_keys])
    ax.set(ylabel="Correlation of minute-to-minute changes")
    ax.set_title("B  Target and reference pixel", loc="left", weight="bold")
    ax.legend(frameon=False, fontsize=9, loc="upper left")

    ax = axes[1, 0]
    lags = [float(row["lag_min"]) for row in lag_scan]
    for column, label, color in (
        ("30-second_bins_z", "30-second cadence", orange),
        ("30-second_/_reference-shaped_noise_z", "30 s, reference-shaped noise", green),
        ("primary_z", "One-minute cadence", blue),
    ):
        ax.plot(lags, [float(row[column]) for row in lag_scan], label=label,
                color=color, linewidth=1.7)
    ax.axhline(0, color="#71838C", linewidth=0.9)
    ax.set(xlim=(2.9, 16), ylim=(-3.1, 3.7), xlabel="Candidate echo delay (min)",
           ylabel="Standardized echo score")
    ax.set_xticks((3, 5, 7, 9, 11, 13, 15))
    ax.set_title("C  Candidate weakens under noise controls", loc="left", weight="bold")
    ax.legend(frameon=False, loc="upper right", fontsize=9)

    ax = axes[1, 1]
    for lag, color, marker in ((5, blue, "o"), (9, orange, "s"), (13, green, "^")):
        subset = [row for row in injections if float(row["lag_min"]) == lag]
        ax.plot([float(row["injected_flux_ratio"]) for row in subset],
                [float(row["recovery_fraction"]) for row in subset],
                color=color, marker=marker, markersize=5, linewidth=1.7, label=f"{lag} min delay")
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set(xlim=(0.03, 0.46), ylim=(0, 1.06), xlabel="Injected echo relative to direct flux",
           ylabel="Trial recovery rate")
    ax.set_title("D  Sensitivity of the one-minute search", loc="left", weight="bold")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    fig.savefig(directory / "archive_findings.png", dpi=175)


if __name__ == "__main__":
    main()
