#!/usr/bin/env python3
"""Plot held-out shape comparisons for the two Webb visits."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sgra_jwst_color import color_response, prepare


def selected(path, visit):
    with path.open(newline="") as stream:
        return [
            row for row in csv.DictReader(stream)
            if row["visit"] == str(visit) and row["aperture"] == "nominal"
            and row["holdout_min"] == "50" and row["allow_lag"] == "True"
            and row["long_wave_channel"] == "early_mean"
        ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    directory = args.results
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    fig.suptitle("Webb sees a change of color across Sagittarius A* flares", fontsize=17, weight="bold")
    colors = {"sharp_break": "#BA4C2C", "smooth_bend": "#12647C",
              "constant_color": "#5E6C74"}
    labels = {"sharp_break": "Sharp break", "smooth_bend": "Smooth transition",
              "constant_color": "Constant color"}
    for visit, day in ((1, "April 5, 2024"), (2, "April 7, 2024")):
        data, folds = [selected(directory / path, visit) for path in
                       ("color_model_summary.csv", "color_model_heldout_blocks.csv")]
        time, y, predict, center, scale = prepare(directory / f"visit_{visit}_lightcurve.csv", "nominal", 0)
        use = next(row for row in data if row["model"] == "smooth_bend")
        x = predict(time-float(use["lag_s"]))
        grid = np.linspace(np.min(x), np.max(x), 400)
        ax = axes[0, visit-1]
        ax.scatter(x*scale[0]+center[0], y*scale[1]+center[1], s=7, alpha=0.24,
                   color="#455665", label="Webb measurements")
        for row in data:
            model = row["model"]
            if model not in colors:
                continue
            parameters = np.fromstring(row["parameters"], sep=" ")
            values = color_response(model, grid, parameters)*scale[1]+center[1]
            ax.plot(grid*scale[0]+center[0], values, color=colors[model],
                    label=labels[model], linewidth=1.6)
        ax.set_title(day, loc="left", weight="bold")
        ax.set(xlabel="2.1 µm aperture flux (mJy)", ylabel="4.8 µm aperture flux (approx. mJy)")
        ax.legend(frameon=False, fontsize=8.5)

        ax = axes[1, visit-1]
        sharp = [row for row in folds if row["model"] == "sharp_break"]
        smooth = [row for row in folds if row["model"] == "smooth_bend"]
        time = [float(row["start_hour"]) for row in sharp]
        contrast = [(np.sqrt(float(b["sqerror"])/float(a["sqerror"]))-1)*100
                    for a, b in zip(sharp, smooth, strict=True)]
        ax.axhline(0, color="#5E6C74", linewidth=0.8)
        ax.bar(time, contrast, width=0.68,
               color=[colors["sharp_break"] if value >= 0 else colors["smooth_bend"] for value in contrast])
        ax.set_title("Prediction on held-out 50-minute blocks", loc="left", fontsize=10, weight="bold")
        ax.set(xlabel="Hours since observation began", ylabel="Smooth model prediction error\nrelative to sharp break (%)")
    bottom = [ax.get_ylim() for ax in axes[1]]
    for ax in axes[1]:
        ax.set_ylim(min(pair[0] for pair in bottom), max(pair[1] for pair in bottom))
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#DFE8EB", linewidth=0.7)
        ax.set_axisbelow(True)
    fig.savefig(directory / "webb_color_test.png", dpi=175)


if __name__ == "__main__":
    main()
