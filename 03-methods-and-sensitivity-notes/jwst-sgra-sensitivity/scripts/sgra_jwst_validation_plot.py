#!/usr/bin/env python3
"""Plot brightness coverage and prediction error for held-out flare episodes."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(directory):
    with (directory / "flare_holdout_episodes.csv").open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream)
                if row["aperture"] == "nominal" and row["channel"] == "early_mean"
                and row["allow_lag"] == "True" and row["prominence_fraction"] == "0.25"]
    groups = {}
    for row in rows:
        groups.setdefault((row["visit"], int(row["episode"])), {})[row["model"]] = row
    labels, count, inside, all_error, in_error = [], [], [], [], []
    for (visit, episode), models in sorted(groups.items()):
        sharp, bend = models["sharp_break"], models["smooth_bend"]
        labels.append(f"{visit[5:]}  ·  flare {episode}")
        count.append(int(sharp["samples"]))
        inside.append(int(sharp["in_range"]))
        all_error.append((1-np.sqrt(float(bend["sq_error"])/float(sharp["sq_error"])))*100)
        in_error.append((1-np.sqrt(float(bend["sq_error_in_range"])/float(sharp["sq_error_in_range"])))*100)

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5), sharey=True, layout="constrained")
    fig.suptitle("Holding out entire Sagittarius A* flare episodes", fontsize=16, weight="bold")
    positions = np.arange(len(labels))
    width = np.array(inside)/count*100
    blue, orange = "#0B697F", "#B64B2B"
    axes[0].barh(positions, np.full(len(labels), 100), color="#EDF1F3", height=.65)
    axes[0].barh(positions, width, color=blue, height=.65)
    for y, n, m, w in zip(positions, inside, count, width, strict=True):
        axes[0].text(w-3 if w > 32 else w+3, y, f"{n}/{m}", va="center",
                     ha="right" if w > 32 else "left", color="white" if w > 32 else "#293941")
    axes[0].set(yticks=positions, yticklabels=labels, xlim=(0, 100),
                xlabel="Samples inside training brightness range (%)")
    axes[0].invert_yaxis()
    axes[1].axvline(0, color="#9EABB1", linewidth=1)
    axes[1].scatter(all_error, positions, facecolors="none", edgecolors=orange,
                    s=43, label="All held-out samples")
    axes[1].scatter(in_error, positions, color=blue, s=24, label="Within training range")
    axes[1].set(xlabel="Lower error for smooth model (%)")
    axes[1].legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 1.02), fontsize=9)
    for ax in axes:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", color="#DEE8ED", linewidth=.7)
        ax.set_axisbelow(True)
    fig.savefig(directory / "flare_holdout_validation.png", dpi=180)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    plot(parser.parse_args().directory)
