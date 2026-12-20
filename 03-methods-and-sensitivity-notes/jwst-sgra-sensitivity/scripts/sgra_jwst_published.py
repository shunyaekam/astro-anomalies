#!/usr/bin/env python3
"""Recover the authors' photometry from the vector markers in Figure 3."""

import argparse
from pathlib import Path
import tarfile

import numpy as np
import pymupdf
from scipy.interpolate import PchipInterpolator

from sgra_jwst_color import blocked_folds, fit, save_csv
from sgra_jwst_validate import MODELS, flare_trials_prepared


PANELS = {
    "F3a": (
        ("2023-04-13", 6, 0, 10, 456, 46.066),
        ("2023-04-16", 6, 0, 15, 380, 46.066),
        ("2023-04-18", 6, 1, 3.5, 432, 46.066),
        ("2023-09-22", 3, 0, 10, 429, 25.135),
    ),
    "F3b": (
        ("2024-03-21", 6, 0, 12, 1250, 18.241),
        ("2024-04-05", 6, 0, 25, 1825, 18.241),
        ("2024-04-07", 6, 0, 40, 1825, 18.241),
    ),
}


def axes_and_points(page, prefix):
    drawings = page.get_drawings()
    black = [path["items"][0][1:] for path in drawings
             if path["type"] == "s" and path["color"] == (0, 0, 0)
             and len(path["items"]) == 1 and path["items"][0][0] == "l"]
    frames = [(a.x, b.x, a.y) for a, b in black if abs(a.y-b.y) < .01 and b.x-a.x > 300]
    left, right = frames[0][:2]
    edges = sorted({round(y, 4) for _, _, y in frames})
    base = edges[-1]
    xticks = sorted({round(a.x, 4) for a, b in black
                     if abs(a.x-b.x) < .01 and 2 < abs(a.y-b.y) < 3
                     and min(abs(a.y-base), abs(b.y-base)) < .01})
    if len(xticks) != (7 if prefix == "F3a" else 5):
        raise ValueError(f"Unexpected time ticks for {prefix}")
    colors = ((0., .615234, 1.), (1., 0., 0.))
    bands = [[], []]
    for item in drawings:
        if item["type"] != "f" or len(item["items"]) != 20:
            continue
        rect = item["rect"]
        x, y = (rect.x0+rect.x1)/2, (rect.y0+rect.y1)/2
        if left < x < right:
            for band, color in zip(bands, colors, strict=True):
                if np.allclose(item["fill"], color, atol=1e-5):
                    band.append((x, y))
    return edges, np.array(xticks), bands


def recover(archive, output):
    nights = {}
    with tarfile.open(archive, "r:gz") as source:
        for prefix, panels in PANELS.items():
            member = next(name for name in source.getnames() if name.startswith(prefix+"_"))
            with pymupdf.open(stream=source.extractfile(member).read(), filetype="pdf") as doc:
                edges, ticks, bands = axes_and_points(doc[0], prefix)
            for i, (date, first_hour, bottom_flux, top_flux, expected, cadence) in enumerate(panels):
                top, bottom = edges[i:i+2]
                step = 1 if prefix == "F3a" else 2
                transform = np.polyfit(ticks, first_hour+step*np.arange(len(ticks)), 1)
                pairs = []
                for j, band in enumerate(bands):
                    selected = sorted((x, y) for x, y in band if top < y < bottom)
                    should_have = 0 if j == 1 and date == "2023-04-18" else expected
                    if len(selected) != should_have:
                        raise ValueError(f"{date} band {j}: expected {should_have}, saw {len(selected)}")
                    points = np.array(selected).reshape(-1, 2)
                    hours = np.polyval(transform, points[:, 0])
                    flux = bottom_flux + (bottom-points[:, 1])/(bottom-top)*(top_flux-bottom_flux)
                    pairs.append((hours, flux))
                if len(pairs[1][0]):
                    delta = (pairs[0][0]-pairs[1][0])*3600
                    correction = 14.6 if date in ("2023-04-13", "2023-04-16") else (4.2 if date == "2023-09-22" else 2.5)
                    if np.max(np.abs(delta-correction)) > 2.1:
                        raise ValueError(f"{date} band clocks inconsistent with Figure 3")
                else:
                    pairs[1] = (np.full(expected, np.nan), np.full(expected, np.nan))
                table = np.column_stack((*pairs[0], *pairs[1]))
                np.savetxt(output / f"published_{date}.csv", table, delimiter=",", comments="",
                           header="short_hours,short_mjy,long_hours,long_mjy", fmt="%.8f")
                nights[date] = (table, cadence)
    return nights


def prepared(table, cadence):
    st, short, lt, long = table.T
    st, lt = (st-st[0])*3600, (lt-st[0])*3600
    locations = [np.median(series) for series in (short, long)]
    scales = [np.diff(np.quantile(series, [.05, .95]))[0] for series in (short, long)]
    predictor = PchipInterpolator(st, (short-locations[0])/scales[0], extrapolate=False)
    segments = np.split(st, np.flatnonzero(np.diff(st) > cadence*1.9)+1)
    good = np.zeros(len(lt), dtype=bool)
    for part in segments:
        good |= (lt >= part[0]+105) & (lt <= part[-1]-105)
    return lt[good], (long[good]-locations[1])/scales[1], predictor, locations, scales


def statistics(date, entries, kind):
    records = []
    for model in MODELS:
        subset = [row for row in entries if row["model"] == model and row["in_range"]]
        if not subset:
            continue
        n = sum(row["samples"] for row in subset)
        n_in = sum(row["in_range"] for row in subset)
        records.append({
            "visit": date, "holdout": kind, "model": model, "episodes_or_blocks": len(subset),
            "samples": n, "within_training_range": n_in,
            "rmse_mjy": np.sqrt(sum(row["sq_error"] for row in subset)/n),
            "rmse_in_range_mjy": np.sqrt(sum(row["sq_error_in_range"] for row in subset)/n_in),
        })
    return records


def blocked(time, y, predictor, scale, minutes):
    records = []
    unshifted = predictor(time)
    for i, train, test in blocked_folds(time, minutes):
        within = test[(unshifted[test] >= unshifted[train].min())
                      & (unshifted[test] <= unshifted[train].max())]
        for model in MODELS:
            _, residuals = fit(time, y, predictor, train, model)
            records.append({
                "model": model, "episode": i, "samples": len(test), "in_range": len(within),
                "sq_error": np.sum(residuals[test]**2)*scale[1]**2,
                "sq_error_in_range": np.sum(residuals[within]**2)*scale[1]**2,
            })
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_tarball", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    nights = recover(args.source_tarball, args.output)
    summaries = []
    episodes = []
    for date, (data, cadence) in nights.items():
        if np.all(np.isnan(data[:, 2])):
            continue
        time, y, predictor, location, scale = prepared(data, cadence)
        table = blocked(time, y, predictor, scale, 75)
        summaries.extend(statistics(date, table, "75_minute"))
        for prominence in (.18, .25, .32):
            flares = flare_trials_prepared(time, y, predictor, location, scale, True, prominence)
            summaries.extend(statistics(date, flares, f"flare_{prominence:g}"))
            episodes.extend(dict(visit=date, prominence_fraction=prominence, **row) for row in flares)
    save_csv(args.output / "published_validation.csv", summaries)
    save_csv(args.output / "published_heldout_episodes.csv", episodes)


if __name__ == "__main__":
    main()
