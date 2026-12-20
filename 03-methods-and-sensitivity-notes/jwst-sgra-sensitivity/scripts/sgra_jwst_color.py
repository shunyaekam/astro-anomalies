#!/usr/bin/env python3
"""Test whether a sharp color break predicts held-out Webb flare data."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares


MODELS = ("constant_color", "sharp_break", "smooth_bend", "quadratic")
APERTURES = {"small": "_small", "nominal": "", "large": "_large"}


def prepare(path, aperture, timing_correction, smoothing=0, channel="early_mean"):
    data = np.genfromtxt(path, delimiter=",", names=True)
    suffix = APERTURES[aperture]
    time_short = (data["short_bjd_tdb"]-data["short_bjd_tdb"][0])*86400
    prefix = "calibrated_long" if channel == "pipeline" else "long"
    time_long = (data[f"{prefix}_bjd_tdb"]-data["short_bjd_tdb"][0])*86400 - timing_correction
    short = data[f"short_target{suffix}_mjy"]
    if channel in ("first_pair", "second_pair"):
        long = data[f"long_{channel}_mjy"]
        time_long += -0.828 if channel == "first_pair" else 0.828
    else:
        long = data[f"{prefix}_target{suffix}_mjy"]
    use_short = np.isfinite(short)
    use_long = np.isfinite(long)
    time_short, short = time_short[use_short], short[use_short]
    time_long, long = time_long[use_long], long[use_long]
    if smoothing:
        short, long = [gaussian_filter1d(series, smoothing) for series in (short, long)]
    # Use a common location and scale for conditioning; all intercepts and
    # slopes remain free. Bounds on the knee use only the training data.
    scales = [np.diff(np.quantile(column, [0.05, 0.95]))[0] for column in (short, long)]
    centers = [np.median(column) for column in (short, long)]
    predictor = PchipInterpolator(time_short, (short-centers[0])/scales[0], extrapolate=False)
    good = (time_long >= time_short[0]+115) & (time_long <= time_short[-1]-115)
    return time_long[good], (long[good]-centers[1])/scales[1], predictor, centers, scales


def color_response(model, x, p):
    if model == "constant_color":
        return p[0]+p[1]*x
    if model == "quadratic":
        return p[0]+p[1]*x+p[2]*x*x
    knot = p[3]
    if model == "sharp_break":
        excess = np.maximum(x-knot, 0)
    else:
        width = p[4]
        excess = width*np.logaddexp(0, (x-knot)/width)
    return p[0]+p[1]*x+(p[2]-p[1])*excess


def fit(time, y, predictor, train, model, allow_lag=True):
    x = predictor(time)
    xmin, xmax = np.quantile(x[train], [0.12, 0.91])
    if model == "constant_color":
        prefix, lo, hi = (0, 1), (-3, 0.01), (3, 6)
    elif model == "quadratic":
        prefix, lo, hi = (0, 1, 0), (-3, 0.01, -4), (3, 6, 4)
    else:
        prefix, lo, hi = (0, 1.3, 0.7, (xmin+xmax)/2), (-3, 0.01, 0.01, xmin), (3, 6, 6, xmax)
        if model == "smooth_bend":
            prefix, lo, hi = (*prefix, 0.15), (*lo, 0.08), (*hi, 0.7)
    lag_bound = 100 if allow_lag else 1e-8
    bounds = ((*lo, -lag_bound), (*hi, lag_bound))

    def residual(parameters, rows):
        return color_response(model, predictor(time[rows]-parameters[-1]), parameters) - y[rows]

    guesses = (0, 20) if allow_lag else (0,)
    candidates = [least_squares(residual, (*prefix, lag), bounds=bounds, args=(train,),
                                loss="linear", x_scale="jac", max_nfev=90)
                  for lag in guesses]
    result = min(candidates, key=lambda candidate: candidate.cost)
    return result.x, residual(result.x, np.arange(len(time)))


def blocked_folds(time, minutes):
    width = minutes*60
    chunk = ((time-time[0])/width).astype(int)
    for block in np.unique(chunk):
        test = np.flatnonzero(chunk == block)
        if len(test) < 40:
            continue
        train = np.flatnonzero((time < time[test[0]]-120) | (time > time[test[-1]]+120))
        yield block, train, test


def trial(path, aperture, timing_correction, minutes, allow_lag, smoothing=0, channel="early_mean"):
    time, y, predictor, centers, scales = prepare(path, aperture, timing_correction, smoothing, channel)
    fits, folds = [], []
    full = np.arange(len(time))
    unshifted = predictor(time)
    for model in MODELS:
        values, residual = fit(time, y, predictor, full, model, allow_lag)
        fits.append((model, values, residual))
        for block, train, test in blocked_folds(time, minutes):
            p, errors = fit(time, y, predictor, train, model, allow_lag)
            x = predictor(time-p[-1])
            within = ((unshifted[test] >= np.min(unshifted[train])) &
                      (unshifted[test] <= np.max(unshifted[train])))
            use = test[within]
            folds.append({
                "model": model, "block": block, "start_hour": time[test[0]]/3600,
                "samples": len(test), "interpolation_samples": len(use),
                "short_peak_aperture_mjy": float(np.max(x[test])*scales[0]+centers[0]),
                "sqerror": float(np.sum(errors[test]**2)*scales[1]**2),
                "sqerror_interpolation": float(np.sum(errors[use]**2)*scales[1]**2),
                "lag_s": p[-1],
            })
    return time, y, predictor, centers, scales, fits, folds


def save_csv(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    summary, fold_results = [], []
    for visit in (1, 2):
        path = args.directory / f"visit_{visit}_lightcurve.csv"
        for aperture, correction, minutes, allow_lag, smoothing, channel in (
            ("nominal", 0, 50, True, 0, "early_mean"),
            ("nominal", 0, 75, True, 0, "early_mean"),
            ("nominal", 0, 50, False, 0, "early_mean"),
            ("small", 0, 50, True, 0, "early_mean"),
            ("large", 0, 50, True, 0, "early_mean"),
            ("nominal", 0, 50, True, 0, "first_pair"),
            ("nominal", 0, 50, True, 0, "second_pair"),
        ):
            _, _, _, centers, scales, fits, folds = trial(path, aperture, correction, minutes,
                                                        allow_lag, smoothing, channel)
            config = dict(visit=visit, aperture=aperture, clock_correction_s=correction,
                          holdout_min=minutes, allow_lag=allow_lag, smoothing_samples=smoothing,
                          long_wave_channel=channel)
            fold_results.extend({**config, **fold} for fold in folds)
            for model, p, residual in fits:
                group = [fold for fold in folds if fold["model"] == model]
                rms = np.sqrt(sum(fold["sqerror"] for fold in group) / sum(fold["samples"] for fold in group))
                interp_rms = np.sqrt(sum(fold["sqerror_interpolation"] for fold in group) /
                                     sum(fold["interpolation_samples"] for fold in group))
                summary.append({
                    **config, "model": model, "lag_s": p[-1],
                    "in_sample_rmse_mjy": np.sqrt(np.mean(residual**2))*scales[1],
                    "blocked_rmse_mjy": rms, "blocked_interpolation_rmse_mjy": interp_rms,
                    "knee_aperture_mjy": p[3]*scales[0]+centers[0] if "break" in model or "bend" in model else "",
                    "bend_width_aperture_mjy": p[4]*scales[0] if model == "smooth_bend" else "",
                    "parameters": " ".join(f"{value:.7g}" for value in p),
                })
            if aperture == "nominal" and minutes == 50 and allow_lag and channel == "early_mean":
                for item in summary[-4:]:
                    print(visit, item["model"], "lag", round(item["lag_s"], 2),
                          "blocked RMSE", round(item["blocked_rmse_mjy"], 5),
                          "interp", round(item["blocked_interpolation_rmse_mjy"], 5))
    save_csv(args.directory / "color_model_summary.csv", summary)
    save_csv(args.directory / "color_model_heldout_blocks.csv", fold_results)


if __name__ == "__main__":
    main()
