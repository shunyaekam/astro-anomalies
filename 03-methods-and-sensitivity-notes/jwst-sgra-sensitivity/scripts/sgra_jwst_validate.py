#!/usr/bin/env python3
"""Check the infrared color relation by holding out complete flare episodes."""

import argparse
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import find_peaks, peak_widths

from sgra_jwst_color import color_response, fit, prepare, save_csv


MODELS = ("constant_color", "sharp_break", "smooth_bend")
VISIT_DATES = {1: "2024-04-05", 2: "2024-04-07", 3: "2024-03-21"}


def flare_windows(time, x, prominence_scale):
    """Find and merge flare wings using the short-wave series alone."""
    cadence = np.median(np.diff(time))
    smoothed = gaussian_filter1d(x, 65/cadence)
    span = np.diff(np.quantile(smoothed, [.05, .95]))[0]
    peaks, _ = find_peaks(smoothed, prominence=prominence_scale*span,
                          distance=max(1, int(15*60/cadence)))
    widths, _, left, right = peak_widths(smoothed, peaks, rel_height=.90)
    grid = np.arange(len(time))
    intervals = sorted((np.interp(l, grid, time)-180, np.interp(r, grid, time)+180)
                       for width, l, r in zip(widths, left, right, strict=True) if width*cadence >= 4*60)
    episodes = []
    for start, stop in intervals:
        if episodes and start < episodes[-1][1]+180:
            episodes[-1][1] = max(episodes[-1][1], stop)
        else:
            episodes.append([start, stop])
    return episodes


def flare_trials(path, channel, aperture, allow_lag, min_prominence):
    time, y, predictor, center, scale = prepare(path, aperture, 0, channel=channel)
    return flare_trials_prepared(time, y, predictor, center, scale, allow_lag, min_prominence)


def flare_trials_prepared(time, y, predictor, center, scale, allow_lag, min_prominence):
    unshifted = predictor(time)
    episodes = flare_windows(time, unshifted, min_prominence)
    rows = []
    for episode, (start, stop) in enumerate(episodes, 1):
        test = np.flatnonzero((time >= start) & (time <= stop))
        train = np.flatnonzero((time < start-180) | (time > stop+180))
        if len(test) < 8 or len(train) < 80:
            continue
        x = unshifted[test]
        within = test[(x >= unshifted[train].min()) & (x <= unshifted[train].max())]
        if not len(within):
            continue
        for model in MODELS:
            p, residuals = fit(time, y, predictor, train, model, allow_lag)
            knee = center[0]+scale[0]*p[3] if model != "constant_color" else np.nan
            short_peak = unshifted[test].max()*scale[0]+center[0]
            rows.append({
                "model": model, "episode": episode,
                "begin_hours": time[test[0]]/3600, "end_hours": time[test[-1]]/3600,
                "samples": len(test), "in_range": len(within), "test_max_mjy": short_peak,
                "training_knee_mjy": knee,
                "training_faint_n": np.count_nonzero(unshifted[train] < p[3]) if model != "constant_color" else "",
                "training_bright_n": np.count_nonzero(unshifted[train] >= p[3]) if model != "constant_color" else "",
                "sq_error": np.sum(residuals[test]**2)*scale[1]**2,
                "sq_error_in_range": np.sum(residuals[within]**2)*scale[1]**2,
            })
    return rows


def summarize(visit, rows, aperture, allow_lag, channel, prominence):
    out = []
    for model in MODELS:
        selected = [row for row in rows if row["model"] == model]
        if not selected:
            continue
        n = sum(row["samples"] for row in selected)
        n_in = sum(row["in_range"] for row in selected)
        out.append({
            "visit": VISIT_DATES[visit], "model": model, "aperture": aperture,
            "allow_lag": allow_lag, "channel": channel, "prominence_fraction": prominence,
            "episodes": len(selected), "samples": n, "in_range_samples": n_in,
            "rmse_mjy": np.sqrt(sum(row["sq_error"] for row in selected)/n),
            "rmse_in_range_mjy": np.sqrt(sum(row["sq_error_in_range"] for row in selected)/n_in),
        })
    return out


def dither_records(path, lag):
    """Compare within-exposure predictions while leaving dither cycles out."""
    data = np.genfromtxt(path, names=True, delimiter=",")
    time = data["short_bjd_tdb"][0]
    extracted = []
    for exposure in np.unique(data["exposure"]):
        part = data[data["exposure"] == exposure]
        st = (part["short_bjd_tdb"]-time)*86400
        lt = (part["long_bjd_tdb"]-time)*86400-lag
        sx, ly = part["short_target_mjy"], part["long_target_mjy"]
        keep = np.isfinite(sx)
        if keep.sum() < 6:
            continue
        x = PchipInterpolator(st[keep], sx[keep], extrapolate=False)(lt)
        # Drop significant gaps within a detector series.
        nearest = np.min(np.abs(lt[:, None]-st[keep]), axis=1)
        valid = np.isfinite(x) & np.isfinite(ly) & (nearest < np.median(np.diff(st))*1.20)
        if valid.sum() < 6:
            continue
        star = part["short_s017_mjy"] if "short_s017_mjy" in data.dtype.names else np.full(len(lt), np.nan)
        selected = np.isfinite(star)
        anchor = np.median(star[selected]) if selected.sum() >= 6 else np.nan
        extracted.append((int(exposure), int(part["dither"][0]), lt[valid], x[valid], ly[valid], anchor,
                          (part["short_bjd_tdb"] % 1)*24))
    return extracted


def dither_fit(exposures, train_indices, model):
    train = [exposures[j] for j in train_indices]
    patterns = set(item[1] for item in train)
    # A nuisance zero point per dither absorbs background and flat-field changes.
    # Estimate it from the training exposures only, using their faint quantile.
    baselines = {
        pattern: np.quantile(np.concatenate([row[3] for row in train if row[1] == pattern]), .10)
        for pattern in patterns
    }
    dx = np.concatenate([row[3]-baselines[row[1]] for row in train])
    ymax = np.concatenate([row[4]-np.median(row[4]) for row in train])
    scales = [np.diff(np.quantile(a, [.05, .95]))[0] for a in (dx, ymax)]
    lo, hi = np.quantile(dx/scales[0], [.10, .90])
    if model == "constant_color":
        initial, bounds = (1,), ([.01], [10])
    elif model == "sharp_break":
        initial, bounds = (1.4, .8, (lo+hi)/2), ([.01, .01, lo], [10, 10, hi])
    else:
        initial = (1.4, .8, (lo+hi)/2, .15)
        bounds = ([.01, .01, lo, .08], [10, 10, hi, .7])

    def residual(row, parameters):
        x = (row[3]-baselines[row[1]])/scales[0]
        y = row[4]/scales[1]
        prediction = color_response(model, x, np.r_[0, parameters])
        # Compare within-exposure variability. The unknown constant flux on
        # each exposure is a nuisance, including for the scored exposure.
        error = prediction-y
        return (error-error.mean())*scales[1], x

    def cost(parameters):
        return np.concatenate([residual(row, parameters)[0] for row in train])

    result = least_squares(cost, initial, bounds=bounds, max_nfev=100)
    return residual, result.x, patterns, (dx.min()/scales[0], dx.max()/scales[0])


def dither_comparison(path):
    outcomes = []
    published_path = path.parent / "published" / path.name.replace("dither_", "published_")
    published_hours = None
    if published_path.exists():
        published_hours = np.genfromtxt(published_path, names=True, delimiter=",")["short_hours"]
    for lag in (0, 25, -25):
        all_exposures = dither_records(path, lag)
        for control in ("all", "comparison_star", "authors_exposure_selection"):
            exposures = all_exposures
            if control == "comparison_star" and exposures:
                anchors = np.array([row[5] for row in exposures])
                if not np.isfinite(anchors).any():
                    continue
                median = np.nanmedian(anchors)
                mad = np.nanmedian(np.abs(anchors-median))
                keep = np.abs(anchors-median) < max(4*mad, .05*abs(median))
                exposures = [item for item, good in zip(exposures, keep, strict=True) if good]
            elif control == "authors_exposure_selection":
                if published_hours is None:
                    continue
                exposures = [item for item in exposures if np.median(
                    np.min(np.abs(item[6][:, None]-published_hours), axis=1)
                )*3600 < 12]
            if len(exposures) < 8:
                continue
            for model in MODELS:
                score, count, score_in, count_in = 0., 0, 0., 0
                cycles = np.array([row[0]//4 for row in exposures])
                for cycle in np.unique(cycles):
                    train = np.flatnonzero(cycles != cycle)
                    rows = np.flatnonzero(cycles == cycle)
                    residual, parameters, patterns, extent = dither_fit(exposures, train, model)
                    for row in rows:
                        if exposures[row][1] not in patterns:
                            continue
                        errors, dx = residual(exposures[row], parameters)
                        inside = (dx >= extent[0]) & (dx <= extent[1])
                        score += np.sum(errors**2)
                        count += len(errors)
                        score_in += np.sum(errors[inside]**2)
                        count_in += np.count_nonzero(inside)
                outcomes.append({
                    "visit": path.stem.removeprefix("dither_"), "model": model, "lag_s": lag,
                    "selection": control, "n_exposures": len(exposures),
                    "samples": count, "in_range_samples": count_in,
                    "within_exposure_rmse_mjy": np.sqrt(score/count),
                    "rmse_in_range_mjy": np.sqrt(score_in/count_in),
                })
    return outcomes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("validation", type=Path)
    args = parser.parse_args()
    args.validation.mkdir(parents=True, exist_ok=True)
    summary = []
    results = []
    for visit in VISIT_DATES:
        directory = args.pilot if visit != 3 else args.validation
        path = directory / f"visit_{visit}_lightcurve.csv"
        if not path.exists():
            continue
        for aperture, allow_lag, channel, prominence in (
            ("nominal", True, "early_mean", .25),
            ("nominal", True, "early_mean", .18),
            ("nominal", True, "early_mean", .32),
            ("nominal", False, "early_mean", .25),
            ("small", True, "early_mean", .25),
            ("large", True, "early_mean", .25),
            ("nominal", True, "first_pair", .25),
            ("nominal", True, "second_pair", .25),
        ):
            rows = flare_trials(path, channel, aperture, allow_lag, prominence)
            results.extend(dict(visit=VISIT_DATES[visit], aperture=aperture, allow_lag=allow_lag,
                                channel=channel, prominence_fraction=prominence, **row) for row in rows)
            summary.extend(summarize(visit, rows, aperture, allow_lag, channel, prominence))
    save_csv(args.validation / "flare_holdout_summary.csv", summary)
    save_csv(args.validation / "flare_holdout_episodes.csv", results)
    dither = [item for path in sorted(args.validation.glob("dither_????-??-??.csv"))
              for item in dither_comparison(path)]
    if dither:
        save_csv(args.validation / "dither_validation.csv", dither)


if __name__ == "__main__":
    main()
