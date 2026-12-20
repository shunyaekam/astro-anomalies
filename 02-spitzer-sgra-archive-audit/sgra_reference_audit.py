#!/usr/bin/env python3
"""Audit dependence between the Spitzer target and its calibration pixel."""

import argparse
import csv
from pathlib import Path

import numpy as np

from sgra_archive_echo import DATA, Epoch, load_epochs


def native_epochs(directory):
    triples = np.array([line.split()[1:4] for line in
                       (directory / "witzel2018_table3.tsv").read_text().splitlines()
                       if line.startswith("Spitzer/IRAC\t")], dtype=float)
    return np.split(triples, np.flatnonzero(np.diff(triples[:, 0]) > 0.08) + 1)


def groups_at_native_cadence(epochs):
    for epoch in epochs:
        halves = np.split(epoch, np.flatnonzero(np.diff(epoch[:, 0]) * 1440 > 0.5) + 1)
        yield epoch[0, 0], [half[:, 1:] for half in halves if len(half) > 1000]


def binned_public_2021(directory):
    raw = {}
    for line in (directory / "witzel2021_lc.txt").read_text().splitlines():
        if line.startswith("Spitzer/IRAC"):
            raw.setdefault(float(line[13:26]), []).append(
                [float(line[27:35]), float(line[36:45]), float(line[56:66])]
            )
    for date, rows in sorted(raw.items()):
        time, target, reference = np.asarray(rows).T
        index = np.floor(time).astype(int)
        target_grid = np.full(index[-1]+1, np.nan)
        reference_grid = target_grid.copy()
        target_grid[index] = target
        reference_grid[index] = reference
        yield Epoch(date, target_grid, reference_grid)


def contiguous_halves(epoch):
    both = np.column_stack((epoch.target, epoch.reference))
    good = np.isfinite(both).all(axis=1)
    return [half for half in np.split(both, np.flatnonzero(np.diff(good)) + 1)
            if len(half) > 90 and np.isfinite(half).all()]


def normalized_differences(section, winsorize):
    pair = np.diff(section, axis=0)
    if winsorize:
        limit = np.quantile(np.abs(pair), 0.99, axis=0)
        pair = np.clip(pair, -limit, limit)
    pair -= pair.mean(axis=0)
    return pair / np.linalg.norm(pair, axis=0)


def dependence(sections, rng, draws=30000, winsorize=False, gap=18):
    observed, circular, signed = [], np.zeros(draws), np.zeros(draws)
    for half in sections:
        pair = normalized_differences(half, winsorize)
        aligned = pair[:, 0] * pair[:, 1]
        cross = np.fft.irfft(
            np.fft.rfft(pair[:, 0]) * np.fft.rfft(pair[:, 1]).conj(), n=len(aligned),
        )
        observed.append(aligned.sum())
        circular += rng.choice(cross[gap:-gap], size=draws)
        # Sign permutation in blocks retains the near-zero-lag dependency
        # of the differenced samples under the symmetric reference null.
        contributions = np.add.reduceat(aligned, np.arange(0, len(aligned), gap))
        signs = 2*rng.integers(0, 2, (draws, len(contributions)), dtype=np.int8)-1
        signed += signs @ contributions
    return observed, circular/len(sections), signed/len(sections)


def same_epoch_summary(epochs, rng, name, rows, winsorize=False):
    observed = []
    nulls = [[], []]
    for date, halves in epochs:
        half_scores, circular, signed = dependence(halves, rng, winsorize=winsorize)
        mean = np.mean(half_scores)
        observed.append(mean)
        nulls[0].append(circular)
        nulls[1].append(signed)
        rows.append((name, date, half_scores[0], half_scores[1], mean))
        print(f"{name} {date:.7f}: two halves {np.round(half_scores, 4)}, mean={mean:+.5f}")
    if len(observed) == 8:
        highest_two = np.mean(np.sort(observed)[-2:])
        for label, null in zip(("circular", "block-sign"), nulls):
            null = np.array(null)
            max_two = np.mean(np.sort(null, axis=0)[-2:], axis=0)
            p = (np.count_nonzero(max_two >= highest_two)+1)/(len(max_two)+1)
            max_abs = np.max(np.abs(null), axis=0)
            p_max = (np.count_nonzero(max_abs >= max(np.abs(observed)))+1)/(len(max_two)+1)
            print(f"{name} {label} max-two comparison p={p:.6f}; max-absolute p={p_max:.6f}")


def match_releases(original, later, native, path):
    """Compare all four columns at the same minute on identical masks."""
    columns = (
        "epoch", "shared_minutes", "adjacent_pairs", "target_rounding_match_fraction",
        "target_difference_rms_jy", "target_increment_agreement",
        "reference_increment_agreement", "reference_increment_rms_ratio",
        "original_target_original_reference_rho", "later_target_later_reference_rho",
        "original_target_later_reference_rho", "later_target_original_reference_rho",
        "published_reference_rows", "exact_native_prefix_matches", "native_median_cadence_s",
        "last_reference_actual_elapsed_min", "last_reference_label_elapsed_min",
    )
    by_date = {epoch.date: epoch for epoch in original}
    native_by_date = {epoch[0, 0]: epoch for epoch in native}
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        for new in later:
            old = by_date[new.date]
            length = min(len(old.target), len(new.target))
            four = np.column_stack([
                values[:length] for values in (old.target, old.reference, new.target, new.reference)
            ])
            present = np.isfinite(four).all(axis=1)
            increments = np.diff(four, axis=0)[present[1:] & present[:-1]]
            rho = np.corrcoef(increments.T)
            target_delta = (four[:, 0]-four[:, 2])[present]
            rms = np.std(increments, axis=0)
            # Both public inputs round to integer microjanskys. Native rounding
            # followed by coaddition and a second rounding can differ by 1 µJy.
            fraction_equal = np.mean(np.abs(target_delta) <= 1e-6 + 1e-12)
            original_frames = native_by_date[new.date]
            valid_minutes = np.flatnonzero(np.isfinite(new.reference))
            prefix = original_frames[:len(valid_minutes)]
            exact = np.count_nonzero(new.reference[valid_minutes] == prefix[:, 2])
            row = (
                new.date, present.sum(), len(increments), fraction_equal,
                np.sqrt(np.mean(target_delta**2)), rho[0, 2], rho[1, 3], rms[3]/rms[1],
                rho[0, 1], rho[2, 3], rho[0, 3], rho[2, 1],
                len(valid_minutes), exact, 86400*np.median(np.diff(original_frames[:, 0])),
                1440*(prefix[-1, 0]-new.date), valid_minutes[-1]+0.5,
            )
            writer.writerow(row)
            print(f"Matched {old.date}: target rounding match {fraction_equal:.3%}, "
                  f"exact native reference prefix {exact}/{len(valid_minutes)}, "
                  f"ref RMS ratio {rms[3]/rms[1]:.3f}")


def recover_membership(frames, minutes, targets, date):
    """Infer contiguous frame groups from the published target coadd values."""
    time = (frames[:, 0]-date)*1440
    # Work in integer microjanskys for the native published fluxes.
    total = np.r_[0, np.cumsum(np.rint(frames[:, 1]*1e6).astype(int))]
    history = [{0: (0, 1, 0.0, 0, 0)}]
    for row, (minute, target) in enumerate(zip(minutes, targets)):
        candidates = {}
        sizes = range(1, 10) if row in (0, len(minutes)-1) else range(4, 10)
        for previous, (omitted, paths, loss, _, _) in history[-1].items():
            for start in range(previous, min(previous+4, len(frames))):
                for size in sizes:
                    end = start+size
                    if end > len(frames) or max(abs(time[start]-minute-0.5),
                                                abs(time[end-1]-minute-0.5)) > 1.0:
                        continue
                    miss = (total[end]-total[start])/size - target*1e6
                    if abs(miss) > 1.000001:
                        continue
                    skipped = omitted+start-previous
                    cost = loss+miss**2
                    record = (skipped, paths, cost, start, previous)
                    if end in candidates:
                        prior = candidates[end]
                        if prior[0] < skipped:
                            continue
                        if prior[0] == skipped:
                            best = min(prior, record, key=lambda item: item[2])
                            record = (skipped, prior[1]+paths, *best[2:])
                    candidates[end] = record
        if not candidates:
            raise ValueError(f"Cannot reconstruct target bin {minute} at HMJD {date}")
        history.append(candidates)
    # A block may contain a short trailing run omitted by the later release.
    terminals = {end: item for end, item in history[-1].items() if len(frames)-end <= 8}
    fewest = min(item[0]+len(frames)-end for end, item in terminals.items())
    optimal = {end: item for end, item in terminals.items() if item[0]+len(frames)-end == fewest}
    paths = sum(item[1] for item in optimal.values())
    end = min(optimal, key=lambda i: optimal[i][2])
    result = []
    for states in reversed(history[1:]):
        _, _, _, start, previous = states[end]
        result.append((start, end))
        end = previous
    return result[::-1], paths


def reconstruct_reference(later, native, output):
    """Record the exact row provenance and rebuild the reference coadds."""
    by_date = {epoch[0, 0]: epoch for epoch in native}
    summary = []
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow((
            "epoch_hmjd", "published_minute_center", "published_target_jy",
            "published_reference_jy", "published_reference_true_hmjd", "native_prefix_match",
            "reconstructed_target_jy", "synchronized_reference_jy", "native_frames_used",
        ))
        for new in later:
            epoch = by_date[new.date]
            minute = np.flatnonzero(np.isfinite(new.target) & np.isfinite(new.reference))
            native_blocks = np.split(epoch, np.flatnonzero(np.diff(epoch[:, 0])*1440 > 0.5)+1)
            minute_blocks = np.split(minute, np.flatnonzero(np.diff(minute) > 1)+1)
            original = epoch[:len(minute)]
            cursor = 0
            for block, (frames, grid) in enumerate(zip(native_blocks, minute_blocks, strict=True), 1):
                slices, paths = recover_membership(frames, grid, new.target[grid], new.date)
                rows = []
                for index, (start, end) in zip(grid, slices, strict=True):
                    target, reference = frames[start:end, 1:].mean(axis=0)
                    actual_hmjd = original[cursor, 0]
                    identical = original[cursor, 2] == new.reference[index]
                    writer.writerow((
                        f"{new.date:.7f}", f"{index+0.5:.1f}", f"{new.target[index]:.6f}",
                        f"{new.reference[index]:.6f}", f"{actual_hmjd:.7f}", int(identical),
                        f"{target:.10f}", f"{reference:.10f}", end-start,
                    ))
                    rows.append((new.target[index], new.reference[index], target, reference))
                    cursor += 1
                values = np.array(rows)
                increments = np.diff(values, axis=0)
                correlation = np.corrcoef(increments.T)
                target_error = np.max(np.abs(values[:, 0]-values[:, 2]))*1e6
                summary.append((new.date, block, len(grid), paths, target_error,
                                correlation[0, 1], correlation[0, 3]))
    with output.with_name("reference_reconstruction_summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("epoch", "pointing_block", "target_rows", "minimal_skip_paths",
                         "max_target_error_microjy", "published_rho", "synchronized_rho"))
        writer.writerows(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    old, _ = load_epochs(args.data)
    new = list(binned_public_2021(args.data))
    native = native_epochs(args.data)
    one_min = [(epoch.date, contiguous_halves(epoch)) for epoch in old]
    two_min = [(epoch.date, contiguous_halves(epoch)) for epoch in load_epochs(args.data, 2)[0]]
    alternate = [(epoch.date, contiguous_halves(epoch)) for epoch in new]
    rng = np.random.default_rng(112222)
    rows = []
    for name, epochs, robust in (
        ("one_minute", one_min, False),
        ("one_minute_winsorized", one_min, True),
        ("two_minute", two_min, False),
        ("native", list(groups_at_native_cadence(native)), False),
        ("archive_2021_rebin", alternate, False),
    ):
        same_epoch_summary(epochs, rng, name, rows, winsorize=robust)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("analysis", "epoch", "rho_first_half", "rho_second_half", "mean_rho"))
        writer.writerows(rows)
    match_releases(old, new, native, args.output.with_name("release_match.csv"))
    reconstruct_reference(new, native, args.output.with_name("synchronized_light_curves.csv"))


if __name__ == "__main__":
    main()
