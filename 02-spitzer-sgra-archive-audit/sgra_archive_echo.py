#!/usr/bin/env python3
"""Control-pixel-checked search for fixed delayed copies in Spitzer Sgr A* data."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize
from scipy.signal import detrend
from scipy.signal.windows import hann


DATA = Path(__file__).resolve().parent / "data" / "sgra_archive"
LAGS = np.arange(3, 16.001, 0.25)


@dataclass
class Epoch:
    date: float
    target: np.ndarray
    reference: np.ndarray | None


def minute_bins(time, *values, cadence=1.0):
    indices = np.floor((time - time[0]) / cadence + 1e-7).astype(int)
    count = np.bincount(indices)
    return [
        np.divide(np.bincount(indices, weights=value), count,
                  out=np.full(len(count), np.nan), where=count > 0)
        for value in values
    ]


def load_epochs(directory, cadence=1.0):
    raw = np.array([line.split()[1:4] for line in
                    (directory / "witzel2018_table3.tsv").read_text().splitlines()
                    if line.startswith("Spitzer/IRAC\t")], dtype=float)
    old = []
    for epoch in np.split(raw, np.flatnonzero(np.diff(raw[:, 0]) > 0.08) + 1):
        minute = (epoch[:, 0] - epoch[0, 0]) * 1440
        old.append(Epoch(epoch[0, 0], *minute_bins(minute, *epoch[:, 1:].T, cadence=cadence)))

    sections = {}
    table = ""
    for line in (directory / "boyce2022.tsv").read_text().splitlines():
        if line.startswith("#Table"):
            table = line.split()[-1].rstrip(":")
        if table.endswith("sptz") and line[:1].isdigit():
            sections.setdefault(table, []).append([float(v) for v in line.split()[:2]])
    heldout = []
    for rows in sections.values():
        time, target = np.asarray(rows).T
        binned, = minute_bins((time - time[0]) * 1440, target, cadence=cadence)
        heldout.append(Epoch(time[0], binned, None))
    return old, heldout


def window_indices(epoch, size, offset=0):
    good = np.isfinite(epoch.target)
    if epoch.reference is not None:
        good &= np.isfinite(epoch.reference)
    # Keep continuous windows within each pointing block. Never bridge gaps.
    indices = []
    for section in np.split(np.arange(len(good)), np.flatnonzero(np.diff(good)) + 1):
        if good[section[0]]:
            for start in range(offset, len(section) - size + 1, size):
                indices.append(section[start:start + size])
    return np.array(indices, dtype=int)


def spectra(series, indices):
    bands = series[..., indices]
    bands = detrend(bands, axis=-1, type="linear")
    taper = hann(bands.shape[-1], sym=False)
    transforms = np.fft.rfft(taper * bands, axis=-1)
    return np.mean(np.abs(transforms)**2 / np.sum(taper**2), axis=-2)


def red_shape(frequency, power, cadence, f_break=1/245):
    return (((frequency**2 + f_break**2) / 0.05**2)**(-power/2)
            * np.sinc(frequency * cadence)**2)


@dataclass
class Search:
    epoch: Epoch
    indices: np.ndarray
    cadence: float
    fitted: np.ndarray
    design: np.ndarray
    frequency_mask: np.ndarray
    observed: np.ndarray
    intrinsic: np.ndarray
    measurement_noise: np.ndarray
    lags: np.ndarray

    def score(self, power):
        # Approximate likelihood direction for a positive delayed copy.
        # The simulation calibrates frequency correlations from the taper.
        centered = power[..., self.frequency_mask] / self.fitted - 1
        return centered @ self.design


def build_search(epoch, cadence, size, baseline="white", control=False, offset=0, lags=LAGS):
    indices = window_indices(epoch, size, offset)
    if not len(indices):
        raise ValueError(f"No continuous {size}-sample window in epoch {epoch.date:.6f}")
    frequency = np.fft.rfftfreq(size, cadence)
    mask = (np.arange(len(frequency)) >= 2) & (frequency < 0.46 / cadence)
    ff = frequency[mask]
    periodogram = spectra(epoch.reference if control else epoch.target, indices)
    typical = np.median(periodogram[mask])
    observed = periodogram[mask] / typical
    ref_shape = np.ones_like(frequency)
    if baseline == "reference" and epoch.reference is not None and not control:
        control_power = spectra(epoch.reference, indices)
        ref_shape = gaussian_filter1d(control_power, 3)
        ref_shape = np.maximum(ref_shape / np.median(ref_shape[mask]), 0.1)

    f_break = 1/245
    if baseline == "turnover":
        f_break = 1/80

    def components(parameters, frequencies):
        return np.exp(parameters[0]) * red_shape(frequencies, parameters[1], cadence, f_break)

    def loss(parameters):
        expected = components(parameters, ff) + np.exp(parameters[2]) * ref_shape[mask]
        return np.mean(np.log(expected) + observed / expected)

    result = minimize(loss, (-2, 2, 0), method="L-BFGS-B",
                      bounds=((-16, 10), (0.75, 4.5), (-16, 10)))
    if not result.success:
        raise RuntimeError(f"Continuum fit failed for {epoch.date}: {result.message}")
    signal = components(result.x, frequency) * typical
    noise = np.exp(result.x[2]) * ref_shape * typical
    fit = (signal + noise)[mask]
    fractional_signal = signal[mask] / fit
    template = 2 * fractional_signal[:, None] * np.cos(2*np.pi*ff[:, None]*lags)
    derivatives = np.column_stack((fractional_signal, (noise[mask]/fit),
        fractional_signal * np.log((ff**2+f_break**2)/0.05**2)))
    u, s, _ = np.linalg.svd(derivatives, full_matrices=False)
    nuisance = u[:, s > 1e-8*s[0]]
    projected = template - nuisance @ (nuisance.T @ template)
    return Search(epoch, indices, cadence, fit, projected, mask, periodogram, signal, noise, lags)


def gaussian_fourier_source(rng, length, spectrum, batch):
    half = length//2 + 1
    coeff = (rng.normal(size=(batch, half)) + 1j*rng.normal(size=(batch, half))) / np.sqrt(2)
    coeff *= np.sqrt(length*spectrum)
    coeff[:, 0] = 0
    coeff[:, -1] = coeff[:, -1].real * np.sqrt(2)
    return coeff


def simulate(search, rng, batch, amplitude=0.0, lag=0.0, source_model="gaussian"):
    length = 2**int(np.ceil(np.log2(4 * len(search.epoch.target))))
    f = np.fft.rfftfreq(length, search.cadence)
    base = np.fft.rfftfreq(search.indices.shape[1], search.cadence)
    # Preserve the full observational window after synthesizing longer
    # series. Interpolate the smooth fitted continuum in log power.
    intrinsic = np.exp(np.interp(f, base, np.log(search.intrinsic)))
    noise = np.interp(f, base, search.measurement_noise)
    source = gaussian_fourier_source(rng, length, intrinsic, batch)
    if source_model == "lognormal":
        values = np.fft.irfft(source)
        scale = np.std(values, axis=1, keepdims=True)
        values = (np.exp(0.6 * values/scale - 0.18) - 1) * scale / np.sqrt(np.expm1(0.36))
        source = np.fft.rfft(values)
    transfer = 1 + amplitude * np.exp(-2j*np.pi*f*lag)
    measurement = gaussian_fourier_source(rng, length, noise, batch)
    return spectra(np.fft.irfft(source * transfer + measurement), search.indices)


def simulate_scores(searches, seed, draws, amplitude=0.0, lag=0.0, model="gaussian"):
    rng = np.random.default_rng(seed)
    all_scores = []
    for search in searches:
        batches = []
        for start in range(0, draws, 48):
            power = simulate(search, rng, min(48, draws-start), amplitude, lag, model)
            batches.append(search.score(power))
        all_scores.append(np.concatenate(batches))
    return np.array(all_scores)


def run_group(searches, draws, seed, model):
    observed = np.array([search.score(search.observed) for search in searches])
    training = simulate_scores(searches, seed, max(500, draws//2), model=model)
    mock = simulate_scores(searches, seed + 127921, draws, model=model)
    center = training.mean(axis=1)
    # Inverse variance combining the score directions weights quiet epochs
    # by their predicted sensitivity to the same fractional echo.
    sensitivity = np.array([np.sum(s.design**2, axis=0) for s in searches])
    weights = sensitivity / np.maximum(training.var(axis=1, ddof=1), 1e-30)
    weights /= np.sum(weights*sensitivity, axis=0)
    null = np.sum(weights[:, None, :] * (mock - center[:, None, :]), axis=0)
    fit = np.sum(weights*(observed-center), axis=0)
    sd = np.sqrt(np.sum(weights**2 * training.var(axis=1, ddof=1), axis=0))
    z = fit/sd
    max_null = np.max(null/sd, axis=-1)
    pick = int(np.argmax(z))
    p = (np.count_nonzero(max_null >= z[pick]) + 1)/(draws+1)
    return fit, sd, z, float(searches[0].lags[pick]), p, center, weights, float(np.quantile(max_null, 0.95))


def incidence_control(epoch):
    known = np.isfinite(epoch.target)
    if epoch.reference is None:
        return None
    # A difference removes the astrophysical red continuum at short lags.
    mask = known[1:] & known[:-1]
    target = np.diff(epoch.target)[mask]
    reference = np.diff(epoch.reference)[mask]
    cross = np.corrcoef(target, reference)[0, 1]
    return float(cross), float(np.std(target)), float(np.std(reference))


def remove_reference(epoch):
    """Fit contemporaneous high-frequency leakage on the other pointing block."""
    good = np.isfinite(epoch.target) & np.isfinite(epoch.reference)
    consecutive = np.split(np.arange(len(good)), np.flatnonzero(np.diff(good)) + 1)
    first, second = [indices for indices in consecutive if good[indices[0]] and len(indices) > 120]
    target = epoch.target.copy()
    for fit, test in ((first, second), (second, first)):
        increments = np.diff(np.column_stack((epoch.target[fit], epoch.reference[fit])), axis=0)
        increments -= increments.mean(axis=0)
        coefficient = np.dot(*increments.T) / np.sum(increments[:, 1]**2)
        target[test] -= coefficient * (epoch.reference[test]-np.mean(epoch.reference[test]))
    return Epoch(epoch.date, target, epoch.reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    old, heldout = load_epochs(args.data)
    print("Primary epochs and short-timescale controls:")
    for epoch in old:
        print(f"{epoch.date:.7f} bins={len(epoch.target)} "
              f"rho, target RMS, ref RMS={incidence_control(epoch)}")
    settings = [
        ("primary", old, 1, 128, "white", False, 0, "gaussian"),
        ("red-noise sensitivity", old, 1, 128, "white", False, 0, "lognormal"),
        ("reference-noise continuum", old, 1, 128, "reference", False, 0, "gaussian"),
        ("shifted windows / faster turnover", old, 1, 128, "turnover", False, 32, "gaussian"),
        ("reference pixel", old, 1, 128, "white", True, 0, "gaussian"),
        ("2019 holdout", heldout, 1, 128, "white", False, 0, "gaussian"),
    ]
    args.output.mkdir(parents=True, exist_ok=True)
    half_minute, _ = load_epochs(args.data, cadence=0.5)
    settings.append(("30-second bins", half_minute, 0.5, 256, "white", False, 0, "gaussian"))
    settings.append(("pre-2017 only", old[:-2], 1, 128, "white", False, 0, "gaussian"))
    settings.extend([
        ("30-second / pre-2017", half_minute[:-2], 0.5, 256, "white", False, 0, "gaussian"),
        ("30-second / 2017 only", half_minute[-2:], 0.5, 256, "white", False, 0, "gaussian"),
        ("30-second / reference removed", list(map(remove_reference, half_minute)),
         0.5, 256, "white", False, 0, "gaussian"),
        ("30-second / reference-shaped noise", half_minute, 0.5, 256, "reference", False, 0, "gaussian"),
        ("30-second / shifted windows", half_minute, 0.5, 256, "white", False, 64, "gaussian"),
        ("30-second / non-Gaussian", half_minute, 0.5, 256, "white", False, 0, "lognormal"),
    ])
    output = {}
    summary = []
    for i, (name, epochs, cadence, width, baseline, control, offset, model) in enumerate(settings):
        batch = [build_search(e, cadence, width, baseline, control, offset) for e in epochs]
        result = run_group(batch, args.draws, 34521+i, model)
        fit, sd, z, lag, p, center, weights, threshold = result
        output[name] = (fit, sd, z)
        window_count = sum(len(search.indices) for search in batch)
        summary.append((name, len(batch), window_count, lag, max(z), p, threshold))
        print(f"{name}: {len(batch)} epochs, {window_count} windows, "
              f"best lag={lag:.2f} min, Z={max(z):.3f}, global p={p:.4f}, "
              f"global 5% Z threshold={threshold:.3f}")
        if i == 0:
            primary = batch, sd, center, weights, threshold

    wider_grid = np.arange(1.5, 16.001, 0.25)
    wider = [build_search(e, 0.5, 256, lags=wider_grid) for e in half_minute]
    _, _, z, lag, p, _, _, threshold = run_group(wider, args.draws, 47250, "gaussian")
    summary.append(("30-second / wider lag grid", len(wider), sum(len(s.indices) for s in wider),
                    lag, max(z), p, threshold))
    print(f"30-second / wider lag grid: best lag={lag:.2f} min, Z={max(z):.3f}, global p={p:.4f}")
    np.savetxt(args.output / "wider_grid.csv", np.column_stack((wider_grid, z)), delimiter=",",
               header="lag_min,z", comments="")

    batch, sd, center, weights, threshold = primary
    records = []
    for lag in (5.0, 9.0, 13.0):
        j = list(LAGS).index(lag)
        for index, amplitude in enumerate((0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.45)):
            injection = simulate_scores(batch, 1700 + index + int(lag)*10, 350, amplitude, lag)
            recovered = np.sum(weights[:, None, :] * (injection-center[:, None, :]), axis=0)
            z = recovered / sd
            near = np.abs(LAGS-lag) <= 1
            found = (np.max(z, axis=-1) > threshold) & np.isin(np.argmax(z, axis=-1), np.flatnonzero(near))
            records.append((lag, amplitude, np.median(recovered[:, j]), np.mean(found)))
            print(f"injection lag={lag:.0f} echo={amplitude:.2f}: "
                  f"median estimated {np.median(recovered[:,j]):.3f}, recovered={np.mean(found):.3f}")
    np.savetxt(args.output / "injection_recovery.csv", records, delimiter=",",
               header="lag_min,injected_flux_ratio,median_estimate,recovery_fraction", comments="")
    np.savetxt(args.output / "lag_scan.csv",
               np.column_stack([LAGS]+[values for trio in output.values() for values in trio]),
               delimiter=",", header="lag_min," + ",".join(
                   f"{name.replace(' ', '_')}_{field}" for name in output
                   for field in ("amplitude", "sd", "z")), comments="")
    with (args.output / "search_summary.csv").open("w") as stream:
        print("configuration,epochs,windows,best_lag_min,best_z,global_p,global_95th_z", file=stream)
        for row in summary:
            print(",".join(str(value) for value in row), file=stream)


if __name__ == "__main__":
    main()
