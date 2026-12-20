"""Test the spectral dimension of the April 6 flare using archived MIRI figure vectors."""

import argparse
import csv
import tarfile
from pathlib import Path

import numpy as np
import pymupdf


BANDS = np.array([5.3, 8.1, 12.5, 19.3])
# Figure A3 x tick zero and pixels per 30 minutes on the original PDF page.
X0 = [237.10, 663.21, 237.10, 663.21]
# mJy per vertical point from adjacent labeled ticks, in channel order.
SCALES = np.array([3/133.2, 10/133.7, 40/135.8, 200/162.8])


def lines(archive, name, segments):
    member = archive.extractfile("figures/"+name+".pdf")
    with pymupdf.open(stream=member.read(), filetype="pdf") as doc:
        for path in doc[0].get_drawings():
            items = path["items"]
            if len(items) != segments or any(item[0] != "l" for item in items):
                continue
            xy = np.array([items[0][1], *(item[2] for item in items)])
            assert np.all(np.diff(xy[:, 0]) > 0)
            yield xy, path["color"]


def extract(source):
    refs, target, times, detector, cube_check = [], [], [], [], []
    with tarfile.open(source, "r:gz") as archive:
        group = []
        for xy, color in lines(archive, "abs-detrended-lc_v2", 81):
            band = len(target)
            flux = -xy[:, 1]*SCALES[band]
            flux -= flux.mean()
            if np.ptp(color) < .001:
                group.append(flux)
            else:
                target.append(flux)
                refs.append(np.array(group))
                group = []
                times.append((xy[:, 0]-X0[band])*30/83.4)
        assert not group and [len(r) for r in refs] == [107, 57, 36, 14]
        assert np.max(np.ptp(times, axis=0)) < .01
        t = np.mean(times, axis=0)
        target = np.array(target).T
        for xy, color in lines(archive, "IFU_Spax_ChannelComparison", 83):
            # A4 draws two earlier integrations and uses a different plotted
            # time origin. Register on the common cube measurements below.
            idx = np.arange(len(t))+2
            dest = detector if np.ptp(color) < .001 else cube_check
            dest.append(-xy[idx, 1])
    detector, cube_check = np.array(detector).T, np.array(cube_check).T
    # A4 is channel-normalized. Use the cube trace common to A3 and A4 to
    # match plotting units. This is used only for the secondary extraction.
    for j in range(4):
        slope, offset = np.polyfit(cube_check[:, j], target[:, j], 1)
        corr = np.corrcoef(cube_check[:, j], target[:, j])[0, 1]
        if corr < .999:
            raise ValueError(f"Figures disagree for channel {j+1}: r={corr:.3f}")
        detector[:, j] = slope*detector[:, j]+offset
    return t, target, refs, detector


def decompose(flux, time, drift):
    a = np.column_stack((np.ones(len(time)), time-time.mean())) if drift else np.ones((len(time), 1))
    baseline = a @ np.linalg.lstsq(a, flux, rcond=None)[0]
    u, s, v = np.linalg.svd(flux-baseline, full_matrices=False)
    return baseline, u, s, v


def simulate_noise(rng, method, draws, t, target, refs, block):
    n = len(t)
    if method == "reference":
        # Draw whole reference traces to preserve fluctuations slow compared
        # with a single measurement. Pixel identities differ between bands.
        return np.stack([group[rng.integers(len(group), size=draws)] for group in refs], axis=-1)
    # Preserve simultaneous color covariance and autocorrelation. Take blocks
    # wholly from before the flare or after its 55-minute guard.
    quiet = (t < 0) | (t > 55)
    starts = np.array([i for i in range(n-block+1) if quiet[i:i+block].all()])
    chosen = rng.choice(starts, (draws, (n+block-1)//block))
    inds = (chosen[:, :, None]+np.arange(block)).reshape(draws, -1)[:, :n]
    return (target-target[quiet].mean(axis=0))[inds]


def spectrum(batch, time, drift):
    centered = batch-batch.mean(axis=1, keepdims=True)
    if drift:
        x = time-time.mean()
        centered -= x[None, :, None]*(np.sum(x[None, :, None]*centered, axis=1)/(x@x))[:, None, :]
    return np.linalg.svd(centered, compute_uv=False)


def run(t, data, refs, label, draws, rng):
    quiet = (t < 0) | (t > 55)
    sig = np.std(data[quiet], axis=0, ddof=1)
    if label == "cube":
        sig = np.array([np.median(np.std(r, axis=1, ddof=1)) for r in refs])
    standardized = data/sig
    records, power = [], []
    for method, block in ([("reference", 0)] if label=="cube" else [])+[("quiet", 3), ("quiet", 8)]:
        noise = simulate_noise(rng, method, draws, t, data, refs, block)/sig
        for drift in (False, True):
            b, u, s, v = decompose(standardized, t, drift)
            for rank in (1, 2):
                signal = b+(u[:, :rank]*s[:rank])@v[:rank]
                null_stats = spectrum(signal[None, :, :]+noise, t, drift)[:, rank]
                limit = np.quantile(null_stats, .95)
                records.append(dict(extraction=label, noise=method, block=block, drift=drift, null_rank=rank,
                                    singular_value=s[rank], null95=limit, draws=draws,
                                    exceedances=int(np.sum(null_stats>=s[rank])),
                                    fraction=(1+np.sum(null_stats>=s[rank]))/(1+draws)))
                if rank != 2 or not drift or block==3:
                    continue
                # One explicitly defined extra color direction, perpendicular
                # to both fitted spectra, with two possible localized times.
                spectral = v[2] # most discrepant direction in observed data
                for peak in (12., 32.):
                    pulse = np.exp(-.5*((t-peak)/5)**2)
                    for amplitude in (0., 1., 2., 3., 4., 6., 8., 12., 16., 24.):
                        injection = amplitude*pulse[:, None]*spectral
                        stats = spectrum(signal+injection+noise, t, drift)[:, rank]
                        power.append(dict(extraction=label, noise=method, block=block, peak_min=peak,
                                          amplitude_noise_norm=amplitude, power=np.mean(stats>limit)))
    return records, power, sig


def heldout(t, flux, sigma):
    """Infer scores from three simultaneous bands and predict the omitted channel."""
    y = flux/sigma
    records = []
    for lo in range(0, 50, 10):
        test = (t>=lo) & (t<lo+10)
        train = (t<lo-2) | (t>=lo+12)
        center = y[train].mean(axis=0)
        _, s, v = np.linalg.svd(y[train]-center, full_matrices=False)
        for rank in (1, 2, 3):
            # Probabilistic PCA with unit measurement variance after scaling.
            eigen = np.maximum(s[:rank]**2/(sum(train)-1)-1, 0)
            cov = (v[:rank].T*eigen)@v[:rank]+np.eye(4)
            for j in range(4):
                keep = np.arange(4)!=j
                pred = center[j]+(y[test][:, keep]-center[keep])@np.linalg.solve(cov[keep][:, keep],cov[keep,j])
                error = y[test, j]-pred
                records.append(dict(start_min=lo, rank=rank, band_um=BANDS[j], n=len(error),
                                    sse_sigma_units=float(error@error)))
    return records


def write(path, records):
    with path.open("w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=records[0])
        w.writeheader()
        w.writerows(records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--draws", type=int, default=4000)
    args = p.parse_args()
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    t, cube, refs, detector = extract(args.source)
    checks, powers, predictions = [], [], []
    rng = np.random.default_rng(764833)
    for label, data in (("cube", cube), ("detector", detector)):
        r, power, sig = run(t, data, refs, label, args.draws, rng)
        checks.extend(r)
        powers.extend(power)
        predictions.extend(dict(extraction=label, **row) for row in heldout(t, data, sig))
        print(label, len(t), 'noise in plot mJy', sig, 'time limits', t[[0,-1]])
    write(out/"rank_tests.csv", checks)
    write(out/"third_shape_recovery.csv", powers)
    write(out/"withheld_predictions.csv", predictions)
    np.savetxt(out/"light_curves.csv", np.column_stack((t,cube,detector)), delimiter=",", fmt="%.8g",
               header="time_min,"+",".join(f"{label}_{b:g}um" for label in ('cube','detector') for b in BANDS),
               comments="")


if __name__ == "__main__":
    main()
