"""Predict a hidden MIRI band with positive mixtures of early/late flare colors."""

import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import nnls

from sgra_miri_rank import BANDS, extract, write


LOG_NU = np.log(10/BANDS)
TILTS = np.exp(np.linspace(-4, 4, 801)[:, None]*LOG_NU)


def tilted_profiles(rows, shape, keep):
    basis = (shape*TILTS)[:, keep]
    length = np.linalg.norm(basis, axis=1)
    projection = rows[:, keep] @ (basis/length[:, None]).T
    idx = projection.argmax(axis=1)
    amp = np.maximum(projection[np.arange(len(rows)),idx], 0)/length[idx]
    return amp[:,None]*TILTS[idx]


def train_tilt(rows, shape):
    # The common shape contains constant band gains and static curvature.
    # Amplitude and the absolute zero of the spectral index are gauge choices.
    all_bands = np.ones(4, dtype=bool)
    for _ in range(100):
        factors = tilted_profiles(rows, shape, all_bands)
        new = np.sum(rows*factors,axis=0)/np.sum(factors**2,axis=0)
        slope, intercept = np.polyfit(LOG_NU, np.log(new/shape), 1)
        new /= np.exp(intercept+slope*LOG_NU)
        if np.max(abs(np.log(new/shape)))<1e-6:
            break
        shape=new
    return new


def predict(t, flux, sigma, intervals, baseline_mask):
    base = np.median(flux[baseline_mask], axis=0)
    y = (flux-base)/sigma
    output = []
    for start in range(0, 50, 10):
        train = (t<start-2) | (t>=start+12)
        test = (t>=start) & (t<start+10)
        colors = []
        for lo, hi in intervals:
            ix = train & (t>=lo) & (t<hi)
            if sum(ix)<2:
                raise ValueError("Too few training samples for a color")
            # Normalize to total flux before averaging colors to avoid fitting
            # the time profile of either peak. Units are fixed for all folds.
            spectra = y[ix]
            colors.append(np.mean(spectra/spectra.sum(axis=1, keepdims=True), axis=0))
        templates = np.array(colors)
        assert np.all(templates>0)
        # Best fixed spectrum in weighted total least squares on all training
        # rows at the same baseline, giving the one-color competitor full use
        # of the other measurements.
        one = np.linalg.svd(y[train],full_matrices=False)[2][:1]
        one *= np.sign(one[0,0])
        assert np.all(one>0)
        shape = train_tilt(y[train], one[0].copy())
        for j in range(4):
            factors = tilted_profiles(y[test], shape, np.arange(4)!=j)
            errors = (y[test,j]-shape[j]*factors[:,j])*sigma[j]
            output.append(dict(start_min=start, model='tilt', wavelength=BANDS[j], n=len(errors),
                               sqerror_mjy2=errors@errors))
        for model, shapes in [('one', one), ('two',templates)]:
            for j in range(4):
                other = np.arange(4)!=j
                errors = []
                for row in y[test]:
                    weights = nnls(shapes[:,other].T, row[other])[0]
                    errors.append((weights@shapes[:,j]-row[j])*sigma[j])
                output.append(dict(start_min=start, model=model, wavelength=BANDS[j], n=len(errors),
                                   sqerror_mjy2=sum(np.square(errors))))
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    args=p.parse_args()
    t,cube,refs,detector=extract(args.source)
    rows = []
    scales=np.array([np.median(r.std(axis=1,ddof=1)) for r in refs])
    for extraction,y in [('cube',cube),('detector',detector)]:
        for scale,sig in [('ref',scales),('quiet',y[(t<0)|(t>65)].std(axis=0,ddof=1))]:
            for window,intervals in [('peaks',[(10,28),(32,50)]),('broad',[(5,28),(30,53)])]:
                for bg,mask in [('pre',t<0),('both',(t<0)|(t>65))]:
                    trial=predict(t,y,sig,intervals,mask)
                    rows.extend(dict(extraction=extraction, scaling=scale, windows=window,
                                     baseline=bg, **row) for row in trial)
    write(args.output,rows)


if __name__=="__main__":
    main()
