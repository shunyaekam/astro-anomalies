"""Necessary waveform-independent timing test for a fixed two-path impulse response."""

import argparse
from pathlib import Path
import numpy as np

from sgra_miri_rank import extract, simulate_noise, write


def delayed_matrix(series, lag, drift):
    # Same number of rows for all trial lags. Slices preserve the reuse of
    # a noise sample when it occurs in both halves at different times.
    h = np.concatenate((series[..., 14:, :], series[..., 14-lag:-lag, :]), axis=-1)
    h -= h.mean(axis=-2, keepdims=True)
    if drift:
        x=np.arange(h.shape[-2], dtype=float)
        x-=x.mean()
        coeff=(x @ h)/(x@x)
        h -= x[:,None]*np.expand_dims(coeff, axis=-2)
    return h


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    t,cube,refs,detector=extract(args.source)
    cadence=np.median(np.diff(t))
    assert np.max(np.abs(np.diff(t)-cadence))<.02
    rows=[]
    rng=np.random.default_rng(59184)
    for label,y in [('cube',cube),('detector',detector)]:
        quiet=(t<0)|(t>55)
        sig=(np.array([np.median(r.std(axis=1,ddof=1)) for r in refs]) if label=='cube' else
             y[quiet].std(axis=0,ddof=1))
        for method in (('reference','quiet') if label=='cube' else ('quiet',)):
            noise=simulate_noise(rng,method,2000,t,y,refs,8)/sig
            for drift in (False,True):
                for k in range(1,15):
                    v=np.linalg.svd(delayed_matrix(y/sig,k,drift),compute_uv=False)[3]
                    # Under the null the noise-free fourth singular value is
                    # zero. Weyl's inequality bounds its observed value by the
                    # largest singular value of the additive error matrix.
                    bounds=np.linalg.svd(delayed_matrix(noise,k,drift),compute_uv=False)[:,0]
                    rows.append(dict(extraction=label,noise=method,drift=drift,lag_steps=k,
                                     lag_min=k*cadence,rows=len(t)-14,observed_s4=v,
                                     conservative_limit95=np.quantile(bounds,.95),
                                     observed_to_limit=v/np.quantile(bounds,.95)))
    write(args.output,rows)


if __name__=='__main__':
    main()
