"""Bound the observable difference between two mixed slopes and one varying slope."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sgra_miri_rank import BANDS, write

# Paper I Table A1 reference-pixel RMS on the observed-flux scale, in mJy.
RMS = np.array([.035, .097, .309, .540])


def excess_bound(wavelength, delta):
    x = np.log(wavelength/BANDS[0])
    length = np.log(BANDS[-1]/BANDS[0])
    return np.expm1(delta**2*x*(length-x)/8)


def check_constructive():
    # Construct the nonnegative mixture at fixed endpoint slopes, matching a
    # power law across both endpoints exactly, for many intermediate tilts.
    x = np.linspace(0, np.log(BANDS[-1]/BANDS[0]), 401)
    for delta in (.3, .4, .5, .8):
        high = np.exp(delta*x)
        for tilt in np.linspace(0, delta, 101):
            single = np.exp(tilt*x)
            w = np.expm1(tilt*x[-1])/np.expm1(delta*x[-1])
            mix = (1-w)+w*high
            gap = np.log(single/mix)
            assert 0 <= w <= 1 and abs(gap[-1]) < 1e-12
            assert (gap >= -1e-12).all() and (gap <= delta**2*x*(x[-1]-x)/8+1e-12).all()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    args=p.parse_args()
    check_constructive()
    data=np.loadtxt(args.results/"light_curves.csv",delimiter=",",skiprows=1)
    t=data[:,0]
    flare=(t>=0)&(t<50)
    rows=[]
    for label,y in [('cube',data[:,1:5]),('detector',data[:,5:])]:
        excursion=np.maximum(y-np.median(y[t<0],axis=0),0)
        for delta in [.3,.4,.5,.8]:
            ceiling=excess_bound(BANDS,delta)*excursion[flare]
            rows.append(dict(extraction=label,delta_index=delta,epochs=sum(flare),
                             peak_gap_at_8_mjy=ceiling[:,1].max(), peak_gap_at_12_mjy=ceiling[:,2].max(),
                             conditional_noise_distance_ceiling=np.linalg.norm(ceiling/RMS)))
    write(args.results/"spectral_resolution.csv",rows)

    fig,axes=plt.subplots(1,2,figsize=(10.6,4.4),layout='constrained')
    ax=axes[0]
    grid=np.geomspace(BANDS[0],BANDS[-1],250)
    for delta,color in zip((.3,.4,.5),('#8392a0','#005a78','#b86128'),strict=True):
        ax.plot(grid,100*excess_bound(grid,delta),label=f'Index span {delta:g}',color=color,lw=2)
    ax.scatter(BANDS,100*excess_bound(BANDS,.4),color='#005a78',zorder=3)
    ax.set(xlabel='Wavelength (μm)',ylabel='Maximum fractional separation (%)',
           title='How closely the spectra can agree')
    ax.legend(frameon=False,fontsize=9)
    ax=axes[1]
    with (args.results/"positive_templates.csv").open() as file:
        records=[r for r in csv.DictReader(file) if all(r[k]==v for k,v in
                 dict(extraction='cube',scaling='ref',windows='peaks',baseline='pre').items())]
    for model,label,offset,color in [('one','One fixed color',-.24,'#999d9f'),('two','Two fixed colors',0,'#005a78'),
                                     ('tilt','One changing slope',.24,'#b86128')]:
        errors=[]
        for w in BANDS:
            group=[r for r in records if r['model']==model and float(r['wavelength'])==w]
            errors.append(np.sqrt(sum(float(r['sqerror_mjy2']) for r in group)/sum(int(r['n']) for r in group)))
        ax.bar(np.arange(4)+offset,errors,.22,label=label,color=color)
    ax.set(xticks=np.arange(4),xticklabels=BANDS,xlabel='Withheld wavelength (μm)',
           ylabel='Held-out prediction error (mJy)',title='What the April 6 flare can distinguish')
    ax.legend(frameon=False,fontsize=9)
    for ax in axes:
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.2)
    fig.savefig(args.results/"spectral_resolution.png",dpi=200)


if __name__=='__main__':
    main()
