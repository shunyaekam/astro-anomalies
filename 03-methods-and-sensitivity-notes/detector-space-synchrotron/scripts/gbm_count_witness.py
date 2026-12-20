"""Train a bounded spectral contrast on one GBM detector and test on another."""

import numpy as np
from astropy.io import fits
from scipy.optimize import linprog
from scipy.stats import beta

EDGES=np.array([12,25,45,65,95,140,210,320,480,700,900])
GROUPS=[(a,b) for a,b in zip(EDGES[:-1],EDGES[1:]) if a!=25]


def simplex(rows):
    rows=np.array(rows)
    norm=rows.sum(axis=1)
    return rows[norm>0]/norm[norm>0,None]


def group_response(hdu, groups, offset):
    d=hdu.data
    starts=d['F_CHAN']
    lengths=d['N_CHAN']
    out=np.zeros((len(d),len(groups)))
    for i in range(len(d)):
        j=0
        for start,n in zip(np.atleast_1d(starts[i])[:d['N_GRP'][i]],
                           np.atleast_1d(lengths[i])[:d['N_GRP'][i]]):
            chan=np.arange(int(start)-offset,int(start)-offset+int(n))
            assert np.all((chan>=0)&(chan<len(groups[0])))
            vals=np.atleast_1d(d['MATRIX'][i])[j:j+n]
            out[i]+=np.array([vals[g[chan]].sum() for g in groups])
            j+=n
    return out


def slope_envelope(lo,hi,R):
    # All photon spectra with E^(2/3) N(E) nonincreasing.
    bins=3*(hi**(1/3)-lo**(1/3))[:,None]*R
    return simplex(np.cumsum(bins,axis=0))


def read_detector(root,trigger,det,epoch,off,band_groups=GROUPS):
    stem=f'glg_cspec_{det}_bn{trigger}_'
    with fits.open(next(root.glob(stem+'*.pha'))) as h:
        d=h['SPECTRUM'].data
        clock=h[0].header['TRIGTIME']
        t=d['TIME']-clock
        stop=d['ENDTIME']-clock
        eb=h['EBOUNDS'].data
        center=np.sqrt(eb['E_MIN']*eb['E_MAX'])
        groups=[(center>=a)&(center<b) for a,b in band_groups]
        good=(d['QUALITY']==0)&(d['EXPOSURE']>0)
        def select(windows):
            mask=good&np.logical_or.reduce([(t>=a-1e-5)&(stop<=b+1e-5) for a,b in windows])
            if not mask.any(): raise ValueError(f'No bins for {windows}')
            counts=d['COUNTS'][mask].sum(axis=0)
            return np.array([counts[g].sum() for g in groups]),float(d['EXPOSURE'][mask].sum()),[t[mask].min(),stop[mask].max()]
        on,ton,used=select([epoch])
        back,toff,_=select(off)
    response_files=sorted(root.glob(stem+'*.rsp2')) or sorted(root.glob(stem+'*.rsp'))
    with fits.open(response_files[-1]) as h:
        assert np.allclose(eb['E_MIN'],h['EBOUNDS'].data['E_MIN'],atol=.001)
        cover=[x for x in h[2:] if x.header['TSTART']-clock<=used[0]+1e-4 and x.header['TSTOP']-clock>=used[1]-1e-4]
        assert len(cover)==1, 'Segment requires multiple spacecraft responses'
        rsp=cover[0]
        # GBM response F_CHAN uses 1 for its first channel, independently of EBOUNDS labels.
        assert min(min(v) for v in rsp.data['F_CHAN'])==1 and max(max(f+n-1) for f,n in zip(rsp.data['F_CHAN'],rsp.data['N_CHAN']))==128
        R=group_response(rsp,groups,1)
        lo,hi=[rsp.data[name].astype(float) for name in ['ENERG_LO','ENERG_HI']]
    return on.astype(float),back.astype(float),ton/toff,used,lo,hi,R*ton


def train(p,vertices):
    dim=len(p)
    fit=linprog(np.r_[-p,1],A_ub=np.column_stack([vertices,-np.ones(len(vertices))]),
                b_ub=np.zeros(len(vertices)),bounds=[(0,1)]*dim+[(0,1)],method='highs')
    assert fit.success
    return fit.x[:-1]


def score(on,off,alpha,y,cap,miscal=.0,error_rate=.05):
    # Multiplicative shifts of either sign in each analyzed response group.
    cap=(1+miscal)*cap/((1+miscal)*cap+(1-miscal)*(1-cap))
    n,m=on.sum(),off.sum()
    p_on,p_off=(on@y)/n,(off@y)/m
    net=(on-alpha*off)@y/(n-alpha*m)
    # Joint one-sided coverage >= 95% for this single fixed contrast.
    tail=error_rate/4
    on_lo=p_on-np.sqrt(-np.log(tail)/(2*n))
    off_hi=p_off+np.sqrt(-np.log(tail)/(2*m))
    qlo=beta.ppf(tail,m,n+1)
    qhi=beta.ppf(1-tail,m+1,n)
    r=alpha*np.array([qlo/(1-qlo),qhi/(1-qhi)])
    lower=min((on_lo-v*off_hi)/(1-v) for v in r) if r[1]<1 else 0
    return dict(observed=float(net),cap=float(cap),lower95_score=float(lower),
                outside_point=max(0.,float((net-cap)/(1-cap))),
                outside_lower95=max(0.,float((lower-cap)/(1-cap))))
