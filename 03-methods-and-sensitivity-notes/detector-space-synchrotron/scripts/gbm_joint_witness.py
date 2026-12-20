"""Held-out NaI and BGO test of arbitrary classical synchrotron mixtures."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from gbm_count_witness import read_detector, train, score, GROUPS, slope_envelope
from synchrotron_response import envelopes, maximum

BGO=list(zip([300,500,800,1250,2000,3200,5000,8000,12500],
             [500,800,1250,2000,3200,5000,8000,12500,20000]))
OFF=[(-90,-30),(60,120)]


def joint(lo1,hi1,r1,lo2,hi2,r2):
    edges=np.unique(np.r_[lo1,hi1,lo2,hi2])
    mid=(edges[:-1]+edges[1:])/2
    def expand(lo,hi,r):
        idx=np.minimum(np.searchsorted(hi,mid),len(hi)-1)
        valid=(mid>=lo[idx])&(mid<=hi[idx])
        return r[idx]*valid[:,None]
    return edges[:-1],edges[1:],np.column_stack([expand(lo1,hi1,r1),expand(lo2,hi2,r2)])


def sample(root,ep,side,background):
    # Disjoint NaI detectors, and a Poisson split of BGO for both exposures.
    n=read_detector(root,'090902462','n0' if side=='train' else 'n1',ep,background)
    b=read_detector(root,'090902462','b0',ep,background,BGO)
    assert np.allclose(n[3],b[3])
    def split(counts,seed):
        take=np.random.default_rng(seed).binomial(counts.astype(int),.5)
        return take if side=='train' else counts-take
    on=np.r_[n[0],split(b[0],642182)]
    backs=[n[1],split(b[1],760021)]
    ratios=[n[2],b[2]]
    alpha=max(ratios)
    rng=np.random.default_rng(67391 if side=='train' else 39277)
    off=np.concatenate([rng.binomial(c.astype(int),a/alpha) for c,a in zip(backs,ratios)])
    response=joint(*n[4:],b[4],b[5],b[6]*.5)
    return on,off,alpha,n[3],response


def analyze(root,ep):
    on,off,r,_,resp=sample(root,ep,'train',OFF)
    v,_,_,tail=envelopes(*resp)
    p=(on-r*off)/(on-r*off).sum()
    weights={'single_electron':train(p,np.vstack((v,tail))),
             'slope_only':train(p,slope_envelope(*resp))}
    on,off,r,used,resp=sample(root,ep,'validate',OFF)
    v,L,U,tail=envelopes(*resp,steps=2600,sub=12)
    result={'used_seconds':used,'source_counts_net':float((on-r*off).sum()),
            'on':on.tolist(),'off':off.tolist(),'alpha':r}
    for key,y in weights.items():
        if np.ptp(y)<1e-6:
            result[key]={'message':'No separating contrast in training'}
            continue
        cap=maximum(y,L,U,tail) if key=='single_electron' else (slope_envelope(*resp)@y).max()
        row={'weights':y.tolist(),'nominal':score(on,off,r,y,cap)}
        if key=='single_electron':
            row['sampled_peak']=float((v@y).max())
            for label,target in [('finite_count',row['nominal']['lower95_score']),('central',row['nominal']['observed'])]:
                def difference(e):
                    return maximum(y,L,U,tail,e)-target
                row['calibration_tolerance_'+label]=(float(brentq(difference,0,.99)) if difference(0)<0 and difference(.99)>0 else 0.)
            # Cross-normalization can move every BGO channel together. A ratio
            # of positive linear functions has its extrema at the two endpoints.
            cross=[]
            for ratio in [.8,1.2]:
                gain=np.r_[np.ones(len(GROUPS)),np.full(len(BGO),ratio)]
                tail_scaled=tail*gain
                tail_scaled/=tail_scaled.sum(axis=1)[:,None]
                cross.append(maximum(y,L*gain,U*gain,tail_scaled))
            row['cross_normalization_20pct']=score(on,off,r,y,max(cross))
        for shift in [.05,.1,.15,.2]:
            if key=='single_electron':
                row[f'stress_{shift}']=score(on,off,r,y,maximum(y,L,U,tail,shift))
            else:
                row[f'stress_{shift}']=score(on,off,r,y,cap,shift)
        for label,bg in [('before',OFF[:1]),('after',OFF[1:])]:
            n,b,a,_,_=sample(root,ep,'validate',bg)
            row[label]=score(n,b,a,y,cap)
        result[key]=row
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('out',type=Path)
    args=p.parse_args()
    result={name:analyze(args.root,ep) for name,ep in [('early',(0,12.54)),('late',(12.54,24.58))]}
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    for k,v in result.items():
        print(k,v['used_seconds'],[(key,v[key].get('nominal'),v[key].get('stress_0.1')) for key in ['single_electron','slope_only']])
