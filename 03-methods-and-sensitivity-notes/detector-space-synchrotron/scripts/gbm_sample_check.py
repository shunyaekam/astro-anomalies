"""Fixed-window transfer check of the GBM count test on the eight-burst Yu sample."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from gbm_count_witness import GROUPS,read_detector,score,train,slope_envelope
from gbm_joint_witness import BGO,joint
from synchrotron_response import envelopes,maximum

CASES={'090902462':('n0','b0'),'100724029':('n0','b0'),'100826957':('n7','b1'),
       '101123952':('n9','b1'),'120526303':('n4','b0'),'130427324':('n6','b1'),
       '130504978':('n2','b0'),'130606497':('n7','b1')}
OFF=[(-240,-160),(160,240)]


TIME_DET={'090902462':'n1','100724029':'n1','100826957':'n8','101123952':'na',
          '120526303':'n5','130504978':'n9','130606497':'n8'}


def choose_window(root,trigger,dets,peak):
    limits=(0.,140.) if peak else (2.,12.)
    edges=list(limits)
    for det in dets:
        stem=f'glg_cspec_{det}_bn{trigger}_'
        files=sorted(root.glob(stem+'*.rsp2')) or sorted(root.glob(stem+'*.rsp'))
        with fits.open(files[-1]) as h:
            for z in h[2:]:
                for key in ('TSTART','TSTOP'):
                    t=z.header[key]-h[0].header['TRIGTIME']
                    if limits[0]<t<limits[1]:
                        edges.append(t)
    edges=np.unique(edges)
    if not peak:
        i=np.argmax(np.diff(edges))
        return edges[i:i+2]
    timing=TIME_DET[trigger]
    assert timing not in dets
    with fits.open(next(root.glob(f'glg_cspec_{timing}_bn{trigger}_*.pha'))) as h:
        d=h['SPECTRUM'].data
        clock=h[0].header['TRIGTIME']
        t=d['TIME']-clock
        stop=d['ENDTIME']-clock
        e=h['EBOUNDS'].data
        center=np.sqrt(e['E_MIN']*e['E_MAX'])
        counts=d['COUNTS'][:,(center>=50)&(center<300)].sum(axis=1)
        exp=d['EXPOSURE']
        quality=d['QUALITY']
        candidates=[]
        for i in np.flatnonzero((t>=0)&(t<140)):
            group=slice(i,i+4)
            if i+3>=len(t) or abs(stop[i+3]-t[i]-4.096)>.03 or np.any(quality[group]) or np.any(exp[group]<=0):
                continue
            if not any(a-1e-5<=t[i] and stop[i+3]<=b+1e-5 for a,b in zip(edges[:-1],edges[1:])):
                continue
            candidates.append((counts[group].sum()/exp[group].sum(),t[i],stop[i+3]))
    if not candidates:
        raise ValueError(f'No eligible timing windows for {trigger}')
    return max(candidates)[1:]


def run(root,trigger,dets,peak=False):
    if trigger=='130427324':
        return dict(status='Excluded: severe pulse pile-up in the main emission')
    epoch=choose_window(root,trigger,dets,peak)
    def data(background):
        a,b=[read_detector(root,trigger,d,epoch,background,g) for d,g in zip(dets,[GROUPS,BGO])]
        assert np.allclose(a[3],b[3])
        r=max(a[2],b[2])
        rng=np.random.default_rng(int(trigger)+72)
        off=np.r_[rng.binomial(a[1].astype(int),a[2]/r),rng.binomial(b[1].astype(int),b[2]/r)]
        return np.r_[a[0],b[0]].astype(int),off,r,a[3],joint(*a[4:],*b[4:])
    on,off,r,ep,resp=data(OFF)
    rng=np.random.default_rng(int(trigger))
    train_on=rng.binomial(on,.5)
    train_off=rng.binomial(off,.5)
    p=(train_on-r*train_off)/(train_on-r*train_off).sum()
    v,L,U,tail=envelopes(*resp,steps=2000,sub=12)
    y=train(p,np.vstack([v,tail]))
    signal=(on-train_on)-r*(off-train_off)
    ans=dict(status='analyzed',seconds=ep,heldout_net=signal.sum(),weights=y.tolist(),
             train_on=train_on.tolist(),train_off=train_off.tolist(),on=on.tolist(),off=off.tolist(),alpha=r)
    if np.ptp(y)<1e-5:
        ans['status']='No separating contrast in training'
        return ans
    for err in [0,.05,.1]:
        cap=maximum(y,L,U,tail,err)
        ans[str(err)]=score(on-train_on,off-train_off,r,y,cap,error_rate=.05/16)
    # Model-agnostic verification of the hard-slope-only test on the same split.
    hull=slope_envelope(*resp)
    y2=train(p,hull)
    if np.ptp(y2)>1e-5:
        ans['slope_only']=score(on-train_on,off-train_off,r,y2,(hull@y2).max(),error_rate=.05/16)
    return ans


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--peak',action='store_true')
    args=p.parse_args()
    results={}
    for t,det in CASES.items():
        results[t]=run(args.root,t,det,args.peak)
        print(t,results[t].get('0',{}),flush=True)
    args.out.write_text(json.dumps(results,indent=2)+'\n')
