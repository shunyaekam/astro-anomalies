"""Independent kernel check, conditional injection test, and detector-contrast figure."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import kv
from scipy.stats import beta
from gbm_joint_witness import sample, OFF
from gbm_count_witness import simplex
from synchrotron_response import integral_brackets


def main(root,out):
    data=json.loads((out/'gbm_joint.json').read_text())
    report=data['early']['single_electron']
    y=np.array(report['weights'])
    on,off,r,_,resp=sample(root,(0,12.54),'validate',OFF)
    lo,hi,R=resp
    evaluate=integral_brackets()
    for x in np.geomspace(.0001,80,55):
        val=quad(lambda q:kv(5/3,q),x,np.inf,epsabs=1e-70,epsrel=2e-10)[0]
        assert evaluate(x,False)<=val<=evaluate(x,True)
    # Cross-check folds using independently evaluated Bessel integrals on a table,
    # Gauss integration per true-energy bin, and randomly displaced critical energies.
    zs=np.geomspace(2e-6,80,800)
    exact=np.array([quad(lambda u:np.exp(u)*kv(5/3,np.exp(u)),
                         np.log(z),np.log(750),epsabs=1e-65,epsrel=2e-10)[0] for z in zs])
    assert np.all(np.isfinite(exact)) and np.all(exact>0)
    x,w=np.polynomial.legendre.leggauss(12)
    E=(hi[:,None]+lo[:,None]+(hi-lo)[:,None]*x)/2
    width=(hi-lo)[:,None]*w/2
    rng=np.random.default_rng(98213)
    spectra=[]
    for ec in 10**rng.uniform(0,6,400):
        z=E/ec
        psi=np.exp(np.interp(np.log(z),np.log(zs),np.log(exact)))
        psi[z>80]=0.
        spectra.append((psi*width).sum(axis=1)@R)
    assert np.all(np.isfinite(spectra))
    points=simplex(spectra)
    assert (points@y).max()<=report['nominal']['cap']+1e-8
    # Choose the hardest-to-distinguish null for this fixed contrast in the
    # reference library. Source normalization and off background match the test.
    null=points[np.argmax(points@y)]
    planck=E**2*np.exp(-E/250)/(-np.expm1(-E/250))
    thermal=(planck*width).sum(axis=1)@R
    thermal/=thermal.sum()
    cap=report['nominal']['cap']
    results=[]
    draws=2500
    for frac in [0,.05,.15,.30,.60,1]:
        p=(1-frac)*null+frac*thermal
        n=rng.poisson((on.sum()-r*off.sum())*p+r*off,(draws,len(p)))
        m=rng.poisson(off,(draws,len(p)))
        nsum,msum=n.sum(axis=1),m.sum(axis=1)
        tail=.05/4
        low=n@y/nsum-np.sqrt(-np.log(tail)/(2*nsum))
        high=m@y/msum+np.sqrt(-np.log(tail)/(2*msum))
        qlo=beta.ppf(tail,msum,nsum+1)
        qhi=beta.ppf(1-tail,msum+1,nsum)
        a=r*qlo/(1-qlo)
        b=r*qhi/(1-qhi)
        lower=np.minimum((low-a*high)/(1-a),(low-b*high)/(1-b))
        recovered=np.maximum(0,(lower-cap)/(1-cap))
        results.append(dict(injected_source_count_fraction=frac,trials=draws,
                            fraction_flagged=float(np.mean(recovered>0)),
                            fraction_bound_exceeded_injection=float(np.mean(recovered>frac))))
    (out/'gbm_validation.json').write_text(json.dumps(dict(independent_kernels=len(points),
            max_independent_score=float((points@y).max()),thermal_score=float(thermal@y),
            simulations=results),indent=2)+'\n')
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4),layout='constrained',gridspec_kw={'width_ratios':[1,1.35]})
    labels=['Nominal','5% per band','10% per band','20% detector scale']
    keys=['nominal','stress_0.05','stress_0.1','cross_normalization_20pct']
    yy=np.arange(4)
    ax.barh(yy,[100*report[k]['outside_lower95'] for k in keys],color='#12636d')
    ax.set(yticks=yy,yticklabels=labels,xlabel='Lower bound on other source counts (%)',
           title='GRB 090902B, early emission',xlim=(0,6))
    ax.invert_yaxis()
    fixed=json.loads((out/'gbm_sample.json').read_text())
    peak=json.loads((out/'gbm_peak.json').read_text())
    tags=[k for k in fixed if '0' in fixed[k]]
    for j,(a,name,color) in enumerate([(fixed,'Fixed window','#803f57'),(peak,'Bright window','#156575')]):
        xs=[a[k]['heldout_net'] for k in tags]
        ys=[100*a[k]['0']['outside_lower95'] for k in tags]
        bx.scatter(xs,ys,marker='o' if j==0 else 'x',s=42,label=name,color=color)
    bx.set(xscale='log',ylim=(-.3,5.7),xlabel='Held-out source counts after background subtraction',
           ylabel='Simultaneous lower bound (%)',title='Seven usable bursts, nominal response')
    bx.legend(frameon=False,fontsize=9)
    for a in [ax,bx]:a.spines[['right','top']].set_visible(False)
    fig.savefig(out/'gbm_witness.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    args=p.parse_args();main(args.root,args.out)
