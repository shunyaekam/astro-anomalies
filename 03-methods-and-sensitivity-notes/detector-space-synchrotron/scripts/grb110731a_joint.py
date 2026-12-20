"""Frozen GBM transfer test and independent Swift/BAT feasibility test for GRB 110731A."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.integrate import quad
from scipy.optimize import brentq, linprog, nnls
from scipy.special import kv, kl_div, rel_entr
from scipy.stats import beta, norm

from gbm_count_witness import GROUPS, group_response, score, train, read_detector
from gbm_joint_witness import BGO, joint
from gbm_sample_check import OFF, run
from synchrotron_response import envelopes, integral_brackets, maximum

TRIGGER = '110731465'
DETECTORS = ('n0', 'b0')


def direct_synchrotron(ec,lo,hi,response):
    """Integrate the Bessel kernel in reversed integration order, per incident-energy bin."""
    def integrate_kernel(a,b,origin):
        if a >= 710.:
            return 0.
        def integrand(log_u):
            u=np.exp(log_u)
            return (u-origin)*u*kv(5./3,u) if origin is not None else u*kv(5./3,u)
        return quad(integrand,np.log(a),np.log(min(b,710.)),epsabs=1e-30,epsrel=2e-10)[0]
    integrals=np.array([ec*integrate_kernel(a/ec,b/ec,a/ec) +
                        (b-a)*integrate_kernel(b/ec,710.,None) for a,b in zip(lo,hi)])
    return integrals@response


def bat_test(root):
    with fits.open(root/'sw00458448000b_avg.pha') as pha, fits.open(root/'sw00458448000b_avg.rsp') as rsp:
        table = pha['SPECTRUM']
        h = table.header
        assert h['QUALITY'] == 0 and not h['CLOCKAPP']
        eb = pha['EBOUNDS'].data
        np.testing.assert_array_equal(eb['CHANNEL'], rsp['EBOUNDS'].data['CHANNEL'])
        for k in ('E_MIN','E_MAX'):
            np.testing.assert_allclose(eb[k], rsp['EBOUNDS'].data[k])
        use = np.flatnonzero((np.sqrt(eb['E_MIN']*eb['E_MAX'])>=15) &
                             (np.sqrt(eb['E_MIN']*eb['E_MAX'])<=150))
        masks = [eb['CHANNEL']==ch for ch in eb['CHANNEL'][use]]
        rate, sd = (table.data[k][use].astype(float) for k in ('RATE','STAT_ERR'))
        assert np.all(sd>0)
        gti = pha['STDGTI'].data
        assert len(gti)==1 and abs(gti['STOP'][0]-gti['START'][0]-h['EXPOSURE'])<.01
        # NASA Swift time guide for CLOCKAPP=F. Work in UTC first to include leap seconds.
        utc = Time(h['MJDREFI'], (np.array([gti['START'][0], gti['STOP'][0], h['TRIGTIME']])
                                  + h['UTCFINIT'])/86400, format='mjd', scale='utc')
        matrix = rsp['SPECRESP MATRIX']
        R = group_response(matrix,masks,matrix.header['TLMIN4'])
        assert R.min() >= 0
        lo,hi = (matrix.data[k].astype(float) for k in ('ENERG_LO','ENERG_HI'))
        sysrange = table.data['SYS_ERR'][use]
    # Exhibit a finite mixture by bounding both sides of every folded integral.
    critical = np.geomspace(1,1e5,251)
    edges = lo[:,None]*(hi/lo)[:,None]**np.linspace(0,1,49)
    width = np.diff(edges)
    lookup = integral_brackets()
    def bounds(nodes, high):
        part = [(lookup(nodes[None,:,:]/energy[:,None,None],high)*width).sum(axis=2)@R
                for energy in np.array_split(critical,12)]
        return np.concatenate(part)
    low, high = bounds(edges[:,1:],False), bounds(edges[:,:-1],True)
    mid=(low+high)/2
    scale=mid.sum(axis=1)
    low,high=low/scale[:,None],high/scale[:,None]
    n=len(use)
    # Minimize the worst standardized residual, enclosing rather than sampling kernel error.
    A=np.vstack([np.column_stack([high.T/sd[:,None],-np.ones(n)]),
                 np.column_stack([-low.T/sd[:,None],-np.ones(n)])])
    solution=linprog(np.r_[np.zeros(len(critical)),1],A_ub=A,b_ub=np.r_[rate/sd,-rate/sd],
                     bounds=(0,None),method='highs')
    if not solution.success:
        raise RuntimeError(solution.message)
    weights=solution.x[:-1]
    residual=max(np.max((weights@high-rate)/sd),np.max((rate-weights@low)/sd))
    # Independent check of each selected template by integration in the reverse order.
    # Integrate (u-a) K_5/3(u) between a and b, then add the tail from b to infinity.
    exact=np.zeros(n)
    for k in np.flatnonzero(weights>0):
        ec=critical[k]
        folded=direct_synchrotron(ec,lo,hi,R)
        exact+=weights[k]*folded/scale[k]
    assert np.all(exact >= weights@low-1e-12) and np.all(exact <= weights@high+1e-12)
    cutoff=norm.isf(.025/(2*n))
    np.testing.assert_allclose(residual,solution.fun,atol=1e-6)
    report=dict(channels=n, nominal_channel_range_keV=[float(eb['E_MIN'][use[0]]),float(eb['E_MAX'][use[-1]])],
                utc_gti=utc[:2].isot.tolist(), swift_trigger_utc=utc[2].isot,
                simultaneous_cutoff_sigma=cutoff, max_enclosed_residual_sigma=residual,
                feasible_at_nominal=bool(residual<=cutoff),
                independent_max_residual_sigma=float(np.max(abs(exact-rate)/sd)),
                selected_rates_sys_err_range=[float(sysrange.min()),float(sysrange.max())],
                mixture=[dict(critical_energy_keV=float(e), response_normalized_weight=float(w),
                              kernel_normalizer=float(v)) for e,w,v in zip(critical,weights,scale) if w>0])
    # Diagnostic with a different loss. Channel covariance is unavailable for this fit.
    chi_weights,_=nnls((mid/scale[:,None]).T/sd[:,None],rate/sd,maxiter=6000)
    chi_pred=np.zeros(n)
    for k in np.flatnonzero(chi_weights):
        kernel=direct_synchrotron(critical[k],lo,hi,R)
        chi_pred+=chi_weights[k]*kernel/kernel.sum()
    report['exploratory_diagonal_sum_squared_residuals']=float(np.sum(((rate-chi_pred)/sd)**2))
    report['channel_energy_keV']=np.sqrt(eb['E_MIN'][use]*eb['E_MAX'][use]).tolist()
    report['exact_residual_in_stat_sigma']=((rate-exact)/sd).tolist()
    return report,utc[:2]


def gbm_detector(root,det,band,utc):
    stem=f'glg_cspec_{det}_bn{TRIGGER}_v00'
    with fits.open(root/(stem+'.pha')) as f:
        h=f[0].header
        trig=h['TRIGTIME']
        reference=Time(h['MJDREFI'],h['MJDREFF'],format='mjd',scale='tt')
        limits=(utc-reference).sec-trig
        d=f['SPECTRUM'].data
        eb=f['EBOUNDS'].data
        mid=np.sqrt(eb['E_MIN']*eb['E_MAX'])
        groups=[(mid>=a)&(mid<b) for a,b in band]
        t=d['TIME']-trig
        stop=d['ENDTIME']-trig
        valid=(d['QUALITY']==0)&(d['EXPOSURE']>0)
        used=valid&(t>=limits[0])&(stop<=limits[1])
        off=valid&np.logical_or.reduce([(t>=a)&(stop<=b) for a,b in OFF])
        def count(mask):
            raw=d['COUNTS'][mask].sum(axis=0)
            return np.array([raw[g].sum() for g in groups],dtype=np.int64)
        on,back=count(used),count(off)
        exp=d['EXPOSURE'][used].astype(float)
        alpha=exp.sum()/d['EXPOSURE'][off].sum(dtype=float)
        start,end=t[used],stop[used]
    responses=[]
    with fits.open(root/(stem+'.rsp2')) as f:
        np.testing.assert_allclose(eb['E_MIN'],f['EBOUNDS'].data['E_MIN'],atol=.001)
        for hdu in f[2:]:
            a,b=(hdu.header[k]-trig for k in ('TSTART','TSTOP'))
            if b<=start[0] or a>=end[-1]:
                continue
            R=group_response(hdu,groups,1)
            lo,hi=(hdu.data[k].astype(float) for k in ('ENERG_LO','ENERG_HI'))
            responses.append((a,b,lo,hi,R))
    return on,back,alpha,exp,start,end,limits,responses


def gbm_matched(root,utc):
    a,b=[gbm_detector(root,d,band,utc) for d,band in zip(DETECTORS,(GROUPS,BGO))]
    np.testing.assert_array_equal(a[4:6],b[4:6])
    start,end=a[4:6]
    np.testing.assert_allclose(start[1:],end[:-1],rtol=0,atol=1e-5)
    alpha=max(a[2],b[2])
    rng=np.random.default_rng(int(TRIGGER)+72)
    off=np.r_[rng.binomial(a[1],a[2]/alpha),rng.binomial(b[1],b[2]/alpha)]
    on=np.r_[a[0],b[0]]
    rng=np.random.default_rng(int(TRIGGER))
    train_on=rng.binomial(on,.5)
    train_off=rng.binomial(off,.5)
    signal=train_on-alpha*train_off
    # An evolving burst may mix different spectra across spacecraft responses.
    # Within each response allow the observed range of detector livetime ratios.
    families=[]
    coverage=np.zeros(len(start))
    for ra in a[-1]:
        for rb in b[-1]:
            left,right=max(ra[0],rb[0]),min(ra[1],rb[1])
            overlap=np.maximum(0,np.minimum(right,end)-np.maximum(left,start))
            keep=overlap>0
            if not np.any(keep):
                continue
            coverage+=overlap
            ratios=b[3][keep]/a[3][keep]
            for ratio in np.unique([ratios.min(),ratios.max()]):
                response=joint(*ra[2:],rb[2],rb[3],rb[4]*ratio)
                families.append(envelopes(*response,steps=2000,sub=12))
    np.testing.assert_allclose(coverage,end-start,rtol=0,atol=3e-4)
    vertices=np.vstack([vals for v,_,_,tail in families for vals in (v,tail)])
    y=train(signal/signal.sum(),vertices)
    results=dict(target_seconds=a[6].tolist(),gbm_seconds=[start[0],end[-1]],
                 used_bins=len(start),response_pairs=len(families),
                 heldout_net=float(((on-train_on)-alpha*(off-train_off)).sum()),weights=y.tolist())
    if np.ptp(y)<1e-5:
        results['status']='No separating contrast in training'
        return results
    for stress in (0,.05,.1):
        cap=max(maximum(y,L,U,tail,stress) for _,L,U,tail in families)
        results[str(stress)]=score(on-train_on,off-train_off,alpha,y,cap,error_rate=.05/16)
    return results


def design_power(ordinary,thermal,fraction,nsource,background,alpha,vertices,L,U,tail):
    """Exploratory exposure planning for one specified simulated alternative."""
    target=(1-fraction)*ordinary+fraction*thermal
    y=train(target,vertices)
    if np.ptp(y)<1e-5:
        return {'status':'No separating contrast in sampled family'}
    caps={str(e):maximum(y,L,U,tail,e) for e in (0.,.05,.1)}
    # Fixed oracle weights may use the specified simulated spectrum, never observed test data.
    rng=np.random.default_rng(611+round(100*fraction))
    counts={}
    prob=.05/(16*4)
    for multiple in (1,4,16,64,256):
        on=rng.poisson(multiple*(nsource*target+alpha*background),size=(1000,len(y)))
        off=rng.poisson(multiple*background,size=on.shape)
        n,m=on.sum(axis=1),off.sum(axis=1)
        on_lo=(on@y)/n-np.sqrt(-np.log(prob)/(2*n))
        off_hi=(off@y)/m+np.sqrt(-np.log(prob)/(2*m))
        q=beta.ppf(np.array([[prob],[1-prob]]),m,n+1)
        ratio=alpha*q/(1-q)
        lower=np.where(ratio[1]<1,((on_lo-ratio*off_hi)/(1-ratio)).min(axis=0),0.)
        counts[str(multiple)]={k:int((lower>v).sum()) for k,v in caps.items()}
        np.testing.assert_allclose(lower[0],score(on[0],off[0],alpha,y,caps['0.0'],
                                    error_rate=.05/16)['lower95_score'],atol=1e-12)
    return dict(source_score=float(target@y),caps=caps,detections_by_count_multiplier=counts,
                trials_per_multiplier=1000)


def calibration_witness(lo,hi,R,nsource,expected_background, native=False):
    """Construct an explicit all-synchrotron alternative with perturbed group gains.

    Finite template grid supplies candidate mixtures. Independent quadrature verifies
    the reported sufficient gain budget. It is an upper bound on the minimum required.
    """
    ec=np.unique(np.r_[np.geomspace(50,2500,241),300.])
    x,w=np.polynomial.legendre.leggauss(24)
    E=(lo+hi)[:,None]/2+(hi-lo)[:,None]*x/2
    lookup=integral_brackets()
    search=[]
    for energy in ec:
        spec=(lookup(E/energy,True)+lookup(E/energy,False))/2
        p=((hi-lo)/2*(spec@w))@R
        search.append(p/p.sum())
    search=np.array(search)
    base=direct_synchrotron(300.,lo,hi,R)
    base/=base.sum()
    bp=((hi-lo)/2*((E**2/np.expm1(np.minimum(E/250,700)))@w))@R
    bp/=bp.sum()
    result={}
    for fraction in (.05,.15,.5):
        target=(1-fraction)*base+fraction*bp
        result[str(fraction)]={}
        if not native:
            ratios=search.T/target[:,None]
            # Discard badly scaled trial columns. Only the exhibited solution matters.
            good=ratios.max(axis=0)<1e8
            A=np.r_[ratios[:,good],-ratios[:,good]]
            rhs=np.r_[np.ones(len(target)),-np.ones(len(target))]
            fit=linprog(np.r_[np.zeros(good.sum()),1.],A_ub=np.column_stack([A,-np.ones(len(A))]),
                        b_ub=rhs,bounds=(0,None),method='highs')
            if not fit.success:
                raise RuntimeError(fit.message)
            coeff=np.zeros(len(ec))
            coeff[good]=fit.x[:-1]
            active=np.flatnonzero(coeff>0)
            null=np.zeros_like(target)
            for k in active:
                p=direct_synchrotron(ec[k],lo,hi,R)
                null+=coeff[k]*p/p.sum()
            ratio=target/null
            scale=(ratio.max()+ratio.min())/2
            gains=ratio/scale
            np.testing.assert_allclose(null*scale*gains,target,rtol=1e-12,atol=0.)
            result[str(fraction)]=dict(sufficient_fractional_group_gain_budget=float(np.max(abs(gains-1))),
                                      gains=gains.tolist(),null_critical_energies_keV=ec[active].tolist(),
                                      null_normalized_template_coefficients=(scale*coeff[active]).tolist())
        # A second, physically admissible null minimizes count differences in the
        # channels where a Poisson experiment can actually discriminate. Treat both
        # train and test halves as available, and the background as perfectly known.
        alt_mean=2*(nsource*target+expected_background)
        w=nsource/np.sqrt(alt_mean)
        coeff,_=nnls(search.T*w[:,None],target*w,maxiter=4000)
        null=np.zeros_like(target)
        for k in np.flatnonzero(coeff>0):
            p=direct_synchrotron(ec[k],lo,hi,R)
            null+=coeff[k]*p/p.sum()
        tests={}
        def bernoulli(p):
            return float(rel_entr(p,.05)+rel_entr(1-p,.95))
        for eps in (0.,.05,.1):
            gain=np.clip(target/null,1-eps,1+eps)
            null_mean=2*(nsource*null*gain+expected_background)
            divergence=float(kl_div(alt_mean,null_mean).sum())
            upper=1. if divergence>=bernoulli(1.) else brentq(lambda p:bernoulli(p)-divergence,.05,1.)
            tests[str(eps)]=dict(poisson_KL_nats=divergence,max_power_at_size_0p05=upper,
                      necessary_exposure_multiplier_for_80pct_power=bernoulli(.8)/divergence,
                      group_gains=gain.tolist())
        if native and fraction==.15:
            # Neyman-Pearson oracle for the two fully specified nominal spectra.
            # Threshold calibration and both rate estimates use disjoint simulations.
            null_mean=2*(nsource*null+expected_background)
            log_ratio=np.log(alt_mean/null_mean)
            rng=np.random.default_rng(73115)
            def trials(mean):
                return np.concatenate([rng.poisson(mean,size=(500,len(mean)))@log_ratio
                                       for _ in range(80)])
            cutoff=np.quantile(trials(null_mean),.95)
            tests['0.0']['independent_oracle_check']=dict(trials_per_sample=40000,
                         false_positives=int((trials(null_mean)>cutoff).sum()),
                         true_positives=int((trials(alt_mean)>cutoff).sum()))
        result[str(fraction)]['poisson_design']=dict(null_energies_keV=ec[coeff>0].tolist(),
                 coefficients=coeff[coeff>0].tolist(),full_source_counts=2*nsource,
                 expected_background_counts=(2*expected_background).tolist(),
                 alternative_mean=alt_mean.tolist(),calibration=tests)
    return result


def native_channel_design(root):
    data=[]
    for det,band in zip(DETECTORS,(GROUPS,BGO)):
        with fits.open(root/f'glg_cspec_{det}_bn{TRIGGER}_v00.pha') as hdus:
            eb=hdus['EBOUNDS'].data
            center=np.sqrt(eb['E_MIN']*eb['E_MAX'])
            use=np.logical_or.reduce([(center>=a)&(center<b) for a,b in band])
            groups=list(zip(eb['E_MIN'][use],eb['E_MAX'][use]))
        data.append(read_detector(root,TRIGGER,det,(2.,12.),OFF,groups))
    a,b=data
    lo,hi,R=joint(*a[4:],*b[4:])
    bg=np.r_[a[2]*a[1],b[2]*b[1]]
    full_net=np.r_[a[0],b[0]].sum()-bg.sum()
    report=calibration_witness(lo,hi,R,full_net/2,bg/2,native=True)
    return dict(native_channels=[len(a[0]),len(b[0])],full_source_counts=full_net,design=report)


def injection(root,primary):
    # Conditional on the trained weights. Exposures, background and validation count scale fixed.
    # Use a single 300-keV critical energy template and a kT=250 keV Planck photon spectrum.
    y=np.array(primary['weights'])
    response_parts=[read_detector(root,TRIGGER,d,(2.,12.),OFF,band)
                    for d,band in zip(DETECTORS,(GROUPS,BGO))]
    lo,hi,R=joint(*response_parts[0][4:],*response_parts[1][4:])
    nodes,weights=np.polynomial.legendre.leggauss(16)
    E=(lo+hi)[:,None]/2+(hi-lo)[:,None]*nodes/2
    lookup=integral_brackets()
    def fold(spectrum):
        p=((hi-lo)/2*(spectrum@weights))@R
        return p/p.sum()
    ordinary=fold((lookup(E/300.,True)+lookup(E/300.,False))/2)
    thermal=fold(E**2/np.expm1(np.minimum(E/250.,700)))
    background=np.array(primary['off'])-np.array(primary['train_off'])
    alpha=primary['alpha']
    nsource=primary['heldout_net']
    rng=np.random.default_rng(7312011)
    cap=primary['0']['cap']
    center,L,U,tail=envelopes(lo,hi,R,steps=2000,sub=12)
    vertices=np.vstack([center,tail])
    report={}
    for frac in (0.,.05,.15,.5,1.):
        carried=(1-frac)*ordinary+frac*thermal
        on=rng.poisson(nsource*carried+alpha*background,size=(1500,len(y)))
        off=rng.poisson(background,size=on.shape)
        hits=sum(score(n,o,alpha,y,cap,error_rate=.05/16)['outside_lower95']>0
                 for n,o in zip(on,off))
        # Recover the power of the full procedure when the training data change too.
        trials=200
        retrained_hits=0
        for test_on,test_off in zip(on[:trials],off[:trials]):
            training=rng.poisson(nsource*carried+alpha*background)-alpha*rng.poisson(background)
            new_y=train(training/training.sum(),vertices)
            if np.ptp(new_y)>1e-5:
                new_cap=maximum(new_y,L,U,tail)
                retrained_hits+=int(score(test_on,test_off,alpha,new_y,new_cap,
                                          error_rate=.05/16)['outside_lower95']>0)
        report[str(frac)]=dict(fixed_weight_detections=int(hits),fixed_weight_trials=len(on),
                               retrained_detections=retrained_hits,retrained_trials=trials,
                               expected_fixed_weight_score=carried@y)
        if frac>0:
            report[str(frac)]['exploratory_oracle_design']=design_power(ordinary,thermal,frac,nsource,
                                                        background,alpha,vertices,L,U,tail)
    return report,calibration_witness(lo,hi,R,nsource,alpha*background)


def plot_result(result,path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    swift=result['swift']
    fig,axes=plt.subplots(1,2,figsize=(10,4.25),layout='constrained')
    left,right=axes
    cutoff=swift['simultaneous_cutoff_sigma']
    left.axhspan(-cutoff,cutoff,color='#eef3f4')
    left.axhline(0,color='#66747a',lw=.9)
    left.scatter(swift['channel_energy_keV'],swift['exact_residual_in_stat_sigma'],
                 color='#13676c',s=16)
    left.set(title='Swift BAT  ·  measured burst',xlabel='Channel energy (keV)',
             ylabel='Data minus synchrotron mixture (stat. σ)',ylim=(-4,4))
    left.text(.04,.94,'Shaded: simultaneous 97.5% band',transform=left.transAxes,va='top',fontsize=9)
    counts=np.geomspace(.1,100,250)
    for fraction,color in [(.05,'#24647c'),(.15,'#bd5635')]:
        model=result['native_channel_design']['design'][str(fraction)]['poisson_design']
        D=model['calibration']['0.0']['poisson_KL_nats']
        def binary(p):
            return rel_entr(p,.05)+rel_entr(1-p,.95)
        power=[1 if n*D>=binary(1.) else brentq(lambda p:binary(p)-n*D,.05,1.) for n in counts]
        right.semilogx(counts,100*np.array(power),label=f'{fraction:.0%} thermal counts',color=color,lw=2.2)
    right.axvline(1,color='#59666a',ls=':',lw=1)
    right.axhline(5,color='#59666a',ls=':',lw=1)
    right.set(title='Fermi GBM  ·  simulated alternatives',xlabel='Exposure relative to the early window',
              ylabel='Upper bound on detection probability (%)',ylim=(0,105),xlim=(.1,100))
    right.legend(frameon=False,loc='upper left')
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(path,dpi=180)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--plot',type=Path)
    args=p.parse_args()
    primary=run(args.root,TRIGGER,DETECTORS)
    bat,utc=bat_test(args.root)
    if not bat['feasible_at_nominal']:
        raise RuntimeError('BAT requires the continuum test specified in the protocol.')
    injections,witness=injection(args.root,primary)
    results=dict(gbm_primary=primary,swift=bat,gbm_bat_window=gbm_matched(args.root,utc),
                 conditional_injections=injections,synthetic_calibration_witness=witness,
                 native_channel_design=native_channel_design(args.root))
    args.out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    if args.plot:
        plot_result(results,args.plot)
