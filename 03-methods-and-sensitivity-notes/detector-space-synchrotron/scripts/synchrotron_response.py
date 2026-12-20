"""Enclose response-folded single-electron synchrotron count fractions."""
import numpy as np
from scipy.special import kve, gamma
from gbm_count_witness import simplex


def integral_brackets():
    # K_5/3 decreases. Left and right rectangles bound its tail integral.
    z=np.geomspace(1e-14,700,90001)
    k=kve(5/3,z)*np.exp(-z)
    upper=np.r_[np.cumsum((np.diff(z)*k[:-1])[::-1])[::-1],0.]+kve(5/3,z[-1])*np.exp(-z[-1])
    lower=np.r_[np.cumsum((np.diff(z)*k[1:])[::-1])[::-1],0.]
    def evaluate(q, high):
        i=np.searchsorted(z,q,side='left')
        if np.any(i==0):
            raise ValueError('Kernel lookup below supported minimum')
        v=upper[np.minimum(i-1,len(z)-1)] if high else lower[np.minimum(i,len(z)-1)]
        return np.where(q>=z[-1],upper[-1] if high else 0.,v)
    return evaluate


def envelopes(lo,hi,R,steps=1300,sub=8):
    # N_E is proportional to Psi(tE) with inverse critical energy t.
    lookup=integral_brackets()
    t=np.geomspace(1e-8,2,steps)
    frac=np.linspace(0,1,sub+1)
    nodes=lo[:,None]*(hi/lo)[:,None]**frac
    widths=np.diff(nodes)
    lower=[]
    upper=[]
    for block in np.array_split(t,20):
        for high,table,x in [(True,upper,nodes[:,:-1]),(False,lower,nodes[:,1:])]:
            vals=lookup(block[:,None,None]*x[None,:,:],high)
            table.append((vals*widths).sum(axis=2)@R)
    lower=np.concatenate(lower)
    upper=np.concatenate(upper)
    # At small t, q(z)=z^(2/3)Psi(z) is nonincreasing and q(0)=2^(2/3)Gamma(2/3).
    # The identity follows from d(z^(5/3)K_5/3)/dz < 0, so Psi(z) <= 1.5 z K_5/3(z).
    z=t[0]*hi.max()
    power=(3*(hi**(1/3)-lo**(1/3)))@R
    small=lookup(z,False)*z**(2/3)/(2**(2/3)*gamma(2/3))
    L=np.vstack((lower[1:],small*power))
    U=np.vstack((upper[:-1],power))
    # At large t, exp(t_last E)Psi(t E) is decreasing by the Bessel Laplace integral.
    # Integrals of cutoff exponentials need only be tested at true bin edges.
    weights=np.exp(-t[-1]*(lo-lo.min()))*(-np.expm1(-t[-1]*(hi-lo)))
    tail=simplex(np.cumsum(weights[:,None]*R,axis=0))
    center=simplex((upper+lower)/2)
    return center,L,U,tail


def maximum(y,L,U,tail,epsilon=0.):
    # Maximize over independent channel intervals. Centering at the candidate
    # cap preserves cancellation from channels whose weight equals that cap.
    a,b=float((tail@y).max()),float(y.max())
    for _ in range(48):
        m=(a+b)/2
        pos=(1+epsilon)*np.maximum(y-m,0)
        neg=(1-epsilon)*np.maximum(m-y,0)
        residual=np.r_[U@pos-L@neg, tail@(pos-neg)]
        if residual.max()>0:
            a=m
        else:
            b=m
    return b
