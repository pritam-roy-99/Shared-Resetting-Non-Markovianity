"""Historical clock sampling and two-setting measurement simulation."""
import numpy as np
from numpy.polynomial import Polynomial,Chebyshev

def clock(r,t,rng):
    """Sample the endpoint of a piecewise unit-speed historical reset clock."""
    event=np.sort(rng.uniform(0,t,rng.poisson(r*t)))
    times=[0.]; values=[0.]
    for s in event:
        tau=rng.uniform(0,s); k=np.searchsorted(times,tau,side='right')-1
        times.append(s); values.append(values[k]+tau-times[k])
    return values[-1]+t-times[-1]

def reconstruct(C,S):
    C=np.r_[1.,C]; S=np.asarray(S); N=len(S); G=[1+0j]
    U0=Polynomial([1]); U1=Polynomial([0,2]); U=[U0,U1]
    for k in range(2,N): U.append(Polynomial([0,2])*U[-1]-U[-2])
    for k in range(1,N+1):
        a=Chebyshev.basis(k).convert(kind=Polynomial).coef; b=U[k-1].coef
        G.append(a@C[:len(a)]-1j*(b@S[:len(b)]))
    return np.array(G)

def simulate(eta,h,N,shots=20000,seed=20261128):
    rng=np.random.default_rng(seed)
    C=[];S=[]
    for setting in (0,1):
        theta=h*np.array([clock(eta,1,rng) for _ in range(shots)])
        means=np.repeat(np.cos(theta)[:,None],N,axis=1)
        if setting: means[:,0]=np.sin(theta)
        outcomes=np.where(rng.random((shots,N))<(1+means)/2,1,-1)
        vals=np.cumprod(outcomes,axis=1).mean(axis=0)
        if setting:S=vals
        else:C=vals
    return reconstruct(C,S)
