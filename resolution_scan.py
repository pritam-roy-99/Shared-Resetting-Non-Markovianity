"""Half-resolution scan; analytical reference bounds, floating-point spectral tests."""
from pathlib import Path
import csv
import numpy as np
import scipy.linalg as la
import resetting as q
ROOT=Path(__file__).resolve().parent/"data"
H=2.5

def reference_bounds(e):
    err=(8+4*e)*e**2/(2*np.exp(-e)-1)
    return e/2-2*err,e/2+2*err

def scan(e,dps=55,driver="evr"):
    cache=[1+0j]
    def rate(N):
        J=N
        if J>=len(cache):
            _,R=q.harmonics(str(e),H,J,dps=dps)
            cache[:]=[complex(v) for v in R]
        u=q.weights(N); u/=la.norm(u)
        T=la.toeplitz(np.conj(cache[:J+1]),cache[:J+1]); B=T*u[:,None]*u[None,:];v=B@u
        A=B-np.outer(u,v.conj())-np.outer(v,u)+np.vdot(u,v).real*np.outer(u,u)
        return float(2*np.maximum(-la.eigvalsh(A,check_finite=False,driver=driver),0).sum())
    lower,upper=reference_bounds(e)
    results=[]
    for target in [.5*lower,.25*e,.5*upper]:
        a,b=1,32
        while rate(b)<target:
            a,b=b,b*2
            if b>16384:raise RuntimeError('size limit reached')
        while b-a>1:
            m=(a+b)//2
            if rate(m)>=target:b=m
            else:a=m
        results.append(b)
    n=results[1]
    return dict(eta=e,log_inverse_eta=np.log(1/e),N_lower=results[0],N_half_leading=results[1],N_upper=results[2],g_over_r_at_N=rate(n),reference_lower=lower,reference_upper=upper,g_previous=rate(n-1))

if __name__=='__main__':
    rows=[]
    for e in [1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,3e-7,1e-7,3e-8,1e-8,3e-9,1e-9]:
        row=scan(e); rows.append(row);print(row,flush=True)
        with (ROOT/'half_resolution.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(row));w.writeheader();w.writerows(rows)
