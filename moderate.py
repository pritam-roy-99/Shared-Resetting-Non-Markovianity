import numpy as np, mpmath as mp, scipy.linalg as la
from scipy.special import gammaln
from pathlib import Path
import json
mp.mp.dps=40
root=Path(__file__).resolve().parent/'data'
root.mkdir(exist_ok=True)

def modes(eta,h,J):
    G=np.ones(J+1,complex); R=np.ones(J+1,complex)
    for j in range(1,J+1):
        s=mp.j*mp.mpf(str(h))*j; e=mp.mpf(str(eta)); a=s/(e+s)
        F=mp.hyp1f1(a,1,-e-s); d=-s*mp.hyp1f1(a+1,2,-e-s)
        G[j]=complex(F);R[j]=complex(1+(d/F+s)/e)
    return G,R

def weights(N):
    a=np.arange(N+1); return np.sqrt(np.exp(gammaln(N+1)-gammaln(a+1)-gammaln(N-a+1)-N*np.log(2)))
def rate(R,N):
    u=weights(N); T=la.toeplitz(R[:N+1].conj(),R[:N+1]); B=T*u[:,None]*u[None,:]; v=B@u; A=B-u[:,None]*v.conj()[None,:]-v[:,None]*u[None,:]+np.vdot(u,v).real*u[:,None]*u[None,:]; eig=la.eigvalsh(A); return -2*eig[eig< -1e-14].sum()

def fejer(R,J):
    L=32768; c=np.zeros(L,complex); j=np.arange(1,J+1); c[0]=1;c[j]=R[j]*(1-j/(J+1));c[-j]=R[j].conj()*(1-j/(J+1)); den=np.fft.fft(c).real; return 2*np.maximum(-den,0).mean()

if __name__=='__main__':
    h=2.; Ns=np.unique(np.r_[np.arange(1,13),np.geomspace(13,512,26).astype(int)])
    out={}; arrays={}
    for eta in (.1,.2,.3):
        G,R=modes(eta,h,2048)
        rates=np.array([rate(R,int(n)) for n in Ns]); lo=[fejer(R,J) for J in (512,1024,2048)]
        Nstar=int(Ns[np.flatnonzero(rates>1e-12)[0]]); out[str(eta)]={'Nstar':Nstar,'gstar_over_r':rate(R,Nstar),'gprev_over_r':rate(R,Nstar-1),'fejer':lo,'N_at_half_approx':int(Ns[np.flatnonzero(rates>=.5*lo[-1])[0]]) if any(rates>=.5*lo[-1]) else None}
        arrays[str(eta)]=rates; print(eta,out[str(eta)],flush=True)
        if eta==.2:
            N=Nstar; u=weights(N)
            for step in [.01,.025,.05,.1,.2]:
                G2,_=modes(eta*(1+step),h*(1+step),N); rat=G2[:N+1]/G[:N+1]; J=la.toeplitz(rat.conj(),rat)*u[:,None]*u[None,:]; eig=la.eigvalsh(J); neg=-eig[0]; m=2*np.exp(-eta)-1
                b=neg/(3*np.sqrt(N+1)); delta=b*m/(1+1/m+b); B=2*(1+np.sqrt(2))**N; M=np.ceil(2*B**2*np.log(8*N/.05)/delta**2) if neg>0 else None
                print('step',step,'neg',neg,'M',M,flush=True)
                if step==.1: out[str(eta)].update(step=step,neg=neg,shots_per_setting=M)
    np.savez(root/'moderate_rates.npz',N=Ns,**arrays)
    np.savetxt(root/'moderate_rates.csv',np.column_stack([Ns,*[arrays[e] for e in ('0.1','0.2','0.3')]]),delimiter=',',header='N,0.1,0.2,0.3',comments='',fmt=['%d','%.17g','%.17g','%.17g'])
    (root/'moderate_summary.json').write_text(json.dumps(out,indent=2))
