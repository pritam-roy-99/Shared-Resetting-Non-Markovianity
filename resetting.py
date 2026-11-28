"""Dimensionless exact scalar modes and finite-register diagnostics.
Conventions: t=1 unless specified, eta=r*t, h=omega*t. Rates returned
by mode() are physical logarithmic derivatives when t is supplied.
No certified interval arithmetic is used here.
"""
import itertools
import numpy as np
import scipy.linalg as la
from scipy.special import gammaln
from scipy.integrate import quad
from scipy.optimize import brentq
import mpmath as mp


def mode(s, r, t=1):
    """F_s and dot(F_s)/F_s for eigenvalue -s of local generator."""
    s, r, t = mp.mpc(s), mp.mpf(r), mp.mpf(t)
    if s == 0: return mp.mpc(1), mp.mpc(0)
    if r == 0: return mp.exp(-s*t), -s
    if r+s == 0: raise ValueError('degenerate Kummer parameter')
    a, z = s/(r+s), -(r+s)*t
    f = mp.hyp1f1(a, 1, z)
    return f, -s*mp.hyp1f1(a+1,2,z)/f


def harmonics(eta, h, N, dps=60):
    with mp.workdps(dps):
        e, h = mp.mpf(str(eta)), mp.mpf(str(h))
        if e <= 0: raise ValueError('eta must be positive')
        G, R = [mp.mpc(1)], [mp.mpc(1)]
        for j in range(1,N+1):
            s=mp.j*j*h; f,k=mode(s,e)
            G.append(f); R.append(1+(k+s)/e)
        return G,R


def toeplitz(v):
    v=np.asarray(v,complex); return la.toeplitz(v.conj(),v)


def weights(N):
    a=np.arange(N+1); return np.sqrt(np.exp(gammaln(N+1)-gammaln(a+1)-gammaln(N-a+1)-N*np.log(2)))


def rhp_over_r(R):
    u=weights(len(R)-1); B=toeplitz(R)*u[:,None]*u[None,:]
    v=B@u; A=B-np.outer(u,v.conj())-np.outer(v,u)+np.vdot(u,v).real*np.outer(u,u)
    return float(2*np.maximum(-la.eigvalsh(A),0).sum())


def difference_pivots(R,dps=100):
    """Hermitian leading LDL pivots; stop at the first nonpositive pivot.
    Returns arbitrary-precision values. Strict signs are numerical, not enclosures.
    """
    with mp.workdps(dps):
        N=len(R)-1
        def f(j): return R[j] if j>=0 else mp.conj(R[-j])
        L=mp.matrix(N); d=[]
        for a in range(N):
            for b in range(a):
                L[a,b]=(2*f(b-a)-f(b-a-1)-f(b-a+1)-sum(L[a,k]*d[k]*mp.conj(L[b,k]) for k in range(b)))/d[b]
            p=mp.re(2*f(0)-f(-1)-f(1)-sum(abs(L[a,k])**2*d[k] for k in range(a)))
            d.append(p)
            if p<=0: break
            L[a,a]=1
        return d


def detecting_size(eta,h,Nmax=40,dps=100):
    _,R=harmonics(eta,h,Nmax,dps)
    piv=difference_pivots(R,dps)
    if piv[-1]<0: return len(piv),piv
    return None,piv


def green(theta,h):
    x=np.abs(np.sin((np.asarray(theta)-h/2)/2))/np.sin(h/4)
    return np.arccosh(np.maximum(1,x))


def B(h): return np.arccosh(np.sin(min(3*h/4,np.pi/2))/np.sin(h/4))


def tail_mass(h):
    a=max(0,min(1,2*np.pi/h-1))
    return quad(lambda x:1-x+x*np.log(x) if x else 1,0,a)[0]


def quantile(h,zeta):
    """Green-value quantile of the leading negative measure."""
    a=max(0,min(1,2*np.pi/h-1)); assert a>0 and 0<zeta<1
    def mass(b):
        v=np.clip(np.sin(h/4)*np.cosh(b),0,1)
        theta_lo=h/2+2*np.arcsin(v); theta_hi=h/2+2*np.pi-2*np.arcsin(v)
        lo=max(0,theta_lo/h-1); hi=min(a,theta_hi/h-1)
        return quad(lambda x:1-x+x*np.log(x) if x else 1,lo,hi)[0] if hi>lo else 0
    return brentq(lambda b:mass(b)-zeta*tail_mass(h),0,B(h))


def fejer(R,M,grid=32768):
    assert grid>2*M
    c=np.zeros(grid,complex); j=np.arange(1,M+1); c[0]=1
    c[j]=np.asarray(R[1:M+1],complex)*(1-j/(M+1)); c[-j]=c[j].conj()
    return float(2*np.maximum(-np.fft.fft(c).real,0).mean())


def finite_step_eigs(eta,h,N,step):
    G,_=harmonics(eta,h,N); G2,_=harmonics(eta*(1+step),h*(1+step),N)
    a=np.array([complex(y/x) for x,y in zip(G,G2)]); u=weights(N)
    return la.eigvalsh(toeplitz(a)*u[:,None]*u[None,:])


def shot_budget(eta,h,N,step=.1,alpha=.05):
    lam=-finite_step_eigs(eta,h,N,step)[0]
    if lam<=0: return {'negative_eigenvalue':None,'shots':None}
    m=2*np.exp(-eta)-1
    if m<=0: raise ValueError('requires eta < ln 2')
    b=lam/(3*np.sqrt(N+1)); delta=b*m/(1+1/m+b)
    return {'negative_eigenvalue':float(-lam),'inverse_square':float(lam**-2),
            'shots_per_setting_per_time':int(np.ceil(2*(2*(1+np.sqrt(2))**N)**2*np.log(8*N/alpha)/delta**2))}


def mixed_witnesses(eta,h,strength,dps=60):
    """Aligned thermal and dephasing witness lower bounds t*w_N (t=1)."""
    with mp.workdps(dps):
        r=mp.mpf(str(eta)); h=mp.mpf(str(h)); a=mp.mpf(str(strength))
        k=lambda s: mode(s,r)[1]
        w2=mp.re(k(2*a)+2*k(a/2+mp.j*h)-2*k(3*a/2+mp.j*h))/2
        w3=mp.re(k(2*a)+k(a+mp.j*h)-k(3*a+mp.j*h))/4
        return float(max(0,w2)),float(max(0,w3))


def pauli_rate(eta,rates,N,dps=50):
    """Exact conditional Choi rate for Pauli noise sum gamma_i D[sigma_i]."""
    with mp.workdps(dps):
        x,y,z=map(lambda q:mp.mpf(str(q)),rates); r=mp.mpf(str(eta))
        s=[mp.mpf(0),2*(y+z),2*(x+z),2*(x+y)]
        words=list(itertools.product(range(4),repeat=N)); sums=[sum(s[i] for i in w) for w in words]
        cache={u:mp.re(mode(u,r)[1]) for u in set(sums)}
        arr=np.array([float(cache[u]) for u in sums]).reshape([4]*N)
        H=np.array([[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])/4
        for i in range(N): arr=np.moveaxis(np.tensordot(H,arr,axes=(1,i)),0,i)
        return float(2*np.maximum(-arr.ravel()[1:],0).sum())


def choi(S,d):
    """Normalized Choi in output-input ordering; column-vectorization."""
    return np.asarray(S).reshape((d,d,d,d),order='F').transpose(0,2,1,3).reshape((d*d,d*d),order='C')/d


def lindblad(H,jumps):
    d=len(H); I=np.eye(d); L=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for op in jumps:
        M=op.conj().T@op
        L+=np.kron(op.conj(),op)-.5*(np.kron(I,M)+np.kron(M.T,I))
    return L


def general_rate(L,N,eta,t=1,dps=50):
    """Exact-mode numerical RHP rate for a diagonalizable local GKSL L.
    Intended for small N; fails explicitly if the eigenbasis is ill-conditioned.
    Exponential cost (d^(2N) matrix dimension); not a proof of the theorem.
    """
    d=int(round(np.sqrt(L.shape[0]))); D=d**N
    ev,V=la.eig(L)
    if np.linalg.cond(V)>1e8: raise ValueError('local generator not reliably diagonalizable')
    words=list(itertools.product(range(d*d),repeat=N))
    perm=[]
    for w in words:
        row=col=0
        for k in w: row=row*d+k%d; col=col*d+k//d
        perm.append(row+D*col)
    VN=np.array([[1]],complex)
    for _ in range(N): VN=np.kron(VN,V)
    with mp.workdps(dps):
        kval=[complex(mode(-sum(ev[i] for i in w),eta/t,t)[1]) for w in words]
    Kpair=(VN*np.asarray(kval))@la.inv(VN)
    K=np.empty_like(Kpair); K[np.ix_(perm,perm)]=Kpair
    J=choi(K,D); J=(J+J.conj().T)/2
    omega=np.eye(D).ravel()/np.sqrt(D); Q=la.null_space(omega[None,:]); eig=la.eigvalsh(Q.conj().T@J@Q)
    return float(2*np.maximum(-eig,0).sum())
