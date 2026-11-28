"""Independent Gaussian phase diffusion superposed on the shared clock.
Variance of each additional Brownian phase is 2*gamma*t; fixed BLP inputs.
"""
from pathlib import Path
import numpy as np, scipy.linalg as la
import resetting as q
import csv,json,runpy
ROOT=Path(__file__).resolve().parent/"data"
if not (ROOT/'fixed_pair_8x8.npz').exists():
    runpy.run_path(str(ROOT.parent/'blp_witness.py'),run_name='__main__')
p=np.load(ROOT/'fixed_pair_8x8.npz');rho,sigma=p['rho'],p['sigma'];N=3
labels=np.arange(2**N);wt=np.array([int(i).bit_count() for i in labels]);d=np.array([[(int(i)^int(j)).bit_count() for j in labels] for i in labels]);gap=wt[None,:]-wt[:,None]
G,R=q.harmonics(2,5,3,75);G2,_=q.harmonics(2.13,5.325,3,75);G=np.array(G,complex);G2=np.array(G2,complex);R=np.array(R,complex)
def M(x):return np.where(gap>=0,x[abs(gap)],x[abs(gap)].conj())
Q=la.null_space(np.ones((1,8))/np.sqrt(8));K=M(R-1)/8
def dist(g,t,ga):return np.abs(la.eigvalsh((rho-sigma)*M(g)*np.exp(-ga*t*d))).sum()/2
rows=[]
for ga in [0,.001,.005,.01,.02,.05,.1,.2,.3]:
    eig=la.eigvalsh(Q.conj().T@(K-ga*d/8)@Q);lam=la.eigvalsh(M(G2/G)*np.exp(-ga*.13*d)/8)[0]
    rows.append(dict(gamma_over_r=ga,g3_over_r=2*np.maximum(-eig,0).sum(),finite_step_min_eig=lam,fixed_pair_gain=dist(G2,2.13,ga)-dist(G,2,ga)))
with (ROOT/'clock_mismatch.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
pt={}
for name,a in [('rho',rho),('sigma',sigma)]:
    pt[name]=[]
    for i in range(3):
        perm=list(range(6));perm[i],perm[i+3]=perm[i+3],perm[i]
        pt[name].append(float(la.eigvalsh(a.reshape([2]*6).transpose(perm).reshape(8,8))[0]))
(ROOT/'pair_partial_transpose.json').write_text(json.dumps(pt,indent=2))
print(rows);print(pt)
