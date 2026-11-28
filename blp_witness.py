"""Exact Kummer-mode numerical demonstration of equal-prior BLP backflow.
All times and rates use r=1 (dimensionless rt, g_N/r). Fixed input states.
"""
import numpy as np
import mpmath as mp
import scipy.linalg as la
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import json, shutil
from figure_style import configure, save, FIGSIZE, AXES
OUT=Path(__file__).resolve().parent/'data'
mp.mp.dps=40
mpl.rcParams.update({'text.usetex':False, 'font.family':'serif','font.serif':['CMU Serif','DejaVu Serif'],'mathtext.fontset':'cm','font.size':12,'axes.labelsize':14,'legend.fontsize':11,'xtick.labelsize':12,'ytick.labelsize':12,'figure.dpi':300,'axes.linewidth':1.,'lines.linewidth':1.8,'lines.markersize':4,'grid.linestyle':'--','grid.linewidth':.6,'grid.alpha':.6,'axes.axisbelow':True,'legend.framealpha':.6,'legend.edgecolor':'black','legend.facecolor':'white'})
from math import comb
r=1.; omega=2.5; t0=2.; N=3

def modes(t,N=3):
    G=[1+0j]; K=[0j]
    for j in range(1,N+1):
        s=1j*j*omega; a=s/(r+s); z=-(r+s)*float(t)
        # high-precision a and z
        s=mp.j*j*mp.mpf(str(omega)); a=s/(1+s); z=-(1+s)*mp.mpf(str(float(t)))
        f=mp.hyp1f1(a,1,z)
        G.append(complex(f)); K.append(complex(-s*mp.hyp1f1(a+1,2,z)/f))
    return np.array(G), np.array(K)

def toeplitz(vals,N):
    j=np.arange(N+1)[None,:]-np.arange(N+1)[:,None]
    return np.where(j>=0,vals[np.abs(j)],np.conjugate(vals[np.abs(j)]))

def rhp(K,n):
    p=np.array([comb(n,k)/2**n for k in range(n+1)]); u=np.sqrt(p); Q=la.null_space(u[None,:]); D=np.diag(u)
    A=Q.conj().T@D@toeplitz(K,n)@D@Q
    eig=la.eigvalsh(A); return 2*np.maximum(-eig,0).sum(),eig[0]

G0,K0=modes(t0)
# representative basis e=(000,001,011,111); f=010, not in e
# X is unnormalised traceless Hermitian, with one invariant -1 population.
X=la.block_diag(0.25/toeplitz(G0,N),np.array([[-1.]]))
E,V=la.eigh(X); Xp=(V*np.maximum(E,0))@V.conj().T; Xm=(V*np.maximum(-E,0))@V.conj().T
c=np.trace(Xp).real; rho=Xp/c; sigma=Xm/c

def dist(t):
    G,_=modes(t); M=la.block_diag(toeplitz(G,N)*X[:4,:4],np.array([[-1.]]))/c
    return np.abs(la.eigvalsh(M)).sum()/2
Q=la.null_space(np.ones((1,4))/2); cond=Q.conj().T@toeplitz(K0,N)@Q/4
slope=np.maximum(-la.eigvalsh(cond),0).sum()/c
T=np.linspace(1.65,2.25,241); vals=[]
for t in T:
    G,K=modes(t); res=[rhp(K,n) for n in [1,2,3]]; w=max(0,3/32*(6*K[1].imag+4*K[2].real-2*K[3].imag)); vals.append([t,*[x[0] for x in res],w,*[x[1] for x in res],max(K[1:].real)])
vals=np.array(vals); shade=(vals[:,5]>0)&(vals[:,6]>0)&(vals[:,7]<0)&(vals[:,8]<0)
Ts=np.linspace(1.96,2.13,121); ds=np.array([dist(t) for t in Ts]); d0=dist(t0)
np.savetxt(OUT/'rhp_rates.csv',vals,delimiter=',',header='rt,g1_over_r,g2_over_r,g3_over_r,w3_over_r,lambda1_over_r,lambda2_over_r,lambda3_over_r,max_Re_kappa_over_r',comments='')
np.savetxt(OUT/'blp_trace_distance.csv',np.c_[Ts,ds,ds-d0],delimiter=',',header='rt,D,D_minus_D_at_rt2',comments='')
np.savez(OUT/'fixed_pair.npz',rho=rho,sigma=sigma,basis=np.array(['000','001','011','111','010']),target_rt=t0)
fullrho=np.zeros((8,8),complex); fullsigma=np.zeros_like(fullrho); idx=[0,1,3,7,2]; fullrho[np.ix_(idx,idx)]=rho; fullsigma[np.ix_(idx,idx)]=sigma
np.savez(OUT/'fixed_pair_8x8.npz',rho=fullrho,sigma=fullsigma)
metrics={'t0':t0,'omega_over_r':omega,'c':c,'D_t0':d0,'right_derivative_over_r':slope,'finite_difference_1e-5':(dist(t0+1e-5)-d0)/1e-5,'gN_over_r':[rhp(K0,n)[0] for n in [1,2,3]],'conditional_eigenvalues_equal_weight':la.eigvalsh(cond).tolist(),'Re_kappa_over_r':K0[1:].real.tolist(),'rho_eigenvalues':la.eigvalsh(rho).tolist(),'sigma_eigenvalues':la.eigvalsh(sigma).tolist(),'orthogonality_error':float(la.norm(rho@sigma)),'D_2p05':dist(2.05),'D_2p1':dist(2.1),'min_G_abs_t0':min(abs(G0))}
(OUT/'validation.json').write_text(json.dumps(metrics,indent=2)); print(json.dumps(metrics,indent=2))
fig,ax=plt.subplots(figsize=(6.5,4.0))
colors=['#0072B2','#B2182B','#009E73']
# shaded points are exactly tested grid points; spanning contiguous region
if shade.any(): ax.axvspan(T[shade][0],T[shade][-1],color=colors[2],alpha=.10,linewidth=0,zorder=0)
ax.plot(T,vals[:,3],color=colors[0],marker='o',markevery=24,label=r'$g_3/r$')
ax.plot(T,vals[:,2],color=colors[1],ls='--',marker='s',mfc='white',markevery=24,label=r'$g_2/r$')
ax.plot(T,vals[:,1],color=colors[2],ls=':',marker='D',mfc='white',markevery=24,label=r'$g_1/r$')
ax.axvline(t0,color='0.35',ls=':',lw=1)
ax.set(xlabel=r'$rt$',ylabel=r'$g_N/r$',xlim=(1.65,2.25),ylim=(-.035,.83))
ax.set_xticks([1.7,1.8,1.9,2.0,2.1,2.2]); ax.grid(True)
ax.legend(loc='upper left',ncol=3,fontsize=10,handlelength=1.6,columnspacing=.9)
ins=ax.inset_axes([.61,.63,.36,.31]); ins.set_facecolor('white')
sel=Ts>=t0-1e-10
ins.plot(Ts,1e3*(ds-d0),color=colors[0],lw=1.7)
ins.axvline(t0,color='0.4',ls=':',lw=.8); ins.axhline(0,color='0.5',ls='--',lw=.65)
ins.set(xlabel=r'$rt$',ylabel=r'$10^3\,[D(t)-D(t_0)]$',xlim=(1.96,2.13)); ins.set_xticks([1.96,2.00,2.12]); ins.tick_params(labelsize=9); ins.xaxis.label.set_size(10); ins.yaxis.label.set_size(10); ins.grid(True,alpha=.35)
fig.tight_layout(); save(fig,OUT/'three_qubit_blp.pdf',bbox_inches='tight'); save(fig,OUT/'three_qubit_blp.png',bbox_inches='tight',dpi=300)
# Native-sized panel for a two-column PRL figure, to avoid shrinking the labels.
plt.close(fig)
with mpl.rc_context({'font.size':9,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':8,'lines.linewidth':1.35,'lines.markersize':3.2,'axes.linewidth':.8,'grid.linewidth':.45}):
    configure()
    fig=plt.figure(figsize=FIGSIZE);ax=fig.add_axes(AXES)
    ax.axvspan(T[shade][0],T[shade][-1],color=colors[2],alpha=.10,linewidth=0,zorder=0)
    for n,c0,ls,marker in [(3,colors[0],'-','o'),(2,colors[1],'--','s'),(1,colors[2],':','D')]:
        ax.plot(T,vals[:,n],color=c0,ls=ls,marker=marker,mfc=c0 if n==3 else 'white',markevery=24,label=rf'$g_{n}/r$')
    ax.vlines(t0,0,rhp(K0,3)[0],color='0.35',ls=':',lw=.8)
    ax.set(xlabel=r'$rt$',ylabel=r'$g_N/r$',xlim=(1.65,2.25),ylim=(-.035,.88)); ax.set_xticks([1.7,1.8,1.9,2.0,2.1,2.2]); ax.grid(True)
    ax.legend(loc='upper left',ncol=3,handlelength=1.0,columnspacing=.65,borderpad=.2,labelspacing=.25,frameon=False,fontsize=7.5)
    ins=ax.inset_axes([.60,.59,.36,.30]); ins.set_facecolor('white'); ins.plot(Ts,1e3*(ds-d0),color=colors[0],lw=1.25); ins.axvline(t0,color='0.4',ls=':',lw=.7); ins.axhline(0,color='0.5',ls='--',lw=.55)
    ins.set(xlabel=r'$rt$',ylabel=r'$10^3\Delta D$',xlim=(1.96,2.13)); ins.set_xticks([2.,2.1]); ins.set_yticks([0,5,10]); ins.tick_params(labelsize=7,pad=1.5); ins.xaxis.label.set_size(7.5); ins.yaxis.label.set_size(7.5); ins.xaxis.labelpad=1; ins.yaxis.labelpad=1; ins.grid(True,alpha=.3); save(fig,OUT/'three_qubit_blp_prl.pdf'); save(fig,OUT/'three_qubit_blp_prl.png',dpi=300)
