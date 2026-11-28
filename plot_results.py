from pathlib import Path
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json
from figure_style import configure, save, FIGSIZE, AXES
root=Path(__file__).resolve().parent; out=root/'figures'; out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'serif','font.serif':['CMU Serif','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.labelsize':11,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':8,'axes.linewidth':.8,'lines.linewidth':1.5,'lines.markersize':3.5,'pdf.fonttype':42,'grid.linestyle':'--','grid.linewidth':.5,'grid.alpha':.5})
configure()
C=['#0072B2','#B2182B','#009E73']; M=['o','s','D']; S=['-','--',':']; W=3.42; H=3
D=np.genfromtxt(root/'data/detection_thresholds.csv',delimiter=',',names=True)
fig=plt.figure(figsize=FIGSIZE); ax=fig.add_axes(AXES)
for j,h in enumerate([1,2,2.5]):
    dat=D[D['h']==h]; x=dat['log10_inverse_rt']*np.log(10); n=dat['N_star']; B=np.arccosh(np.sin(min(3*h/4,np.pi/2))/np.sin(h/4)); ax.plot(x,n,marker=M[j],ls='none',color=C[j],mfc='white' if j else C[j],label=rf'$h={h:g}$'); xx=np.linspace(0,x.max(),200); ax.plot(xx,xx/(2*B),color=C[j],ls=S[j],lw=1.3)
ax.set_xlim(0,58); ax.set_ylim(0,29); ax.set_xlabel(r'$\ln(1/\eta)); ax.set_ylabel(r'$N_*$'); ax.grid(True); ax.set_axisbelow(True); ax.legend(loc='upper left',frameon=False); ax.tick_params(direction='out',length=3); save(fig,out/'detection_depth.pdf');plt.close(fig)
D=np.load(root/'data/moderate_rates.npz'); info=json.loads((root/'data/moderate_summary.json').read_text()); N=D['N']; fig=plt.figure(figsize=FIGSIZE); ax=fig.add_axes(AXES)
for j,e in enumerate(['0.1','0.2','0.3']):
    ref=info[e]['fejer'][-1]; y=D[e]/ref; ax.plot(N,y,color=C[j],marker=M[j],markevery=3,ls=S[j],mfc='white' if j else C[j],label=rf'$rt={e}$'); n=info[e]['Nstar']; ax.scatter(n,info[e]['gstar_over_r']/ref,s=35,marker=M[j],facecolor=C[j],edgecolor='white',lw=.65,zorder=5)
ax.axhline(.5,color='.5',ls='--',lw=.7); ax.axhline(1,color='.5',ls=':',lw=.7);ax.set_xscale('log'); ax.set_xlim(1,550);ax.set_ylim(-.03,1.05); ax.set_xlabel(r'$N$');ax.set_ylabel(r'$g_N/g^{(2048)}$');ax.grid(True);ax.set_axisbelow(True);ax.legend(loc='lower right',frameon=False); ax.text(.96,.96,r'$h=2$',transform=ax.transAxes,ha='right',va='top',fontsize=8.5);ax.tick_params(direction='out',length=3);save(fig,out/'moderate_rate_resolution.pdf');plt.close(fig)
); ax.set_ylabel(r'$N_*$'); ax.grid(True); ax.set_axisbelow(True); ax.legend(loc='upper left',frameon=False); ax.tick_params(direction='out',length=3); save(fig,out/'detection_depth.pdf');plt.close(fig)
D=np.loadtxt(root/'data/moderate_rates.csv',delimiter=',',skiprows=1); info=json.loads((root/'data/moderate_summary.json').read_text()); N=D[:,0]; fig=plt.figure(figsize=FIGSIZE); ax=fig.add_axes(AXES)
for j,e in enumerate(['0.1','0.2','0.3']):
    ref=info[e]['fejer'][-1]; y=D[:,j+1]/ref; ax.plot(N,y,color=C[j],marker=M[j],markevery=3,ls=S[j],mfc='white' if j else C[j],label=rf'$rt={e}$'); n=info[e]['Nstar']; ax.scatter(n,info[e]['gstar_over_r']/ref,s=35,marker=M[j],facecolor=C[j],edgecolor='white',lw=.65,zorder=5)
ax.axhline(.5,color='.5',ls='--',lw=.7); ax.axhline(1,color='.5',ls=':',lw=.7);ax.set_xscale('log'); ax.set_xlim(1,550);ax.set_ylim(-.03,1.05); ax.set_xlabel(r'$N$');ax.set_ylabel(r'$g_N/g^{(2048)}$');ax.grid(True);ax.set_axisbelow(True);ax.legend(loc='lower right',frameon=False); ax.text(.96,.96,r'$h=2$',transform=ax.transAxes,ha='right',va='top',fontsize=8.5);ax.tick_params(direction='out',length=3);save(fig,out/'moderate_rate_resolution.pdf');plt.close(fig)
