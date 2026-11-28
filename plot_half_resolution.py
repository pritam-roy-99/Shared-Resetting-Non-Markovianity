"""Plot numerically determined half-resolution crossings and analytic converse."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import resetting as q
ROOT=Path(__file__).resolve().parent
D=np.genfromtxt(ROOT/'data/half_resolution.csv',delimiter=',',names=True)
x=D['log_inverse_eta'];y=D['N_half_leading']; lo=D['N_lower'];hi=D['N_upper']
plt.rcParams.update({'font.family':'serif','font.serif':['CMU Serif','DejaVu Serif'],'mathtext.fontset':'cm','font.size':9,'axes.labelsize':11,'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':8,'axes.linewidth':.8,'lines.linewidth':1.5,'lines.markersize':4,'pdf.fonttype':42,'grid.linestyle':'--','grid.linewidth':.5,'grid.alpha':.5})
fig,ax=plt.subplots(figsize=(3.42,3.0))
blue='#0072B2';red='#B2182B';green='#009E73'
xx=np.linspace(0,22,300);s=1/(2*q.quantile(2.5,.5));b=1/(2*q.B(2.5))
ax.errorbar(x,y,yerr=[y-lo,hi-y],fmt='o',color=blue,ecolor=blue,capsize=2,label=r'$N_{1/2}$ (numerical)',mfc='white',mew=1.1)
ax.plot(xx,s*xx,color=red,ls='--',label=r'$L/(2B_{h,1/2})$')
ax.plot(xx,b*xx,color=green,ls=':',label=r'$L/(2B_h)$')
ax.set(xlabel=r'$L=\ln(1/\eta)$',ylabel='Register size',xlim=(0,22),ylim=(0,104));ax.set_xticks([0,5,10,15,20]);ax.set_yticks([0,20,40,60,80,100]);ax.grid(True);ax.set_axisbelow(True);ax.legend(loc='upper left',frameon=False,handlelength=2);ax.text(.97,.12,r'$h=2.5$',transform=ax.transAxes,ha='right',fontsize=9);fig.tight_layout(pad=.65);(ROOT/'figures').mkdir(exist_ok=True);fig.savefig(ROOT/'figures/rate_resolution.pdf');plt.close(fig)
