"""Recompute the mixed witness figure from scalar modes, not PDF digitization."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import resetting as q
ROOT=Path(__file__).resolve().parent
(ROOT/'figures').mkdir(exist_ok=True)
x=np.geomspace(1e-7,1e-1,121)
y=np.array([q.mixed_witnesses(.005,2.5,v) for v in x])
np.savetxt(ROOT/'data/mixed_witness.csv',np.c_[x,y],delimiter=',',header='strength_t,thermal_tw2,dephasing_tw3',comments='')
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'axes.labelsize':10,'pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(3.42,3));ax.loglog(x,y[:,0],color='#0072B2',label='Relaxation, 2 copies');ax.loglog(x,y[:,1],color='#B2182B',ls='--',label='Dephasing, 3 copies');ax.set(xlabel=r'Dissipative strength $\Gamma t$ or $at$',ylabel=r'Witness bound $tw_N$');ax.grid(True,ls='--',alpha=.4);ax.legend(fontsize=8);fig.tight_layout();fig.savefig(ROOT/'figures/mixed_witness.pdf');plt.close(fig)
