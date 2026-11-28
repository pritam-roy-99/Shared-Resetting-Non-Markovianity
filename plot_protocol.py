from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib import rcParams
from figure_style import configure, save, FIGSIZE, AXES

out = Path(__file__).resolve().parent / "figures"
out.mkdir(exist_ok=True)
rcParams.update({'font.family':'serif','font.serif':['CMU Serif','DejaVu Serif'],
                 'mathtext.fontset':'cm','font.size':8.5,'pdf.fonttype':42,
                 'axes.unicode_minus':False,'savefig.dpi':450})
configure()
blue='#0072B2'; red='#B2182B'; ink='#252525'; grey='#797979'
fig=plt.figure(figsize=FIGSIZE, facecolor='white')
ax=fig.add_axes([.13,.43,.81,.49]); ax.set_xlim(-.12,9.45); ax.set_ylim(-.12,6.35); ax.axis('off')
# All uninterrupted segments have unit slope. Each reset lands on a value
# actually attained by the earlier trajectory.
t1,tau1=3.,1.25
t2,tau2=6.4,4.25
q1=tau1; q2=q1+tau2-t1
end=9.; segments=[(0.,0.,t1,t1),(t1,q1,t2,q1+t2-t1),(t2,q2,end,q2+end-t2)]
for x0,y0,x1,y1 in segments:
    ax.plot([x0,x1],[y0,y1],color=blue,lw=1.65,solid_capstyle='round',zorder=3)
ax.annotate('',xy=(9.38,0),xytext=(0,0),arrowprops={'arrowstyle':'->','lw':.8,'color':ink,'shrinkA':0,'shrinkB':0})
ax.annotate('',xy=(0,6.18),xytext=(0,0),arrowprops={'arrowstyle':'->','lw':.8,'color':ink,'shrinkA':0,'shrinkB':0})
ax.text(-.12,6.15,r'$q(t)$',ha='right',va='center',fontsize=10)
ax.text(9.36,-.28,r'$t$',ha='center',va='top',fontsize=10)
for i,(tau,tt,lo,hi) in enumerate([(tau1,t1,q1,t1),(tau2,t2,q2,q1+t2-t1)],1):
    ax.plot([tau,tt],[lo,lo],color=grey,lw=.7,ls=(0,(3,3)),zorder=1)
    ax.plot([tau,tau],[0,lo],color=grey,lw=.55,ls=(0,(2,3)),zorder=1)
    ax.plot([tt,tt],[0,lo],color=grey,lw=.55,ls=(0,(2,3)),zorder=1)
    ax.scatter([tau],[lo],s=10,facecolor='white',edgecolor=blue,lw=.85,zorder=5)
    ax.scatter([tt],[lo],s=10,facecolor=blue,edgecolor=blue,lw=.5,zorder=5)
    ax.annotate('',xy=(tt,lo+.07),xytext=(tt,hi-.02),arrowprops={'arrowstyle':'-|>','mutation_scale':9,'lw':1.15,'color':red,'shrinkA':0,'shrinkB':0},zorder=4)
    ax.text(tau,-.24,rf'$\tau_{i}$',ha='center',va='top',fontsize=9)
    ax.text(tt,-.24,rf'$t_{i}$',ha='center',va='top',fontsize=9)
ax.text(-.03,-.23,r'$0$',ha='right',va='top',fontsize=8)
ax.text(3.4,5.85,r'$q(t_i^+)=q(\tau_i)$',ha='center',va='center',fontsize=9.4,color=red)
ax.text(3.4,5.30,r'$\tau_i\sim\mathrm{Unif}[0,t_i]$',ha='center',va='center',fontsize=8.5)
# independent common control arrows, with no probe--probe links
bx=fig.add_axes([.08,.062,.86,.27]); bx.set_xlim(0,1); bx.set_ylim(0,1); bx.axis('off')
bx.text(.5,.96,'Same clock realisation',ha='center',va='top',fontsize=9.2)
for x,j in [(0.18,'1'),(0.44,'2'),(.82,'N')]:
    bx.add_patch(FancyArrowPatch((.5,.70),(x,.43),arrowstyle='-|>',mutation_scale=8.5,lw=.8,color=grey,shrinkA=0,shrinkB=0))
    box=FancyBboxPatch((x-.104,.12),.208,.28,boxstyle='round,pad=0.015,rounding_size=.025',facecolor='#F1F7FB',edgecolor=blue,lw=.85)
    bx.add_patch(box)
    bx.text(x,.26,rf'$\mathcal{{E}}_{{\boldsymbol{{q(t)}}}}^{{\boldsymbol{{({j})}}}})
bx.text(.63,.26,r'$\cdots$',ha='center',va='center',fontsize=11)
bx.text(.5,.015,'Noninteracting probes',ha='center',va='top',fontsize=8.5)
for name in ['shared_clock_schematic_revised.pdf']:
    save(fig,out/name,facecolor='white')
plt.close(fig)

# Exact first-order density on an unwrapped phase arc (0<h<pi).
import numpy as np
from scipy.special import xlogy
eta=.17
z=np.linspace(0,1,1001)
positive=1-eta*xlogy(1-z,1-z)
negative=-eta*(1-z+xlogy(z,z))
fig=plt.figure(figsize=FIGSIZE,facecolor='white')
ax=fig.add_axes(AXES)
ax.spines[['top','right']].set_visible(False)
ax.spines[['left','bottom']].set_linewidth(.8)
ax.axhline(0,color=ink,lw=.7)
ax.axvline(1,color=grey,lw=.65,ls=(0,(3,3)))
ax.fill_between(z,0,positive,color=blue,alpha=.16)
ax.fill_between(1+z,0,negative,color=red,alpha=.18)
ax.plot(z,positive,color=blue,lw=1.6)
ax.plot(1+z,negative,color=red,lw=1.6)
ax.set_xlim(0,2.03); ax.set_ylim(-.30,1.20)
ax.set_xticks([0,1,2],[r'$0$',r'$h$',r'$2h$'])
ax.set_yticks([-.17,0,1],[r'$-\eta$',r'$0$',r'$1$'])
ax.set_xlabel(r'Phase $\theta$',labelpad=3,fontsize=10)
ax.set_ylabel(r'$h\,d\mu_\eta/d\theta$',labelpad=4,fontsize=10)
ax.tick_params(direction='out',length=3,width=.7)
ax.text(.48,.60,'Positive arc',color=blue,ha='center',fontsize=9)
ax.annotate('Negative tail',xy=(1.12,-.105),xytext=(1.56,.30),ha='center',color=red,fontsize=9,arrowprops=dict(arrowstyle='->',lw=.8,color=red))
ax.text(1.50,.91,r'$0<h<\pi$',ha='center',fontsize=9)
ax.text(1.50,.75,r'$\eta=0.17$',ha='center',fontsize=9)
ax.text(1.51,-.235,r'Mass: $\eta/4+O(\eta^2),ha='center',fontsize=7.6)
save(fig,out/'signed_intermediate_phase_law.pdf',facecolor='white')
plt.close(fig)
,ha='center',va='center',fontsize=11,color=ink,math_fontfamily='cm')
bx.text(.63,.26,r'$\cdots$',ha='center',va='center',fontsize=11)
bx.text(.5,.015,'Noninteracting probes',ha='center',va='top',fontsize=8.5)
fig.savefig(out/'shared_clock_schematic_revised.pdf',facecolor='white')
plt.close(fig)

# Exact first-order density on an unwrapped phase arc (0<h<pi).
import numpy as np
from scipy.special import xlogy
eta=.17
z=np.linspace(0,1,1001)
positive=1-eta*xlogy(1-z,1-z)
negative=-eta*(1-z+xlogy(z,z))
fig=plt.figure(figsize=FIGSIZE,facecolor='white')
ax=fig.add_axes(AXES)
ax.spines[['top','right']].set_visible(False)
ax.spines[['left','bottom']].set_linewidth(.8)
ax.axhline(0,color=ink,lw=.7)
ax.axvline(1,color=grey,lw=.65,ls=(0,(3,3)))
ax.fill_between(z,0,positive,color=blue,alpha=.16)
ax.fill_between(1+z,0,negative,color=red,alpha=.18)
ax.plot(z,positive,color=blue,lw=1.6)
ax.plot(1+z,negative,color=red,lw=1.6)
ax.set_xlim(0,2.03); ax.set_ylim(-.30,1.20)
ax.set_xticks([0,1,2],[r'$0$',r'$h$',r'$2h$'])
ax.set_yticks([-.17,0,1],[r'$-\eta$',r'$0$',r'$1$'])
ax.set_xlabel(r'Phase $\theta$',labelpad=3,fontsize=10)
ax.set_ylabel(r'$h\,d\mu_\eta/d\theta$',labelpad=4,fontsize=10)
ax.tick_params(direction='out',length=3,width=.7)
ax.text(.48,.60,'Positive arc',color=blue,ha='center',fontsize=9)
ax.annotate('Negative tail',xy=(1.12,-.105),xytext=(1.56,.30),ha='center',color=red,fontsize=9,arrowprops=dict(arrowstyle='->',lw=.8,color=red))
ax.text(1.50,.91,r'$0<h<\pi$',ha='center',fontsize=9)
ax.text(1.50,.75,r'$\eta=0.17$',ha='center',fontsize=9)
ax.text(1.51,-.23,r'$\mu_\eta^-(\mathbb{T})=\eta/4+O(\eta^2)$',ha='center',fontsize=7.6)
fig.savefig(out/'signed_intermediate_phase_law.pdf',facecolor='white')
plt.close(fig)
,ha='center',fontsize=7.6)
fig.savefig(out/'signed_intermediate_phase_law.pdf',facecolor='white')
plt.close(fig)
,ha='center',va='center',fontsize=11,color=ink,math_fontfamily='cm')
bx.text(.63,.26,r'$\cdots$',ha='center',va='center',fontsize=11)
bx.text(.5,.015,'Noninteracting probes',ha='center',va='top',fontsize=8.5)
fig.savefig(out/'shared_clock_schematic_revised.pdf',facecolor='white')
plt.close(fig)

# Exact first-order density on an unwrapped phase arc (0<h<pi).
import numpy as np
from scipy.special import xlogy
eta=.17
z=np.linspace(0,1,1001)
positive=1-eta*xlogy(1-z,1-z)
negative=-eta*(1-z+xlogy(z,z))
fig=plt.figure(figsize=FIGSIZE,facecolor='white')
ax=fig.add_axes(AXES)
ax.spines[['top','right']].set_visible(False)
ax.spines[['left','bottom']].set_linewidth(.8)
ax.axhline(0,color=ink,lw=.7)
ax.axvline(1,color=grey,lw=.65,ls=(0,(3,3)))
ax.fill_between(z,0,positive,color=blue,alpha=.16)
ax.fill_between(1+z,0,negative,color=red,alpha=.18)
ax.plot(z,positive,color=blue,lw=1.6)
ax.plot(1+z,negative,color=red,lw=1.6)
ax.set_xlim(0,2.03); ax.set_ylim(-.30,1.20)
ax.set_xticks([0,1,2],[r'$0$',r'$h$',r'$2h$'])
ax.set_yticks([-.17,0,1],[r'$-\eta$',r'$0$',r'$1$'])
ax.set_xlabel(r'Phase $\theta$',labelpad=3,fontsize=10)
ax.set_ylabel(r'$h\,d\mu_\eta/d\theta$',labelpad=4,fontsize=10)
ax.tick_params(direction='out',length=3,width=.7)
ax.text(.48,.60,'Positive arc',color=blue,ha='center',fontsize=9)
ax.annotate('Negative tail',xy=(1.12,-.105),xytext=(1.56,.30),ha='center',color=red,fontsize=9,arrowprops=dict(arrowstyle='->',lw=.8,color=red))
ax.text(1.50,.91,r'$0<h<\pi$',ha='center',fontsize=9)
ax.text(1.50,.75,r'$\eta=0.17$',ha='center',fontsize=9)
ax.text(1.51,-.23,r'$\mu_\eta^-(\mathbb{T})=\eta/4+O(\eta^2)$',ha='center',fontsize=7.6)
fig.savefig(out/'signed_intermediate_phase_law.pdf',facecolor='white')
plt.close(fig)
