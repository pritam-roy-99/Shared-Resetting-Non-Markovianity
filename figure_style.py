"""Common vector-figure style: fixed canvas and aligned axes, bold math and text."""
import re
import matplotlib as mpl
from matplotlib.text import Text
FIGSIZE=(3.42,3.0)
AXES=[.20,.18,.75,.72]

def configure():
    mpl.rcParams.update({'font.family':'serif','font.serif':['DejaVu Serif'],
       'font.weight':'bold','axes.labelweight':'bold','mathtext.fontset':'dejavuserif',
       'mathtext.default':'it','font.size':9,'axes.labelsize':10.5,
       'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':8.3,
       'axes.linewidth':.9,'pdf.fonttype':42,'grid.linewidth':.5,'grid.alpha':.4})

def bold_math(s):
    return re.sub(r'\$([^$]+)\$',lambda m:'$'+r'\boldsymbol{'+m.group(1)+'}$' if not any(k in m.group(1) for k in (r'\boldsymbol',r'\mathcal',r'\mathbb')) else m.group(0),s)

def bold(fig):
    # Materialise tick labels first. Tick formatters may reset their strings
    # during rendering; plain ticks use font weight and math ticks use bf font.
    fig.canvas.draw()
    for t in fig.findobj(Text):
        t.set_fontweight('bold')
        if t.get_text() and '$' in t.get_text():
            t.set_text(bold_math(t.get_text()))
    for ax in fig.axes:
        # Preserve automatic tick values, including logarithmic exponents.
        for axis in (ax.xaxis,ax.yaxis):
            for t in axis.get_ticklabels(which='both'):
                t.set_fontweight('bold')
        ax.xaxis.get_offset_text().set_fontweight('bold')
        ax.yaxis.get_offset_text().set_fontweight('bold')

def save(fig,path,**kwargs):
    bold(fig)
    fig.savefig(path,**kwargs)
