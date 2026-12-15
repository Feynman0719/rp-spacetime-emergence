"""Replot the archived CSV files. Units and fit choices are defined in the report."""
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
p=Path(sys.argv[1]); dst=p/'figures';dst.mkdir()
def csv(name):return np.genfromtxt(p/'results'/name,delimiter=',',names=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,
    'axes.spines.top':False,'axes.labelcolor':'#18374a','text.color':'#18374a',
    'axes.edgecolor':'#92A7B1','xtick.color':'#395568','ytick.color':'#395568',
    'axes.titlesize':11.5,'axes.titleweight':'bold','legend.fontsize':9,'axes.titlepad':12})
teal,coral,blue='#007369','#B64027','#275b8f'
def pair():
    f,ax=plt.subplots(1,2,figsize=(9.4,3.75),layout='constrained')
    for a in ax:a.grid(which='major',color='#e4eaed',linewidth=.65);a.set_axisbelow(True)
    return f,ax
def save(f,name):
    f.savefig(dst/(name+'.png'),dpi=220,pad_inches=.06)
    plt.close(f)
f,(a,b)=pair()
D=csv('free/free.csv');D=D[D['sign']>0]
x=D['eps']
a.set_title('A    Speed mismatch',loc='left')
a.loglog(x,D['d'],'o-',color=teal,ms=3,label=r'$d$  (negative part)')
a.loglog(x,D['h'],'s-',color=coral,ms=3,label=r'$h$  (Hermiticity)')
a.loglog(x,D['metric'],'-',color=blue,lw=1.4,label='Metric distance')
a.set_xlabel(r'$\varepsilon$');a.set_ylabel('Dimensionless defect or distance')
a.legend(frameon=False,loc='lower right')
D=csv('mix/mix.csv')[1:]
b.set_title('B    Off-diagonal mass mixing',loc='left')
for tag,style,color,label in [('slow_d','o-',teal,'d'),('slow_h','s-',coral,'h')]:
    b.loglog(D['eps'],D[tag],style,color=color,ms=4,label=r'$C_{11}$, '+label)
    b.loglog(D['eps'],D[tag.replace('slow','full')],'--',lw=1.6,color=color,label='Full, '+label)
b.set_xlabel(r'$|\epsilon|$');b.set_ylabel('Dimensionless defect');b.legend(frameon=False,ncols=2,loc='lower right',columnspacing=1.)
save(f,'scaling')
f,(a,b)=pair()
D=csv('tubes/spikes.csv');x=D['N']
a.set_title('A    Rotation gap at unit radius',loc='left')
a.semilogx(x,1000*D['rotation_gap'],'o-',ms=4,color=teal,label='Computed gap',base=2)
a.axhline(1000*np.exp(-1)/48,color=coral,ls='--',label=r'Limit $10^3/(48 e)$')
a.set_xticks(x,x.astype(int))
a.set_ylabel(r'$10^3\,[C_N(v)-C_N(e_0)]$')
a.set_ylim(0,8.5);a.legend(frameon=False,loc='lower right');a.set_xlabel('Number of scales N')
b.set_title('B    Upper bound and angular singularity',loc='left')
b.semilogy(x,D['strip'],'o-',color=coral,ms=4,label='Singularity distance')
b.semilogy(x,D['bound'],'s-',color=blue,ms=4,label=r'RP defect bound $\pi/N$')
b.set_ylabel('Log scale');b.set_xlabel('Number of scales N')
b.set_ylim(1e-81,1e4);b.legend(frameon=False,loc='lower left')
save(f,'obstruction')
print('Saved figures to',dst)
