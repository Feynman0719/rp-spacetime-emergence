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
import csv as io
def table(f):
    with (p/'results'/f).open() as s:return list(io.DictReader(s))
def series(data,tag,key='model',**filters):
    return [x for x in data if x[key]==tag and all(x[k]==v for k,v in filters.items())]
def col(rows,k):return np.array([float(r[k]) for r in rows])
D=table('scan/defects.csv')
names=['smooth','critical','mixed','light','flat2','atom']
labs=['Smooth band','Critical, a = 1/4','Pole + band','Two light bands','Edge, a = 2','Single pole']
colors=[teal,coral,blue,'#9a6412','#87559b','#3d4652']
def selected(name):return [a for a in D if a['name']==name and a['side']=='1']
def three():
    f,axes=plt.subplots(1,3,figsize=(10.8,4.1),layout='constrained')
    for a,title in zip(axes,['A   Scalar','B   Dirac','C   Field strength']):
        a.set_title(title,loc='left');a.grid(which='major',color='#e4eaed',linewidth=.65);a.set_axisbelow(True)
        a.set_xlabel(r'$\Delta=|v-1|$')
    return f,axes
for suffix in ['h','d']:
    f,axes=three()
    for a,key in zip(axes,'SDF'):
        for i,name in enumerate(names):
            R=selected(name);x=col(R,'delta');Y=col(R,suffix+key)
            if suffix=='d':Y=np.where(Y>1e-12,Y/x**2,np.nan)
            else:Y=Y/x
            a.semilogx(x,Y,marker=['o','v','s','x','+','d'][i],color=colors[i],label=labs[i],ms=3.8,lw=1.55,ls='--' if i in (2,5) else '-')
        if suffix=='d':
            a.set_yscale('log');a.set_ylim(8e-12,1.)
        else:a.set_ylim(0,.68)
    axes[0].set_ylabel(r'$h/\Delta$' if suffix=='h' else r'$d/\Delta^2$')
    axes[1].legend(loc='upper center',bbox_to_anchor=(.5,-.23),ncol=3,frameon=False,fontsize=9)
    save(f,'ratios_'+suffix)
B=table('bounds/escape.csv')
f,(a,b)=pair()
for i,tag in enumerate('SDF'):
    for ax,kind,style in [(a,'light','-'),(b,'heavy','-')]:
        R=[x for x in B if x['kind']==kind]
        ax.loglog(col(R,'mass'),col(R,'local'+tag),'o-',c=colors[i],label=['Scalar','Dirac','Field strength'][i],ms=3)
        ax.loglog(col(R,'mass'),col(R,'total'+tag),':',c=colors[i],lw=2)
a.set_title('A   Two light bands',loc='left');b.set_title('B   One heavy band',loc='left')
a.set_xlabel('Light mass scale');b.set_xlabel('Heavy mass scale')
a.set_ylabel(r'$h/\tau$ at unit tangent momentum');a.legend(frameon=False)
b.plot([],[],c='#525a6d',label='Local normalization')
b.plot([],[],':',c='#525a6d',label='Global moment')
b.legend(frameon=False,loc='upper left')
save(f,'escape')
f,(a,b)=pair()
Z=table('bounds/spread.csv')
for i,key in enumerate('SDF'):
    R=[r for r in Z if r['spin']==key]
    a.loglog(col(R,'bands'),col(R,'h_over_tau_at_unit'),'o-',color=colors[i],label=['Scalar','Dirac','Field strength'][i],ms=4)
a.loglog(col(R,'bands'),.42/col(R,'bands'),'--',c='#53636d',label=r'$0.42/N$')
a.legend(frameon=False,loc='lower left',fontsize=8);a.set_xlabel('Number of mass bands, N');a.set_ylabel(r'$h/\tau$ at unit tangent momentum')
a.set_title('A   Fixed total spectral weight',loc='left')
R=table('check/pole_gap.csv')
b.loglog(col(R,'gap'),-col(R,'S'),'o-',color=blue,ms=4,label='Translated test, |value|')
P=selected('mixed')
y=col(P,'dS');b.loglog(col(P,'delta'),np.where(y>1e-12,y,np.nan),'s-',color=coral,label='12-mode lower bound',ms=4)
b.loglog(col(R,'gap'),col(R,'gap')**2,':',color=teal,label=r'$\Delta^2$')
b.set_ylabel('Negative part, different tests')
b.set_xlabel(r'$\Delta$');b.legend(frameon=False);b.set_title('B   Isolated scalar pole plus continuum',loc='left')
save(f,'boundary')
