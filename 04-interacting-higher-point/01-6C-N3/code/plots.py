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
plt.rcParams.update({'font.size':10,'axes.titlesize':11.8,'axes.labelsize':10.4,
                    'axes.titlepad':11, 'legend.fontsize':9.2, 'lines.linewidth':1.9})
f,(a,b)=pair()
D=table('continuous/smooth.csv')
for j,tag,color,dx in [('0','Axis',teal,-.17),('1','Swap',blue,.17)]:
    v=series(D,j,'normal',time_order='32')
    y=[-next(float(w['generalized']) for w in v if w['block']=='le'+str(k)) for k in [2,3,4]]
    a.bar(np.arange(3)+dx,1000*np.array(y),width=.32,color=color,label=tag)
a.set_xticks(range(3),['2','3','4'])
a.set_ylim(0,14.5);a.legend(loc='upper left',frameon=False)
a.set(xlabel='Highest polynomial degree',ylabel=r'$-10^3\lambda_{\min}(G,A)$')
a.set_title('A   Uniform anisotropic mixture',loc='left')
D=table('moment/bounded_probe.csv');D=[r for r in D if float(r['t'])>=1.5]
b.axhline(0,color='#567483',lw=1.1)
for key,label,color,marker in [('even','Even law',coral,'o'),('odd','Odd law',teal,'s')]:
    b.plot(col(D,'t'),1000*col(D,key),color=color,marker=marker,ms=4,label=label)
b.set(xlabel='Probe parameter $t$',ylabel=r'$10^3\,\mathbb{E}[b\,e^{-t(b+1/2)}]$',ylim=(-3.65,5.95))
b.legend(loc='upper right',frameon=False)
b.set_title('B   Same moments, different probes',loc='left')
save(f,'mixtures')
f,(a,b)=pair()
D=table('vertex/grid.csv')
for j,tag,color,ls in [('0','Axis',teal,'-'),('1','Swap',blue,'--')]:
    for s,mark in [('-0.02','o'),('0.02','s')]:
        x=series(D,j,'class',b='0.45',degree_le='2',kappa=s)
        a.plot(col(x,'a_over_b'),-col(x,'normalized'),ls=ls,color=color,label=tag+r', $\kappa=$'+s,
               marker=mark,ms=5,mfc='white' if mark=='s' else color)
a.set(xlabel=r'Centre / support radius $a/b$',yscale='log',ylabel=r'$-\lambda_{\min}$  (quadratic block)')
a.set_title('A   Four-derivative vertex',loc='left')
a.legend(loc='lower left',frameon=False,fontsize=8.5)
D=table('contact/ordinary.csv')
for name,colr,label in [('axis',teal,'Axis'),('flat',coral,'Body diagonal')]:
    D1=series(D,name,'carrier',eta='0.001')
    b.plot(col(D1,'K'),col(D1,'ordinary_fourth')/(3*col(D1,'covariance')**2),'-o',label=label,color=colr,ms=4)
b.axhline(0,color='#476475',lw=1.1)
b.set(xlabel='Carrier momentum $K$',ylabel=r'$S_4(f^4) \,/\, [3 C(f,f)^2]$')
b.set_title('B   Triple contact with full RP',loc='left')
b.legend(loc='upper left',frameon=False)
save(f,'vertices')
f,(a,b)=pair()
D=table('channels/tilted_kernel.csv')
a.axhline(0,color='#567483',lw=1.1)
a.plot(col(D,'t'),1.e5*col(D,'old_free'),ls='--',color=blue,label='Isotropic')
a.plot(col(D,'t'),1.e5*col(D,'value'),color=coral,label='Axis average')
a.plot(2*np.pi,1.e5*col(D,'value')[np.argmin(abs(col(D,'t')-2*np.pi))],'o',ms=5,color=coral)
a.set(xlabel='Sum of positive times',ylabel=r'$10^5 K(u)$',xlim=(4.3,9.95),ylim=(-26,78))
a.legend(frameon=False);a.set_title('A   Exact symmetry, failed RP',loc='left')
D=table('channels/tags.csv');D=[r for r in D if r['s']=='1.0' and float(r['separation'])>0]
for k,co,label,mark in [('sigma_min',blue,r'$\sigma_{\min}(W)$','o'),('S3',teal,r'$|\partial F_{01}|$','s'),('S4',coral,r'$|\partial F_{11}|$','^')]:
    b.loglog(col(D,'separation'),abs(col(D,k)),marker=mark,ms=4,color=co,label=label)
b.set(xlabel=r'Contrast $|z_2-z_1|$',ylabel='Response and singular value')
b.set_title('B   Resolving coincident bands',loc='left');b.legend(frameon=False)
save(f,'channels')
