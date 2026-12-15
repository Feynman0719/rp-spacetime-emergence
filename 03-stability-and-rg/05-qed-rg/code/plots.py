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
R=csv('flow/trajectory.csv');K=table('kernel/defects.csv')
def part(e,mode):
    return [r for r in K if r['eps']==str(e) and r['r0']=='1.4' and r['scheme']==mode]
f,axes=pair()
for ax,e,t in zip(axes,(0.,.1),('A   D = 4   |   log time axis','B   D = 3.9   |   linear time axis')):
    for r,c in [(1.4,teal),(.75,blue)]:
        T=R[(R['r0']==r)&(R['eps']==e)]
        X=T['t'];ax.semilogy(X[1:],abs(T['gap'][1:]),color=c,label=fr'$r_0={r}$',lw=2)
    if e==0:
        ax.set_xscale('log');ax.set_xlim(1,3000)
        guide=abs(T['gap'][-15])*(X[1:]/X[-15])**-3
    else:
        ax.set_xlim(0,57);guide=abs(T['gap'][-15])*np.exp(-.3*(X[1:]-X[-15]))
    ax.plot(X[1:],guide,'--',color=coral,label=r'$t^{-3}$' if not e else r'$\exp(-0.3t)$')
    ax.set_title(t,loc='left');ax.set_ylim(2.e-7,1);ax.legend(frameon=False,loc='lower left');ax.set_xlabel(r'$t=\log(\Lambda/\mu)$')
axes[0].set_ylabel(r'$|v_\psi/c_A-1|$')
save(f,'flow')
f,axes=pair()
for ax,e,t in zip(axes,(0.,.1),('A   D = 4','B   D = 3.9')):
    for m,c in [('kin',blue),('power',coral)]:
        D=part(e,m)
        for k,style in [('hF','-'),('dF','--')]:
            X=col(D,'gap');Y=col(D,k)
            ax.loglog(X,np.where(Y>1e-12,Y,np.nan),style,color=c,label=m+'   $'+k[0]+'_F$',lw=2)
    ax.set_ylim(1.e-12,.6);ax.set_title(t,loc='left')
    ax.set_xlabel(r'Velocity gap  $|r-1|$');ax.legend(frameon=False,loc='upper left',ncol=2,handlelength=1.4,columnspacing=1.0)
axes[0].set_ylabel('Field strength defect')
save(f,'field')
f,(a,b)=pair()
D=part(.1,'power')
for j,c in [(0,teal),(1,blue),(3,coral)]:
    x=col(D,'t');y=col(D,f'h{j}p')/col(D,'gap')
    label=fr'$\xi={j}$'
    a.plot(x,y,color=c,lw=2,label=label)
    y=col(D,f'd{j}p')
    b.semilogy(x,np.where(y>1e-12,y,np.nan),color=c,lw=2,label=label)
a.plot(x,col(D,'hF')/col(D,'gap'),':',lw=2,c='#675366',label=r'$F$')
a.set_title('A   Skew part per unit mismatch',loc='left');b.set_title('B   Negative part in the Dirac sector',loc='left')
a.set_ylabel(r'$h/|r-1|$');b.set_ylabel(r'$d_\psi^+$')
for ax in (a,b):ax.legend(frameon=False,ncol=2);ax.set_xlabel(r'$t=\log(\Lambda/\mu)$')
save(f,'gauge')
f,(a,b)=pair()
Z=csv('check/precision.csv')
a.semilogy(Z['order'],-Z['rho148'],'o-',color=teal,ms=5,lw=1.8)
for row in Z[[0,3,5,7]]:
    x=row['order'];y=-row['rho148']
    a.annotate(f"{row['gap']:.4g}",(x,y),xytext=(6,6) if x<30 else (-41,7),textcoords='offset points',fontsize=9)
a.set_xlabel('Number of time modes');a.set_ylabel('Absolute negative Rayleigh value')
a.set_title('A   Transverse witness  |  labels give gap',loc='left')
L=table('check/sweep.csv')
for sign,style in [('1','-'),('-1','--')]:
    for rule,c in [('fixed',teal),('running',blue)]:
        D=[d for d in L if d['side']==sign and d['mode']==rule]
        b.loglog(abs(col(D,'gap')),col(D,'landau_ratio'),style,color=c,label=('fixed' if rule=='fixed' else 'varying')+(',  +' if sign=='1' else ',  −'))
b.set_title('B   Landau gauge  |  two sides of equality',loc='left')
b.set_ylabel(r'$d_\psi^+/(y|r-1|)$');b.set_xlabel(r'Velocity gap $|r-1|$');b.legend(ncol=2,frameon=False,loc='center left')
save(f,'witness')
