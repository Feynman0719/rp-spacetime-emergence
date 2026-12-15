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
T=csv("flow/trajectory.csv")
def subset(e):return T[(T['eps']==e)&(T['r0']==1.4)]
f,(a,b)=pair()
for e,ax,l in [(0.,a,'A    D = 4   |   logarithmic relaxation'),(.1,b,'B    D = 3.9   |   power law in energy')]:
    for r0,clr in [(1.4,teal),(.75,blue)]:
        R=T[(T['eps']==e)&(T['r0']==r0)]
        ax.plot(R['t'],abs(R['gap']),c=clr,label=fr'$r_0={r0}$',lw=2)
    R=subset(e);x=R['t'];idx=90
    a0=R['gap'][idx]
    if e==0:
        ax.set_xscale('log');ax.set_xlim(1,5.e10)
        guide=a0*(x[1:]/x[idx])**(-7/15)
        L=r'$t^{-7/15}$'
    else:
        ax.set_xlim(0,225)
        guide=a0*np.exp(-(x[1:]-x[idx])*7*e/15)
        L=r'$\exp(-7\epsilon t/15)$'
    ax.plot(x[1:],guide,'--',color=coral,label=L)
    ax.set_ylim(4e-6,1);ax.set_yscale("log")
    ax.set_title(l,loc='left');ax.set_xlabel(r'$t=\log(\Lambda/\mu)$')
    ax.legend(frameon=False,loc='lower left')
a.set_ylabel(r'Velocity mismatch  $|b/f-1|$')
save(f,'flow')
K=table('kernel/defects.csv')
def kt(e,name):
    return [row for row in K if float(row['eps'])==e and float(row['r0'])==1.4 and row['scheme']==name]
f,(a,b)=pair()
for ax,tag,title in [(a,'kin','A    Running local propagators'),(b,'power','B    Momentum dependence, matched power')]:
    R=kt(.1,tag)
    for k,c,style,l in [('hb',teal,'-',r'$h_\phi$'),('hfp',blue,'-',r'$h_\psi^+$'),
                        ('db',teal,'--',r'$d_\phi$'),('dfp',blue,'--',r'$d_\psi^+$')]:
        Y=col(R,k)
        ax.semilogy(col(R,'t'),np.where(Y>1e-12,Y,np.nan),style,c=c,lw=1.8,label=l)
    ax.set_xlabel(r'$t=\log(\Lambda/\mu)$');ax.set_ylim(1e-12,.25)
    ax.set_title(title,loc='left');ax.legend(ncol=2,frameon=False,loc='upper right')
a.set_ylabel('Defect on the unit tangent section')
save(f,'defects')
f,(a,b)=pair()
for name,clr,fmt in [('hf_lab',coral,':'),('hf_infty',blue,'--'),('hf',teal,'-')]:
    R=csv('flow/frames.csv');R=R[R['eps']==.1]
    L={'hf_lab':'Lab speed 1','hf_infty':'Fixed IR speed','hf':'Geometric mean'}[name]
    a.semilogy(R['t'],np.where(R[name]>0,R[name],np.nan),fmt,color=clr,lw=2,label=L)
a.legend(frameon=False);a.set_title('A    Reference speed matters',loc='left')
a.set_ylabel(r'Kinetic $h_\psi$');a.set_xlabel(r'$t=\log(\Lambda/\mu)$')
R=subset(.1)
for k,clr,lab in [('B_gap_b',teal,r'$\phi$'),('B_gap_f',blue,r'$\psi$')]:
    b.plot(R['t'],R[k]/R[k.replace('B_', 'A_')],color=clr,label=r'$B/A$   '+lab,lw=2)
b.plot(R['t'],R['sigma2'],'--',color=coral,lw=1.8,label=r'$\sigma_2$')
b.set_ylim(.65,2.05);b.legend(frameon=False);b.set_title('B    Unit-gap control and affine family',loc='left')
b.set_xlabel(r'$t=\log(\Lambda/\mu)$')
save(f,'frames')
f,(a,b)=pair()
R=csv('flow/integrals.csv')
for e,clr in [(0,teal),(.1,blue),(1,coral)]:
    U=R[(R['eps']==e)&(R['r0']==1.4)&(R['s']>0)]
    a.semilogy(U['s'],U['I_dt'],color=clr,label=f'D = {4-e:g}',lw=2)
U=subset(.1)
b.semilogy(U['s'],U['gap'],color=coral,lw=2,label=r'$|r-1|$')
b.semilogy(U['s'],U['Lshell'],color=blue,lw=2,label=r'$L(h)$, kinetic')
b.semilogy(U['s'],U['Lgap'],'--',color=teal,lw=2,label=r'$L(h)$, unit gap')
a.set_title('A    Unweighted integral of the loss',loc='left')
b.set_title('B    Pointwise comparison, D = 3.9',loc='left')
a.set_ylabel(r'$\int_0^t L(h)\,dt$')
for ax in (a,b):
    ax.set_xlabel(r'$s=\int_0^t y\,dt$');ax.legend(frameon=False)
save(f,'loss')
