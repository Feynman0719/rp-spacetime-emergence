"""Replot from CSV. No regression is inferred from these plots."""
import numpy as np,sys,csv
from pathlib import Path
import matplotlib.pyplot as plt
p=Path(sys.argv[1]);out=p/'figures';out.mkdir()
def load(s):
    with (p/'results'/(s+'.csv')).open() as f:return list(csv.DictReader(f))
def col(a,s):return np.array([float(x[s]) for x in a])
def select(data,**kw):return [r for r in data if all(r[k]==str(v) for k,v in kw.items())]
navy,red,teal,gray='#163e62','#bd492c','#087564','#677589'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,
'axes.labelcolor':navy,'text.color':navy,'axes.edgecolor':'#98aaba','xtick.color':gray,'ytick.color':gray,
'axes.titlesize':11,'axes.titleweight':'bold','legend.fontsize':9,'axes.titlepad':10})
def pair(n=2):
    fig,A=plt.subplots(1,n,figsize=(9.6,3.6),layout='constrained')
    for a in A:a.set_axisbelow(True);a.grid(color='#dfe6ea',linewidth=.7)
    return fig,A
def save(f,n):
    f.savefig(out/(n+'.png'),dpi=220);plt.close(f)
D=load('flow/trajectory');L=load('flow/tail')
for eta,name in [(0.,'four'),(.1,'fixed')]:
    f,axes=pair()
    for ch,ax,title in zip(['Yphi','QF'],axes,['A    Yukawa  /  scalar','B    QED  /  field strength']):
        R=select(D,channel=ch,eta=eta,r0=1.4)
        if ch=='QF':R+=select(L,channel=ch,eta=eta,r0=1.4)
        T=col(R,'t')
        for k,lab,c,st in [('tau',r'$\tau_i$',navy,'-'),('epsilon',r'$\epsilon_i$',red,'-'),('eps_over_tau',r'$\epsilon_i/\tau_i$',teal,'--')]:
            ax.semilogy(1+T if not eta else T,col(R,k),st,color=c,label=lab,lw=2)
        if not eta:ax.set_xscale('log')
        ax.set_xlabel(r'$1+t,\quad t=\log(\Lambda/\mu)$' if not eta else r'$t=\log(\Lambda/\mu)$')
        ax.set_title(title,loc='left');ax.legend(frameon=False,ncol=3,loc='lower left',bbox_to_anchor=(0,-.005))
        a,b=ax.get_ylim();ax.set_ylim(a*(a/b)**.15,b)
    save(f,name)
f,A=pair();data=load('checks/transient')
for ax,k,ti in zip(A,['Yphi','QF'],['A    Yukawa scalar, initial r = 1.40','B    QED field, initial r = 0.75']):
    R=select(data,channel=k);t=col(R,'t');g=col(R,'gap')
    tau=abs(g)/(1 if k=='Yphi' else 1+g)
    ax.plot(t,col(R,'eps24')/float(R[0]['eps24']),color=red,lw=2,marker='o',ms=3.7,label=r'$\epsilon(t)/\epsilon(0)$')
    ax.plot(t,tau/tau[0],color=navy,lw=2,label=r'$\tau(t)/\tau(0)$')
    ax.axhline(1,color=gray,lw=1,ls=':');ax.set_title(ti,loc='left');ax.set_xlabel('RG time t')
    ax.legend(frameon=False,loc='lower left')
save(f,'transient')
f,(a,b)=pair();data=load('bands/mixture');D=load('bands/singular')
for c,k,lab in [(navy,'S','Scalar'),(teal,'D','Dirac'),(red,'F','Field strength')]:
    for ex,st in [('separated','-'),('merging','--')]:
        R=select(data,spin=k,case=ex);a.loglog(col(R,'delta'),col(R,'h'),st,lw=1.9,color=c)
    T=select(D,spin=k);b.loglog(col(T,'threshold_sep'),col(T,'condition'),lw=1.9,color=c,label=lab)
for st,lab in [('-','Fixed separation'),('--','Merging edges')]:a.plot([],[],st,lw=1.7,color=gray,label=lab)
for ax,ti,x,y in [(a,'A    Opposite metric shifts',r'Squared speed shift $\delta$',r'Mixture $h$'),
    (b,'B    Two-moment inversion','Separation in mass squared','Condition number')]:
    ax.set_title(ti,loc='left');ax.set_xlabel(x);ax.set_ylabel(y);ax.legend(frameon=False)
save(f,'mixtures')
