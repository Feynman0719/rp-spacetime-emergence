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
f,(a,b)=pair()
data=table("scan/peaks.csv")
for ax,field,title,power in [(a,'d1','A    Negative part',2),(b,'h1','B    Hermiticity defect',1)]:
    ax.set_title(title,loc='left')
    for tag,label,clr,marker in [('Hel','Helicity',teal,'o'),('W','Weyl',blue,'s'),('LF','Proca splitting (F)',coral,'^')]:
        rows=series(data,tag)[1:]
        x=col(rows,'eps')
        ax.loglog(x,col(rows,field),'-'+marker,ms=3.8,label=label,color=clr)
    ax.loglog(x,.014*x**power,'--',color='#76818B',label='Slope '+str(power))
    ax.set_xlabel(r'Deformation $\varepsilon$ or $\lambda$')
    ax.legend(frameon=False,fontsize=8,loc='upper left')
save(f,'scaling')
f,(a,b)=pair()
D=table("obstructions/uv.csv")
a.set_title('A    Tangential perturbation',loc='left')
r=series(D,'0.0','beta')
x=col(r,'N')
a.semilogy(x,col(r,'metric'),'-o',color=blue,label='Metric gap')
a.semilogy(x,col(r,'h_test'),'-s',color=coral,label='Skew probe')
a.semilogy(x,.028/x,'--',color='#76818b',label='0.028 / N')
a.set_xlabel('Number of widths N')
a.legend(frameon=False)
b.set_title('B    Light pole and Taylor order',loc='left')
data=table("ir/light.csv")
for tag,label,clr in [('D','Dirac, slope 2/3',teal),('F','Two-form, slope 1/2',coral)]:
    r=series(data,tag,'tag',beta='2.0')
    b.loglog(col(r,'h_probe'),col(r,'gap'),'-o',ms=4,color=clr,label=label)
b.set_xlabel('Skew probe')
b.set_ylabel('Low-momentum coefficient gap')
b.legend(frameon=False,loc='upper left')
save(f,'ir')
print('Saved',dst)
