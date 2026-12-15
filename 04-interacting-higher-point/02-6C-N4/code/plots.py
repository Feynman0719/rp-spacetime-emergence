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
ink='#154053'
def line(a,x,y,c,l,ls='-',m=''):
    a.plot(x,y,ls=ls,color=c,label=l,marker=m,ms=4)
def origin(a):
    a.axhline(0,color=ink,lw=1.1,zorder=1)
def finish(a,title,x,y,loc='best'):
    a.set(xlabel=x,ylabel=y);a.set_title(title,loc='left')
    a.legend(loc=loc,frameon=True,facecolor='white',edgecolor='none',framealpha=.9)
f,(a,b)=pair()
D=csv('distance/competition.csv')
E=csv('distance/degree2.csv')
for j,c,tag in [(0,blue,r'$G_1$'),(1,coral,r'$C$')]:
    for i,style,lab in [(0,'--','one'),(1,'-','both')]:
        d=D[(D['law']==1)&(D['normal']==0)&(D['full']==j)&(D['both']==i)&(D['L']<=8)]
        line(a,d['L'],d['log_ratio']/np.log(10),c,tag+', '+lab,style)
    e=E[(E['normal']==0)&(E['full']==j)&(E['L']<=8)]
    line(b,d['L'],d['log_ratio']/np.log(10),c,tag+', 1 vs 3','--')
    line(b,e['L'],e['log_ratio']/np.log(10),c,tag+', 2 vs 2','-')
origin(a);origin(b)
finish(a,'A   Which cluster moves?',r'Distance $L$',r'$\log_{10}\mathcal{R}_{13}$','center right')
finish(b,'B   Both clusters move',r'Distance $L$',r'$\log_{10}$ (Cauchy ratio)','center right')
save(f,'distance')
f,(a,b)=pair()
v=table('spectrum/polynomial.csv')
for tag,colr,m,lab in [('band',coral,'o','Band'),('fast',teal,'s','Exponential tail'),('p0',blue,'^','Power tail')]:
    d=[r for r in v if r['sigma']==tag and float(r['distance'])==2 and float(r['N'])<=5]
    line(a,col(d,'N'),np.log10(col(d,'ratio')),colr,lab,'-',m)
origin(a);origin(b)
finish(a,r'A   Fixed filter family, $L=1$',r'Extra polynomial degree $N$',r'$\log_{10}\mathcal{R}_{13}$','upper left')
d=[r for r in table('spectrum/optimal.csv') if r['sigma']=='p0' and float(r['distance'])<=16]
for key,co,ls,m,tag in [('unrestricted',coral,'-','o','All linear tests'),('raw_g',ink,'--','','Fixed unfiltered test'),('filtered',teal,'-','s','Pole removed')]:
    line(b,col(d,'distance')/2,np.log10(col(d,key)),co,tag,ls,m)
finish(b,'B   Projection on the linear sector',r'Distance $L$',r'$\log_{10}$ (cost / $Q_{33}$)','upper left')
save(f,'spectrum')
f,(a,b)=pair()
D=table('exchange/exchange.csv')
for j,c,tag in [(0,teal,'Axis'),(1,coral,'Swap')]:
    d=[r for r in D if float(r['L'])==1 and int(r['class'])==j and float(r['k'])==1.e-5 and float(r['nu'])<=48]
    line(a,col(d,'nu'),col(d,'min')*1e11,c,tag,'-','o' if j==0 else 's')
origin(a);origin(b)
finish(a,r'A   Tensor transfer, $g=10^{-5}$',r'Radial frequency $\nu$',r'$10^{11}\lambda_{\min}$','upper right')
D=csv('gram/quadratic.csv')
for j,c,tag in [(0,blue,r'$G_1$'),(1,coral,r'$C$')]:
    d=D[(D['normal']==0)&(D['L']==1)&(D['k']==.0002)&(D['full']==j)]
    line(b,d['nu'],d['eigen']*1e9,c,tag,'-','o' if j==0 else 's')
finish(b,r'B   Local vertex, $\kappa=2\times 10^{-4}$',r'Radial frequency $\nu$',r'$10^9\lambda_{\min}$','lower left')
save(f,'exchange')
f,(a,b)=pair()
D=csv('nonlinear/difference.csv')
for g,c,m in [(0,ink,'^'),(.15,teal,'s'),(.3,coral,'o')]:
    d=D[D['amplitude']==g]
    line(a,-np.log2(d['step']),1.e4*d['total_over_step_sq'],c,'$a='+str(g)+'$','-',m)
a.axhline(-4*.3**4*(529/2520)**3*1.e4,color=coral,ls='--',lw=1)
origin(a);origin(b)
finish(a,'A   Nonlinear product field',r'$-\log_2 d$',r'$10^4 (c^T M c)/d^2$','upper right')
D=csv('angular/laguerre.csv')
for j,c,m,s in [(0,blue,'o','Axis'),(1,coral,'s','Swap')]:
    d=D[(D['normal']==j)&(D['size']==8)&(D['shift']<=2)]
    line(b,d['shift'],d['candidate_min']*1e3,c,s,'-',m)
finish(b,'B   Exterior Hankel test',r'Gap shift',r'$10^3\lambda_{\min}$','lower right')
save(f,'exterior')
f,(a,b)=pair()
D=csv('tube/depth.csv')
for j,c,m,tag in [(0.,teal,'o','0'),(.75,blue,'s','0.75'),(1.48,coral,'^','1.48')]:
    d=D[(D['k']==2)&(D['theta']==j)]
    line(a,d['y'],d['steps'],c,r'$\theta='+tag+'$',m=m)
a.yaxis.set_major_locator(MaxNLocator(integer=True))
finish(a,r'A   Extension of two gaps',r'Imaginary angle $y$',r'Convexification steps','upper left')
D=csv('insertion/bounds.csv')
for j,c,m,tag in [(.1,coral,'o','0.10'),(.5,blue,'s','0.50'),(1.,teal,'^','1.00'),(2.,ink,'v','2.00')]:
    d=D[D['a']==j]
    line(b,-np.log2(d['eps']),np.log2(d['test_norm']),c,r'$a='+tag+'$')
finish(b,r'B   Gaussian field with a mass tail',r'$-\log_2\epsilon$',r'$\log_2$ (tested insertion norm)','upper left')
save(f,'growth')
f,(a,b)=pair()
D=csv('eighth/gram.csv')
origin(a);origin(b)
for x,id0,tit in [(a,0,'A   Axis'),(b,1,'B   Swap')]:
    for j,c,m,tag in [(.02,teal,'o',r'$0.02$'),(1.e-6,blue,'s',r'$10^{-6}$'),(1.e-12,coral,'^',r'$10^{-12}$'),(0.,ink,'',r'$0$')]:
        d=D[(D['normal']==id0)&(D['k']==j)&(D['distance']<=12)]
        line(x,d['distance'],d['log10ratio'],c,tag,ls='-' if j else '--',m=m)
    finish(x,tit,r'Centre separation $R=2L$',r'$\log_{10}\mathcal{R}_{22}$','upper left')
    x.set(ylim=(-1.9,16.6))
save(f,'eighth')
f,(a,b)=pair()
D=csv('strings/curve.csv')
for x,c,m in [(0.,teal,'o'),(-.82,blue,'s'),(-1.53,coral,'^')]:
    part=D[(D['angle']==x)&(D['y']>=1)]
    line(a,part['y'],part['loss'],c,r'$\alpha='+str(x)+'$',m=m)
a.set_ylim(bottom=0)
finish(a,'A   Repeated strip estimates',r'Imaginary angle $y$',r'Summed log bound (variable part)','center right')
G=np.linspace(0.,1.,101)
b.fill_between(G,0,3+G,alpha=.075,color=teal)
line(b,G,3+G,teal,r'R3   $3+\gamma$')
line(b,G,2+2*G,coral,r'R2   $2+2\gamma$',ls='--')
line(b,G,2*G,blue,r'R1   $2\gamma$',ls=':')
for d in [4,5,6,7,8]:
    b.scatter([1.],[.5*d],s=23,marker='o',facecolors=(teal if d<8 else 'white'),edgecolors=teal,zorder=5)
b.scatter([0.],[2.],s=27,facecolors=coral,edgecolors=coral,zorder=5)
b.scatter([0.],[3.],s=27,facecolors='white',edgecolors=teal,zorder=5)
b.set_xlim(-.035,1.05);b.set_ylim(0.,4.3)
finish(b,'B   Sufficient bounds for R1–R3',r'UV exponent $\gamma$',r'Growth exponent $\alpha$','lower right')
save(f,'strings')
f,(a,b)=pair()
D=csv('heat/gram.csv')
for tag,co,m in [(.02,teal,'o'),(1.e-6,blue,'^'),(1.e-12,coral,'s')]:
    sub=D[(D['pole']==1)&(D['normal']==0)&(D['layout']==0)&(D['zeta']==.75)&(D['N']<=32)&(D['kappa']==tag)]
    line(a,sub['N'],sub['log_corr'],co,rf'$\kappa={tag:g}$',m=m)
origin(a);origin(b)
finish(a,'A   Two shells, fixed positions',r'Momentum $N$',r'$\log(Q_{12}/\sqrt{Q_{11}Q_{22}})$','lower right')
D=csv('heat/delayed.csv')
for P,c,m,ls,tag in [(0,teal,'o','-','Continuum'),(1,coral,'s','-','Pole + continuum')]:
    sub=D[(D['pole']==P)&(D['normal']==0)&(D['kappa']==.02)&(D['L']<=30)]
    line(b,sub['L'],sub['log_corr'],c,tag,ls,m)
finish(b,'B   Fixed shells, one position moved',r'Distance $L$',r'$\log(Q_{12}/\sqrt{Q_{11}Q_{22}})$','upper left')
save(f,'heat')
f,(a,b)=pair()
D=csv('product/gram.csv')
for d,e,c,z,name in [(8,.5,teal,'-','Eight factors'),(2,.5,coral,'-','Lognormal factor'),(8,0.,blue,'--','Wick control')]:
    sub=D[(D['degree']==d)&(D['eta']==e)&(D['normal']==0)&(D['T']<=140)]
    line(a,sub['T'],sub['T2_log_corr'],c,name,z)
origin(a)
a.axhline(.875,color=ink,linestyle=':',linewidth=1.)
finish(a,'A   Equal thresholds',r'Separation $T$',r'$T^2\log(B_{12}/\sqrt{B_{11}B_{22}})$','lower right')
D=table('hidden/first.csv')
for key0,c,m,ls,lab in [('0',teal,'o','-','Axis'),('1',coral,'s','--','Diagonal')]:
    sel=series(D,key0,key='normal',T0='14')
    sel=[x for x in sel if float(x['eta'])!=0]
    assert len(sel)==4 and min(col(sel,'first_size'))>0
    line(b,col(sel,'eta'),col(sel,'first_size'),c,lab,ls,m)
b.set_xscale('log')
b.invert_xaxis()
b.set_xticks([.5,.1,.01,.001],['0.5','0.1','0.01','0.001'])
b.set_ylim(5,60)
finish(b,'B   Faster connected term',r'Noise parameter $\eta$',r'First indefinite matrix size','upper left')
save(f,'product')

f,(a,b)=pair()
d=csv('resolved/gram.csv')
for r,c,style in [(0.,ink,'--'),(.5,blue,'-'),(1.,teal,'-'),(2.,coral,'-')]:
    S=d[(d['pole']==1)&(d['eta']==1.)&(d['offset']==r)&(d['T']>=.75)&(d['T']<=16.)]
    line(a,S['T'],S['normalized_min'],c,rf'$r={r:g}$',style)
origin(a)
a.set_yscale('symlog',linthresh=.00005,linscale=.48)
a.set_yticks([-.001,-.0001,0.,.0001,.001,.01,.1],
             [r'$-10^{-3}$',r'$-10^{-4}$','0',r'$10^{-4}$',r'$10^{-3}$',r'$10^{-2}$',r'$10^{-1}$'])
a.set_ylim(-.008,.17)
finish(a,'A   From squares to separated pairs',r'Centre separation $T$',r'Normalized minimum','upper right')
D=csv('resolved/angles.csv')
for fld,c,lab in [('axis_pair',teal,'One axial pair'),('second_jet',coral,'Second derivative')]:
    line(b,D['angle']*180/np.pi,D[fld]/D[fld].max(),c,lab)
b.set_xticks([0,15,30,45,60,75,90]);b.set_ylim(-.035,1.30)
finish(b,'B   Rotation of the four points',r'Angle (degrees)',r'Tilt contribution / peak','upper center')
save(f,'resolved')
f,(a,b)=pair()
d=csv('contrast/scan.csv')
for ax,pol,lo,hi in [(a,0,40.,57.),(b,1,124.,166.)]:
    for eta,c,name,sty in [(1,teal,'Positive','-'),(-1,coral,'Negative','-'),(1.e-12,teal,r'$+10^{-12}$','--'),(-1.e-12,coral,r'$-10^{-12}$','--')]:
        # Positive value means off-diagonal exceeds the upper (or lower)
        # Cauchy-Schwarz barrier, according to its sign.
        sub=d[(d['Z']==pol)&(d['eta']==eta)&(d['normal']==0)&(d['T']>=lo)&(d['T']<=hi)]
        assert np.all(sub['perturbation']>0)
        margin=1-np.sign(eta)*sub['wick_corr']
        y=np.log10(abs(eta)*sub['perturbation']/margin)
        assert np.all((y>0)==(sub['sign']<0))
        line(ax,sub['T'],y,c,name,sty)
    origin(ax)
    ax.set_ylim(-6.,6.)
    finish(ax, 'B   With an isolated pole' if pol else 'A   Without a pole', r'Centre separation $T$',r'$\log_{10}$ (signal / allowed margin)','upper left')
save(f,'contrast')
f,(a,b)=pair()
d=csv('square/monotone.csv')
for k,color,name in [(0,teal,'Free'),(1,coral,'Four derivatives')]:
    tab=d[(d['operator']==k)&(d['diagonal']==0)&(d['y']<=8)]
    line(a,tab['y'],(tab['log_square']-tab['log_square'][0])/np.log(10),color,name)
    line(a,tab['y'],(tab['log_upper']-tab['log_upper'][0])/np.log(10),color,name+' bound','--')
finish(a,'A   A square at imaginary angle',r'Rapidity $y$',r'$\log_{10}(D_y/D_0)$','upper left')
d=csv('square/cuts.csv')
tab=d[(d['operator']==1)&(d['y']==2)]
for col1,co,ls,n in [('absolute',teal,'-',r'$|S_4|$'),('first',blue,'--','One cut'),('second',coral,'-.','Two cuts')]:
    line(b,tab['i']*90/72,np.log10(tab[col1]),co,n,ls)
b.set_xticks([0,15,30,45,60,75,90])
b.set_ylim(8.,36.)
finish(b,'B   Comparing two cuts',r'Real angle (degrees)',r'$\log_{10}$ value','upper left')
save(f,'square')
f,(a,b)=pair()
tab=csv('critical/shrink.csv')
for v,color,ls in [(.0,blue,'--'),(1.,'#877176','-.'),(1.5,teal,'-'),(2.,coral,'-')]:
    sel=tab[tab['alpha']==v]
    line(a,sel['j'],np.log10(sel['fourth']),color,r'$\alpha='+str(v)+'$',ls)
a.set_xticks([2,6,10,14,18])
finish(a,'A   Moment of a shrinking probe (VI)',r'$j$   with $\epsilon=2^{-j}$',r'$\log_{10}\, \mathrm{E}\,|\phi(f_\epsilon)|^4$','lower left')
tab=csv('twins/gram.csv')
origin(b)
for axis,color,typ in [(0,blue,'axis'),(1,coral,'diagonal')]:
    for kk,ls,name in [(0.02,'-',r'$0.02$'),(2.e-6,'--',r'$2\,10^{-6}$')]:
        sel=tab[(tab['normal']==axis)&(tab['alpha']==.5)&(tab['pole']==1)&(tab['kappa']==kk)]
        line(b,sel['j'],sel['normalized_min'],color,typ+', '+name,ls,'o' if ls=='-' else '')
b.set_xticks([0,3,6,9,12,15,18])
b.set_ylim(-.245,.084)
finish(b,'B   Paired-center RP test (VII)',r'$j$   with $\epsilon=2^{-j}$',r'$\lambda_{\min}$   (unit diagonal)','lower left')
b.get_legend().remove()
b.legend(loc='lower left',ncol=1,fontsize=8.5,framealpha=.91,edgecolor='none')
save(f,'twins')

f,(a,b)=pair()
d=csv('faces/gram.csv')
for h1,h2,n,tag in [(teal,coral,0,'axis'),(blue,'#8E5423',1,'diagonal')]:
    tab=d[(d['Z']==1)&(d['kappa']==.02)&(d['normal']==n)]
    for k in (1,0):
        r=tab[tab['mode']==k]
        line(a,r['j'],r['normalized_min'],h1 if not k else h2,('internal, ' if k else 'reflected, ')+tag,'-' if n==0 else '--','o' if not k and n==1 else '')
origin(a)
a.set_xlim(-.25,12.)
a.set_ylim(-.18,.142)
a.set_xticks([0,2,4,6,8,10,12])
finish(a,'A   Two orders of testing (VIII)',r'$j$   with distance $2^{-j}$',r'$\lambda_{\min}$   (unit diagonal)','lower right')
a.get_legend().remove()
a.legend(loc='center right',fontsize=8.4,edgecolor='none',framealpha=.94)
d=csv('faces/top.csv')
x=d['j']
line(b,x,x*9+np.log2(d['scaled_K']/d['scaled_K'][0])-9,blue,'Four-point factor')
line(b,x,x+np.log2(d['scaled_F8']/d['scaled_F8'][0])-1,coral,'Mode 8')
line(b,x,8*(x-1),teal,'RP lower slope','--')
finish(b,'B   Growth of the highest mode',r'$j$   with $T=2^{-j}$',r'$\log_2$ relative to $j=1$','upper left')
b.set_xticks([1,4,8,12,16,18])
save(f,'faces')


f,(a,b)=pair()
d=csv('masked/probes.csv')
for mode,c,l in [(0,teal,'Reflected gaps'),(1,blue,'Internal gaps')]:
    v=d[(d['Z']==1)&(d['normal']==0)&(d['kappa']==.02)&(d['mode']==mode)]
    line(a,v['j'],v['normalized_min'],c,l,'-','o' if mode==0 else '')
v=csv('masked/eighth.csv')
v=v[v['Z']==1]
line(a,v['j'],v['normalized_min'],coral,'Mode 8','--')
origin(a)
a.set_xlim(-.15,16.25)
a.set_xticks([0,4,8,12,16])
finish(a,'A   Two leading tests and mode 8 (IX)',r'$j$   with $\delta=2^{-j}$',r'$\lambda_{\min}$   (unit diagonal)','center right')
d=csv('masked/diagonal.csv')
for k,c,l,ls in [(1.,'#796384','1','-.'),(.02,coral,'0.02','-'),(1.e-6,blue,r'$10^{-6}$','--'),(1.e-12,teal,r'$10^{-12}$','-')]:
    v=d[(d['Z']==1)&(d['normal']==0)&(d['kappa']==k)&(d['j']>=3)]
    line(b,v['j'],np.log10(-k*v['connected']/v['wick']),c,l,ls,'o' if k==.02 else '')
origin(b)
b.set_xticks([3,6,10,14,20,25,30,36])
finish(b,'B   Real probe with unequal gaps',r'$j$   for gaps $2^{-2j}$ and $2^{-j}$',r'$\log_{10}(-Q_{\rm conn}/Q_{\rm Wick})$','upper left')
b.legend(title=r'$\kappa$',loc='upper left',fontsize=8.6,edgecolor='none',framealpha=.95,ncol=2)
save(f,'masked')



f,(a,b)=pair()
d=csv('ward/time.csv')
for z,c,st in [(.03125,coral,'-'),(.125,blue,'-'),(.25,teal,'-'),(.5,'#906931','--'),(1.,'#545060',':')]:
    v=d[d['zeta']==z]
    line(a,v['j'],np.log10(v['slice']),c,r'$\zeta='+('1/32' if z==.03125 else str(z))+'$',st)
a.set_xticks([1,15,30,45,60])
finish(a,'A   Shrinking one time difference',r'$j$   with $r=2^{-j}$',r'$\log_{10} \int_{-r}^{r}K_{\zeta}(T)\,dT$','lower left')
d=csv('ward/gap.csv')
for k,c,name,st in [(1,blue,r'$\log |p| = a_i$','-'),(2,teal,r'$\log |p| = 2a_i$','--')]:
    v=d[d['multiplier']==k]
    line(b,v['index'],v['exponent'],c,name,st,'o')
b.set_ylim(-.045,1.04)
b.set_xticks(range(1,9))
finish(b,'B   Continuous, widely spaced bands',r'Band number $i$',r'$-\log C(p)/\log |p|$','upper right')
save(f,'ward')



f,(a,b)=pair()
d=csv('mark/density.csv')
for z,c,st in [(.5,coral,'-'),(1.,'#976420','--'),(1.25,blue,':'),(1.5,teal,'-')]:
    v=d[d['b']==z]
    line(a,v['j'],np.log10(v['cap_Z1']),c,r'$b='+str(z)+'$',st)
origin(a)
a.set_xticks([2,10,20,30,40])
finish(a,r'A   Logarithmic spectral tails  ($\alpha=1$)',r'$j=\log_2\log |p|$',r'$\log_{10}( C(p)\log |p|\,\log\log |p|)$','upper left')
v=csv('mark/rare.csv')
v=v[v['alpha']==1.]
for z,c,l,st in [('local_variance',coral,r'$\mathbb{E}\,P_N Z^2$','-'),('triple','#222956',r'$\mathbb{E}\,P_N ZY$','-'),
                 ('remote_variance',blue,r'$\mathbb{E}\,P_N Y^2$','--'),('variance',teal,r'$\mathbb{E}\,P_N$',':')]:
    line(b,v['j'],np.log10(v[z]),c,l,st)
origin(b)
b.set_xticks([2,10,20,30,40])
finish(b,'B   Rare-event control (no RP assumed)',r'$j=\log_2\log N$',r'$\log_{10}$ moment','lower left')
save(f,'mark')


f,(a,b)=pair()
T=csv('degree/critical.csv')
slope=csv('degree/fit.csv')
for k,c,l,marker in [(0,blue,'Padé','o'),(1,teal,'Optimized','s')]:
    h=T[(T['kind']==k)&(T['distance']>=40)]
    par=slope[k]
    xx=np.geomspace(40,4608,230)
    yy=par['u']*xx+par['c']*np.log(xx)+par['c0']
    line(a,xx,yy/xx,c,l)
    a.plot(h['distance'],h['interpolated']/h['distance'],ls='none',ms=4,
           marker=marker,mfc='white',mec=c,mew=1.35,zorder=8)
    a.axhline(par['u'],color=c,lw=1.0,linestyle=':')
    b.plot(xx,yy-par['u']*xx,color=c,lw=1.6,label=l+' prediction')
    b.plot(h['distance'],h['intercept'],ls='none',ms=4,marker=marker,
           mfc='white',mec=c,mew=1.35,zorder=8)
for ax in [a,b]:
    ax.set_xscale('log')
    ax.set_xticks([40,100,400,1000,4608],['40','100','400','1000','4608'])
a.set_ylim(.142,.288)
finish(a,'A   Degree at a negative determinant',r'Reflected distance  $R=2L$',r'$N_{\rm cross}/R$','upper right')
finish(b,'B   Logarithmic correction',r'Reflected distance  $R=2L$',r'$N_{\rm cross}-uR$','upper left')
save(f,'degree')

print('Validated plot inputs. Saved',sorted(x.name for x in dst.glob("*.png")))

