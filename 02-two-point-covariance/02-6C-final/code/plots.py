"""Build the four report figures from CSVs and indicated closed formulas."""
from pathlib import Path
import csv,sys,os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import roots_legendre
from matplotlib.ticker import LogFormatterMathtext
root=Path(sys.argv[1])
data=root/'results'; dest=root/'figures';dest.mkdir(exist_ok=True)
navy='#193959'; teal='#00796e'; red='#b44626'; pale='#c0d5dd'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.6,'axes.titlesize':12.7,
          'axes.titleweight':'bold','axes.titlepad':10,'axes.edgecolor':'#98b4c5',
          'axes.labelcolor':navy,'axes.labelsize':11,'xtick.color':navy,'ytick.color':navy,
          'text.color':navy,'axes.spines.top':False,'axes.spines.right':False,
          'axes.titlecolor':navy,'mathtext.fontset':'dejavusans','legend.frameon':False,
          'legend.fontsize':9.6,'legend.handlelength':2., 'legend.borderpad':.15})
def get(name):
    with (data/name).open() as f:return list(csv.DictReader(f))
def values(rows,key):return np.array([float(x[key]) for x in rows])
def begin():
    fig,(a,b)=plt.subplots(1,2,figsize=(10,3.67))
    fig.subplots_adjust(left=.087,right=.985,bottom=.175,top=.853,wspace=.31)
    for ax in (a,b):
        ax.grid(axis='y',lw=.6,color='#d5e3e7',zorder=-4)
        ax.set_axisbelow(True);ax.tick_params(which='both',length=3)
    return fig,a,b
def end(fig,name):
    fig.savefig(dest/(name+'.png'),dpi=230,facecolor='white',metadata={'Software':'6C-MFV'})
    plt.close(fig)
def ir():
    fig,a,b=begin()
    a.set_title(r'Infrared test  ·  $\alpha=3/2$',loc='left')
    for kind,co,tag,m in [('fixed_kt',navy,r'Fixed $|k| t_i$','s'),('fixed_t',red,r'Fixed $t_i$','o')]:
        rows=[r for r in get('M/IR.csv') if r['alpha']=='1.5' and r['mode']==kind]
        a.loglog(values(rows,'k'),-values(rows,'det_norm90'),label=tag,color=co,lw=1.7,marker=m,
                 ms=5,mew=1.4,mfc='white')
    a.set_xlabel(r'Tangent momentum $|k|$');a.set_ylim(1.e-21,8)
    a.set_yticks([1e-20,1e-15,1e-10,1e-5,1]);a.set_xticks([1.e-10,1.e-7,1.e-4,.1,1])
    a.set_ylabel(r'$-\det(H)/(H_{11}\,H_{22})$');a.legend(loc='lower right')
    b.set_title(r'3D propagation  ·  $t=1$',loc='left')
    b.axvspan(1.32,1.78,color='#ddebec');b.axvline(1.32,lw=1,color=teal,ls=':')
    b.text(1.55,.26,'outside\nprobe reach',ha='center',fontsize=9.2,color=teal)
    b.axhline(0,c=navy,lw=.8)
    d=np.linspace(.37,1.78,480)
    z,w=roots_legendre(32)
    k=(np.arange(0.,480,2.)[:,None]+1+z).ravel()
    filt=np.sinc(k*.32/12/np.pi)**12*k**2/(2*np.pi**2)
    shell=np.sinc(d[:,None]*k[None,:]/np.pi)
    for m,co in [(0.,teal),(2.3,red)]:
        E=np.hypot(m,k)
        y=np.einsum('ij,j->i',shell,filt*np.sin(E)/E*np.tile(w,240))
        rows=[r for r in get('M/KG.csv') if float(r['m'])==m and int(r['cutoff'])==960]
        b.plot(d,y,lw=1.8,color=co,label=fr'$m={m:g}$')
        b.plot(values(rows,'radius'),values(rows,'position'),ls='none',marker='o',ms=4,mfc='white',mew=1.1,color=co)
    b.set_ylim(-.31,.65);b.set_xlim(.37,1.78);b.set_ylabel('Smeared kernel')
    b.set_xlabel('Distance from source');b.legend(loc='upper left')
    end(fig,'mass')
def spin():
    fig,a,b=begin()
    a.set_title('Tilted reflection  ·  fixed tangent',loc='left')
    for name,co,m,tag in [('helicity',red,'o','Helicity split'),('twoSpeeds',navy,'s','Two species')]:
        rows=[x for x in get('F/tilt.csv') if x['case']==name]
        a.plot(values(rows,'angle_deg'),abs(values(rows,'imag')),lw=1.6,color=co,label=tag,
               marker=m,ms=4,mew=1.1,mfc='white')
    a.set_xlabel('Normal tilt (degrees)');a.set_xticks(range(0,91,15))
    a.set_ylim(-.012,.29);a.set_ylabel(r'$|\mathrm{Im}\ Q|$');a.legend(ncol=2,loc='upper center')
    b.set_title('Recovered Clifford relations',loc='left')
    rows=get('F/nonlocal_axes.csv')
    b.loglog(values(rows,'radius'),values(rows,'cliff'),color=teal,marker='o',lw=1.7,ms=5,mew=1.2,mfc='white')
    b.set_xlabel(r'Euclidean radius $|p|$');b.set_ylabel('Maximum residual')
    b.set_ylim(3e-15,2.e-10);b.set_yticks([1e-14,1e-13,1e-12,1e-11,1e-10])
    b.text(.98,.93,r'Float64  ·  3 masses',transform=b.transAxes,fontsize=9.5,ha='right',va='top')
    end(fig,'fermion')
def vectors():
    fig,a,b=begin()
    a.set_title(r'Proca field strength  ·  $|k|=1$',loc='left')
    rows=get('V/limit.csv')[:-1]
    x=values(rows,'m'); y=values(rows,'computed_3rd')
    a.loglog(x,x*x,color=teal,label=r'Exact $m^2$',lw=2)
    a.loglog(x[y>0],y[y>0],ls='none',marker='o',color=navy,mew=1.2,mfc='white',ms=4.7,label='Float64, positive')
    a.loglog(x,(2+x*x)*1e-10,lw=1.3,ls='--',color=red,label='Rank tolerance')
    a.set_xlabel(r'Mass $m$');a.set_ylabel('Third eigenvalue')
    a.set_xticks([1.e-8,1.e-6,1.e-4,1.e-2,1.]);a.set_yticks([1.e-16,1.e-12,1.e-8,1.e-4,1.])
    a.set_ylim(2e-17,6);a.legend(loc='upper left')
    b.set_title(r'Closed two-form  ·  $45^\circ$ tilt',loc='left')
    u=np.linspace(4.,10.4,400);w=np.sqrt(.75)
    y=1e3*(np.exp(-w*u)*np.cos(u/2)/(2*w)+2*np.exp(-u)/3)
    b.axhline(0,color=navy,lw=.9);b.fill_between(u,y,0,where=y<0,color='#f4dcd5')
    b.plot(u,y,color=red,lw=1.9)
    r=next(x for x in get('V/aniso_Gram.csv') if float(x['m'])==0 and float(x['x'])==1 and float(x['multiple'])==1)
    x,z=float(r['u']),float(r['integral'])*1e3
    b.scatter([x],[z],color=red,s=29,zorder=3);b.annotate(r'$u=2\pi$',xy=(x,z),xytext=(7.25,-1.7),
                arrowprops={'arrowstyle':'-','color':navy,'lw':.8},fontsize=10)
    b.set_ylim(-2.35,5.3);b.set_xlim(4,10.4);b.set_ylabel(r'$10^3\,K_b(u)$');b.set_xlabel(r'Time sum $u$')
    b.text(.98,.88,r'$m=0,\ x=1$',ha='right',transform=b.transAxes,fontsize=10)
    end(fig,'vector')
ir();spin();vectors()

def spacetime():
    from scipy.interpolate import BSpline
    fig,a,b=begin()
    a.set_title(r'Weyl CAR at $t=1$  ·  same vacuum',loc='left')
    table=get('space/causal_components.csv');ref=get('space/speed_control.csv')
    d=np.linspace(.52,2.1,760)
    p=12;h=.32/p
    B=BSpline.basis_element(np.arange(p+1),extrapolate=False)
    for c,co,data in [(1.,teal,[r for r in table if r['coefficient']=='Weyl_up' and
                                float(r['mass'])==0 and int(r['cutoff'])==1920 and float(r['d'])>.52]),
                     (1.7,red,[r for r in ref if r['component']=='Weyl_up' and float(r['speed'])==1.7])]:
        val=np.nan_to_num(B((c-d+.32)/(2*h)))/(8*np.pi*h*d*d)
        a.plot(d,val,lw=1.8,c=co,label=fr'$c={c:g}$')
        a.plot(values(data,'d'),-values(data,'momentum'),ls='none',marker='o',ms=4.4,mfc='white',mew=1.3,c=co)
    a.axvline(1.32,lw=1,color=navy,ls=':')
    a.set_xlim(.52,2.1);a.set_ylim(-.035,.685);a.set_xlabel('Distance from source')
    a.set_ylabel(r'$-(G_{\tau}+G_d)$ at $\tau=c$');a.legend(loc='upper right')
    b.set_title('Support and cutoff check',loc='left')
    cuts=[240,480,960,1920]
    for label,co,k,m in [('Two formulas',navy,0,'o'),('Exterior signal',red,1.32,'s')]:
        y=[max(float(r['abs_difference']) for r in table if float(r['d'])>k and int(r['cutoff'])==c) for c in cuts]
        b.semilogy(np.arange(4),y,c=co,marker=m,mew=1.6,mfc='white',ms=5,lw=1.8,label=label)
    b.set_xticks(range(4),cuts);b.set_ylim(3e-15,1e-5);b.set_xlabel('Radial momentum cutoff')
    b.set_ylabel('Maximum absolute value');b.legend(loc='upper right')
    end(fig,'propagation')
spacetime()
