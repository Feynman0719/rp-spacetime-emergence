"""Render presentation figures from the saved CSVs. Optional Korean UnDotum via TeX Live."""
from pathlib import Path
import os,sys,csv,shutil,subprocess,tempfile
import numpy as np
cache=tempfile.TemporaryDirectory()
os.environ.setdefault("MPLCONFIGDIR",cache.name)
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager as fm
import matplotlib.pyplot as plt
data=Path(sys.argv[1])
out=Path(sys.argv[2])
out.mkdir(parents=True,exist_ok=False)
def read(name):
    with (data/(name+".csv")).open() as f:return list(csv.DictReader(f))
def found(f):
    return subprocess.run(["kpsewhich",f],capture_output=True,text=True).stdout.strip() if shutil.which("kpsewhich") else ""
fonts=[found(f) for f in ["UnDotum.ttf","UnDotumBold.ttf"]]
ko=all(fonts)
if ko:
    for p in fonts:fm.fontManager.addfont(p)
    family=fm.FontProperties(fname=fonts[0]).get_name()
else:family="DejaVu Sans"
def L(k,e):return k if ko else e
ink="#19334A"; teal="#007469"; orange="#BC4A24"; muted="#52697B"; light="#D9E3EB"
plt.rcParams.update({"font.family":family,"text.color":ink,"axes.labelcolor":ink,
    "xtick.color":muted,"ytick.color":muted,"axes.edgecolor":light,"axes.spines.top":False,
    "axes.spines.right":False,"font.size":11,"legend.fontsize":10,"axes.unicode_minus":False,
    "axes.titlesize":12,"axes.titleweight":"bold","mathtext.fontset":"dejavusans",
    "legend.frameon":False,"axes.titlepad":10})
def save(fig,name):
    fig.savefig(out/(name+".png"),dpi=225,facecolor="white",bbox_inches="tight",pad_inches=.06)
    plt.close(fig)
def base(a):
    for label in a.get_xticklabels()+a.get_yticklabels():label.set_fontfamily("DejaVu Sans")
    a.set_axisbelow(True)
    a.grid(axis="y",color=light,alpha=.72,lw=.6)
    a.tick_params(length=3)
fig,a=plt.subplots(1,4,figsize=(9.7,2.45))
th=np.linspace(0,2*np.pi,360)
for j,ax in enumerate(a):
    ax.axis("off")
    ax.set(xlim=(-1.16,1.16),ylim=(-1.51,1.44),aspect="equal")
    for x,y in [(1.11,0),(0,1.11)]:ax.plot([-x,x],[-y,y],color=light,lw=1.1)
    ax.plot(np.sin(th),np.cos(th),color=teal if j==0 else "#c0cdd6",lw=3 if j==0 else 1.1)
    if j in (1,2):
        for angle in ([0,90,180,270] if j==1 else [0,180]):
            ax.scatter(np.sin(np.deg2rad(angle)),np.cos(np.deg2rad(angle)),s=63,c=teal,edgecolors="white",lw=.6,zorder=4)
    if j==3:ax.text(0,0,r"$\varnothing$",ha="center",va="center",color=orange,fontsize=21)
    texts=[L("표준 자유장","Ordinary free field"),L("6A   혼합계","6A   Mixed fields"),
           L("6B   공간 4차","6B   Spatial quartic"),L("음의 잔여항","Negative residue")]
    ax.text(0,1.33,texts[j],fontsize=12,weight="bold",ha="center",va="center")
    ax.text(0,-1.34,[L("모든 방향","All directions"),L("시간축과 공간축","Time and space"),
        L("시간축만","Time only"),L("없음","None")][j],color=muted,ha="center",va="center")
fig.subplots_adjust(wspace=.12,left=.01,right=.99,top=.99,bottom=.01)
save(fig,"directions")
fig,a=plt.subplots(1,2,figsize=(9.8,3.25),layout="constrained")
theta=np.linspace(0,90,361)
d=2*np.sin(np.deg2rad(theta*2))
for e,c in ((1.5,teal),(.75,orange),(.25,muted)):
    v=2*d*e**2/((4.5*(6.5+d)-e**2)*(4.5*(6.5-d)-e**2))
    a[0].plot(theta,1000*v,color=c,lw=2.2,label=fr"$\epsilon={e}$")
a[0].legend(loc="upper left",fontsize=9,handlelength=1.2,handletextpad=.4)
a[0].set(xlim=(0,90),xticks=np.arange(0,91,15),ylim=(-.45,20),
    xlabel=L("반사각","Angle")+r" $\theta$ (°)",ylabel=r"$10^3\,|\Delta C_{11}|$",
    title=L("느린 장의 반사 불변성 위반","Reflection defect of the slow field"))
a[1].set(title=L("느린 장으로 되돌아온 신호","Return to the slow field"),yscale="log",
         xlabel=L("시간 1에서의 반지름","Radius at time 1"),ylabel=r"$|\phi_1|$")
sub=[r for r in read("A_causal") if r["dx"]=="0.0025" and r["epsilon"]=="1.5" and float(r["radius"])<2]
ds=[float(r["radius"]) for r in sub]
a[1].plot(ds,[abs(float(r["actual_exterior_response"])) for r in sub],"-",lw=2.4,label=L("푸리에 적분","Fourier"),color=teal)
a[1].plot(ds,[2.25*abs(float(r["scaled_radial"])) for r in sub],"o",mfc="white",mew=1.6,color=orange,
          label=L("방사형 차분","Radial PDE"))
for xx in (1.3,.3+np.sqrt(3)):a[1].axvline(xx,linestyle="--",color=muted,lw=1)
a[1].set_xlim(1.25,2.08)
a[1].set_xticks([1.3,1.5,1.7,1.9,2.03])
a[1].legend(loc="lower left",bbox_to_anchor=(.078,.0))
for ax in a:base(ax)
save(fig,"mixing")
fig,a=plt.subplots(1,2,figsize=(9.8,3.3),layout="constrained")
rows=[x for x in read("B_angles") if float(x["deg"])>=.1]
d=np.array([float(r["deg"]) for r in rows])
for field,c,l in (("fixed_log10_abs_det",orange,L("고정 시간","Fixed times")),("log10_abs_det",teal,L("각도에 맞춘 시간","Scaled times"))):
    a[0].plot(d,[-float(r[field]) for r in rows],"-o",ms=4,lw=2,color=c,label=l)
a[0].set(xscale="log",yscale="log",xlabel=L("반사각","Angle")+r" $\theta$ (°)",
         ylabel=r"$-\log_{10}|\det K|$",title=L("음의 행렬식을 놓치는 이유","Loss of the negative determinant"))
a[0].set_xticks([.1,1,10,90],labels=["0.1","1","10","90"])
a[0].legend(loc="upper right")
a[1].axhline(0,color=muted,lw=1)
a[1].axvline(45,color=orange,ls="--",lw=1.4)
a[1].plot(d,[1e3*float(r["det_over_alpha"]) for r in rows],"-o",lw=2,ms=4,color=teal)
a[1].set(xlim=(-1,91),ylim=(-15,1),xticks=range(0,91,15),xlabel=L("반사각","Angle")+r" $\theta$ (°)",
         ylabel=r"$10^3\,\det K/\alpha$",title=L("극점 유형이 달라도 부호는 음수","The sign survives the pole transition"))
a[1].text(42,-1.55,L("중근","Double pole"),ha="right",color=orange)
for ax in a:base(ax)
save(fig,"quartic")
fig,ax=plt.subplots(figsize=(9.2,1.18))
for y0,c,j in ((1,teal,0.),(0,orange,30.)):
    ax.plot([-51,171],[y0,y0],color=c,lw=3)
    dots=np.arange(-2,4)*90+j
    for xx in dots[(dots>=-51)&(dots<=171)]:
        ax.axvline(xx,color=c,alpha=.24,ls="--",lw=.9)
        ax.scatter([xx],[y0],s=54,facecolors="white",edgecolors=c,lw=1.7,zorder=5)
ax.set(xlim=(-52,172),ylim=(-.55,1.55),yticks=[0,1],yticklabels=[r"$m$",r"$n$"])
ax.set_xticks([0,30,90,120],["0°","30°","90°","120°"])
ax.tick_params(length=0,pad=2)
ax.spines["left"].set_visible(False)
ax.spines["bottom"].set_visible(False)
ax.text(170,-.76,r"$\mathrm{Re}\ z$",ha="right",va="center",color=muted)
save(fig,"strips")

cache.cleanup()
