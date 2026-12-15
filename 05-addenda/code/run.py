"""Recompute to a new directory, preserving the published CSVs."""
import argparse
import csv
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from importlib.metadata import version

sys.dont_write_bytecode = True
import vertices as v
import boundary as b
import numpy as np


def save(out,name,rows):
    with (out/(name+".csv")).open("w",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows):
    for model in ("time4","time2","cubic","E1","N4_KL"):
        group = [r for r in rows if r["model"]==model]
        rank = min((r["first_degree"] for r in group if r["first_degree"]),default=0)
        first = next(r for r in group if r["first_degree"]==rank)
        candidates = {0:(),1:("Q11",),2:("Q22","Q12_pair"),
                      3:("Q33","Q13_pair","degree3")}
        block = next((key for key in candidates[rank]
                      if first[key] < -first[key+"_tol"]), "none")
        if rank and block=="none":
            raise ArithmeticError((model,rank))
        ratio = ""
        if model=="N4_KL":
            ratio = first["g04"]**2/(first["g00"]*first["g44"])
        yield dict(model=model,L=5,first_degree=rank or "none",first_block=block,
                   first_normal=first["normal"] if rank else "none",
                   min_at_first=first[block] if rank else "",
                   threshold=first[block+"_tol"] if rank else "",
                   axis_min_degree3=group[0]["degree3"],axis_R_X_Y3=ratio,
                   detected_normals=sum(bool(r["first_degree"]) for r in group))


def plot(out,rows):
    with TemporaryDirectory() as folder:
        os.environ["MPLCONFIGDIR"] = folder
        os.environ["XDG_CACHE_HOME"] = folder
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,axes = plt.subplots(1,2,figsize=(10.5,4.5),layout="constrained")
        labels = ["Gaussian","Drop sixth","Full source","Local shift"]
        for i,model in enumerate(["Gaussian","drop6","source","local_shift"]):
            group = [r for r in rows if r["model"]==model]
            x = [r["level"] for r in group]
            style = dict(color=["#394256","#bd492c","#126c99","#068158"][i],
                         marker=["o","s","^","D"][i],linestyle=["-","--","-","--"][i],
                         markersize=6 if i in [0,2] else 4,markerfacecolor="white",
                         label=labels[i])
            axes[0].semilogy(x,[r["scaled6"] for r in group],**style)
            axes[1].plot(x,[r["unit_min"] for r in group],**style)
        axes[0].set_title("Sixth moment (including formal models)")
        axes[0].set_ylabel(r"$\epsilon^3 S_6(f_\epsilon^{\otimes 6})$")
        axes[1].set_title("Reflection test (degrees 1 and 3)")
        axes[1].set_ylabel("Minimum eigenvalue, unit diagonal")
        axes[1].axhline(0,color="black",lw=.9)
        axes[1].annotate("Full source = local shift",xy=(6,.99),xytext=(4.4,.48),
                         arrowprops={"arrowstyle":"->","color":"#183844"})
        for ax in axes:
            ax.set_xlabel(r"$-\log_2\epsilon$")
            ax.set_xticks(range(3,9))
            ax.grid(alpha=.2)
        axes[0].legend(fontsize=8,frameon=False)
        fig.savefig(out/"boundary.png",dpi=175)
        plt.close(fig)


def run(out):
    out.mkdir(parents=True,exist_ok=False)
    print("Python",sys.version.split()[0],*(f"{p}={version(p)}" for p in
          ["numpy","scipy","mpmath","matplotlib"]),flush=True)
    rows = []
    for length in (1,5):
        low = v.collect(length,20)
        high = v.collect(length,36)
        rows.extend(v.inspect(key,high[key],low[key]) for key in high)
        print("L",length,len(high),"matrices",flush=True)
    save(out,"gram_vertices",rows)
    summaries = list(summarize(rows))
    save(out,"benchmark_vertices",summaries)
    for row in summaries:
        print(row,flush=True)
    # Individual E1 components are separate from the five benchmarks.
    residue = v.reflected(2, "free", 10, 48)[0]
    ref = v.reflected(1, "free", 10, 48)[0]
    save(out,"E1_components",[dict(b=x,L=5,G4=residue,G1=ref,
          reflected_X=9*x*residue,scaled_X=9*x*residue/ref) for x in (-.25,0.,.25)])
    save(out,"log_spectrum",b.log_spectrum())
    coarse,previous_grid = b.scan(40,32,112)
    fine,grid = b.scan(64,48,176)
    for row,previous in zip(fine,coarse,strict=True):
        for field in ("scaled6","Q11","Q13","Q33","unit_min"):
            row[field+"_coarse"] = previous[field]
        row["relative_change"] = abs(row["scaled6"]/previous["scaled6"]-1)
        row["sign_tol"] = max(1e-10,10*abs(row["unit_min"]-previous["unit_min"]))
    save(out,"boundary",fine)
    for row,low in zip(grid,previous_grid,strict=True):
        row["min_coarse"] = low["unit_min"]
        row["tol"] = max(1e-10,10*abs(row["unit_min"]-low["unit_min"]))
    save(out,"boundary_gram6",grid)
    print("max scaled moment refinement",max(r["relative_change"] for r in fine))
    plot(out,fine)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new_directory",type=Path)
    run(parser.parse_args().new_directory)
