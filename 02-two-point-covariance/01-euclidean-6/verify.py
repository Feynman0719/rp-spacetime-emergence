"""Read-only numerical validation of a completed stage-6 directory. Standard library."""
from pathlib import Path
from math import log10,pi,exp,sqrt,sin,isfinite
from hashlib import sha256
import sys,csv,json
if not __debug__: raise SystemExit("Use normal Python without -O.")
if len(sys.argv)>2:raise SystemExit("python3 verify.py [RESULTS_DIRECTORY]")
root=Path(__file__).resolve().parent
p=Path(sys.argv[1]) if len(sys.argv)==2 else root/"results"
sha=sha256((root/"experiment.py").read_bytes()).hexdigest()
log=(p/"run.log").read_text()
assert sha in log
print("script hash",sha)
info=json.loads((p/"summary.json").read_text())
assert info["seed"]==6204614 and all(info["checks"].values()) and len(info["checks"])==30
assert all("PASS "+name in log for name in info["checks"])
counts={"A_angles":105,"A_causal":144,"A_packet":3,"A_weak":12,"A_witness":5,
"B_angles":26,"B_growth":10,"B_integral":24,"C_continuum":20,"C_normals":6,
"C_pencils":240,"C_radial":60,"C_slow":15,"C_strips":108,"C_tail":6,
"D_charts":200,"D_involutions":160,"D_proca":100}
def read(label):
    with (p/(label+".csv")).open() as stream:rows=list(csv.DictReader(stream))
    assert len(rows)==counts[label]
    for row in rows:
        for k,v in row.items():
            if k not in ("poles","set"):row[k]=float(v); assert isfinite(row[k])
    return rows
r={k:read(k) for k in counts}
print("tables",len(counts),"rows",sum(counts.values()),"all finite, 30 checks logged")
assert max(a["direct_residual"] for a in r["A_angles"])<3e-12
assert abs(sum(a["weight"]**2 for a in r["A_witness"])-1)<1e-12
packet=[a["paired_average"] for a in r["A_packet"]]
assert max(packet)<-3.e-5 and max(packet)-min(packet)<1.e-12
weak=r["A_weak"][-1]
assert abs(weak["defect_scaled"]-4/(4.5**3*8.5))<1e-13 and weak["direct_mp"]>0
fd=[max(a["abs_scaled_error"] for a in r["A_causal"] if a["dx"]==dx) for dx in (.01,.005,.0025)]
assert fd[0]>6*fd[1]>36*fd[2]
print("A averaged negative witness",packet[-1],"radial residuals",fd)
assert {a["poles"] for a in r["B_angles"]}=={"real","double","complex"}
for a in r["B_angles"]:
    assert a["adaptive_det"]<0 and a["direct_scaled_diff"]<0
    assert abs(log10(-a["adaptive_det"])-a["log10_abs_det"])<2.e-12
    assert abs(a["alpha"]-sin(a["deg"]*pi/180)**2)<1.e-14
b=next(a for a in r["B_angles"] if a["deg"]==1)
assert b["fixed_log10_abs_det"]< -850 and -4.12e-6<b["adaptive_det"]< -4.10e-6
print("B 1 degree",b["adaptive_det"],b["fixed_log10_abs_det"])
assert all(a["ghost_gram_min_relative"]<0 and a["positive_gram_min_relative"]>-1e-12 for a in r["C_radial"])
assert all(a["rel_min_gram"]>-1e-12 and a["inverse_residual"]<1e-11 for a in r["C_pencils"])
for a in r["C_tail"]:
    val=exp(-a["radius"])*sin(1)/(4*pi*a["radius"])
    assert abs(val-a["inverse3d"])<1e-13
glue=max(a["chart_difference"] for a in r["C_strips"])
assert glue<1e-7
print("C max chart error",glue)
assert all(a["rank_common"]==1 and a["rank_mixed"]==2 for a in r["D_charts"])
assert all(a["negative_test"]<0 for a in r["D_involutions"])
for a in r["D_proca"]:
    assert a["eig_residual"]<1.e-12
    assert abs(a["normal_raw"]+(a["k_norm"]/a["mass"])**2)<1e-12
v=-exp(-.4/sqrt(2.5))/(2*sqrt(2.5))
assert abs(v-info["metrics"]["D_exchange_at_t0.2"])<1e-14
print("D swap",v)
print("PASS saved data checks")
