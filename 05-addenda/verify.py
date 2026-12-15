"""Read the published tables, with optional argument pointing to a fresh run."""
from pathlib import Path
from math import pi, sqrt, isclose
import csv
import sys
import mpmath as mp
import numpy as np
from scipy.special import roots_legendre, roots_chebyu, iv, kv
from scipy.integrate import cumulative_simpson

if not __debug__:
    raise SystemExit("Use Python without -O")
BASE = Path(__file__).resolve().parent
DATA = Path(sys.argv[1]) if len(sys.argv)>1 else BASE/"data"
mp.mp.dps = 85


def load(name):
    with (DATA/(name+".csv")).open(encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def reconstruct(row,n):
    return mp.matrix([[mp.mpf(row[f"g{min(i,j)}{max(i,j)}"]) for j in range(n)] for i in range(n)])


def smallest(matrix,indices,scales):
    block = mp.matrix([[matrix[i,j]/(scales[i]*scales[j]) for j in indices] for i in indices])
    return float(mp.eigsy(block,eigvals_only=True)[0])


def polar(length,normal,model):
    """Independent 4D polar integral inside the X ball. No radial spline."""
    x,w = roots_legendre(144)
    r = .35*(x+1)
    f = np.exp(1-1/(1-(r/.7)**2))
    df = -2*r*f/(.7**2*(1-(r/.7)**2)**2)
    z,h = roots_chebyu(100)
    mass = 1 if model=="time4" else 2
    form = (4*pi**2/mass)*np.sum(.35*w*r**2*f*iv(1,mass*r))
    axial = r[:,None]*z
    tangent2 = r[:,None]**2*(1-z*z)
    far = axial-2*length
    radius = np.sqrt(far**2+tangent2)
    derivative = -form*mass**2*kv(2,mass*radius)/(4*pi*pi*radius**2)
    measure = 4*pi*(.35*w*r**3)[:,None]*h
    if model=="mixed_trace":
        temporal = {"e0":1.,"d01":1/3,"d12":-1/3,"d23":-1/3}[normal]
        integrand = f[:,None]**2*temporal*(far**2-tangent2/3)
    else:
        # Angular average of two gradients at each center.
        def projection(cos2):
            cross = axial**2+far**2+4*axial*far
            return (cos2**2*axial**2*far**2 + cos2*(1-cos2)*cross*tangent2/3
                    + (1-cos2)**2*tangent2**2/5)
        if model=="time4":
            factor = projection({"e0":1.,"d01":.5,"d12":0.,"d23":0.}[normal])
        elif normal=="e0":
            factor = projection(1.)+3*projection(0.)
        else:
            factor = 2*projection(.5)+2*projection(0.)
        integrand = (df/r)[:,None]**2*factor
    return .02*np.sum(measure*derivative**2*integrand)


def check_vertices():
    rows = load("gram_vertices")
    index = {(r["model"],r["spectrum"],int(r["L"]),r["normal"]):r for r in rows}
    assert len(rows)==len(index)==116
    sectors = dict(Q11=[0,1],Q12_pair=[0,1,2,3],Q13_pair=[0,1,4],
                   Q22=[2,3],Q33=[4],degree2=list(range(4)),degree3=list(range(5)))
    polar_errors = []
    for (model,spectrum,length,normal),row in index.items():
        matrix = reconstruct(row,5)
        ref = mp.mpf(row["reference"])
        factors = [mp.sqrt(x) for x in (ref,ref,2*ref**2,2*ref**2,6*ref**3)]
        for name,ids in sectors.items():
            value = smallest(matrix,ids,factors)
            assert isclose(value,float(row[name]),rel_tol=1e-10,abs_tol=1e-14),(name,value,row[name])
        first = next((d for d,k in enumerate(["Q11","degree2","degree3"],1)
                      if float(row[k]) < -float(row[k+"_tol"])),0)
        assert first==int(row["first_degree"]) and first!=1
        if model=="E1":
            assert min(float(row[k]) for k in sectors)>0 and first==0
        if model.startswith("mixed"):
            assert all(matrix[i,j]==0 for i in (0,1) for j in (2,3))
            assert mp.almosteq(matrix[2,2],2*matrix[0,0]**2,rel_eps=mp.mpf("1e-14"))
            if model=="mixed_law":
                formal=index["mixed_B4",spectrum,length,normal]
                assert row["g23"]==formal["g23"] and row["g14"]==formal["g14"]
                assert float(row["g33"])>float(formal["g33"])
            if spectrum=="free":
                assert matrix[0,0]==0 and matrix[0,4]!=0 and matrix[2,3]!=0
            if length==5:
                assert first==(3 if spectrum=="low_KL" else 2)
        if model in ("mixed_B4","mixed_trace","time4") and spectrum=="free":
            expected = polar(length,normal,model)
            polar_errors.append(abs(float(row["g23"])/expected-1))
    assert max(polar_errors)<2e-7,polar_errors
    print("PASS 116 Gram matrices, 85-digit spectrum check and",len(polar_errors),
          "independent polar integrals, max relative difference",max(polar_errors))
    benchmark=load("benchmark_vertices")
    assert len(benchmark)==5 and {r["model"] for r in benchmark}=={"time4","time2","cubic","E1","N4_KL"}
    for r in benchmark:
        group=[item for item in rows if item["model"]==r["model"]]
        assert len(group)==4 and all(int(item["L"])==5 for item in group)
        if r["model"]=="E1":
            assert r["first_degree"]=="none" and r["detected_normals"]=="0"
        else:
            assert r["first_degree"]=="2" and r["first_normal"]=="e0"
            assert all(g["first_degree"]=="2" for g in group)
            block = "Q12_pair" if r["model"]=="cubic" else "Q22"
            assert r["first_block"]==block and r["min_at_first"]==group[0][block]
            assert float(r["min_at_first"]) < -float(r["threshold"])
    reference = BASE.parent/"04-interacting-higher-point/02-6C-N4/results/distance/competition.csv"
    matched = set()
    with reference.open() as f:
        for r in csv.DictReader(f):
            if (r["full"],r["law"],r["both"],float(r["L"]))!=("1","1","1",5.):
                continue
            matched.add(int(r["normal"]))
            new=index["N4_KL","low_KL",5,("e0","d01")[int(r["normal"])]]
            for a,b in [("g00","Q11"),("g04","Q13"),("g44","Q33")]:
                assert abs(float(new[a])/float(r[b])-1)<2e-7
    assert matched=={0,1}
    e1=index["E1","mixture",5,"e0"]
    components=load("E1_components")
    assert [float(r["b"]) for r in components]==[-.25,0,.25]
    for r in components:
        x=float(r["b"])
        assert isclose(float(r["reflected_X"]),float(e1["g00"])*x/41,rel_tol=1e-10)
        assert isclose(float(r["scaled_X"]),9*x*float(r["G4"])/float(r["G1"]),rel_tol=1e-11)
    print("PASS five benchmarks, N4 reference data and E1 mixture control")


def limits():
    # Parseval in position space. F is the CDF of the edge mollifier.
    x=np.linspace(-1,1,32769)
    denom=np.maximum(1-x*x,1e-12)
    eta=np.exp(1-1/denom)
    eta/=np.trapezoid(eta,x)
    F=cumulative_simpson(eta,x=x,initial=0)
    first=-2*x/denom**2
    second=-2/denom**2-8*x*x/denom**3
    d2=6*F*eta**2+3*F**2*eta*first
    d3=6*eta**3+18*F*eta**2*first+3*F**2*eta*(first**2+second)
    r=3*x[x>=0]
    den=np.maximum(1-(r/3)**2,1e-12)
    spatial=np.exp(1-1/den)
    measure=4*pi*r*r
    spatial/=np.sqrt(np.trapezoid(measure*spatial**2,r))
    grad=-2*r*spatial**3/(3*den**2)
    a=np.trapezoid(measure*spatial**6,r)
    b=np.trapezoid(measure*grad**2,r)
    return (360*180**2*1.5*a*np.trapezoid(d3**2,x),
            360*180**2*(16.5*b-3*a)*np.trapezoid(d2**2,x))


def check_boundary():
    spectrum=load("log_spectrum")
    assert len(spectrum)==9 and max(abs(float(r["KL"])/float(r["log_kernel"])-1) for r in spectrum)<1e-12
    data=load("boundary")
    joint=load("boundary_gram6")
    assert len(data)==len(joint)==24
    rows={}
    for r,g in zip(data,joint):
        model=r["model"]
        j=int(r["level"])
        assert model==g["model"] and j==int(g["level"])
        rows[model,j]=r
        a,b,c=[float(r[k]) for k in ("Q11","Q13","Q33")]
        assert a>0 and c>0 and abs(1-abs(b)/sqrt(a*c)-float(r["unit_min"]))<1e-12
        assert float(r["relative_change"])<3e-4
        assert isclose(float(r["Q22"]),2*a*a)
        assert isclose(float(r["ratio"]),b*b/(a*c))
        if model=="drop6":
            assert isclose(c,6*a**3)
            assert isclose(float(r["critical_kappa"]),180*sqrt(a*c)/abs(b))
        assert isclose(float(r["sign_tol"]),max(1e-10,10*abs(
                float(r["unit_min"])-float(r["unit_min_coarse"]))))
        assert abs(float(r["scaled6"])/float(r["moment6"])*2**(3*j)-1)<1e-12
        if model=="Gaussian":
            assert abs(float(r["moment6"])/float(r["variance"])**3-15)<1e-10
        expected = -1 if model=="drop6" and j>=4 else 1
        assert expected*float(r["unit_min"])>float(r["sign_tol"])
        matrix=reconstruct(g,6)
        scales=[mp.sqrt(matrix[i,i]) for i in range(6)]
        ev=smallest(matrix,range(6),scales)
        assert abs(ev-float(g["unit_min"]))<1e-10
        assert (-1 if model=="drop6" else 1)*ev>float(g["tol"])
        assert all(abs(float(matrix[i,k])-v)<1e-12*max(1,abs(v))
                   for i,k,v in [(0,0,a),(0,3,b),(3,3,c)])
    for j in range(3,9):
        assert rows["source",j]["Q33"]==rows["local_shift",j]["Q33"]
    leading,shift=limits()
    errors=[abs(float(rows["source",8]["scaled6"])*2**(-16)/leading-1),
            abs(float(rows["local_shift",8]["scaled6"])/shift-1)]
    print("Physical-space asymptotic coefficients",leading,shift,"relative errors at 1/256",errors)
    assert max(errors)<1e-4
    print("PASS logarithmic spectrum, 24 boundary moments and 24 six-state Gram matrices")


if __name__=="__main__":
    check_vertices()
    check_boundary()
