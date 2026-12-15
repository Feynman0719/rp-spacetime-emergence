"""Mixed and single-species tests in a common five-state Appell compression."""
import sys
from pathlib import Path
from math import comb, pi
from functools import lru_cache
from itertools import combinations

N4 = Path(__file__).resolve().parents[2] / "04-interacting-higher-point/02-6C-N4/code"
sys.path.insert(0, str(N4))
import radial as rd
import numpy as np
import mpmath as mp
from scipy.special import roots_legendre, kv, jv

mp.mp.dps = 70
KAPPA = 0.02
NORMALS = ("e0", "d01", "d12", "d23")
# Entries are (species, D-filter flag). Y has flag 0.
X, Y, Z = (1, 1), (1, 0), (2, 0)
SINGLE = ((X,), (Y,), (X,X), (Y,Y), (Y,Y,Y))
MIXED = ((X,), (Y,), (X,X), (Z,Z), (Y,Z,Z))
NAMES = ("Q11", "Q12_pair", "Q13_pair", "Q22", "Q33", "degree2", "degree3")
SECTORS = ([0,1], [0,1,2,3], [0,1,4], [2,3], [4], [0,1,2,3], [0,1,2,3,4])


def masses(mass, spectrum, order):
    if spectrum == "free":
        return np.array([float(mass)]), np.ones(1)
    threshold = 4 if spectrum == "low_KL" else 49
    if spectrum == "two_poles":
        return np.array([mass, 7.]), np.array([1., .4])
    x, w = roots_legendre(order)
    return np.r_[mass, np.sqrt(threshold + .5 + .5*x)], np.r_[1., .2*w]


def reflected(mass, spectrum, distance, order):
    m, weights = masses(mass, spectrum, order)
    r, w = rd.mesh([0, .5, .63, .7], order)
    form = rd.form(r, w, rd.bump(r, .7)[0], m)
    spectral = weights * form**2 * rd.G(m, distance)
    return [np.sum(spectral * (mass**2 - m*m)**power) for power in range(3)]


def gaussian_mixture(distance, order):
    # E1: integrate the random residue exactly through its third moment.
    # Df has Fourier multiplier (p^2+1). Integrate the ordinary variance slopes.
    pole1, pole4 = [reflected(m, "free", distance, order)[0] for m in (1, 2)]
    r, w = rd.mesh([0,.5,.63,.7], max(200,order*9))
    p, weights = rd.mesh(list(range(0, 481 if order<30 else 601, 4)), 16)
    transform = 4*pi*pi/p * np.einsum("ij,j->i",jv(1,np.outer(p,r)),w*r*r*rd.bump(r,.7)[0])
    intensity = weights*p**3*transform**2/(8*pi*pi*(p*p+4))
    var_slope = [sum(intensity),sum(intensity*(p*p+1)**2)]
    pole1, pole4 = mp.mpf(pole1), mp.mpf(pole4)
    var_slope = list(map(mp.mpf, var_slope))
    moments = [mp.mpf(1)]
    product = 1
    for k in range(1,4):
        product *= 1+4**k
        moments.append(mp.mpf(product)*(16**(k+1)-1)/(15*(k+1)))
    mean = moments[1]-1.5
    centered = [sum(comb(k,j)*(-moments[1])**(k-j)*moments[j] for j in range(k+1))
                for k in range(4)]
    # Conditional Gaussian moments in the unconditional Appell basis.
    # Cross contractions use C_b, within-side pairs use C_b - E C_b.
    def element(left, right):
        items = [(0,i) for i in left] + [(1,i) for i in right]
        def wick(indices, power):
            if not indices:
                return centered[power]
            side, (_, i) = indices[0]
            total = mp.mpf(0)
            for pos in range(1,len(indices)):
                other, (_, j) = indices[pos]
                rest = indices[1:pos] + indices[pos+1:]
                if side == other:
                    assert i == j
                    total += var_slope[i]*wick(rest,power+1)
                else:
                    slope = pole4*(-3)**(i+j)
                    total += (mean*slope + pole1*(i+j == 0))*wick(rest,power)
                    total += slope*wick(rest,power+1)
            return total
        return wick(items,0) if len(items)%2 == 0 else mp.mpf(0)
    return np.array([[element(u,v) for v in SINGLE] for u in SINGLE])


class Vertex:
    def __init__(self, field, distance, order):
        self.order = order
        self.distance = distance
        self.free = reflected(1,"free",distance,order)
        t, r, weight = rd.geometry(distance,.7,order,tail=16 if order<30 else 22)
        self.t = np.r_[t,distance-t]
        self.r = np.tile(r,2)
        self.weight = np.tile(weight,2)
        self.functions = {}
        # Pole legs for the local vertex, including G1*Df=f.
        for side, axial in enumerate([self.t,self.t-distance]):
            length = np.hypot(axial,self.r)
            value = field.pot(length,False)
            deriv = field.pot(length)
            for item, idx in ((X,0),(Y,1)):
                self.functions[side,item] = (value[idx],deriv[idx]/length)
        # The second species only enters vertices carrying a Df leg on species 1
        # or via an unfiltered leg. G_4*f is a rescaled unit-mass potential.
        second = rd.Field(b=1.4,nm=4,nr=2048 if order<30 else 4096)
        for side, axial in enumerate([self.t,self.t-distance]):
            length = np.hypot(axial,self.r)
            self.functions[side,Z] = (second.pot(2*length,False)[1]/4,
                                      second.pot(2*length)[1]/(2*length))

    @lru_cache(None)
    def angle(self, left, right, normal, tensor):
        # Project the fixed e0 on the normal and average the tangent over S^2.
        n2 = (1.,.5,0.,0.)[normal]
        t, r, s = self.t, self.r, self.t-self.distance
        if tensor == "B4":
            return rd.ang(t,r,self.distance,left,right,int(normal>0))
        value = 0.
        for i in range(left+1):
            for j in range(right+1):
                power = i+j
                if power%2:
                    continue
                factor = n2**((left+right-power)//2) * (1-n2)**(power//2)/(power+1)
                value += comb(left,i)*comb(right,j)*factor*t**(left-i)*s**(right-j)*r**power
        if tensor == "trace":
            value = (4*value - t**left*s**right - r*r)/3
        return value

    @lru_cache(None)
    def local(self, model, normal, legs):
        mixed = model.startswith("mixed")
        n_heavy = sum(item==Z for side,item in legs)
        if model == "mixed_law":
            if n_heavy%2:
                return 0.
        elif mixed and n_heavy!=2:
            return 0.
        if any(item==X and side==0 for side,item in legs) and any(
                item==X and side==1 for side,item in legs):
            return 0.
        if model in ("time4","mixed_B4","mixed_law"):
            choices = [tuple(range(len(legs)))]
            tensor = "B4" if mixed else "time"
        elif mixed:
            choices = [tuple(i for i,(_,item) in enumerate(legs) if item == Z)]
            tensor = "trace"
        else:
            choices = list(combinations(range(len(legs)),2))
            tensor = "trace" if model=="cubic" else "time"
        value = 0.
        for indices in choices:
            left = sum(legs[i][0]==0 for i in indices)
            integrand = self.weight * self.angle(left,len(indices)-left,normal,tensor)
            for i,leg in enumerate(legs):
                integrand *= self.functions[leg][int(i in indices)]
            value += np.sum(integrand)
        coupling = KAPPA**2/.25 if len(legs)==6 else KAPPA
        return coupling*value/len(choices)

    def matrix(self, model, normal, spectrum):
        mixed = model.startswith("mixed")
        basis = MIXED if mixed else SINGLE
        propagator = {m:reflected(m,spectrum,self.distance,self.order) for m in (1,2)}
        @lru_cache(None)
        def moment(items):
            if not items:
                return 1.
            total = 0.
            degrees = (2,3) if model=="cubic" else (2,4)
            if model=="mixed_law":
                degrees = (2,4,6)
            for degree in degrees:
                for chosen in combinations(range(1,len(items)),degree-1):
                    block = (items[0],)+tuple(items[i] for i in chosen)
                    if block[0][0]==block[-1][0]:
                        continue
                    if degree==2:
                        (_, (a,i)), (_, (b,j)) = block
                        val = propagator[a][i+j] if a==b else 0.
                    else:
                        val = self.local(model,normal,block)
                    if val:
                        total += val*moment(tuple(items[i] for i in range(1,len(items)) if i not in chosen))
            return total
        def entry(a,b):
            return moment(tuple((0,i) for i in a)+tuple((1,i) for i in b))
        return np.array([[entry(a,b) for b in basis] for a in basis])


def n4_matrix(field, distance, order, normal):
    kind = int(normal>0)
    tensor = rd.integral(field,distance,N=order,gram=True,classes=[kind])[1,kind]
    matrix,basis = rd.moments((field.cross(distance),tensor),1,.02,degree=3)
    idx = [basis.index(key) for key in [(1,0),(0,1),(2,0),(0,2),(0,3)]]
    return matrix[np.ix_(idx,idx)]


def collect(distance, order):
    field = rd.Field(nm=order,nr=2048 if order<30 else 4096)
    vertex = Vertex(field,2*distance,order)
    result = {}
    for normal in range(4):
        for model in ("mixed_trace","mixed_B4","mixed_law"):
            for spectrum in ("free","two_poles","low_KL","high_KL"):
                result[model,spectrum,distance,normal] = vertex.matrix(model,normal,spectrum)
        if distance==5:
            for model in ("time4","time2","cubic"):
                result[model,"free",distance,normal] = vertex.matrix(model,normal,"free")
            if normal < 2:
                kl = n4_matrix(field,2*distance,order,normal)
            result["N4_KL","low_KL",distance,normal] = kl
            result["E1","mixture",distance,normal] = gaussian_mixture(2*distance,order)
    vertex.angle.cache_clear()
    vertex.local.cache_clear()
    return result


def rescale(matrix, length):
    # The same free Y reflection norm sets the units for every model at given L.
    reference = reflected(1,"free",2*length,48)[0]
    scale = np.sqrt([reference,reference,2*reference**2,2*reference**2,6*reference**3])
    if matrix.dtype == object:
        scale = np.array([mp.mpf(t) for t in scale])
    return matrix/np.outer(scale,scale)


def minimum(matrix):
    return float(mp.eigsy(mp.matrix(matrix.tolist()),eigvals_only=True)[0])


def inspect(key, fine, coarse):
    model,spectrum,length,normal = key
    matrix = rescale(fine,length)
    lower = rescale(coarse,length)
    if not np.allclose(matrix.astype(float),matrix.T.astype(float),rtol=1e-8,atol=1e-13):
        raise ArithmeticError((key,matrix-matrix.T))
    matrix = (matrix+matrix.T)/2
    row = dict(model=model,spectrum=spectrum,L=length,normal=NORMALS[normal])
    for name,idx in zip(NAMES,SECTORS):
        sub = matrix[np.ix_(idx,idx)]
        difference = sub-lower[np.ix_(idx,idx)]
        error = np.linalg.norm(difference.astype(float),ord="fro")
        row[name] = minimum(sub)
        row[name+"_tol"] = max(1e-12,10*error,1e-12*float(np.max(abs(sub))))
    row["first_degree"] = next((d for d,name in enumerate(["Q11","degree2","degree3"],1)
                               if row[name] < -row[name+"_tol"]),0)
    for i in range(5):
        for j in range(i,5):
            row[f"g{i}{j}"] = fine[i,j]
    row["reference"] = reflected(1,"free",2*length,48)[0]
    return row
