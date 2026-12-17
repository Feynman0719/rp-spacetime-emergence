#!/usr/bin/env python3
"""Deterministic calculations for Part VI B.

By default compare all generated CSV bytes with the archived data. Pass --write
to populate that directory. A discrepancy raises even under python -O.
Finite calculations check identities and examples, never continuum hypotheses.
"""
from __future__ import annotations

import csv
import hashlib
import io
import itertools as it
import math
import os
from pathlib import Path
import platform
import sys

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import mpmath as mp
import numpy as np
import sympy as sy

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SEED = 61023061
MP_DIGITS = 65
mp.mp.dps = MP_DIGITS
files: dict[str, bytes] = {}
counts: list[tuple[str, int]] = []
identity = np.eye
op = lambda a: float(np.linalg.norm(a, 2))
adj = lambda a: a.conj().T
dag = lambda v: np.outer(v, v.conj())
bracket = lambda a, b: mm(a,b)-mm(b,a)


def require(test, reason="failed identity"):
    if not bool(test):
        raise ArithmeticError(reason)


def close(x, y, tol=2e-11, reason="comparison"):
    err = float(np.max(np.abs(np.asarray(x) - np.asarray(y))))
    require(math.isfinite(err) and err <= tol, f"{reason} | error {err:.5g} > {tol:.2g}")


def number(x):
    if isinstance(x, (int, str, np.integer)):
        return str(x)
    z = float(x)
    require(math.isfinite(z), "nonfinite CSV value")
    return "0" if abs(z) < 3e-14 else f"{z:.11g}"


def table(name, header, rows, group):
    buf = io.StringIO(newline="")
    fields = header.split()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(fields)
    rows = list(rows)
    require(rows and name not in files)
    for record in rows:
        require(len(record) == len(fields), f"wrong columns in {name}")
        w.writerow([number(x) for x in record])
    files[name+".csv"] = buf.getvalue().encode("ascii")
    counts.append((group, len(rows)))
    print(f"{len(counts):02d}  {name+'.csv':26s} {len(rows):5d} rows  {group}")


def randgen(i):
    return np.random.default_rng(np.random.SeedSequence([SEED, i]))


def random_herm(n, rng, size=0.65, centered=True):
    a = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    a = a + adj(a)
    if centered:
        a[0,0] = 0
    return a * (size/op(a))


def eigfun(a, fun):
    w, v = np.linalg.eigh(a)
    return np.einsum('ij,kj->ik', v * fun(w), v.conj())


def unitary(a, t):
    return eigfun(a, lambda x: np.exp(1j*t*x))


def act(u, a):
    return mm(u,a,adj(u))


def move(energies, t, a):
    v = np.exp(1j * t * energies)
    return v[:,None] * a * v.conj()[None,:]


def real(z):
    close(z.imag, 0, 4e-12, "reality of expectation")
    return float(z.real)


def response(a, b):
    return real(1j*bracket(a,b)[0,0])


def nested(a, b, c):
    return real(-bracket(a,bracket(b,c))[0,0])


def phase_group():
    rng = randgen(1)
    # The first finite model has strong visible energy degeneracies.
    n = 9
    om = np.zeros(n,complex)
    om[[0,4,8]] = [1,1,1]
    om /= np.linalg.norm(om)
    p = dag(om)
    q = identity(n)-p
    x = np.kron(random_herm(3,rng),identity(3))
    roots = [np.exp(2j*np.pi*j/3) for j in range(3)]
    projected = sum(z*act(q+z*p,x) for z in roots)/3
    close(projected,mm(q,x,p))
    require(op(projected) > .1)
    close(mm(adj(projected),om),0)
    h = q + 1.7*dag(identity(n)[:,1])
    close(mm(h,om),0)
    # A square maximally entangled example saturates the commutator lower bound.
    a = np.kron(np.array([[0,1],[1,0]]),identity(2))
    b = np.kron(identity(2),np.diag([1,-1]))
    v = np.array([1.,0,0,1])/np.sqrt(2)
    rows = []
    for j in range(17):
        theta = 2*np.pi*j/16
        z = np.exp(1j*theta)
        F = q + z*p
        close(act(F,h),h)
        close(act(F,p),p)
        close(np.einsum('ji,jk->ik',F.conj(),F),identity(n))
        f = identity(4)+(z-1)*dag(v)
        y = act(f,a)
        comm = op(bracket(y,b))
        close(comm,abs(1-z))
        close(op(mm(bracket(y,b),v)),comm)
        upper = min(1.,abs(1-z))
        require(comm/2 <= upper+1e-12)
        rows.append([j,theta,op(projected),comm/2,upper,op(y-a)])
    table("vacuum_phase","step theta extracted_corner witness_lower distance_upper transported_change",
          rows,"Order-three corner and commutator witness, finite standard pair")


def response_loss():
    c = sy.Rational(1,3)
    d = sy.Symbol("d", real=True)
    X = sy.Matrix([[0,c],[c,d]])
    Y = sy.diag(1,-1)*X*sy.diag(1,-1)
    e = Y*X-X*Y
    require(sy.simplify((X**3)[0,0]-c*c*d)==0)
    require(sy.simplify((e*X-X*e)[0,0]+4*c*c*d)==0)
    rows = []
    base = np.array([[0,1/3],[1/3,0]],complex)
    for j in range(-6,7):
        val = j/18
        x = base+np.diag([0,val])
        y = move(np.arange(2),np.pi,x)
        close(nested(x,y,x), -4*val/9)
        close(mm(x,x,x)[0,0], val/9)
        for t in np.linspace(-2,3,23):
            close(mm(x,move(np.arange(2),t,x))[0,0], np.exp(1j*t)/9)
        rows.append([j,val,op(x),1/9,nested(x,y,x),val/9])
    table("linear_blind","index diagonal op_norm two_point_zero nested_pi cubic_moment",
          rows,"Symbolic qubit with identical two-point data and distinct cubic terms")

    rows = []
    for m in range(2,10):
        vals = []
        for c0 in [sy.Rational(1,4),sy.Rational(1,8)]:
            x = sy.zeros(m+1)
            for j in range(m):
                x[j,j+1]=x[j+1,j]=sy.Rational(1,4) if j < m-1 else c0
            v = sy.eye(m+1)[:,0]
            seq = [v]
            for _ in range(2*m):
                seq.append(x*seq[-1])
            require(sy.Matrix.hstack(*seq[:m+1]).rank()==m+1)
            vals.append([y[0] for y in seq])
        gap = vals[0][-1]-vals[1][-1]
        require(vals[0][:-1]==vals[1][:-1])
        require(gap==sy.Rational(3,64)*sy.Rational(1,4)**(2*m-2))
        rows.append([m,m+1,2*m,str(gap),float(gap)])
    table("word_path","edges cyclic_rank first_visible_order exact_gap decimal_gap",rows,
          "Exact cyclic Jacobi chains with a delayed last edge")


def prediction_and_noise():
    rng = randgen(3)
    x = np.array([[0,1],[1,0]],complex)
    z = np.diag([1,-1]).astype(complex)
    e = np.arange(2)
    rows = []
    for cut in [0.,2.,10.,100.,1000.]:
        columns = np.array([move(e,t,x)[1,0] for t in [cut+.2,cut+.2+np.pi/2]])
        f = np.array([columns.real,columns.imag])
        close(mm(f,f.T),identity(2))
        pred = mm(f,np.linalg.solve(f,np.array([1.,0.])))
        close(op(pred),1)
        rows.append([cut,op(pred),op(pred-[1,0]),abs(np.linalg.det(f))])
    table("prediction","cut predictor_norm residual real_area",rows,
          "Finite proper-future obstruction by two late translated columns")

    def commutant(ops):
        a = np.vstack([np.kron(identity(2),L)-np.kron(L.T,identity(2)) for L in ops])
        return 4-int(np.linalg.matrix_rank(a,tol=1e-10))
    rows = []
    for noise,label,expect in [(z,"diagonal",2),(x,"transverse",1)]:
        h = np.diag(e)
        dim = commutant([noise,move(e,np.pi/2,noise)])
        require(dim==expect and commutant([h,noise])==expect)
        for j in range(4):
            y = random_herm(2,rng,centered=False)
            L = 1j*bracket(h,y)-.5*bracket(noise,bracket(noise,y))
            slope = 2*np.vdot(y,L).real
            close(slope,-np.linalg.norm(bracket(noise,y))**2)
            rows.append([label,j,dim,slope])
    table("dephasing","noise trial reversible_dimension hs_norm_squared_slope",rows,
          "Two finite reversible algebras and the dissipative norm identity")


def mm(*factors):
    """Use explicit index contractions for the tiny dense examples."""
    out = factors[0]
    for v in factors[1:]:
        pattern = "ij,jk->ik" if v.ndim == 2 else "ij,j->i"
        out = np.einsum(pattern, out, v, optimize=False)
    return out


def gates(a, x):
    return mm(a,x,adj(a))


def dynamics():
    rng = randgen(4)
    n = 5
    H = np.diag([0.,1.,1.6,2.8,4.])
    V = random_herm(n,rng,size=1,centered=False)
    vals = [random_herm(n,rng,size=1) for _ in range(5)]
    times = [-1,.4,1.6,-.7,2.]
    def word(h):
        return mm(*[gates(unitary(h,t),x) for t,x in zip(times,vals)])
    initial = word(H)
    rows = []
    for lam in [1e-5,1e-4,.001,.01,.05,.12,.24,.44]:
        h = H+lam*V
        E, U = np.linalg.eigh(h)
        v = U[:,0]*np.exp(-1j*np.angle(U[0,0]))
        close(mm(h,v),v*E[0])
        shift = op(v-identity(n)[0])
        bound = math.sqrt(2)*lam/(1-lam)
        require(shift<=bound)
        change = abs(np.vdot(v,mm(word(h),v))-initial[0,0])
        limit = 2*shift+2*lam*sum(map(abs,times))
        require(change <= limit)
        delta = op(unitary(h,1.3)-unitary(H,1.3))
        require(delta <= 1.3*lam)
        rows.append([lam,E[0],shift,bound,change,limit,delta])
    table("duhamel","lambda lowest_energy ground_change ground_bound moment_change moment_bound group_change",
          rows,"Ground-vector bound and finite-word stability at gap one")

    a,b,c = vals[:3]
    desired = nested(a,b,c)
    rows = []
    for h in [.2,.1,.05,.02,.01,.005,.002,.001]:
        avg = 0.
        for x,y in it.product([-1.,1.],repeat=2):
            z = gates(unitary(a,x*h),gates(unitary(b,y*h),c))
            avg += x*y*real(z[0,0])/(4*h*h)
        cost = 4*((math.sinh(2*h)/(2*h))**2-1)
        require(abs(desired-avg) < cost)
        rows.append([h,desired,avg,abs(desired-avg),cost,cost+1e-7/h**2])
    table("kicks","step exact_second finite_difference error bias_bound bound_with_noise_1e_7",
          rows,"Mixed kick derivative with finite step and noise penalty")

    rho = dag(identity(n,dtype=complex)[0])
    def instruments(x,r):
        return 1j*(mm(x,r)-mm(r,x)),mm(x,r)+mm(r,x)
    def left(x,r):
        k,s = instruments(x,r)
        return .5*(s-1j*k)
    def right(x,r):
        k,s = instruments(x,r)
        return .5*(s+1j*k)
    rows = []
    for j in range(7):
        a,b,c = [move(np.diag(H),j*t,x) for t,x in zip([0.,.4,.7],vals)]
        late = np.trace(mm(c,left(b,left(a,rho))))
        close(late,mm(c,b,a)[0,0])
        close(right(a,rho),mm(rho,a))
        g = .04
        plus = gates((identity(n)+g*a)/2,rho)
        minus = gates((identity(n)-g*a)/2,rho)
        close(4*(plus-minus)/(2*g),instruments(a,rho)[1])
        rows.append([j,real(np.trace(plus)),real(np.trace(minus)),late.real,late.imag])
    table("selective","index success_plus success_minus ordered_real ordered_imag",rows,
          "Weak selective control and complex ordered triple recovery")


def schur():
    rng = randgen(5)
    ens = np.array([0,.41,.41,.76,1.25,1.8,2.12])
    x,y = [random_herm(len(ens),rng) for _ in range(2)]
    a,b = x[:,0],y[:,0]
    sinc = lambda x: np.sinc(x/np.pi)
    difference = lambda e: e[:,None]-e[None,:]
    out = []
    for L in (2.,4.,8.,16.,32.,64.,128.):
        h = L**(-2)
        mesh = h*np.floor(ens/h)
        avg = sinc(L*difference(ens))*x
        A = sinc(L*difference(mesh))*x
        off = (1-sinc(L*difference(mesh)))*x
        close(off[mesh[:,None]==mesh[None,:]],0)
        close(off+A,x)
        comm_avg = mm(avg,b)-mm(y,sinc(L*ens)*a)
        # Independent integral of the full matrix commutator on a Legendre grid.
        nodes, weights = np.polynomial.legendre.leggauss(180)
        numeric = sum(w*bracket(move(ens,L*v,x),y)[:,0] for w,v in zip(weights,nodes))/2
        close(numeric,comm_avg,1e-10,"commutator integral")
        est = mm(off,b)+numeric
        err = op(est-mm(x,b))
        bound1 = L*h*op(x)*op(b)
        bound2 = op(y)*op(sinc(L*ens)*a)
        require(err <= bound1+bound2)
        require(op(A-avg) <= L*h*op(x))
        out.append([L,h,err,bound1,bound2,bound1+bound2])
    table("diagonal","L mesh vector_error rounding damping upper_bound",out,
          "Diagonal recovery from the averaged commutator with a degenerate energy")


def tomography():
    """Reconstruct *operators* from real chronological measurements, not columns supplied to the inverse."""
    rng = randgen(6)
    ens = np.array([0,1,1,2,3,3,3])
    shells = {p: np.flatnonzero(ens==p) for p in [1,2,3]}
    n = len(ens)
    N = 6
    samples = [random_herm(n,rng) for _ in range(N)]
    other = [random_herm(n,rng,size=.21) for _ in samples]
    anchors = {}
    for p,inds in shells.items():
        def least(choice):
            f = np.column_stack([samples[j][inds,0] for j in choice])
            return np.linalg.svd(f,compute_uv=False)[-1]
        anchors[p] = list(max(it.combinations(range(N),len(inds)),key=least))
    D = 7
    tau = 2*math.pi/D
    times = tau*np.arange(1,D+1)
    freq = np.arange(-3,4)
    W = np.exp(-1j*freq[:,None]*times[None,:])/D
    close(mm(W,np.exp(1j*times[:,None]*freq[None,:])),identity(D))
    kappa = float(np.abs(W).sum(axis=1).max())
    close(kappa,1)
    def measure(xs):
        cols = np.column_stack([x[:,0] for x in xs])
        inner = np.zeros((N,N,D),complex)
        second = np.zeros((N,N,N,D,D),complex)
        for u,s in enumerate(times):
            z = np.exp(1j*ens*s)[:,None]
            inner[:,:,u] = mm(adj(cols),z*cols)
            for v,t in enumerate(times):
                late = [move(ens,s+t,x) for x in xs]
                latecols = np.column_stack([b[:,0] for b in late])
                for k,x in enumerate(xs):
                    a = move(ens,s,x)
                    # Apply the two matrix products before taking the outer commutator.
                    c = mm(a,latecols)-np.column_stack([mm(b,a[:,0]) for b in late])
                    second[:,k,:,u,v] = mm(adj(cols),c)
        R = -2*inner.imag
        S = -2*second.real
        for i,k,j,u,v in [(0,1,2,1,4),(2,4,3,2,3),(5,2,1,5,6)]:
            close(R[i,j,u],response(xs[i],move(ens,times[u],xs[j])))
            close(S[i,k,j,u,v],nested(xs[i],move(ens,times[u],xs[k]),
                                      move(ens,times[u]+times[v],xs[j])))
        return R,S

    def invert(R,S):
        grams = -1j*np.einsum("iju,pu->ijp",R,W)
        B = -np.einsum("ikjuv,pu,qv->ikjpq",S,W,W)
        output = np.zeros((N,n,n),complex)
        inv = {}
        basis = {}
        least = math.inf
        for p,ei in shells.items():
            a = anchors[p]
            g = grams[:,:,p+3][np.ix_(a,a)]
            close(g,adj(g))
            least = min(least,math.sqrt(float(np.linalg.eigvalsh(g).min())))
            basis[p] = eigfun(g,np.sqrt)
            inv[p] = np.linalg.inv(basis[p])
            output[:,ei,0] = mm(inv[p],grams[a,:,p+3]).T
            output[:,0,ei] = output[:,ei,0].conj()
        for p,ei in shells.items():
            for q,ej in shells.items():
                if q < p:
                    continue
                for k in range(N):
                    h = B[:,k,:,p+3,q+3][np.ix_(anchors[p],anchors[q])]
                    block = mm(inv[p],h,inv[q])
                    output[k][np.ix_(ei,ej)] = block
                    if q != p:
                        output[k][np.ix_(ej,ei)] = adj(block)
        return output,basis,least

    def checked(xs):
        R,S = measure(xs)
        recon,basis,least = invert(R,S)
        gauge = identity(n,dtype=complex)
        for p,ei in shells.items():
            F = np.column_stack([xs[j][ei,0] for j in anchors[p]])
            gauge[np.ix_(ei,ei)] = mm(basis[p],np.linalg.inv(F))
        close(mm(gauge,adj(gauge)),identity(n))
        close(mm(np.diag(ens),gauge),mm(gauge,np.diag(ens)))
        for x,y in zip(xs,recon):
            close(y,gates(gauge,x),5e-12,"operator reconstruction")
            close(y,adj(y))
        return R,S,recon,least

    R0,S0,X0,s0 = checked(samples)
    rows = []
    for mode in ["block","all"]:
        for eta in [.0001,.001,.01,.1,.5]:
            xs = []
            for x,y in zip(samples,other):
                z = y.copy()
                if mode=="block":
                    z[:,0]=0
                    z[0,:]=0
                xs.append(x+eta*z)
            R,S,X,s = checked(xs)
            eps1,eps2 = [float(np.max(np.abs(a-b))) for a,b in [(R,R0),(S,S0)]]
            if mode=="block":
                require(eps1==0.)
            require(eps2 > 1e-9)
            sigma = min(s,s0)
            f = N*kappa*eps1/(2*sigma)
            e = (math.sqrt(N)*kappa*eps1+f)/sigma
            b = (N*kappa**2*eps2+2*math.sqrt(N)*f)/sigma**2
            limit = 3*b+math.sqrt(3)*e
            err = max(op(a-b) for a,b in zip(X,X0))
            require(err < limit)
            rows.append([mode,eta,sigma,eps1,eps2,err,limit])
    table("tomography","change scale sigma max_R_change max_S_change common_gauge_error certified_bound",
          rows,"Seven-level chronological inversion including degenerate diagonal blocks")


def chronological_shadow():
    """Periodic cutoffs of the sector construction. These are *not* exact continuous examples."""
    # Differentiate all slots of the bump model. This suppresses the zero-frequency axes.
    t = sy.symbols("t", positive=True)
    psi = sy.exp(4-1/(t*(1-t)))
    d1 = sy.diff(psi,t)
    d2 = sy.diff(psi,t,2)
    x0,y0 = sy.Rational(1,4),sy.Rational(11,20)
    target = -float((d2.subs(t,x0)*d1.subs(t,y0)+d1.subs(t,x0)*d2.subs(t,y0)).evalf(35))
    period = 4
    spacing = 2*np.pi/period
    points = 16384
    grid = np.arange(points)*(period/points)
    bump = np.zeros(points)
    u = grid[(grid>0)&(grid<1)]
    bump[(grid>0)&(grid<1)] = np.exp(4-1/(u*(1-u)))
    pos = np.fft.rfft(bump)/points
    coeff = np.r_[pos, pos[1:-1][::-1].conj()]
    rows = []
    for L in [8,16,32,64,128,256]:
        p = np.arange(1,L+1)
        i,j,k = -p[:,None], p[:,None]-p[None,:], p[None,:]
        fac = -1j*spacing**3*i*j*k
        def d(a,b,c):
            return fac*coeff[a]*(coeff[c]-coeff[b])
        d0,d1_,d2_ = d(i,j,k),d(j,k,i),d(k,i,j)
        close(d0+d1_+d2_,0)
        wave = np.where(j>0,d2_,-d0)
        close(wave,adj(wave),3e-12)
        f = .25/(1+spacing*p)**2
        K = wave/(f[:,None]*f[None,:])
        require(np.linalg.norm(K-adj(K)) < 1e-10*np.linalg.norm(K))
        size = .25/np.linalg.norm(K)
        require(op(f)+size*np.linalg.norm(K)<1)
        def ordered(a,b,c):
            return np.einsum("i,ij,j->",np.exp(1j*p*spacing*(b-a)),wave,np.exp(1j*p*spacing*(c-b)))
        def S(a,b,c):
            return 2*(ordered(a,c,b)-ordered(a,b,c)).real
        hidden = S(float(x0),0,float(y0))
        observed = max(abs(S(0,s,s+t)) for s,t in
                       [(.15,.25),(.2,.35),(.4,.5),(.28,.63),(.5,.31)])
        # Compare the reconstructed series with the actual finite matrix commutator.
        A = np.zeros((L+1,L+1),complex)
        A[1:,0] = A[0,1:] = f
        A[1:,1:] = size*K
        ens = spacing*np.arange(L+1)
        def actual(t1,t2,t3):
            a,b,c = (move(ens,t_,A) for t_ in [t1,t2,t3])
            return -2*np.vdot(a[:,0],mm(b,c[:,0])-mm(c,b[:,0])).real
        close(actual(.25,0,.55),hidden*size,5e-14)
        close(actual(0,.15,.4),S(0,.15,.4)*size,5e-14)
        if L==256:
            close(hidden,target,1e-5)
            require(observed<1e-5 and abs(hidden)>1)
        rows.append([L,target,hidden,abs(hidden-target),observed,size,abs(hidden*size)])
    table("chronological","cutoff exact_differentiated_bump nonchronological absolute_error early_leakage contraction_scale scaled_signal",
          rows,"Fourier-sector inverse and leakage at finite periodic cutoffs")


def packing():
    rng = randgen(7)
    width = 2
    def block(j):
        return np.array([0]) if j<0 else np.arange(1+width*j,1+width*(j+1))
    marks = [random_herm(5,rng) for _ in range(2)]
    tasks = [(i,a,b) for i in [0,1] for a,b in it.product([-1,0,1],repeat=2)
             if a!=-1 or b!=-1]
    L = len(tasks)+4
    n = 1+width*L
    link = {}
    link[-1]=np.array([[.6],[.8j]])
    for j in range(L-1):
        link[j] = unitary(random_herm(2,rng),1.6)
    def carry(d,a,src=link):
        y = identity(len(block(a)))
        for j in range(a,d):
            y = mm(src[j],y)
        return y
    one = np.zeros((n,n),complex)
    two = one.copy()
    for j in range(-1,L-1):
        one[np.ix_(block(j+1),block(j))]=link[j]
    for j,(i,a,b) in enumerate(tasks,1):
        two[np.ix_(block(j+2),block(j))]=mm(carry(j+2,a),marks[i][np.ix_(block(a),block(b))],
                                             adj(carry(j,b)))
    C = (one+adj(one)+two+adj(two))/4
    require(op(C)<=1 and C[0,0]==0)
    ens = np.r_[0.,np.repeat(np.arange(L,dtype=float),width)+1.2]
    transfer = np.abs(ens[:,None]-ens[None,:])
    require(np.max(transfer[np.abs(C)>1e-12])<=3.)
    # Decode from C alone using only the known band indices.
    src = {j:4*C[np.ix_(block(j+1),block(j))] for j in range(-1,L-1)}
    targets = [np.zeros_like(x) for x in marks]
    rows = []
    for j,(i,a,b) in enumerate(tasks,1):
        y = 4*C[np.ix_(block(j+2),block(j))]
        z = mm(adj(carry(j+2,a,src)),y,carry(j,b,src))
        targets[i][np.ix_(block(a),block(b))] = z
        rows.append([j,i,a,b,j+2-a,j-b,op(z),4*(1+(j+2-a)+(j-b))])
    close(np.array(targets),np.array(marks))
    # Check three anchored moments of unequal labels after decoding.
    close(mm(targets[0],targets[1],targets[0])[0,0],mm(marks[0],marks[1],marks[0])[0,0])
    table("single_mark","assigned target left_source right_source left_length right_length block_norm error_multiplier",rows,
          "One band-limited self-adjoint coupling with two decoded target letters")


def binary_decoder():
    """A finite prefix with a closed top half interval. The measurement has two outcomes."""
    rng = randgen(23)
    sites, d = 19, 2
    N = 1+2*d*sites
    # Compress one centered six-dimensional target with support on both summands.
    A = {-1: np.array([0])}
    for j in range(2*sites):
        A[j] = np.arange(1+d*j, 1+d*(j+1))
    size = np.zeros(N)
    size[0] = -1.
    for j in range(2*sites):
        size[A[j]] = j//2+(.03 if j%2==0 else .28)+np.arange(d)*.05
    plus = {0: np.array([0,1])}
    minus = {0: np.array([2])}
    aux = np.zeros(N)
    for j in range(1,sites):
        plus[j] = np.arange(3+4*(j-1),5+4*(j-1))
        minus[j] = plus[j]+2
    for j in range(sites):
        aux[plus[j]] = j+.53+.04*np.arange(len(plus[j]))
        aux[minus[j]] = j+.78+.04*np.arange(len(minus[j]))
    aux[-2:]=sites+np.array([.53,.57])
    # The last site has two extra passive coordinates to close the finite chain.
    src = np.r_[np.arange(3),N+np.arange(3)]
    X = np.zeros((2*N,2*N),complex)
    X[np.ix_(src,src)] = random_herm(6,rng)
    code = [(u,v,a,b) for u,v in it.product(range(2),repeat=2)
            for a,b in it.product([-1,0],repeat=2)]
    link_seed = [random_herm(2,rng,centered=False) for _ in range(2*sites)]
    gauge_seed = random_herm(2,rng,centered=False)

    def carry(L,t,b):
        h = identity(len(A[b]))
        for k in range(b,t):
            h = mm(L[k],h)
        return h

    def link_and_graph(theta):
        frame = unitary(gauge_seed,.6+theta)
        L = {-1:frame[:,[0]]}
        L.update({k:unitary(link_seed[k],.75+theta) for k in range(2*sites-1)})
        J = np.zeros((N,N),complex)
        sl = np.r_[A[-1],A[0]]
        J[sl,0] = np.r_[1,frame[:,0]]/math.sqrt(2)
        J[sl,2] = np.r_[1,-frame[:,0]]/math.sqrt(2)
        J[sl,1] = np.r_[0,frame[:,1]]
        for n in range(1,sites):
            for loc,sgn in [(plus[n],1.),(minus[n],-1.)]:
                J[np.ix_(A[2*n-1],loc)] = identity(2)/math.sqrt(2)
                J[np.ix_(A[2*n],loc)] = sgn*L[2*n-1]/math.sqrt(2)
        J[np.ix_(A[2*sites-1],np.arange(N-2,N))] = identity(2)
        close(mm(J,adj(J)),identity(N))
        return L,J

    def coordinate(J):
        R = identity(2*N,dtype=complex)
        R[N:,N:] = J
        return R

    def encode(target,theta):
        L,J = link_and_graph(theta)
        Y = gates(coordinate(J),target)
        # Only the selected supports are used by this finite experiment.
        thin = Y.copy()
        thin[np.ix_(src,src)] = 0
        close(thin,0)
        C = np.zeros((N,N),complex)
        entries = {}
        for n in range(sites):
            V = L[2*n]
            F = np.zeros((2,2),complex)
            if 2<=n<2+len(code):
                u,v,a,b = code[n-2]
                entry = Y[np.ix_(N*u+A[a], N*v+A[b])]
                F = mm(carry(L,2*n,a),entry,adj(carry(L,2*n,b)))
                entries[n] = entry
            i,j = A[2*n],A[2*n+1]
            C[np.ix_(i,i)] = (F+adj(F))/6
            C[np.ix_(j,j)] = gates(V,(F-adj(F))/(6j))
            C[np.ix_(j,i)] = V/3
            C[np.ix_(i,j)] = adj(V)/3
        require(op(C)<=2/3)
        D = eigfun(C,lambda t: np.sqrt(1-t*t))
        B = np.block([[C,mm(D,J)],[mm(adj(J),D),-mm(adj(J),C,J)]])
        close(B,adj(B))
        close(mm(B,B),identity(2*N))
        close(B[0,0],0)
        for sign in [1,-1]:
            projection = (identity(2*N)+sign*B)/2
            close(mm(projection,projection),projection)
            close(projection[0,0],.5)
            close(np.trace(projection),N)
        return B,J,L,entries

    def decode(B):
        # No frame, graph map or target is an input to the decoder.
        C = B[:N,:N]
        inv = eigfun(C,lambda t: 1/np.sqrt(1-t*t))
        J = mm(inv,B[:N,N:])
        L = {}
        for n in range(sites):
            L[2*n-1]=2*mm(J[np.ix_(A[2*n],plus[n])],adj(J[np.ix_(A[2*n-1],plus[n])]))
            L[2*n]=3*C[np.ix_(A[2*n+1],A[2*n])]
        rec = np.zeros_like(B)
        for n,(u,v,a,b) in enumerate(code,2):
            i,j = A[2*n],A[2*n+1]
            F = 3*C[np.ix_(i,i)]+3j*gates(adj(L[2*n]),C[np.ix_(j,j)])
            rec[np.ix_(N*u+A[a], N*v+A[b])] = mm(adj(carry(L,2*n,a)),F,carry(L,2*n,b))
        return gates(adj(coordinate(J)),rec),J,L

    base,j0,l0,entries0 = encode(X,0.)
    mask = np.abs(base)>1e-10
    rows = []
    for m,w in [(0.,1e-4),(.5,.5001),(1.,1.4),(0.,1.),(8.,8.0001)]:
        delta = min(w,w-m)/4
        ens = m+delta*np.r_[size,aux]
        ens[0]=0.
        require(len(set(ens))==2*N)
        diff=np.abs(ens[:,None]-ens[None,:])
        require(np.max(np.abs(base[diff>w])) < 1e-11 if np.any(diff>w) else True)
        # With a simple spectrum and an invariant word subspace, graph connectivity
        # from the vacuum is a sufficient finite test of cyclicity.
        reached = np.zeros(2*N,bool)
        reached[0] = True
        steps = 0
        while True:
            more = np.any(mask[:,reached],axis=1) | reached
            if np.all(more==reached):
                break
            reached = more
            steps += 1
        require(reached.all())
        rows.append([m,w,delta,2*N,steps,np.max(diff[mask]),np.max(diff[:,0][mask[:,0]]),
                     max(m+delta,2*delta)])
    table("binary_band","threshold width interval dimension graph_depth actual_transfer vacuum_transfer bound",rows,
          "Binary reflection, full finite reachability and sharp transfer threshold from above")

    rows=[]
    for theta in [0.,.0001,.001,.01,.04,.17]:
        B,J,L,entries = encode(X,theta)
        decoded,U,T = decode(B)
        close(decoded,X,3e-11)
        close(U,J)
        for i,l in L.items():
            close(T[i],l)
        eps = op(B-base)
        eta = (3/math.sqrt(5))*(1+2/math.sqrt(5))*eps
        require(op(J-j0)<=eta+1e-12)
        worst = 0.
        for n,(u,v,a,b) in enumerate(code,2):
            limit = 12*eps+(4*n-a-b)*max(3*eps,4*eta)
            change = op(entries[n]-entries0[n])
            require(change<=limit+1e-12)
            worst=max(worst,change)
        rows.append([theta,eps,op(J-j0),eta,worst,max(op(T[k]-l0[k]) for k in L),
                     np.trace(mm(B,B)).real])
    table("binary_read","angle source_error graph_error certified_bound max_encoded_change max_link_change trace_square",
          rows,"Recover one target on both summands, including the vacuum and off-diagonal graph map")

    # A block change at site 17 is invisible to short words.
    # Choose a transported coordinate supported entirely on A_0, in the second copy.
    unit = mm(adj(coordinate(j0)),identity(2*N)[N+2])
    perturbed = X+.1*dag(unit)
    new,_,_,_ = encode(perturbed,0.)
    close(decode(new)[0],perturbed)
    close(op(perturbed-X),.1)
    affected = np.abs(base-new)>1e-10
    idx = np.r_[size,aux]
    require(np.all(idx[np.unique(np.nonzero(affected))]>=17))
    require(np.any(affected))
    for k in (1,2,5,12,16):
        y = z = identity(2*N)[0].astype(complex)
        for t in rng.normal(size=k):
            y,z = mm(move(ens,t,base),y),mm(move(ens,t,new),z)
        close(y,z,3e-12)


def axial_generator():
    """Finite order-three action, tracial state. The fixed algebra here has a center."""
    d=6
    perm=np.roll(identity(3),1,axis=0)
    v=np.kron(perm,identity(2))
    w=mm(v,np.diag(np.exp(.19j*np.arange(6))))
    h=np.diag(np.linspace(.35,.85,6))
    k=np.kron(identity(3),np.array([[.55,.09+.03j],[.09-.03j,.67]]))
    require(np.linalg.eigvalsh(k).min()>1/3 and op(k)<1)
    ring=identity(12)
    p=np.diag([1.]*6+[0.]*6)
    xi=np.exp(2j*np.pi/3)
    def commutant(items):
        stack=np.vstack([np.kron(A,ring)-np.kron(ring,A.T) for A in items])
        eig=np.linalg.svd(stack,compute_uv=False)
        return int(sum(eig<2e-11)),eig[-2]
    rows=[]
    for q in [1,2]:
        char=xi**q
        g=np.diag(np.tile(char**np.repeat(np.arange(3),2),2))
        for eps in [1/16,1/32,1/64,1/128]:
            Y=eps*mm(w,h+mm(v,k))
            def defect(A):
                return eigfun(A,lambda x:(1-np.sqrt(1-4*x))*.5)
            P=np.block([[identity(d)-defect(mm(adj(Y),Y)),adj(Y)],[Y,defect(mm(Y,adj(Y)))]])
            close(P,adj(P))
            close(mm(P,P),P)
            require(op(P-p)<.25)
            Pr=[gates(np.linalg.matrix_power(g,i),P) for i in range(3)]
            B=[2*F-ring for F in Pr]
            close([np.trace(item)/12 for item in B],0.)
            for item in B:
                close(mm(item,item),ring)
            p0=eigfun(sum(Pr)/3,lambda z:(z>.5).astype(float))
            close(p0,p)
            components=[mm(ring-p0,F,p0)[d:,:d] for F in Pr]
            vals=[sum(char**(-j*m)*z for j,z in enumerate(components))/(3*eps) for m in (1,2)]
            def polar(C):
                U,s,V=np.linalg.svd(C)
                return mm(U,V),mm(adj(V),np.diag(s),V)
            W,H=polar(vals[0])
            WV,K=polar(vals[1])
            close([W,H,mm(adj(W),WV),K],[w,h,v,k])
            pair,_=commutant(Pr[:2])
            triple,sep=commutant(Pr)
            require(pair>1 and triple==1 and sep>1e-10)
            # This tests only scalar commutants in finite matrix dimension.
            rows.append([q,eps,op(P-p),pair,triple,sep,min(np.linalg.eigvalsh(H)),
                         min(np.linalg.eigvalsh(K))])
    table("axial_generator","q gain distance pair_commutant triple_commutant smallest_nonzero recovered_h_min recovered_k_min",
          rows,"Binary generators from three rotations, inverse Fourier modes and finite commutants")


def word_depth(plateau=False):
    """Two energy cells. Compare the moment gap and an invariant norm lower bound."""
    rows=[]
    for k in range(2,7):
        # The first simple spectrum has three entries in cell zero (one used
        # by the vacuum) and two in cell one. Other layers use two pairs per cell.
        d=6+8*(k-1)
        e=identity(d)
        ens=np.r_[0.,np.array([1.05,1.38,1.81,2.13,2.79]),
                  np.tile([1.06,1.29,1.56,1.79,2.06,2.29,2.56,2.79],k-1)]
        ground=e[:,0]
        f0=sum(e[:,1:4].T)/math.sqrt(3)
        f1=sum(e[:,4:6].T)/math.sqrt(2)
        K={0: np.column_stack([(e[:,1]-e[:,2])/math.sqrt(2),
                                 (e[:,1]+e[:,2]-2*e[:,3])/math.sqrt(6)]),
           1: e[:,4:6]}
        partial=np.outer(ground,f0)
        V=partial+adj(partial)
        sign=np.exp(2j*np.pi*ens)
        for j in range(2,k+1):
            for n in range(2):
                o=6+8*(j-2)+4*n
                lo,hi=e[:,o:o+2],e[:,o+2:o+4]
                R=(lo+hi)/math.sqrt(2)
                shift=mm(R,adj(K[n]))
                V+=shift+adj(shift)
                K[n]=(lo-hi)/math.sqrt(2)
                close(abs(mm(adj(K[n]),sign[:,None]*R)),identity(2))
        V+=mm(K[0],adj(K[0]))
        last=mm(K[1],adj(K[1]))
        positive,negative=V+last,V-last
        narrow=(ens>=2.) & (ens<2.5)
        sigma=[np.linalg.svd((a-e)[:,narrow],compute_uv=False)[-1] for a in (positive,negative)]
        lower=2*math.sin(math.pi/(4*k-2))
        close(sigma,[0.,lower])
        for tau in ([.1] if plateau else [.1,.01,.001,.0001]):
            rot=e+(math.sqrt(1-tau*tau)-1)*(dag(f0)+dag(f1))+tau*(np.outer(f1,f0)-np.outer(f0,f1))
            close(mm(rot,adj(rot)),e)
            plus,minus=[gates(rot,a) for a in (positive,negative)]
            close(plus-minus,2*last)
            close(op(plus-minus),2)
            for M in [plus,minus]:
                close(mm(M,M),e)
                close(M,adj(M))
                close(M[0,0],0)
                require(op(M-(positive if M is plus else negative))<=4*tau)
            # Exact time-translation closure in this finite case is the sum over
            # distinct spectral blocks. Compare the two actions on each previous layer.
            mask=np.unique(ens)
            span=ground[:,None]
            for j in range(1,k+1):
                vals=mm(plus,span)
                close(vals,mm(minus,span))
                block=np.hstack([span]+[(ens==energy)[:,None]*vals for energy in mask])
                basis,sv,_=np.linalg.svd(block,full_matrices=False)
                span=basis[:,sv>1e-9]
                require(span.shape[1]==6+8*(j-1))
            require(span.shape[1]==d)
            word=ground
            for j in range(k):
                close(mm(plus,word),mm(minus,word))
                word=sign*mm(plus,word)
            # This middle insertion is a vacuum word of length 2k+1.
            signal=real(np.vdot(word,mm(plus-minus,word)))
            close(signal,2*op(mm(adj(K[1]),word))**2)
            require(0<signal<=8*(2*k+1)*tau)
            if plateau:
                # Long system through k, short through j=k-1. The shorter action
                # is either the compression C or a reflection S completing C.
                j,s = k-1,d-8
                C = plus[:s,:s]
                loss = identity(s)-mm(C,C)
                S = C+loss
                close(mm(loss,loss),loss)
                close(mm(S,S),identity(s))
                close(loss,mm(adj(plus[s:,:s]),plus[s:,:s]))
                close(mm(C,loss),0)
                before = 1 if j==1 else s-8
                close(plus[:s,:before],S[:,:before])
                close(plus[s:,:before],0)
                col = ground
                for _ in range(j):
                    col = sign*mm(plus,col)
                close(col[s:],0)
                v=col[:s]
                odd_change = real(np.vdot(v,mm(S-C,v)))
                even_change = op(mm(plus,col))**2-op(mm(C,v))**2
                close([odd_change,even_change],op(mm(plus[s:,:s],v))**2)
                require(min(odd_change,even_change)>1e-6)
                rows.append([j,s,d,np.linalg.matrix_rank(loss,tol=1e-9),2*j+1,2*j+2,odd_change,even_change])
            else:
                rows.append([k,d,tau,2*k+1,signal,signal/(tau*tau),sigma[1],max(0.,lower-8*tau)])
    if plateau:
        table("plateau","k short_dim long_dim leakage_rank binary_word_length general_word_length binary_gap general_gap",
              rows,"Certification by a compression, with and without a known binary law")
        return
    table("word_depth","depth dimension tail first_possible_order moment_gap normalized_gap minus_residual gauge_lower",
          rows,"Layer growth, optimal length of a distinguishing word and a gauge-invariant norm gap")


def radial_and_plane():
    """Radial angular moments, and a planar detector with the wrong isotropy."""
    rows=[]
    for s in (2,3,4,5,6,8,12):
        A=1/(2*s)
        B=1/(8*s*(s+2))
        a=mp.mpf(s)/2
        for h,eta in [(.25,1e-11),(.10,1e-11),(.05,1e-11),(.02,1e-11),(.01,1e-8)]:
            def g(p):
                direct=mp.hyp0f1(a,-mp.mpf(p)**2/4)
                # Integrate the uniform spherical coordinate using the polar angle.
                if h==.05:
                    coeff=mp.gamma(a)/(mp.sqrt(mp.pi)*mp.gamma(a-mp.mpf('.5')))
                    val=coeff*mp.quad(lambda z: mp.sin(z)**(s-2)*mp.cos(p*mp.cos(z)),[0,mp.pi])
                    require(abs(val-direct)<mp.mpf("1e-53"))
                rem=1-direct-mp.mpf(p)**2/(2*s)+mp.mpf(p)**4/(8*s*(s+2))
                require(abs(rem) <= mp.mpf(p)**6/(48*s*(s+2)*(s+4)))
                return float(1-direct)
            single,double=g(h)+eta,g(2*h)-eta
            ah=(16*single-double)/(12*h*h)
            bh=(4*single-double)/(12*h**4)
            r=s/(2*(s+2))
            ea=(80*h**4/2304+17*eta/h**2)/12
            eb=(68*h**2/2304+5*eta/h**4)/12
            require(abs(ah-A)<=ea and abs(bh-B)<=eb)
            lo,hi=max(0,bh-eb)/(ah+ea)**2,(bh+eb)/(ah-ea)**2
            require(lo<=r<=hi and ah-ea>0)
            success=int(bh>eb and (s==2 or lo>(s-1)/(2*(s+1))) and hi<(s+1)/(2*(s+3)))
            if h==.05 and s<=6:
                require(success==1)
            if eta>1e-10:
                require(success==0)
            rows.append([s,h,eta,ah,bh,r,lo,hi,success])
    table("radial_interval","s step eta A_est B_est r r_low r_high unique",
          rows,"Two spectral samples with adversarial errors, successful and inconclusive intervals")

    v,z=sy.symbols("v z",real=True)
    weight=sy.Rational(3,2)*(z*v**2+(1-z)*(1-v**2)/2)
    moments=[sy.integrate(weight*v**i,(v,-1,1)) for i in (0,2,4)]
    require(moments==[1,(2*z+1)/5,sy.Rational(3,35)*(1+4*z)])
    r=sy.cancel(moments[2]/(6*moments[1]**2))
    require(sy.cancel(sy.Rational(5,14)-r-sy.Rational(5,14)*4*z*z/(1+2*z)**2)==0)
    # Radial Fourier comparison using the independent 3D and 5D integrands.
    t,w=np.polynomial.legendre.leggauss(160)
    x,wx=(1+t)/2,w/2
    f=np.exp(1-1/(1-x*x))
    g=2*f/(1-x*x)**2
    area3,area5=4*np.pi,8*np.pi**2/3
    angle,wa=np.polynomial.legendre.leggauss(88)
    def radial(p):
        # Direct polar quadrature in five dimensions, sinc reduction in three.
        q=p[:,None]*x[None,:]
        a3=area3/(2*np.pi)**1.5*mm(np.sinc(q/np.pi),wx*x**2*f)
        a5=np.zeros_like(a3)
        for y,c in zip(angle,wa*.75*(1-angle**2)):
            a5+=c*mm(np.cos(q*y),wx*x**4*g)
        a5*=area5/(2*np.pi)**2.5
        close(a3,a5,4e-13)
        return a3,a5
    p=np.r_[0.,.1,.5,1.,1.4,2.,3.,5.,8.,11.,15.,19.,24.,30.]
    a3,a5=radial(p)
    table("plane_profile","momentum fourier_3 fourier_5",zip(p,a3,a5),
          "Compact smooth bump and its higher-dimensional radial derivative transform")

    p=15*(t+1)
    W=15*w
    a3,a5=radial(p)
    gain=.2
    def gram(xyz,m,clock,derivative):
        E=np.sqrt(p*p+m*m)
        if derivative:
            spec=W*area3*p**2*(2*math.pi*p**2/3)*a3**2*gain**2/(2*E)
        else:
            spec=W*area5*p**4*a5**2*gain**2/(2*E)
        out=np.zeros((len(clock),len(clock)),complex)
        for i,j in it.product(range(len(clock)),repeat=2):
            diff=xyz[j]-xyz[i]
            d=op(diff)
            b=0. if d==0 else (diff[2]/d)**2
            if derivative:
                weights=wa*1.5*(b*angle**2+(1-b)*(1-angle**2)/2)
            else:
                weights=wa*.75*(1-angle**2)
            polar=mm(np.cos(d*p[:,None]*angle[None,:]),weights)
            out[i,j]=np.sum(spec*polar*np.exp(1j*(clock[j]-clock[i])*E))
        close(out,adj(out))
        require(np.linalg.eigvalsh(out).min()>-1e-12)
        require(max(out.diagonal().real)<1)
        return out

    def pulse_word(C):
        # Multilinear expansion into zero and two Weyl charges at each time.
        N=len(C)
        diag=C.diagonal().real
        a=np.exp(-diag/2)
        val=0j
        for charges in it.product([-1,0,1],repeat=N):
            scale=math.prod((1-1j*u)/2 if u else -a[i] for i,u in enumerate(charges))
            exponent=-.5*sum(diag[i]*u*u for i,u in enumerate(charges))
            exponent-=sum(charges[i]*charges[j]*C[i,j] for i,j in it.combinations(range(N),2))
            val+=scale*np.exp(exponent)
        return val/(1+math.sqrt(2))**N

    rows=[]
    for m in (0.,.8,2.):
        for height in [0.,.1,.5,1.]:
            xyz=np.array([[0.,0,0],[1,0,0],[0,1,0],[.35,.35,height]])
            clock=np.array([.14,.21,-.32,.72])
            a=gram(xyz,m,clock,True)
            b=gram(xyz,m,clock,False)
            pair=np.s_[:2,:2]
            scalar=math.exp(-a[0,0].real)*(np.exp(a[0,1])-1)/(1+np.sqrt(2))**2
            close(pulse_word(a[pair]),scalar)
            close(a[:3,:3],b[:3,:3],1e-12)
            va,vb=pulse_word(a),pulse_word(b)
            if not height:
                close(a,b,2e-12)
                close(va,vb,1e-13)
            else:
                require(op(a-b)>1e-6 and abs(va-vb)>1e-13)
            rank=np.linalg.matrix_rank(xyz[1:]-xyz[0])
            require(rank==(2 if height==0 else 3))
            rows.append([m,height,rank,op(a-b),va.real,va.imag,vb.real,vb.imag,abs(va-vb)])
    table("plane_words","mass height affine_rank gram_gap derivative_re derivative_im radial_re radial_im word_gap",
          rows,"Four local pulses with planar and off-plane placements, common momentum cutoff 30")


def boxes():
    rng = randgen(8)
    x = random_herm(9,rng)
    E = np.array([0.,.1,.4,.9,1.,2.5,3.,5.,6.])
    pairs = E[:,None]-E[None,:]
    rows = []
    for low,hi in [(1,3),(3,5),(4,5),(4,6),(5,7)]:
        gap = E[hi]-E[low]
        block = np.s_[hi:,:low+1]
        norm0 = op(x[block])
        for strength in [.5,1.,2.,4.]:
            d = strength/gap
            b = x*np.sinc(d*pairs/np.pi)
            fac = min(1.,1/strength)
            nodes,weights = np.polynomial.legendre.leggauss(160)
            numerical = sum(w*move(E,t*d,x) for w,t in zip(weights,nodes))/2
            close(numerical,b,3e-11,"box integration")
            y = b[block]
            A = np.diag(E[hi:]-E[low])
            B = np.diag(E[:low+1]-E[low])
            z = (move(E,d,x)-move(E,-d,x))[block]/(2j*d)
            close(mm(A,y)-mm(y,B),z)
            require(op(y)<=fac*norm0+1e-12)
            rows.append([low,hi,gap,d,op(y)/norm0,fac])
    table("box_transfer","last_low first_high gap half_width measured_ratio bound",rows,
          "Operator block bound by a Sylvester equation and independent quadrature")
    rows = []
    for model in ["sqrt","linear","log2"]:
        for j in range(3,22):
            cut = 2**(j+1)
            F = {"sqrt":math.sqrt(cut),"linear":cut,"log2":cut/math.log(2+cut)**2}[model]
            count = j*j+math.ceil(F/math.log(2))
            require(count*math.log(2)>=F)
            p = 2**j
            d = 2/p
            require(abs(math.sin(d*p)/(d*p)) <= .5)
            rows.append([model,j,p,d,count,count*d,count*math.log(2),F])
    table("smoothing","weight octave lower_energy width copies support_increment negative_log_bound target",
          rows,"Dyadic support cost for allowed and forbidden transfer weights")


def current_dimension():
    rows = []
    for a in range(1,8):
        for j in range(a,a+17):
            ell = j-a
            s = 3+2*a
            scalar = math.comb(ell+s-1,s-1) - (math.comb(ell+s-3,s-1) if ell>=2 else 0)
            tower = sum(math.comb(h+a-1,2*a-1) for h in range(a,j+1))
            require(tower==math.comb(j+a,2*a))
            require((2*a+1)*scalar==(2*j+1)*tower)
            rows.append([a,1+s,ell,j,scalar,tower,2*(2*a+1)*scalar])
    table("branching","a scalar_dimension degree spin harmonics accumulated_pairs common_multiplicity",rows,
          "Real current multiplicities from independent harmonic and tower counts")


def amplitude(a,m,b,t):
    z = 2-1j*t
    return (4/(z*z+b*b))**(a+1)*((z-1j*b)/(z+1j*b))**m


def axis_integrals():
    # Keep radial and angular integration independent of the beta identity.
    p,wp = np.polynomial.laguerre.laggauss(110)
    v,wv = np.polynomial.legendre.leggauss(96)
    rows = []
    maxerror = 0
    for a in [1,2,3]:
        n = a+1
        mass = wp * (p**(2*n-1))/math.factorial(2*n-1)
        close(sum(mass),1,2e-11)
        for m in range(-a,a+1):
            beta = (2*a+1)*math.comb(2*a,a+m)*((1+v)/2)**(a+m)*((1-v)/2)**(a-m)/2
            angular = wv*beta
            close(sum(angular),1)
            for b,t in [(1.,0.),(.8,.6),(2.,2.),(1.,-.75)]:
                vgrid = np.exp(.5j*p[:,None]*(t-b*v[None,:]))
                direct = np.einsum("i,ij,j->",mass,vgrid,angular)
                exact = amplitude(a,m,b,t)
                maxerror = max(maxerror,abs(direct-exact))
                close(direct,exact,1e-9,"Gauss-Laguerre by Gauss-Legendre")
                # Separate high precision one-dimensional quadrature after radial integration.
                coeff = mp.mpf(2*a+1)*math.comb(2*a,a+m)/2
                def integrand(x):
                    weight = coeff*((1+x)/2)**(a+m)*((1-x)/2)**(a-m)
                    return weight*(2/(2-mp.j*mp.mpf(t)+mp.j*mp.mpf(b)*x))**(2*n)
                fine = mp.quad(integrand,[-1,0,1])
                z = 2-mp.j*mp.mpf(t)
                q = (z-mp.j*mp.mpf(b))/(z+mp.j*mp.mpf(b))
                require(abs(fine-(4/(z*z+mp.mpf(b)**2))**n*q**m)<mp.mpf("1e-53"))
                rows.append([a,m,b,t,exact.real,exact.imag,direct.real,direct.imag,abs(fine)])
    table("angular","a magnetic b wait closed_re closed_im gaussian_re gaussian_im high_precision_abs",
          rows,"Two-dimensional free-field quadrature and 65-digit polar integration")
    print(f"    Two-dimensional maximum absolute error < {math.ceil(maxerror*1e11)*1e-11:.2g}. Polar error < 1e-53.")

    rows = []
    for j in range(121):
        t = j/20
        a = 1
        b = 2.
        vals = [abs(amplitude(a,m,b,t)) for m in [-1,0,1]]
        flat = abs(amplitude(a,0,b,t))
        if j==0:
            close(vals,[flat]*3)
        else:
            require(vals[0] < flat < vals[2])
        if j==40:
            close(np.array(vals)**2,[1/125,1/25,1/5])
        rows.append([t,flat,*vals,vals[-1]-vals[0]])
    table("axis_waits","wait scalar minus center plus spread",rows,
          "One real wait distinguishes the two parallel-axis transfer spectra")
    rows = []
    # Exact symbolic determinant for the complex span at imaginary times.
    for a in [1,2,3]:
        q, A = [],[]
        for j in range(2*a+1):
            z = sy.Integer(3+j)
            q.append(sy.cancel((z-2*sy.I)/(z+2*sy.I)))
            A.append((4/(z*z+4))**(a+1))
        W = sy.Matrix([[sy.expand_complex(u*v**m) for m in range(-a,a+1)]
                       for u,v in zip(A,q)])
        require(len(set(q))==2*a+1 and W.rank()==2*a+1)
        M = sy.Matrix([[u]*(2*a+1) for u in A])
        require(M.rank()==1)
        require(all(sy.simplify(v*sy.conjugate(v))==1 for v in q))
        rows.append([a,len(q),M.rank(),W.rank()])
    table("axis_span","a waits scalar_rank helicity_rank",rows,
          "Exact Gaussian rational matrices for imaginary waits")


def scalar_probes():
    # Equal unit balls are L² limits of positive smooth profiles. A gain of 1/2
    # puts their one-particle norm strictly below one.
    gain = .5
    R = 1.
    var = sy.symbols("radius", positive=True)
    overlap = sy.pi*(4+var)*(2-var)**2/12
    require(sy.integrate(overlap,(var,0,2))==sy.pi)
    def primitive(x):
        z = min(max(x,0.),2.)
        return math.pi*(8*z*z-4*z**3+z**5/5)/12
    def angular(d,r):
        return primitive(d+r)-primitive(abs(d-r))
    def real_space(m,d,t):
        sign = -1 if t<0 else 1
        t = abs(t)
        light = angular(d,t)/(4*d)
        if not m:
            return sign*gain**2*light
        def kernel(r):
            v = t*t-r*r
            term = -m*m/(8*math.pi)
            y = term
            for j in range(48):
                term *= -.25*m*m*v/((j+1)*(j+2))
                y += term
            require(abs(term)<1e-30)
            return r*y*angular(d,r)
        # Integrate piecewise at the spherical-cap transition radii.
        splits = sorted({0,t}|{z for z in [abs(d-2),d,2-d,d+2] if 0<z<t})
        x,w = np.polynomial.legendre.leggauss(48)
        tail = 0.
        for l,h in zip(splits,splits[1:]):
            tail += (h-l)/2*sum(weight*kernel((l+h+(h-l)*u)/2) for u,weight in zip(x,w))
        return sign*gain**2*(light+math.pi*tail/d)
    upper = 500
    nodes,weights = np.polynomial.legendre.leggauss(24)
    p = (np.arange(upper)[:,None]+.5+nodes[None,:]/2).ravel()
    weights = np.tile(weights/2,upper)
    profile = 4*math.pi*(np.sin(p)-p*np.cos(p))/p**3
    rows = []
    for m in [0.,.8,1.5]:
        E = np.sqrt(p*p+m*m)
        base = gain**2*weights*(p**2/E)*profile**2/(4*math.pi**2)
        norm2 = sum(base)
        require(norm2<1)
        if not m:
            require(abs(norm2-.25)<3e-6)
        for d in [1.4,3.]:
            error = 4*gain**2*(R+1/upper)**2/(3*d*upper**3)
            for t in [-1.8,0.,.4,1.,1.8,2.6,3.,4.7,5.2,6.]:
                C = np.sum(base*np.sinc(p*d/np.pi)*np.exp(1j*t*E))
                val = real_space(m,d,t)
                close(val,C.imag,error+1e-12,"free shell and spatial kernel")
                if m==0:
                    require((abs(val)>1e-12)==(t!=0 and abs(d-abs(t))<2-1e-10))
                if d>=abs(t)+2:
                    close(val,0)
                response_value = -2*math.exp(-norm2+C.real)*math.sin(val)/(1+math.sqrt(2))**2
                rows.append([m,d,t,val,C.imag,error,response_value])
    table("scalar_pulses","mass separation wait spatial_imag spectral_imag tail_bound approximate_R",rows,
          "Compact scalar pulses, shell integral versus sphere and massive tail")

    # One-mode coherent state check of the nonlinear two-quadrature combination.
    n = 42
    creator = np.diag(np.sqrt(np.arange(1,n)),-1).astype(complex)
    rows = []
    def pulse(u):
        phi = u*creator + np.conj(u)*adj(creator)
        return eigfun(phi,lambda s: (np.cos(s)+np.sin(s)-np.exp(-abs(u)**2/2))/(1+math.sqrt(2)))
    f = .54-.11j
    for j in range(12):
        g = .72*np.exp(1j*j/3)
        a,b = pulse(f),pulse(g)
        exact = np.exp(-.5*(abs(f)**2+abs(g)**2))*(np.exp(np.conj(f)*g)-1)/(1+math.sqrt(2))**2
        close(a[0,0],0)
        close(mm(a,b)[0,0],exact)
        require(op(a)<=1 and op(b)<=1)
        rows.append([j,g.real,g.imag,exact.real,exact.imag,op(b)])
    table("weyl_probe","index g_re g_im predicted_re predicted_im pulse_norm",rows,
          "One-mode Fock truncation of the centered two-quadrature detector")


def charts():
    """The simulator chooses witness channels. The estimator below sees only Boolean masks."""
    rows,readings = [],[]
    dt = 1/256
    ts = np.arange(-4,4+dt,dt)
    def infer(first,second):
        accept = (~first | second[:,None]).all(axis=0)
        which = np.flatnonzero(accept)
        require(len(which)>2 and np.all(np.diff(which)==1))
        lo,hi = ts[which[0]],ts[which[-1]]
        return (hi-lo+dt)/2,(hi+lo)/2,accept

    for s in [1,3,5]:
        # In rank three use the free massless detector. Other ranks only test the chart logic.
        x = np.vstack([np.zeros(s),identity(s),.5*identity(s)[0]])
        m = len(x)
        ri,rj = 1/512,3.
        tau = [math.sqrt(2)/(i+2) for i in range(2*m)]
        dist = lambda i,j: op(x[i]-x[j])
        aux = []
        for i,j in it.product(range(m),repeat=2):
            direction = (x[i]-x[j])/dist(i,j) if i!=j else x[1]
            for sign in [1.,-1.]:
                point,rad = x[i]+40*direction,8.
                off = math.sqrt(2)/(2*m+len(aux)+2)
                bound = op(point-x[j])-rj-rad
                goal = tau[m+j]-sign*bound
                # Rational shift rounded *towards* the spacelike side.
                shift = round((goal-off+sign*2**-32)*2**36)/2**36
                aux.append((point,rad,off+shift))
        aa = np.array([c[0] for c in aux])
        ar = np.array([c[1] for c in aux])
        at = np.array([c[2] for c in aux])
        w,center = np.zeros((m,m)),np.zeros((m,m))
        def mask(i,t,r):
            distance = np.linalg.norm(aa-x[i],axis=1)[:,None]
            delay = np.abs(at[:,None]-t)
            return (np.abs(distance-delay)<r+ar[:,None] if s==3
                    else distance < delay+r+ar[:,None])
        small = [mask(i,tau[i]+ts[None,:],ri) for i in range(m)]
        outer = [mask(j,tau[m+j],rj)[:,0] for j in range(m)]
        for i,j in it.product(range(m),repeat=2):
            w[i,j],center[i,j],acc = infer(small[i],outer[j])
            d,clock = dist(i,j),tau[m+j]-tau[i]
            truth = np.abs(ts-clock)+d+ri < rj
            require(np.array_equal(truth,acc),"independently predicted inclusion window")
            require(abs(w[i,j]-(rj-ri-d))<=dt/2)
            require(abs(center[i,j]-clock)<=dt/2)
            readings.append([s,i,j,w[i,j],rj-ri-d,center[i,j],clock])
        spread = w[:,None,:]-w[None,:,:]
        d = .5*(np.max(spread,axis=2)-np.min(spread,axis=2))
        actual = np.linalg.norm(x[:,None,:]-x[None,:,:],axis=2)
        close(d,actual,dt)
        td = center[None,:,:]-center[:,None,:]
        close(td,np.array(tau[:m])[:,None,None]-np.array(tau[:m])[None,:,None],dt)
        gram = .5*(d[1:,0,None]**2+d[None,0,1:]**2-d[1:,1:]**2)
        eps = dt/2
        threshold = 6*(m-1)*eps*(np.max(actual)+eps)
        err = op(gram-mm(x[1:],x[1:].T))
        require(err<=threshold)
        rank = int(np.sum(np.linalg.eigvalsh(gram)>threshold))
        require(rank==s)
        rows.append([s,m,len(aux),len(ts),float(np.max(np.abs(d-actual))),err,threshold,rank])
    table("mask_windows","s inner outer estimated_halfwidth true_halfwidth estimated_center true_center",readings,
          "Inference from Boolean masks on a rational time grid")
    table("mask_gram","s centers witnesses grid_size distance_error gram_error threshold recovered_rank",rows,
          "Finite Gram rank test with off-axis reference channels")


def boost_tests():
    # Three boosts and their conjugates generate the six-dimensional Lorentz algebra.
    gens = []
    for j in range(1,4):
        K = sy.zeros(4)
        K[0,j] = K[j,0] = 1
        gens.append(K)
    basis = list(gens)
    for i,j in it.combinations(range(3),2):
        B = sy.eye(4)
        B[0,0]=B[i+1,i+1]=sy.Rational(5,3)
        B[i+1,0]=B[0,i+1]=sy.Rational(4,3)
        root = B*gens[j]*B.inv()
        require(root==sy.Rational(5,3)*gens[j]+sy.Rational(4,3)*(gens[i]*gens[j]-gens[j]*gens[i]))
        basis.append(root)
    require(sy.Matrix.hstack(*(x.reshape(16,1) for x in basis)).rank()==6)
    def boost(v,r):
        c,b = math.cosh(r),math.sinh(r)
        return np.block([[np.array([[c]]),(b*v)[None,:]],
                         [(b*v)[:,None],identity(len(v))+(c-1)*np.outer(v,v)]])
    rng = randgen(9)
    rows = []
    G = np.diag([1.,-1,-1,-1])
    for r in [-4.,-2.,-.6,0.,.6,2.,4.]:
        frame,_ = np.linalg.qr(rng.normal(size=(3,3)))
        u,v = frame[:,:2].T
        c,b = math.cosh(r),math.sinh(r)
        B = boost(v,r)
        close(mm(B.T,G,B),G,5e-12)
        a1,a2 = u/c+np.tanh(r)*v,u/c-np.tanh(r)*v
        close([op(a1),op(a2)],[1,1])
        close(mm(B.T,np.r_[1.,u])/c,np.r_[1.,a1])
        close(mm(B.T,np.r_[-1.,u])/c,np.r_[-1.,a2])
        ratio = math.exp(abs(r))/c
        require(1 <= ratio <= 2)
        close(ratio,1+abs(math.tanh(r)))
        rows.append([r,c,b,op(a1-a2),ratio])
    table("boost_geometry","rapidity cosh sinh normal_distance radius_conversion",rows,
          "Exact rank-six tangent frame and transverse Lorentz geometry")

    rows = []
    p,l,shift = 2.1,.9,.38
    for r in [.02,.1,.5,1.,2.]:
        c,b = math.cosh(r),math.sinh(r)
        plus,minus = c*p+b*l+shift,c*p-b*l+shift
        time = (plus+minus-2*(p+shift))/(2*(c-1))
        space = (plus-minus)/(2*b)
        direct = .5*((p+shift)+(p-shift))
        close([time,space,direct],[p,l,p])
        rows.append([r,p+shift,plus,minus,time,space,direct,2/(c-1),1/b])
    table("clocks","rapidity laboratory plus minus recovered_energy recovered_shift conjugation_time time_amplification space_amplification",rows,
          "Clock correction with a commuting internal contribution")


def warp_modes():
    # Discrete momenta and a particle-number truncation of the warp.
    px = np.array([-1.2,-.25,.25,1.2])
    knots = np.c_[np.sqrt(1+px**2),px]
    states = [n for k in range(4) for n in it.product(range(4),repeat=4) if sum(n)==k]
    E = np.array([np.sum(np.array(n)[:,None]*knots,axis=0) for n in states])
    wedge = E[:,0,None]*E[None,:,1]-E[:,1,None]*E[None,:,0]
    close(wedge,-wedge.T)
    n = len(states)
    cre = []
    for i in range(4):
        a = np.zeros((n,n),complex)
        for k,s in enumerate(states):
            if sum(s)<3:
                target = list(s)
                target[i] += 1
                a[states.index(tuple(target)),k] = math.sqrt(target[i])
        cre.append(a)
    f = np.array([.3,.42,.42,.3],complex)
    g = f*np.exp(-1.74j*px)
    def phi(x):
        a = sum(z*y for z,y in zip(x,cre))
        return a+adj(a)
    return E,wedge,phi(f),phi(g),f,g,knots,px,states


def warped_fock():
    E,wedge,A,B,f,g,knots,px,states = warp_modes()
    n = len(states)
    close(bracket(A,B)[:,0],0)
    rows = []
    trial_warp = np.exp(.45j*wedge)
    h = bracket(A*trial_warp,B*trial_warp)[:,0]
    h = h/op(h)
    for lam in [0.,.0001,.001,.01,.05,.2,.45,.8]:
        w = np.exp(1j*lam*wedge)
        a,b = A*w,B*w
        close([a[:,0],b[:,0]],[A[:,0],B[:,0]])
        close(adj(a),a)
        v = bracket(a,b)[:,0]
        # Independent normalized occupation-basis coefficient, two distinct momenta.
        ref = np.zeros(n,complex)
        for i,j in it.combinations(range(4),2):
            label = tuple(int(r in (i,j)) for r in range(4))
            phase = lam*(knots[i,0]*px[j]-px[i]*knots[j,0])
            ref[states.index(label)] = 2j*math.sin(phase)*(f[i]*g[j]-f[j]*g[i])
        close(v,ref)
        if lam>0:
            require(op(v)>0)
        # The ground-to-vector witness has the same warp. It detects the cubic change.
        d = np.zeros((n,n),complex)
        d[:,0] = h
        d[0,:] = h.conj()
        close(nested(d*w,a,b),-2*np.vdot(h,ref).real)
        if lam>0:
            require(abs(nested(d*w,a,b))>1e-6)
        close(nested(d,A,B),0)
        t = .37
        close(response(a,move(E[:,0],t,b)),response(A,move(E[:,0],t,B)))
        rows.append([lam,op(v),nested(d*w,a,b),response(a,move(E[:,0],t,b)),
                     op(a-A),op(b-B)])
    table("warp","kappa commutator_column second_response paired_first_response change_A change_B",
          rows,"Warped scalar Fock sectors, common column and independent pair phase")
    w = np.exp(.45j*wedge)
    desired = bracket(A*w,B*w)[:,0]
    rows = []
    for s in [.6,.3,.15,.075,.0375,.01875]:
        x,y = [eigfun(o,lambda v:np.sin(s*v)/s) for o in (A,B)]
        close((x*w)[:,0],x[:,0])
        diff = op(bracket(x*w,y*w)[:,0]-desired)
        bounds = [s*s*op(o)**3/6 for o in (A,B)]
        for h,k,bound in zip([x,y],[A,B],bounds):
            require(op(h-k) <= bound)
        require(diff <= 3*s*s)
        # This finite truncation is not a local continuum theory.
        rows.append([s,diff,diff/s**2,op(bracket(x,y)[:,0]),op(bracket(x*w,y*w)[:,0])])
    table("bounded_warp","step difference scaled_difference free_cutoff_defect warped_commutator",rows,
          "Bounded sine difference quotients and particle cutoff defect")


def odd_warp():
    E,wedge,A,B,_,_,_,_,states = warp_modes()
    parity = np.array([(-1)**sum(s) for s in states])
    # Odd-only probes, with all four slots in strictly increasing lab time.
    def probes(lam):
        w = np.exp(1j*lam*wedge)
        return [move(E[:,0],t,z*w) for t,z in zip([-.9,-.2,0.,.05],[A,A,A,B])]
    def word(*letters):
        return mm(*letters)[0,0]
    free = probes(0.)
    rows = []
    for lam in [0.,.0001,.001,.01,.05,.2,.45,.8]:
        L = probes(lam)
        for z in L:
            close(parity[:,None]*z*parity[None,:],-z)
            close(z,adj(z))
        linear = max(abs(response(L[i],L[j])-response(free[i],free[j]))
                     for i,j in it.product(range(4),repeat=2))
        order2 = max(abs(nested(*v)) for v in it.product(L,repeat=3))
        for n in (1,2,3):
            for ids in it.product(range(4),repeat=n):
                close(word(*(L[i] for i in ids)),word(*(free[i] for i in ids)))
        close([linear,order2],0)
        x,y,a,b = L
        c = bracket(a,b)
        norm2 = op(c[:,0])**2
        close(norm2,word(b,a,a,b)+word(a,b,b,a)-word(b,a,b,a)-word(a,b,a,b))
        order3 = real(-1j*bracket(x,bracket(y,c))[0,0])
        expansion = (word(x,y,a,b)-word(x,y,b,a)-word(x,a,b,y)+word(x,b,a,y)
                     -word(y,a,b,x)+word(y,b,a,x)+word(a,b,y,x)-word(b,a,y,x))
        close(order3,-1j*expansion)
        if not lam:
            free_norm2,free_order3 = norm2,order3
            close(order3,0)
        else:
            require(norm2>free_norm2 and abs(order3-free_order3)>1e-6)
        rows.append([lam,linear,order2,norm2,norm2-free_norm2,order3,order3-free_order3])
    table("odd_warp","kappa linear_change max_order_two commutator_norm_sq fourth_change order_three third_change",
          rows,"Odd warped probes, parity, four-letter words and the chronological third response")


def twist():
    # Exact finite charge blocks of the mixed Tanimoto phases.
    z = sy.Rational(-1,2)+sy.I*sy.sqrt(3)/2
    require(sy.expand(z**3)==1)
    rows = []
    for q,p in it.product([-1,0,1],repeat=2):
        phase = sy.expand_complex(z**((p*q)%3))
        reverse = sy.conjugate(phase)
        require(sy.simplify(phase*reverse)==1)
        rows.append([p,q,sy.re(phase),sy.im(phase),sy.im(reverse),int(phase!=1)])
    table("charge_twist","charge_1 charge_2 real imag reverse_imag nontrivial",rows,
          "Order-three interacting example, charge phases only")

    rows = []
    weights = np.array([.2,.3,.5])
    for d in [1,2,4,8,16,32]:
        # Fibre dimension checks for truncated L²(S¹) little-group modes.
        m = np.arange(-d,d+1)
        theta = 2*np.pi*np.arange(2*d+1)/(2*d+1)
        F = np.exp(1j*theta[:,None]*m[None,:])/math.sqrt(len(m))
        close(mm(adj(F),F),identity(len(m)))
        # The little-group translation character, with nonzero continuous-spin radius.
        k = .72
        U = np.exp(1j*k*np.cos(theta))
        V = np.exp(1j*k*np.sin(theta))
        close(abs(U),1)
        close(U*V,np.exp(1j*k*(np.cos(theta)+np.sin(theta))))
        Q = np.roll(identity(len(m)),1,axis=0)
        close(gates(Q,np.diag(U)),np.diag(np.exp(1j*k*np.cos(theta-theta[1]))))
        # Conditional on scalar local intersections, test the tensor identity exactly.
        vis = identity(3)
        p0 = dag(identity(len(m))[0])
        E = np.kron(vis,p0)
        denom = len(m)*(len(m)+1)/2
        prob = np.arange(1,len(m)+1)/denom
        state = np.kron(np.diag(weights),np.diag(prob))
        miss = np.trace(mm(state,identity(len(E))-E))
        close(miss,1-prob[0])
        require(miss>0)
        rows.append([d,len(m),k,abs(np.mean(U)),len(E),round(np.trace(E)),miss])
    table("continuous_spin","max_mode modes radius characteristic_modulus ambient_dim visible_dim missing_weight",rows,
          "Sampled circle character and conditional spectator projection, no localization inference")

    rows = []
    for t in [.125,.25,.5]:
        rho = np.array([[.25,.125],[.125,.75]])
        a = np.diag([t,0])
        Y = identity(2)+a
        S = rho-np.diag([0,((1+t)**2-1)/4])
        tau = mm(Y,S,Y)
        require(np.linalg.eigvalsh(S).min()>0)
        close(np.trace(tau),1)
        # Primal feasible column and dual feasible exterior element have equal costs.
        xi = eigfun(tau,np.sqrt)
        y = np.linalg.solve(Y,xi)
        close(mm(y,adj(y)),S)
        require(np.linalg.eigvalsh(rho-S).min()>=-1e-13)
        primal = np.linalg.norm(xi-y)**2
        dual = np.trace(mm(tau,identity(2)-np.linalg.inv(Y)))-np.trace(mm(rho,a))
        penalty = np.linalg.eigvalsh(tau-rho)[-1]
        close([primal,dual],[t*t/4]*2)
        if t==.5:
            close([dual,penalty],[1/16,math.sqrt(26)/16])
        rows.append([t,primal,dual,penalty])
    table("exterior_score","t primal dual unit_penalty",rows,
          "Noncommuting fixed-budget exterior example from Part VI A, Section 3")


def graded_and_transverse():
    # Four fermionic modes. Only the algebra of a local field and its twist is tested here.
    I = identity(2,dtype=complex)
    X = np.array([[0,1],[1,0]],complex)
    Y = np.array([[0,-1j],[1j,0]])
    Z = np.diag([1.,-1.]).astype(complex)
    def kron(ops):
        z = np.array([[1.]],complex)
        for m in ops:
            z = np.kron(z,m)
        return z
    gamma = kron([Z]*4)
    twist_op = (identity(16)+1j*gamma)/(1+1j)
    close(mm(adj(twist_op),twist_op),identity(16))
    modes = [kron([Z]*i+[x]+[I]*(3-i)) for i in range(4) for x in [X,Y]]
    for i,j in it.product(range(8),repeat=2):
        a,b = modes[i],modes[j]
        close(mm(a,b)+mm(b,a),2*int(i==j)*identity(16))
    rows = []
    for i,j in it.product(range(4),range(4,8)):
        a,b = modes[i],modes[j]
        b_tw = gates(twist_op,b)
        plain = op(bracket(a,b))
        graded = op(bracket(a,b_tw))
        close([plain,graded],[2,0])
        close(bracket(mm(a,modes[(i+1)%4]),b),0)
        rows.append([i,j,plain,graded])
    orbit = []
    for k in [0,2,4]:
        for sub in it.combinations(range(4),k):
            v = identity(16)[0].astype(complex)
            for j in sub:
                v = mm(modes[2*j],v)
            close(mm(gamma,v),v)
            orbit.append(v)
    require(np.linalg.matrix_rank(orbit)==8)
    table("graded","mode_A mode_B ordinary_commutator twisted_commutator",rows,
          "CAR sign, even vacuum span and the required opposite twist")

    # Project the spin-one magnetic basis onto the two transverse helicities.
    mvec = [np.array([1.,-1j,0])/math.sqrt(2),np.array([0,0,1]),
            -np.array([1.,1j,0])/math.sqrt(2)]
    rows = []
    for j in range(19):
        theta = np.pi*j/18
        c,s = math.cos(theta),math.sin(theta)
        n = np.array([s,0,c])
        e = np.array([c,1j,-s])/math.sqrt(2)
        close(np.vdot(e,n),0)
        close(dag(e)+dag(e.conj()),identity(3)-dag(n))
        w = [abs(np.vdot(u,e))**2 for u in mvec]
        close(w,[(1-c)**2/4,(1-c*c)/2,(1+c)**2/4])
        rows.append([theta,*w,sum(w)])
    table("maxwell","theta spin_minus spin_zero spin_plus total",rows,
          "Transverse Maxwell polarization reproduces the spin-one beta weights")


def cross_edges():
    rng = randgen(12)
    n = 5
    U = [identity(n,dtype=complex)]
    for _ in range(5):
        u = identity(n,dtype=complex)
        u[1:,1:] = unitary(random_herm(n-1,rng),1.3)
        U.append(u)
    # Gram comparisons in common pointed orthonormal bases.
    rows = []
    for theta in [.1,.8,1.7,math.pi]:
        V = [a.copy() for a in U]
        F = np.diag([1]+[np.exp(1j*theta)]*(n-1))
        for j in range(3,len(V)):
            V[j]=mm(F,V[j])
        tree = [(i,i+1) for i in range(len(U)-1)]
        def overlaps(lst):
            return [mm(adj(lst[i]),lst[j]) for i,j in tree]
        edges,changed = overlaps(U),overlaps(V)
        dif = [op(a-b) for a,b in zip(edges,changed)]
        close(dif,[0,0,abs(1-np.exp(1j*theta)),0,0])
        close(mm(*edges),mm(adj(U[0]),U[-1]))
        close(mm(*changed),mm(adj(V[0]),V[-1]))
        path_error = op(mm(*edges)-mm(*changed))
        require(path_error<=sum(dif)+1e-12)
        rows.append([theta,dif[2],path_error,max(dif[:2]+dif[3:])])
    table("comparison_graph","angle omitted_edge_error end_to_end_error within_components",rows,
          "A disconnected calibration tree leaves a relative phase free")


def mask_break():
    rows = []
    # Finite check of the complex phase rotation only.
    v = np.array([1.,0.,0.,0.],complex)
    p = dag(v)
    q = identity(len(v))-p
    # A two-mode example with a positive simple ground state and a zero at t = pi.
    ens = np.array([0.,1.,2.,3.])
    x = np.zeros((4,4),complex)
    x[0,1]=x[1,0]=.5
    for lam in [0.,.0001,.001,.01,.1,.3,.4]:
        t = math.pi
        a = move(ens+lam*np.diag(q).real,t,x)
        C = mm(x,a)[0,0]
        close(C,-.25*np.exp(1j*lam*t))
        if lam:
            require(abs(response(x,a))>0)
        rows.append([lam,C.real,C.imag,response(x,a),2*t*lam])
    table("zero_mask","global_shift real imag first_response conjugation_bound",rows,
          "Loss of a sampled zero after a small vacuum-preserving clock perturbation")



def ternary():
    # A finite algebra test of the spectral-address argument, in tracial coordinates.
    rows=[]
    for d in [2,3,4]:
        energies=np.repeat(np.arange(3),d)
        modes=np.exp(2j*np.pi*np.outer(np.arange(3),np.arange(3))/3)/math.sqrt(3)
        u,f,g=[np.kron(v[:,None],identity(d)) for v in modes]
        p=mm(u,adj(u))
        h=np.diag(np.linspace(.4,.95,d))
        k=.4*identity(d)+.4*np.ones((d,d))/d
        lag=2*np.pi/5
        def commutant(xs):
            I=identity(len(p))
            z=np.vstack([np.kron(x,I)-np.kron(I,x.T) for x in xs])
            vals=np.linalg.svd(z,compute_uv=False)
            nz=vals[vals>1e-10]
            return int(len(vals)-len(nz)),nz[-1]
        for epsilon in [1/16,1/64,1/256]:
            y=epsilon*(h+1j*k)
            def correct(y):
                eig,vec=np.linalg.eigh(mm(adj(y),y))
                require(eig.max()<.25)
                return mm(vec,np.diag((1-np.sqrt(1-4*eig))/2),adj(vec))
            q=mm(f,identity(d)-correct(y),adj(f))+mm(g,correct(adj(y)),adj(g))
            z=mm(g,y,adj(f))
            q=q+z+adj(z)
            close(mm(q,q),q)
            x=p-q
            close(mm(x,x,x),x)
            close(np.linalg.eigvalsh(x),np.repeat([-1,0,1],d))
            xp=(mm(x,x)+x)/2
            xq=xp-x
            close(xp,p)
            close(xq,q)
            decoded=mm(adj(g),xq,f)/epsilon
            close(decoded,h+1j*k)
            # Moving the marker three times produces M3 tensor the identity.
            # A single unshifted q then collapses the remaining commutant.
            ps=[move(energies,j*lag,xp) for j in range(3)]
            mark,_=commutant(ps)
            joint,gap=commutant(ps+[xq])
            full,xgap=commutant([move(energies,j*lag,x) for j in range(3)])
            require((mark,joint,full)==(d*d,1,1))
            rows.append([d,epsilon,mark,joint,full,gap,xgap,op(decoded-h-1j*k)])
    table("ternary","d gain marker_nullity joint_nullity full_nullity joint_gap full_gap decode_error",
          rows,"Three-outcome letter and a marker factor in finite tracial coordinates")



def generic_window():
    rows=[]
    for d in range(1,7):
        for c in (.1,.5,.9):
            w=np.r_[math.sqrt(1-c),np.full(d,math.sqrt(c/d))]
            p=identity(d+1)-dag(w)
            close([p[0,0],np.trace(p)],[c,d])
            close(mm(p,p),p)
            for mode in ["geometric","equal"]:
                E=np.r_[0,3**np.arange(d)] if mode=="geometric" else np.arange(d+1)
                n=2*E[-1]+1
                gap=E[:,None]-E[None,:]
                wait=2*np.pi*np.arange(n)/n
                sample=np.array([mm(p,move(E,t,p),p) for t in wait])
                fourier=np.fft.fft(sample,axis=0)/n
                for j in np.unique(gap):
                    close(fourier[j],mm(p,p*(gap==j),p))
                sv=np.linalg.svd(sample.reshape((n,-1)),compute_uv=False)/math.sqrt(n)
                rank=int(np.count_nonzero(sv>1e-11))
                require(rank<=d*d)
                if mode=="geometric":
                    require(rank==d*d and len(np.unique(gap))==d*(d+1)+1)
                    for i,j in it.permutations(range(d+1),2):
                        recovered=fourier[gap[i,j]]/p[i,j]
                        close(recovered,np.outer(p[:,i],p[:,j]))
                    # A symmetric uniform packet of width 2*eta replaces each positive atom.
                    eta=1.e-5
                    smoothed=np.array([mm(p,move(E,t,p)*np.outer(
                        np.r_[1.,np.full(d,np.sinc(t*eta/np.pi))],
                        np.r_[1.,np.full(d,np.sinc(t*eta/np.pi))]),p) for t in wait])
                    require(np.linalg.matrix_rank(smoothed.reshape((n,-1)),tol=1e-9)==d*d)
                    require(abs(smoothed-sample).max()<(2*math.pi*eta)**2)
                else:
                    require(rank<=2*d+1)
                    if d>=3:
                        require(rank<d*d)
                rows.append([d,c,mode,n,len(np.unique(gap)),rank,d*d,sv[rank-1]])
    table("generic","d weight spectrum samples frequencies span full least_retained",
          rows,"Compressed projection orbits at separated and overlapping frequency differences")


def two_windows():
    """Two projection dilations on a finite tensor product, averaged in physical time."""
    rng = randgen(43)
    d0 = 3
    one = identity(d0)
    x = .45*one+random_herm(d0,rng,.39,False)
    root = eigfun(x,np.sqrt)
    close(mm(root,root),x)
    rows = []
    def graph(a):
        b = eigfun(a,lambda t: np.sqrt(t*(1-t)))
        return np.block([[a,b],[b,identity(len(a))-a]])
    def box(E,M,t):
        z = t*(E[:,None]-E[None,:])
        # Check the exact mean against the integrated exponential.
        a = np.exp(.5j*z)*np.sinc(.5*z/np.pi)
        cmp = np.ones(z.shape,complex)
        sel = z!=0
        cmp[sel] = np.expm1(1j*z[sel])/(1j*z[sel])
        close(a,cmp,1e-14)
        return M*a
    for c in (.2,.5,.8):
        v = np.array([np.sqrt(c),1j*np.sqrt((1-c)/2),np.sqrt((1-c)/2)])
        p = dag(v)
        eta = .4
        y = (1-eta)*p+eta*c*one
        d = eta*min(c,1-c)/4
        require(op(bracket(x,y))>.025)
        yy = np.block([[y,d*root],[d*root,.5*one]])
        close((mm(yy,yy)[:d0,:d0]-mm(y,y))/(d*d),x)
        binary = graph(yy)
        close(binary,adj(binary))
        close(mm(binary,binary),binary)
        close([binary[0,0],np.trace(binary)],[c,2*d0])
        # Independent small-corner check of maximum bias and exact probability.
        r=1.e-3
        test=np.zeros(4*d0,complex)
        test[0],test[2*d0]=np.sqrt(1-r*r),r
        # In the balancing argument the target is an operator on both corners.
        zz = c*identity(2*d0)
        def bias(s):
            return real(np.vdot(test,mm(graph(yy+s*identity(2*d0)),test)))-c
        lo,hi=-3*r,3*r
        target=np.block([[yy,np.zeros_like(yy)],[np.zeros_like(yy),zz]])
        close(np.vdot(test,mm(target,test)),c)
        for s in np.linspace(lo,hi,13):
            require(abs(bias(s)-s)<=2*r+1e-14)
        require(bias(lo)<0<bias(hi))
        for j in range(56):
            mid=(lo+hi)/2
            if bias(mid)>0:
                hi=mid
            else:
                lo=mid
        close(bias(lo),0,1e-14)
        last_error=np.inf
        for R in (64,256,1024,4096,16384):
            tau=2*np.pi/R
            eps=2*np.pi/R**3
            E0=np.array([0.,1.,3.])
            E1=np.r_[E0,E0+R]
            E2=np.r_[E1,E1+R**3]
            def decode(t):
                z=box(E2,binary,t)
                w=box(E2,z,tau)
                var=(box(E2,mm(z,z),tau)-mm(w,w))/(d*d)
                close(var,adj(var),5e-11)
                require(np.min(np.linalg.eigvalsh(var)) > -3e-10)
                return op(z[:2*d0,:2*d0]-yy),op(var[:d0,:d0]-x)
            first,second=decode(eps)
            _,failed=decode(tau)
            require(second<last_error and failed>.12)
            last_error=second
            rows.append([c,R,d,lo,binary[0,0].real,first,second,failed])
        require(last_error<.002)
    table("short_window","probability rate gain correction vacuum inner_error read_error equal_width_error",
          rows,"Two averaging widths, a projection at fixed weight and noncommuting second-moment recovery")


def window_cost():
    """A finite initial-state inversion. No finite-dimensional standard cut is claimed."""
    E=np.arange(3)
    o,v1,v2=identity(3)
    v=(v1+v2)/np.sqrt(2)
    w=(v1-v2)/np.sqrt(2)
    B=np.outer(o,v)+np.outer(v,o)+dag(w)
    X=np.outer(o,w)+np.outer(w,o)+dag(v)
    close(mm(B,B),identity(3))
    close(mm(X,X),identity(3))
    close([np.vdot(w,o),np.vdot(w,mm(B,o))],[0,0])
    rng=randgen(44)
    rows=[]
    for k in range(12):
        b=2.**(-k)
        modulus=np.sqrt(2*(np.sin(b/2)**2+np.sin(b)**2))
        close(modulus,op(mm(move(E,b,B)-B,o)))
        # This formula for the supremum uses cos(t) and cos(2t) decreasing on [0,1].
        t,s=b/4,3*b/4
        pt,ps=move(E,t,B),move(E,s,B)
        a=-1j*np.cos(s/2)*np.exp(-1.5j*t)/np.sin((s-t)/2)
        d=1j*np.cos(t/2)*np.exp(-1.5j*s)/np.sin((s-t)/2)
        cost=abs(a)+abs(d)
        recovered=mm(a*pt+d*ps,o)
        close(recovered,w)
        solve=np.linalg.solve(np.column_stack((pt[1:,0],ps[1:,0])),w[1:])
        close(solve/cost,np.array([a,d])/cost)
        require(modulus*cost>=1 and cost*b<=8.01 and modulus<=b*np.sqrt(2.5))
        # Test the word inequality separately, including even and odd lengths.
        ratio=0.
        for length in range(1,25):
            state=o
            for time in rng.uniform(0,b,size=length):
                state=mm(move(E,time,B),state)
            base=v if length%2 else o
            ratio=max(ratio,op(state-base)/(length*modulus))
        require(ratio<=1+2e-12)
        rows.append([b,modulus,1/modulus,cost,b*cost,ratio,op(recovered-w)])
    close(rows[-1][4],8,3e-7)
    table("window_cost","width modulus lower_bound coefficient_cost scaled_cost max_word_ratio residual",
          rows,"Binary short-window word bound and two-time inversion in a three-level control")



def reference_tests():
    """Preparation ranks, a disappearing spectral tail and smooth gauge phases."""
    rng = randgen(45)
    # Two excited energies, each of multiplicity four. Solve for the commutant
    # by a dense system of linear equations, independently of the orbit rank.
    s, n = 4, 9
    E = np.repeat([0., 1., 2.], [1, s, s])
    H = np.diag(E)
    o = identity(n)[:,0]
    vectors = rng.normal(size=(s,n)) + 1j*rng.normal(size=(s,n))
    vectors[:,0] = 1.
    vectors /= np.linalg.norm(vectors,axis=1,keepdims=True)
    states = [dag(v) for v in vectors]
    basis = np.exp(2j*np.pi*np.outer(np.arange(n),np.arange(n))/n)/np.sqrt(n)
    eig = 2.**(-np.arange(1,n+1))
    rho = mm(basis*eig,adj(basis))/sum(eig)
    close(np.trace(rho),1)
    # A nondegenerate density supplies all its spectral projections.
    tests = [("pure",states[:k],1+2*k,1+2*(s-k)**2) for k in range(s+1)]
    tests += [("mixed",[rho],n,1),("stationary",[dag(o)],1,1+2*s*s)]
    rows = []
    for kind,marks,dimension,expected in tests:
        ops=[H]+marks
        equations = np.vstack([np.kron(identity(n),a)-np.kron(a.T,identity(n)) for a in ops])
        comm = n*n-np.linalg.matrix_rank(equations,tol=2e-10)
        require(comm==expected)
        # Generate the marked orbit by successive multiplication and projection.
        frame=o[:,None]
        for _ in range(n):
            samples = np.column_stack([frame]+[mm(a,frame) for a in ops])
            u,d,_ = np.linalg.svd(samples,full_matrices=False)
            q=u[:,d>2e-11]
            if q.shape[1]==frame.shape[1]:
                break
            frame=q
        S=mm(frame,adj(frame))
        close(mm(S,o),o)
        require(frame.shape[1]==dimension)
        z = np.exp(2j*np.pi/3)
        g = S+z*(identity(n)-S)
        close(mm(adj(g),g),identity(n))
        close(mm(g,o),o)
        change = max(op(act(g,a)-a) for a in ops)
        require(change < 3e-10)
        gap = op(g-identity(n))
        close(gap,0 if dimension==n else math.sqrt(3))
        rows.append([kind,len(marks),dimension,comm,expected,gap,change])
    table("preparations","kind count orbit_rank commutant_dimension predicted residual_norm mark_error",
          rows,"Two fourfold energies, finite pure marks, one mixed state and the surviving commutant")

    # Read the sign of a simple mixed density. The last two-dimensional block
    # stores a scalar on its diagonal just as the larger code stores Re F/3.
    rows=[]
    for prefix in range(1,13):
        n=2*prefix+2
        I=identity(n)
        weights=2.**(-np.arange(1,n+1))
        weights/=sum(weights)
        energy=np.arange(n,dtype=float)
        root=np.sqrt(1+energy**2)

        def density(target):
            B=np.zeros((n,n))
            r=np.zeros_like(B)
            for j in range(0,n,2):
                c=target/3 if j==n-2 else 0.
                d=math.sqrt(1-c*c)
                block=np.array([[c,d],[d,-c]])
                B[j:j+2,j:j+2]=block
                r[j:j+2,j:j+2]=((weights[j]+weights[j+1])*identity(2)
                               +(weights[j]-weights[j+1])*block)/2
            close(mm(B,B),I)
            close(B[0,0],0)
            close(np.trace(r),1.)
            val,vec=np.linalg.eigh(r)
            close(val[::-1]/weights,1.,1e-10)
            sign=np.tile([1.,-1.],n//2)
            read=mm(vec[:,::-1]*sign,adj(vec[:,::-1]))
            close(B,read)
            return r,3*read[-2,-2]

        a,x=density(0.)
        b,y=density(.5)
        gap=abs(y-x)
        close(gap,.5)
        diff=b-a
        close(diff[:-2],0.)
        trace_norm=sum(abs(np.linalg.eigvalsh(diff)))
        relative=sum(abs(np.linalg.eigvalsh(root[:,None]*diff*root)))
        limit=float(np.dot(root[-2:]**2,np.diag(a+b)[-2:]))
        require(0<trace_norm<=relative<=limit)
        if rows:
            require(relative<rows[-1][3])
        rows.append([2*prefix,n,trace_norm,relative,limit,gap])
    table("density_tail","common_prefix dimension trace_error weighted_error weighted_tail_norm_bound output_gap",
          rows,"Sign readout of a simple density, disappearing weighted trace error and a fixed block change")

    # The finite pair illustrates a commutator and a multiplier. No finite
    # unitary boosts rescale its generator. Test the rescaled multiplier
    # separately on the positive continuous spectrum with law exp(-p) dp.
    o=np.array([1.,0.,0.,1.])/math.sqrt(2)
    P=dag(o)
    H=identity(4)-P
    x=np.kron([[0.,1.],[1.,0.]],identity(2))
    b=np.kron(identity(2),np.diag([1.,-1.]))
    close(bracket(x,b),0.)
    C=op(bracket(H,x))
    nodes,coeff=np.polynomial.hermite.hermgauss(48)
    rows=[]
    for L in (1,2,4,8,16,32,64,128,256):
        phase=np.pi*(-np.expm1(-1/L**2))
        g=P+np.exp(1j*phase)*H
        close(mm(g,adj(g)),identity(4))
        avg=sum(a*unitary(H,2*t/L) for a,t in zip(coeff,nodes))/np.sqrt(np.pi)
        close(avg,P+np.exp(-1/L**2)*H)
        close(unitary(identity(4)-avg, np.pi),g)
        y=act(g,x)
        change=op(y-x)
        lower=op(mm(bracket(y,b),o))/2
        close(lower,abs(np.sin(phase/2)))
        close(change,2*lower)
        bound=2*np.sqrt(np.pi)*C/L
        require(change<=bound)
        # r=2 log L, so the scaled spectral variable is L*p.
        # |exp(i*pi*(1-exp(-s^2)))+1|^2 = 4 sin^2(pi*exp(-s^2)/2).
        def f(s):
            return 4*mp.sin(mp.pi*mp.exp(-s*s)/2)**2*mp.exp(-s/L)
        integral=mp.quad(f,[0,1,3,10])/L
        remainder=mp.pi**2*mp.exp(-200)/(40*L)
        cap=mp.pi**2*mp.sqrt(mp.pi)/(2*mp.sqrt(2)*L)
        require(0<integral and integral+remainder<=cap)
        scaled=abs(np.sin(np.pi*(-np.expm1(-L**2))/2))
        rows.append([L,change,bound,lower,scaled,integral,cap])
    table("gauge_tail","scale input_error norm_bound witness rescaled_symbol scaled_l2_squared bound_squared",
          rows,"Gaussian spectral phase, finite commutator and the separately rescaled positive-spectrum integral")

    # The auxiliary clock in 3.5 can assign nonzero energy k0 to the vacuum.
    rows=[]
    G=np.array([0.,.5,1.,2.,3.,4.,8.,16.,32.,64.])
    v=random_herm(len(G),randgen(48))[:,0]
    for c,k0 in ((.5,1.),(1.,2.),(2.,3.)):
        K=G/c+k0
        for p in (2*c*k0+.125,2*c*k0+3.,2*c*k0+10.):
            left=op(v[G>=p])
            right=op(v[K>=k0+p/(2*c)])
            require(0<left<=right+1e-14)
            require(not (K<=0).any())
            rows.append([c,k0,p,k0+p/(2*c),left,right])
    table("transfer_offset","constant vacuum_energy threshold shifted_cut ray_tail comparison_tail",
          rows,"Offset of a strongly commuting auxiliary generator in the vacuum transfer estimate")


    # Proper isometries in finite dimensions require different ambient sizes.
    # Intertwine time in two degenerate shells and compare words, including
    # complex non-Hermitian products. The equal ambient type is an infinite
    # multiplicity conclusion only.
    rng = randgen(49)
    E=np.array([0.,1.,1.,2.,2.])
    large=np.array([0.,1.,1.,1.,2.,2.,2.])
    o=identity(5)[:,0]
    psi=identity(7)[:,0]
    X=[random_herm(5,rng) for _ in range(4)]
    require(np.linalg.matrix_rank(np.column_stack([o]+[a[:,0] for a in X]))==5)
    v=np.zeros((7,5),complex)
    v[0,0]=1.
    for energy in (1,2):
        v[np.ix_(np.flatnonzero(large==energy), np.flatnonzero(E==energy))]=unitary(
            random_herm(3,rng,centered=False),1.)[:,:2]
    close(mm(adj(v),v),identity(5))
    close(mm(v,o),psi)
    close(large[:,None]*v,v*E)
    Y=[mm(v,a,adj(v)) for a in X]
    hidden=identity(7)-mm(v,adj(v))
    close(np.trace(hidden),2.)
    rows=[]
    for length in range(1,13):
        diff=residual=defect=0.
        scale=0.
        for _ in range(24):
            x,y=o,psi
            for a,t in zip(rng.integers(0,4,size=length),rng.normal(size=length)):
                x=mm(move(E,t,X[a]),x)
                y=mm(move(large,t,Y[a]),y)
            diff=max(diff,abs(y[0]-x[0]))
            residual=max(residual,op(y-mm(v,x)))
            defect=max(defect,op(mm(hidden,y)))
            scale=max(scale,abs(x[0]))
        require(max(diff,residual,defect)<1e-12)
        rows.append([length,24,5,7,2,scale,diff,residual,defect])
    table("blind_words","length trials source_size output_size missing max_moment moment_error intertwining_error leakage",
          rows,"Vacuum words in a proper isometric image, finite rectangular spaces of dimensions five and seven")


def rest_propagation():
    """Affine frame, subdivision, two-tip containment, and an odd detector."""
    # Homogeneous coordinates (t, x1, x2, x3, 1).
    # Four nearby displaced boosts and six conjugated tangents.
    def generator(u, a):
        x = sy.zeros(5)
        x[0,4] = a
        for i in range(3):
            x[i+1,0] = x[0,i+1] = u[i]
        return x

    def flow(u, a, er):
        c, s = (er+1/er)/2, (er-1/er)/2
        b = sy.eye(5)
        b[0,0] = c
        for i in range(3):
            b[i+1,0] = b[0,i+1] = s*u[i]
            for j in range(3):
                b[i+1,j+1] += (c-1)*u[i]*u[j]
        shift = sy.eye(5)
        for i in range(3):
            shift[i+1,4] = a*u[i]
        return shift.inv()*b*shift

    def coords(A):
        return sy.Matrix([A[j,4] for j in range(4)] +
                         [A[i,j] for i,j in it.combinations(range(4),2)])

    rows=[]
    for n in (2,4,8,16,32,64):
        d=sy.Rational(1,n)
        x,z=(1-d**2)/(1+d**2),2*d/(1+d**2)
        require(x*x+z*z==1)
        args=[((1,0,0),2),((1,0,0),2+d),((x,z,0),2),((x,0,z),2)]
        Y=[generator(*arg) for arg in args]
        F=[flow(*arg,1+d) for arg in args]
        for i in range(4):
            require(Y[i]*F[i]==F[i]*Y[i])
            require(F[i]*flow(*args[i],1/(1+d))==sy.eye(5))
        J=Y+[Y[i]*Y[j]-Y[j]*Y[i] for i,j in it.combinations(range(4),2)]
        L=Y+[F[i]*Y[j]*F[i].inv() for i,j in it.combinations(range(4),2)]
        j=sy.Matrix.hstack(*map(coords,J))
        l=sy.Matrix.hstack(*map(coords,L))
        require(j.det()!=0 and l.det()!=0)
        vals=np.linalg.svd(np.asarray(l,dtype=float),compute_uv=False)
        rows.append([str(d),str(j.det()),str(l.det()),j.rank(),l.rank(),vals[-1],vals[0]/vals[-1]])
    table("rest_frame","cap_parameter bracket_determinant flow_determinant bracket_rank flow_rank least_singular condition",
          rows,"Exact rational ten-direction affine frame in a shrinking cap and numerical conditioning")

    rows=[]
    for r in (-5,-1,-.125,0,.125,1,5):
        # Spatial boost along axis one. Compare with the tangent in the other frame.
        t=mp.mpf(r)
        c,s=mp.cosh(t),mp.sinh(t)
        a=mp.exp(abs(t))*c+mp.mpf("0.125")
        L=mp.eye(5)
        L[0,0]=L[1,1]=c
        L[1,0]=L[0,1]=s
        for q in (-1,-.6,0,.6,1):
            G=mp.zeros(5)
            G[0,1]=G[1,0]=q
            G[0,2]=G[2,0]=mp.sqrt(1-mp.mpf(q)**2)
            G[0,4]=a
            J=L**-1*G*L
            ell=mp.norm(J[1:4,0])
            margin=J[0,4]-mp.norm(J[1:4,4])-ell
            require(abs(ell**2-(c*c-s*s*mp.mpf(q)**2))<mp.mpf("1e-50"))
            require(abs(margin-(a*mp.exp(-abs(t))-ell))<mp.mpf("1e-50") and margin>0)
            for k in (1,32,1024,32768):
                ratio=mp.cosh(t/k)**k
                require(1<=ratio<=mp.exp(t*t/(2*k))+mp.mpf("1e-53"))
                rows.append([r,q,ell,margin,k,ratio,mp.log(ratio),t*t/(2*k)])
    table("rest_moment","rapidity axial_cosine boost_size inward_margin steps excess_ratio log_ratio log_bound",
          rows,"Direct affine conjugation and the overhead that disappears on subdividing a boost")

    rows=[]
    for speed in [sy.Integer(0),sy.Rational(1,2),sy.Rational(99,100),sy.Rational(999999,1000000)]:
        eps=(1-speed)/6
        alpha=3*eps
        for L in map(sy.Integer,(1,2,100,10**5,10**9)):
            # Check all extremal sign choices, including worst transverse alignment.
            for sign in (1,-1):
                past=sy.Matrix([alpha*L,(1-alpha)/L+L,-L*speed])
                future=sy.Matrix([(1+alpha)*L,(1-alpha)/L,0])
                rotate=lambda p: sy.Matrix([p[1],p[0],p[2]])
                if sign<0:
                    past,future=rotate(future),rotate(past)
                require(min(past[0],past[1],future[0],future[1])>0)
                require(future-past==sy.Matrix([L,-L,sign*L*speed]))
                left,right=[],[]
                for i,j,k in it.product((-1,1),repeat=3):
                    p=sy.Matrix([L*(1+i*eps),(1+j*eps)/L,k*eps])
                    if sign<0:
                        p=rotate(p)
                    for out,vec in [(left,p-past),(right,future-p)]:
                        require(vec[0]>0>vec[1])
                        out.append(-vec[0]*vec[1]-vec[2]**2)
                require(min(left+right)>0)
                require(min(right if sign>0 else left)==3*eps**2)
                rows.append([speed,L,sign,str(eps),str(min(left)),str(min(right))])
    table("rest_tips","frame_speed expansion boost_sign epsilon min_past_square min_future_square",
          rows,"Exact timelike tip tests in both directions with a nearly null laboratory frame")

    rows=[]
    for n in (4,6,8,10,12,14,16):
        a=np.diag(np.sqrt(np.arange(1,n,dtype=float)),k=1)
        q=a+adj(a)
        eps=.9/op(q)
        E=np.arange(n)
        parity=np.diag((-1.)**E)
        # One odd bounded readout, its time translates and a second application.
        Y=eigfun(q,lambda t: np.sin(eps*t))
        close(gates(parity,Y),-Y,2e-14)
        close(eigfun(Y,np.arcsin),eps*q,2e-14)
        F=np.column_stack([move(E,2*math.pi*j/n,Y)[:,0] for j in range(n)])
        close(F[::2],np.zeros_like(F[::2]),2e-14)
        # Work in the energy basis as well to avoid loss of relative precision
        # for high odd levels at weak gain.
        odd=identity(n)[:,1::2]
        depth2=np.column_stack([odd]+[mm(move(E,2*math.pi*j/n,Y),odd) for j in range(n)])
        require(np.linalg.matrix_rank(depth2)==n)
        # The translated position controls generate matrix units by the simple
        # spectrum of a^* a and the nonzero nearest-neighbour links.
        q2=eigfun(move(E,math.pi/2,Y),np.arcsin)/eps
        close((q+1j*q2)/2,a,3e-14)
        close(mm(adj(a),a),np.diag(E))
        # Evaluate the same truncated oscillator with a positive path count
        # for each Taylor term. Terms through order 79 leave norm error
        # below e/81!, since the spectral size of the argument is below one.
        def position(w):
            return [(mp.sqrt(j)*w[j-1] if j else 0) +
                    (mp.sqrt(j+1)*w[j+1] if j+1<n else 0) for j in range(n)]
        w=[mp.mpf(j==0) for j in range(n)]
        y=[mp.mpf(0) for j in range(n)]
        for order in range(1,81):
            w=position(w)
            if order%2:
                scale=(-1)**(order//2)*mp.mpf(eps)**order/mp.factorial(order)
                y=[x+scale*z for x,z in zip(y,w)]
        require(all(v==0 for v in y[::2]) and (n-1)*eps**2<.81)
        for j in range(1,n,2):
            lead=mp.mpf(eps)**j/mp.sqrt(mp.factorial(j))
            rhs=(2-mp.exp(mp.mpf('.81')/(j+1)))*lead
            require(abs(y[j])-mp.e/mp.factorial(81)>rhs>0)
        precise_min_sv=mp.sqrt(n)*min(map(abs,y[1::2]))
        close(np.asarray(list(map(float,y))),Y[:,0],2e-14)
        rows.append([n,eps,op(F[::2]),n//2,np.linalg.matrix_rank(F),np.linalg.matrix_rank(depth2),
                     n//2,mp.nstr(precise_min_sv,10)])
    table("odd_columns","levels gain even_leakage odd_capacity numeric_column_rank rank_after_acting_on_odd_space analytic_column_rank smallest_positive_sv_65d",
          rows,"Parity obstruction for sine columns, with a two-quadrature algebra check in a truncated oscillator")


def responses_to_words():
    """Invert chronological real kicks with no one-column totality.

    Integer energies permit exact ordering of an arbitrary time grid modulo
    one period. Only the table of real responses enters the recursion.
    """
    rng=randgen(55)
    energies=np.array([0,1,1,1])
    base=[random_herm(4,rng,.65,centered=False) for _ in range(2)]
    for a in base:
        a[3,0]=a[0,3]=0
    close(np.array([q[3,0] for q in base]),0)
    c1=np.column_stack([identity(4)[:,0]]+[q[:,0] for q in base])
    c2=np.column_stack([c1]+[mm(q,c1) for q in base])
    require([np.linalg.matrix_rank(c) for c in (c1,c2)]==[3,4])
    N=3
    times=np.arange(N)*2*math.pi/N
    def probes(j):
        return np.asarray([move(energies,t+2*math.pi*j,a) for a in base for t in times])
    # The first slot uses [0,2pi), the next [2pi,4pi), etc.
    def chronological(p):
        v=probes(p-1)
        for j in reversed(range(p-1)):
            x=probes(j)
            v=1j*(np.einsum("aij,...jk->a...ik",x,v)-np.einsum("...ij,ajk->a...ik",v,x))
        close(v[...,0,0].imag,0)
        return v[...,0,0].real
    measured={p:chronological(p) for p in range(1,7)}
    rows=[]
    for n in range(1,7):
        labels=[int(j%3==1) for j in range(n)]
        def nested_law(slots):
            for i,z in enumerate(slots):
                if isinstance(z,tuple):
                    a,b=z
                    v=nested_law(slots[:i]+(a,b)+slots[i+1:])
                    if i==len(slots)-1:
                        return v
                    return v-nested_law(slots[:i]+(b,a)+slots[i+1:])
            p=len(slots)
            # Each slot ID appears once. Missing slots have singleton axes.
            sel=tuple(slice(labels[j]*N,(labels[j]+1)*N) for j in slots)
            dims=tuple(N if j in slots else 1 for j in range(n))
            return (measured[p][sel].transpose(np.argsort(slots)).reshape(dims)
                    / (1j**(p-1)))
        def leaves(b):
            return leaves(b[0])+leaves(b[1]) if isinstance(b,tuple) else (b,)
        def recover(slots):
            a,*tail=slots
            if not tail:
                return nested_law((a,))
            low=nested_law((a,))*recover(tail)
            g=sum(recover(tail[:j]+[(a,b)]+tail[j+1:]) for j,b in enumerate(tail))
            # A common shift of the whole first block has frequencies -1,0,1.
            axes=leaves(a)
            return low+sum(np.exp(1j*t)*np.roll(g,-j,axis=axes) for j,t in enumerate(times))/N
        predicted=recover(list(range(n)))
        direct=probes(0).reshape(2,N,4,4)
        result=identity(4)
        for label in labels:
            result=np.einsum("...ij,ajk->...aik",result,direct[label])
        true=result[...,0,0]
        error=np.max(abs(predicted-true))
        close(predicted,true,1e-12)
        rows.append([n,n-1,3,4,measured[n].size,true.size,np.max(abs(true)),f"{error:.4g}"])
    table("response_words","length kick_order depth1_rank depth2_rank measured_entries target_words max_abs_word max_error",
          rows,"Lie-block inverse using real chronological responses on a degenerate periodic system")


def compression_error():
    rows=[]
    # Verify the sharp constant at fixed length and failure of a uniform one.
    for s in [2,3,5,8,16,32,128,512,4096]:
        for kind in ["small","long"]:
            theta = 1e-5/s if kind=="small" else math.pi/s
            if kind=="long" and s==2:
                continue
            c,d = math.cos(theta),math.sin(theta)
            pair=[np.array([[c,sg*d],[sg*d,-c]]) for sg in (1,-1)]
            col=np.array([1.,0.])
            for a in pair:
                close(mm(a,a),identity(2))
                close(d**2,1-a[0,0]**2)
            for j in range(s):
                col=mm(pair[j%2],col)
            # Compare a matrix product with analytic and high-precision values.
            close(col[0],math.cos(s*theta),3e-12)
            fine=mp.mpf(theta)
            estimate=mp.cos(fine)**s
            exact=mp.cos(s*fine)
            error=abs(exact-estimate)
            bound=math.comb(s,2)*mp.sin(fine)**2
            require(error <= min(bound,mp.mpf(2))+mp.mpf("1e-61"))
            if kind=="small":
                require(abs(error/bound-1)<mp.mpf("1e-10"))
            close(c**s,estimate,2e-12)
            rows.append([kind,s,d,exact,estimate,error,min(2,bound),error/bound])
    table("compression_error","regime middle_length leakage exact compressed error bound fraction_of_quadratic",
          rows,"Quadratic leakage coefficient, off-diagonal norm identity and loss at long words")


def reference_design(tau=None):
    # A fixed entire reflection. Reference-word depth two, no target stored.
    e = identity(5,dtype=complex)
    E = np.array([0.,1.,1.,2.,2.])
    t=1/math.sqrt(2) if tau is None else tau
    c=t if tau is None else math.sqrt(1-t*t)
    f,h=c*e[1]+t*e[3],t*e[1]-c*e[3]
    g,k=(e[2]+e[4])/math.sqrt(2),(e[2]-e[4])/math.sqrt(2)
    swing=lambda u,v:np.outer(u,v.conj())+np.outer(v,u.conj())
    D=swing(e[0],f)+swing(h,g)+dag(k)
    close(mm(D,D),e)
    times=2*math.pi*np.arange(5)/5
    A=[move(E,t,D) for t in times]
    short=np.column_stack([e[0]]+[a[:,0] for a in A])
    full=np.column_stack([short]+[mm(a,short) for a in A])
    require((np.linalg.matrix_rank(short),np.linalg.matrix_rank(full))==(3,5))
    # Real orthonormal basis of Hermitian unknowns, including the mean.
    basis=np.asarray([dag(v) for v in e]+[swing(u,c*v)/math.sqrt(2)
            for u,v in it.combinations(e,2) for c in (1,1j)])
    close(np.einsum("pij,qji->pq",basis,basis),identity(25))
    rng=randgen(58)
    target=random_herm(5,rng,.72,centered=False)
    weights=np.einsum("pij,ji->p",basis,target).real
    close(np.einsum("p,pij->ij",weights,basis),target)
    rows=[]
    design=[]
    truth=[]
    # Fix the unknown's phase time at zero modulo 2pi. Add one full period
    # per slot to make every measurement chronological in the laboratory.
    for order in range(5):
        for u in range(order+1):
            for waiting in it.product(range(5),repeat=order):
                seq=[A[j] for j in waiting]
                early=dag(e[0])
                for a in seq[:u]:
                    early=1j*bracket(early,a)
                if u<order:
                    read=seq[-1]
                    for a in reversed(seq[u:-1]):
                        read=1j*bracket(a,read)
                    early=1j*bracket(read,early)
                # Independent direct chronological derivative on the test target.
                seq.insert(u,target)
                direct=seq[-1]
                for a in reversed(seq[:-1]):
                    direct=1j*bracket(a,direct)
                row=np.einsum("pij,ji->p",basis,early)
                close(row.imag,0)
                design.append(row.real)
                truth.append(real(direct[0,0]))
        R=np.asarray(design)
        y=np.asarray(truth)
        close(mm(R,weights),y)
        s=np.linalg.svd(R,compute_uv=False)
        rank=int(np.count_nonzero(s>1e-10))
        layers = [1,2,2]
        expected = sum(v*w for i,v in enumerate(layers) for j,w in enumerate(layers)
                       if i+j<=order)
        require(rank==expected and len(y)==sum((j+1)*5**j for j in range(order+1)))
        proj=np.max(abs(R[:,2])) # Unknown projection onto the missed e[2].
        fit=np.linalg.lstsq(R,y,rcond=1e-10)[0]
        error=op(fit-weights)
        if order<4:
            require(rank<25 and proj<1e-12)
        else:
            require(rank==25 and proj>0 and error<1e-6)
            require(proj<=32*t*t+1e-12)
        rows.append([order,len(y),rank,25-rank,s[rank-1],s[0]/s[rank-1],proj,f"{error:.4g}"])
    if tau is not None:
        return [tau,rank,s[-1],s[0]/s[-1],proj,32*t*t,proj/(t*t),f"{error:.4g}"]
    table("fixed_reference","order records rank nullity smallest_nonzero_sv condition_visible max_hidden_signal target_error",
          rows,"Single fixed reflection, one unknown slot and the sharp fourth-order inverse")

    # Two fixed waits using calibrated ground-to-vector probes. Include a
    # diagonal and a nondiagonal extremizer of the operator-norm interval.
    E=np.array([0,1.,1.,1.4,1.7,2.,2.])
    e=identity(len(E),dtype=complex)
    left,right=.317,.463
    L=np.diag(np.exp(-1j*E*left))[1:,1:]
    V=np.diag(np.exp(1j*E*right))[1:,1:]
    unknown=[.24*swing(e[0],e[1])+.41*dag(v) for v in (e[1],e[2])]
    unknown+=[dag(e[6]),.43*e]
    unknown+=[random_herm(len(E),rng,.83,centered=False) for _ in range(6)]
    rows=[]
    for j,x in enumerate(unknown):
        mean=real(x[0,0])
        z=x-mean*e
        p,q=z[1:,0],z[1:,1:]
        A=[move(E,-left,swing(e[0],v)) for v in e[1:]]
        B=[move(E,-left,swing(e[0],1j*v)) for v in e[1:]]
        C=[move(E,right,swing(e[0],v)) for v in e[1:]]
        col=np.array([(response(b,x)-1j*response(a,x))/2 for a,b in zip(A,B)])
        block=np.array([[-(nested(a,x,c)+1j*nested(b,x,c))/2 for c in C] for a,b in zip(A,B)])
        y=mean*e
        y[1:,0]=mm(L,col)
        y[0,1:]=y[1:,0].conj()
        y[1:,1:]+=mm(L,block,adj(V))
        close(y,x)
        r,s=op(p),op(q)
        upper=.5*(s+math.hypot(s,2*r))
        require(max(r,s)-1e-12<=op(z)<=upper+1e-12)
        if j in (0,1):
            close(op(z),upper if j==0 else max(r,s))
        # At the extremizing sphere vectors use the responses themselves.
        def ctrl(v,t):
            return move(E,t,swing(e[0],np.r_[0,v]))
        if r>1e-12:
            close(abs(response(ctrl(mm(adj(L),1j*p/r),-left),x))/2,r)
        if s>1e-12:
            U,_,W=np.linalg.svd(q)
            a=ctrl(mm(adj(L),U[:,0]),-left)
            c=ctrl(mm(adj(V),adj(W)[:,0]),right)
            close(abs(nested(a,x,c))/2,s)
        rows.append([j,left,right,mean,r,s,op(z),max(r,s),upper,f"{op(x-y):.4g}"])
    table("reference_waits","sample earlier_wait later_wait mean r s norm_centered lower upper error",
          rows,"Two fixed waits, off-diagonal controls and both extremal norm budgets")


def reference_condition():
    rows=[reference_design(2.**(-q)) for q in range(1,11)]
    require(rows[-1][3]>50000 and rows[-1][4]<1e-5)
    table("reference_condition","coupling rank min_sv condition max_hidden_signal upper scaled_signal target_error",
          rows,"Vanishing reference coupling, full rank and a quadratic signal obstruction")


def long_pattern():
    # Two energy cells, Fourier basis labelled by (cell, integer), plus None for
    # the vacuum. Integer time shifts are exact even at very large addresses.
    vacuum = {None:1.}
    def f(n):
        return {(0,n):1.}
    def shift(x, j):
        return {None if v is None else (v[0],v[1]+j):a for v,a in x.items()}
    def plus(*xs):
        out = {}
        for a,x in xs:
            for k,t in x.items():
                out[k] = out.get(k,0)+a*t
        return {k:v for k,v in out.items() if v!=0}
    def pairing(x,y):
        return sum(np.conj(a)*y.get(k,0) for k,a in x.items())
    def scaled(a,x):
        return plus((a,x))
    def check(x,y,tol=2e-12):
        d = plus((1,x),(-1,y))
        require(max(map(abs,d.values()),default=0.)<tol,"sparse Fourier identity")
    def outer(x,y):
        return {(i,j):a*np.conj(b) for i,a in x.items() for j,b in y.items()}
    def proj(x):
        return outer(x,x)
    # Store the disjoint rank-one changes from the identity.
    changes = []
    used = set()
    def reserve(z):
        require(used.isdisjoint(z))
        used.update(z)
    def swap(x,y):
        close(pairing(x,x),1)
        close(pairing(y,y),1)
        reserve(x)
        reserve(y)
        changes.append(plus((1,x),(-1,y)))
    swap(vacuum,f(0))
    requests = []
    def assign(g,mode,label):
        # Each new index is an affine function of the integer scale. One
        # previous index excludes at most one scale per affine function.
        mult=[-13,-15,-6,-8,-7,2,-2]
        if mode=="v":
            mult.extend((19,17,9,7))
        S = len(mult)+3*len(g)
        req = len(requests)+1
        t = req
        while True:
            keys=[(0,t*j) for j in mult]+[(cell,k+t*j) for cell,k in g for j in (-1,-3,5)]
            if len(set(keys))==S and used.isdisjoint(keys):
                break
            t+=1
        require(t<=req+S*(len(used)-1)+S*(S-1)//2 and t<=290*req)
        for n in (-13,-15,-6,-8):
            reserve(f(t*n))
        if mode=="q":
            swap(f(-7*t),shift(g,5*t))
            swap(f(2*t),shift(g,-t))
            swap(f(-2*t),scaled(-1,shift(g,-3*t)))
        else:
            swap(f(-7*t),scaled(-1j,shift(g,5*t)))
            swap(f(2*t),f(19*t))
            swap(f(-2*t),f(17*t))
            swap(shift(g,-t),f(9*t))
            swap(shift(g,-3*t),scaled(1j,f(7*t)))
        requests.append((label,mode,t,g))
        return t

    basis = [f(0),f(1),f(-2),{(1,0):1.}]
    root = 1/math.sqrt(2)
    addr = {}
    for i,e in enumerate(basis):
        for phase,unit in enumerate((1,1j)):
            label = f"{i}{phase}"
            addr[label] = assign(scaled(unit,e),"q","q"+label)
            assign(scaled(unit,e),"v","v"+label)
    for (i,e),(j,h) in it.combinations(enumerate(basis),2):
        for phase,unit in enumerate((1,1j)):
            assign(plus((root,e),(unit*root,h)),"q",f"pair{i}{j}{phase}")
    # Correct the cross term in each of eight signed pulse measurements.
    for label,t in addr.items():
        for sign in (1,-1):
            assign(plus((root,f(-12*t)),(sign*root,f(-5*t))),"q",f"fix{label}{sign}")
    for _ in range(3):
        assign(f(0),"v","drift"+str(_))
    def transform(x):
        terms = [(-pairing(d,x),d) for d in changes if not x.keys().isdisjoint(d)]
        return plus((1,x),*terms)
    drift=0.
    drift_scale=1
    def evolve(x,t):
        q=np.exp(1j*drift*(t//drift_scale)) if drift else 1
        return {i:v if i is None else q*v for i,v in shift(x,t).items()}
    def pulse(x,t):
        return evolve(transform(evolve(x,-t)),t)
    def kick(x,t,theta):
        return plus((math.cos(theta),x),(-1j*math.sin(theta),pulse(x,t)))
    # A row is a finite-support trace functional on the untruncated space.
    def derivative(events):
        terms=[(1,[events[-1]])]
        for event in reversed(events[:-1]):
            terms=[z for w,l in terms for z in [(1j*w,[event]+l),(-1j*w,l+[event])]]
        answer=[]
        for w,l in terms:
            j=l.index(None)
            left=right=vacuum
            for a in l[:j]:
                left=pulse(left,a)
            for a in reversed(l[j+1:]):
                right=pulse(right,a)
            answer.append((w,outer(right,left)))
        return plus(*answer)
    names = [None]+[next(iter(e)) for e in basis]
    for t in addr.values():
        names.extend([(0,-12*t),(0,-5*t)])
    rng=randgen(61)
    target=random_herm(len(names),rng,.8,centered=False)
    coords={z:i for i,z in enumerate(names)}
    def measure(h):
        return real(sum(val*target[coords[j],coords[i]] for (i,j),val in h.items()
                         if i in coords and j in coords))
    def crop(h):
        return np.asarray([[h.get((i,j),0) for j in names[:5]] for i in names[:5]])
    check(transform(vacuum),f(0))
    for x in [vacuum]+basis+[f(7),f(-13),f(999)]:
        check(transform(transform(x)),x)
    rows=[]
    patterns=[]
    observables=[]
    signed={}
    diagonal={}
    for label,mode,t,g in requests:
        a,b=-12*t,-5*t
        w = pulse(pulse(vacuum,a),b)
        check(w,g if mode=="q" else scaled(-1j,g))
        h=derivative([a,b,None,t,3*t])
        ideal = (plus((4,proj(g)),(-4,proj(vacuum))) if mode=="q" else
                 plus((2,outer(g,vacuum)),(2,outer(vacuum,g))))
        check(h,ideal)
        first=derivative([a,b,None])
        terms=[]
        for p,q in it.product((1,-1),repeat=2):
            v=kick(kick(vacuum,a,p*math.pi/4),b,q*math.pi/4)
            close(pairing(v,v),1)
            terms.append((p*q,proj(v)))
        signed[label]=plus(*terms)
        check(signed[label],first)
        full=kick(kick(vacuum,a,math.pi/2),b,math.pi/2)
        diagonal[label]=proj(full)
        check(diagonal[label],proj(g))
        if label.startswith(("q","pair","v")) and not (label.startswith("q") and label[-1]=="1"):
            patterns.append(h)
        if label.startswith("pair") or (label.startswith("q") and label[-1]=="0"):
            observables.append(diagonal[label])
        err=max(map(abs,plus((1,h),(-1,ideal)).values()),default=0.)
        rows.append([label,mode,t,len(str(t)),measure(h),measure(first),
                     measure(diagonal[label]),f"{err:.3g}"])
    for label,t in addr.items():
        diff=plus((1,diagonal["fix"+label+"1"]),(-1,diagonal["fix"+label+"-1"]),
                  (-1,signed["q"+label]))
        g=scaled((1,1j)[int(label[1])],basis[int(label[0])])
        check(diff,plus((1,outer(g,vacuum)),(1,outer(vacuum,g))))
        observables.append(diff)
    table("long_pattern","request row scale digits fourth signed_sum two_kick row_error",rows,
          "One preassigned reflection, exact Fourier shifts and the two calibrated fourth-order rows")

    # Two independent real linear inversions. The extra matrix elements of the
    # target would contaminate an uncorrected signed sum.
    E=identity(5,dtype=complex)
    herm=[dag(v) for v in E]+[root*(np.outer(u,(c*v).conj())+np.outer(c*v,u.conj()))
            for u,v in it.combinations(E,2) for c in (1,1j)]
    out=[]
    for name,H in (("fourth",patterns),("two_kicks",observables)):
        D=np.asarray([dag(E[0])]+[crop(h) for h in H])
        M=np.einsum("aij,bji->ab",D,np.asarray(herm))
        close(M.imag,0)
        y=np.asarray([measure(proj(vacuum))]+[measure(h) for h in H])
        close(y,np.einsum("aij,ji->a",D,target[:5,:5]).real)
        z,_,rank,sv=np.linalg.lstsq(M.real,y,rcond=1e-12)
        xhat=np.einsum("a,aij->ij",z,np.asarray(herm))
        require(rank==len(D)==25)
        close(xhat,target[:5,:5])
        out.append([name,len(D),rank,sv[-1],sv[0]/sv[-1],f"{op(xhat-target[:5,:5]):.5g}"])
    table("long_rank","protocol rows rank min_sv condition reconstruction_error",out,
          "Rank and inversion on a five-level corner using the independent binary reference")

    out=[]
    for label,mode,t,g in requests:
        if label not in ("v00","drift0","drift1","drift2"):
            continue
        drift_scale=t
        for fraction in (0,.25,.5,.75,1.):
            drift=math.pi*fraction/12
            h=derivative([-12*t,-5*t,None,t,3*t])
            v=real(h.get((None,(0,0)),0)+h.get(((0,0),None),0))
            close(v,4*math.cos(12*drift))
            out.append([label,t,f"{drift/t:.12g}",fraction,v,abs(4-v)])
    table("long_drift","request scale shift angle_over_pi fourth change",out,
          "A positive spectral shift at increasing waits reverses the fourth-order signal")


def scale_budget():
    # Nested list of matrix entries and a single growing Fourier schedule.
    # The additional dependent readout corrections in long_pattern have a
    # separate schedule. Here only the fourth-order scalar measurements enter.
    rng=randgen(64)
    modes=[(j%2,(0 if j<2 else int(rng.integers(-10**6,10**6))))
           for j in range(32)]
    require(len(set(modes))==len(modes))
    used={(0,0)}
    scales=[]
    def send(points,mode):
        coeff=[-13,-15,-6,-8,-7,2,-2]
        if mode=="v":
            coeff += [19,17,9,7]
        slot=len(scales)+1
        bank=[(0,j,0) for j in coeff]+[(c,j,q) for c,q in points for j in (5,-1,-3)]
        S=len(bank)
        top=slot+S*len(used)+S*(S-1)//2
        require(top<=290*slot)
        for t in range(slot,top+1):
            out={(c,j*t+q) for c,j,q in bank}
            if len(out)==S and used.isdisjoint(out):
                used.update(out)
                scales.append(t)
                return
        raise ArithmeticError("schedule bound")
    rows=[]
    for n,v in enumerate(modes,1):
        send([v],"q")
        for r in range(2):
            send([v],"v")
        for w in modes[:n-1]:
            for r in range(2):
                send([w,v],"q")
        J=n*(n+2)
        require(len(scales)==len(set(scales))==J<=max(scales)<=290*J)
        K=(n*(8*n-3))**.5/4
        hidden=(n-1)/4 if n>1 else 0
        require(hidden<=K)
        # Independent norm and sampler on the constant off-diagonal witness.
        if n>1:
            block=np.ones((n,n))-identity(n)
            dirs=np.array([(.5**.5)*(a+phase*b) for a,b in it.combinations(identity(n),2)
                           for phase in (1,1j)])
            score=4*np.max(np.abs(np.einsum("ni,ij,nj->n",dirs.conj(),block,dirs)))
            close(score,4.)
            close(op(block)/score,hidden)
        rows.append([n,J,max(scales),max(scales)/J,len(used),K,hidden])
    table("long_scale","excited_dim samples max_scale scale_ratio indices error_upper error_witness",
          rows,"Greedy disjoint Fourier shifts, matrix dimension and finite conditioning")


def spectral_controls():
    # Pointwise nondecay can coexist with the averaged decay used in 4.33.
    # The law is the distribution of 1+2pi times the random ternary Cantor sum.
    rows=[]
    constant=float(mp.fprod(mp.cos(2*mp.pi/(3**j))**2 for j in range(1,90)))
    for k in range(0,10):
        N=3**k
        J=k+18
        qs=np.arange(1,N+1,dtype=np.int64)
        v=np.ones(N)
        for j in range(1,J+1):
            # Reduce the integer phase before converting to floating point.
            v*=np.cos((qs % (3**j))*(2*math.pi/3**j))**2
        bound=(2*math.pi*N)**2/(8*9**J)
        close(v[-1],constant,3e-15)
        require(bound<5e-17)
        # Independent doubling by ternary digits for the first four scales.
        if k<=3:
            t=np.array([0.])
            for j in range(1,11):
                t=np.r_[t,t+2/3**j]
            early=np.abs(np.mean(np.exp(2j*math.pi*np.outer(qs,t)),axis=1))**2
            require(max(abs(early-v))<=(2*math.pi*N)**2/(8*9**10)+1e-13)
        rows.append([N,J,v[-1],v.mean(),f"{bound:.5g}"])
    require(rows[-1][3]<.002 and constant>.1)
    table("continuous_spectrum","modes factors last_square cesaro omitted_tail_bound",rows,
          "Continuous singular spectral law, nondecaying subsequence and mean-square decay")

    # Finite block and pulse identities. No finite system simulates the continuous sector.
    rows=[]
    rng=randgen(66)
    for n in range(1,10):
        d=1+3*n
        Id=identity(d,dtype=complex)
        idx=np.arange(d)
        groups=list(np.split(idx[1:],3))
        Z=random_herm(d,rng,.82,centered=False)
        probe=np.r_[0,groups[1],groups[2]]
        assembled=np.zeros_like(Z)
        seen=np.zeros((d,d),dtype=bool)
        largest=0
        for k in (0,1,2):
            p=idx.copy()
            if k:
                p[groups[k]],p[groups[0]]=groups[0],groups[k]
            perm=Id[:,p]
            close(mm(perm,perm),Id)
            block=act(perm,Z)[np.ix_(probe,probe)]
            largest=max(largest,op(block))
            loc=np.ix_(p[probe],p[probe])
            seen[loc]=True
            assembled[loc]=block
        require(seen.all() and op(assembled-Z)<1e-12 and op(Z)<=4*largest)
        actual=expanded=Z
        for _ in range(3):
            # Random reflection with both binary outcomes.
            D=random_herm(d,rng,.72,centered=False)
            U=unitary(D,1.07)
            R=act(U,np.diag([(-1.)**l for l in range(d)]))
            t=rng.uniform(-math.pi,math.pi)
            actual=act(unitary(R,t),actual)
            B=bracket(R,expanded)
            expanded=expanded+0.5j*math.sin(2*t)*B-.5*math.sin(t)**2*bracket(R,B)
        close(actual,expanded)
        rows.append([n,d,op(Z),largest,op(Z)/largest,f"{op(assembled-Z):.5g}",f"{op(actual-expanded):.5g}"])
    table("spectral_blocks","part overall norm max_compression ratio assembly_error pulse_error",
          rows,"Three pair compressions after exchanges and three finite kicks through order six")


def clock_adjustment():
    # Spectral samples in one massive complex scalar. Mass 2 and charge step 1.
    # E_q is a representative energy just above threshold. The phase norm is
    # independent of it. scaled_threshold uses the actual infimum 2*abs(q).
    # At fixed maximum particle number N the charge eigenvalues span -N,...,N.
    rows=[]
    for k in range(12):
        N=2**k
        q=np.arange(-N,N+1,dtype=np.int64)
        a=math.pi
        b=math.sqrt(2)*a
        h=math.pi/(2*N)
        values=[]
        for t in (a,b,h):
            # Discrepancy using antiunitary reversal of integer charge.
            energy=2*np.abs(q)+.1*q**2/(1+q**2)
            wave=np.exp(1j*(energy+q)*t)
            error=np.abs(wave[::-1].conj()-wave.conj())
            ideal=2*np.abs(np.sin(t*q))
            close(error,ideal,2e-11)
            require(np.all(error <= np.minimum(2,2*t*energy)+2e-11))
            if k<=3:
                timing=np.diag(wave)
                flip=identity(len(q))[::-1,:]
                close(op(mm(flip,timing.conj(),flip)-adj(timing)),max(ideal))
            values.append(max(ideal))
        close(values[0],0,3e-12)
        close(values[2],2)
        j=int(np.argmax(np.abs(np.sin(b*np.arange(N+1)))))
        alt=2*abs(mp.sin(mp.pi*mp.sqrt(2)*j))
        close(alt,values[1],1e-11)
        rows.append([N,0,j,values[1],mp.nstr(2-alt,10),h,values[2],2*N*h])
    require(rows[-1][3]>1.99999)
    table("charge_clock","qmax first_exact second_mode second_max second_deficit fast_time fast_max scaled_threshold",
          rows,"First clock alias, incommensurable comparison and short-time energy cost")

    # Continuous band [2,3]. Work on its reducing summand, not in the global resolvent.
    a=mp.mpf(2)
    def residual(d):
        # Independent quadrature of integral_0^1 dx/(d+x), x=d*sinh(u).
        top=mp.asinh(1/d)
        return mp.quad(lambda u: mp.cosh(u)/(1+mp.sinh(u)),[0,min(top,2),top])
    def root(F,lo,hi):
        require(F(lo)<0 and F(hi)>0)
        for _ in range(235):
            mid=(lo+hi)/2
            if F(mid)<0:
                lo=mid
            else:
                hi=mid
        return (lo+hi)/2
    rows=[]
    for k in (2,4,8,16,32,48,64):
        eps=mp.mpf(1)/k
        d=1/mp.expm1(k)
        require(0<d<eps)
        for sign in (-1,1):
            e=(a-d if sign<0 else a+1+d)
            sec=mp.log(abs((a+1-e)/(a-e)))
            integ=-sign*residual(d)
            err=max(abs(1+sign*eps*sec),abs(1+sign*eps*integ))
            require(err<mp.mpf("1e-32"))
            # Eigenvector equation at representative interval points.
            for coord in (a,a+mp.mpf(".17"),a+1):
                col=1/(coord-e)
                require(abs((coord-e)*col+sign*eps*integ)<mp.mpf("1e-32"))
            rows.append([eps,sign,0,0,mp.nstr(d,14),format(float(e),".17g"),int(float(e) in (2.,3.)),
                         0,mp.nstr(err,7)])
        b=mp.mpf(".25")
        def secular(e):
            return -b/e+(1-b)*mp.log1p(1/(a-e))-k
        e0=root(secular,-eps,-b*eps/2)
        e1=root(secular,a/2,a-mp.mpf("1e-54"))
        dist=a-e1
        err=max(abs(1-eps*(-b/e+(1-b)*residual(a-e))) for e in (e0,e1))
        require(-eps<=e0<0<e1<a and err<mp.mpf("1e-24"))
        qnorm=mp.sqrt((1-b)/((a-e0)*(a+1-e0)))
        overlap=(mp.sqrt(b)/(-e0))/mp.sqrt(b/e0**2+qnorm*qnorm)
        ground=mp.sqrt(2*(1-overlap))
        require(ground<=mp.sqrt(2*(1-b)/b)*eps/a)
        rows.append([eps,-1,b,e0,mp.nstr(dist,14),format(float(e1),".17g"),int(float(e1)==2.),
                     ground,mp.nstr(err,7)])
    require(rows[-1][6]==1)
    table("embedded_line","epsilon sign vacuum_weight ground_energy band_distance raw_excited rounded_to_edge vacuum_change max_residual",
          rows,"Rank-one perturbations of a continuous band, with and without vacuum mixing")

    # A periodic clock can approximate a fixed finite list of readings.
    rng=randgen(69)
    E=np.sqrt(np.array([0,2,3,5,7,11,13,17],dtype=float))
    X=[random_herm(len(E),rng,.91,centered=False) for _ in range(4)]
    times=[-.4,0.,.2,.9]
    def product(A):
        result=identity(len(A),dtype=complex)
        for t,D in zip(times,X):
            result=mm(result,move(A,t,D))
        return result
    baseline=product(E)
    rows=[]
    for k in range(2,11):
        eta=2.**(-k)
        grid=eta*np.ceil(E/eta)
        gap=max(grid-E)
        require(np.all(grid>=E) and gap<eta and grid[0]==0)
        p=2*math.pi/eta
        first=op(baseline-product(grid))
        bound=2*sum(map(abs,times))*gap
        require(first<=bound)
        periodic=max(abs(np.exp(1j*p*grid)-1))
        close(periodic,0,1e-10)
        raw=max(abs(np.exp(1j*p*E)-1))
        require(raw>1)
        rows.append([eta,gap,first,bound,p,f"{periodic:.5g}",raw])
    table("rounded_time","step max_shift word_error bound period periodic_error old_at_period",
          rows,"Dyadic perturbation of the clock, fixed-word bound and long-time separation")


def main():
    write = sys.argv[1:]==["--write"]
    if not write and sys.argv[1:]:
        raise SystemExit("Use no option to compare, or --write to generate the CSV files.")
    print("Part VI B | Finite, symbolic and numerical checks")
    print("Python",platform.python_version(),"NumPy",np.__version__,"SymPy",sy.__version__,
          "mpmath",mp.__version__)
    print("Random streams  SeedSequence([",SEED,", group ])   decimal digits",MP_DIGITS)
    for run in (phase_group,response_loss,prediction_and_noise,dynamics,schur,tomography,
                chronological_shadow,packing,boxes,current_dimension,axis_integrals,
                scalar_probes,charts,boost_tests,warped_fock,twist,
                graded_and_transverse,cross_edges,mask_break,binary_decoder,axial_generator,word_depth,radial_and_plane,ternary,generic_window,two_windows,window_cost,
                reference_tests,rest_propagation):
        run()
    odd_warp()
    responses_to_words()
    word_depth(plateau=True)
    compression_error()
    reference_design()
    reference_condition()
    long_pattern()
    scale_budget()
    spectral_controls()
    clock_adjustment()
    digest = hashlib.sha256()
    if write:
        DATA.mkdir(exist_ok=True)
    for name,b in sorted(files.items()):
        p = DATA/name
        if write:
            p.write_bytes(b)
        require(p.read_bytes()==b,"CSV contents differ for "+name)
        digest.update(name.encode("ascii")+b"\0"+b)
    require(set(files)=={f.name for f in DATA.glob("*.csv")},"unexpected CSV file")
    print("CSV SHA-256 over sorted name, NUL and bytes",digest.hexdigest())
    print("PASS ",len(files),"groups,",sum(n for _,n in counts),"data rows")
    print("Scope  These checks do not establish analytic continuation, von Neumann closure,")
    print("       localization, continuum transport or the applicability of external results.")


if __name__ == "__main__":
    main()
