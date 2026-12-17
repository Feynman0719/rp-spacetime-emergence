#!/usr/bin/env python3
"""Part VI. Independent finite and symbolic checks. Run with python3 -B verify.py.
Use --write only to regenerate the distributed tables. No protected inputs are read.
Continuum hypotheses and external operator-algebraic theorems are not numerical claims.
"""
from __future__ import annotations
from argparse import ArgumentParser
from collections import Counter
import csv
from io import StringIO
from itertools import combinations_with_replacement as occupations, product
from math import comb, factorial, isqrt, sqrt
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
import sympy as sp

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
mp.mp.dps = 65


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def close(x, y, what, tol=1e-11):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError(f"{what} residual {np.max(np.abs(np.subtract(x, y)))}")


def table(name, columns, rows, write):
    s = StringIO()
    t = csv.writer(s, lineterminator="\n")
    t.writerow(columns.split())
    t.writerows(rows)
    path = DATA / name
    if write:
        DATA.mkdir(exist_ok=True)
        path.write_text(s.getvalue(), encoding="ascii")
    require(path.read_bytes() == s.getvalue().encode("ascii"), f"table differs {name}")
    print(f"  {name}   {len(rows)} rows matched")


def dec(x, places=17):
    return mp.nstr(x, places, strip_zeros=False)


def adj(x):
    return x.conj().T


def pure(x):
    return np.outer(x, x.conj())


def positive_trace(x):
    close(x, adj(x), "Hermitian excess")
    return float(np.maximum(np.linalg.eigvalsh(x), 0).sum())


def marginal(x, v):
    # The first, visible matrix algebra acts on C^v.
    n, m = x.shape
    require(n == m and n % v == 0, "partial trace shape")
    return np.trace(x.reshape(v, n // v, v, n // v), axis1=0, axis2=2)


def orbit_projector(omega, v):
    # Use every matrix unit of the visible algebra and a rank-revealing SVD.
    a = np.eye(v, dtype=complex)
    units = [np.kron(np.outer(i, j), np.eye(len(omega) // v)) for i in a for j in a]
    columns = np.column_stack([unit @ omega for unit in units])
    u, s, _ = np.linalg.svd(columns, full_matrices=False)
    span = u[:, s > 1e-10]
    return np.einsum("ij,kj->ik", span, span.conj()), span.shape[1], units


def response_tests(write):
    print("[1] Exterior effects, visible spaces and failure of single-factor tests")
    rows = []
    for label, v, d, h in [("scalar_only", 1, 1, 4), ("cyclic", 2, 2, 1),
                             ("product", 2, 2, 3)]:
        # H = visible (V) x entangled partner (D) x hidden (H).
        p = [1.] if d == 1 else [.75, .25]
        omega = np.zeros(v*d*h, complex)
        for j, weight in enumerate(p):
            omega[j*(d+1)*h] = sqrt(weight)
        n = len(omega)
        state = np.eye(n)/n
        e, rank, units = orbit_projector(omega, v)
        expected = np.kron(np.eye(v*d), pure(np.eye(h)[0]))
        close(e, expected, "independent support computation")
        close(e @ omega, omega, "vacuum in orbit")
        miss = np.eye(n)-e
        for a in units:
            close(miss @ a, a @ miss, "missing projection commutation")
        rho, vac = marginal(state, v), marginal(pure(omega), v)
        q = np.trace(miss @ state).real
        qstar = 1-1/n
        require((q < qstar - 1.e-9) == (rank > 1), "nontriviality threshold")
        values = []
        for t in [1, 2, 4, 64]:
            # Optimal binary test on all exterior effects by eigenvalue decomposition.
            x = rho-t*vac
            top = positive_trace(x)
            lam, basis = np.linalg.eigh(x)
            b = basis[:, lam > 0]
            witness = np.kron(np.eye(v), b @ adj(b))
            close(np.trace((state - t*pure(omega)) @ witness), top, "attained excess")
            require(top >= q-1.e-12, "missing mass lower bound")
            values.append(top)
        require(all(y <= x+1.e-12 for x, y in zip(values, values[1:])), "monotonicity")
        close(values[-1], q, "large penalty")
        # Sharp Gram certificate in this commuting example via a trace-class majorant.
        t = 4
        r = miss @ state @ miss
        reduced = marginal(t*pure(omega)+r-state, v)
        require(np.linalg.eigvalsh(reduced).min() >= -1.e-12, "full Gram domination")
        close(np.trace(r), q, "certificate cost")
        rows.append([label, n, rank] + [f"{x:.12f}" for x in [qstar, q]+values])
    table("exterior.csv", "example dim orbit q_star q L1 L2 L4 L64", rows, write)

    # Coherent spectator. The t=1 excess is the square root of the missed mass.
    for p in [.2, .5, .7, 1.]:
        u = np.array([sqrt(1-p), 1j*sqrt(p)])
        w = np.array([1., 0.])
        for t in [1., 2., 11., 257., 10001.]:
            top = positive_trace(pure(u) - t*pure(w))
            exact = 2*t*p / (sqrt((t-1)**2 + 4*t*p) + (t-1))
            close(top, exact, "coherent excess")
            require(p-1e-12 <= top <= sqrt(p)+1.e-12, "joint tail interval")
        close(positive_trace(pure(u)-pure(w)), sqrt(p), "square root endpoint")
    # The Bell vacuum is faithful on either opposite factor separately. Their join is full.
    bell = np.array([1., 0., 0., 1.])/sqrt(2)
    half = np.eye(4)/4
    close(marginal(pure(bell), 2), marginal(half, 2), "single factor")
    close(positive_trace(half-64*pure(bell)), .75, "joint exterior")
    # Neumann inversion at noncommuting polynomial input and an actual finite tail.
    p = np.array([[0.6, .2j], [-.4, .1]], complex)
    bound = 1.4
    r = bound**2/(1+bound**2)
    identity = np.eye(2)
    c = adj(p) @ p
    d = (bound**2 * identity-c)/(1+bound**2)
    exact = identity-np.linalg.inv(identity+c)
    state = .7*pure(np.array([1, 1j])/sqrt(2))+.3*np.diag([0, 1])
    partial = state-.3*np.diag([0, 1])
    vac = np.diag([1, 0])
    for n in [0, 2, 4, 16, 48]:
        approx = identity-sum(np.linalg.matrix_power(d, k) for k in range(n+1))/(1+bound**2)
        require(np.linalg.norm(exact-approx, 2) <= r**(n+1)+1.e-13, "series remainder")
        for t in [1., 3., 7.]:
            err = abs(np.trace((state-t*vac)@exact-(partial-t*vac)@approx))
            require(err <= (1+t)*r**(n+1)+.3+1.e-13, "word error")
    print("  Orbit SVD, partial traces, coherent tail, two-factor trap and error bound passed.")


def little_group_tests():
    print("[2] Massless little group, feature tests and two-particle obstruction")
    # E(2) action in polar coordinates. Check composition on independent Fourier modes.
    R = lambda a: np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    a, b = np.array([.3, -.6]), np.array([-.2, .7])
    phi, psi = .215, -.92
    theta = np.linspace(0., 2*np.pi, 257, endpoint=False)
    n = lambda t: np.stack([np.cos(t), np.sin(t)])
    for kappa in [0., .7, 2.3]:
        for h in [-2, 0, 3]:
            left = np.exp(1j*(kappa*(a@n(theta)+b@n(theta-phi))+h*(theta-phi-psi)))
            right = np.exp(1j*(kappa*((a+R(phi)@b)@n(theta))+h*(theta-phi-psi)))
            close(left, right, "E(2) law")
        close(np.sum((kappa*n(theta))**2, axis=0), kappa**2, "little translations radius")
    # Degree < N in cos(theta) integrates exactly over N equispaced points.
    # The integral and sum remainders are each bounded by exp(|x|)|x|^N/N!.
    N = 96
    c = [mp.cos(2*mp.pi*i/N) for i in range(N)]
    for x in [mp.mpf(0), mp.mpf(".9"), mp.mpf("3.7"), mp.mpf("8.1")]:
        avg = mp.fsum(mp.exp(1j*x*t) for t in c)/N
        exact = mp.besselj(0, x)
        err = 2*mp.exp(x)*x**N/mp.factorial(N)
        require(abs(avg-exact) < err+mp.mpf("1e-60"), "Bessel control")
        require((abs(avg-1) < mp.mpf("1e-30")) == (x == 0), "little group response")
    # Independent finite test for timelike two-particle sums in the pure massless Fock case.
    light = [(1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, -1), (2, 2, 0, 0)]
    for p, q in product(light, repeat=2):
        mink = (p[0]+q[0])**2-sum((p[j]+q[j])**2 for j in range(1, 4))
        parallel = all(p[j]*q[0] == q[j]*p[0] for j in range(1, 4))
        require((mink == 0) == parallel and mink >= 0, "mass of two null vectors")
    print("  E(2) composition, radius, J0 average and massless-pair identity passed.")
    print("  No inference of infinite-spin localization from finite angular samples.")


def phase_tests(write):
    print("[3] Two deformed exterior fields on a finite shell grid")
    # Massive unit shell. Use rational rapidity parameters along the first axis.
    # chi=exp(i t). Distinct rapidities give small nonzero differences already in n=2.
    pars = [sp.Rational(k, 16) for k in [-5, -1, 2, 7]]
    shell = [((1+t*t)/(1-t*t), 2*t/(1-t*t), sp.Integer(0)) for t in pars]
    for e, x, y in shell:
        require(e*e-x*x-y*y == 1, "unit mass")
    def phase(q, rest, axis):
        e, x, y = shell[q]
        return sum((shell[q][axis]*shell[i][0] - e*shell[i][axis] for i in rest),
                   sp.Integer(0))/5
    rows = []
    for num in [1, 2, 3, 4]:
        modes = list(range(len(shell)))
        configs = list(occupations(modes, num))
        outputs = list(product(modes, list(occupations(modes, num-1))))
        matrices = [np.zeros((len(outputs), len(configs)), complex) for _ in range(2)]
        for col, fock in enumerate(configs):
            for q, multiplicity in Counter(fock).items():
                rest = list(fock)
                rest.remove(q)
                row = outputs.index((q, tuple(rest)))
                for axis, mat in enumerate(matrices, start=1):
                    angle = phase(q, rest, axis)
                    require(abs(angle) < sp.pi, "phase branch")
                    mat[row, col] = sqrt(multiplicity)*np.exp(1j*float(angle))
        for a in matrices:
            close(np.einsum("ji,jk->ik", a.conj(), a), num*np.eye(len(configs)), "occupation normalization")
        diff = matrices[0]-matrices[1]
        sv = np.linalg.svd(diff, compute_uv=False)
        count = int(np.sum(sv > 1.e-9))
        kernel = [config for col, config in enumerate(configs) if np.linalg.norm(diff[:, col]) < 1e-9]
        require(kernel == [(q,)*num for q in modes], "finite grid null-set trap")
        require(count == len(configs)-len(modes), "rank of annihilation difference")
        if num >= 2:
            # A fourth-order moment between a common one-particle state and the vacuum.
            # Take distinct modes so the crossed/disconnected annihilation term vanishes.
            q, j = modes[0], modes[-1]
            if num == 2:
                k = outputs.index((q, (j,)))
                u = matrices[0][k] @ adj(matrices[1])[..., k]
                close(u, np.exp(1j*float(phase(q, [j], 1)-phase(q, [j], 2))), "mixed moment")
                require(abs(u-1) > .01, "fourth order visibility")
        rows.append([num, len(configs), len(outputs), count, len(kernel),
                     f"{min((x for x in sv if x>1e-9), default=0.):.10f}"])
    table("deformation.csv", "sector inputs outputs rank nullity min_positive_sv", rows, write)
    print("  Repeated momenta give exact grid null vectors. The continuum proof uses null sets.")

def geometry_tests(write):
    print("[4] Exact integer inclusion strings in realizations of dimensions 2 through 5")
    def sub(x, y):
        return tuple(a-b for a, b in zip(x, y, strict=True))
    def plus(x, y):
        return tuple(a+b for a, b in zip(x, y, strict=True))
    def by(x, factor):
        return tuple(factor*a for a in x)
    def future(x, strict=False):
        q = x[0]**2-sum(t*t for t in x[1:])
        return x[0] > 0 and q > 0 if strict else x[0] >= 0 and q >= 0
    def ordered(x, y):
        return future(sub(y, x), strict=True)
    rows = []
    for d, m in [(2, 4), (3, 3), (4, 1), (4, 2), (4, 4), (5, 2)]:
        basis = [tuple(int(i == j) for i in range(d)) for j in range(d)]
        e0 = basis[0]
        zero = by(e0, 0)
        dirs = basis[1:]+[by(basis[1], -1)]
        null = [plus(e0, u) for u in dirs]
        eta = sp.diag(1, *[-1]*(d-1))
        require(abs(sp.Matrix(null).det()) == 2, "independent directions")
        # Recover rank R from the ordinary coordinate boosts only in this comparator.
        boosts = []
        for u in dirs[:-1]:
            a, b = sp.Matrix(e0), sp.Matrix(u)
            B = a*b.T+b*a.T
            require(B.T*eta+eta*B == sp.zeros(d), "Lorentz generator")
            boosts.append(B)
        R = sp.Matrix([[sp.trace(x*y)/2 for y in boosts] for x in boosts])
        require(R == sp.eye(d-1) and 1+R.rank() == d, "common-frame comparator")
        den = 100*d*(m+1)**2
        scale = 2*den
        a0, b0 = by(e0, -4*scale), by(e0, 4*scale)
        tests = [(i, l) for i in range(d) for l in range(1, m+1)]
        x = [plus(a0, plus(by(null[i], scale), by(e0, 2*l))) for i, l in tests]
        y = [sub(b0, plus(by(null[i], scale), by(e0, 2*l))) for i, l in tests]
        require(all(ordered(c, zero) for c in x) and all(ordered(zero, c) for c in y),
                "test diamonds")
        left, right, translations = set(), set(), set()
        def bits(seq):
            return sum(int(value) << j for j, value in enumerate(seq))
        for r in product(range(m+1), repeat=d):
            # Delta=1/den. All points scaled by 2*den to avoid roots and floating signs.
            time = r[0]+r[-1]+1
            A = (time,)+tuple(time-2*t-1 for t in r[:-1])
            a, b = plus(a0, A), sub(b0, A)
            require(ordered(a, zero) and ordered(zero, b), "independent unknown tips")
            left_bits = bits(future(sub(c, a)) for c in x)
            right_bits = bits(future(sub(b, c)) for c in y)
            expected = bits(l > r[i] for i, l in tests)
            require(left_bits == right_bits == expected, "exact inclusion")
            left.add(left_bits)
            right.add(right_bits)
            # Wedge unknown scaled by 2. Build both affine inequalities geometrically.
            t = (time,)+tuple(-z for z in A[1:])
            C = 10*(m+1)
            decisions = []
            for i, l in tests:
                ref = plus(by(e0, l+C), by(dirs[i], l-C))
                dz = sub(t, ref)
                proj = sum(j*k for j, k in zip(dz, dirs[i], strict=True))
                require(proj-dz[0] > 0 and proj+dz[0] == 2*(r[i]-l)+1, "wedge slack")
                decisions.append(proj >= abs(dz[0]))
            trans = bits(decisions)
            require(trans == bits(r[i] >= l for i, l in tests), "wedge bits")
            translations.add(trans)
        require(len(left) == len(right) == len(translations) == (m+1)**d, "grid cardinality")
        # Every past tip is timelike before zero, every future tip after zero.
        # Count all concatenated strings directly, without computing a maximum.
        combined = {p+(q << len(tests)) for p, q in product(left, right)}
        require(len(combined) == (m+1)**(2*d), "two-tip cardinality")
        rows.append([d, m, den, len(tests), len(translations), 2*len(tests),
                     len(combined), 1+R.rank()])
    table("patterns.csv", "d m inverse_delta wedge_tests wedge_witnesses bounded_tests bounded_witnesses rank_plus_1",
          rows, write)
    # Quantitative stability of the half-integer thresholds.
    r, v, u = sp.symbols("r v u", real=True)
    require(sp.simplify((r+v)/(1+r*v)-v-r*(1-v*v)/(1+r*v)) == 0, "boost velocity")
    require(sp.simplify(sp.exp(u) * sp.exp(-u) - 1) == 0, "null pair boost")
    print("  Exact witness families and independent generator ranks passed. Counts are lower bounds.")


def field_tests():
    print("[5] Free spinors, scalar cell bounds and finite exterior-product identities")
    # Use a real Majorana realization. The Clifford and boost identities are symbolic.
    X, Z, Y, I = sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.eye(2)
    kron = sp.kronecker_product
    g = [kron(X, I), kron(Z, X), kron(Z, Z), kron(Z, Y)]
    one = sp.eye(4)
    for i, gi in enumerate(g):
        require(gi.H == gi, "Hermitian Clifford matrix")
        require(gi.conjugate() == (-1 if i == 3 else 1)*gi, "charge conjugation")
        for j, gj in enumerate(g):
            require(gi*gj+gj*gi == 2*int(i == j)*one, "Clifford relation")
    def h(y):
        return sum((a*b for a, b in zip(g, y, strict=True)), sp.zeros(4))
    for y in [(1, 2, -3, 2), (1, 0, 0, 0), (0, -2, 4, 0), (0, 0, 0, 3)]:
        E = sp.sqrt(sum(c*c for c in y))
        p = (one+h(y)/E)/2
        require((p*p-p).applyfunc(sp.simplify) == sp.zeros(4) and p.H == p and p.trace() == 2, "positive projector")
        require((p*g[0]*p-(y[0]/E)*p).applyfunc(sp.simplify) == sp.zeros(4), "projected velocity")
        # Half-rapidity exp(t/2) = 2. Include the shell Jacobian in the boost.
        ch, sh = sp.Rational(5, 4), sp.Rational(3, 4)
        S = ch*one+sh*g[0]
        C, D = ch**2+sh**2, 2*ch*sh
        en = C*E+D*y[0]
        pp = (one+h((C*y[0]+D*E, *y[1:]))/en)/2
        require((pp*S*p-S*p).applyfunc(sp.simplify) == sp.zeros(4), "boost covariance")
        require((E/en*p*S.H*S*p-p).applyfunc(sp.simplify) == sp.zeros(4), "boost unitarity")
        # Boundary t=i*pi. y denotes the reflected spatial variable in the integral.
        boundary = sp.I*g[0]*(-E*one+h(y))/(2*E)
        require((boundary.H*boundary-one+p).applyfunc(sp.simplify) == sp.zeros(4), "imaginary boost norm form")
    # Smooth interior approximations of the Dirichlet ground state on a unit cube.
    # Pi < 22/7, e^2>7. m*lambda <= 1 gives C'<6, t=2 gives E*lambda<25.
    require(3*sp.Rational(22, 7)**2+1 < 36, "scalar derivative quotient")
    require(sum(sp.Rational(2**i, factorial(i)) for i in range(6)) > 7, "coherent overlap")
    require(4*6*sp.Rational(49, 48) < 25, "mean energy per excitation")
    require((1+sp.Rational(6, 7)*sp.Rational(39, 64))**2 > 2, "uniform nuclear lower base")
    # Finite exact model of the dual norm inequality and even-subset counting.
    t = sp.Symbol("t")
    for n in range(1, 15):
        even = sum(comb(n, j)*t**j for j in range(0, n+1, 2))
        require(sp.expand(2*even-(1+t)**n-(1-t)**n) == 0, "even products")
        require(even.subs(t, 1) == 2**(n-1), "even length count")
    print("  Majorana matrices, real and imaginary boosts, rational cell bounds and even counts passed.")


def heat_tests(write):
    print("[6] Conformal one-particle characters and two Fock trace expansions")
    n, j, h = sp.symbols("n j h", integer=True, positive=True)
    q = sp.symbols("q", real=True)
    require(sp.simplify(sp.summation(2*j+1, (j, h, n-1))-(n**2-h**2)) == 0, "one helicity")
    tower = n**2+2*sp.summation(n**2-h**2, (h, 1, n-1))
    require(sp.expand(tower-(4*n**3-n)/3) == 0, "tower multiplicity")
    z = [q/(1-q)]
    for _ in range(3):
        z.append(sp.cancel(q*sp.diff(z[-1], q)))
    rational = [q*(1+q)/(1-q)**3, 2*q**2*(3-q)/(1-q)**3, q*(1+6*q+q**2)/(1-q)**4]
    for expr, rhs in zip([z[2], 2*(z[2]-z[0]), (4*z[3]-z[1])/3], rational, strict=True):
        require(sp.cancel(expr-rhs) == 0, "character generating function")
    names = ["scalar", "Maxwell", "integer_tower"]
    orders, first, bounds = [3, 3, 4], [1, 2, 1], [1, 2, 2]
    limits = [2*mp.zeta(4), 4*mp.zeta(4), 8*mp.zeta(5)]
    def multiplicities(k):
        return k*k, 2*(k*k-1), (4*k**3-k)//3
    for k in range(1, 64):
        temp = sum((2*i+1)*(1+2*i) for i in range(k))
        require(temp == multiplicities(k)[2], "independent spin-first tower sum")
    def chars(x):
        return (x*(1+x)/(1-x)**3, 2*x*x*(3-x)/(1-x)**3,
                x*(1+6*x+x*x)/(1-x)**4)
    last = [None]*3
    rs = []
    for divisor in [4, 8, 16, 32, 64, 128]:
        u = mp.mpf(1)/divisor
        K, J = 66*divisor, 92*divisor
        x = mp.exp(-u)
        s1, s2 = [mp.mpf(0)]*3, [mp.mpf(0)]*3
        for k in range(1, K+1):
            terms = chars(mp.exp(-k*u))
            for i, val in enumerate(terms):
                s1[i] += val/k
        for k in range(1, J+1):
            log = -mp.log1p(-mp.exp(-k*u))
            for i, b in enumerate(multiplicities(k)):
                s2[i] += b*log
        for i, label in enumerate(names):
            p = orders[i]
            tail1 = chars(x**(K+1))[i]/((K+1)*(1-x))
            ratio = x*(1+mp.mpf(1)/(J+1))**(p-1)
            require(ratio < 1, "occupation tail ratio")
            tail2 = bounds[i]*(J+1)**(p-1)*x**(J+1)/((1-x**(J+1))*(1-ratio))
            gap = abs(s1[i]-s2[i])
            require(gap <= tail1+tail2+mp.mpf("1e-48"), "Fock expansions disagree")
            require((tail1+tail2)/s1[i] < mp.mpf("1e-26"), "large truncation error")
            coeff = u**p*s1[i]
            slope = (1+mp.log(s1[i]/last[i], 2) if last[i] is not None else None)
            if divisor == 128:
                require(abs(coeff/limits[i]-1) < mp.mpf("0.0001"), "heat coefficient check")
                require(abs(slope-(p+1)) < mp.mpf("0.001"), "heat slope check")
                print(f"  {label:14s} u=1/128 scaled_log_Z={dec(coeff, 13)} "
                      f"limit={dec(limits[i], 13)} slope_plus_one={dec(slope, 10)}")
            rs.append([label, divisor, dec(first[i]*u), K, J, dec(s1[i]), dec(s2[i]),
                       dec(gap, 8), dec(tail1+tail2, 8), dec(coeff), dec(limits[i]),
                       "" if slope is None else dec(slope, 12)])
            last[i] = s1[i]
    table("heat.csv", "system inverse_u intrinsic_gap K J logZ_character logZ_occupation "
          "absolute_difference combined_tail_bound scaled_logZ leading_constant slope_plus_one", rs, write)
    series = [[mp.mpf(row[5]) for row in rs if row[0] == name] for name in names]
    plotrows = [[j]+[dec(mp.log(values[j]/values[0], 2), 12) for values in series]
                for j in range(len(series[0]))]
    table("growth.csv", "step scalar Maxwell tower", plotrows, write)
    print("  Tail estimates control truncation. Floating-point rounding is not interval-certified.")

def tower_tests(write):
    print("[7] Independent checks of energy bounds, species growth and an interacting S function")
    # R=1 inside a fixed cube, m_*=1, cell length lambda=64 beta.
    # These are analytic proxies bracketing growth up to the constants of the paper.
    # They are not estimates of the unknown prefactor of the Banach nuclear index.
    rows = []
    r = mp.sqrt((1-mp.exp(-2))/(1+mp.exp(-2)))
    logbase = mp.log((1+r*mp.exp(-mp.mpf(25)/64))/mp.sqrt(2))
    require(logbase > 0, "positive preparation lower bound")
    for power in [2, 1]:
        gamma = mp.mpf(1)/power
        const = mp.gamma(1+gamma)*2**gamma
        last = None
        for inv in [64, 128, 256, 512, 1024, 2048]:
            beta = mp.mpf(1)/inv
            count = inv//64 if power == 1 else isqrt(inv//64)
            modes = (inv//64)**3 * count
            lower = modes*logbase
            # Keep terms to beta j^power / 2 >= 24. The convex mass function
            # bounds the remaining series by a geometric tail.
            J = 48*inv if power == 1 else isqrt(48*inv)+1
            x = mp.exp(-beta/2)
            partial = mp.fsum(x**(j**power) for j in range(1,J+1))
            a = x**((J+1)**power)
            ratio = x**((J+2)**power-(J+1)**power)
            tail = a/(1-ratio)
            if power==1:
                require(abs(partial+tail-x/(1-x))<mp.mpf("1e-55"), "geometric mass tower")
            require((partial+tail)*beta**gamma <= const, "integral mass bound")
            require(tail/partial < mp.mpf("1e-9"), "species cutoff")
            norm_proxy = partial*inv**3
            scaled = lower*beta**(3+gamma)
            require(scaled > 0, "packed mass modes")
            slope = None if last is None else 1+mp.log(norm_proxy/last, 2)
            rows.append([f"1/{power}" if power > 1 else "1", inv, count, modes,
                         dec(lower), J, dec(partial), dec(tail, 8), dec(const),
                         dec(partial*beta**gamma), "" if slope is None else dec(slope, 11)])
            last = norm_proxy
    table("species.csv", "gamma inverse_beta accessible_species cell_modes log_lower_proxy cutoff "
          "mass_sum tail_bound integral_constant scaled_mass_sum upper_proxy_slope_plus_one",
          rows, write)
    def scattering(theta):
        s = mp.sinh(theta)
        return (s-mp.j/2)/(s+mp.j/2)
    require(scattering(0) == -1 and abs(scattering(1)+1) > 1, "nonconstant scattering")
    for k in range(-24, 25):
        t = mp.mpf(k)/8
        require(abs(abs(scattering(t))-1) < mp.mpf("1e-60"), "unitarity")
        require(abs(scattering(t)*scattering(-t)-1) < mp.mpf("1e-60"), "hermitian analyticity")
        require(abs(scattering(t)-scattering(mp.j*mp.pi-t)) < mp.mpf("1e-60"), "crossing")
    print("  Towers with gamma=1/2 and 1 and the 1+1 scattering function passed.")


def extra_scattering_tests(write):
    print("[8] Shell test, warped energy blocks and a nonuniform zero-phase limit")
    # In finite multiplicity each orthonormal packet with uniform weights sees
    # exactly the lost rank divided by b, including rotated multiplicity directions.
    for b in [1, 2, 3, 7, 10]:
        U = sp.eye(b)
        for j in range(1, b):
            m = sp.eye(b)
            m[j, j] = m[0, 0] = sp.Rational(3, 5)
            m[j, 0], m[0, j] = sp.Rational(4, 5), -sp.Rational(4, 5)
            U = U*m
        require(U*U.T == sp.eye(b), "packet rotation")
        for loss in range(b+1):
            D = U*sp.diag(*([1]*loss+[0]*(b-loss)))*U.T
            q = sum(x**2 for x in D)/b
            require(D*D == D and q == sp.Rational(loss, b), "lost rank")
            require(bool(q < sp.Rational(1, b)) == (loss == 0), "shell threshold")
        if b >= 2:
            # A probe confined to the first copy misses loss of the second.
            D = sp.diag(0, 1, *([0]*(b-2)))
            require(D[0, 0] == 0 and D.trace() == 1, "multiplicity trap")

    # Finite boson basis, four sectors above the vacuum, three mass-one modes.
    # The finite matrices are a separate check of signs and of the derivative,
    # not a discretization preserving wedge duality or the spectrum of the field.
    p = np.array([[1., 0., 0.], [1.25, .75, 0.], [5./3, 0., -4./3]])
    close(p[:, 0]**2-p[:, 1]**2-p[:, 2]**2, 1., "shell normalization")
    amps = np.array([.3+.4j, -.5j, sqrt(.5)])
    states = [c for n in range(5) for c in occupations(range(3), n)]
    E = np.array([sum((p[q] for q in c), np.zeros(3)) for c in states])
    keep = [i for i, c in enumerate(states) if len(c) <= 2]

    def kernel(kappa, axis):
        ann = np.zeros((len(states),)*2, complex)
        for j, occ in enumerate(states):
            for q, count in Counter(occ).items():
                v = list(occ)
                v.remove(q)
                i = states.index(tuple(v))
                # Product of separate phase factors from remaining momenta.
                ph = np.prod([np.exp(1j*kappa*(p[q, axis]*p[r, 0]-p[q, 0]*p[r, axis]))
                              for r in v], dtype=complex)
                ann[i, j] = amps[q].conjugate()*sqrt(count)*ph
        return ann + adj(ann)

    bare = kernel(0., 1)
    lam, vec = np.linalg.eigh(bare)
    rows = []
    for axis in [1, 2]:
        C = np.outer(E[:, 0], E[:, axis])-np.outer(E[:, axis], E[:, 0])
        phase = np.exp(.31j*C)
        exact = kernel(.31, axis)
        close(phase*bare, exact, "right spectral warp versus deformed field")
        # The unit-modulus Schur multiplier preserves entrywise Euclidean norm.
        cubic = np.einsum("ij,j,kj->ik", vec, lam**3, vec.conj())[:, keep]
        prev = None
        for h in [1/2, 1/4, 1/8, 1/16, 1/32, 1/64, 1/128]:
            approx = np.einsum("ij,j,kj->ik", vec, np.sin(h*lam)/h, vec.conj())
            warped = phase*approx
            close(warped, adj(warped), "warped self-adjoint approximant")
            err = np.linalg.norm((warped-exact)[:, keep])
            bound = h*h*np.linalg.norm(cubic)/6
            require(0 < err <= bound+1.e-12, "Taylor derivative bound")
            ratio = prev/err if prev is not None else None
            if ratio is not None:
                require(3.5 < ratio < 4.0001, "quadratic convergence")
            prev = err
            rows.append([axis, f"{h:.8f}", len(keep), f"{err:.10e}", f"{bound:.10e}",
                         f"{ratio:.8f}" if ratio is not None else ""])
    table("warping.csv", "axis step input_states frobenius_error taylor_bound refinement_ratio",
          rows, write)
    # Simultaneous one-particle vacuum equality and fourth-order sensitivity.
    original = bare[:, 0]
    prev = None
    for kappa in [1, .5, .25, .125, .0625, .03125, 0.]:
        first, second = kernel(kappa, 1), kernel(kappa, 2)
        close(first[:, 0], original, "common one-particle vacuum")
        close(second[:, 0], original, "common one-particle vacuum")
        mixed = np.linalg.norm(np.einsum("ij,j->i", first-second, original))**2
        if prev is not None:
            require(mixed < prev, "fourth-order detection shrinks")
        require((mixed > 1e-18) == (kappa > 0.), "nonzero record contrast")
        prev = mixed
    print("  Finite rank gaps, two warping signs, Taylor errors and fourth-order contrast passed.")


def nuclear_tests(write):
    print("[9] Actual Banach nuclear norm in the entangled matrix model")
    rows = []
    for k in [2, 3, 4, 5]:
        # Column X represents a matrix with the Hilbert-Schmidt scalar product.
        ident = np.eye(k, dtype=complex).ravel()
        vac = ident/sqrt(k)
        p0 = pure(vac)
        full = np.eye(k*k, dtype=complex)
        p1 = full-p0
        phases = [1, -1, 1j, -1j]
        # Global phase drops out, so fix the first component to one.
        vectors = [v for v in np.eye(k, dtype=complex)]
        mass = [1./(k*(k+1))]*k
        for z in product(phases, repeat=k-1):
            vectors.append(np.array([1, *z])/sqrt(k))
            mass.append(k/(k+1)/4**(k-1))
        P = np.array([pure(v).ravel() for v in vectors])
        prob = np.array(mass)
        close(np.sum(prob), 1., "normalized design")
        close(np.einsum("v,vi->i", prob, P), ident/k, "first design moment")
        close(np.einsum("v,vi,vj->ij", prob, P, P.conj()),
              (full+pure(ident))/(k*(k+1)), "second design moment")
        transition = 1./(k+1)
        def decomposition(t):
            outputs = vac+sqrt(k)*(k+1)*t*(P-ident/k)
            value = np.einsum("v,vi,vj->ij", prob, outputs, P.conj())
            cost = np.sum(prob*np.linalg.norm(outputs, axis=1))
            return value, cost
        for q in [0., transition/2, transition, .55, .8, 1.]:
            T = (p0+q*p1)/sqrt(k)
            if q <= transition:
                primal, upper = decomposition(q)
                expected = sqrt(1+(k-1)*(k+1)**2*q*q)
            else:
                a = (q-transition)/(1-transition)
                start, cost = decomposition(transition)
                # Coordinate functionals and matrix units for q=1.
                primal = (1-a)*start+a*full/sqrt(k)
                upper = (1-a)*cost+a*(k*k)/sqrt(k)
                expected = (1+(k*k-1)*q)/sqrt(k)
            close(primal, T, "primal reconstruction")
            r = min(1., (k+1)*q)
            alpha = sqrt(k)/sqrt(1+(k-1)*r*r)
            S = alpha*(p0+r*p1)
            close(alpha**2*(1+(k-1)*r*r)/k, 1., "exact dual contraction constant")
            lower = np.einsum("ij,ji->", S, T)
            close(lower, upper, "duality gap")
            close(upper, expected, "piecewise nuclear norm")
            # Compose with a vacuum injection and its left inverse for an invisible factor.
            w = np.array([1., 1j, -1.])/sqrt(3)
            embedding = np.kron(full, w[:, None])
            enlarged = np.einsum("ij,jk->ik", embedding, T)
            dual = np.einsum("ij,jk->ik", S, adj(embedding))
            value = np.einsum("ij,ji->", dual, enlarged)
            close(value, upper, "same nuclear norm after adjoining a hidden factor")
            rank = np.linalg.matrix_rank(embedding)
            require(rank == k*k < len(enlarged), "visible cyclic subspace is proper")
            rows.append([k, len(P), f"{q:.12f}", f"{upper:.12f}", f"{lower.real:.12f}",
                         f"{value.real:.12f}", f"{1+(k*k-1)*q:.12f}", rank, len(enlarged)])
    table("nuclear.csv", "k projectors q primal_upper dual_lower enlarged_dual heat_trace "
          "cyclic_dim enlarged_dim", rows, write)
    print("  Piecewise nuclear indices agree with decompositions and dual trace witnesses.")


def metric_tests(write):
    print("[10] Distances to bounded vacuum orbits and boost-strip identities")
    # Nested diagonal algebras on eight atoms and an incomparable partition.
    n = 8
    vacuum = np.sqrt(np.arange(1, n+1, dtype=float) / 36.)
    chains = [[tuple(range(start, start+size)) for start in range(0, n, size)]
              for size in [8, 4, 2, 1]]
    partitions = [*chains, [tuple(range(0, n, 2)), tuple(range(1, n, 2))]]
    positions = np.arange(n)
    probes = [*np.eye(n, dtype=complex), *(3*np.eye(n, dtype=complex)),
              *(np.exp(2j*np.pi*positions*k/n)/2 for k in range(n))]
    weights = np.arange(1, len(probes)+1, dtype=float)
    weights /= weights.sum()
    rows = []
    scores = []
    # Multiplication by a unit-ball element chooses one complex disk value per block.
    for k, partition in enumerate(partitions):
        blocks = [np.isin(positions, q)*vacuum for q in partition]
        close(sum(blocks), vacuum, "partition of unity")
        values, unsaturated = [], 0
        for probe in probes:
            nearest = np.zeros(n, complex)
            for b in blocks:
                coef = np.vdot(b, probe)/np.vdot(b, b).real
                nearest += b * (coef/max(1., abs(coef)))
                unsaturated += int(abs(coef) < 1-1e-10)
            err = probe-nearest
            # Independent optimality witness via the exact disk support function.
            sup = sum(abs(np.vdot(err, b)) for b in blocks)
            close(sup, np.vdot(err, nearest).real, "supporting plane at metric projection")
            v = np.linalg.norm(probe)-np.linalg.norm(err)
            require(-1e-12 <= v <= 1+1e-12, "unit improvement")
            hidden = np.array([1., 2j, -2.])/3
            close(np.linalg.norm(err), np.linalg.norm(np.kron(probe, hidden) -
                                                      np.kron(nearest, hidden)),
                  "unchanged distances on the cyclic representation")
            values.append(v)
        scores.append(values)
        rows.append([k, len(partition), unsaturated])
    scores = np.array(scores)
    height = scores @ weights
    pair = np.abs(scores[:, None, :]-scores[None, :, :]) @ weights
    close(np.diag(pair), 0., "reflexivity")
    close(pair, pair.T, "symmetry")
    require(np.all(pair[np.triu_indices(len(pair), 1)] > 1e-6), "probes separate example")
    for i in range(len(pair)):
        require(np.all(pair <= pair[:, i, None]+pair[i, None, :]+1e-12), "triangle")
        rows[i] += [f"{height[i]:.12f}", f"{pair[i,0]:.12f}", f"{pair[i,1]:.12f}"]
    close(pair[:4, :4], np.abs(height[:4, None]-height[None, :4]), "chain length")
    require(np.all(np.diff(height[:4]) > 0.), "strict chain")
    require(pair[1,4] > abs(height[1]-height[4])+1e-5, "incomparable partitions")
    table("metric.csv", "partition blocks interior_choices height rho_from_scalar rho_from_split",
          rows, write)

    # Compact-momentum cutoff in Lemma 7.6. The input Lorentz matrix has complex rapidity.
    s, y = sp.symbols("s y", real=True)
    def boost(z):
        c, t = (sp.exp(z)+sp.exp(-z))/2, (sp.exp(z)-sp.exp(-z))/2
        return sp.Matrix([[c, t], [t, c]])
    eq = boost(s+sp.I*y)*boost(-s) - boost(sp.I*y)
    require(all(sp.simplify(term) == 0 for term in eq), "moving wedge cancellation")
    b0 = sp.Matrix([0, -1])
    im = (boost(sp.I*y)*b0).expand(complex=True).applyfunc(sp.im)
    require(sp.simplify(im-sp.Matrix([-sp.sin(y), 0])) == sp.zeros(2, 1),
            "imaginary displacement bounded by radius")
    require(all(im.subs(y, edge) == sp.zeros(2, 1) for edge in (0, sp.pi)),
            "real strip edges")
    X = sp.Matrix([[0, 1], [1, 0]])
    center = sp.Matrix(sp.symbols("c0 c1"))
    displacement = center-boost(s)*center
    require((displacement.diff(s)+boost(s)*X*center).applyfunc(sp.simplify)
            == sp.zeros(2, 1), "boost translated to a new center")
    print("  Disk projections, independent support bounds, chain variation and strip shift passed.")


def oscillation_tests(write):
    print("[11] A polynomial species bound without a single limiting exponent")
    scale, count, rows = 4, 0, []
    low = None
    for j in range(1, 8):
        count += scale
        next_scale = scale**(j+1)
        require(scale <= count <= 2*scale and next_scale >= 2*scale, "linear envelope")
        require(next_scale//2 >= scale and next_scale//2 < next_scale, "gap sample")
        at = mp.log(count)/mp.log(scale)
        before = mp.log(count)/mp.log(next_scale//2)
        err = mp.mpf("1e-60")
        require(1-err <= at <= 1+mp.log(2)/mp.log(scale)+err, "peak count bound")
        require(before <= mp.log(2*scale)/mp.log(next_scale//2)+err, "gap count bound")
        require(low is None or before < low, "decreasing gap exponents")
        low = before
        rows.append([j, scale.bit_length()-1, dec(at), dec(before)])
        scale = next_scale
    table("oscillation.csv", "j log2_mass exponent_at_mass exponent_in_gap", rows, write)
    print("  Exact integer masses and two sequences of species exponents passed.")


def current_tests(write):
    print("[12] Real singular coordinates and moment-cancelled time-axis modes")
    # Complex overlaps may survive between real-orthonormal input vectors of Lemma 10.6.
    e = np.array([[1, 0], [.5j, np.sqrt(.75)]], dtype=complex)
    close((e.conj()@e.T).real, np.eye(2), "real orthogonality")
    require(abs(np.vdot(*e)) > .2, "complex overlap retained")
    z = np.array([.4+.7j, -.8-.2j])
    f = np.array([1.3, -.61])@e
    h, k = z.conj()@e/2, z@e/2
    close(np.linalg.norm(h-k)**2, np.linalg.norm(z.imag)**2, "coherent functional bound")
    close(np.vdot(h, f)+np.vdot(f, k), z@(e.conj()@f).real,
          "linear exponent with complex polarizations")
    for n in range(1, 81):
        require(mp.sqrt(mp.factorial(n)*(mp.e/n)**n) <= mp.sqrt(mp.e*n)+mp.mpf("1e-60"),
                "occupation coefficient estimate")
    # Rational polynomial prototype on [0,1]. This finite check uses only H^2 regularity.
    # The continuum proof uses a smooth compact bump in each open cell.
    t = sp.Symbol("t")
    bump = t**3*(1-t)**3
    g = sp.diff(bump, t)
    energies = [sp.integrate(sp.expand(x*x), (t, 0, 1))
                for x in [bump, g, sp.diff(g, t)]]
    require(energies == [sp.Rational(1,12012), sp.Rational(1,770), sp.Rational(2,35)],
            "primitive, mode and derivative norms")
    rows = []
    for q in (1, 2, 3, 4, 6):
        count = 4*q
        base_moments = [sp.integrate(sp.expand(t**l*g), (t, 0, 1))
                        for l in range(2*q)]
        # Translating by b cells changes moments by the binomial formula.
        M = sp.Matrix(2*q, count,
                      lambda l, b: sum(comb(l,k)*int(b)**(int(l)-k)*base_moments[k]
                                       for k in range(int(l)+1)) / count**(l+1))
        total = 0
        for j in range(q, 2*q):
            constraints = M[:j, :]
            null = constraints.nullspace()
            require(len(null) == count-j+1 and len(null) >= 2*q,
                    "independent moments after the zero integral")
            # Check the integrated tail to the right using moments of one higher order as well.
            b = sp.Matrix.hstack(*null)
            require(constraints*b == sp.zeros(j,len(null)), "all imposed moments")
            poly = sp.Matrix([[comb(j-1,k)*(-1)**k * t**(j-1-k) for k in range(j)]])
            require((poly*constraints*b).applyfunc(sp.expand)==sp.zeros(1,len(null)),
                    "vanishing polynomial tail")
            total += q*(2*j+1)
            rows.append([q,j,count,j-1,len(null),q,q*(2*j+1)])
        require(total == 3*q**3, "total modes per signed pair")
    table("currents.csv", "q j cells moment_rank kernel_dim selected_per_component modes_at_j",
          rows, write)
    print("  Coherent polarizations, rational moment ranks, compact tails and angular counts passed.")


def matrix_product(first,*rest):
    # Explicit contractions avoid vectorized complex multiply exceptions on this host.
    out=first
    for factor in rest:
        out=np.einsum("ij,jk->ik",out,factor,optimize=False)
        require(np.isfinite(out).all(),"finite matrix product")
    return out


def twist_tests(write):
    print("[13] Two-dimensional order-three twist and weighted Bose implementation")
    zeta = np.exp(2j*np.pi/3)
    charges = np.arange(3)
    V = np.diag(zeta**charges)
    Z = np.diag(zeta**np.outer(charges, charges).ravel())
    I = np.eye(3)
    shift = np.roll(I,1,axis=0)
    close(matrix_product(adj(Z),Z), np.eye(9), "unitary finite twist")
    rows = []
    for l,m in product(range(3),repeat=2):
        left = np.linalg.matrix_power(shift,l)
        right = np.linalg.matrix_power(shift,m)
        twisted = matrix_product(Z,np.kron(I,right),adj(Z))
        close(twisted,np.kron(np.linalg.matrix_power(V,m),right),"second charge dressing")
        first = np.kron(left,I)
        close(matrix_product(twisted,first), (zeta**(l*m))*matrix_product(first,twisted), "exchange sign")
        # Three sites per copy. Test both exterior actions independently, modulo 3.
        # x shifts middle charges by l,m and multiplies by the prescribed end rotations.
        def act(x):
            n = list(x)
            n[1] = (x[1]+l)%3
            n[4] = (x[4]+m)%3
            return tuple(n), (x[0]*m+x[5]*l)%3
        def moved(x,i,t):
            return x[:i]+((x[i]+t)%3,)+x[i+1:]
        cases=0
        for x in product(range(3),repeat=6):
            y,a=act(x)
            for k in range(3):
                for site,phase in [(0,m),(2,0),(3,0),(5,l)]:
                    yp,b=act(moved(x,site,k))
                    require(yp==moved(y,site,k) and (b-a-k*phase)%3==0,"exterior rotation")
                # A twisted right generator shifts site 5 and measures total charge in copy 1.
                b=act(moved(x,5,k))[1]
                require((b+k*sum(x[:3])-a-k*sum(y[:3]))%3==0, "twisted commutator")
                cases+=1
        rows.append([l,m,l*m%3,m,l,cases])
    table("twist.csv","degree_left degree_right exchange_exponent left_power right_power site_checks",
          rows,write)
    species=list(product([1,2],[1,-1]))
    def phase(i,j):
        return ((j[0]-i[0])*i[1]*j[1])%3
    require([phase(i,j) for i,j in product(species,repeat=2)] ==
            [0,0,1,2, 0,0,2,1, 2,1,0,0, 1,2,0,0], "ordered scattering matrix")
    for i,j in product(species,repeat=2):
        require((phase(i,j)+phase(j,i))%3==0,"unitary mixed phases")
    def braid(labels,word):
        perm=list(labels)
        tot=0
        for i in word:
            tot+=phase(perm[i],perm[i+1])
            perm[i],perm[i+1]=perm[i+1],perm[i]
        return perm,tot%3
    for u in product(species,repeat=3):
        require(braid(u,[0,1,0])==braid(u,[1,0,1]),"braid relation")
    # Project the coherent state onto invariant total charges in the circular basis.
    mu=mp.exp(-mp.mpf(9)/2)
    r2=((1+2*mp.exp(-mp.mpf(27)/2))/3-mu**2)/(1+mu)**2
    occ=[mp.mpf(1)]
    for i in range(1,100):
        occ.append(occ[-1]*mp.mpf(9)/(2*i))
    rnum=mu**2*sum(occ[i]*occ[j] for i,j in product(range(100),repeat=2)
                   if (i-j)%3==0 and i+j>0)/(1+mu)**2
    require(abs(rnum-r2)<mp.mpf("1e-60") and mp.sqrt(r2)>mp.sqrt(2)-1,
            "charge projection by independent occupation counts")
    # A truncated two-mode representation checks the pair sign, ladder factors
    # and reciprocal weights. Only the low-sector columns test untruncated CCR.
    states=[x for n in range(8) for x in occupations(range(2),n)]
    ann=np.zeros((2,len(states),len(states)),complex)
    for k,x in enumerate(states):
        for i,count in Counter(x).items():
            y=list(x)
            y.remove(i)
            ann[i,states.index(tuple(y)),k]=sqrt(count)
    cre=ann.conj().transpose(0,2,1)
    P=np.array([[.17j,.23+.21j],[-.23+.21j,-.09j]])
    B=np.array([[.06-.05j,.23j],[.23j,.08+.02j]])
    close(adj(P),-P,"skew linear generator")
    close(B.T,B,"symmetric pair kernel")
    def dg(p):
        return sum(p[i,j]*(matrix_product(cre[i],ann[j])) for i,j in product(range(2),repeat=2))
    def pair(b):
        return sum(b[i,j]*(matrix_product(cre[i],cre[j])) for i,j in product(range(2),repeat=2))
    def field(f):
        return sum(f[i]*cre[i]+f[i].conjugate()*ann[i] for i in range(2))
    G=dg(P)+(adj(pair(B))-pair(B))/2
    close(adj(G),-G,"Fock generator")
    f=np.array([.5+.7j,-.2+.15j])
    phi=field(f)
    low=[i for i,x in enumerate(states) if len(x)<=4]
    close((matrix_product(G,phi)-matrix_product(phi,G))[:,low],field(P@f+B@f.conj())[:,low],"field commutator")
    errs=[]
    for e in (.04,.02,.01,.005,.0025):
        w=np.diag(np.exp(.7*e)*(1+e*np.array([1.,1.75]))**2)
        wi=np.linalg.inv(w)
        W=np.array([np.prod([w[k,k] for k in x]) for x in states])
        transformed=W[:,None]*G/W[None,:]
        closed=dg(w@P@wi)+(adj(pair(wi@B@wi))-pair(w@B@w))/2
        close(transformed,closed,"weighted Fock conjugation")
        errs.append(np.linalg.norm(transformed-G,ord=2))
    require(all(1.9<x/y<2.2 for x,y in zip(errs,errs[1:])), "linear weighted loss")
    print("  Exterior actions, phases, coherent norm r="+dec(mp.sqrt(r2),12)+",")
    print("  Fock commutator and weighted adjoint identities passed.")


def determinant_tests():
    print("[14] Scalar localized determinants and counts near unit singular value")
    n=64
    h=np.sqrt(1+np.fft.fftfreq(n,1/n)**2)
    F=np.fft.fft(np.eye(n),axis=0,norm="ortho")
    space=np.arange(n)-n//2
    rho=np.where(abs(space)<=12,1.,np.where(abs(space)<=22,(22-abs(space))/10,0.))
    R=matrix_product(F,np.diag(rho),adj(F))
    counts=0
    for tau in (-.5,.5):
        E0=matrix_product(np.diag(h**tau),F[:,abs(space)<12])
        basis=np.linalg.qr(E0)[0]
        E=matrix_product(basis,adj(basis))
        T=matrix_product(np.diag(h**tau),R,np.diag(h**(-tau)))
        close(matrix_product(T,E),E,"cutoff reproduces localized subspace")
        for eps in (1/64,1/128,1/256,1/512):
            w=(1+eps*h)**2
            damp=E/w[:,None]
            A=T*np.sqrt(w)[None,:]/w[:,None]
            B=T/np.sqrt(w)[:,None]
            close(matrix_product(A,B,E),damp,"trace class factorization")
            singular=np.linalg.svd(damp,compute_uv=False)
            require(singular[0]<1 and sum(singular)<=np.linalg.norm(A)*np.linalg.norm(B)+1e-9,
                    "trace norm from two Hilbert-Schmidt factors")
            gram=np.eye(n)-matrix_product(adj(damp),damp)
            # Schur complements give an independent positive determinant.
            logdet=0.
            while gram.shape[0]:
                pivot=gram[0,0]
                require(pivot.real>0 and abs(pivot.imag)<1e-11, "positive Schur pivot")
                logdet+=np.log(pivot.real)
                gram=gram[1:,1:]-np.outer(gram[1:,0],gram[0,1:])/pivot
            close(logdet,np.sum(np.log1p(-singular**2)),"squared determinant")
            for level in range(3,12):
                delta=2.**(-level)
                cutoff=eps*h<8*delta
                count=int(np.count_nonzero(singular>=1-delta))
                require(count<=2*np.linalg.norm(E[cutoff,:])**2+1e-10,"concentration bound")
                require(count<=2*np.linalg.norm(T[cutoff,:])**2+1e-10,"cutoff bound")
                counts+=count>0
            for beta in (4*eps,8*eps):
                damp2=np.exp(-beta*h[:,None])*E
                sig2=np.linalg.svd(damp2,compute_uv=False)
                require(np.all(sig2<=np.exp(-beta/2)*singular+1.e-11),
                        "heat transfer for r=2")
    require(counts>10, "non-vacuous concentration checks")
    # The sign of the polynomial after clearing denominators on [0,1/8].
    x=sp.Symbol("x")
    require(sp.expand((1-4*x)*(1+8*x)**2-1)==12*x-256*x**3,
            "near-unit singular value bound")
    print("  Cutoff identity, two-factor trace estimate, concentration and heat comparison passed.")


def gram_program_tests(write):
    print("[15] Two-list semidefinite hierarchy and the order of the cost limit")
    half=sp.Rational(1,2)
    # All moments of x^a times (T x)^b by the two exact half-interval integrals.
    def moment(k):
        return sp.Rational(1,k+1)
    def shifted(a,b):
        return sum(comb(b,t)*(half**(b-t)*half**(a+t+1)
                               +(-half)**(b-t)*(1-half**(a+t+1)))*moment(a+t)
                   for t in range(b+1))
    def cross(a,b):
        return 2*moment(a)*moment(b)-shifted(a,b)
    def gram(alpha,i,beta,j):
        if alpha==beta:
            return moment(i+j)
        return cross(i,j) if alpha==0 else cross(j,i)
    def target(alpha,i):
        # The common factor sqrt(12) is deferred until the product K G^{-1} K.
        return gram(alpha,i,0,1)-half*gram(alpha,i,0,0)
    def hankel(alpha,i,beta,j):
        if alpha==beta or i==0 or j==0:
            return target(beta if i==0 else alpha,i+j)
        return sp.S.Zero
    def positive_rational(A):
        # Eliminate a positive real pivot recursively. All entries are rational.
        require(A==A.T, "symmetric rational matrix")
        while A.rows:
            a=A[0,0]
            if not bool(a>0):
                return False
            A=A[1:,1:]-A[1:,0]*A[0,1:]/a
        return True
    rows=[]
    for n in (1,2,3,4,5,6,8,10):
        labels=[(0,0)]+[(a,i) for a in (0,1) for i in range(1,n+1)]
        d=len(labels)
        G=sp.Matrix([[gram(*a,*b) for b in labels] for a in labels])
        K=sp.Matrix([[hankel(*a,*b) for b in labels] for a in labels])
        def idx(a,k):
            return labels.index((a,k) if k else (0,0))
        require(G==G.T and K==K.T and positive_rational(G),
                "strict Gram positivity of merged lists")
        # A second expression recovers mixed moments by flipping the variables.
        require(all(shifted(i,j)==shifted(j,i) for i in range(n+1) for j in range(n+1)),
                "half-period translation is an involution")
        g=sp.Matrix([target(*a) for a in labels])
        require(K[:,0]==g and 12*(g.T*G.inv()*g)[0]==1,
                "zero residual and unit target")
        for alpha,i,j in product([0,1],range(n),range(n)):
            require(K[idx(alpha,i+1),idx(alpha,j)]==K[idx(alpha,i),idx(alpha,j+1)],
                    "within-list commutator equations")
        # The true matrix is sqrt(12)*K. A rational upper witness follows from
        # trace of the square of the whitened matrix. Verify by a Schur complement.
        inv=G.inv()
        trace=12*sp.trace((inv*K)**2)
        C=1+isqrt(int(trace))
        schur=C**2*G-12*K*inv*K
        require(C**2>trace and positive_rational(schur),
                "strict block feasibility by rational Schur certificate")
        # In a complete finite algebra the budgeted optimum can be checked separately.
        rows.append([n,d,str(C),str(G.det()),str(trace)])
    table("gram.csv","degree merged_dimension feasible_cost gram_determinant whitened_HS_squared",
          rows,write)
    # Independent two-list calculation on a finite Hilbert space in the scalar case.
    # With two cyclic vector bases the completed equations force a scalar matrix.
    for dim in [3,4,5]:
        one=sp.ones(dim,1)
        H=2*one*one.T/dim-sp.eye(dim)
        require(H*H==sp.eye(dim) and H*one==one,"finite reflection")
        A=sp.diag(*range(dim))
        B=H*A*H
        cols=[]
        for i,j in product(range(dim),repeat=2):
            unit=sp.zeros(dim)
            unit[i,j]=1
            cols.append(sp.Matrix.vstack((unit*A-A*unit).reshape(dim**2,1),
                                         (unit*B-B*unit).reshape(dim**2,1)))
        X=sp.Matrix.hstack(*cols)
        require(X.rank()==dim**2-1 and X*sp.eye(dim).reshape(dim**2,1)==sp.zeros(2*dim**2,1),
                "finite joint commutant is scalar")
        # A centered unit target is orthogonal to every scalar vacuum orbit.
        test=sp.Matrix([1,-1]+[0]*(dim-2))/sp.sqrt(2)
        require((test.T*one)[0]==0 and test.dot(test)==1,"scalar residual")
    # Lower certificates in the continuum example. These are not fitted optima.
    rows=[]
    for n in (64,128,256,512,1024):
        k=n//2
        M=n//32
        C=1
        err=(mp.pi*(M+1))**(k+1)/mp.factorial(k+1)
        bound=mp.sqrt(1-6/(mp.pi**2*M))-3*mp.sqrt(2*M)*(C+2)*err
        require(0<err<1 and 0<bound<1, "positive lower bound on the residual norm")
        # For an exact factor test use m=1 for the cost lower certificate.
        cost=(mp.sqrt(1-6/mp.pi**2)*mp.factorial(k+1)/
              (3*mp.sqrt(2)*(2*mp.pi)**(k+1)))-2
        require(cost>1,"growth of the necessary cost")
        rows.append([n,M,dec(err),dec(bound**2),dec(mp.log10(cost))])
    table("gram_bounds.csv","degree frequency_cut taylor_error unit_cost_lower_squared log10_zero_cost_lower",
          rows,write)
    print("  Rational Gram matrices, feasible cost witnesses, finite commutants and")
    print("  Taylor lower certificates passed. No floating-point SDP solver was used.")



def direction_tests(write):
    """Check finite ingredients of the prism and three-axis arguments."""
    print("[16] Wedge directions, analytic damping and the six-boost differential")
    # Unit normals. The second frame is oblique and the first two span a plane.
    e1,e2,e3=[sp.eye(3)[:,j] for j in range(3)]
    frames=[(e1,e2,e3),(e1,(3*e1+4*e2)/5,(e1+2*e2+2*e3)/3)]
    metric=sp.diag(1,-1,-1,-1)
    zero=sp.zeros(4)
    def boost(u):
        B=sp.zeros(4)
        B[0,1:]=u.T
        B[1:,0]=u
        return B
    def coordinates(B):
        return sp.Matrix([B[0,1],B[0,2],B[0,3],B[1,2],B[1,3],B[2,3]])
    def bracket(X,Y):
        return X*Y-Y*X
    def exponential(X,t):
        # t is exp(rapidity); use an exact rational Lorentz matrix.
        return sp.eye(4)+(t-1/t)*X/2+((t+1/t)/2-1)*X**2

    a,b,c,d,e,f=sp.symbols("a b c d e f", real=True)
    seq=[0,1,2,0,1,2]
    variables=[a,b,c,d,e,f]
    rows=[]
    for frame_idx,frame in enumerate(frames):
        require(all(x.dot(x)==1 for x in frame),"unit axes")
        for n in [1,2,3]:
            L=sp.Matrix.hstack(*frame[:n]).T
            require(len(L.nullspace())==3-n,"common edge")
        # Joint translations in both open recession wedges for each pair.
        for u,v in [(frame[0],frame[1]),(frame[1],frame[2]),(frame[2],frame[0])]:
            require(u.dot(u+v)>0 and v.dot(u+v)>0,"common nonparallel wedge shift")
            test=u-u.dot(v)*v
            require(v.dot(test)==0 and u.dot(test)>0,"nonparallel phase witness")
        X=[boost(u) for u in frame]
        for x in X:
            require(x.T*metric+metric*x==zero and x**3==x,"boost algebra")
        basis=sp.Matrix.hstack(*map(coordinates,[*X,bracket(X[0],X[1]),
                                                     bracket(X[0],X[2]),bracket(X[1],X[2])]))
        change=basis.inv()
        # First variation from the actual commutators, without using the 3x3 block.
        variation=[]
        for j,k in enumerate(seq):
            y=sum((variables[i]*bracket(X[seq[i]],X[k]) for i in range(j)),zero)
            variation.append(change*coordinates(y))
        rotation=sp.Matrix.hstack(*[variation[i+3]-variation[i] for i in range(3)])[3:,:]
        require(sp.expand(rotation.det()-c*d*(e-b))==0,"rotation determinant")
        # Exact finite differentials in frames with the same leading coefficient.
        for n in [4,8,16,32,64,128,256]:
            t=sp.Rational(n+1,n)
            rapidity=mp.log(mp.mpf(n+1)/n)
            G=sp.eye(4)
            cols=[]
            for k,y in zip(seq,[1,1,1,1,2,1],strict=True):
                cols.append(change*coordinates(G*X[k]*metric*G.T*metric))
                G=G*exponential(X[k],t**y)
            require(G.T*metric*G==metric,"exact boost product")
            D=sp.Matrix.hstack(*cols)
            det=D.det()
            require(det>0,"strict finite differential")
            scaled=(mp.mpf(int(det.p))/int(det.q))/rapidity**3
            require(abs(scaled-1)<8*rapidity**2,"order-nine rescaling at test points")
            rows.append([frame_idx,n,dec(rapidity),dec(scaled),dec(abs(scaled-1))])
    table("directions.csv","frame denominator delta determinant_over_delta9 absolute_difference",
          rows,write)
    # In 1+2 dimensions the antiunitary wedge reflection changes an
    # internal real tensor by the same left-matrix factor as continuation.
    # A finite rotation representation tests the use of the real tensor
    # column, right invariance and conjugate-linearity, including a control
    # without averaging. This test does not approximate the noncompact group.
    J=sp.diag(-1,-1,1)
    rot=sp.Matrix([[1,0,0],[0,0,-1],[0,1,0]])
    shift=sp.Matrix(4,4,lambda i,j:int((i-j)%4==1))
    flip=sp.Matrix(4,4,lambda i,j:int((i+j)%4==0))
    tensor=sp.kronecker_product
    seed=sp.Matrix([(j+1)**2+sp.I*(1+3*j) for j in range(12)])
    v=seed+tensor(J,flip)*seed.conjugate()
    require(v==tensor(J,flip)*v.conjugate(),"fixed reference real column")
    avg=sum((tensor(rot**k,shift**k) for k in range(4)),sp.zeros(12))/4
    vector=avg*v
    require(vector!=sp.zeros(12,1) and avg**2==avg,"nonzero group average")
    failed_control=0
    for k in range(4):
        j=rot**k*J*rot**(-k)
        anti=shift**k*flip*shift**(-k)
        require(j**2==sp.eye(3) and (j*J).det()==1 and (j*J)[0,0]>=1,
                "reflection product")
        require(tensor(sp.eye(3),anti)*vector.conjugate()==tensor(j,sp.eye(4))*vector,
                "two realizations of reflection on the averaged column")
        failed_control+=int(tensor(sp.eye(3),anti)*v.conjugate()!=tensor(j,sp.eye(4))*v)
    require(failed_control==2,"missing the rotation average should break two tests")
    for sign in [-1,1]:
        z=sp.Matrix([0,-2*sign,0])
        # Test the damping multiplier by direct complex boosts.
        for p in [sp.Matrix([5,3,4]),sp.Matrix([5,-3,4]),sp.Matrix([5,0,2])]:
            beta=sp.Rational(3,2)
            co=sp.Rational(12,13)
            si=sign*sp.Rational(5,13)
            L=sp.Matrix([[co,sp.I*si,0],[sp.I*si,co,0],[0,0,1]])
            H=sp.diag(1,-1,-1)
            power=sp.re(-beta*(L.inv()*p)[0]+sp.I*(p.T*H*L*z)[0])
            require(power==-(beta*co-2*abs(si))*p[0] and power<0,"strip damping")
    # Finite moments of a probability measure with mass at two opposite signs.
    # Differentiating the sine coefficient gives the positive symmetrized measure.
    y=sp.symbols("y",real=True)
    z=sp.symbols("z",real=True)
    signed=[(-2,sp.Rational(2,7)),(2,sp.Rational(3,7)),(5,sp.Rational(2,7))]
    C=sum(w*sp.sin(abs(p)*y-p*z) for p,w in signed)
    spectral=sum(w*abs(p)*sp.cos(p*z) for p,w in signed)
    require(sp.expand_trig(sp.diff(C,y).subs(y,0)-spectral)==0,"positive derivative")
    # The norm bound uses r=delta^18 and factors delta^(-9) per derivative.
    for k in [1,2,3,4]:
        for dd in [sp.Rational(1,2),sp.Rational(1,7)]:
            r=dd**18
            require(dd**(18*k)+r**(2*k)/dd**(18*k)==2*r**k,"Casimir cutoff balance")
    print("  Exact boost products in two frames, reflection, strip signs, power balance")
    print("  and symmetrized spectral derivative passed. The continuum proof is separate.")


def time_axis_tests(write):
    """Check harmonic counts, support moments and the common character."""
    print("[17] Matching real time-axis systems in different dimensions")
    x = sp.Symbol("x", real=True)
    rows = []
    null_moments = 0
    for a in range(1, 6):
        s = 3 + 2*a
        copies = 2*(2*a+1)
        total = 0
        for j in range(a, 51):
            ell = j - a
            # Dimension of homogeneous polynomials minus the degree two steps down.
            harmonic = comb(ell+s-1, s-1) - comb(ell+s-3, s-1)
            scalar = copies*harmonic
            # Count copies in helicity pairs, then count their angular components.
            pair_count = sum(comb(h+a-1, 2*a-1) for h in range(a, j+1))
            paired = 2*(2*j+1)*pair_count
            closed = 2*(2*j+1)*comb(j+a, 2*a)
            require(scalar == paired == closed, "angular count mismatch")
            total += paired
            n = j+1
            # For the first n rotation levels, each h contributes n^2-h^2
            # descendants per sign. This route uses no harmonic dimension formula.
            levels = 2*sum(comb(h+a-1, 2*a-1)*(n*n-h*h) for h in range(a, n))
            # Independent generating function for the scalar character:
            # copies * z^(a+1)*(1+z)/(1-z)^s.
            coeff = copies*(comb(ell+s-1, s-1)+comb(ell+s-2, s-1))
            require(total == levels == coeff, "rotation count mismatch")
            if a == 1:
                require(2*total == n**4-n*n, "six-dimensional character")
            rows.append([a,s+1,copies,j,harmonic,pair_count,scalar,paired,n,total])
        require(sp.Rational(2*copies, factorial(s-1)) ==
                sp.Rational(4, factorial(2*a)*(2*a+2)), "leading heat coefficient")
        # Independent check on a real zonal harmonic: push the sphere measure
        # onto the last coordinate, expand the polynomial and integrate on [-1,1].
        for ell in range(11):
            harmonic = sp.gegenbauer(ell, sp.Rational(s-2,2), x)
            integrand = sp.Poly(harmonic*(1-x*x)**((s-3)//2), x)
            for k in range(ell+1):
                moment = sum(c*sp.Rational(2, i+k+1)
                             for (i,), c in integrand.terms() if (i+k)%2 == 0)
                if k < ell:
                    require(moment == 0, "lower angular moment")
                    null_moments += 1
                else:
                    require(moment > 0, "first allowed moment")
    table("axis.csv", "a dimension scalar_copies j harmonic_dimension helicity_pairs "
          "scalar_weight paired_weight n rotation_count", rows, write)
    print(f"  Matched angular and rotation multiplicities through j=50 for a=1..5.")
    print(f"  {null_moments} vanishing moments and 55 nonzero controls passed.")
    print("  These tests concern the decomposition, not equality of the full nets.")


def reading_tests(write):
    """Real and graph projections, including a nontracial entangled vector."""
    print("[18] Modular resolvents, noncommuting intermediate projections and volume")
    rows = []
    I = sp.I
    def stack(*v):
        return sp.Matrix.vstack(*v)
    def gram_projection(vectors):
        B = sp.Matrix.hstack(*vectors)
        return B*(B.T*B).inv()*B.T
    def projectors(n):
        dim = n*n
        def vec(B):
            x = B.reshape(dim,1)
            return stack(sp.re(x),sp.im(x))
        D = sp.diag(*range(1,n+1))  # unnormalized square root of the reduced density
        # Multiplying the common vacuum by a positive constant leaves both subspaces fixed.
        J = sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(dim),-sp.eye(dim)),
                             sp.Matrix.hstack(sp.eye(dim),sp.zeros(dim)))
        col = [sp.eye(n)[:,i] for i in range(n)]
        rotate = sp.eye(n)
        rotate[:2,:2] = sp.Matrix([[3,-4],[4,3]])/5
        def unit(i,j):
            return col[i]*col[j].T
        diag = [unit(i,i) for i in range(n)]
        off = [unit(i,j) for i in range(n) for j in range(n) if i<j]
        herm = diag+[b+b.T for b in off]+[I*(b-b.T) for b in off]
        families = [[sp.eye(n)],diag,[rotate*b*rotate.T for b in diag],herm]
        P, R = [], []
        for basis in families:
            real = gram_projection([vec(b*D) for b in basis])
            graph = gram_projection([stack(vec(b*D),vec(b.conjugate().T*D))
                                      for a in basis for b in (a, I*a)])
            comp = graph[:2*dim,:2*dim]
            require(real.T == real and real**2 == real and graph**2 == graph,"real projections")
            require((real+J.T*real*J)/2 == comp, "compressed Tomita graph")
            P.append(real)
            R.append(comp)
        answer = [sp.Rational((j+1)**2,(i+1)**2+(j+1)**2)
                  for i in range(n) for j in range(n)]
        require(R[-1] == sp.diag(*(answer+answer)), "resolvent from density ratios")
        # A vacuum representation missing an entire tensor factor. Build the graph on the
        # full doubled ambient space, then compare the first compression including zeros.
        ambient = sp.zeros(2*dim)
        lifted = gram_projection([stack(vec(b*D),sp.zeros(2*dim,1),
                                        vec(b.conjugate().T*D),sp.zeros(2*dim,1))
                                  for a in herm for b in (a,I*a)])
        require(lifted[:4*dim,:4*dim] == sp.diag(R[-1],ambient), "zero extension")
        A = P[-1]-P[0]
        require(A**2 == A and P[1]*P[2]!=P[2]*P[1],"noncommuting brackets")
        T = P[1]-P[2]
        require(A*T*A == T and T.T == T, "compression by the outside increment")
        for plane in P[1:3]:
            require(plane*P[0]==P[0] and P[-1]*plane==plane, "chain inclusion")
        x = sp.Matrix([i**2+3*i-7 for i in range(2*dim)])
        e = sp.Matrix([1+(-2)**(i%5) for i in range(2*dim)])
        # Check the polarized increment bound squared, first without the factor 2.
        for j in range(8):
            y = x-e/2**j
            value = lambda v: (v.T*T*v)[0]
            diff = value(x)-value(y)
            require(diff == ((x-y).T*A*T*A*(x+y))[0], "polarization")
            require(diff**2 <= ((x-y).T*A*(x-y))[0]*((x+y).T*A*(x+y))[0],
                    "noncommuting projection difference")
        return P, R
    for n in [2,3]:
        P,R = projectors(n)
        print(f"  M_{n} nontracial graph rank {R[-1].rank()} over the reals, "
              f"commutator rank {(P[1]*P[2]-P[2]*P[1]).rank()}. Zero extensions passed.")
    # Independent geometric calibration by a real L2 indicator projection. This is not a
    # relativistic vacuum theory. Moments are in units of the centered radius-one volume.
    t = sp.Symbol("t",real=True)
    for d in range(3,7):
        mass = sp.integrate((1-t)**(d-1),(t,0,1))
        tt = sp.integrate(t*t*(1-t)**(d-1),(t,0,1))/mass
        xx = sp.integrate((1-t)**(d+1),(t,0,1))/((d+1)*mass)
        require(tt+xx == sp.Rational(1,d+1), "second moment of the unit diamond")
        r = sp.Symbol("r",positive=True)
        a = sp.Matrix(sp.symbols("a:"+str(d),real=True))
        v = sp.Matrix(sp.symbols("v:"+str(d-1),real=True))
        g = sp.sqrt(1+v.dot(v))
        boost = sp.Matrix.vstack(sp.Matrix.hstack(sp.Matrix([[g]]),v.T),
                    sp.Matrix.hstack(v,sp.eye(d-1)+v*v.T/(1+g)))
        second = a*a.T + r**2*boost*sp.diag(tt,*([xx]*(d-1)))*boost.T
        first = stack(sp.Matrix([1]),a,second[1:,0])*r**d
        coords = stack(sp.Matrix([r]),a,v)
        jac = first.jacobian(coords)
        for den in (1,2,4,8):
            point = dict.fromkeys(coords,0)
            point[r] = sp.Rational(1,den)
            z = jac.subs(point).det()
            target = sp.Rational(d,(d+1)**(d-1))*point[r]**(2*d*d+2*d-3)
            require(z == target, "volume Jacobian at rest")
            rows.append([d,2*d,den,str(tt),str(xx),str(z)])
        # A second, translated and boosted frame with rational rapidity functions.
        point = {r:sp.Rational(3,2), v[0]:sp.Rational(3,4)}
        point.update({x:sp.Rational(i+1,7) for i,x in enumerate(a)})
        point.update({x:0 for x in v[1:,0]})
        z = jac.subs(point).det()
        scaled = sp.Rational(d,(d+1)**(d-1))*point[r]**(2*d*d+2*d-3)
        require(z == scaled*sp.Rational(5,4)**(d-3)*sp.Rational(17,8),
                "volume Jacobian in a moving frame")
    table("readings.csv","d responses denominator time_variance space_variance determinant",
          rows,write)
    print("  Real indicator projections give nonsingular moment matrices for d=3..6.")
    print("  The geometric calibration is a separate model, without a spectrum condition.")


def cost_tests(write):
    """Joint column preparation, its nonlinear dual and the third Gram block."""
    print("[19] A single cost, noncommuting densities and adjoint response blocks")
    q = sp.Rational
    rho = sp.Matrix([[q(1,4),q(1,8)],[q(1,8),q(3,4)]])
    B = rho.cholesky()
    require(B*B.T == rho, "vacuum purification")
    def column(x):
        return x.reshape(4,1)
    def norm2(x):
        return sp.expand((x.conjugate().T*x)[0])
    # A full exterior word basis with a complex change of coordinates.
    I = sp.eye(2)
    E = [I, sp.diag(1,0),sp.Matrix([[0,sp.I],[0,0]]),sp.Matrix([[0,0],[1,0]])]
    V = sp.Matrix.hstack(*(column(b*B) for b in E))
    G = V.H*V
    inv = G.inv()
    kron = sp.kronecker_product
    omega = column(B)
    def check_blocks(A,target):
        K = V.H*A*V
        res = K[:,0]-V.H*target
        normal = sp.simplify((res.H*inv*res)[0])
        reverse = sp.simplify((K.H[:,0].H*inv*K.H[:,0])[0])
        require(sp.simplify(normal-norm2(A*omega-target)) == 0,"main residual")
        require(sp.simplify(reverse-norm2(A.H*omega)) == 0,"adjoint residual")
        return K, normal, reverse
    # A general complex matrix checks conjugation, unlike real diagonal controls.
    A = kron(I, sp.Matrix([[2+sp.I,1],[-sp.I,3]]))
    K,_,adjoint = check_blocks(A,sp.Matrix([1,sp.I,-sp.I,-1]))
    require(sp.simplify(adjoint-(K.T[:,0].H*inv*K.T[:,0])[0])!=0,
            "transposing without conjugating must fail")
    rows = []
    for i in range(9):
        t = q(i,16)
        a = sp.diag(t,0)
        slack = sp.diag(0,((1+t)**2-1)/4)
        T = rho-slack
        sigma = (I+a)*T*(I+a)
        require(sigma.trace() == 1 and sigma.det()>0,"density")
        require((sigma*rho==rho*sigma) == (i==0),"noncommuting density control")
        Y = T.cholesky()
        projected, raw, operators, matrices = [],[],[],[]
        primal = 0
        for j in range(2):
            y = Y[:,j]*sp.Matrix([[1,0]])
            z = (I+a)*y
            X = (B.inv()*y).T
            x = kron(I,X)
            require((x*omega-column(y)).applyfunc(sp.simplify)==sp.zeros(4,1),"column action")
            projected.append(y)
            raw.append(z)
            operators.append(X)
            K,u,_ = check_blocks(x,column(z))
            matrices.append(K)
            primal += u
        defect = I-sum((x.T*x for x in operators),sp.zeros(2))
        require(defect == B.inv()*slack*B.inv().T,"column contraction certificate")
        require(defect.is_positive_semidefinite,"column norm")
        schur = G-sum((K.H*inv*K for K in matrices),sp.zeros(4))
        require((schur-V.H*kron(I,defect)*V).applyfunc(sp.simplify)==sp.zeros(4),
                "stacked budget block")
        require(sum((y*y.T for y in projected),sp.zeros(2))==T,"matrix of feasible column")
        require(sum((z*z.T for z in raw),sp.zeros(2))==sigma,"matrix of target")
        dual = (sigma*(I-(I+a).inv())).trace()-(rho*a).trace()
        require(primal == dual == t*t/4, "no dual gap")
        excess = sp.sqrt(-((sigma-rho).det()))
        require(primal <= excess <= 2*sp.sqrt(primal)-primal, "two-sided bound")
        rows.append([str(t),str(primal),str(dual),str(excess),str(t-t*t/4),defect.rank()])
        # Tight controls on both sides use a diagonal exterior algebra or a full one.
        lam = 1-t
        require(1-lam**2 == 2*t-t*t, "upper endpoint")
        require(sum(max(x,0) for x in [lam-1,t]) == t,"lower endpoint")
    table("costs.csv","parameter primal dual linear_excess upper_limit slack_rank",rows,write)
    # Joint irreducible compression and the real graph. The full matrix graph on the
    # vacuum line need not be the graph of an operator. It is still a real subspace.
    for k in [2,3,5]:
        target = sp.Matrix([i+1+sp.I*(2*i-1) for i in range(k+2)])
        E = sp.diag(*([1]*k+[0,0]))
        v = sp.eye(k+2)[:,0]
        P = v*v.H
        z = (E-P/2)*target
        X = z*v.H
        value = norm2(target-X*v)+norm2(X.H*v)
        gap = norm2(target)-value
        require(sp.expand(gap-(target.H*(E-P/2)*target)[0])==0, "compressed quadratic form")
        require(norm2(z)<=norm2(target),"unit budget after normalizing target")
        for j in range(k):
            for b in [sp.Integer(1),sp.I]:
                e = sp.eye(k+2)[:,j]
                for Y in [b*e*v.H,b*v*e.H]:
                    cross = ((X*v-target).H*Y*v+(X.H*v).H*Y.H*v)[0]
                    require(sp.re(cross)==0,"orthogonality to every graph direction")
    print("  Primal and dual values coincide exactly on a noncommuting two-state family.")
    print("  Stacked norm blocks, third residual, two endpoints and graph minima passed.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate reference CSV tables")
    args = parser.parse_args()
    print("Part VI | finite, symbolic and high-precision verification")
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SymPy", sp.__version__,
          "mpmath", mp.__version__, "working digits", mp.mp.dps)
    response_tests(args.write)
    little_group_tests()
    phase_tests(args.write)
    geometry_tests(args.write)
    field_tests()
    heat_tests(args.write)
    tower_tests(args.write)
    extra_scattering_tests(args.write)
    nuclear_tests(args.write)
    metric_tests(args.write)
    oscillation_tests(args.write)
    current_tests(args.write)
    twist_tests(args.write)
    determinant_tests()
    gram_program_tests(args.write)
    direction_tests(args.write)
    time_axis_tests(args.write)
    reading_tests(args.write)
    cost_tests(args.write)
    print("PASS  All finite checks and table comparisons passed.")
    print("Scope  External theorems, infinite-dimensional model hypotheses and file protection")
    print("       are outside this suite. See ASSUMPTIONS.md, PROOF_INDEX.md and audit/.")


if __name__ == "__main__":
    main()
