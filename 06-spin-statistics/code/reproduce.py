"""Integrated AQFT audit, Python 3.13. Run with a fresh output directory.

§2 uses complex128 Euclidean moment matrices. §§3–5 use independent
exact symbolic models. The three sets of computations share one CLI,
one output schema and no runtime dependency on earlier reports."""

from pathlib import Path
import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[key] = "1"
import argparse, csv, hashlib, itertools as it, json, platform
from functools import lru_cache
import numpy as np
import sympy as sy
import scipy
from scipy.special import kv

from itertools import permutations, product
import sympy as s
from sympy import I, Rational as Q

R = Q

if not __debug__:
    raise SystemExit("Enable assertions (omit -O).")

# I. Euclidean propagators, diagrams and signed reflections.
KINDS = {"scalar": (1, 1), "Proca": (4, 1), "Dirac": (4, -1), "Weyl": (2, -1)}
E = np.eye(4)
NORMALS = np.vstack((E[0], (E[:3] - E[1:]) / np.sqrt(2)))
I2 = np.eye(2, dtype=complex)
SIG = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def W(x):
    return x[0] * I2 + 1j * np.einsum("i,ijk->jk", x[1:], SIG)


def gamma(x):
    c = W(x)
    return np.block([[0 * I2, c], [c.conj().T, 0 * I2]])


def refl(kind, n):
    if kind == "scalar":
        return np.ones((1, 1))
    if kind == "Proca":
        return E - 2 * np.outer(n, n)
    if kind == "Dirac":
        return gamma(n)
    return W(n)


def kernel(kind, x):
    r = np.linalg.norm(x)
    if r < 1e-9:
        raise ValueError("coincident insertion")
    if kind == "scalar":
        return np.array([[r**-2]])
    if kind == "Weyl":
        return W(x).conj().T / r**4
    f = kv(1, r) / r
    h = kv(2, r) / r**2
    if kind == "Dirac":
        return f * E + h * gamma(x)
    return (f + h) * E - kv(3, r) / r**3 * np.outer(x, x)


def frame(n):
    # Same ambient kernels and fixed component basis for all normals.
    u = E[0] - n
    O = E if not u.any() else E - 2 * np.outer(u, u) / (u @ u)
    x = np.array([[2, 0, 0, 0], [2, 0.75, 0, 0], [2.25, -0.4, 0.7, 0.35], [2.5, 0, 0, 0.6]]) @ O.T
    return x, x - 2 * np.outer(x @ n, n)


def cases():
    for kind, (d, eps) in KINDS.items():
        for eta, a, b in it.product((eps, -eps), repeat=3):
            name = {
                (eps, eps, eps): "standard",
                (-eps, eps, eps): "wrong",
                (-eps, -eps, eps): "retuned",
                (eps, -eps, eps): "bad_square",
                (eps, eps, -eps): "flip_bar",
                (eps, -eps, -eps): "flip_both",
                (-eps, eps, -eps): "retuned_negative",
                (-eps, -eps, -eps): "wrong_alt",
            }[eta, a, b]
            yield kind, name, eta, a, b, "wick", eta
        if kind in ("scalar", "Dirac"):
            yield kind, "green2", eps, eps, eps, "green", 2
            yield kind, "qhalf", eps, eps, eps, "q", 0.5
            yield kind, "ordered_opposite", eps, eps, eps, "q", -eps
            yield kind, "q_over", eps, eps, eps, "q", 1.25


@lru_cache(None)
def diagrams(indices):
    if not indices:
        return ((),)
    return tuple(
        ((indices[0], indices[j]),) + tail
        for j in range(1, len(indices))
        for tail in diagrams(indices[1:j] + indices[j + 1 :])
    )


@lru_cache(None)
def weights(k, law, par, eta):
    pairs = diagrams(tuple(range(k)))
    out = []
    for ds in pairs:
        cr = [
            (a, b) for a, (i, j) in enumerate(ds) for b, (s, t) in enumerate(ds) if i < s < j < t
        ]
        if law == "green":
            coeff = sum(
                np.prod([eta if col[a] == col[b] else -eta for a, b in cr])
                for col in it.product(range(par), repeat=k // 2)
            ) / par ** (k // 2)
        else:
            coeff = par ** len(cr)
        out.append((ds, coeff))
    return tuple(out)


def gram(C, left, right, shift, spec):
    slots = [(left[:, j] + shift)[:, None] for j in reversed(range(left.shape[1]))]
    slots.extend(right[:, j][None, :] for j in range(right.shape[1]))
    H = np.zeros((len(left), len(right)), complex)
    for ds, w in weights(len(slots), *spec):
        if w:
            prod = w
            for i, j in ds:
                prod = prod * C[slots[i], slots[j]]
            H += prod
    return H


def contractions(kind, n, eta, a, b):
    d, _ = KINDS[kind]
    X, Y = frame(n)
    Z = np.vstack((X, Y))
    V = refl(kind, n)
    T = np.block([[np.zeros((d, d)), b * V.T], [a * V, np.zeros((d, d))]])
    R = np.kron(np.eye(4), T)
    C = np.zeros((16 * d, 16 * d), complex)
    for i, x in enumerate(Z):
        for j, y in enumerate(Z):
            if i == j:
                continue  # No word ever contracts two slots at the same site.
            h = kernel(kind, x - y)
            ii = slice(2 * d * i, 2 * d * i + d)
            jj = slice(2 * d * j + d, 2 * d * (j + 1))
            C[ii, jj] = h
            C[jj, ii] = eta * h.T
    cut = 8 * d
    C[cut:] = np.einsum("ji,jk->ik", R, C[cut:])
    C[:, cut:] = np.einsum("ij,jk->ik", C[:, cut:], R)
    return C, T


def words(d):
    return [
        np.empty((1, 0), int),
        np.arange(8 * d)[:, None],
        np.array(list(it.product(range(2 * d), range(2 * d, 4 * d)))),
        np.array(
            [
                [s * d + i, 2 * d + (1 - s) * d + j, 4 * d + s * d + i]
                for s in range(2)
                for i in range(d)
                for j in range(d)
            ]
        ),
    ]


def blocks(kind, n, eta, a, b, law, par):
    C, T = contractions(kind, n, eta, a, b)
    d, eps = KINDS[kind]
    L = words(d)
    return {
        "Q%d%d" % (i, j): gram(C, L[i], L[j], 8 * d, (law, par, eta))
        for i, j in [(0, 0), (0, 2), (2, 0), (1, 1), (1, 3), (3, 1), (2, 2), (3, 3)]
    }, T


def defect(H):
    return float(np.max(np.abs(H - H.conj().T)))


def spectral(H):
    err = defect(H)
    vals = np.linalg.eigvalsh((H + H.conj().T) / 2)
    tol = 1e-10 * max(1, float(max(abs(vals))))
    return (
        "NH" if err > tol else "NEG" if vals[0] < -tol else "PSD",
        err,
        float(vals[0]),
        int(sum(vals < -tol)),
        float(vals[-1]),
    )


def analyze(B):
    even = np.block([[B["Q00"], B["Q02"]], [B["Q20"], B["Q22"]]])
    odd = np.block([[B["Q11"], B["Q13"]], [B["Q31"], B["Q33"]]])
    out = {}
    for label, H in [("Q11", B["Q11"]), ("Q22", B["Q22"]), ("even02", even), ("odd13", odd)]:
        for metric, x in zip(("status", "skew", "min_H", "negative_H", "max_H"), spectral(H)):
            out[label + "_" + metric] = x
    out["Q02_res"] = float(np.max(abs(B["Q02"] - B["Q20"].conj().T)))
    out["Q13_res"] = float(np.max(abs(B["Q13"] - B["Q31"].conj().T)))
    out["Q11_plus_min"] = float(
        np.linalg.eigvalsh(B["Q11"][: len(B["Q11"]) // 8, : len(B["Q11"]) // 8])[0]
    )
    out["first_full"] = (
        "2:11"
        if out["Q11_status"] != "PSD"
        else "2:02"
        if out["Q02_res"] > 1e-10
        else "4:even"
        if out["even02_status"] != "PSD"
        else "4:13"
        if out["Q13_res"] > 1e-10
        else "6:odd"
        if out["odd13_status"] != "PSD"
        else "none_tested"
    )
    out["first_diagonal"] = (
        "2:11"
        if out["Q11_status"] != "PSD"
        else "4:22"
        if out["Q22_status"] != "PSD"
        else "none_through_4"
    )
    return out


def save_csv(p, rows):
    with p.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def js(p, obj):
    p.write_text(json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def exact(path):
    I = sy.eye(2)
    Z = sy.zeros(2)
    r = sy.sqrt(2)
    X = sy.Matrix([[0, 1], [1, 0]])
    Y = sy.Matrix([[0, -sy.I], [sy.I, 0]])
    pauli3 = sy.diag(1, -1)
    vec = [sy.eye(4)[:, i] for i in range(4)]
    roots = [vec[0]] + [(vec[i] - vec[i + 1]) / r for i in range(3)]
    w = [I, sy.I * X, sy.I * Y, sy.I * pauli3]

    def cliff(n):
        return sum((n[i] * w[i] for i in range(4)), Z)

    def lift(n, kind):
        c = cliff(n)
        if kind == "Weyl":
            v = c
        if kind == "Dirac":
            v = Z.row_join(c).col_join(c.H.row_join(Z))
        if kind == "Proca":
            v = sy.eye(4) - 2 * n * n.T
        if kind == "scalar":
            v = sy.eye(1)
        s = sy.zeros(v.rows)
        return KINDS[kind][1] * s.row_join(v.T).col_join(v.row_join(s))

    rows = []
    for kind, (_, eps) in KINDS.items():
        T = [lift(n, kind) for n in roots]
        one = sy.eye(T[0].rows)
        for u in T:
            assert (u * u.conjugate() - one).applyfunc(sy.simplify) == sy.zeros(one.rows)
        for i, j in it.combinations(range(4), 2):
            m = 4 if (i, j) == (0, 1) else 3 if j == i + 1 else 2
            R = T[i] * T[j].conjugate()
            sign = 1 if m == 3 else eps
            assert (R**m - sign * one).applyfunc(sy.simplify) == sy.zeros(one.rows)
            rows.append(
                dict(
                    kind=kind,
                    i=i,
                    j=j,
                    dot=str(roots[i].dot(roots[j])),
                    m=m,
                    theta_square=1,
                    power=sign,
                    commute_sign=eps if m == 2 else "n/a",
                )
            )
    save_csv(path / "coxeter.csv", rows)
    # Elementary realizations, recorded in negative-sign bits (a0,aL,c02,c13,d01).
    basis = sy.Matrix(
        [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [0, 0, 1, 1, 1]]
    )
    assert abs(basis.det()) == 1
    sectors = []
    for choice in it.product(range(2), repeat=5):
        a, b, c, e, h = [(-1) ** (int(x) % 2) for x in sy.Matrix([choice]) * basis]
        sectors.append(
            dict(
                bits="".join(map(str, choice)),
                a0=a,
                aL=b,
                c02=c,
                c13=e,
                d01=h,
                RP_necessary=int(a == b == 1 and c == e == h),
            )
        )
    save_csv(path / "central.csv", sectors)
    # Analytic point witnesses at x=2n, y=2n+3u/4; scalar B and singular vectors of Weyl B.
    exact_rows = []
    for k in (2, 3):
        t = sy.Rational(4)
        l = sy.Rational(3, 4)
        D = 1 / l**k
        H = 1 / t**k
        # one charge-pair word, no like-charge pairings
        q22 = sy.factor(H**2 - D**2)
        assert q22 < 0
        exact_rows.append(
            dict(
                kind="scalar" if k == 2 else "Weyl",
                wrong_Q11=-H,
                tuned_Q11=H,
                tuned_Q22=q22,
                abs_Q02_minus_Q20star=2 * D,
            )
        )
    save_csv(path / "exact.csv", exact_rows)
    # Exchange of two even blocks X=(2,1), Y=(1,3) probed by Z=(3,2).
    tri = []
    for eps in (1, -1):
        for q in [
            sy.Rational(-1),
            sy.Rational(0),
            sy.Rational(1, 2),
            sy.Rational(1),
            sy.Rational(5, 4),
        ]:
            v = 1 - eps * q**3
            tri.append(dict(epsilon=eps, q=str(q), XYZ=1, YXZ=str(1 - v), residual=str(v)))
    save_csv(path / "locality.csv", tri)
    # Ordered field counterexample with two internal states and two real free scalars.
    L = sy.Matrix([[1, 0], [sy.I / 2, 1]])
    A = L * L.H
    assert A.det() == 1 and A[0, 1] != A[1, 0] and A[0, 0] > 0
    # The (0,0) corner of a four-word is the ordinary scalar Wick functional
    # on L, Lbar, L, Lbar in that order. All points lie on a spatial line.
    sites = (0, 1, 3, 7)

    def four(order):
        labs = [0, 1, 0, 0]
        vals = [(L if j % 2 == 0 else L.conjugate())[labs[i], :] for j, i in enumerate(order)]

        def prop(i, j):
            return (vals[i] * vals[j].T)[0] / (sites[order[i]] - sites[order[j]]) ** 2

        return sum(sy.prod(prop(i, j) for i, j in pair) for pair in diagrams(tuple(range(4))))

    base = four((0, 1, 2, 3))
    swapped = four((2, 3, 0, 1))
    cycled = four((2, 0, 1, 3))
    assert base == swapped and base != cycled
    js(
        path / "ordered.json",
        dict(
            B=str(A),
            det=str(A.det()),
            ABCD=str(base),
            CDAB=str(swapped),
            CABD=str(cycled),
            relative_defect=str(base - cycled),
        ),
    )
    # Verify the signed generator identities of the five independent factors.
    J = sy.Matrix([[0, 1], [-1, 0]])

    def real_cliff(n):
        c = cliff(n)
        M = Z.row_join(c).col_join(c.H.row_join(Z))
        P, Q = M.as_real_imag()
        return P.row_join(-Q).col_join(Q.row_join(P))

    long = [real_cliff(n) for n in roots]
    gens = [[J, I, I, I], [I, J, J, J], [X, pauli3, pauli3, pauli3], [sy.eye(8)] + long[1:], long]
    for k, F in enumerate(gens):
        u = sy.eye(F[0].rows)

        def power(i, j, m):
            return ((F[i] * F[j].conjugate()) ** m).applyfunc(sy.simplify)

        def sq(i):
            return (F[i] * F[i].conjugate()).applyfunc(sy.simplify)

        def comm(i, j):
            return (power(i, j, 2) * sq(i) * sq(j)).applyfunc(sy.simplify)

        assert sq(1) == sq(2) == sq(3) and comm(0, 2) == comm(0, 3)
        for j, op in enumerate([sq(0), sq(1), comm(0, 2), comm(1, 3), power(0, 1, 4)]):
            assert op == (-1) ** basis[k, j] * u, (k, j, op)
        for i in [1, 2]:
            assert power(i, i + 1, 3) in (u, -u)


# II. Ordered moments, charge and asymptotic tests.
def ok(test, msg):
    if not test:
        raise ValueError(msg)


@lru_cache(None)
def match(n):
    if not n:
        return ((),)
    out = []
    for j in n[1:]:
        for m in match(tuple(k for k in n[1:] if k != j)):
            out.append(((n[0], j),) + m)
    return tuple(out)


positions = [0, 1, 3, 7]


def mix():
    rows = []
    models = {
        "L0": s.Matrix([[1, 0], [I / 2, 1]]),
        "real_shear": s.Matrix([[1, 0], [R(1, 2), 1]]),
        "identity": s.eye(2),
        "unitary_twist": s.diag(1, -I),
        "normal_complex": s.Matrix([[2, I], [-I, 2]]),
        "phase45": s.diag(1, (1 + I) / s.sqrt(2)),
    }
    for name, L in models.items():
        H = L * L.H
        for t in (s.S.One, R(3, 4), R(1, 2)):

            def expectation(order, labels, side):
                rows2 = [
                    (L if (k + side) % 2 == 0 else L.conjugate())[labels[i], :]
                    for k, i in enumerate(order)
                ]

                def con(a, b):
                    return (rows2[a] * rows2[b].T)[0] / (
                        positions[order[a]] - positions[order[b]]
                    ) ** 2

                return s.expand(
                    sum(s.prod(con(a, b) for a, b in M) for M in match(tuple(range(len(order)))))
                )

            def v(order, labels):
                return s.simplify(
                    t * expectation(order, labels, 0) + (1 - t) * expectation(order, labels, 1)
                )

            Ht = t * H + (1 - t) * H.T
            errs = []
            varmax = 0
            for labs in it.product(range(2), repeat=4):
                m = v((0, 1, 2, 3), labs)
                ok(s.simplify(m - v((2, 3, 0, 1), labs)) == 0, "even locality")
                errs.append(s.simplify(m - v((2, 0, 1, 3), labs)))
                err = (
                    t
                    * (1 - t)
                    * abs(expectation((0, 1, 2, 3), labs, 0) - expectation((0, 1, 2, 3), labs, 1))
                    ** 2
                )
                varmax = max(varmax, s.simplify(err))
            var2 = t * (1 - t) * abs(H[0, 1] - H[1, 0]) ** 2
            rows.append(
                dict(
                    model=name,
                    t=t,
                    detL=s.simplify(L.det()),
                    detH=s.simplify(H.det()),
                    normal=int(L * L.H == L.H * L),
                    unitary=int(H.applyfunc(s.simplify) == s.eye(2)),
                    B12=s.simplify(Ht[0, 1]),
                    B21=s.simplify(Ht[1, 0]),
                    cluster22=s.simplify(var2),
                    cluster44=varmax,
                    cyclic4_bad=sum(e != 0 for e in errs),
                    ABCD_CABD_1211=errs[4],
                    ABCD_CABD_1122=errs[3],
                    ABCD_CABD_1221=errs[6],
                )
            )
    return rows


def matrices():
    X = s.Matrix([[0, 1], [1, 0]])
    Z = s.diag(1, -1)
    e = s.eye(2)

    def kron(*x):
        return s.kronecker_product(*x)

    def parity(n):
        return kron(*([Z] * n))

    def c(n, j):
        return kron(*([Z] * j + [X] + [e] * (n - j - 1)))

    out = []
    # Three separated sites with two Majorana flavors each. Pauli strings stored by signature.
    for spin in ("0", "1/2"):
        G = [
            c(6, j) if spin == "1/2" else kron(*([e] * j + [X] + [e] * (5 - j))) for j in range(6)
        ]
        P = kron(e, Z, e, Z, e, Z)
        for twist in [0, 1]:
            A = [
                (I if twist and j % 2 else 1) * g * (P if twist else s.eye(64))
                for j, g in enumerate(G)
            ]

            def cb(a, b):
                return a * b - b * a

            def nz(M):
                return int(any(M))

            O = A[0] * A[1]
            U = A[2]
            V = A[4]
            beta = U * O * U.H
            K = A[0] * A[2] * A[0].H * A[2].H
            K2 = A[0] * A[3] * A[0].H * A[3].H
            ok(beta == V * O * V.H and U * beta * U.H == O, "probe independence")
            ok(all(a == a.H and a * a == s.eye(64) for a in A), "selfadjoint unitaries")
            ok(all(not nz(cb(O, A[j] * A[k])) for j in (2, 3) for k in (4, 5)), "even locality")
            out.append(
                dict(
                    spin=spin,
                    twist=twist,
                    beta_overlap=s.trace(O.H * beta) / 64,
                    relative_defect_norm2=s.trace(cb(O, U).H * cb(O, U)) / 64,
                    same_flavor=K[0, 0],
                    different_flavor=K2[0, 0],
                    bilocal_commutes=1,
                )
            )
    # finite-stage matrix algebra for the CAR twist
    stages = []
    for n in (2, 4, 6):
        # GF(2) signatures of Majoranas under multiplication by flavor parity
        T = s.eye(2 * n)
        for j in range(n):
            if j % 2:
                for i in range(2 * n):
                    T[i, 2 * j] += 1
                    T[i, 2 * j + 1] += 1
        ok((T * T - s.eye(2 * n)).applyfunc(lambda v: v % 2) == s.zeros(2 * n), "involution")
        stages.append(dict(modes=n, rank_mod2=2 * n, matrix_dim=2**n, monomials=2 ** (2 * n)))
    return out, stages


def charge():
    # X=Y1 P, X*=Y2* P with P interchanging species
    data = []
    for order in it.permutations(range(4)):
        signs = [1 if i < 2 else -1 for i in order]
        color = [(int(q < 0) + k) % 2 for k, q in enumerate(signs)]
        ds = []
        for pairs in match(tuple(range(4))):
            if all(signs[a] != signs[b] and color[a] == color[b] for a, b in pairs):
                ds.append(
                    s.prod(
                        R(1, (positions[order[a]] - positions[order[b]]) ** 2) for a, b in pairs
                    )
                )
        data.append(
            dict(
                order="".join(str(i + 1) for i in order),
                colors="".join(str(c + 1) for c in color),
                terms=len(ds),
                value=sum(ds),
            )
        )
    return data


def color_weights(p, eps):
    def sign(a, b):
        return eps * (1 if a == b else -1)

    cube = list(it.product(range(p), repeat=3))
    t = R(sum(sign(a, b) * sign(a, c) for a, b, c in cube), p**3)
    u = R(sum(sign(a, b) * sign(a, c) * sign(b, c) for a, b, c in cube), p**3)
    ok(t == R((p - 2) ** 2, p**2) and eps * u == 1 - 2 * R((p - 1) * (p - 2), p**2), "colors")
    return t, u


def colors():
    out = []
    for eps in [1, -1]:
        for p in range(1, 9):
            t, u = color_weights(p, eps)
            out.append(
                dict(
                    epsilon=eps,
                    law="Green",
                    param=p,
                    sandwich4=1,
                    mixed6=t,
                    triangle6=eps * u,
                    residual6=2 - 2 * t,
                    raw_local=int(eps * u == 1),
                )
            )
        for q in [-1, R(-1, 2), 0, R(1, 2), 1]:
            out.append(
                dict(
                    epsilon=eps,
                    law="q",
                    param=q,
                    sandwich4=1,
                    mixed6=q * q,
                    triangle6=eps * q**3,
                    residual6=2 - 2 * q * q,
                    raw_local=int(eps * q**3 == 1),
                )
            )
    return out


def fourdirs():
    e = [s.eye(4)[:, i] for i in range(4)]
    normals = [e[0]] + [(e[i] - e[i + 1]) / s.sqrt(2) for i in range(3)]

    def C(x):
        t, a, b, c = x
        return s.Matrix([[t + I * c, b + I * a], [-b + I * a, t - I * c]])

    W = [C(n) for n in normals]
    for i, j in it.combinations(range(4), 2):
        if normals[i].dot(normals[j]) == 0:
            ok(((W[i].H * W[j]) ** 2 + s.eye(2)).applyfunc(s.simplify) == s.zeros(2), "spin lift")
    out = []
    for idx, n in enumerate(normals):
        r = s.eye(4) - 2 * n * n.T
        tangent = next(x for x in e if n.dot(x) == 0)
        for eps in [1, -1]:
            for distance in (6, 19):
                xyz = [n, 2 * n, 3 * n + distance * tangent]
                gram = []
                for x in xyz:
                    z = x - r * x
                    g = 1 / z.dot(z) if eps == 1 else (C(z).H * W[idx])[0, 0] / z.dot(z) ** 2
                    gram.append(s.simplify(g))
                N = s.prod(gram)
                ok(N == R(1, 48 ** (2 if eps == 1 else 3)), "point norm")
                for law, parameter in [
                    ("plain", 1),
                    ("twist", 1),
                    ("Green", 2),
                    ("Green", 3),
                    ("q", R(1, 2)),
                    ("q", -eps),
                ]:
                    # species 0,1,2 are independent. Left slots are reversed on reflection.
                    words = [(2, 0, 1), (0, 1, 2)]

                    def entry(left, right):
                        full = left[::-1] + right
                        arcs = [(full.index(j), 3 + right.index(j)) for j in range(3)]
                        cross = [
                            (i, j)
                            for i, j in it.permutations(range(3), 2)
                            if arcs[i][0] < arcs[j][0] < arcs[i][1] < arcs[j][1]
                        ]

                        def factor(col, i, j):
                            if law == "plain":
                                return eps
                            if law == "twist":
                                return eps * (-1) ** ((i == 1) + (j == 1))
                            if law == "q":
                                return parameter
                            return eps * (1 if col[i] == col[j] else -1)

                        size = parameter if law == "Green" else 1
                        return s.simplify(
                            N
                            * sum(
                                s.prod(factor(col, i, j) for i, j in cross)
                                for col in it.product(range(size), repeat=3)
                            )
                            / size**3
                        )

                    M = s.Matrix(2, 2, lambda i, j: entry(words[i], words[j]))
                    ok(M == M.H and M.det() >= 0, "PSD")
                    out.append(
                        dict(
                            normal=idx,
                            spin="0" if eps == 1 else "1/2",
                            R=distance,
                            law=law,
                            param=parameter,
                            G00=M[0, 0],
                            G01=M[0, 1],
                            G11=M[1, 1],
                            min_eig=min(M.eigenvals()),
                            normalized_diff=(M[0, 0] + M[1, 1] - 2 * M[0, 1]) / N,
                        )
                    )
    return out


def implications():
    out = []
    for n in (4, 6, 8, 10):
        # Order of A_n from the orbit of all adjacent three-cycles (Schreier-Sims).
        from sympy.combinatorics import Permutation, PermutationGroup

        G = PermutationGroup([Permutation(j, j + 1, j + 2, size=n) for j in range(n - 2)])
        H = PermutationGroup(
            [
                Permutation(j, j + 2, size=n) * Permutation(j + 1, j + 3, size=n)
                for j in range(n - 3)
            ]
        )
        ok(
            G.order() == s.factorial(n) / 2 and H.order() == s.factorial(n // 2) ** 2 / 2,
            "group order",
        )
        out.append(
            dict(n=n, even_blocks=H.order(), triples=G.order(), ratio=G.order() // H.order())
        )
    return out


def state_tests():
    x, y = s.symbols("x y", real=True)
    A = s.Matrix([[0, x], [x, 0]])
    B = s.Matrix([[0, y + I * x / 2], [y - I * x / 2, 0]])
    F = A * A - I * (A * B - B * A)
    ok(F.applyfunc(s.expand) == s.diag(0, 2 * x**2), "separation defect")
    data = []
    for c, d in [(1, 1), (2, 1), (1, 2)]:
        T = s.Matrix([[0, c], [d, 0]])
        C = T * T.H
        D = T.H * T
        data.append(
            dict(
                c=c,
                d=d,
                Bpm=C[0, 0],
                Bmp=D[0, 0],
                rank=T.rank(),
                S4_same_order=(T * C * T.H)[0, 0] - C[0, 0] ** 2,
                S4_reversed=(T * D * T.H)[0, 0] - C[0, 0] * D[0, 0],
            )
        )
    return data


# III. Finite algebras, modular transport and charge sectors.
def check(eq, msg):
    if not eq:
        raise ArithmeticError(msg)


def eye(n):
    return s.SparseMatrix(s.eye(n))


def diag(v):
    return s.SparseMatrix(len(v), len(v), {(i, i): x for i, x in enumerate(v) if x != 0})


def kron(*args):
    M = eye(1)
    for B in args:
        M = s.SparseMatrix(
            M.rows * B.rows,
            M.cols * B.cols,
            {
                (i * B.rows + k, j * B.cols + l): x * y
                for i, j, x in M.row_list()
                for k, l, y in s.SparseMatrix(B).row_list()
            },
        )
    return M


def unit(n, i, j):
    return s.SparseMatrix(n, n, {(i, j): 1})


X = s.SparseMatrix([[0, 1], [1, 0]])
Z = diag([1, -1])
Y = -I * Z * X


def zero(A):
    return not A.todok()


def trnorm(A, w):
    return s.simplify(sum(w[j] * s.conjugate(x) * x for i, j, x in A.row_list()))


def local(kind, d):
    # Left physical cell has two modes. Identical right cell; purification partners are traced out.
    car = kind == "CAR"
    sg = -1 if car else 1
    ann = s.SparseMatrix(d, d, {(i - 1, i): s.sqrt(i) for i in range(1, d)})
    x = ann + ann.H
    h = diag([(-1) ** k for k in range(d)])
    L = eye(d)
    a = kron(x, L)
    b = kron(h if car else L, x)
    D = d * d
    K = eye(D)
    grade = kron(h, h)
    P = kron(L, h)
    pairs = list(product(range(d), repeat=2))
    w = [Q(1, 2**u * 3**v) for u, v in pairs]
    w = [p / sum(w) for p in w]
    ww = [l * r for l in w for r in w]
    corrected = ann * ann.H - sg * ann.H * ann - L
    check(
        corrected == (s.SparseMatrix(d, d, {}) if car else -d * unit(d, d - 1, d - 1)),
        "mode boundary",
    )
    lhs = kron(a, K)
    lhs2 = kron(b, K)
    rhs = kron(grade if car else K, b)
    rhs2 = kron(grade if car else K, a)
    PP = kron(P, P)
    obs = []
    for t in [0, 1]:
        U, V, W, R = (
            (lhs, lhs2, rhs, rhs2)
            if not t
            else (lhs * PP, I * lhs2 * PP, I * rhs * PP, rhs2 * PP)
        )
        O = U * V
        com = U * W - sg * W * U
        mix = O * R - R * O
        expected = 1 - 2 * t
        check(zero(U * W - expected * sg * W * U) and zero(O * R - expected * R * O), "exchange")
        check(zero(O * (W * R) - (W * R) * O), "even locality")
        # probe-independent fixed-point observable (pair of a fields, possibly equal)
        check(zero((U * U) * R - R * (U * U)), "fixed algebra")
        q4 = trnorm(com, ww)
        q6 = trnorm(mix, ww)
        obs.append(
            dict(
                kind=kind,
                levels=d,
                twist=t,
                exchange4=sg * expected,
                norm4_sq=q4,
                relative6=expected,
                norm6_sq=q6,
                normalized4=s.cancel(q4 / trnorm(W * U, ww)),
                normalized6=s.cancel(q6 / trnorm(R * O, ww)),
                boundary_top=corrected[d - 1, d - 1],
                fixed_comm_sq=0,
            )
        )
    # Exact GNS matrix-unit basis |ij) = Eij/sqrt(w_j) with parity(i)=parity(j).
    basis = [(i, j) for i, j in product(range(D), repeat=2) if grade[i, i] == grade[j, j]]
    indices = {pair: i for i, pair in enumerate(basis)}
    factors = []
    betas = []
    eigs = []
    for i, j in basis:
        k = next(k for k in range(D) if grade[k, k] != grade[i, i])
        E = unit(D, i, j)
        f = (unit(D, i, k) * P) * (unit(D, k, j) * P)
        # remote parity squares to 1, so the product in the doubled state is local
        phase = f[i, j]
        check(f == phase * E and abs(phase) == 1, "even reconstruction")
        factors.append(phase)
        betas.append(P[i, i] * P[j, j])
        eigs.append(w[i] / w[j])
    N = len(basis)
    u = diag(factors)
    J = s.SparseMatrix(N, N, {(indices[j, i], k): 1 for k, (i, j) in enumerate(basis)})
    S = J * diag([s.sqrt(x) for x in eigs])
    # Recompute star in the twisted product basis, then transport back.
    St = s.SparseMatrix(
        N,
        N,
        {
            (indices[j, i], k): s.conjugate(factors[k])
            * s.sqrt(w[i] / w[j])
            / factors[indices[j, i]]
            for k, (i, j) in enumerate(basis)
        },
    )
    Delta = St.H * St
    Jt = St * diag([1 / s.sqrt(Delta[k, k]) for k in range(N)])
    check(u * St * u.T == S and u * Jt * u.T == J and u * Delta * u.H == diag(eigs), "modular")
    check(zero(J * diag(eigs) * J - diag([1 / x for x in eigs])), "Tomita identity")
    fixed = [k for k, v in enumerate(betas) if v == 1]
    check(all(indices[basis[k][::-1]] in fixed for k in fixed), "fixed GNS")
    vac = s.SparseMatrix(N, 1, {(k, 0): s.sqrt(w[i]) for k, (i, j) in enumerate(basis) if i == j})
    vact = s.SparseMatrix(
        N,
        1,
        {
            (k, 0): s.conjugate(factors[k]) * s.sqrt(w[i])
            for k, (i, j) in enumerate(basis)
            if i == j
        },
    )
    check(u * vact == vac and vac.H * vac == eye(1), "vacuum transport")
    mod = dict(
        kind=kind,
        levels=d,
        dimA=N,
        dimAP=len(fixed),
        beta_neg=N - len(fixed),
        delta_min=min(eigs),
        delta_max=max(eigs),
        delta_one=eigs.count(1),
        S_diff=0,
        J_diff=0,
        Delta_diff=0,
        omega_diff=(u * vact - vac).norm(),
    )
    spec = [
        dict(
            kind=kind,
            levels=d,
            i=i,
            j=j,
            J_to=indices[j, i],
            delta=eigs[k],
            phase=factors[k],
            beta=betas[k],
            weight=w[j],
        )
        for k, (i, j) in enumerate(basis)
    ]
    return obs, mod, spec


def rotor():
    out = []
    for n in range(2, 7):
        B = s.zeros(4 * n)
        F = s.zeros(n)
        G = s.zeros(n)
        for j in range(n):
            G[(j + 1) % n, j] = 1
            if j + 1 < n:
                F[j + 1, j] = 1
        for twist in (0, 1):
            v = Z if twist else eye(2)
            b = s.kronecker_product(v, v)
            for boundary, T in [("open", F), ("cyclic", G)]:
                B = s.kronecker_product(T, b)
                H = s.diag(*range(n))
                out.append(
                    dict(
                        n=n,
                        twist=twist,
                        boundary=boundary,
                        unit_defect=(s.eye(n) - T * T.H).rank(),
                        charge_defect=(H * T - T * H - T).rank(),
                        dim=4 * n,
                        fixed=4 * n - (B - s.eye(4 * n)).rank(),
                        char=str(B.charpoly(s.Symbol("x")).as_expr().factor()),
                        remote_plus=4 if not twist else 2,
                        remote_minus=0 if not twist else 2,
                    )
                )
    return out


def matrix_shift(n, j, sign=1):
    words = list(product(range(3), repeat=n))
    idx = {w: i for i, w in enumerate(words)}
    return s.SparseMatrix(
        3**n,
        3**n,
        {
            (idx[tuple((sign * a + (k == j)) % 3 for k, a in enumerate(w))], i): 1
            for i, w in enumerate(words)
        },
    )


def obstruction():
    out = []
    for n in [2, 3, 4]:
        words = list(product(range(3), repeat=n))
        q = [sum(w) % 3 for w in words]
        sub = [i for i, k in enumerate(q) if k != 2]
        A = matrix_shift(n, 0, -1)
        B = matrix_shift(n, 1, -1)
        check(A * A == eye(3**n) and B * B == eye(3**n), "unitarity")
        for i in sub:
            j = next(k for k in sub if A[k, i])
            check(q[j] == 1 - q[i], "odd sector")
        check(all(q[i] == q[j] for i, j, v in (A * B).row_list()), "neutral")
        # A distant clock probe sees inversion exactly.
        D = diag([w[-1] for w in words])
        check(A * D * A.H == diag([(-w[-1]) % 3 for w in words]), "remote inversion")
        # An alternative odd unitary switches by +1 or -1 according to the sector.
        # It commutes with all distant observables but its two-site products depend on that sector.
        E = [diag([int(x == t) for x in q]) for t in (0, 1)]
        S, T = (matrix_shift(n, i) for i in (0, 1))
        L = S * E[0] + S.H * E[1]
        R = T * E[0] + T.H * E[1]
        check(L == L.H and R == R.H and L * L == R * R == E[0] + E[1], "trial selfadjoint units")
        W = L.H * R
        check(W == S.H * T * E[0] + S * T.H * E[1], "sector dependent product")
        shifts = []
        for sector in range(2):
            moves = {(words[i][0] - words[j][0]) % 3 for i, j, _ in (W * E[sector]).row_list()}
            check(len(moves) == 1, "clock character")
            shifts.append(moves.pop())
        check(shifts == [2, 1], "opposite clock phases")
        # Compare the unique full local representatives on the two sites.
        D0, D1 = matrix_shift(2, 0), matrix_shift(2, 1)
        gap = D0.H * D1 - D0 * D1.H
        out.append(
            dict(
                sites=n,
                full=len(q),
                selected=len(sub),
                q0=q.count(0),
                q1=q.count(1),
                q2_selected=0,
                inversion_intertwiner_rank_max=q.count(0),
                missing_rank=q.count(1),
                delta_shift=(1) % 3,
                beta_delta_shift=(-1) % 3,
                trial_rank=W.rank(),
                trial_phase_q0=shifts[0],
                trial_phase_q1=shifts[1],
                two_site_gap_rank=gap.rank(),
            )
        )
    return out


def su2():
    spec = []
    exchange = []
    for n in range(1, 5):
        words = list(product((0, 1), repeat=n))
        lookup = {v: i for i, v in enumerate(words)}
        dim = 2**n

        def perm(p):
            return s.SparseMatrix(
                dim, dim, {(lookup[tuple(w[i] for i in p)], j): 1 for j, w in enumerate(words)}
            )

        mats = [perm(p) for p in permutations(range(n))]
        # Independent permutation matrices spanning the SU(2) commutant
        mat = s.Matrix.hstack(*(s.Matrix(m).reshape(dim**2, 1) for m in mats))
        piv = mat.rref()[1]
        M = mat[:, list(piv)]
        left = (M.T * M).inv() * M.T
        cols = []

        def prefix(A):
            return s.kronecker_product(s.eye(2), A)

        R = [s.kronecker_product(unit(2, k, 0)[:, 0], eye(dim)) for k in (0, 1)]
        check(sum((r * r.H for r in R), s.zeros(2 * dim)) == s.eye(2 * dim), "range cover")
        check(
            all(
                R[i].H * R[j] == s.eye(dim) * int(i == j) for i, j in product(range(2), repeat=2)
            ),
            "Cuntz blocks",
        )
        for j in piv:
            A = mats[j]
            pref = sum((r * A * r.H for r in R), s.zeros(2 * dim))
            check(pref == prefix(A), "prefix embedding")
            tail = (A[::2, ::2] + A[1::2, 1::2]) / 2
            v = prefix(tail).reshape(dim**2, 1)
            check(M * left * v == v, "commutant stable")
            cols.append(left * v)
        T = s.Matrix.hstack(*cols)
        for twist in (0, 1):
            # neutral spectator qubit
            P = Z if twist else eye(2)
            b = s.kronecker_product(P, P)
            C = s.kronecker_product(T, b)
            spec.append(
                dict(
                    n=n,
                    twist=twist,
                    invariants=len(piv),
                    domain=C.rows,
                    rectangular_codomain=4 * s.catalan(n + 1),
                    rank=C.rank(),
                    eig_one=C.rows - (C - s.eye(C.rows)).rank(),
                    eig_minus=C.rows - (C + s.eye(C.rows)).rank(),
                    char=str(C.charpoly(s.Symbol("x")).as_expr().factor()),
                    remote_fixed=4 if not twist else 2,
                    remote_odd=2 if twist else 0,
                )
            )
        if n == 2:
            F = perm([1, 0])
            sing = s.Matrix([0, 1, -1, 0]) / s.sqrt(2)
            check(F * sing == -sing, "singlet")
            # eigenvalues of the exchange operator on the two copies
            for sign in (1, -1):
                J = sign * F
                t = (J[::2, ::2] + J[1::2, 1::2]) / 2
                check(t == sign * s.eye(2) / 2, "partial trace")
                exchange.append(
                    dict(
                        sign=sign,
                        plus=4 - (J - s.eye(4)).rank(),
                        minus=4 - (J + s.eye(4)).rank(),
                        singlet=-sign,
                        partial_trace=t[0, 0],
                    )
                )
    return spec, exchange


def centralizer():
    # Signed Pauli rotations about x,y,z by pi/2 form a finite test subset of SO(3).
    rot = [
        s.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]]),
        s.Matrix([[0, 0, 1], [0, 1, 0], [-1, 0, 0]]),
        s.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
    ]
    B = s.Matrix(3, 3, s.symbols("b:9"))
    eq = [z for M in rot for z in M * B - B * M]
    rank = s.linear_eq_to_matrix(eq, list(B))[0].rank()
    twist = s.diag(-1, -1, 1)
    return dict(
        centralizer_linear_dimension=9 - rank,
        proper_orthogonal_scalars=[k for k in (-1, 1) if k**3 == 1],
        pair_signs=[k for k in (-1, 1) if k**2 == k],
        twist_commutator_ranks=[(M * twist - twist * M).rank() for M in rot],
    )


def probes():
    # Neutral probe T=X and the two-insertion presentation T=i ZY on an external cell.
    rows = []
    for flavor in ("U1", "SU2"):
        for tw in [0, 1]:
            P = Z if tw else eye(2)
            if flavor == "SU2":
                R = [kron(unit(2, i, 0)[:, 0], P) for i in (0, 1)]
                dim = 1
            else:
                S = s.SparseMatrix(5, 5, {(j + 1, j): 1 for j in range(4)})
                R = [kron(S, P)]
                dim = 5
            values = []
            for T in (X, I * Z * Y, Z):
                dom = kron(eye(dim), T)
                ran = kron(eye(R[0].rows // 2), T)
                com = [ran * r - r * dom for r in R]
                values.append(
                    s.cancel(
                        sum((m.H * m).trace() for m in com) / sum((r.H * r).trace() for r in R)
                    )
                )
            rows.append(
                dict(kind=flavor, twist=tw, norm4=values[0], norm6=values[1], fixed=values[2])
            )
    return rows


def angular_control():
    # Independent separated-point check: hyperoctahedral scalar D phi.
    t = s.symbols("t0:4")
    u = s.Symbol("u")
    rows = []
    for label, point in [("axis", (1, 0, 0, 0)), ("diagonal", (Q(1, 2),) * 4)]:
        # Homogeneous degree 8 term of |x+t|^{-2} by the geometric series.
        linear = 2 * sum(x * y for x, y in zip(t, point))
        quad = sum(x**2 for x in t)
        total = 0
        for i, j in product(range(4), repeat=2):
            if i == j:
                total += s.factorial(8) * s.series(
                    1 / (1 + 2 * point[i] * u + u**2), u, 0, 9
                ).coeff(u, 8)
            else:
                small = {t[k]: 0 for k in range(4) if k not in (i, j)}
                P = linear.subs(small)
                B = quad.subs(small)
                poly = sum(
                    (-1) ** k * s.binomial(k, 8 - k) * P ** (2 * k - 8) * B ** (8 - k)
                    for k in range(4, 9)
                )
                total += s.factorial(4) ** 2 * s.expand(poly).coeff(t[i], 4).coeff(t[j], 4)
        rows.append(dict(direction=label, covariance=total))
    check(rows[0]["covariance"] != rows[1]["covariance"], "missing continuous covariance")
    return rows


def polar_control():
    # Obtain the label part of Theta from a numerical polar decomposition.
    rows = []
    for j, n in enumerate(NORMALS):
        for kind, (d, eps) in KINDS.items():
            for eta in (eps, -eps):
                for u in (0.75, 4.0):
                    M = np.zeros((2 * d, 2 * d), complex)
                    M[:d, d:] = kernel(kind, -u * n)
                    M[d:, :d] = eta * kernel(kind, u * n).T
                    U, H = scipy.linalg.polar(M)
                    A = U.conj()
                    V = refl(kind, n)
                    expect = np.zeros_like(A)
                    expect[:d, d:] = eps * V.T
                    expect[d:, :d] = eta * V

                    def err(B):
                        return float(np.max(abs(B)))

                    rows.append(
                        dict(
                            kind=kind,
                            normal=j,
                            u=u,
                            eta=eta,
                            expected_square=eps * eta,
                            min_singular=np.linalg.eigvalsh(H)[0],
                            label_error=err(A - expect),
                            square_error=err(
                                np.einsum("ij,jk->ik", A, A.conj()) - eps * eta * np.eye(2 * d)
                            ),
                            polar_error=err(np.einsum("ji,jk->ik", A, M) - H),
                        )
                    )
    check(
        all(np.isfinite(v) for row in rows for k, v in row.items() if k.endswith("error")),
        "nonfinite polar data",
    )
    return rows


# Revision I. Recover the sign classes from lifts of the regular action.
# Neither the Clifford factors nor central.csv enter this computation.
def presentation_audit(out):
    def step(g, i):
        v = list(g)
        if i == 0:
            v[0] *= -1
        else:
            v[i - 1], v[i] = v[i], v[i - 1]
        return tuple(v)

    # A spanning tree fixes the section, with the four lifts left free up to gauge.
    identity = (1, 2, 3, 4)
    vertices = [identity]
    index = {identity: 0}
    tree = []
    edges = []
    for g in vertices:
        row = []
        for i in range(4):
            h = step(g, i)
            if h not in index:
                index[h] = len(vertices)
                vertices.append(h)
                tree.append(4 * index[g] + i)
            row.append(index[h])
        edges.append(row)
    N = len(vertices)
    check(N == 384, "hyperoctahedral action")
    powers = {(0, 1): 4, (0, 2): 2, (0, 3): 2, (1, 2): 3, (1, 3): 2, (2, 3): 3}
    relators = [(i, i) for i in range(4)] + [ij * m for ij, m in powers.items()]
    # Low bits are signs of the ten Coxeter relators. Each high bit
    # records the voltage on a directed edge in the Cayley graph.
    k = len(relators)
    pivots = {}

    def insert(row):
        while row:
            j = row.bit_length() - 1
            if j not in pivots:
                pivots[j] = row
                return
            row ^= pivots[j]

    for e in tree:
        insert(1 << (k + e))
    for g in range(N):
        for j, word in enumerate(relators):
            row = 1 << j
            u = g
            for i in word:
                row ^= 1 << (k + 4 * u + i)
                u = edges[u][i]
            check(u == g, "Coxeter word closure")
            insert(row)
    order = sorted(pivots)
    check(all(i in pivots for i in range(k, k + 4 * N)), "unique section at fixed signs")
    admissible = []
    for t in range(1 << k):
        if not any((t & pivots[j]).bit_count() % 2 for j in order if j < k):
            admissible.append(t)
    # Changing each simple lift by the kernel involution.
    changes = set()
    for mask in range(16):
        changes.add(
            sum((sum((mask >> i) & 1 for i in w) % 2) << j for j, w in enumerate(relators))
        )
    orbits = {min(t ^ d for d in changes) for t in admissible}
    check(all((t ^ d) in admissible for t in admissible for d in changes), "gauge orbit")
    lifts = []
    for t in admissible:
        if any(((t >> j) & 1) and len(w) == 6 for j, w in enumerate(relators)):
            continue
        u = t
        for j in order:
            if j >= k:
                u |= ((u & pivots[j]).bit_count() % 2) << j
        bits = [(t >> j) & 1 for j in range(k)]
        a0, a1, a2, a3, d01, p02, p03, _, p13, _ = bits
        cs = p02 ^ a0 ^ a2
        cl = p13 ^ a1 ^ a3
        check(a1 == a2 == a3 and cs == p03 ^ a0 ^ a3, "conjugacy constraint")
        signs = [(-1) ** v for v in (a0, a1, cs, cl, d01)]
        lifts.append(
            dict(
                relators="".join(map(str, bits)),
                a0=signs[0],
                aL=signs[1],
                c02=signs[2],
                c13=signs[3],
                d01=signs[4],
                survives=int(a0 == a1 == 0 and cs == cl == d01),
                edge_hex=f"{u >> k:0{N}x}",
            )
        )
    check(len(lifts) == len(orbits), "one representative per gauge orbit")
    # Howlett--Boyd formula. Compute components using the Coxeter diagram.
    pairs = [ij for ij, m in powers.items() if m == 2]
    odd = [ij for ij, m in powers.items() if m % 2]
    even = [ij for ij, m in powers.items() if m != 2 and m % 2 == 0]
    links = [
        (a, b) for a, b in it.combinations(pairs, 2) if tuple(sorted(set(a) ^ set(b))) in odd
    ]

    def components(nodes, links):
        marks = {x: i for i, x in enumerate(nodes)}
        for a, b in links:
            old, new = marks[a], marks[b]
            marks = {x: new if m == old else m for x, m in marks.items()}
        return len(set(marks.values()))

    h1 = components(range(4), odd)
    cycles = len(odd) - 4 + h1
    h2 = components(pairs, links) + len(even) + cycles
    stats = dict(
        vertices=N,
        columns=k + 4 * N,
        tree_edges=len(tree),
        relator_rows=k * N,
        rank=len(order),
        free=k + 4 * N - len(order),
        gauge_size=len(changes),
        compatible=len(admissible),
        orbits=len(orbits),
        odd_graph=odd,
        even_edges=even,
        commuting_vertices=pairs,
        commuting_edges=links,
        odd_cycles=cycles,
        H1_rank=h1,
        H2_rank=h2,
        UCT_rank=h1 + h2,
    )
    check(2 ** (h1 + h2) == len(orbits), "UCT versus presentation")
    js(out / "cohomology.json", stats)
    return lifts


def dirac_gaps():
    # Store scaled quantities too, retaining the difference for large u.
    rows = []
    for u in [0.001, 0.01, 0.1, 0.25, 0.5, 0.75, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0]:
        f = kv(1, u) / u
        uh = kv(2, u) / u
        scaled = (scipy.special.kve(2, u) - scipy.special.kve(1, u)) / u
        check(uh > f > 0 and scaled > 0, "strict Dirac gap")
        rows.append(
            dict(u=u, f=f, uh=uh, gap=uh - f, scaled_gap=scaled, relative_gap=(uh - f) / f)
        )
    return rows


def gaussian_weyl():
    # Single tangential Fourier fibre E=1. Delta times log(2), 2 log(2),
    # 3 log(2). Evaluate the joint real Gaussian characteristic function.
    times = (-1, -2, -3, 1, 2, 3)
    coeffs = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (1, 0, 1)]
    cov = s.Matrix(6, 6, lambda i, j: Q(1, 2 ** (1 + abs(times[i] - times[j]))))
    check(cov.is_positive_definite, "positive OU covariance")
    rows = []
    matrix = np.empty((len(coeffs), len(coeffs)))
    for i, a in enumerate(coeffs):
        for j, b in enumerate(coeffs):
            v = s.Matrix(tuple(-z for z in a) + b)
            exponent = -(v.T * cov * v)[0] / 2
            matrix[i, j] = np.exp(float(exponent))
            rows.append(dict(i=i, j=j, exponent=exponent, entry=matrix[i, j]))
    check(np.linalg.eigvalsh(matrix)[0] > -1e-13, "Gaussian Weyl reflection Gram")
    return rows


def run(target, against):
    target.mkdir(parents=True, exist_ok=False)
    path = target / "results"
    path.mkdir()
    data = {}
    rows = []
    points = []
    for j, n in enumerate(NORMALS):
        for i, x in enumerate(frame(n)[0]):
            points.append(
                dict(
                    normal=j,
                    site=i,
                    **{"n%d" % h: v for h, v in enumerate(n)},
                    **{"x%d" % h: v for h, v in enumerate(x)},
                )
            )
        for kind, name, eta, a, b, law, par in cases():
            B, T = blocks(kind, n, eta, a, b, law, par)
            assert np.allclose(np.einsum("ij,jk->ik", T, T.conj()), a * b * np.eye(len(T)))
            for k, H in B.items():
                data[f"{kind}_{name}_n{j}_{k}"] = H
            d, eps = KINDS[kind]
            rows.append(
                dict(
                    kind=kind,
                    case=name,
                    normal=j,
                    d=d,
                    epsilon=eps,
                    eta=eta,
                    a=a,
                    b=b,
                    theta_square=a * b,
                    law=law,
                    param=par,
                    **analyze(B),
                )
            )
    save_csv(path / "tests.csv", rows)
    save_csv(path / "points.csv", points)
    np.savez_compressed(path / "grams.npz", **data)
    exact(path)
    summary = dict(
        normals=4,
        rows=len(rows),
        blocks=len(data),
        cases=len(list(cases())),
        first_full={
            c: sum(r["first_full"] == c for r in rows)
            for c in sorted({x["first_full"] for x in rows})
        },
        first_diagonal={
            c: sum(r["first_diagonal"] == c for r in rows)
            for c in sorted({x["first_diagonal"] for x in rows})
        },
    )
    m, st = matrices()
    S, ex = su2()
    moments = []
    mods = []
    spec = []
    for kind, d in [("CAR", 2), ("CCR_cut", 2), ("CCR_cut", 3), ("CCR_cut", 4), ("CCR_cut", 5)]:
        a, b, c = local(kind, d)
        moments += a
        mods.append(b)
        spec += c
    tables = dict(
        mixing=mix(),
        operators=m,
        car_stages=st,
        u1=charge(),
        colors=colors(),
        grams=fourdirs(),
        groups=implications(),
        charged_shift=state_tests(),
        moments=moments,
        modular=mods,
        units=spec,
        rotor=rotor(),
        obstruction=obstruction(),
        su2=S,
        exchange=ex,
        probes=probes(),
        angular=angular_control(),
        polar=polar_control(),
        presentation=presentation_audit(path),
        dirac_gap=dirac_gaps(),
        gaussian_weyl=gaussian_weyl(),
    )
    for name, records in tables.items():
        save_csv(path / (name + ".csv"), records)
    js(path / "centralizer.json", centralizer())
    js(
        path / "sign_audit.json",
        [
            dict(kappa=k, trial=t, relative_Q=k * t, allowed=k * t > 0)
            for k, t in it.product((1, -1), repeat=2)
        ],
    )
    counts = {p.stem: len(p.read_text().splitlines()) - 1 for p in sorted(path.glob("*.csv"))}
    summary.update(
        csv_rows=counts, total_rows=sum(counts.values()), data_files=len(list(path.iterdir()))
    )
    js(target / "summary.json", summary)
    js(
        target / "environment.json",
        dict(
            python=platform.python_version(),
            platform=platform.platform(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            sympy=sy.__version__,
            source_sha256=sha(Path(__file__)),
            randomness="none",
            blas_threads_requested=1,
        ),
    )
    hashes = {p.name: sha(p) for p in sorted(path.iterdir())}
    js(target / "data_hashes.json", hashes)
    print(json.dumps(summary))
    if against is not None:
        other = json.loads((against / "data_hashes.json").read_text())
        compare = {
            k: (v == other.get(k) == sha(against / "results" / k)) for k, v in hashes.items()
        }
        equal = all(compare.values()) and set(hashes) == set(other)
        js(target / "comparison.json", dict(equal=equal, files=compare))
        print("byte comparison", equal)
        if not equal:
            raise SystemExit(1)


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("target", type=Path)
    arg.add_argument("--against", type=Path)
    ns = arg.parse_args()
    run(ns.target, ns.against)
