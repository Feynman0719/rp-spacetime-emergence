"""Independent, read-only audit of the stored reflection data. No source imports."""

from pathlib import Path
import csv, json, hashlib, itertools as it, math, sys
from fractions import Fraction
from functools import lru_cache
import numpy as np
import mpmath as mp
import sympy as s
from itertools import product, permutations

F = Fraction

root = Path(__file__).resolve().parent


def load(name):
    return json.loads((root / name).read_text())


def table(name):
    with (root / "results" / name).open() as f:
        return list(csv.DictReader(f))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(ok, desc):
    if not ok:
        raise ValueError(desc)
    print("PASS", desc)


def same(x, y, what):
    if not np.allclose(x, y, atol=3e-12, rtol=3e-12):
        raise ValueError((what, np.max(np.abs(x - y))))


js = load


def rows(tab):
    return table(tab + ".csv")


def equal(a, b):
    if a != b:
        raise ValueError((a, b))


eq = equal


def ints(r, *keys):
    return tuple(int(r[k]) for k in keys)


def passed(msg):
    print("PASS", msg)


def main():
    print(
        "Python",
        sys.version.split()[0],
        "NumPy",
        np.__version__,
        "SymPy",
        s.__version__,
        "mpmath",
        mp.__version__,
    )
    hashes = {p.name: sha(p) for p in sorted((root / "results").iterdir()) if p.is_file()}
    check(
        hashes == load("data_hashes.json") == load("repeat/data_hashes.json")
        and load("repeat/comparison.json") == dict(equal=True, files={k: True for k in hashes}),
        "two matching runs, %d data files" % len(hashes),
    )
    check(
        sha(root / "code/reproduce.py")
        == load("environment.json")["source_sha256"]
        == load("repeat/environment.json")["source_sha256"],
        "producer digest for both runs",
    )
    # Match the embedded historical digest list, with no access to parent projects.
    provenance = load("provenance.json")
    prior = {k: v for run in provenance.values() for k, v in run["matched_outputs"].items()}
    check(
        len(provenance) == 3
        and len(prior) == 26
        and prior == {k: v for k, v in hashes.items() if k in prior},
        "26 matching historical payloads against the local provenance record",
    )
    base = load("original_data_hashes.json")
    equal(len(base), 28)
    equal(
        set(hashes) - set(base),
        {"dirac_gap.csv", "presentation.csv", "cohomology.json", "gaussian_weyl.csv"},
    )
    check(
        all(hashes[k] == v for k, v in base.items()),
        "all 28 base-edition result payloads preserved",
    )
    weyl = [
        r
        for r in rows("tests")
        if (r["case"], r["kind"], r["normal"]) == ("retuned", "Weyl", "0")
    ]
    check(
        len(weyl) == 1 and abs(float(weyl[0]["Q13_res"]) - 0.066580763) < 5e-10,
        "retuned Weyl n0 adjoint defect 0.066580763 (rounded)",
    )
    counts = {p.stem: len(rows(p.stem)) for p in (root / "results").glob("*.csv")}
    equal(load("summary.json")["csv_rows"], counts)
    equal(load("summary.json")["total_rows"], sum(counts.values()))
    equal(load("summary.json")["data_files"], len(hashes))
    check(len(counts) == 27 and sum(counts.values()) == 1120, "27 CSV tables, 1120 records")
    reflections()
    states()
    nets()
    controls()
    check_presentation()
    analytic_controls()
    print("All checks passed.")


def reflections():
    R = table("tests.csv")
    Z = np.load(root / "results" / "grams.npz", allow_pickle=False)
    S = load("summary.json")
    check(
        S == load("repeat/summary.json")
        and len(R) == S["rows"] == 160
        and len(Z.files) == S["blocks"] == 1280
        and len(set((r["kind"], r["case"], r["normal"]) for r in R)) == 160,
        "160 unique tests and 1280 constituent blocks",
    )
    P = table("points.csv")
    unit = np.eye(4)
    ns = [unit[0]] + [(unit[i] - unit[i + 1]) / math.sqrt(2) for i in range(3)]
    sites = []
    for j, n in enumerate(ns):
        rows = [r for r in P if int(r["normal"]) == j]
        X = np.array([[float(r["x%d" % k]) for k in range(4)] for r in rows])
        same(X @ n, [2, 2, 2.25, 2.5], "positive heights")
        same(X[0], 2 * n, "base point")
        same(np.linalg.norm(X[0] - X[1]), 0.75, "equal time")
        for r in rows:
            same([float(r["n%d" % k]) for k in range(4)], n, "B4 normal")
        sites.append(X)
    check(len(P) == 16, "four independent roots, all sites in open half-spaces")
    mp.mp.dps = 45

    @lru_cache(None)
    def radial(s):
        # Recompute K1/r and its first two derivatives via recurrences in K0,K1.
        r = mp.mpf(str(round(s, 12)))
        f = mp.besselk(1, r) / r
        h = (mp.besselk(0, r) + 2 * f) / r**2
        return float(f), float(h), float((f + 4 * h) / r**2)

    def coord(x):
        a, b, c, d = x
        W = np.array([[a + 1j * d, c + 1j * b], [-c + 1j * b, a - 1j * d]])
        D = np.zeros((4, 4), complex)
        D[:2, 2:] = W
        D[2:, :2] = W.conj().T
        return W, D

    @lru_cache(None)
    def ref(kind, j):
        n = ns[j]
        X = sites[j]
        w, g = coord(n)
        eye = np.eye(4)
        V = {"scalar": np.ones((1, 1)), "Weyl": w, "Proca": eye - 2 * np.outer(n, n), "Dirac": g}[
            kind
        ]
        d = len(V)

        def K(x):
            t = np.linalg.norm(x)
            if kind == "scalar":
                return np.array([[1 / t**2]])
            u, v = coord(x)
            if kind == "Weyl":
                return u.conj().T / t**4
            f, h, l = radial(t)
            if kind == "Dirac":
                return f * eye + h * v
            return (f + h) * eye - l * np.outer(x, x)

        A = np.zeros((8 * d, 8 * d), complex)
        B = A.copy()
        for i, x in enumerate(X):
            for k, y in enumerate(X):
                u = slice(2 * d * i, 2 * d * i + d)
                v = slice(2 * d * k, 2 * d * k + d)
                l = slice(2 * d * i + d, 2 * d * (i + 1))
                m = slice(2 * d * k + d, 2 * d * (k + 1))
                z = y - x + 2 * (x @ n) * n
                A[u, v] = (K(z) @ V).T
                A[l, m] = V @ K(-z)
                if i != k:
                    B[u, m] = K(x - y)
        return A, B

    def audit(H, label, row):
        diff = np.max(abs(H - H.conj().T))
        eig = np.linalg.eigvalsh((H + H.conj().T) / 2)
        cutoff = 1.0e-10 * max(1, np.max(abs(eig)))
        state = "NH" if diff > cutoff else "NEG" if eig[0] < -cutoff else "PSD"
        if row[label + "_status"] != state:
            raise ValueError((label, state))
        for k, a in [
            ("min_H", eig[0]),
            ("max_H", eig[-1]),
            ("skew", diff),
            ("negative_H", sum(eig < -cutoff)),
        ]:
            same(float(row[label + "_" + k]), a, label + " " + k)
        return state

    seen = set()
    triangles = []
    for r in R:
        kind = r["kind"]
        j = int(r["normal"])
        name = r["case"]
        d = int(r["d"])
        key = f"{kind}_{name}_n{j}_"

        def Q(num):
            q = key + "Q" + num
            seen.add(q)
            return Z[q]

        G = Q("11")
        D = Q("02")
        F = Q("20")
        U = Q("22")
        V = Q("13")
        T = Q("31")
        W = Q("33")
        same(Q("00"), [[1]], "vacuum")
        eps, eta, a, b = [int(r[k]) for k in ("epsilon", "eta", "a", "b")]
        if int(r["theta_square"]) != a * b or eps != (1 if kind in ("scalar", "Proca") else -1):
            raise ValueError(key)
        H, B = ref(kind, j)
        factor = np.tile([eta * a] * d + [b] * d, 4)
        B = B + eta * B.T
        same(G, factor[:, None] * H, key + " analytic Q11")
        same(D, B[: 2 * d, 2 * d : 4 * d].reshape(1, -1), key + " analytic Q02")
        same(F, a * b * D.conj().T, key + " covariance")
        q = 0 if r["law"] == "green" else float(r["param"])
        i, k = np.indices((2 * d, 2 * d)).reshape(2, -1)
        k += 2 * d

        def sub(i, j):
            return G[np.ix_(i, j)]

        same(U, F * D + sub(i, i) * sub(k, k) + q * sub(i, k) * sub(k, i), key + " Q22 tensor")
        idx = np.array(
            [
                (t * d + i, 2 * d + (1 - t) * d + h, 4 * d + t * d + i)
                for t, i, h in it.product(range(2), range(d), range(d))
            ]
        ).T
        i, k, l = idx
        coeff = [B[k, l], q * B[i, l], B[i, k]]
        cross = sum(G[:, u] * c for u, c in zip(idx, coeff))
        same(V, cross, key + " Q13 contractions")
        same(T, a * b * cross.conj().T, key + " Q31")
        # One cross-pair and three cross-pairs, independent of the matching enumerator.
        H3 = (
            a
            * b
            * sum(
                np.outer(c.conj(), e) * sub(u, v)
                for u, c in zip(idx, coeff)
                for v, e in zip(idx, coeff)
            )
        )
        for p in it.permutations(range(3)):
            inv = sum(p[h] > p[k] for h, k in it.combinations(range(3), 2))
            wt = eps if inv == 3 and r["law"] == "green" else q**inv
            term = wt * sub(i, idx[p[0]]) * sub(k, idx[p[1]]) * sub(l, idx[p[2]])
            if inv == 3 and r["law"] == "green":
                triangles.append(np.max(abs(W - H3)))
                same(W - H3, term, key + " independent Green p=2 minus q=0")
            H3 += term
        same(W, H3, key + " Q33 tensor")
        s11 = audit(G, "Q11", r)
        s22 = audit(U, "Q22", r)
        se = audit(np.block([[np.ones((1, 1)), D], [F, U]]), "even02", r)
        so = audit(np.block([[G, V], [T, W]]), "odd13", r)
        same(float(r["Q13_res"]), np.max(abs(V - T.conj().T)), "Q13 residual")
        same(float(r["Q02_res"]), np.max(abs(D - F.conj().T)), "Q02 residual")
        same(float(r["Q11_plus_min"]), np.linalg.eigvalsh(G[:d, :d])[0], "point minimum")
        if name == "retuned":
            if not (
                s11 == "PSD"
                and s22 == "NEG"
                and se == so == "NH"
                and a * b == -1
                and float(r["Q13_res"]) > 1e-4
            ):
                raise ValueError(key)
            full, diag = "2:02", "4:22"
        elif name == "q_over":
            if not (s11 == "PSD" and s22 == se == "NEG"):
                raise ValueError(key)
            full, diag = "4:even", "4:22"
        elif name in ("standard", "green2", "qhalf", "ordered_opposite"):
            if not (s11 == s22 == se == so == "PSD"):
                raise ValueError(key)
            full, diag = "none_tested", "none_through_4"
        else:
            if s11 != "NEG":
                raise ValueError(key)
            full = diag = "2:11"
        if (full, diag) != (r["first_full"], r["first_diagonal"]):
            raise ValueError(key)
    check(
        len(triangles) == 8 and min(triangles) > 2.9e-8,
        "Green p=2 and q=0 differ in all eight Q33 comparisons",
    )
    check(seen == set(Z.files), "all blocks by separate kernel, tensor and permutation formulas")
    check(
        S["first_full"] == {"2:02": 16, "2:11": 96, "4:even": 8, "none_tested": 40}
        and all(
            {k: sum(r[h] == k for r in R) for k in set(r[h] for r in R)} == S[h]
            for h in ("first_full", "first_diagonal")
        ),
        "640 spectra, skew defects and both first-obstruction counts",
    )
    C = table("central.csv")
    G = table("coxeter.csv")
    check(
        len(C)
        == len(set(tuple(r[k] for k in ["a0", "aL", "c02", "c13", "d01"]) for r in C))
        == 32
        and {r["bits"] for r in C if r["RP_necessary"] == "1"} == {"00000", "00001"}
        and len(G) == 24
        and all(
            int(r["power"]) == (1 if int(r["m"]) == 3 or r["kind"] in ("scalar", "Proca") else -1)
            and r["theta_square"] == "1"
            for r in G
        ),
        "32 central sign patterns, two survivors, 24 pair powers",
    )
    for r in table("exact.csv"):
        s = 2 if r["kind"] == "scalar" else 3
        D = Fraction(4, 3) ** s
        H = Fraction(1, 4) ** s
        if Fraction(r["tuned_Q22"]) != H**2 - D**2 or Fraction(r["wrong_Q11"]) != -H:
            raise ValueError(r)
    L = table("locality.csv")
    check(
        len(L) == 10
        and all(
            Fraction(r["residual"]) == 1 - int(r["epsilon"]) * Fraction(r["q"]) ** 3 for r in L
        )
        and load("results/ordered.json")["relative_defect"] == "-4489*I/63504",
        "rational witnesses, ordered extension and q locality",
    )


def states():
    # Independent positional Wick expansion, not the producer's pairing enumeration.
    I = s.I
    d = [0, 1, 3, 7]
    for r in rows("mixing"):
        t = s.Rational(r["t"])
        M = {
            "L0": [[1, 0], [I / 2, 1]],
            "real_shear": [[1, 0], [s.Rational(1, 2), 1]],
            "identity": s.eye(2),
            "unitary_twist": s.diag(1, -I),
            "phase45": s.diag(1, (1 + I) / s.sqrt(2)),
            "normal_complex": [[2, I], [-I, 2]],
        }
        L = s.Matrix(M[r["model"]])
        H = (L * L.H).applyfunc(s.simplify)
        J = (L * L.T).applyfunc(s.simplify)

        def w(order):
            a, b, c, e = order

            def D(x, y):
                return 1 / s.Integer((d[x] - d[y]) ** 2)

            return s.expand(
                H[l[a], l[b]] * H[l[c], l[e]] * D(a, b) * D(c, e)
                + J[l[a], l[c]] * J[l[b], l[e]].conjugate() * D(a, c) * D(b, e)
                + H[l[a], l[e]] * H[l[c], l[b]] * D(a, e) * D(b, c)
            )

        def av(z):
            return s.expand(t * z + (1 - t) * z.conjugate())

        err = []
        var = []
        for l in product(range(2), repeat=4):
            u = w([0, 1, 2, 3])
            err.append(av(u - w([2, 0, 1, 3])))
            var.append(s.expand(t * (1 - t) * 4 * s.im(u) ** 2))
        for val, col in [
            (H.det(), "detH"),
            (L.det(), "detL"),
            (av(H[0, 1]), "B12"),
            (av(H[1, 0]), "B21"),
            (4 * t * (1 - t) * s.im(H[0, 1]) ** 2, "cluster22"),
            (max(var), "cluster44"),
            (sum(z != 0 for z in err), "cyclic4_bad"),
            (err[4], "ABCD_CABD_1211"),
            (err[3], "ABCD_CABD_1122"),
            (err[6], "ABCD_CABD_1221"),
        ]:
            equal(s.simplify(val - s.sympify(r[col])), 0)
    check(True, "all 18 mixtures, 288 four-word cyclic tests and both cluster defects")
    for r in rows("charged_shift"):
        a, b = int(r["c"]) ** 2, int(r["d"]) ** 2
        equal(
            [int(r[k]) for k in ("Bpm", "Bmp", "S4_same_order", "S4_reversed")],
            [a, b, a * (b - a), a * (a - b)],
        )
    for r in rows("u1"):
        perm = [int(a) - 1 for a in r["order"]]
        e = [i for i in perm if i < 2]
        h = [i for i in perm if i >= 2]
        factors = []
        for k in permutations(h):
            if all((perm.index(i) - perm.index(j)) % 2 for i, j in zip(e, k)):
                factors.append(F(1, math.prod((d[i] - d[j]) ** 2 for i, j in zip(e, k))))
        equal((len(factors), sum(factors)), (int(r["terms"]), F(r["value"])))
    check(True, "charge-one unequal amplitudes and all 24 U(1) orders")
    for r in rows("operators"):
        t = int(r["twist"])
        a = 1 if r["spin"] == "0" else -1
        equal(
            [
                int(r[k])
                for k in (
                    "beta_overlap",
                    "relative_defect_norm2",
                    "same_flavor",
                    "different_flavor",
                    "bilocal_commutes",
                )
            ],
            [1 - 2 * t, 4 * t, a, a * (1 - 2 * t), 1],
        )
    for r in rows("car_stages"):
        n = int(r["modes"])
        mask = sum(3 << (2 * j) for j in range(1, n, 2))
        equal(
            len({i ^ (mask if i.bit_count() % 2 else 0) for i in range(4**n)}),
            int(r["monomials"]),
        )
    check(True, "two-spin operator audit and CAR stage bijections, up to 4096 monomials")
    for r in rows("colors"):
        z = F(r["param"])
        eps = int(r["epsilon"])
        if r["law"] == "Green":
            c = (2 / z - 1) ** 2
            tri = 1 - 2 * (z - 1) * (z - 2) / z**2
        else:
            c = z * z
            tri = eps * z**3
        equal(
            [F(r[k]) for k in ("sandwich4", "mixed6", "triangle6", "residual6", "raw_local")],
            [1, c, tri, 2 - 2 * c, int(tri == 1)],
        )
    check(True, "Green p=1..8 and real q controls, mixed and triangle contractions")
    seen = set()
    for r in rows("grams"):
        z = F(r["param"])
        key = (r["normal"], r["spin"], r["R"], r["law"], z)
        seen.add(key)
        c = {"plain": 1, "twist": -1, "Green": (2 / z - 1) ** 2, "q": z**2}[r["law"]]
        h = F(1, 48 ** (2 if r["spin"] == "0" else 3))
        equal(
            [F(r[k]) for k in ("G00", "G01", "G11", "min_eig", "normalized_diff")],
            [h, c * h, h, h * (1 - abs(c)), 2 * (1 - c)],
        )
    check(len(seen) == 96, "96 exact sixth-order Gram spectra and commutator norms")
    for r in rows("groups"):
        n = int(r["n"])
        equal(
            (int(r["triples"]), int(r["even_blocks"]), int(r["ratio"])),
            (math.factorial(n) // 2, math.factorial(n // 2) ** 2 // 2, math.comb(n, n // 2)),
        )
    audit = js("results/sign_audit.json")
    check(
        len(audit) == 4
        and all(r["allowed"] == (r["trial"] == r["kappa"]) for r in audit)
        and sum(r["allowed"] for r in audit) == 2,
        "permutation orders and unbiased two-sign filter",
    )


def nets():
    units = rows("units")
    eq(len(units), 498)
    for m in rows("modular"):
        d = int(m["levels"])
        sel = [r for r in units if r["kind"] == m["kind"] and r["levels"] == m["levels"]]
        v = list(it.product(range(d), repeat=2))
        w = [F(1, 2**i * 3**j) for i, j in v]
        w = [a / sum(w) for a in w]
        pairs = [
            (i, j) for i, a in enumerate(v) for j, b in enumerate(v) if (sum(a) + sum(b)) % 2 == 0
        ]
        eq(len(sel), len(pairs))
        fixed = 0
        for l, r in enumerate(sel):
            i, j, h = ints(r, "i", "j", "J_to")
            eq(pairs[l], (i, j))
            eq(pairs[h], (j, i))
            eq(int(sel[h]["J_to"]), l)
            eq(F(r["weight"]), w[j])
            eq(F(r["delta"]), w[i] / w[j])
            eq(F(r["delta"]) * F(sel[h]["delta"]), 1)
            phase = (-1) ** ((sum(v[i]) + 1) % 2 + v[j][1])
            eq(int(r["phase"]), phase)
            b = (-1) ** (v[i][1] + v[j][1])
            eq(int(r["beta"]), b)
            fixed += int(b == 1)
        eq(
            ints(m, "dimA", "dimAP", "beta_neg", "delta_one"),
            (len(sel), fixed, len(sel) - fixed, d * d),
        )
        eq(fixed, ((d // 2) ** 2 + ((d + 1) // 2) ** 2) ** 2)
        eq((F(m["delta_min"]), F(m["delta_max"])), (F(1, 6 ** (d - 1)), 6 ** (d - 1)))
        eq(ints(m, "S_diff", "J_diff", "Delta_diff", "omega_diff"), (0, 0, 0, 0))
    passed("498 modular matrix units, fixed algebras and Tomita reciprocity")

    def quadrature(d, b):
        w = [F(1, b**j) for j in range(d)]
        return sum(v * (2 * j + 1 - d * int(j == d - 1)) for j, v in enumerate(w)) / sum(w)

    for r in rows("moments"):
        d, t = ints(r, "levels", "twist")
        a, b = [quadrature(d, k) for k in (2, 3)]
        eps = -1 if r["kind"] == "CAR" else 1
        eq(
            ints(
                r,
                "exchange4",
                "relative6",
                "normalized4",
                "normalized6",
                "boundary_top",
                "fixed_comm_sq",
            ),
            (eps * (1 - 2 * t), 1 - 2 * t, 4 * t, 4 * t, 0 if eps == -1 else -d, 0),
        )
        eq((F(r["norm4_sq"]), F(r["norm6_sq"])), (4 * t * a * b, 4 * t * a * a * b))
    passed("CAR and truncated oscillators, fourth- and sixth-order expectations")
    x = s.Symbol("x")
    for r in rows("rotor"):
        n, t = ints(r, "n", "twist")
        wrap = r["boundary"] == "cyclic"
        plus, minus = 4 - 2 * t, 2 * t
        poly = (x**n - 1) ** plus * (x**n - (-1) ** n) ** minus if wrap else x ** (4 * n)
        eq(s.Poly(r["char"], x), s.Poly(poly, x))
        eq(
            ints(
                r, "unit_defect", "charge_defect", "dim", "fixed", "remote_plus", "remote_minus"
            ),
            (
                int(not wrap),
                int(wrap),
                4 * n,
                (plus + minus * int(n % 2 == 0)) if wrap else 0,
                plus,
                minus,
            ),
        )
    passed("20 rotor shifts, open versus cyclic boundary, exact characteristic polynomials")
    for r in rows("obstruction"):
        n = int(r["sites"])
        b = 3 ** (n - 1)
        eq(
            ints(
                r,
                "full",
                "selected",
                "q0",
                "q1",
                "q2_selected",
                "inversion_intertwiner_rank_max",
                "missing_rank",
            ),
            (3 * b, 2 * b, b, b, 0, b, b),
        )
        # Full finite observable algebra is the direct sum of charge blocks.
        q = [sum(w) % 3 for w in it.product(range(3), repeat=n) if sum(w) % 3 != 2]
        eq(sum(min(q.count(k), q.count((-k) % 3)) for k in range(3)), b)
        eq(ints(r, "delta_shift", "beta_delta_shift"), (1, 2))
        # On the nine states the neutral two-site translation has three length-3 orbits.
        # The difference with its inverse has one null vector per orbit.
        eq(
            ints(r, "trial_rank", "trial_phase_q0", "trial_phase_q1", "two_site_gap_rank"),
            (2 * b, (-1) % 3, 1, 9 - 3),
        )
    passed("missing sector and incompatible local products on 2, 3 and 4 sites")

    def cat(n):
        return math.comb(2 * n, n) // (n + 1)

    for r in rows("su2"):
        n, t = ints(r, "n", "twist")
        d = cat(n)
        p = 4 - 2 * t
        m = 2 * t
        eq(
            ints(
                r, "invariants", "domain", "rectangular_codomain", "rank", "eig_one", "eig_minus"
            ),
            (d, 4 * d, 4 * cat(n + 1), 4 * cat(n - 1), p, m),
        )
        eq(s.Poly(r["char"], x), s.Poly(x ** (4 * d - 4) * (x - 1) ** p * (x + 1) ** m, x))
    for r in rows("exchange"):
        t = int(r["sign"])
        eq(ints(r, "plus", "minus", "singlet"), (2 + t, 2 - t, -t))
        eq(F(r["partial_trace"]), F(t, 2))
    for r in rows("probes"):
        t = int(r["twist"])
        eq(ints(r, "norm4", "norm6", "fixed"), (4 * t, 4 * t, 0))
    passed("SU(2) invariant dimensions, compression, triplet/singlet and remote probes")
    eq(
        js("results/centralizer.json"),
        dict(
            centralizer_linear_dimension=1,
            proper_orthogonal_scalars=[1],
            pair_signs=[1],
            twist_commutator_ranks=[2, 2, 0],
        ),
    )
    # Independently intersect the commutants of the signed coordinate-axis rotations.
    u = s.eye(3)
    A = s.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    B = s.diag(-1, -1, 1)
    ops = [s.kronecker_product(u, m) - s.kronecker_product(m.T, u) for m in (A, B)]
    eq(s.Matrix.vstack(*ops).rank(), 8)
    passed("symmetry centralizer and three-site sign constraint")


def controls():
    # Differentiate the invariant rational function before substituting points.
    A = s.symbols("a0:4")

    def D(f):
        return sum(s.diff(f, x, 4) for x in A)

    g = D(D(1 / sum(x**2 for x in A)))
    angles = rows("angular")
    eq(len(angles), 2)
    for row, x in zip(angles, [(1, 0, 0, 0), (s.Rational(1, 2),) * 4]):
        eq(int(row["covariance"]), g.subs(dict(zip(A, x))))
    check(
        angles[0]["covariance"] != angles[1]["covariance"],
        "B4-invariant derivative field, independent symbolic differentiation",
    )
    seen = set()
    for r in rows("polar"):
        k = r["kind"]
        u = float(r["u"])
        eta = int(r["eta"])
        eps = 1 if k in ("scalar", "Proca") else -1
        f = mp.besselk(1, u) / u
        h = mp.besselk(2, u) / u**2
        ref = {"scalar": u**-2, "Weyl": u**-3, "Dirac": u * h - f, "Proca": min(3 * h, f + h)}[k]
        same(float(r["min_singular"]), float(ref), "polar minimum")
        eq(int(r["expected_square"]), eps * eta)
        for key in ["polar_error", "label_error", "square_error"]:
            if not 0 <= float(r[key]) < 2e-12:
                raise ValueError(r)
        seen.add((k, int(r["normal"]), u, eta))
    check(
        seen
        == set(product(("scalar", "Weyl", "Proca", "Dirac"), range(4), (0.75, 4.0), (1, -1))),
        "64 polar factors, both signs and two heights",
    )
    eq([int(r["invariants"]) for r in rows("su2") if r["twist"] == "1"], [1, 2, 5, 14])
    for r in rows("colors"):
        if r["law"] == "Green":
            p = int(r["param"])
            eq(F(r["residual6"]), F(8 * (p - 1), p * p))
    passed("Catalan dimensions 1, 2, 5, 14 and normalized Green residuals 8(p-1)/p^2")


def check_presentation():
    # Independent construction by multiplication of signed basis images.
    unit = (1, 2, 3, 4)
    generators = [(-1, 2, 3, 4), (2, 1, 3, 4), (1, 3, 2, 4), (1, 2, 4, 3)]

    def mul(x, y):
        return tuple((1 if k > 0 else -1) * x[abs(k) - 1] for k in y)

    W = [unit]
    ind = {unit: 0}
    parents = []
    for v in W:
        for i, w in enumerate(generators):
            u = mul(v, w)
            if u not in ind:
                parents.append((ind[v], i))
                ind[u] = len(W)
                W.append(u)
    N = len(W)
    eq(N, 384)
    mult = [[ind[mul(g, h)] for h in W] for g in W]
    succ = [[m[ind[w]] for w in generators] for m in mult]
    # Recover the Coxeter exponents, rather than taking the stored diagram.
    m = {}
    for a, b in it.combinations(range(4), 2):
        x = mul(generators[a], generators[b])
        y = x
        n = 1
        while y != unit:
            y = mul(y, x)
            n += 1
        m[a, b] = n
    odd = [ab for ab, n in m.items() if n % 2]
    even = [ab for ab, n in m.items() if n > 2 and n % 2 == 0]
    pairs = [ab for ab, n in m.items() if n == 2]
    edges = []
    for i, j in it.combinations(range(len(pairs)), 2):
        diff = sorted(set(pairs[i]) ^ set(pairs[j]))
        if len(diff) == 2 and m[tuple(diff)] % 2:
            edges.append((i, j))

    def incidence(n, elist):
        M = s.zeros(n, len(elist))
        for k, (i, j) in enumerate(elist):
            M[i, k] = 1
            M[j, k] = -1
        # Incidence matrices have the same rank over Q and F2.
        return M.rank()

    r = incidence(4, odd)
    h1 = 4 - r
    h2 = len(pairs) - incidence(len(pairs), edges) + len(even) + len(odd) - r
    eq((h1, h2), (2, 3))
    records = rows("presentation")
    eq(len(records), 2 ** (h1 + h2))
    # One bit per extension. All lifts are checked simultaneously.
    voltages = [int(rec["edge_hex"], 16) for rec in records]
    E = [
        [sum(((v >> (4 * g + i)) & 1) << j for j, v in enumerate(voltages)) for i in range(4)]
        for g in range(N)
    ]
    eq(sum(E[g][i] for g, i in parents), 0)
    words = [(a, a) for a in range(4)] + [pair * order for pair, order in m.items()]
    for col, word in enumerate(words):
        bit = sum(int(rec["relators"][col]) << j for j, rec in enumerate(records))
        for g in range(N):
            x = g
            u = 0
            for i in word:
                u ^= E[x][i]
                x = succ[x][i]
            eq((x, u), (g, bit))
    # The normalized section from the tree gives a factor set f(g,h).
    # Check f(g,h)+f(gh,s)=f(h,s)+f(g,hs) on every generator s.
    # Induction on word length proves the full cocycle identity.
    for g in range(N):
        f = [0]
        for h, i in parents:
            f.append(f[h] ^ E[mult[g][h]][i])
        for h in range(N):
            for i in range(4):
                eq(f[h] ^ E[mult[g][h]][i], E[h][i] ^ f[succ[h][i]])
    names = ("a0", "aL", "c02", "c13", "d01")
    classes = set()
    for row in records:
        a, b, c, d, p01, p02, p03, p12, p13, p23 = map(int, row["relators"])
        eq((b, c, p12, p23, p02), (c, d, 0, 0, p03))
        key = tuple((-1) ** k for k in [a, b, a ^ c ^ p02, b ^ d ^ p13, p01])
        eq(ints(row, *names), key)
        classes.add(key)
        eq(int(row["survives"]), int(key[0] == key[1] == 1 and len(set(key[2:])) == 1))
    eq(classes, set(product([1, -1], repeat=5)))
    eq(classes, {ints(row, *names) for row in rows("central")})
    # Compute lift-gauge rank independently by reducing all 16 characters.
    gauge = len(
        {tuple(sum(v[i] for i in w) % 2 for w in words) for v in product(range(2), repeat=4)}
    )
    free = h1 + h2 + int(math.log2(gauge))
    dim = N * 4 + len(words)
    stats = dict(
        vertices=N,
        columns=dim,
        tree_edges=N - 1,
        relator_rows=N * len(words),
        rank=dim - free,
        free=free,
        gauge_size=gauge,
        compatible=gauge * len(classes),
        orbits=len(classes),
        odd_graph=odd,
        even_edges=even,
        commuting_vertices=pairs,
        commuting_edges=[(pairs[i], pairs[j]) for i, j in edges],
        odd_cycles=len(odd) - r,
        H1_rank=h1,
        H2_rank=h2,
        UCT_rank=h1 + h2,
    )
    eq(js("results/cohomology.json"), json.loads(json.dumps(stats)))
    eq(sum(int(r["survives"]) for r in records), 2)
    passed("B4 lifts: 384 elements, 128 sign assignments, 32 classes, 2 RP patterns")
    passed("Howlett-Boyd and UCT ranks 2 + 3 = 5, 589824 generator cocycle tests per class")


def analytic_controls():
    points = rows("dirac_gap")
    eq(
        [float(t["u"]) for t in points],
        [0.001, 0.01, 0.1, 0.25, 0.5, 0.75, 1, 2, 4, 8, 16, 32, 64, 128],
    )
    with mp.workdps(65):
        for t in points:
            u = mp.mpf(t["u"])
            f = mp.besselk(1, u) / u
            uh = (mp.besselk(0, u) + 2 * f) / u
            gap = uh - f
            if not (uh > f > 0 and float(t["uh"]) > float(t["f"]) > 0):
                raise ValueError(t)
            for key, x in dict(
                f=f, uh=uh, gap=gap, scaled_gap=mp.exp(u) * gap, relative_gap=gap / f
            ).items():
                # A purely relative comparison is essential near u = 128.
                if not abs(mp.mpf(t[key]) / x - 1) < mp.mpf("2e-12"):
                    raise ValueError((key, x, t))
    passed("14 strict Dirac gaps via 65-digit Bessel recurrence, relative tolerance 2e-12")
    # Alternative computation by reflection kernel factorization.
    tests = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (1, 0, 1)]

    def var(a):
        return sum(
            F(x * y, 2 ** (1 + abs(i - j))) for i, x in enumerate(a) for j, y in enumerate(a)
        )

    def laplace(a):
        return sum(F(x, 2 ** (i + 1)) for i, x in enumerate(a))

    Q = np.zeros((6, 6))
    seen = set()
    for rec in rows("gaussian_weyl"):
        i, j = ints(rec, "i", "j")
        a, b = tests[i], tests[j]
        exponent = (laplace(a) * laplace(b) - var(a) - var(b)) / 2
        eq(exponent, F(rec["exponent"]))
        Q[i, j] = float(rec["entry"])
        same(Q[i, j], math.exp(float(exponent)), "Weyl exponential")
        seen.add((i, j))
    eq(len(seen), 36)
    # First five Schur powers give a full rank kernel on the distinct
    # Laplace values. Identical (L,V) also force identical Gram rows.
    eq([(laplace(tests[i]), var(tests[i])) for i in (2, 4)], [(F(1, 4), F(1, 2))] * 2)
    vandermonde = s.Matrix([[laplace(a) ** k for k in range(5)] for a in tests])
    eq(vandermonde.rank(), 5)
    eq(len({(laplace(a), var(a)) for a in tests}), 5)
    eq(list(Q[2]), list(Q[4]))
    check(
        np.allclose(Q, Q.T) and np.linalg.eigvalsh(Q)[0] >= -1e-13,
        "Gaussian Weyl test: 36 exact exponents, PSD and rank 5 of the 6 by 6 Gram matrix",
    )


if __name__ == "__main__":
    main()
