#!/usr/bin/env python3
"""Match Part VI statement tags, PDF page assignments and the Lean declaration inventory."""
from collections import Counter
from pathlib import Path
import re
import sys

BASE = Path(__file__).resolve().parents[1]
# Rows are keyed by the TeX label. The integer is the associated verification group, if any.
ROWS = r"""
ce:three|Counterexample|LMR 9.1–9.2, 2.2 and the normal slice argument. All bounded moments can lose a tensor factor.|1,2
lem:positive|Direct|Future spectrum, boundary uniqueness in each timelike direction, Fourier uniqueness on a shell.|
in:deform|External|Lec 3.4 and §§4–5. Fixed field kernels, real tests, common one-particle vectors, full wedge properties.|
lem:phase|Direct|One-sided Fourier support, Poisson extension, analytic reflection, nonzero analytic difference on the massive shell.|3
th:massive|Direct on model|2.2–2.4. Common exterior tests remove the centered even part. Translation spectral measure excludes an odd line.|3,8
cor:massivetensor|Counterexample|2.5 and the slicing in 2.1. No massless particles are needed to hide a whole factor.|1
prop:four|Direct on model|2.2, 2.5, two ordered norm derivatives and the adjoint of the two-particle contraction. Exact within Input 2.3.|8
th:instability|Direct on model|2.3, 2.5 and finite-sector bounds. Functional calculus transfers arbitrary finite free contraction lists up to positive tolerance.|8
def:resp|Definition|Exterior commutants, one fixed preparation, all positive contractions and a vacuum penalty.|1
th:missing|Direct|The missing projection supplies the lower witness. Vacuum-vector approximation gives the upper bound and the joint diagonal limit.|1
cor:threshold|Direct|3.2, separation and faithfulness. Strict comparison with the vacuum-line threshold detects nontriviality.|1
th:blind|Direct|Spectrum and simple vacuum. Half-plane gluing on commuting algebras and compactness of decreasing effect sets give an unpenalized test.|1
prop:words|Direct|Bounded strong-star density and geometric series. Both tails are quantified, without a finite uniform optimization claim.|1
prop:gram|Direct|Predual quotient and positive part at fixed penalty. A second construction gives explicit certificates with a variable penalty.|1
cor:compacttest|Direct|3.4 and trace-class compression by one Hilbert–Schmidt preparation matrix.|
th:twoblocks|Direct|Finite positive block constraints, diagonal compactness and a bounded form. Separate cyclicity of each exterior list lets within-list equations impose commutation.|15
cor:reference|Direct|3.8, Parseval with an explicit residual and a unit-cost test. The reference overlap reconstruction can require a limit.|15
ce:budget|Counterexample|Two cyclic multiplication algebras conjugated by a shift and a reflection. Finite Gram independence and a scalar joint commutant force different iterated limits.|15
prop:costgrowth|Direct|3.10, two trigonometric tests, a Taylor remainder and Bessel bounds. The factorial lower bound concerns the indicated polynomial enumeration.|15
th:dual|Direct|3.5, the amplified commutant inequality, square completion and a finite separation argument on the weakly compact ball. Both constants in the comparison are sharp.|19
th:unit|Direct|3.4, 3.8, 3.12 and separation. The column of scalars has slack. On the joint space irreducibility, isometric restriction on finite matrices and unit-ball density yield the exact limit at unit cost.|19
prop:spectral|Direct using classification|Massless Wigner disintegration as in LMR §4. A Gaussian average on the inducing fibres has support exactly on nonzero radius.|2
in:lmr|External|LMR 8.5(a). A cyclic bounded intersection of standard real wedge spaces rules out the entire infinite-spin type.|
lem:restriction|Direct|Invariant real subspace of a Tomita fixed space, Gaussian graph core and polar decomposition.|
prop:restricted|Mixed|2.2, 4.3 and GL on the restricted open-region net. A separate conjugation argument recovers the wedges.|
th:noIS|Mixed|4.2–4.4. Restrict to the orbit of one size. Boundary uniqueness for boosts and translations gives a cyclic real intersection there.|2
cor:fock|Mixed|4.5, LMR 6.1, 8.5 and 9.1. Real direct sums, Fock factorization and cyclic finite-spin summands.|1,2
prop:gauss|Direct|All cross-wedge ordered Gaussian moments and generation. The GNS Gram isometry intertwines the full transports.|
prop:pairmass|Direct on model|2.4–2.5 with the common exterior and an open semigroup of shifts. A one-dimensional odd part is again impossible.|3,16
lem:prism|Direct on model|LMR canonical reflections and 2.2. Restrict along a common edge, average real tensor columns over the Lorentz group in three spacetime dimensions, prove the strip identity and density by polynomial approximation.|16
cor:twowedge|Mixed|4.9 or a common spacelike cone. The dichotomy follows from the four defining forms, then 9.1 gives the Bose algebra conclusion.|16
in:pl|External|Reh §§1.1–1.2. Positive Pauli–Lubanski square on a continuous-spin irreducible representation.|
lem:lowspin|Direct on model|4.11, two-sided boost regularity after physical damping, six-parameter smoothing with vanishing moments and a spectral cutoff. No mixed derivative assumption is used.|16
th:six|Direct on model|4.9, 4.12, 9.1 and the analytic density of the positive symmetrized momentum measure. Minimality is for the opposite pairs in one frame.|16
cor:six|Direct on model|3.2, 4.6 and 4.13. Coordinatewise Fock intersections give the exact missing weight at any fixed radius.|1,16
cor:band|Direct|4.12–4.13 on compact nonzero radius bands reducing the specified conjugations. This extra commutation condition is separate from 4.5.|16
in:split|External|Few 2.1 and BDL 5.2. Distinct sufficient hypotheses for a type I interpolant, neither a local generation theorem.|
ce:phase|Counterexample|2.1, 2.5–2.6 and an isometric range embedding. Upper local norms and ordinary split can survive invisibility.|1,9
lem:mix|Direct|Separable positive-energy vacuum representation, rotations in two or more spatial dimensions and Fourier decay.|
th:wedgefail|Direct|5.3. Simultaneous edge translations disprove compactness and enforce an impossible product correlation under split.|
ce:copies|Counterexample|Countable identical scalar factors. Orthogonal excitations and unchanged correlations in distant copies.|
prop:collar|Direct|A time collar, small-p nuclear decompositions, submean estimate and finite-dimensional lifts. No converse to 5.1 is assumed.|
prop:weakadd|Conditional|2.2 in independent translation differences. The translated subnet has to generate a cyclic space at the stated size.|
ex:interact|External application|The displayed scattering function obeys AL 5.4, 5.3 and 3.4. Only sufficiently large diameters in two dimensions are concluded.|7
in:twist|External|BL 4.2 and Tan 4.6, 4.8, 5.1. Order-three subgroup of the inner charge symmetry, both wedge orientations and strict locality in two dimensions.|13
lem:edgeunitary|Direct|Smooth spatial generator, finite propagation, time average and CCR on finite vectors. The weighted estimate uses commuting energy and number cutoffs.|13
th:twist|Mixed|5.9–5.10, 9.2 for a massive line, 10.2–10.3, 5.1 and 5.6. Nine exterior actions transfer the energy upper bound. The invariant real doublet supplies the lower bound.|13,14
ce:intrepeat|Counterexample|5.5, 5.9. Product slices and finite-subset compression give the exact bounded algebra and product modular operator.|
in:dd|External|DD 6, 10 and 27 under the indicated wedge assumptions and isolated shell. Onto is additional.|
lem:radius|Direct|The continuation in 4.5, applied to bounded operators with a strictly larger target.|
lem:packet|Mixed|6.1 plus norm closure under translations, isolation cutoffs and approximation of strictly ordered packets.|
th:shell|Conditional|6.1–6.3, surjectivity and the localized argument of 5.7. Shell detection suffices with a strict enlargement in radius.|
cor:oneparticle|Conditional|3.2, 3.4, 6.4 and Schur multiplicity projections. The strict gap is one divided by the number of copies.|8
ce:bls|External application|BLS 4.6 and DD 32–33 with 6.4. Complete ordered scattering can be orthogonal to all boundedly prepared one-particle vectors.|8
in:bls|External|BLS §2. Bounded smooth operators, Lorentz-skew matrix and a right spectral integral.|
lem:warp|Direct|6.7, Gaussian cutoffs, compact-energy Fourier inversion and uniform derivative bounds.|8
th:warpequal|Mixed|6.7–6.8, 2.3 and duality for both constructions. Successive limits on a common graph core give affiliation and equality only for the exponential phase.|8
th:bounded|Direct|7.2–7.4, two ordered tips and independent null thresholds. Requires arbitrarily small nontrivial diamonds.|4
lem:boost|Direct|Tomita norm identity, an exponential tangent inequality and the translated boost generator.|
lem:order|Direct|7.2 with centered, smoothed, rotated and boosted probes strictly within the smaller test region.|
lem:sign|Direct|Perturb witnesses, locate interior extrema, reduce monomials with the gradient identities and interpolate on a finite set.|4
th:metric|Direct|The bounded vacuum representation, monotone radii and 7.6–7.7. One nonscalar member suffices. A face argument and simplex parity give the lower Hausdorff bound.|10
lem:strip|Direct|Vary the wedge vertex inside a common analytic coefficient. Both strip edges control the undeformed boost spectral measure.|10
lem:cube|Direct|7.2, 7.6 and the local powers of relative transformations exclude all nonzero infinitesimal stabilizers in the chosen section.|10
th:real|Direct|7.9–7.10, the order cone, finite simplex averages, polarization on a pair of nested outside spaces and positive-volume transfer. At least one nonscalar bounded algebra is required for the positive count.|18
lem:signed|Direct|7.2 and 7.6–7.7 on real fixed vectors, rotation averaging and the implication from derivative sign to one-sided inclusion.|
lem:good|Direct|Monotone increments on disjoint intervals, triple covers for a weak maximal bound and a summable choice of errors. No differentiability in the radius is assumed.|
cor:resolve|Direct|7.8–7.10 on Tomita graphs. Completing both quadratic problems transfers a sign of the resolvent derivative to wedge domain and norm bounds. The resolvents are extended by zero off the corresponding local vacuum spaces.|18
prop:recordres|Direct|3.8, 3.9, 3.13 and 7.11. A third Gram block evaluates the adjoint column. The global graph minimum is attained on the compressed space by a rank-one contraction for unit targets.|18,19
lem:g|Direct|Faithful translations, algebraic generation by modular unitaries and Lorentz rigidity of the fixed displacement.|
prop:score|Direct|8.1. Strict boundary inclusions, lower semicontinuity and boost scaling give an exact zero-or-one optimized score.|
th:wcount|Direct|7.4 and 8.1–8.2. Two affine tests per wedge and independently variable null coordinates give the power d.|4
cor:twoD|Mixed|5.9, 5.11–5.12, 7.1, 7.5, 7.8, 7.11 and 8.3. Both orientations, a faithful hyperbola and invariant even probes replace the higher-dimensional uses of rotations.|4,13
in:free|External|LMR 9.1. Real-subspace lattice, twisted CAR formula and second-quantized modular group.|
prop:ball|Mixed|9.1, finite propagation, exterior commutation, spatial contraction of supported Cauchy distributions and mollification.|
prop:dirac|Direct on free input|2.2 and 9.1. Cauchy CAR, imaginary rapidity on a graph core, twisted duality and even restriction.|5
lem:even|Direct|9.3. Faithful even lifts coincide along a chain of overlapping opposite wedges.|
th:heat|Mixed|§9 and 10.2–10.4 with 11.1 and 11.4. Orthogonal cell preparations provide independent lower bounds on the nuclear norm.|5,6,7
lem:prep|Direct|Bessel on rank-one terms, summable nuclear prices, Jensen and the full or even binomial sum.|5
prop:scalarupper|Mixed|LS 3.2 and 3.3(a), a gap, cutoff factorization, concentration near unit singular values and polynomial damping. Applied in one and three spatial dimensions.|7,14
prop:carupper|Direct|9.3–9.4, Fourier row bounds, localized graded derivations and antisymmetric Fock coordinates.|5
prop:finite|Direct|Optimal dual trace witnesses and a finite complex projective second moment give the exact piecewise Banach nuclear norm.|9
lem:bosereal|Direct|9.1. A real singular system with strictly contractive singular values gives normal coherent-vector coefficients and a summable Fock expansion.|12
prop:massmod|Direct on free input|10.6, a positive gap, a time collar and uniform smooth momentum kernels. LS 3.3(a) and 5.6 give an alternate route.|
in:bdl|External|BDL §§3, 5 and 6. Trace formula, singular values and energy upper bound on specified interval pairs.|
in:hel|External|LMPR §§3–5. Each signed helicity starts at the indicated rotation weight with the stated angular multiplicities.|
lem:heat|Direct|Nonnegative Fock sum, one-particle Riemann estimate, and dominated convergence in the winding sum.|6
th:char|Mixed|11.1–11.3 and 9.1. Explicit coefficients for scalar, Maxwell and the paired integer tower. Interval assumptions verified for the tower.|6
prop:species|Direct on free input|10.1, 10.3, 11.2–11.4 and spectral atoms. Separate the species exponent in two specified free families.|7
cor:oscillate|Direct|11.5 estimates with two slowly shifted cutoffs. Polynomial counting bounds suffice for separate lower and upper limits.|11
ex:jumps|Counterexample|11.6, masses growing by increasing powers, and 5.1. Cyclic split systems need not have a heat dimension.|11
in:current|External|LMPR §4.2, (4.5). Local time-axis current subspaces and angular decomposition. Physical energy is the positive time frequency.|
th:currents|Mixed|10.2, 11.1, 11.6 and 11.8. Moment cancellation, isotropic extraction and a uniform energy estimate on the whole complex span.|12
in:line|External|LMPR 3.5, §§3.5, 4 and 6, Cor. 4.3. Real interval systems with their positive-energy Möbius action and modular normalization.|
lem:angular|Direct on free input|2.2, 4.3, 4.9, 9.1–9.2. Fourier support, moment cancellation of harmonics and spatial derivatives of mollifiers yield real localized components in all indicated even dimensions.|17
th:axisequal|Mixed|11.10–11.11, 11.3 and 11.9, 5.1 and §§7–8. Equal real multiplicity spaces give one vacuum and time preserving unitary on all coaxial diamonds. The full families have different dimensions.|17
""".strip()

PREFACE = r"""# Part VI · Proof index

[Technical paper](Technical-VI.pdf) · [Short paper](K-VI.pdf) · [Assumptions and source ledger](ASSUMPTIONS.md) · [Lean statement map](lean/PROOF_MAP.md)

The input class, sign conventions, notation and the interface with III and V are on pp. 3–4. The paper uses independent lines of argument. The table distinguishes a direct derivation on stated hypotheses, an external statement, a model calculation using identified external results, and a counterexample. A “direct” row can use basic analysis and the explicitly stated setup. No entry means independent review or a full kernel check of a continuum theorem.

## Main dependencies

- **A1, general criterion.** The commutant join of the exterior wedges is the full commutant of the bounded intersection. Statements 3.2–3.4 separate missing norm, nontriviality and joint cyclicity. Statements 3.5–3.7 specify the input and the error bounds. Statements 3.8–3.11 give a finite matrix hierarchy, a reduction to reference overlaps and a noncommutation of limits. Theorems 3.12–3.13 give a nonlinear test of both nontriviality and exact joint deficit at one fixed preparation cost. No Wigner or scattering theorem enters those identities.
- **A1, representation obstruction.** The restriction and fixed-size orbit argument in 4.3–4.5 uses GL and LMR only where the restricted hypotheses have been checked. The massive obstruction in 2.5 is independent of this spin argument and of ordered scattering.
- **A1, finite families.** Statements 4.8–4.15 distinguish two nonparallel wedges for the massive deformation from the common-edge and three-pair results for the canonical continuous-spin Bose model. The six-wedge localization proof uses the Casimir and real wedge duality. It does not assume the bounded-intersection conclusion of LMR.
- **A1 and A2, interacting comparison.** In two dimensions 5.9 is external. Lemma 5.10 and Theorem 5.11 add an energy estimate using 9.2, 10.2 and 10.3. The proofs of those estimates do not use 5.11. Repetition in 5.12 separates cyclicity from the bounds. Corollary 8.4 gives a dimension comparison.
- **A1, positive threshold.** Statements 6.1–6.5 isolate an additional shell hypothesis. The BLS noncyclicity test in 6.6 is independent of the field-sector proof. Only 6.9 identifies the two wedge constructions in the stated exponential case.
- **A2, intrinsic identification.** The order count in 7.1, the state metric in 7.5 and the finite projection volumes in 7.8 and 7.11 are distinct tests. The last three need only one nonscalar bounded algebra. Statement 7.12 computes the resolvent probes from the same Gram records and identifies their joint limit. The modular wedge count in 8.3 still identifies dimension after complete bounded collapse.
- **A2, energy and modular comparisons.** Section 9 fixes what is being counted. The proof of 10.1 uses the conformal upper bound and character calculation in 11.1–11.4 only in the massless scalar and Maxwell cases. Those calculations do not use 10.1. The time-axis lower bound of 11.9 uses 10.2 and the cell estimates. The forward example reference in 10.7 is illustrative. Statements 11.10–11.12 give an obstruction to dimension identification from even the entire restricted family on one time axis.

## Statement ledger

The page is the page on which the statement starts. The last column gives the numbered groups in [verify.py](verify.py) that test an aspect of the argument, including finite analogues. A dash means no separate numerical test. The groups do not prove these statements. Each TeX link gives the source position in this edition.
"""

AFTER = """
## Other arguments and numerical scope

- §4.1 uses the bounded Gaussian little-group average. The discussion after 4.6 shows that the two-particle space in the pure continuous-spin example is invisible despite timelike total momentum almost everywhere.
- §5.2 explains how to pass from an intermediate standard bounded outer region to a wedge. §9.3 gives the separate Maxwell argument using double-cone duality and a wedge cover of the exterior.
- §12 compares models, checks the finite examples, plots trace growth, records truncation bounds and separates the indicator-projection calibration from the relativistic argument. The tables and exact output of the checks are in [data/](data/) and [verification.log](verification.log).
- The finite phase grid retains repeated-momentum vectors. This is explicitly different from the almost-everywhere conclusion in 2.4. The bit strings are witnesses for lower bounds. Heat-tail inequalities control the truncations, not the rounding error of every floating-point operation.
- The protection inventory is a separate filesystem observation. See [audit/report.md](audit/report.md) for its scope and discrepancies.
"""


def compile_index():
    notes = {}
    for line in ROWS.splitlines():
        key, role, details, group = line.split("|")
        if key in notes:
            raise ValueError(f"duplicate tag {key}")
        notes[key] = (role, details, group)
    aux = (BASE/".scratch/tex/Technical-VI.aux").read_text()
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}\{(\d+)\}\{(.*?)\}\{(theorem\.[^}]+)\}",aux)
    src = (BASE/"Technical-VI.tex").read_text()
    files = [BASE/(p+".tex") for p in re.findall(r"\\input\{([^}]+)\}",src)]
    positions = {}
    for f in files:
        txt = f.read_text()
        for lineno,line in enumerate(txt.splitlines(),1):
            for tag in re.findall(r"\\label\{([^}]+)\}", line):
                if tag in positions:
                    raise ValueError(f"reused TeX tag {tag}")
                positions[tag] = (f.relative_to(BASE),lineno)
    sections = dict(re.findall(r"\\newlabel\{sec:[^}]+\}\{\{(\d+)\}\{\d+\}\{([^}]+)\}",aux))
    keys = [v[0] for v in labels]
    if len(keys)!=len(set(keys)) or set(keys)!=set(notes):
        raise ValueError("labels disagree "+repr(set(keys)^set(notes)))
    for k in keys:
        if (k.startswith("in:")) != (notes[k][0]=="External"):
            raise ValueError("unexpected external status for "+k)
    result=[PREFACE]
    previous = None
    for k,identifier,page,label,href in labels:
        if href!="theorem."+identifier:
            raise ValueError(f"bad anchor {href}")
        sec=identifier.split(".")[0]
        if sec!=previous:
            result.extend([f"\n### {sec}. {sections[sec]}\n",
                           "| Paper | Page | Statement and TeX tag | Status | Argument and dependencies | Checks |",
                           "|---|---|---|---|---|---|"])
            previous=sec
        path,line=positions[k]
        role, note, group=notes[k]
        checks=group.replace(",",", ") or "—"
        result.append(f"| [{identifier}](Technical-VI.pdf#page={page}) | {page} | {label} "
                      f"([`{k}`]({path}#L{line})) | {role} | {note} | {checks} |")
    result.append(AFTER)
    print("Part VI statement tags",len(labels),"in",len(sections),"numbered sections")
    counts=Counter(v[0] for v in notes.values())
    print("Ledger classes", ", ".join(f"{k} {v}" for k,v in sorted(counts.items())))
    return "\n".join(result)


if __name__=="__main__":
    result=compile_index()
    target=BASE/"PROOF_INDEX.md"
    if sys.argv[1:]==["--write"]:
        target.write_text(result)
    elif sys.argv[1:]:
        raise SystemExit("Expected --write or no arguments")
    if target.read_text()!=result:
        raise SystemExit("FAIL  proof index out of date. Rebuild the PDFs, then regenerate the index.")
    print("PASS  All statement tags, page numbers and file positions match the TeX sources.")
