# Reflection positivity, charged fields and the spin–statistics connection

[Proof index](PROOF_INDEX.md) · [English summary report](REPORT.md) · [English manuscript](paper.pdf) · [LaTeX source](paper.tex) · [Verification transcript](verification.log)

This is the anonymous long-form manuscript. The [proof index](PROOF_INDEX.md) links 25 numbered results and three additional arguments to the PDF and the corresponding lines of the TeX source. Each proof specifies its inputs. The reconstruction results invoked in Sections 1 and 3 remain external mathematical theorems.

The first page maps each conclusion to its hypotheses. Sections 1–2 distinguish four reflection-positive forms from a continuous reconstruction. Sections 3–4 compare extensions with identical observable data and study the obstruction to untwisting. Section 5 distinguishes the two-point sign, exchange of charged fields and the DHR statistics phase. Appendix A specifies the exact and numerical tests. The conditional transfer in Definition 1.4 and Remark 1.5 has a worked Gaussian example. Theorem 2.4 uses exact equality on the lifted even group for its spin statement. Theorem 5.4 propagates asymptotic exchange using a separate continuation hypothesis. Corollary 5.7 lists the sector and normalization assumptions.

This directory is completely self-contained and can be reproduced independently without referencing any external folders, network services, or separate data files. Verification and fresh data generation are separated below.

## Reproduce

Use this directory as the current working directory. The reference execution used Python 3.13.2 and the versions in [requirements.txt](requirements.txt). Install them in an isolated environment if necessary.

~~~sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
~~~

Check distribution integrity and validate the stored data, without running the producer.

~~~sh
shasum -a 256 -c MANIFEST.sha256
python3 -B -W error verify.py
~~~

The final line of a successful verification is **All checks passed.** On systems with GNU coreutils the corresponding integrity command is **sha256sum -c MANIFEST.sha256**. The manifest covers all distributed files except itself. The verifier checks the producer digest, two executions, recorded historical digests and independent mathematical identities. It does not import the generator or read any of the earlier projects.

To recompute all results twice, choose fresh directory names. The driver refuses to overwrite a directory. Run with ordinary Python assertions enabled.

~~~sh
python3 -B -W error code/reproduce.py run-a --against .
python3 -B -W error code/reproduce.py run-b --against run-a
~~~

The byte comparison covers the 32 files in results. Library versions, BLAS and compression implementations can affect bytewise reproducibility of numerical outputs across platforms. For a different platform, run the first command without **--against .** and compare the second run to the first. This tests local determinism only. Preserve the distributed reference material for independent comparisons. No random sampling is used.

## Audit trail

- [code/reproduce.py](code/reproduce.py) builds the kernels, ordered pairing diagrams, exact algebraic models and controls for the reflection, extension and analytic arguments in one executable.
- [verify.py](verify.py) uses Bessel recurrences, separate tensor contractions, rational arithmetic, group counts, direct symbolic differentiation and spectral identities. The Dirac gap uses a purely relative bound of $2\times10^{-12}$ against an independent 65-digit recurrence. General numerical array comparisons use absolute and relative tolerances of $3\times10^{-12}$. The RP decision threshold is specified in Appendix A.1. Full Gram positivity is never inferred from a single finite compression.
- [provenance.json](provenance.json) records SHA-256 values of the earlier reports and scripts used in the integration, and of their 26 matched result files. The integrated edition added angular and polar tests. [original_data_hashes.json](original_data_hashes.json) records all 28 payloads of that edition. The verifier compares those hashes with freshly calculated digests of the corresponding local files. The Korean report documents a correction to the printed Weyl residual.
- [summary.json](summary.json), [environment.json](environment.json), [data_hashes.json](data_hashes.json) and [reproduction.log](reproduction.log) contain counts, run metadata, digests and the two generator outputs. [repeat](repeat/) stores the second run's metadata and [comparison](repeat/comparison.json). Only one copy of identical payloads is distributed.

## Reading the data

There are 27 CSV tables with 1,120 rows, four JSON files and one NumPy archive in [results](results/).

| Subject | Files in results | Reading guide |
|---|---|---|
| Group checks | [presentation.csv](results/presentation.csv), [cohomology.json](results/cohomology.json) | 32 regular-action lifts, linear system sizes, diagram counts and universal coefficients |
| Kernel checks | [dirac_gap.csv](results/dirac_gap.csv), [gaussian_weyl.csv](results/gaussian_weyl.csv) | 14 Bessel gaps and 36 entries of a rank-five exponential Gram on one fibre |
| Symmetry | angular.csv, central.csv, coxeter.csv, polar.csv | Angular values at unit distance, five central bits, pair powers and 64 polar tests |
| Gram matrices | points.csv, tests.csv, grams.npz, exact.csv | Four normals, 160 trials, 1,280 complex blocks and analytic witnesses |
| Ordered states | ordered.json, mixing.csv, charged_shift.csv, u1.csv | Two corners, charge amplitudes and the ordered four-field example |
| Selection tests | operators.csv, car_stages.csv, groups.csv, sign_audit.json | Operator identities, finite CAR embeddings, permutation counts and sign filter |
| Higher moments | grams.csv, colors.csv, locality.csv | 96 symbolic six-point matrices, Green and ordered real-q tests |
| Modular data | units.csv, modular.csv, moments.csv | 498 GNS basis elements, fixed dimensions and charged commutator norms |
| Automorphisms | centralizer.json, obstruction.csv, rotor.csv | Rotation centralizer, sector deficit and rotor boundary conditions |
| Multiplets | su2.csv, exchange.csv, probes.csv | Invariant dimensions, finite compression, flip and external probes |

### Interpreting the certificates

Read **relators** and **edge_hex** as strings to preserve leading zeros. The ten bits, with 1 for the central minus sign, encode the simple squares in order 0 to 3 and the powers for 01, 02, 03, 12, 13, 23. Both cubic signs have been normalized. To recover an edge take bit $4g+i$ from the least significant end of the integer in base 16. Number vertices from zero by breadth-first right multiplication, changing the first sign then interchanging successive positions. The verifier builds a distinct group multiplication table and checks all lifted relators, the generator cocycle equations, and the diagram ranks. “Survives” means that the necessary sign constraints hold. The extension count alone implies no reflection-positive realization.

For the Gaussian control label indices run from 0 to 5 in the order in Appendix A.5. The exponent is an exact rational number. The checker verifies the Laplace formula and the Vandermonde rank over the rationals. Rows 2 and 4 coincide. For the Dirac gap **scaled_gap** is the gap multiplied by $e^u$, and **relative_gap** is the gap divided by $f$.

### Gram tests

In tests.csv, **NH** is a Hermiticity failure. Columns ending in **_H** refer to the Hermitian part only. A negative minimum and a Hermiticity failure are separate diagnostics. A first failure of **2:02** concerns vacuum–quadratic reciprocity, while **2:11** is a linear Gram failure. **none_tested** is limited to the given tests. In colors.csv, residual6 is the normalized squared norm and raw_local records only the triangle test. The unnormalized Gram archive and the exact three-flavour table have different bases.

The following example recovers the retuned Weyl spinor residual at the first normal. The Gaussian Weyl exponentials in the Gaussian control belong to a different, scalar example.

~~~python
import numpy as np

with np.load("results/grams.npz", allow_pickle=False) as data:
    a = data["Weyl_retuned_n0_Q13"]
    b = data["Weyl_retuned_n0_Q31"]
    print(np.max(np.abs(a - b.conj().T)))  # approximately 0.066580763
~~~

## Typeset

The English paper uses a self-contained bibliography. TeX Live 2024 with pdfLaTeX, NewTX, amsmath, amsthm, microtype, tabularx, fancyhdr, bookmark and hyperref was used. Compile into a fresh build directory to keep the distributed PDF untouched.

~~~sh
mkdir -p build
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
~~~

The document uses the standard article class with a mathematical-physics journal layout. No publisher-specific class or author data are required. The included software checks finite models and identities. Analytic arguments and the applicability of external reconstruction and sector theorems require mathematical review.
