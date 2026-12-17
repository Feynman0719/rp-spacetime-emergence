# Part VI · Bounded local algebras and dimension

Research companion to Parts I–V v1.0, Option A. This directory contains both papers, the assumption and proof ledgers, the verification programs and their recorded results. The only Korean text prepared for the research release is [SUMMARY_KO.md](SUMMARY_KO.md).

**Protection finding.** The recorded metadata comparisons contain differences. The work products were directed to this new directory. The [protection report](audit/report.md) distinguishes observed changes, unavailable names and limits of attribution. Full preservation of every protected timestamp and path cannot be certified. The reproduction command checks this evidence offline.

## Reading path

| Question | Starting point |
|---|---|
| What follows from the wedge output of V.5b? | [Short paper, 11 pages](K-VI.pdf) and [source](K-VI.tex) |
| Where are the arguments and explicit model calculations? | [Technical paper, 78 pages](Technical-VI.pdf), [main source](Technical-VI.tex), [sections](src/) and [style](vi-style.sty) |
| What are the precise inputs and failed candidates? | [Assumptions and theorem ledger](ASSUMPTIONS.md), especially §§3–5 |
| What is the proof status of each numbered result? | [Index of 96 statements](PROOF_INDEX.md) with page numbers and links to source lines |
| What did Lean check? | [Formal statement map](lean/PROOF_MAP.md), [Lean sources](lean/LocalVI/), [audit file](lean/AxiomAudit.lean) and [audit log](lean/AxiomAudit.log) |
| Can the numbers and diagrams be reproduced? | [Verification program](verify.py), [18 tables](data/), [calculation log](verification.log) and [plot definitions](src/plots.tex) |
| Did the release reproduce? | [Combined run](qa/validation.log), [inventory](MANIFEST.sha256) and [offline evidence check](audit/report.py) |

## Main distinctions

1. **Localization.** In the common representation form the join of exterior wedge commutants. At each radius the large-penalty excess of a faithful preparation over the vacuum gives its missing weight exactly. Along an increasing exhaustion the unit-penalty excess tends to zero exactly for joint cyclicity under the vacuum and spectrum hypotheses. A hierarchy of finite matrix tests uses single-wedge words and their overlaps. The operator norm budget stays fixed until the record limit. The nonlinear score of Theorems 3.12–3.13 recovers the exact missing joint weight at unit column cost. This one cost also detects nontriviality of each region.
2. **Obstructions.** Continuous spin is excluded from the jointly generated space in the four-dimensional setting. A massive deformation has the same Poincaré representation, vacuum and wedge modular data as the ordinary scalar, yet every bounded intersection is scalar. Tensoring with either invisible theory can leave all bounded vacuum moments unchanged. An upper bound on bounded excitations cannot test for the missing space. For the canonical Bose examples, three independent opposite pairs in one frame detect the entire continuous-spin obstruction at a single radius. Fewer paired directions cannot do so. There is no fixed finite bound on the required word lengths.
3. **Positive hypotheses.** An identified jointly Gaussian generating family, or ordered scattering completeness together with a visible isolated shell, gives more specialized sufficient tests. A finite-multiplicity threshold applies to a specific fully supported packet. The strictly local interacting constructions examined here are two-dimensional. A general four-dimensional interacting model would require additional input.
4. **Dimension.** A bounded inclusion count, a metric from unit-ball vacuum orbits and a modular wedge count identify the dimension under different nondegeneracy conditions. These are uniqueness statements within the realization class of §1. The energy nuclear norm and the conformal trace are different quantities. Both can count extra particle species at fixed spacetime dimension.
5. **Finite response dimension.** With just one nonscalar bounded algebra, the number of averaged real projection readings with a positive-volume joint range is exactly twice the spacetime dimension, after minimizing over dense probe lists. The same result holds with compressed modular resolvents extended by zero off each cyclic space. The whole unlabelled family is required. Statements 7.8–7.12 give the proofs and the third Gram block that connects the two questions.
6. **Time-axis ambiguity.** In 11.12, six free scalars in six dimensions and a four-dimensional helicity tower have the same vacuum, physical time and algebras for all diamonds with both tips on the time axis, up to one unitary. Every diamond is cyclic. Analogous pairs exist in every even dimension above four. Their full families are distinguished by the counts.

## Reproduction

Run from this directory. The first command verifies the declared file set and hashes before execution. The last checks it again after fresh local builds.

```sh
python3 -B qa/manifest.py
python3 -B qa/reproduce.py
python3 -B qa/manifest.py
```

A second checksum implementation can check the same digest list with `shasum -a 256 -c MANIFEST.sha256`. The Python inventory additionally detects unlisted release files. The inventory excludes itself, `.scratch/`, `.lake/`, `__pycache__/` and `.DS_Store`. The hashes identify this local release. They provide no external signature.

The combined driver recomputes 19 groups of finite and symbolic checks, byte-compares the calculation and Lean logs, compiles both documents three times with fixed dates in `.scratch/tex/`, compares the two PDFs byte for byte, verifies the statement index, renders every page, checks the local documentation links and validates the recorded filesystem differences. It never invokes the two live filesystem scanners. Prebuilt Lean dependencies are read from a separate cache. All new build products of this command go into `.scratch/`.

The byte comparisons are intentionally strict for the recorded environment. A different architecture, version banner, TeX font bundle or numeric library may affect the bytes. Run the relevant individual checks to distinguish such differences from substantive failures.

### Environment used

- Python 3.13.2 on macOS arm64. Version pins for NumPy, SymPy, mpmath, pypdf and Pillow are in [requirements.txt](requirements.txt). The trace calculations use 65 decimal working digits and analytic truncation estimates. Floating-point operations are not interval-certified.
- Lean 4.36.0, compiler commit `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`. Mathlib commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, with the remaining dependency revisions in [the Lake manifest](lean/lake-manifest.json). The audit reads the toolchain and Mathlib HEAD and trusts the existing dependency objects. It rebuilds the local modules.
- The [Lean launcher](lean/run-lean) uses the existing `../lean-I-V/.lake/packages` relative to this release directory, falling back to `lean/.lake/packages`. On another machine set `VI_PACKAGES` to the absolute path of a built cache matching the manifest. The local project can be prepared separately with its pinned [Lake configuration](lean/lakefile.toml) and toolchain. No automatic network download is part of the reproduction.
- pdfLaTeX from TeX Live 2024 with the packages in [vi-style.sty](vi-style.sty), including New TX, Source Sans Pro, Inconsolata and PGFPlots. The [build script](qa/build.sh) fixes the date, disables shell escape and rejects warnings or box errors on the final pass. PDF checks use `pdftoppm` from Poppler 26.11.0, pypdf and Pillow.

### Individual checks

```sh
python3 -B -Werror verify.py
python3 -B lean/audit.py
VI_STAGE_ONLY=1 sh qa/build.sh
python3 -B qa/index.py
python3 -B qa/pdf_check.py
python3 -B qa/documentation.py
python3 -B audit/report.py
```

The index checker uses the auxiliary file produced by the TeX build. PDF contact sheets are created under `.scratch/render/`. The numerical tests include exact finite witnesses, independent formulas and high-precision limits. See §12 for the distinct checks and the scope of each. Finite samples cannot establish continuum localization, operator affiliation, an infinite-dimensional nuclear bound or a scattering theorem.

The [formalization](lean/PROOF_MAP.md) covers 120 named theorems in 20 modules. It includes the arbitrary-Hilbert-space exterior distance argument, weighted preparation, diagonal equivalence, paired-wedge estimates, angular multiplicities, projection increments and the compressed graph minimum. The allowed axiomatic dependencies are `propext`, `Classical.choice` and `Quot.sound`. The project does not import any placeholder proof of the external results in Parts I–V. The analytical proofs outside these modules remain subject to independent review.

## Handling the audit data

The files in [audit/](audit/) include local path names, original hashes and metadata. Keep these machine-specific records private when sharing the papers. The initial scan used ordinary reads. A read may change access times. Subsequent comparisons used only stat information for previously known names. No endpoint file hashes were collected. The [raw endpoint log](audit/protection.log) records discrepancies, and the [report](audit/report.md) explains the counters. Do not run `audit/protect.py` or `audit/check.py` for reproduction. They are included solely to document the acquisition protocol.
