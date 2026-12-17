# Part VI B · Physical observables from temporal probes

**What can be inferred?** A simple ground state and a time group fail to select either a concrete nontrivial standard future or a unique physical theory modulo unitary equivalence. Independently identified interaction channels change the question. Under a linear density hypothesis their first two real response orders determine the named operators. With unrestricted time labels the full hierarchy instead determines all ordered moments, including for probes that need several applications to generate the space. The ambient cyclicity promise is separate. A calibrated binary reference chosen in advance can measure an arbitrary additional coupling on the stated continuum time types at fourth order. With unbounded waits and energy transfer a single scaled time pattern even gives a uniform inverse. Two finite kicks suffice if the new observable is only a readout. All these statements presuppose access to that observable. Response gaps give a candidate chart. Testing standardness, duality and modular transport of the algebras built from the actual channels yields a spacetime action. Two incommensurable waits test the internal time correction by a sharp operator-norm gap. Generating those algebras from rest intersections is equivalent to joint cyclicity. It makes the rest radius exact. With freely designed channels the ordinary four-dimensional range is exactly the jointly cyclic class with nonscalar diamonds at every scale.

## Where to start

| Question | File or section |
|---|---|
| What is and is not selected? | [Reading paper, 16 pages](K-VI-B.pdf) and [Korean summary](SUMMARY_KO.md) |
| Which data are irreducible? | [Technical paper, 112 pages](Technical-VI-B.pdf), [Section 2](Technical-VI-B.pdf#page=4) and [Section 11](Technical-VI-B.pdf#page=94) |
| What do extra preparations change? | [Minimal rank and instability](Technical-VI-B.pdf#page=9) and [an invisible summand](Technical-VI-B.pdf#page=97) |
| How can one binary letter still hide an arbitrary choice? | [Fixed-future generation](Technical-VI-B.pdf#page=22) and [encoding lab data](Technical-VI-B.pdf#page=34) |
| Which responses suffice? | [Reconstruction](Technical-VI-B.pdf#page=26), [chronological limitation](Technical-VI-B.pdf#page=30), [the massive deformation](Technical-VI-B.pdf#page=91) and [the odd-only test](Technical-VI-B.pdf#page=93) |
| How far must the response sequence go? | [Conversion at every order](Technical-VI-B.pdf#page=39), [stopping criterion](Technical-VI-B.pdf#page=40) and [finite-word error control](Technical-VI-B.pdf#page=41) |
| What can a reference fixed in advance measure? | [Regularity and chronological order](Technical-VI-B.pdf#page=43), [a fixed reference](Technical-VI-B.pdf#page=44), [two fixed waits](Technical-VI-B.pdf#page=45) and [a five-level test](Technical-VI-B.pdf#page=47) |
| Can one fixed binary instrument be stable? | [One scaled pattern](Technical-VI-B.pdf#page=48), [two finite kicks](Technical-VI-B.pdf#page=50), [costs](Technical-VI-B.pdf#page=51) and [finite scheduling](Technical-VI-B.pdf#page=52) |
| What does the time spectrum decide? | [Existence of stable finite-order measurements](Technical-VI-B.pdf#page=54), [the pure point obstruction and interacting case](Technical-VI-B.pdf#page=56) |
| Can the one-line example be distinguished? | [Two complete axes](Technical-VI-B.pdf#page=57) and [the much smaller scalar probe experiment](Technical-VI-B.pdf#page=85) |
| How does a list acquire directions? | [Chart](Technical-VI-B.pdf#page=61), [transport](Technical-VI-B.pdf#page=64), [selection](Technical-VI-B.pdf#page=69) and [existence](Technical-VI-B.pdf#page=78) |
| Can the extra localization test be removed? | [Rest generation](Technical-VI-B.pdf#page=74), [the selected letters](Technical-VI-B.pdf#page=77) and [a missed parity sector](Technical-VI-B.pdf#page=87) |
| Can one clock change be detected? | [Two-time calibration](Technical-VI-B.pdf#page=98), [the field comparison](Technical-VI-B.pdf#page=99), [the perturbed time](Technical-VI-B.pdf#page=101) and [resolution checks](Technical-VI-B.pdf#page=103) |
| What is proved directly? | [Proof index](PROOF_INDEX.md) with source lines, pages, local proof modules and CSV files |
| Which models or hypotheses are being imported? | [Assumptions, source versions and candidate matrix](ASSUMPTIONS.md) |
| What does Lean check? | [Proof map](lean/PROOF_MAP.md), [theorem driver](lean/AxiomAudit.lean) and [audit log](lean/AxiomAudit.log) |

Read the conclusions with the distinctions between a clock in the laboratory, a modular boost and the inward shift at one setting. The model comparisons refer to the assigned representations and couplings. The mark consists of accessible operations and comparisons on a common space. Neither a position label nor a pre-existing list of wedge algebras is an argument of the chart algorithm. The form of the candidate regions and demanding transport tests enter explicitly after calibration.

## Reproduce the release

Run the following from this directory. The first command checks both missing and unexpected release files. The second redoes the calculations, compiles the local Lean modules from source, rebuilds both PDFs with fixed dates, checks the two maps, renders the PDFs, checks internal links and compares the two saved metadata observations offline. It compares bytes with the archived products and returns an error on disagreement.

```sh
python3 -B qa/manifest.py
python3 -B qa/reproduce.py
python3 -B qa/isolated.py
```

The third command additionally runs the [isolated replay](qa/isolated.py). It creates a temporary directory under `.scratch`, copies only files in the verified release inventory and the manifest, checks the inventory there before and after the build, and compares the transcript with the [archived run](qa/reproduction.log). No compiled local modules, TeX auxiliaries or rendered pages are copied. This test shares the installed compiler and third-party libraries.

Useful separate checks are

```sh
python3 -B -Werror verify.py
python3 -B lean/audit.py
VIB_STAGE_ONLY=1 sh qa/build.sh
python3 -B qa/lean_map.py
python3 -B qa/index.py
python3 -B qa/pdf_check.py
python3 -B qa/documentation.py
python3 -B audit/observe.py
shasum -a 256 -c MANIFEST.sha256
```

The default calculation mode recomputes and compares the CSV files, with exact symbolic and numerical checks performed before rounding. The local replay writes transient products below `.scratch/`. It requires no web requests, new dependency checkouts or changes to the companion projects. Use an already installed pinned compiler and prebuilt dependencies. A complete replay is intentionally stricter than mathematical agreement. Version strings, floating-point rounding, PDF serialization or rendered margins can differ with the platform.

### Recorded environment

- Python 3.13.2 on arm64 macOS. [Python package versions](requirements.txt) pin NumPy 2.2.4, SymPy 1.13.3, mpmath 1.3.0, pypdf 6.7.5 and Pillow 11.3.0. The numerical calculations use the first three. The last two check the PDFs. The random seed is 61023061 with separate group indices. The multiple-precision checks use 65 decimal digits.
- Lean 4.36.0, compiler revision `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`. Mathlib revision `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The default prebuilt package location relative to this directory is `../lean-I-V/.lake/packages`. For a separate installation set `VIB_PACKAGES` to the absolute path of a built package directory containing Mathlib and its dependencies. The driver checks the recorded checkout revision. It trusts the installation and does not rebuild external packages. See the [lock](lean/lake-manifest.json) and [launcher](lean/run-lean).
- pdfTeX 3.141592653-2.6-1.40.26, TeX Live 2024, and Poppler `pdftoppm` 26.11.0. The [build script](qa/build.sh) runs three passes without shell escape and fails on final warnings and box errors. The shared [typesetting file](letters.sty) reads [plot definitions](src/plots.tex) which use the archived CSV tables. The paper sources are [Technical-VI-B.tex](Technical-VI-B.tex) including its [sections](src/) and [K-VI-B.tex](K-VI-B.tex).

### Which records to inspect

- [Verification log](verification.log) and [calculation source](verify.py). The index identifies all 69 groups and 1378 data rows. Examples include a [degenerate seven-level inverse](data/tomography.csv), [finite warped Fock sectors](data/warp.csv), [parallel axes](data/axis_waits.csv), [planar scalar profiles](data/plane_words.csv), [higher responses](data/response_words.csv), [the stopping test](data/plateau.csv), [compression errors](data/compression_error.csv), [reference rank](data/fixed_reference.csv), [two fixed waits](data/reference_waits.csv), [weak coupling](data/reference_condition.csv), [scaled responses](data/long_pattern.csv), [two inversions](data/long_rank.csv), [clock drift](data/long_drift.csv), [integer scales](data/long_scale.csv), [a singular continuous law](data/continuous_spectrum.csv), [spectral blocks](data/spectral_blocks.csv), [charge phases](data/charge_clock.csv), [rank-one spectral perturbation](data/embedded_line.csv), [rounding](data/rounded_time.csv), [odd-only responses](data/odd_warp.csv), [two averaging windows](data/short_window.csv), [the cost of shortening a window](data/window_cost.csv), [an affine group calculation](data/rest_frame.csv) and [a rank loss at finite precision](data/odd_columns.csv).
- [Formal audit](lean/audit.py) recompiles 38 proof modules and the aggregate import. It queries all 324 local theorems and lemmas under `autoImplicit=false` and `warningAsError=true`. Each dependency set must be contained in `{propext, Classical.choice, Quot.sound}`. The map describes the exact hypotheses at the boundary of each formal result.
- [PDF checks](qa/pdf_check.log) include all 121 printed statement locations, internal destinations, paper URLs, font embedding, extraction and page margins. The [full replay](qa/reproduce.py) compares separately stored logs, including these checks. Its release transcript is `qa/reproduction.log`.
- The [observation script](audit/observe.py) without arguments reads only the two saved JSON files. The [metadata report](audit/comparison.log) records zero differences or lookup errors for the 48 selected names. The list covers designated root names and specific references. Sampling does not traverse protected subtrees, hash their contents or certify every protected file. Access times can be affected by ordinary reads. The first observation was made near the start, after preliminary name and reference checks. It is not a pre-session snapshot.
- `MANIFEST.sha256` covers the delivered files except itself. `.scratch`, `.lake`, `__pycache__` and `.DS_Store` are outside the inventory. The metadata files are observations of names, independent of the release hashes.

### Scope

This is a research manuscript with direct arguments, counterexamples and explicitly imported inputs from Parts I–V, Part VI A and the cited literature. There is no automatic check of the external theorems or of the entire continuum reconstruction. Finite matrices never establish a proper standard future for a bounded clock. Numerical masks sampled on a finite grid cannot certify infinitely many exact zeros. A passing dense sample is an existence and identification result under a detector hypothesis. Picking the physical interaction from an unmarked state remains obstructed.

For development on a copy, the optional `--write` modes on the numerical, map and manifest scripts replace their corresponding local products. The normal replay does not invoke them. The two metadata snapshots are one-time observations and are never regenerated during a replay.
