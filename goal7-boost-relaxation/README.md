# Part VII · Modular boosts and alternative criteria

[Technical report](Technical-VII.pdf) · [Two-page brief](K-VII.pdf) · [Korean summary](SUMMARY_KO.md) · [Assumptions](ASSUMPTIONS.md) · [Proof index](PROOF_INDEX.md) · [Source audit](DEPENDENCIES.md)

The editable entry points are [Technical-VII.tex](Technical-VII.tex) and [K-VII.tex](K-VII.tex), with the section sources in [src](src/) and [vii-style.sty](vii-style.sty). The style, read-only Lean launcher, audit and build helpers adapt the companion projects. There is no need to build or change either companion.

## Reproduce from this folder

The reference environment uses Python 3.13.2 with [these packages](requirements.txt), TeX Live 2024 with pdfLaTeX, Poppler pdftoppm, Lean 4.36.0 and the pinned Mathlib build. Numerical CSV values use eleven significant digits with small roundoff displayed as zero. Internal comparisons are made before formatting. Floating point libraries on another platform may change a last digit. The script treats a stored-table mismatch as a failure.

```sh
python3 -B qa/manifest.py
python3 -B audit/ladder.py
python3 -B -W error verify.py
python3 -B lean/audit.py
sh qa/build.sh
python3 -B qa/pages.py
python3 -B audit/observe.py
python3 -B qa/manifest.py
```

The first and last commands check the complete inventory, including unexpected files. An independent check of listed bytes is `shasum -a 256 -c MANIFEST.sha256`. The inventory excludes itself, `.scratch`, `.lake`, Python caches and Finder metadata. Generated Lean objects, LaTeX logs and rendered previews stay in `.scratch`. Rebuilding a PDF in a different distribution may change the hash. Use a separate copy if preserving released PDF bytes.

The source audit reads the 24 TeX files and proof index from the sibling `goal6-local-algebras`. It requires no write access there. [Decisions](audit/decisions.txt) are the manually reviewed mathematical classifications. The program verifies all numbered starts, cited ranges, line hashes and table agreement. A line hash is computed from UTF-8 text without its newline. Files with no numbered theorems are included. Regeneration commands are `python3 -B audit/ladder.py --write` and then `python3 -B verify.py --write`. Use check mode for routine verification.

The pinned Lean driver reads the built dependencies in `../lean-I-V/.lake/packages` relative to this folder, or an absolute path in `VII_PACKAGES`. It runs Lean directly and checks both checkout revision and toolchain. It does not run Lake in a protected tree. The formal scope and the list of audited declarations are in [lean/PROOF_MAP.md](lean/PROOF_MAP.md). The package lock is included. No network operation is required with the listed dependencies installed.

## Interpreting checks

* [Numerical log](verification.log) and [tables](data/) cover finite identities, scalar and matrix examples, group actions, geometric ranks, a measured erasure channel and the implications of the five analytic model reductions. The matrices in the residual table use a faithful finite standard pair with trivial translations. A finite joint translation spectrum invariant under all connected boosts has only zero momentum. This finite check cannot be a nontrivial positive-energy vacuum spacetime model.
* [Model table](data/models.csv) records the analytic premise and the verdict separately. The finite projection ranks and probabilities are illustrations. The free and hidden nuclear index comparison uses isometric embedding. The kinematic table tests on-shell formulas and a little-group character.
* [Lean log](lean/AxiomAudit.log) records checked algebraic lemmas only. The [PDF log](qa/pdf_check.log) covers page structure and rendering of both outputs.
* [Protection report](audit/protection.log) compares the named paths in the two snapshots by lstat, including access times. This is a scoped comparison, not an exhaustive forensic certificate. It covers the recorded interval after initial discovery. Running the observer without arguments compares the saved records offline. The snapshots are write-once records and need no regeneration.

## Observed metadata differences

Five of the 101 recorded names changed link count from one to two during the observation period. These are the two ledgers and two TeX sources listed for `final-I-V` and the `lean-I-V` package manifest. The recorded inode numbers, sizes, permissions and modification times agreed. The [follow-up comparison](audit/followup.log) checked the five file contents against their pre-existing releases' manifests and found all five matches. None of those inodes was present in Part VII. No actor is identified by these observations. No protected path was relinked, rewritten or restored by this work. The extra script `python3 -B audit/followup.py` is a read-only live content check against those manifests.
