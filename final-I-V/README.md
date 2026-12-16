# From Observation Records to Spacetime

Research edition v1.0 · Parts I–V · 16 December 2026

Start with [the reading edition](Reading-I-V.pdf) for the assumptions and proof structure or [the integrated edition](Integrated-I-V.pdf) for the complete technical chapters. The separate volumes repeat the common chapter. Page numbers in links count the cover. Internal page numbers restart in each component.

| Volume | File pages in the integrated edition | Editable source |
|---|---|---|
| Common chapter | [2–10](Integrated-I-V.pdf#page=2) | [U](src/U.tex) |
| [I · Reflection positivity and spectra](Part-01-I.pdf) | [11–139](Integrated-I-V.pdf#page=11) | [Synthesis](src/K-I.tex) · [Technical](src/Technical-I/paper.tex) |
| [II · Exchange signs and charges](Part-02-II.pdf) | [140–201](Integrated-I-V.pdf#page=140) | [Synthesis](src/K-II.tex) · [Technical](src/Technical-II/paper.tex) |
| [III · Modular geometry and local fields](Part-03-III.pdf) | [202–336](Integrated-I-V.pdf#page=202) | [Synthesis](src/K-III.tex) · [III-A](src/Technical-III-A/paper.tex) · [III-B](src/Technical-III-B/paper.tex) |
| [IV · Finite cuts and continuum limits](Part-04-IV.pdf) | [337–426](Integrated-I-V.pdf#page=337) | [Synthesis](src/K-IV.tex) · [Technical](src/Technical-IV/paper.tex) · [Plot](src/Technical-IV/results/plot.csv) |
| [V · Time records and spacetime](Part-05-V.pdf) | [427–523](Integrated-I-V.pdf#page=427) | [Synthesis](src/K-V.tex) · [Technical](src/Technical-V/paper.tex) |

[Audit](AUDIT_REPORT.md) · [Primary sources](CITATION_CHECK.md) · [Assumptions](ASSUMPTIONS.md) · [Proof index](PROOF_INDEX.md) · [Verification transcript](verification.log)

## Verification

Run from this directory in its original workspace. The release verifier uses Python 3.11 or later. The hashes alone can be checked away from this workspace. The predecessor manifest, source registries and content comparison require the protected siblings to remain present.

```sh
python3 -B verify.py
shasum -a 256 -c MANIFEST.sha256
python3 -B verify.py --deep
```

The manifest covers the complete release inventory except itself, including the log. The verifier never refreshes that inventory or the upstream baseline. The last command uses a fresh temporary directory for all twelve components and the seven assembled PDFs. It requires pdfLaTeX on PATH and a Python environment with pypdf, pypdfium2, Pillow and reportlab. The recorded build used TeX Live 2024 (pdfTeX 1.40.26), Python 3.12.16, pypdf 6.21.4, pypdfium2 5.13.0 and reportlab 4.4.10. It uses the installed Codex runtime when available. Set `FINAL_IV_PYTHON` to choose an equivalent interpreter. Byte comparisons are environment sensitive. For a stand-alone rebuild of the PDFs with the supplied sources, run `python3 -B tools/deep_check.py` in that environment. It compares the temporary output with this release and leaves the release untouched.

**Protection finding.** Content and paths match the [initial inventory](qa/protected.json). A mode and a directory timestamp changed in QM_github during the session. The [delta](qa/protection-delta.tsv) records both observations. The default verifier reports those differences, fails on new differences and tests file hashes without exceptions. For literal metadata equality use `python3 -B verify.py --strict-metadata`. This additional diagnostic returns nonzero while the recorded differences persist. No protected path is repaired or written by either mode.

The release tests check document identity, cross-references, reviewer corrections and selected mathematical calculations. Source interpretation is recorded by hand in the primary-source comparison. No proof assistant or previous physics workload is invoked by the release verifier.
