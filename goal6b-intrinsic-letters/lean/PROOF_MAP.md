# Lean proof map for Part VI B

All 324 named local theorems and lemmas in 38 modules were rebuilt and queried individually. The map uses the order in [LetterVI.lean](LetterVI.lean). Statement numbers refer to the [technical paper](../Technical-VI-B.pdf) and [proof index](../PROOF_INDEX.md). Each row identifies the portion actually formalized.

## Audit and trust boundary

- Lean 4.36.0, compiler `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`. Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. See the [toolchain](lean-toolchain), [Lake package](lakefile.toml) and [lock](lake-manifest.json).
- [run-lean](run-lean) passes `-DautoImplicit=false -DwarningAsError=true` on every invocation. [audit.py](audit.py) checks the pin and tool versions, recompiles local sources, checks the generated declaration inventory, rejects forbidden proof shortcuts and parses every result from [AxiomAudit.lean](AxiomAudit.lean). The [audit log](AxiomAudit.log) includes the compiled source digests.
- Counts of declarations mentioning each axiom, with possible overlap, are `Classical.choice` (293), `Quot.sound` (295), `propext` (316). No other axioms occur in the reports. The local sources have no `sorry`, `admit` or user axiom.
- The Lean kernel, compiler, library and prebuilt dependency objects are trusted. The check compares Mathlib HEAD to the pinned revision. It does not rebuild Mathlib or hash every file of the dependency checkout.
- No postulate stands for a companion result or literature theorem. Spectral disintegration, modular theory, Fourier boundary values, Baire arguments, generation in type III, the field models and the global reconstruction remain paper arguments. A conclusion involving an analytic bound can use that bound as an explicit local hypothesis.

## Replay

From the release root use `python3 -B lean/audit.py`. The default read-only package location is `../lean-I-V/.lake/packages` relative to the release root. A built copy of the same packages can be specified with an absolute `VIB_PACKAGES` path. If the default is unavailable, the launcher also accepts `lean/.lake/packages`. Only the local modules are built under `.scratch/olean`. The optional `--generate` rewrites the two local driver sources after development changes. Ordinary validation uses no generation flag.

## Modules

| Module | Statements | Count | Verified content |
|---|---|---:|---|
| [Stabilizer](LetterVI/Stabilizer.lean) | 2.1, 4.7, 11.3 | 6 | Equivariant selection on a transitive class, impossibility of a single decoder on indistinguishable pairs, and a decoder on the range of any orbit-separating datum. |
| [Corners](LetterVI/Corners.lean) | 2.2 | 7 | Character averaging in an arbitrary complex algebra and membership of the resulting corner in an invariant submodule. |
| [Vacuum](LetterVI/Vacuum.lean) | 2.2 | 5 | For bounded operators on a complex Hilbert space, the phase and adjoint identities, commutation with a preserving operator, and collapse of separating subspaces. |
| [UnitPhase](LetterVI/UnitPhase.lean) | 2.2 | 2 | An explicit primitive cube root and the phase obstruction for a separating star subalgebra of bounded operators. The rank-one formula, self-adjointness and vacuum normalization of the projection are hypotheses. |
| [Gauge](LetterVI/Gauge.lean) | 2.1–2.4, 4.5 | 9 | The ground and excited summands of a concrete Hilbert model, its sign change, covariance and the action of a map fixed on all columns. |
| [Predictor](LetterVI/Predictor.lean) | 3.1, 3.4 | 7 | Real Hilbert-space projection norms, exact squared errors, monotonicity, sensitivity to a vector and the sandwich bound. |
| [Perturbation](LetterVI/Perturbation.lean) | 3.3, 3.6, 4.9 | 7 | Two- and three-factor norm differences, a telescoping bound on finite products of contractions and the scalar gap estimates after the spectral argument. |
| [Commutators](LetterVI/Commutators.lean) | 2.3, 6.4, 10.6 | 5 | Norm witnesses from commutators, passage to a limiting lower bound and stability of strictly nonzero tests. |
| [Marks](LetterVI/Marks.lean) | 2.9–2.11, 3.5 | 13 | Invariance under relative phases forces a cyclic separating algebra to see the whole marked subspace on an arbitrary Hilbert space. Commutation on total columns, a preparation column, weighted prefix cancellation, strong convergence of conjugates, transfer of commutator witnesses, discontinuity, the half-distance lower bound and a shifted spectral threshold. |
| [Transfer](LetterVI/Transfer.lean) | 3.5 | 7 | Dyadic widths, repeated factors, conversion to exponential decay and numerical inequalities used after the spectral block estimate. |
| [Response](LetterVI/Response.lean) | 3.3, 4.1, 4.5, 4.8 | 8 | Invisible perturbations of a column, a nonvanishing commutator, response expansion and reconstruction of left and right multiplications. |
| [Averages](LetterVI/Averages.lean) | 4.3–4.4 | 6 | Finite sums over spectral cells, cancellation of diagonal terms and the norm estimate after identifying the averaged commutator. |
| [Chronology](LetterVI/Chronology.lean) | 4.11 | 6 | Antisymmetry, cyclic cancellation, invisibility in an earliest chamber, the linear inverse in a Fourier sector and sign constraints. |
| [Frequencies](LetterVI/Frequencies.lean) | 4.3, 4.12 | 7 | Sorting positive spectral terms, the degenerate diagonal, finite matrix reconstruction from two waiting variables and elementary bounds. |
| [Packing](LetterVI/Packing.lean) | 4.13–4.14 | 5 | Isolation, reading and perturbation of a single addressed block, given links and the relevant projection identities. |
| [Binary](LetterVI/Binary.lean) | 4.15–4.17 | 10 | Self-adjoint and involutive block matrices from commuting square roots, recovery of a graph link and of stored parts, and scalar bandwidth and address bounds. |
| [Axial](LetterVI/Axial.lean) | 3.10–3.13 | 12 | Two-projection relations, the exact graph projection in a star ring, polar reading, cancellation and inversion of the two nonzero characters. |
| [Seed](LetterVI/Seed.lean) | 3.14, 3.18 | 10 | Spectral polynomial recovery in a ternary letter, binary reading, a corner isometry, and recovery of all matrix slots from nonzero cross coefficients and the given linear relations. |
| [Window](LetterVI/Window.lean) | 3.15–3.17 | 14 | Projection dilation and compression, two block moments, fixed-probability adjustment by continuity, a vacuum norm bound, promotion of a vacuum limit to strong convergence, strong squares and the variance decoder under the indicated limits. Reflection words on Hilbert vectors and the polynomial cost bound against an orthogonal witness. |
| [Gram](LetterVI/Gram.lean) | 4.1, 4.9, 4.17 | 6 | For arbitrary complete complex Hilbert spaces, construction of a surjective linear isometry from two total families with equal Gram data. Equality on dense matrix elements and intertwining. |
| [Depth](LetterVI/Depth.lean) | 4.17 | 8 | Actual list words, self-adjoint reversal, blindness through twice the depth, and a unitary intertwining both alphabets from the length bound and density. Agreement of shifts requires their action on the columns. |
| [Hierarchy](LetterVI/Hierarchy.lean) | 4.19–4.21 | 11 | Adjacent Jacobi exchange and commutator product rule. An induction on lists of weighted Lie blocks converts agreement of block means to agreement of all words up to a slot bound, assuming the spectral separation implication. On Hilbert spaces, inclusion of one more word layer is equivalent to containing all words, with a projection formula for unitary leakage. The quadratic error estimate is proved for arbitrary products in a normed ring with complementary bounded projections and both off-diagonal bounds. |
| [Reference](LetterVI/Reference.lean) | 4.22–4.26 | 13 | Arbitrary repeated unknown insertions are invisible through twice a given length if they annihilate the earlier reference words. Rank-two probes on complex Hilbert spaces give the two responses and the phase readout. The scalar norm bound, a telescoping cutoff budget and the two high-vector estimate are included. The spectral and chronological parts remain analytic. |
| [LongWait](LetterVI/LongWait.lean) | 4.28–4.32 | 19 | The four-commutator readout on complex Hilbert spaces, both calibrated rows and the action of the last two involutions, finite-pulse cancellation, norm budgets and the single-kick projection obstruction. Affine frequency collisions, existence outside a forbidden finite set, the prefix estimate and finite error arithmetic. The time realization, Baire argument and assignment of the full vector family are in the paper. |
| [Spectral](LetterVI/Spectral.lean) | 4.33 | 8 | For arbitrary Hilbert-space word lists, a uniform thinness hypothesis after at most k controls bounds every moment discrepancy with repeated unknowns through length 2k+2. Includes the projection identity and the finite-pulse polynomial of degree two for an involution. The decomposition of spectral types and the infinite sequence arguments remain analytic. |
| [ClockTest](LetterVI/ClockTest.lean) | 11.5, 11.8–11.9 | 13 | The actual two-time norm gap from the irrational rotation of a charge, given the spectral bounds on its multiples. A bounded charge subgroup is trivial. Includes the sign and noise tests, energy shift and logarithm in the embedded eigenvalue, its rank-one equation on a Hilbert space, and spectral rounding. The support addition argument and free-field cores are in the paper. |
| [Blind](LetterVI/Blind.lean) | 11.4 | 5 | An arbitrary isometry preserving the vacuum transports all time labels under the stated commutation law. Induction on actual word lists proves exact agreement of every ordered moment. A proper closed containing subspace rules out totality. |
| [PathGap](LetterVI/PathGap.lean) | 4.18 | 9 | A finite weighted path quadratic form, its positive cosine profile, the exact lower bound and scalar passage to the norm gap after the Hilbert-space estimates. |
| [Radial](LetterVI/Radial.lean) | 9.7–9.10 | 10 | Coefficient ratio, its injectivity and inverse, the directional deficit and the finite two-sample error bounds, assuming the Taylor errors. |
| [Axes](LetterVI/Axes.lean) | 5.1–5.5 | 9 | A multiplicity identity, the singular-value ratio, its flat locus, the central example, opposite waits and separation by spread. |
| [Widths](LetterVI/Widths.lean) | 6.1–6.3 | 11 | Ball inclusions, midpoint subtraction, extremal differences, half-range reconstruction and error propagation for distances and squared distances. |
| [Masks](LetterVI/Masks.lean) | 6.1, 6.4, 9.3 | 5 | A third-channel implication with a witness for failure, mixed coefficients, the exceptional-value bound and finite threshold and analytic discard logic. |
| [Geometry](LetterVI/Geometry.lean) | 6.2, 8.1–8.2 | 6 | Real Hilbert-space normal decomposition, orthogonality and lengths, and the Gram reconstruction identity. |
| [Central](LetterVI/Central.lean) | 7.5–7.8 | 6 | Central discrepancy, sign reversal and halving, commutation of residual products, the clock correction and elimination of affine drift. |
| [Boost](LetterVI/Boost.lean) | 7.8, 8.1–8.2, 9.2 | 11 | Scalar two-tilt formulas, boost inversion, scaling of light directions, radius comparison and the signed-velocity bounds. |
| [Locality](LetterVI/Locality.lean) | 8.1, 8.3–8.4, 11.2 | 6 | Span inclusions, totality and obstruction by a proper subspace, saturation and the two implications for finite reach, conditional on the stated estimates. |
| [Rest](LetterVI/Rest.lean) | 8.7–8.11 | 9 | Displaced boost inequalities, propagation along a connected path from a local word chart, the actual hyperbolic subdivision limit, right-continuous radius passage and both timelike bounds on the tilted box for an arbitrary real normed transverse space. Constructing the flow chart and proving the common holomorphic strip require the paper. |
| [Warp](LetterVI/Warp.lean) | 10.2, 10.8–10.9 | 13 | Transport of equal columns, mixed pairings, antisymmetry, sine and charge phases, parity of words, vanishing double commutators in expectation, third-order expansion and centrality from the two kernel identities. |

## Declaration locations

Each listed name has prefix `LetterVI.Module.` with the indicated module name. Links open the declaration line in the local source.

**Stabilizer**  [`stabilizer_necessary`](LetterVI/Stabilizer.lean#L11), [`same_transport`](LetterVI/Stabilizer.lean#L16), [`transitive_sufficiency`](LetterVI/Stabilizer.lean#L26), [`no_selection`](LetterVI/Stabilizer.lean#L38), [`orbit_obstruction`](LetterVI/Stabilizer.lean#L44), [`partition_sufficiency`](LetterVI/Stabilizer.lean#L51)

**Corners**  [`phase_mul`](LetterVI/Corners.lean#L14), [`phase_one`](LetterVI/Corners.lean#L21), [`phase_inverse`](LetterVI/Corners.lean#L23), [`expansion`](LetterVI/Corners.lean#L26), [`character`](LetterVI/Corners.lean#L33), [`extraction`](LetterVI/Corners.lean#L43), [`belongs`](LetterVI/Corners.lean#L54)

**Vacuum**  [`phase_adjoint`](LetterVI/Vacuum.lean#L14), [`phase_unitary`](LetterVI/Vacuum.lean#L18), [`phase_commutes`](LetterVI/Vacuum.lean#L25), [`adjoint_kills`](LetterVI/Vacuum.lean#L30), [`separating_collapse`](LetterVI/Vacuum.lean#L35)

**UnitPhase**  [`third_root`](LetterVI/UnitPhase.lean#L12), [`no_invariant_choice`](LetterVI/UnitPhase.lean#L33)

**Gauge**  [`fixes`](LetterVI/Gauge.lean#L14), [`square`](LetterVI/Gauge.lean#L17), [`centered`](LetterVI/Gauge.lean#L20), [`change_of_frame`](LetterVI/Gauge.lean#L23), [`time_invariant`](LetterVI/Gauge.lean#L27), [`gram`](LetterVI/Gauge.lean#L31), [`moving_component`](LetterVI/Gauge.lean#L34), [`determined_on_columns`](LetterVI/Gauge.lean#L39), [`response_unchanged`](LetterVI/Gauge.lean#L48)

**Predictor**  [`score_nonneg`](LetterVI/Predictor.lean#L12), [`score_le`](LetterVI/Predictor.lean#L14), [`score_lipschitz`](LetterVI/Predictor.lean#L17), [`squared_error`](LetterVI/Predictor.lean#L22), [`score_mono`](LetterVI/Predictor.lean#L29), [`comparison`](LetterVI/Predictor.lean#L36), [`equal_score_iff`](LetterVI/Predictor.lean#L45)

**Perturbation**  [`pair_error`](LetterVI/Perturbation.lean#L11), [`triple_error`](LetterVI/Perturbation.lean#L20), [`conjugation_error`](LetterVI/Perturbation.lean#L26), [`product_bound`](LetterVI/Perturbation.lean#L35), [`word_error`](LetterVI/Perturbation.lean#L44), [`ground_ratio`](LetterVI/Perturbation.lean#L58), [`phase_choice`](LetterVI/Perturbation.lean#L63)

**Commutators**  [`lower_witness`](LetterVI/Commutators.lean#L10), [`limit_witness`](LetterVI/Commutators.lean#L18), [`two_products`](LetterVI/Commutators.lean#L25), [`strict_persists`](LetterVI/Commutators.lean#L34), [`invariant_radius`](LetterVI/Commutators.lean#L42)

**Marks**  [`unseen_corner`](LetterVI/Marks.lean#L19), [`mark_must_reach`](LetterVI/Marks.lean#L32), [`trivial_residual`](LetterVI/Marks.lean#L44), [`pure_column`](LetterVI/Marks.lean#L54), [`apply_moving`](LetterVI/Marks.lean#L62), [`conjugates`](LetterVI/Marks.lean#L78), [`witness_at_limit`](LetterVI/Marks.lean#L86), [`unit_gap`](LetterVI/Marks.lean#L95), [`no_continuity`](LetterVI/Marks.lean#L100), [`error_floor`](LetterVI/Marks.lean#L110), [`cancel_prefix`](LetterVI/Marks.lean#L116), [`weighted_budget`](LetterVI/Marks.lean#L121), [`offset_transfer`](LetterVI/Marks.lean#L124)

**Transfer**  [`box_half`](LetterVI/Transfer.lean#L10), [`dyadic_width`](LetterVI/Transfer.lean#L14), [`iteration`](LetterVI/Transfer.lean#L19), [`convert_weight`](LetterVI/Transfer.lean#L27), [`box_budget`](LetterVI/Transfer.lean#L34), [`logarithm_budget`](LetterVI/Transfer.lean#L38), [`dyadic_lower`](LetterVI/Transfer.lean#L44)

**Response**  [`column_blindness`](LetterVI/Response.lean#L15), [`pairing_blindness`](LetterVI/Response.lean#L19), [`commutator_visible`](LetterVI/Response.lean#L24), [`destroys_commutation`](LetterVI/Response.lean#L32), [`linear_formula`](LetterVI/Response.lean#L41), [`second_formula`](LetterVI/Response.lean#L51), [`selective_left`](LetterVI/Response.lean#L60), [`selective_right`](LetterVI/Response.lean#L65)

**Averages**  [`all_blocks`](LetterVI/Averages.lean#L15), [`difference`](LetterVI/Averages.lean#L19), [`diagonal_blind`](LetterVI/Averages.lean#L25), [`diagonal_of_difference`](LetterVI/Averages.lean#L37), [`average_bound`](LetterVI/Averages.lean#L50), [`damping_exact`](LetterVI/Averages.lean#L61)

**Chronology**  [`interchange`](LetterVI/Chronology.lean#L13), [`jacobi`](LetterVI/Chronology.lean#L16), [`earliest`](LetterVI/Chronology.lean#L22), [`other_order`](LetterVI/Chronology.lean#L27), [`sector_inverse`](LetterVI/Chronology.lean#L33), [`sign_chambers`](LetterVI/Chronology.lean#L41)

**Frequencies**  [`lower_output`](LetterVI/Frequencies.lean#L11), [`upper_coefficient`](LetterVI/Frequencies.lean#L18), [`diagonal_coefficient`](LetterVI/Frequencies.lean#L26), [`two_waits`](LetterVI/Frequencies.lean#L32), [`unique_matrix`](LetterVI/Frequencies.lean#L37), [`one_step_error`](LetterVI/Frequencies.lean#L44), [`two_step_error`](LetterVI/Frequencies.lean#L57)

**Packing**  [`isolate`](LetterVI/Packing.lean#L12), [`recover`](LetterVI/Packing.lean#L17), [`exact_read`](LetterVI/Packing.lean#L23), [`sector_mask`](LetterVI/Packing.lean#L30), [`read_error`](LetterVI/Packing.lean#L37)

**Binary**  [`adjoint`](LetterVI/Binary.lean#L20), [`square`](LetterVI/Binary.lean#L25), [`compression`](LetterVI/Binary.lean#L49), [`recover_identification`](LetterVI/Binary.lean#L51), [`transport_entry`](LetterVI/Binary.lean#L56), [`graph_link`](LetterVI/Binary.lean#L64), [`read_parts`](LetterVI/Binary.lean#L71), [`budget`](LetterVI/Binary.lean#L77), [`adjacent`](LetterVI/Binary.lean#L84), [`late_address`](LetterVI/Binary.lean#L89)

**Axial**  [`swap_delta`](LetterVI/Axial.lean#L19), [`square`](LetterVI/Axial.lean#L21), [`left`](LetterVI/Axial.lean#L26), [`right`](LetterVI/Axial.lean#L31), [`central`](LetterVI/Axial.lean#L36), [`short_word`](LetterVI/Axial.lean#L42), [`self_adjoint`](LetterVI/Axial.lean#L54), [`idempotent`](LetterVI/Axial.lean#L59), [`polar_read`](LetterVI/Axial.lean#L72), [`zero_sum`](LetterVI/Axial.lean#L81), [`sample_both`](LetterVI/Axial.lean#L87), [`mod_three`](LetterVI/Axial.lean#L101)

**Seed**  [`square`](LetterVI/Seed.lean#L9), [`cubic`](LetterVI/Seed.lean#L15), [`binary_read`](LetterVI/Seed.lean#L21), [`undo_corner`](LetterVI/Seed.lean#L24), [`ternary_read`](LetterVI/Seed.lean#L29), [`ternary_membership`](LetterVI/Seed.lean#L35), [`full_corner`](LetterVI/Seed.lean#L42), [`corner_read`](LetterVI/Seed.lean#L47), [`coefficient`](LetterVI/Seed.lean#L51), [`all_slots`](LetterVI/Seed.lean#L55)

**Window**  [`graph_projection`](LetterVI/Window.lean#L19), [`compression`](LetterVI/Window.lean#L34), [`moment_corners`](LetterVI/Window.lean#L40), [`decode`](LetterVI/Window.lean#L48), [`two_shifts`](LetterVI/Window.lean#L52), [`vacuum_bound`](LetterVI/Window.lean#L61), [`exact_weight`](LetterVI/Window.lean#L81), [`vacuum_strong`](LetterVI/Window.lean#L91), [`strong_square`](LetterVI/Window.lean#L115), [`read_limit`](LetterVI/Window.lean#L131), [`two_states`](LetterVI/Window.lean#L148), [`reflection_error`](LetterVI/Window.lean#L158), [`word_modulus`](LetterVI/Window.lean#L164), [`cost`](LetterVI/Window.lean#L186)

**Gram**  [`pair_inner`](LetterVI/Gram.lean#L17), [`pair_norm`](LetterVI/Gram.lean#L35), [`onto`](LetterVI/Gram.lean#L47), [`unitary_of_gram`](LetterVI/Gram.lean#L58), [`dense_matrix`](LetterVI/Gram.lean#L81), [`intertwine`](LetterVI/Gram.lean#L96)

**Depth**  [`append`](LetterVI/Depth.lean#L23), [`reverse`](LetterVI/Depth.lean#L29), [`split`](LetterVI/Depth.lean#L36), [`even_blind`](LetterVI/Depth.lean#L40), [`odd_recovers`](LetterVI/Depth.lean#L54), [`transport_words`](LetterVI/Depth.lean#L78), [`transport_moments`](LetterVI/Depth.lean#L86), [`shift_agreement`](LetterVI/Depth.lean#L92)

**Hierarchy**  [`adjacent`](LetterVI/Hierarchy.lean#L20), [`rule`](LetterVI/Hierarchy.lean#L25), [`bracket_step`](LetterVI/Hierarchy.lean#L32), [`from_response`](LetterVI/Hierarchy.lean#L54), [`short_mem`](LetterVI/Hierarchy.lean#L98), [`next_layer`](LetterVI/Hierarchy.lean#L103), [`halt_iff`](LetterVI/Hierarchy.lean#L114), [`leakage`](LetterVI/Hierarchy.lean#L128), [`compression_detects`](LetterVI/Hierarchy.lean#L135), [`norm_pair`](LetterVI/Hierarchy.lean#L151), [`compressed_word_error`](LetterVI/Hierarchy.lean#L155)

**Reference**  [`inputs_sa`](LetterVI/Reference.lean#L18), [`zero_prefix`](LetterVI/Reference.lean#L24), [`blind_prefix`](LetterVI/Reference.lean#L38), [`blind_moments`](LetterVI/Reference.lean#L56), [`probe_apply`](LetterVI/Reference.lean#L66), [`probe_sa`](LetterVI/Reference.lean#L70), [`probe_column`](LetterVI/Reference.lean#L76), [`r_signal`](LetterVI/Reference.lean#L80), [`s_signal`](LetterVI/Reference.lean#L85), [`early_phase`](LetterVI/Reference.lean#L99), [`norm_budget`](LetterVI/Reference.lean#L104), [`cutoff_budget`](LetterVI/Reference.lean#L110), [`high_corner`](LetterVI/Reference.lean#L124)

**LongWait**  [`skew_pair`](LetterVI/LongWait.lean#L18), [`symmetric_pair`](LetterVI/LongWait.lean#L24), [`exterior`](LetterVI/LongWait.lean#L30), [`expand`](LetterVI/LongWait.lean#L45), [`quadratic`](LetterVI/LongWait.lean#L54), [`column`](LetterVI/LongWait.lean#L62), [`annihilate`](LetterVI/LongWait.lean#L70), [`qrow`](LetterVI/LongWait.lean#L74), [`vrow`](LetterVI/LongWait.lean#L85), [`pulse_difference`](LetterVI/LongWait.lean#L100), [`kick_budget`](LetterVI/LongWait.lean#L107), [`swap_error`](LetterVI/LongWait.lean#L112), [`time_constant`](LetterVI/LongWait.lean#L118), [`one_kick_blind`](LetterVI/LongWait.lean#L127), [`one_kick_nonzero`](LetterVI/LongWait.lean#L131), [`collision`](LetterVI/LongWait.lean#L140), [`free_scale`](LetterVI/LongWait.lean#L145), [`prefix_budget`](LetterVI/LongWait.lean#L155), [`finite_error`](LetterVI/LongWait.lean#L161)

**Spectral**  [`contraction`](LetterVI/Spectral.lean#L13), [`mixed`](LetterVI/Spectral.lean#L21), [`short_column`](LetterVI/Spectral.lean#L27), [`small_comparison`](LetterVI/Spectral.lean#L55), [`thin_moments`](LetterVI/Spectral.lean#L68), [`projection_test`](LetterVI/Spectral.lean#L90), [`double_bracket`](LetterVI/Spectral.lean#L94), [`finite_pulse`](LetterVI/Spectral.lean#L102)

**ClockTest**  [`periodic_offset`](LetterVI/ClockTest.lean#L16), [`antipode`](LetterVI/ClockTest.lean#L21), [`irrational_cost`](LetterVI/ClockTest.lean#L29), [`ratio_choice`](LetterVI/ClockTest.lean#L44), [`two_readings`](LetterVI/ClockTest.lean#L54), [`bounded_charge`](LetterVI/ClockTest.lean#L71), [`ground_sign`](LetterVI/ClockTest.lean#L82), [`drift_cost`](LetterVI/ClockTest.lean#L85), [`shift_bounds`](LetterVI/ClockTest.lean#L92), [`log_equation`](LetterVI/ClockTest.lean#L101), [`embedded_line`](LetterVI/ClockTest.lean#L115), [`ceiling_error`](LetterVI/ClockTest.lean#L122), [`unavoidable_error`](LetterVI/ClockTest.lean#L128)

**Blind**  [`time_transport`](LetterVI/Blind.lean#L15), [`word_column`](LetterVI/Blind.lean#L21), [`transported_vacuum`](LetterVI/Blind.lean#L29), [`same_moments`](LetterVI/Blind.lean#L34), [`missed_vectors`](LetterVI/Blind.lean#L44)

**PathGap**  [`pair`](LetterVI/PathGap.lean#L19), [`recurrence`](LetterVI/PathGap.lean#L24), [`partial_bound`](LetterVI/PathGap.lean#L29), [`positive_profile`](LetterVI/PathGap.lean#L51), [`step`](LetterVI/PathGap.lean#L59), [`end_ratio`](LetterVI/PathGap.lean#L67), [`path_gap`](LetterVI/PathGap.lean#L76), [`residual_bound`](LetterVI/PathGap.lean#L98), [`gauge_gap`](LetterVI/PathGap.lean#L108)

**Radial**  [`ratio`](LetterVI/Radial.lean#L12), [`identify`](LetterVI/Radial.lean#L17), [`increasing`](LetterVI/Radial.lean#L25), [`recover_distance`](LetterVI/Radial.lean#L31), [`derivative`](LetterVI/Radial.lean#L34), [`deficit`](LetterVI/Radial.lean#L40), [`matching`](LetterVI/Radial.lean#L45), [`perpendicular`](LetterVI/Radial.lean#L58), [`eliminate`](LetterVI/Radial.lean#L61), [`sample_bounds`](LetterVI/Radial.lean#L68)

**Axes**  [`ratio_formula`](LetterVI/Axes.lean#L16), [`flat_iff`](LetterVI/Axes.lean#L21), [`separates`](LetterVI/Axes.lean#L26), [`separation_increases`](LetterVI/Axes.lean#L29), [`opposite_wait`](LetterVI/Axes.lean#L34), [`central_example`](LetterVI/Axes.lean#L44), [`split_example`](LetterVI/Axes.lean#L48), [`spread_test`](LetterVI/Axes.lean#L54), [`dimension_identity`](LetterVI/Axes.lean#L58)

**Widths**  [`ball_order`](LetterVI/Widths.lean#L12), [`midpoint`](LetterVI/Widths.lean#L20), [`offset`](LetterVI/Widths.lean#L23), [`width_difference`](LetterVI/Widths.lean#L25), [`comparison_bounds`](LetterVI/Widths.lean#L28), [`half_range`](LetterVI/Widths.lean#L37), [`outer_approximation`](LetterVI/Widths.lean#L39), [`width_errors`](LetterVI/Widths.lean#L45), [`spread_errors`](LetterVI/Widths.lean#L50), [`square_distance_error`](LetterVI/Widths.lean#L56), [`gram_error`](LetterVI/Widths.lean#L66)

**Masks**  [`mask_iff`](LetterVI/Masks.lean#L16), [`mixed_coefficient`](LetterVI/Masks.lean#L34), [`at_most_one_exception`](LetterVI/Masks.lean#L41), [`finite_threshold`](LetterVI/Masks.lean#L46), [`analytic_discard`](LetterVI/Masks.lean#L56)

**Geometry**  [`sum_difference_orthogonal`](LetterVI/Geometry.lean#L12), [`split_normal`](LetterVI/Geometry.lean#L18), [`half_lengths`](LetterVI/Geometry.lean#L23), [`valid_speed`](LetterVI/Geometry.lean#L28), [`unit_transverse`](LetterVI/Geometry.lean#L33), [`reconstructed_gram`](LetterVI/Geometry.lean#L41)

**Central**  [`central_square`](LetterVI/Central.lean#L10), [`divisible_two`](LetterVI/Central.lean#L16), [`central_powers`](LetterVI/Central.lean#L22), [`residual_group`](LetterVI/Central.lean#L35), [`time_correction`](LetterVI/Central.lean#L43), [`no_affine_drift`](LetterVI/Central.lean#L48)

**Boost**  [`invert_time`](LetterVI/Boost.lean#L11), [`invert_space`](LetterVI/Boost.lean#L16), [`recover_internal`](LetterVI/Boost.lean#L21), [`time_back`](LetterVI/Boost.lean#L25), [`space_back`](LetterVI/Boost.lean#L29), [`null_scaling`](LetterVI/Boost.lean#L33), [`factor_two`](LetterVI/Boost.lean#L38), [`radius_comparison`](LetterVI/Boost.lean#L46), [`transverse`](LetterVI/Boost.lean#L51), [`speed`](LetterVI/Boost.lean#L58), [`signed_witness`](LetterVI/Boost.lean#L64)

**Locality**  [`column_inclusion`](LetterVI/Locality.lean#L11), [`detected_total`](LetterVI/Locality.lean#L17), [`exhausted`](LetterVI/Locality.lean#L23), [`hidden_subspace`](LetterVI/Locality.lean#L30), [`saturate`](LetterVI/Locality.lean#L38), [`finite_reach`](LetterVI/Locality.lean#L51)

**Rest**  [`tilt_size`](LetterVI/Rest.lean#L15), [`inward_margin`](LetterVI/Rest.lean#L23), [`orbit_closure`](LetterVI/Rest.lean#L35), [`whole_path`](LetterVI/Rest.lean#L49), [`cosh_envelope`](LetterVI/Rest.lean#L64), [`subdivision`](LetterVI/Rest.lean#L73), [`closed_radius`](LetterVI/Rest.lean#L89), [`future_tip`](LetterVI/Rest.lean#L107), [`past_tip`](LetterVI/Rest.lean#L124)

**Warp**  [`transported_columns`](LetterVI/Warp.lean#L13), [`mixed_pairing`](LetterVI/Warp.lean#L17), [`antisymmetric`](LetterVI/Warp.lean#L23), [`noncommuting`](LetterVI/Warp.lean#L28), [`translates`](LetterVI/Warp.lean#L33), [`sine_factor`](LetterVI/Warp.lean#L38), [`cube_phase`](LetterVI/Warp.lean#L46), [`odd_word_sign`](LetterVI/Warp.lean#L58), [`odd_word_zero`](LetterVI/Warp.lean#L69), [`odd_double`](LetterVI/Warp.lean#L77), [`no_second`](LetterVI/Warp.lean#L82), [`third_words`](LetterVI/Warp.lean#L89), [`kernel_central`](LetterVI/Warp.lean#L95)
