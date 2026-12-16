# Proof map for the integrated edition

Each row identifies one checked theorem and the line where its statement starts. The part before the slash is a paper locator. The suffix is a local step number used only in this table. The code gives the full quantifiers. A row certifies the indicated step only.

The shared reference is [final-I-V](../final-I-V/PROOF_INDEX.md). A V code such as V.E04 refers to the technical index of Part V, following the [original crosswalk](../goal5-informational-emergence/LEAN_BLUEPRINT.md). The 34 original statements retain the PartV namespace.

## Locator corrections

* [I.R6–7](../final-I-V/src/K-I.tex#L164) splits the chart calculation and the Laurent mode exclusion across the two headings.
* II.B4 is a local label for the Coxeter sign alternative in the [technical chapter](../final-I-V/src/Technical-II/paper.tex). Here 384 is the order of the signed permutation group in dimension four. No enumeration of marked extensions is asserted.
* III.T4.2 refers to [Technical III-A, Corollary 4.2](../final-I-V/src/Technical-III-A/paper.tex#L363), the trace rank test requested under III.0b. [K-III.0b](../final-I-V/src/K-III.tex#L21) treats irreducibility. Its recursive span criterion is included separately. The positive minimum on compact spheres and exponentiation to flows remain outside that lemma.
* The non-strict propagation estimate is proved under II.2b. Constructing the interface in Bridge consumes no external analytic assumption beyond the hypotheses of that estimate.

## Common results U

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `U.2/01` | [`LeanIV.compactTests`](LeanIV/Common.lean#L20) | Closed finite tests on one compact set have a simultaneous solution. |
| `U.2/02` | [`LeanIV.compactTolerance`](LeanIV/Common.lean#L30) | Positive tolerances can be combined by taking the smallest tolerance in each finite list. |
| `U.3/01` | [`LeanIV.rootShift`](LeanIV/Common.lean#L52) | One-sided spectral shift for square roots of positive C*-algebra elements. |
| `U.3/02` | [`LeanIV.gramRoot`](LeanIV/Common.lean#L77) | Operator norm square-root bound without a commutativity assumption. |
| `U.3/03` | [`LeanIV.gramVector`](LeanIV/Common.lean#L89) | Applying the two roots to the same coefficient vector costs at most √δ times its norm. |
| `U.4/01` | [`LeanIV.optimalBinary`](LeanIV/Common.lean#L96) | Optimize the affine success probability from symmetric signed scores and the dual supremum d. |
| `U.4b/01` | [`LeanIV.composition`](LeanIV/Common.lean#L117) | Eliminate the intermediate approximation radius by an epsilon argument. |
| `U.4b/02` | [`LeanIV.composeSubspace`](LeanIV/Common.lean#L130) | Derive composition for actual distances to a real submodule under contractive linear composition. |
| `U.4b/03` | [`LeanIV.propagate`](LeanIV/Common.lean#L169) | Iterate the multiplicative inequality for m steps with mt ≤ T and t positive. |
| `U.5b/01` | [`LeanIV.contactReverse`](LeanIV/Common.lean#L193) | Reversal preserves the real contact tensor supported on 1122 and 2211. |
| `U.5b/02` | [`LeanIV.contactGap`](LeanIV/Common.lean#L197) | The 1122 minus 1212 difference for a common free value is λ times the common integral. |

## Part I

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `I.R3/01` | [`LeanIV.Part1.subtractions`](LeanIV/Part1.lean#L19) | Geometric subtraction identity for every natural subtraction count and positive x. |
| `I.R3/02` | [`LeanIV.Part1.oddPartZero`](LeanIV/Part1.lean#L31) | An odd real polynomial bounded on a positive tail vanishes. The distributional reduction is input. |
| `I.R6/01` | [`LeanIV.Part1.complexDenominator`](LeanIV/Part1.lean#L46) | Squared remainder identity gives the complex denominator lower bound in product form. |
| `I.R6/02` | [`LeanIV.Part1.stieltjesFactor`](LeanIV/Part1.lean#L57) | Bound an inverse Stieltjes denominator with the angular loss for nonzero real part. |
| `I.R6/03` | [`LeanIV.Part1.angleRatio`](LeanIV/Part1.lean#L74) | Exact chart ratio including the nonzero real part when sin(2θ) is nonzero. |
| `I.R7/01` | [`LeanIV.Part1.angularMode`](LeanIV/Part1.lean#L108) | Eliminate the four nonzero frequencies under the I.R6 rotation and degree constraints. |
| `I.3/01` | [`LeanIV.Part1.carlemanFast`](LeanIV/Part1.lean#L120) | Geometric lower growth of positive moment norms gives a summable reciprocal series. |
| `I.3/02` | [`LeanIV.Part1.carlemanLinear`](LeanIV/Part1.lean#L133) | Linear upper growth gives divergence by comparison with the harmonic series. |
| `I.3/03` | [`LeanIV.Part1.interpolationTail`](LeanIV/Part1.lean#L150) | Gaussian weighted interpolation error majorant is summable. |
| `I.3/04` | [`LeanIV.Part1.nearestAtom`](LeanIV/Part1.lean#L165) | Complete the square for an atom within one half of j/4. Apply on the tail j ≥ 2. |

## Part II

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `II.1/01` | [`LeanIV.Part2.exchanges`](LeanIV/Part2.lean#L28) | The three six-letter rearrangements follow from adjacent pair swaps, including mixed blocks. |
| `II.1/02` | [`LeanIV.Part2.gramFacts`](LeanIV/Part2.lean#L41) | Extract two real diagonal signs and the complex determinant inequality from matrix PSD. |
| `II.1/03` | [`LeanIV.Part2.sixForcesEquality`](LeanIV/Part2.lean#L52) | S6 diagonal and interference bounds force q = q′ = w and zero defect. |
| `II.1/04` | [`LeanIV.Part2.defectNonneg`](LeanIV/Part2.lean#L62) | PSD alone gives nonnegativity of the four-letter defect. |
| `II.2/01` | [`LeanIV.Part2.reversedPair`](LeanIV/Part2.lean#L67) | Reversing the tested pair evaluates the other diagonal by definition. |
| `II.2/02` | [`LeanIV.Part2.weightedDefect`](LeanIV/Part2.lean#L70) | Finite weighted identity and sign under a weight-preserving permutation. |
| `II.2/03` | [`LeanIV.Part2.twoOrders`](LeanIV/Part2.lean#L87) | Real interference inequalities in both orders imply equality of the original Gram entries. |
| `II.2/04` | [`LeanIV.Part2.seriesDefect`](LeanIV/Part2.lean#L97) | Summable weighted identity, sign and zero-test equivalence for strictly positive weights. |
| `II.B4/01` | [`LeanIV.Part2.reflectionSquare`](LeanIV/Part2.lean#L133) | The common negative lift preserves involutivity. |
| `II.B4/02` | [`LeanIV.Part2.orthogonalPower`](LeanIV/Part2.lean#L135) | The exchange sign for parity k and involutions yields the squared product sign. |
| `II.B4/03` | [`LeanIV.Part2.cliffordPair`](LeanIV/Part2.lean#L143) | The orthogonal Clifford anticommutator gives the odd-lift case with both minus signs. |
| `II.2c/01` | [`LeanIV.Part2.greenPairing`](LeanIV/Part2.lean#L159) | Evaluate the two explicit Green pairing expressions and their difference. |
| `II.2c/02` | [`LeanIV.Part2.greenInitial`](LeanIV/Part2.lean#L167) | Exact value −17/5184 and nonvanishing at the origin. |
| `II.2c/03` | [`LeanIV.Part2.kernelJetStep`](LeanIV/Part2.lean#L169) | Differentiate the rational kernel jet for every order on its positive branch. |
| `II.2c/04` | [`LeanIV.Part2.greenDerivatives`](LeanIV/Part2.lean#L183) | Identify the actual iterated derivative of the Green defect on the half-line. |
| `II.2c/05` | [`LeanIV.Part2.greenBound`](LeanIV/Part2.lean#L201) | Bound every derivative by (1/81 + 1/64)(j+1)!/3^j. |
| `II.2c/06` | [`LeanIV.Part2.ratio`](LeanIV/Part2.lean#L221) | Compute the successive majorant ratio (j+2)/3. |
| `II.2b/01` | [`LeanIV.Part2.jetDominates`](LeanIV/Part2.lean#L240) | Each normalized derivative entry lies below the finite jet norm. |
| `II.2b/02` | [`LeanIV.Part2.bangFinite`](LeanIV/Part2.lean#L257) | Finite normalized jet and exponential floor propagate by Grönwall on the segment. |
| `II.2b/03` | [`LeanIV.Part2.bangSupremum`](LeanIV/Part2.lean#L321) | Weak Bang bound for the infinite supremum using the tower and majorants. |
| `II.3/01` | [`LeanIV.Part2.replaceContraction`](LeanIV/Part2.lean#L353) | Telescoping two contractive conjugations bounds the cost by twice the frame error. |
| `II.3/02` | [`LeanIV.Part2.stinespringError`](LeanIV/Part2.lean#L367) | Combine the two approximation errors, the corner bound and the frame identity. |
| `II.3/03` | [`LeanIV.Part2.cornerEstimate`](LeanIV/Part2.lean#L395) | Derive the squared corner bound in a padded C*-ring from the compression identities. |

## Part III

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `III.T4.2/01` | [`LeanIV.Part3.traceBoost`](LeanIV/Part3.lean#L28) | Half the trace of two normalized boost generators is their spatial dot product. |
| `III.T4.2/02` | [`LeanIV.Part3.dimension`](LeanIV/Part3.lean#L35) | For spanning columns the number of time and space coordinates is one plus the trace Gram rank. |
| `III.T4.2/03` | [`LeanIV.Part3.lorentzSigns`](LeanIV/Part3.lean#L43) | The coordinate form is positive on nonzero time vectors and negative on nonzero spatial vectors. |
| `III.0b/01` | [`LeanIV.Part3.wordCriterion`](LeanIV/Part3.lean#L60) | Irreducibility iff every nonzero orbit spans through degree d−1 by recursive word spaces. |
| `III.1/01` | [`LeanIV.Part3.pinskerSmall`](LeanIV/Part3.lean#L104) | The Pinsker lower bound and vanishing normalized loss imply d/t tends to zero on the same filter. |
| `III.3c/01` | [`LeanIV.Part3.compression`](LeanIV/Part3.lean#L118) | Compress arbitrary complex PSD matrices to two columns and use the determinant. |
| `III.3c/02` | [`LeanIV.Part3.blockPair`](LeanIV/Part3.lean#L139) | Expand the sesquilinear form of the doubled block on two arbitrary pairs. |
| `III.3c/03` | [`LeanIV.Part3.blockCriterion`](LeanIV/Part3.lean#L151) | Exact PSD iff the cross bound holds for all pairs, including singular G and B = 0. |
| `III.3c/04` | [`LeanIV.Part3.nullColumn`](LeanIV/Part3.lean#L185) | A null right column annihilates every cross pairing. |
| `III.4c/01` | [`LeanIV.Part3.projectionDistance`](LeanIV/Part3.lean#L191) | Isometry J = CΓ fixing p gives half the displacement as a lower distance bound. |

## Part IV

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `IV.0b/01` | [`LeanIV.Part4.starEdges`](LeanIV/Part4.lean#L21) | Root signs eliminate all edges of the spanning star. |
| `IV.0b/02` | [`LeanIV.Part4.missNonneg`](LeanIV/Part4.lean#L24) | Nonnegative indicator for a mismatched sign. |
| `IV.0b/03` | [`LeanIV.Part4.triangleCharge`](LeanIV/Part4.lean#L32) | Charge an odd triangle to its erroneous edges, removing repeated indices. |
| `IV.0b/04` | [`LeanIV.Part4.rotateSum`](LeanIV/Part4.lean#L65) | Cyclic reindexing of three finite sums. |
| `IV.0b/05` | [`LeanIV.Part4.chargeSum`](LeanIV/Part4.lean#L75) | Each directed edge contributes its error exactly n−2 times. |
| `IV.0b/06` | [`LeanIV.Part4.countBounds`](LeanIV/Part4.lean#L87) | Average star costs and sum triangle charges for an optimal gauge. |
| `IV.0b/07` | [`LeanIV.Part4.cycleRatios`](LeanIV/Part4.lean#L104) | Normalize directed counts to q/3 ≤ p ≤ (n−2)q/n for n greater than two. |
| `IV.1/01` | [`LeanIV.Part4.atThreshold`](LeanIV/Part4.lean#L123) | The clipped sine is differentiable with derivative zero at the threshold. |
| `IV.1/02` | [`LeanIV.Part4.derivativeBound`](LeanIV/Part4.lean#L135) | Vary one singular value with other angles fixed. The derivative belongs to [0,2] including saturation. |
| `IV.3c/01` | [`LeanIV.Part4.shortTime`](LeanIV/Part4.lean#L177) | Fixed positive frequency gives the right slope 2b for the actual clipped formula. |
| `IV.3c/02` | [`LeanIV.Part4.highFrequency`](LeanIV/Part4.lean#L203) | At fixed positive time the normalized defect tends to zero as the frequency tends to infinity. |
| `IV.3c/03` | [`LeanIV.Part4.iteratedLimits`](LeanIV/Part4.lean#L215) | Both orders of limits, their constant outer limits and strict separation for b positive. |

## Part V

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `V.E04/01` | [`PartV.polar`](LeanIV/Part5.lean#L42) | Polarize the commuting-map identity on a Lie module. |
| `V.E04/02` | [`PartV.fourTerm`](LeanIV/Part5.lean#L47) | Four-variable identity obtained from the Lie module relations. |
| `V.E04/03` | [`PartV.bracketSwap`](LeanIV/Part5.lean#L62) | Exchange of paired brackets in the equivariance argument. |
| `V.E05/01` | [`PartV.energyEquivariant`](LeanIV/Part5.lean#L73) | Equivariance under the stated faithfulness and Lie module conditions. |
| `V.S08/01` | [`PartV.pointSpectrumObstruction`](LeanIV/Part5.lean#L113) | A total family of dilation eigenvectors forces a scaled continuous translation to be trivial. |
| `V.O18/01` | [`PartV.jordanGaps`](LeanIV/Part5.lean#L143) | Strict scalar inequalities separating the proposed Jordan alternatives. |
| `V.G03/01` | [`PartV.balanceRank`](LeanIV/Part5.lean#L149) | Two rank-one summands equal to a nonzero scalar identity force dimension two when n ≥ 2. |
| `V.G06/01` | [`PartV.lorentzBoost`](LeanIV/Part5.lean#L165) | Quadratic invariance of the boost in null coordinates. |
| `V.D05/01` | [`PartV.shellInvariant`](LeanIV/Part5.lean#L172) | Mass-shell scalar identity in a positive light-cone coordinate. |
| `V.H03/01` | [`PartV.remoteFuture`](LeanIV/Part5.lean#L195) | Characterize the remote future given the analytic and frequency uniqueness inputs (satisfiable on the subspace orthogonal to fixed vectors). |
| `V.R03/01` | [`PartV.windowSign`](LeanIV/Part5.lean#L244) | Sign of the scalar time-window expression. |
| `V.H05/01` | [`PartV.uniformPrediction`](LeanIV/Part5.lean#L257) | Trivial intersection of decreasing closed subspaces iff uniform correlations with their unit balls vanish. |
| `V.G09/01` | [`PartV.equiangular`](LeanIV/Part5.lean#L306) | Real equiangular configuration at prescribed overlap. |
| `V.G09/02` | [`PartV.oppositionTriangle`](LeanIV/Part5.lean#L317) | Opposition along a triangle forces a fixed point. |
| `V.G10/01` | [`PartV.commonAngle`](LeanIV/Part5.lean#L333) | Common overlap phase calculation in two coordinates. |
| `V.G15/01` | [`PartV.pairExtension`](LeanIV/Part5.lean#L341) | Extend the pair relation under the stated additive decompositions. |
| `V.S13/01` | [`PartV.tailCommBound`](LeanIV/Part5.lean#L382) | Bound a tail commutator with a reference approximation on the vacuum. |
| `V.S13/02` | [`PartV.cornerBound`](LeanIV/Part5.lean#L398) | Lower bound for a surviving corner using the product norm. |
| `V.T10/01` | [`PartV.logRatio`](LeanIV/Part5.lean#L421) | Limit of the logarithmic ratio in the cutoff analysis. |
| `V.T10/02` | [`PartV.filterCrossover`](LeanIV/Part5.lean#L439) | Filter crossover limit under its scalar asymptotic inputs. |
| `V.I17/01` | [`PartV.realPhaseExtension`](LeanIV/Part5.lean#L471) | Extend the real phase operator from dense compatible columns. |
| `V.E25/01` | [`PartV.stationaryColumns`](LeanIV/Part5.lean#L512) | Stationarity forces equality of columns on the specified support. |
| `V.E26/01` | [`PartV.complementaryReadouts`](LeanIV/Part5.lean#L549) | Complementary readout conclusion under componentwise lower bounds. |
| `V.G26/01` | [`PartV.twoTimes`](LeanIV/Part5.lean#L584) | Two times and closedness extend a time predicate under the given operations. |
| `V.G26/02` | [`PartV.pulseDilation`](LeanIV/Part5.lean#L600) | Apply dilation and the time extension argument to pulse products. |
| `V.O30/01` | [`PartV.squareParity`](LeanIV/Part5.lean#L642) | Scalar parity identity for the partial bilinear forms. |
| `V.O32/01` | [`PartV.innerBall`](LeanIV/Part5.lean#L655) | Inner ball inclusion with the supplied fixed point property (applied on finite-dimensional subspaces). |
| `V.O35/01` | [`PartV.programOrthogonality`](LeanIV/Part5.lean#L674) | Orthogonality constraint for programs under the stated inner product identities. |
| `V.G32/01` | [`PartV.residualIdentity`](LeanIV/Part5.lean#L702) | A commuting vacuum-preserving operator fixes every translated word and is the identity by density. |
| `V.G34/01` | [`PartV.polarMultiplication`](LeanIV/Part5.lean#L731) | Multiplication law under the stated polar decomposition data. |
| `V.D21/01` | [`PartV.palindromeTime`](LeanIV/Part5.lean#L753) | Time-coordinate identity for the palindromic product. |
| `V.D21/02` | [`PartV.palindromePhase`](LeanIV/Part5.lean#L760) | Phase calculation for the boost product at positive parameters. |
| `V.D20/01` | [`PartV.midpointPowers`](LeanIV/Part5.lean#L775) | Ordered midpoint power inequality. |
| `V.D20/02` | [`PartV.strictHyperbolic`](LeanIV/Part5.lean#L788) | Strict inequality separating the hyperbolic factors. |
| `V.3b/01` | [`LeanIV.Part5.legStep`](LeanIV/Part5.lean#L836) | Legendre recurrence with initial pair (1,x), expressed over the reals. |
| `V.3b/02` | [`LeanIV.Part5.tableZ`](LeanIV/Part5.lean#L840) | Exact rational values at zero through degree fifteen. |
| `V.3b/03` | [`LeanIV.Part5.tableX`](LeanIV/Part5.lean#L875) | Exact rational values at one half through degree fifteen. |
| `V.3b/04` | [`LeanIV.Part5.envelopeStep`](LeanIV/Part5.lean#L914) | Monotonicity of the adjacent-pair quadratic envelope for fixed x. |
| `V.3b/05` | [`LeanIV.Part5.envelopeTail`](LeanIV/Part5.lean#L930) | The degree-fourteen pair controls the whole tail beginning at degree fifteen. |
| `V.3b/06` | [`LeanIV.Part5.tails`](LeanIV/Part5.lean#L939) | Tail bounds at both evaluation points by the same recurrence. |
| `V.3b/07` | [`LeanIV.Part5.oddZero`](LeanIV/Part5.lean#L948) | Odd degrees vanish at zero by induction. |
| `V.3b/08` | [`LeanIV.Part5.oddGap`](LeanIV/Part5.lean#L955) | All odd degrees from three have gap at least 567/1024. |
| `V.G23/01` | [`LeanIV.Part5.fullGap`](LeanIV/Part5.lean#L965) | All degrees from two have gap at least 21/512. |
| `V.3b/09` | [`LeanIV.Part5.sharpFactors`](LeanIV/Part5.lean#L973) | The degree-seven value and the attained gaps and reciprocal factors at seven and six. |
| `V.3b/10` | [`LeanIV.Part5.optimalOdd`](LeanIV/Part5.lean#L978) | The least coefficient multiplier for all odd modes is 256/567. |
| `V.G24/01` | [`LeanIV.Part5.optimalFull`](LeanIV/Part5.lean#L988) | The least coefficient multiplier for the unrestricted modes is 128/21. |
| `V.3d/01` | [`LeanIV.Part5.circleAverage`](LeanIV/Part5.lean#L1001) | Average a four-term defect with equator cancellation and matching circle marginals. |
| `V.3d/02` | [`LeanIV.Part5.twoSteps`](LeanIV/Part5.lean#L1013) | Iterate a linear averaging contraction, obtaining the constants three and four. |
| `V.3d/03` | [`LeanIV.Part5.sphericalSplit`](LeanIV/Part5.lean#L1024) | Decompose the two-step latitude into its axial and transverse parts. |
| `V.3d/04` | [`LeanIV.Part5.uniformDirection`](LeanIV/Part5.lean#L1029) | Combine the endpoint, central and mean-square estimates to get M ≤ 8D. |
| `V.3e/01` | [`LeanIV.Part5.coordSum`](LeanIV/Part5.lean#L1044) | The absolute coordinate sum of a spatial unit vector is at most √3. |
| `V.3e/02` | [`LeanIV.Part5.bandResidual`](LeanIV/Part5.lean#L1050) | Combine four scalar approximation errors at a fixed direction. |
| `V.3e/03` | [`LeanIV.Part5.energyBand`](LeanIV/Part5.lean#L1060) | Pass to the band norm via the supplied supremum formula, giving 8(1+√3)D. |
| `V.3e/04` | [`LeanIV.Part5.pulseRemainder`](LeanIV/Part5.lean#L1070) | Recover the pulse bound from the integrated remainder for positive duration magnitude and E|t| < 1. |

## Cross-module proofs

| Locator and step | Lean statement | Scope of the proof |
|---|---|---|
| `II.2b/04` | [`LeanIV.verifiedNSV`](LeanIV/Bridge.lean#L13) | Construct the complete weak NSV interface using the checked supremum bound. |
| `II.2c/07` | [`LeanIV.greenDiverges`](LeanIV/Bridge.lean#L16) | Combine the exact Green majorant ratio with the reciprocal-series comparison of I.3. |
| `U.4/02` | [`LeanIV.flippedGuess`](LeanIV/Bridge.lean#L27) | Compute the equal-prior success probability after an independent flip. |
| `U.4/03` | [`LeanIV.binaryFromDistance`](LeanIV/Bridge.lean#L34) | Recover the global score supremum from the local predual evaluations, Jordan masses and converse state-pair bounds. |

## Interface register

See [the typed structures](LeanIV/Tier3Interfaces.lean). Each locator below identifies an input contract. Only `NSV` has a witness (`LeanIV.verifiedNSV`); all other contracts are uninhabited (`Prop`-valued signatures not imported by `Common` or `Part1`–`Part5`).

| Contract | Structure | Supplied mathematical content |
|---|---|---|
| @TT | [TT](LeanIV/Tier3Interfaces.lean#L51) | Standard pair, normalized modular group, antiunitary involution and commutant |
| @BOR | [BOR](LeanIV/Tier3Interfaces.lean#L57) | Positive energy, fixed vector and inward translations imply the rescaling and reflection laws |
| @AZ | [AZ](LeanIV/Tier3Interfaces.lean#L73) | Half-sided inclusion reconstruction (Araki–Zsidó Theorem 2.1); the local type III₁ branch (S05–S06) is separated into [ProperFactorIII1](LeanIV/Tier3Interfaces.lean#L82) |
| @GL | [«GL»](LeanIV/Tier3Interfaces.lean#L112) | All-open modular covariance and normal locality on the restricted representation, spacelike cone cyclicity, grading and full turn |
| @LMR | [LMR](LeanIV/Tier3Interfaces.lean#L122) | Free irreducible infinite-spin wedge intersections and their localization properties |
| @deJeu | [DeJeu](LeanIV/Tier3Interfaces.lean#L163) | Joint moments, coordinate Carleman sums, determinacy and the L² approximation consequence |
| @NSV | [NSV](LeanIV/Tier3Interfaces.lean#L146) | Non-strict normalized derivative propagation, discharged by LeanIV.verifiedNSV |
| @DUAL | [StateDuality](LeanIV/Tier3Interfaces.lean#L129) | Supremum of signed normal-state scores after absolute value |
| @STINE | [Stinespring](LeanIV/Tier3Interfaces.lean#L137) | Representation and isometric dilation of the designated map |
| @PINSKER | [Pinsker](LeanIV/Tier3Interfaces.lean#L155) | Binary loss lower bound around the unbiased law |
