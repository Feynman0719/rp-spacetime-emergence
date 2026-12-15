# Response to the second review

**Reflection positivity, charged fields and the spin–statistics connection**  
Revision 2 · [Manuscript](paper.pdf) · [Source](paper.tex) · [Verification](verification.log)

Thank you for the six clarifications requested in the second review. We have retained the numbering of all results. The page references below refer to the revised manuscript.

## R1 · Gaussian Weyl example and reconstruction (pp. 3–4)

The table at the end of the example matches the hypotheses of [Schlingemann](https://arxiv.org/pdf/hep-th/9802035) to the construction. Support and commutativity give the net properties of Definition 2.1. The normalized invariant Gaussian state satisfies reflection positivity by the exponential Gram argument. The three-factor continuity in Definition 2.3 then gives the regularity needed for Theorem 3.4. For Theorem 3.7 we verify the additional time-zero condition in the closed half-space algebras. Remark 1.5 distinguishes the resulting local $C^*$-algebras from their subsequent bicommutants.

We now approximate $f_0=\delta_0\otimes h$ from inside one half-space by smooth $f_\varepsilon$. The covariance norm is equivalent to the $H^{-1}$ norm at positive mass. Dominated convergence gives $\|f_\varepsilon-f_0\|_C\to0$, while $\|W(f_\varepsilon)-W(f_0)\|_\infty=2$ for nonzero $h$. The characteristic function gives convergence of the Euclidean GNS vectors. Commutativity and uniform boundedness extend this to strong operator convergence. Reflection gives membership in the weak operator closures on both sides. We separately bound the reflected quotient norm by the ordinary $L^2$ norm. The sharp generator belongs to both closed half-space $C^*$-algebras by our choice of support indices, independently of the weak closure argument.

## R2 · Meaning of reflection fixed (pp. 3–4)

Remark 1.5 and the example now specify $\alpha_r(b)=b$. With $\Theta b=\alpha_r(b^*)$, this is equivalent to $\Theta b=b^*$. The time-zero Weyl unitary satisfies that identity without any self-adjointness requirement.

## R3 · Neutral algebra in Corollary 5.7 (pp. 22–23)

The paragraph preceding the corollary restricts $\mathfrak A=\mathfrak F_0$ to the Abelian symmetry used there. A non-Abelian gauge group can have a strictly smaller fixed-point net than the neutral net of a grading subgroup.

## R4 · Analyticity and permutations (p. 20)

The proof of Theorem 5.4 distinguishes analyticity in a fixed OS time-ordering domain from agreement under permutations between orderings. The open-set identity comes from the reflected estimate. Extending it uses the separate uniqueness assumption in the theorem.

## R5 · Bounded approximation (p. 14)

The proof of Theorem 4.2 now invokes the Kaplansky density theorem. Inner regularity gives strong density of the directed union of smaller local algebras. A norm-bounded approximating net also converges ultraweakly. A single external frame implements the ultraweakly continuous map on the whole larger algebra, so its image remains in that algebra.

## R6 · Homogeneous field family (p. 20)

The sufficient-condition proposition in §5.2 explicitly covers an entirely bosonic or entirely fermionic family. Its two exchanges carry the same sign. Mixed families are outside the statement.

## Reproducibility

The generator, verifier and all 32 numerical and symbolic result files are unchanged from Revision 1. Two fresh runs reproduced the stored files byte for byte. The [verification transcript](verification.log) ends with **All checks passed.** The convergence and density arguments above are analytic, independent of the finite tests.
