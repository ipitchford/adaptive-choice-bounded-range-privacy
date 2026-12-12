# Internal review record

This file records the substantive objections raised during internal review of this release and how each was handled. The review combined several independent readings (editorial, numerical methods, privacy theory, practice and cross-disciplinary, and an adversarial reading of the mathematics), a separate adversarial audit of the proofs and code, and an independent reimplementation of the numerical comparisons. It is not peer review. It does not assess the work's merit beyond the objections listed.

## Objections and responses

1. **The paper misreads the conjecture.** Dong, Durfee and Rogers measure the optimal composition bound as δ at fixed ε. In that metric Theorem 2.1 confirms their conjecture, with rate (log n)/√n. The earlier abstract implied the conjecture was false.
   *Response.* The abstract and Section 1 now state both readings. The δ gap vanishes; the ε gap at fixed δ grows like a log n.

2. **The log n law is invisible at the reported sizes.** At h = 0.1 the certified gap falls from n = 10 to n = 1000. The remainder O(b²) exceeds a log n there, and B = b√n ≤ 1.6.
   *Response.*
   - Section 5 now explains why the h = 0.1 data do not contradict the theorem.
   - Section 5.5 adds certified budgets at h = 1 for 25 ≤ n ≤ 800 (Table 3, Figure 1a). The extra ε rises steadily, from 0.057 to 0.090 at δ = 0.01.
   - The text states that the increments have not yet reached a log 2, so these data are consistent with the theorem but do not measure its coefficient.
   - The coefficient is checked separately in the small-range limit through the integer q_k computation.

3. **What does the log term mean for a budget?** Practitioners count calls.
   *Response.* New Corollary 2.3 proves that N_B − N_A = (a/μ) log N_B + O(1), with a/μ = 1/9 + O(h²). The calculator found that this rule, rounded to the nearest integer, matched the certified adaptive limit in all four settings tried. That agreement is labelled empirical.

4. **The "232 calls" comparison uses a weak baseline.** Convolving the sharp one-call profile loses even to zero-concentrated or Rényi accounting, which allow about 841–843 calls at (8, 10⁻⁶) and h = 0.1.
   *Response.*
   - Table 4 and Figure 1b now list pure, zero-concentrated and Rényi accountants. These values are labelled uncertified.
   - Section 4 explains the mechanism: the one-call representing loss has mean about h²/6 against μ ≈ h²/8, so the excess grows like n h²/24.
   - The 232 headline is removed.
   - The scaling of the gap with n is stated.

5. **Missing literature.**
   *Response.* Added, with DOIs where they exist:
   - McSherry–Talwar; Durfee–Rogers; Kairouz–Oh–Viswanath; Murtagh–Vadhan;
   - Dong–Roth–Su; Sommer–Meiser–Mohammadi; Meiser–Mohammadi;
   - Bun–Steinke; Canonne–Kamath–Steinke; Mironov;
   - Rogers–Roth–Ullman–Vadhan; Whitehouse et al.; Lebeda et al.; the LinkedIn analytics system;
   - the related Evidence Press release on shuffled Gaussian mechanisms.

   Fang et al. and Hayashi are now cited in their journal versions. The text states that the first-order Gaussian behaviour is known and that the second-order term is the contribution.

6. **The proof of the finite numbers lived in the code README.**
   *Response.* Appendix A now states the arithmetic trust base, including that contraction is disabled by a source pragma and a compiler flag and cannot be checked at run time. It also gives the error budget, the tail cut-offs, the inversion and the monotonicity argument for the integer decisions. Section 5 notes that the global bound of Proposition 5.1 is far too loose to certify the tables. The tables use local enclosures whose achieved widths are below 10⁻⁸.

7. **Terse steps in the proof.**
   - The jitter lemma's second sub-case is now written out: if the masses are unbalanced, then Δ ≥ N_j/2, so D_j ≥ npq/2, and the admissible |u| is bounded.
   - The activity inequality in left-tail case (ii) is displayed.
   - A plan of the proof opens Section 3.
   - The text states that all O(·) constants are existential, and that the O(1) term in the predetermined budget is about −0.45 at h = 0.1 and n = 1000.

8. **Readability.**
   *Response.* Added:
   - a plain-language opening;
   - a claims table and a notation table;
   - Figure 1;
   - an intuition paragraph for the log n term;
   - a plain-English summary;
   - a signposted reading guide.

9. **Scope.** Real pipelines mix bounded-range selections with Gaussian steps or vary the range.
   *Response.* Section 6 states that ranges, horizons or budgets chosen adaptively, and mixtures with Gaussian steps, are not covered. Extending the recursion to fixed Gaussian steps is named as a next step that has not been carried out.

10. **Hardening of the code.**
    *Response.*
    - `adaptive.cpp` now carries `#pragma STDC FP_CONTRACT OFF`.
    - `run.py` passes `CPPFLAGS`/`LDFLAGS` so that GMP can be found on macOS.
    - A known domain limit is documented: at h = 1 and n = 1600 the enclosure becomes valid but vacuous.

11. **Separate adversarial audit of the proofs and code** (three parts: main theorem and inversion; block convolution; finite algorithm and arithmetic). No mathematical error was found. All constants, the jitter lemma, the comparison argument, the block estimates, q_1 = 4/3 and q_2 = 29/24 were reconstructed. Clarifications made in response:
    - the root that converges at rate O(1/B) is the root of the Gaussian comparison function;
    - the capped left-tail case forces b to be at least of order n^(-1/2+1/(8K));
    - the concentration step uses summability of W over unit intervals;
    - the variance of each small block is nondegenerate.

    The audit also noted that the original replay log did not record the uniform-gap output. That output is now recorded in `data/replay_global_gap.log` and matches `data/global_gap.txt`. `global_gap.py` now checks every grid index, not only the first.

## Checks performed for this release

- All six replay commands were rerun on arm64 macOS. The outputs are identical to the original evidence (see `data/replay_*.log`).
- An independent floating-point reimplementation agrees with every certified budget to within 2×10⁻⁸. It places all six integer decisions on the same side of δ (see `data/independent_check.log`).
- Constants, the kernel identity, q_2 = 29/24 and the coefficients 1/9 and β/18 were rechecked symbolically or numerically.

## Remaining limitations

- The O(·) constants are not computed.
- The log n coefficient at fixed h is supported by proof, not by the finite data.
- The proofs have had internal checks only, with no external review and no formalisation.
- The prior-work search was bounded.
