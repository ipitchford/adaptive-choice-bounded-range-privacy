# AI index: The cost of adaptive choice in bounded-range differential privacy

This index is for automated readers. It is a guide to the package, not an independent validation. The release is AI-assisted. It was checked internally, has not been peer reviewed, and is not formalised in a proof assistant. Author: Anonymous. Text CC0-1.0; original code MIT.


## Release

- Version 0.1.0-candidate, 2026-12-12. DOI [10.5281/zenodo.25136479](https://doi.org/10.5281/zenodo.25136479) (all versions: [10.5281/zenodo.25136478](https://doi.org/10.5281/zenodo.25136478)). Repository https://github.com/ipitchford/adaptive-choice-bounded-range-privacy. Page https://evidencepress.org/releases/adaptive-choice-bounded-range-privacy/
- Citation metadata: [CITATION.cff](CITATION.cff). Prior-art, limitation and extension records: [RESEARCH_GATES.json](RESEARCH_GATES.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment: [ENVIRONMENT.txt](ENVIRONMENT.txt); continuous integration: [.github/workflows/verify.yml](.github/workflows/verify.yml); deposit metadata: [.zenodo.json](.zenodo.json).
- Related Evidence Press release (different mechanism class, no shared result): [doi:10.5281/zenodo.25102316](https://doi.org/10.5281/zenodo.25102316).

## Setting

There are n privacy-loss calls with a common, public range h. Each call's log likelihood ratio lies in an interval of width h; the exponential mechanism is the main example. Each call uses fresh randomness, and the horizon n is fixed. The paper compares the optimal privacy profiles A_n (choices adapted to earlier outputs) and B_n (choices fixed in advance), and C_{m,k} (convolution of sharp k-call profiles).

## Claims and where they are supported

| Claim | Location | Evidence |
|---|---|---|
| Uniform expansion of A_n and B_n. The gap in δ is b γ log n /√(2πn) + O(b/√n). | [manuscript.tex](manuscript.tex), Theorem 2.1; proof in Section 3 | written proof |
| Extra ε at fixed δ is a log n + O(b²(1+log n/B)), with a = h²/72 + O(h⁴). Small-range limits are covered. | Corollary 2.2 | written proof |
| Feedback costs (a/μ) log N + O(1) calls; a/μ = 1/9 + O(h²). | Corollary 2.3 | written proof |
| Block convolution error and the √n log n threshold. q_k = 1 + (log k)/(9k) + O(1/k). | Section 4 | proof; q_k enclosures in [data/block_bounds.csv](data/block_bounds.csv) |
| Budgets at h = 0.1 for n = 10, 100, 1000 | Section 5 | certified: [code/results.csv](code/results.csv), [data/replay.log](data/replay.log) |
| Limits at (ε, δ) = (8, 10⁻⁶): 938 adaptive, 939 predetermined, 706 one-call convolution | Section 5 | certified: [code/capacity.py](code/capacity.py) |
| Uniform gap enclosures over all thresholds | Section 5 | certified: [data/global_gap.txt](data/global_gap.txt) |
| Extra ε at h = 1 for 25 ≤ n ≤ 800 | Section 5.5, Table 3 | certified: [data/fixed_h1_gaps.csv](data/fixed_h1_gaps.csv) |
| Standard accountants allow 238, 727, 841 and 843 calls | Table 4 | uncertified: [code/accountants.py](code/accountants.py) |
| Independent reimplementation agrees with the certified tables | Section 5 | uncertified: [data/independent_check.log](data/independent_check.log) |

## Not claimed

- Explicit constants in the O(·) terms.
- Ranges that differ between calls, or adaptively chosen ranges, horizons or budgets.
- Mechanisms outside the bounded-range class.
- The complexity of the exact adaptive optimum.
- Any harm estimate for a deployed system.
- Priority.

## Prior work

- Dong, Durfee and Rogers (arXiv 1909.13830) supply the binary reduction, the predetermined formula and the adaptive recursion, and state the conjecture. This paper confirms the conjecture for the δ gap and shows that the ε gap grows logarithmically.
- Ganev et al. (arXiv 2610.17249) give the sharp one-call profile.
- Harrison and Manurangsi (FORC 2026) give the constant μ.
- A related Evidence Press release on shuffled Gaussian mechanisms (doi:10.5281/zenodo.25102316) treats a different mechanism class.

## Reproduce

See [README.md](README.md) and [code/README.md](code/README.md). The arithmetic assumptions are in Appendix A of the manuscript. Replay outputs and timings are in [data/](data/). The practitioner calculator is [code/calculator.py](code/calculator.py).

## Review

Objections raised in internal review and the responses to them are in [REVIEW.md](REVIEW.md).

## Assurance boundary

- AI-assisted, internally checked (including an independent reimplementation of the numerical comparisons), not peer reviewed, not formalised in a proof assistant. No Lean or other formal files are part of this release.
- "Certified" numbers rest on the arithmetic assumptions of Appendix A (IEEE binary64 behaviour with contraction disabled, compiler flags, GMP and Python decimal). The standard-accountant figures (238, 727, 841, 843 calls) are uncertified high-precision evaluations.
- The rule of thumb N_A ≈ N_B − (a/μ) log N_B is empirical: it matched the certified adaptive limit in four settings, and Corollary 2.3 controls the difference only up to a bounded number of calls.
- All O(·) constants are existential; the asymptotic results describe trends, not certificates.
- Run the certified scripts with assertions enabled (no `-O`). `run.py` and `global_gap.py` refuse to run under `python -O`; the other scripts rely on `assert` statements, so under `-O` their checks are skipped. CI runs them without `-O`.
