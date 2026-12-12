# The cost of adaptive choice in bounded-range differential privacy

Research release dated 12 December 2026. Author: Anonymous. Text CC0-1.0 (LICENSE-CC0.txt); original code MIT (LICENSE-MIT.txt).

Version 0.1.0-candidate. DOI [10.5281/zenodo.25136479](https://doi.org/10.5281/zenodo.25136479) (all versions: [10.5281/zenodo.25136478](https://doi.org/10.5281/zenodo.25136478)). Repository https://github.com/ipitchford/adaptive-choice-bounded-range-privacy. Page https://evidencepress.org/releases/adaptive-choice-bounded-range-privacy/

Start with `manuscript.pdf`. Its first section explains the problem in plain terms and Table 1 lists every claim with how it was checked.

## In brief

An analyst who runs n private selections (for example exponential mechanisms) can fix every choice in advance or choose each one after seeing earlier answers. For mechanisms whose privacy loss lies in an interval of common width h (bounded range), the paper proves:

- **Profile gap.** In δ at fixed ε, the difference between the adaptive and predetermined worst cases vanishes like (log n)/√n. This confirms the conjecture of Dong, Durfee and Rogers in their metric.
- **Budget gap.** In ε at fixed δ, the difference grows like a(h) log n, with a(h) = h²/72 + O(h⁴). It vanishes when h shrinks like n^(-1/2). In calls, feedback costs (a/μ) log n + O(1) calls, where a/μ is about 1/9.
- **Block convolution.** Convolving sharp worst-case profiles of blocks of calls is a weaker accountant. At fixed h its profile error vanishes exactly when the block length grows faster than √n log n.
- **Certified numbers.** At h = 0.1 and (ε, δ) = (8, 10⁻⁶), at most 938 adaptive calls fit, against 939 predetermined calls and 706 under one-call convolution. Standard Rényi and zero-concentrated accountants allow 727 to 843; these figures are uncertified.
- **Larger range.** At h = 1, certified budgets show the extra ε rising from 0.057 to 0.090 between 25 and 800 calls at δ = 0.01.

The work is AI-assisted. The proofs and computations were checked internally, including an independent reimplementation. It has not been peer reviewed. It is not formalised in a proof assistant. The O(·) constants are existential, so use the certified numbers or the calculator for actual decisions. The results assume a fixed public horizon and a common range. They do not cover adaptively chosen ranges, horizons or budgets.

## Reproduction

Requirements:

- Python 3.11 or later, with NumPy and SciPy for `global_gap.py`, SymPy for `identities.py`, mpmath for `accountants.py` and matplotlib for the figure.
- A C++20 compiler with GMP (`gmpxx`) and 128-bit integers.

The release was replayed on arm64 macOS with Apple clang and Python 3.12. The original development used x86-64 Linux with GCC 14.2. On macOS with Homebrew GMP, first set

```
export CPPFLAGS=-I/opt/homebrew/include LDFLAGS=-L/opt/homebrew/lib
```

Then run these commands from `code/`, with assertions enabled (no `-O` flag):

| Command | What it checks | Time measured on one arm64 core |
|---|---|---|
| `python3 -B run.py` | diagnostics; adaptive and predetermined budgets at n = 10, 100, 1000 (reproduces `results.csv`) | 40 s |
| `python3 -B capacity.py` | the six integer decisions 938/939, 939/940, 706/707 | 7 s |
| `python3 -B envelope.py` | the one-call convolution budgets | 5 s |
| `python3 -B global_gap.py` | uniform gap enclosures over all thresholds | 37 s |
| `python3 -B check_blocks.py` | integer computation of the variance ratios q_k | 13 s |
| `python3 -B identities.py` | symbolic identities | 12 s |
| `python3 -B calculator.py 1 10 8 1e-6 --compare` | certified call limits for any rational h and budget | about 2 min |
| `python3 independent_check.py ...` | uncertified independent reimplementation (examples in its docstring) | seconds to 12 min |
| `python3 accountants.py 0.1 8 1e-6` | standard accountants (uncertified) | about 15 s |
| `python3 make_figure.py` | redraws `figures/adaptivity.pdf` from `data/` | seconds |

`code/README.md` documents the error budget, the arithmetic assumptions and alternative commands. To rebuild the PDF, run `tectonic manuscript.tex` in this folder.

## File guide

| Path | Contents |
|---|---|
| `manuscript.tex`, `manuscript.pdf` | the paper |
| `figures/adaptivity.pdf` | Figure 1 |
| `code/adaptive.cpp`, `invert.py` | certified adaptive profiles and inversion |
| `code/fixed.py` | certified predetermined profiles |
| `code/envelope.py` | certified one-call convolution |
| `code/run.py`, `capacity.py`, `global_gap.py` | drivers for the certified tables |
| `code/blocks.cpp`, `check_blocks.py` | integer computation for the small-range block problem |
| `code/identities.py` | symbolic checks |
| `code/calculator.py` | practitioner calculator for certified call limits |
| `code/accountants.py` | standard accountants (uncertified) |
| `code/independent_check.py` | independent floating-point reimplementation |
| `code/make_figure.py` | figure script |
| `code/results.csv` | certified inverse budgets |
| `data/replay.log`, `global_gap.txt`, `identities.log` | outputs of the original development run |
| `data/blocks.csv`, `block_bounds.csv` | integer block output and q_k enclosures |
| `data/fixed_h1_gaps.csv` | certified budgets at h = 1 (Table 3 of the manuscript) |
| `data/capacities.csv` | inputs for Figure 1(b) |
| `data/independent_check.log` | output of the independent reimplementation |
| `data/replay_*.log`, `data/replay_times.txt` | outputs and timings of the release replay |
| `REVIEW.md` | substantive objections raised in internal review, with responses |
| `AI_INDEX.md` | machine-oriented index of claims and evidence |
| `SHA256SUMS` | file hashes (`shasum -a 256 -c SHA256SUMS`) |

The package uses no personal data. No third-party papers are bundled.
