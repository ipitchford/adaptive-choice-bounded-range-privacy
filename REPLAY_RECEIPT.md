# Replay receipt (release 0.1.0-candidate)

The approved package was zipped, extracted into a fresh directory and replayed there once, from
2026-12-12T21:15:37Z to 2026-12-12T21:21:50Z, with one thread for numerical libraries
(`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` set to 1) on an Apple-silicon computer
running macOS, with Apple clang 21 and Homebrew GMP 6.3.0 (`CPPFLAGS=-I/opt/homebrew/include LDFLAGS=-L/opt/homebrew/lib`).
Python was CPython 3.12.11 through uv 0.10.4 with numpy 2.5.5, scipy 1.18.1, sympy 1.14.0, mpmath 1.3.0 and matplotlib 3.11.2.
`shasum -a 256 -c SHA256SUMS` passed before the run. Every command ran from `code/` of a copy, assertions enabled.

| Command | Result | Wall time |
|---|---|---|
| `python3 -B run.py` | exit 0, "Reproduced results.csv."; output identical to `data/replay_run.log` | 35 s |
| `python3 -B capacity.py` | exit 0; the six decisions 938/939, 939/940, 706/707; output identical to `data/replay_capacity.log` | 4 s |
| `python3 -B envelope.py` | exit 0; output identical to `data/replay_envelope.log` | 5 s |
| `python3 -B global_gap.py` | exit 0; output identical to `data/replay_global_gap.log` (= `data/global_gap.txt`) | 31 s |
| `python3 -B check_blocks.py` | exit 0; output identical to `data/replay_check_blocks.log` (= `data/block_bounds.csv`) | 8 s |
| `python3 -B identities.py` | exit 0; output identical to `data/replay_identities.log` | 2 s |
| `python3 -B calculator.py 1 10 8 1e-6 --compare` | exit 0; N_B = 939 and N_A = 938 (certified); rule of thumb and accountants labelled uncertified | 116 s |
| `python3 -B accountants.py 0.1 8 1e-6` | exit 0; 238, 727, 841 and 843 calls (uncertified) | 13 s |
| `python3 -B make_figure.py` | exit 0; figure redrawn (bytes reported, not compared) | 13 s |
| `tectonic manuscript.tex` on a separate copy | exit 0; same page count; text identical to the shipped PDF | 1 s |

Timing lines are never compared. The extracted package itself was left byte-identical.

Under `python -O` (assertions removed), `run.py` and `global_gap.py` refuse to run; `capacity.py`, `envelope.py`,
`check_blocks.py`, `identities.py` and `calculator.py` run with their `assert` checks skipped. Use them with assertions
enabled, as the README says.

Negative controls, each on a separate extraction of the same package:

- With `capacity.py` asked to certify 939 adaptive calls instead of 938, it stopped with an assertion error (exit 1).
- With one digit of the n = 1000 adaptive budget in `code/results.csv` changed (8.3038145942 to 8.3038145943), `run.py`
  stopped with an assertion error (exit 1).
- With one entry of `data/blocks.csv` changed, `check_blocks.py` stopped with an assertion error (exit 1).

After the replay only the version and DOI on the title page of the paper (author line), the rebuilt PDF, one paragraph of
README.md, AI_INDEX.md (extended), SHA256SUMS and these release records changed. No script, data file or log changed.

GitHub CI (Linux) runs on every push: the digests, the six certified commands with their outputs compared with the
recorded replay logs, the calculator and the accountants, as described in ENVIRONMENT.txt.
