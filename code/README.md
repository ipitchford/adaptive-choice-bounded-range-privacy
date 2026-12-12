# Finite composition checks

This folder reproduces the certified inverse budgets, integer call limits, uniform gap enclosures and block ratios reported in the manuscript. The input is an ideal homogeneous bounded-range composition problem. These figures do not measure any deployment. The numerical enclosures rely on the algebra and arithmetic conditions below. This is a computational check, without formal proof-assistant verification.

## Run

Use Python 3.11 or newer, a C++20 compiler with binary64 arithmetic, and the GMP C++ development library. The original environment had Python 3.12 and GCC 14.2 on x86-64 Linux. The release replay used arm64 macOS, Apple clang and Python 3.12. If GMP is not on the default search paths, set `CPPFLAGS` and `LDFLAGS`, for example `CPPFLAGS=-I/opt/homebrew/include LDFLAGS=-L/opt/homebrew/lib`; `run.py` passes both to the compiler. In this directory run

```
python3 -B run.py
```

The driver compiles temporary executables, runs the diagnostic tests and checks the results against results.csv. Reserve about 600 MB of memory and 150 MB of temporary disk space. No network, downloaded data or SciPy is needed. For just the diagnostic tests run `python3 -B run.py --checks-only`. For a coarser comparison run `python3 -B run.py --m 2048`. The latter writes results-2048.csv. The check requires the two inverse brackets to separate, which may fail for a very coarse mesh.

To keep all the adaptive nodal enclosures and to change a threshold independently, run

```
g++ -O3 -std=c++20 -ffp-contract=off -fno-fast-math adaptive.cpp -lgmpxx -lgmp -o adaptive
./adaptive 1000 1 10 8192 profile
python3 invert.py profile1000.csv 1 10 8192 --delta 1e-6 --digits 10
python3 fixed.py 1000 0.1 1e-6 --digits 11
```

The executable takes n, p, q, m and an optional filename prefix, with h=p/q and log mesh d=h/m. If asked for files it writes checkpoints at 10, 100 and 1000 within the requested horizon and at the final horizon. Use exactly the original p, q and m with invert.py. Its input files encode endpoints as binary64 round-trip strings. Parse those fields as binary64 before using exact fractions. The x_approx column is for display. The exact coordinate is index times p/(mq). The standalone fixed inversion can use SciPy to propose a bracket. It verifies both endpoints with directed decimal arithmetic regardless of proposal, and offers a slower bisection via --slow. The main driver supplies candidate endpoints explicitly and verifies them without SciPy.

The h = 1 table in the manuscript (data/fixed_h1_gaps.csv) used `./adaptive n 1 1 4096 prefix` for n = 25, 50, 100, 200, 400, 800, then `invert.py ... 1 1 4096 --delta D --digits 6` and `fixed.py n 1 D --digits 7` for D = 0.01 and 1e-6. Each adaptive run takes seconds to a minute. At n = 1600 and h = 1 the retained exponential range is too large for the binary64 enclosure; the output is valid but vacuous (upper bound 1).

## Additional scripts in this release

- `calculator.py P Q EPS DELTA [--m 256] [--compare]`: certified predetermined and adaptive call limits for h = P/Q by bisection over n, using fixed.py and adaptive.cpp; prints the uncertified rule of thumb and, with --compare, uncertified standard accountants. If the enclosure at mesh m cannot separate two neighbouring counts it says so; rerun with a larger --m.
- `accountants.py H EPS DELTA`: call limits for pure differential privacy at level h with optimal composition, zero-concentrated accounting with rho = h^2/8 under the standard and the improved conversion, and the exact Renyi curve of the range-h class under the improved conversion. 50-digit mpmath; uncertified.
- `independent_check.py`: floating-point reimplementation written without reference to the certified code (action-restricted recursion, brute-force binomial maximisation, FFT convolution). Uncertified; its output is in ../data/independent_check.log.
- `make_figure.py`: draws ../figures/adaptivity.pdf from ../data.

## Adaptive calculation

Write r=exp(h), g=exp(d), u_i=g^i and F(y)=A_j(log y). For a specified policy the payoff is the expectation of the positive part of 1−y exp(−S_j). Hence F is convex and decreasing. Reflecting increments and tilting by exp(−S_j) interchanges the two laws and maps each predictable t to h−t. This gives F(1/y)=1−1/y+F(y)/y. The previous row needs just m reflected nodes.

The next row at y takes the supremum over u in [y/r,y] of the chord from (u,F(u)) to (ru,F(ru)). At grid output y=u_k this interval consists of exactly m full cells. Starting from upper nodal bounds U_i, interpolate them in y. Convexity bounds F above by this interpolation, even if the bounds themselves fail to be convex. Write s_i=(U_{i+1}−U_i)/(u_i(g−1)). On the cell [u_i,u_{i+1}] the chord through the interpolants, evaluated at y, has the form

```
a(y) + [r/(r−1)](s_i−s_{i+m}) u + b(y)/u .
```

Linear interpolation in 1/u reproduces the first and last terms. In the middle term the interpolated u exceeds u by (u−u_i)(u_{i+1}−u)/u ≤ u_i(√g−1)^2. Thus the cell maximum is bounded above by the larger endpoint chord plus

```
J_i = [r/(r−1)] (d/4) [(U_i−U_{i+1})−(U_{i+m}−U_{i+m+1})/r]_+ .
```

Here (√g−1)^2/(g−1)=tanh(d/4)≤d/4. At node i the line to use is

```
U_i + (U_i−U_{i+m})/(r−1) · (1−y/u_i) + max(J_{i−1},J_i).
```

For the first node −m the missing left lift is zero. All lines are extended beyond their feasible intervals for the upper bound. Sorting by decreasing slope magnitude and discarding lines that never win produces the upper envelope. Intersections of consecutive retained lines increase, so one pass suffices for all queries in increasing y. The running minimum of the resulting upper bounds and 1 is still an upper bound. Monotonicity of the previous upper row is enforced also in the reflected region. For the lower bound, clamp the chosen line index to [k−m,k] and take that feasible chord with previous lower values. This lower policy need not be grid-optimal.

This procedure takes O((K_j+m) log(K_j+m)) operations per row in the worst case with O(K_n+m) storage. The hull procedure is linear when the slopes are already ordered. Without rounding or clipping, a different simple lower bound is the maximum over all feasible endpoint chords at every step. Its uniform error at grid points is at most n r d (1−exp(−d))/(4(r−1)). Indeed for the true profile, each nodal decrement is at most 1−exp(−d) by the positive-part payoff. Apply the displayed J_i bound to the true nodes and use sup-norm non-expansion at each step. The reported bounds instead use directly propagated lower and upper values, including arithmetic and tail allowances.

## Tail and arithmetic

For every increment X the conditional range has width h and its conditional expectation of exp(−X) is 1. Hoeffding's lemma at −1 gives conditional mean at most h²/8. Applying the same lemma at positive arguments and iterating conditional expectations bounds Pr(S_j ≥ j h²/8 + b) by exp(−2b²/(j h²)). The computation stops each row at

```
K_j=min(jm, ceil(jhm/8)+5m ceil(√j)).
```

Beyond this index zero is a lower bound. Above jh the true profile is zero, and otherwise the upper bound is the smaller of the last computed upper value and binary64 1e−20, since exp(−50) < 2e−22.

The executable checks integer limits 1≤n≤10000, 1≤m≤50000, 1≤p≤q≤1000000, K_n≤10000000 and (K_n+m+1)d≤500. It requires IEEE-754 binary64, round-to-nearest with gradual underflow and correctly rounded elementary operations, no contraction, no reassociation, no excess precision and assertions on. These are hardware and compiler assumptions. Use the build options above. Each nonnegative operation that needs an interval is widened to the adjacent binary64 number in the required direction. Negative lower differences are clipped at zero only for nonnegative quantities. For the reflected values, subtraction of 1 from a binary64 number in [1,3] is exact. Exponentials at nonnegative rational grid points use a degree-24 Taylor polynomial after repeated halving to an argument at most 1, with positive remainder below 3/25! < 10^−24. Outward squaring recovers the desired exponential. The executable checks that the exponential intervals are strictly ordered.

The upper line intercept is rounded up and the magnitude of its negative slope down. Querying at the lower endpoint of the exponential interval is safe. Each hull decision compares (a−b)(c−d) with (e−f)(g−h) for stored doubles. The filter accepts only when the computed difference in magnitude exceeds 2^−47 times the sum of the two computed product magnitudes plus 10^−290. To see the margin, let u=2^−53. Each nonzero normal subtraction contributes at most u relative error and subnormal differences of binary64 inputs are exact when subnormal. Each normal product therefore differs from the true product by at most 4u times its computed magnitude. Subnormal product rounding adds at most 2^−1074 per product. The final subtraction adds at most 2u times the sum of magnitudes plus 2^−1074. The implemented threshold uses 64u before its own final rounding. The absolute guard dominates all these subnormal allowances. Checked line coefficients are below 10^7 and arguments are at most exp(500) with rounding allowances, so these products cannot overflow. Uncertain decisions use exact rational arithmetic via GMP.

## Inversion and controls

The adaptive inverse uses the first upper node at or below the target and its left neighbour. The secant through those upper values bounds the convex profile from above between the nodes. For a lower bound, extend a secant through a previous upper node and a later lower node above target to the right. This extension lies below the profile by convexity, with the negative coefficient belonging to the previous node. Any choice of the earlier node works. The code takes the best of available choices within 255 steps. Axis conversion uses directed Decimal division, correctly rounded exp or ln widened by one representable decimal step, and exact rational interpolation in y. A target outside the computed range may require a larger retained tail.

For fixed designs the candidate formula is from Dong, Durfee and Rogers, [arXiv:1909.13830](https://arxiv.org/pdf/1909.13830), Theorem 3 and the fixed-design reduction. For j=0,…,n−1 use t=(x+(j+1)h)/(n+1) whenever t<h and p_t=(exp(t)−1)/(exp(h)−1). For x≥0 the positive terms have k≤j. Each corresponding binomial mass is multiplied by 1−exp(t−(j+1−k)h). fixed.py bounds these positive sums using outward decimal exponentials and directed arithmetic at precision 55. Each side fixes bounds on both p_t and 1−p_t, and evaluates the resulting polynomial by Horner's rule. Proposals with t≥h may be skipped since the endpoint policy contributes zero. The proof of the reported fixed inverse intervals requires only the lower bound at the left endpoint to exceed the target and the upper bound at the right endpoint to be smaller. Inputs to evaluate are finite decimal values with at most 32 fractional places, 1≤n≤10000, 0<h≤100 and 0≤x≤10^6. Standalone inversion uses at most 14 fractional places in h and 1 to 18 requested output places.

The independent diagnostics compare full enumeration at each trial grid query with the hull and also compare the filtered hull with all-exact rational hull predicates. A separate 65-digit calculation uses the original two-sided recursion and a four-times finer mesh for small cases. The one-step check uses (exp(h/2)−exp(x/2))²/(exp(h)−1) on 0≤x≤h. These tests detect implementation errors. The enclosures rely on the preceding inequalities.

## Integer decisions and the one-step comparator

Run `python3 -B capacity.py` to check both sides of the three decisions at epsilon 8. Run `python3 -B envelope.py` to verify the three one-call convolution budget intervals by endpoint evaluation. Add `--search` to rediscover these intervals by bisection. The script evaluates the inclusion–exclusion series derived in the manuscript, using integer powers for exact finite decimal numerators, directed 240-digit arithmetic for the sums, and positive tail bounds. The omitted inner tail is at most twice the first omitted term by the successive-term ratio. The exponential of the common prefactor and the normalising constant are widened to adjacent decimals. It asserts positivity after cancellation. Display columns in replay.log round for reading. The tests compare the full interval objects before printing.

## Independent limit calculation

Run `python3 -B check_blocks.py` for a separate check of the grouped small-range formula. This uses an integer computation without exponentials. The output must match ../data/blocks.csv byte for byte before the script computes the rational bounds. The command prints the enclosure table in ../data/block_bounds.csv. Use a C++ compiler providing signed 128-bit integers.

Let M=8192, D=2^40 and store values in units of 1/D at j/M. The previous row is a lower bound. Use c(−x)=x+c(x) to supply negative nodes. Each line from node j to j+M is a candidate action. The unrestricted upper envelope of these lines evaluated at a grid coordinate includes all feasible lines. A feasible winner gives the next lower value after division by M and rounding down. For an infeasible winner use the previous lower value there (the zero action). At every stage charge the largest observed difference between unrestricted envelope and returned lower value, rounded up in units 1/D. The winning index never needs to be trusted for feasibility without the explicit index check. Sorting and hull predicates use integers. Input values are bounded by 32D and adjacent unit-span differences by 2D in stored units. The largest absolute index is 1,048,576. Thus line intercepts are bounded by (32M+2×1048576)D and evaluations by (32M+4×1048576)D, which fit signed 64-bit arithmetic, as do intercept differences. Intersection comparisons use 128 bits. The trapezoid total is guarded before doubling.

To see the remaining error, each true call function is convex, decreasing and 1-Lipschitz. Replace it on each mesh cell by the secant above it. At an output grid point the resulting interpolated objective is quadratic in the action on each cell, with second derivative of absolute value at most 2 by the slope bounds. Its maximum is no more than 1/(4M²) above the larger endpoint. The actual grid maximum has sup-norm error at most the preceding row's error plus this amount and the recorded envelope discrepancy. This argument does not require convexity of the rounded data.

Store the positive half-axis through R=min(j,4 ceil(sqrt j)) at stage j. Beyond it take zero. Hoeffding's bound integrated above 4 sqrt(j) gives at most sqrt(j) exp(−32)/16 < 1/D for j≤1024. Charge an extra 1/D for every stage and at most k/D for the final excluded integral. With f the computed lower profile and e the sum of all errors, the exact integral on [0,R] is between trapezoid(f)−1/(8M²) and trapezoid(f)+Re. The trapezoid error bound follows by integrating the second derivative measure of the convex function, whose mass is at most one, against a cell kernel bounded by 1/(8M²). Multiply by 16/k to obtain the variance multiplier q_k. Checks include exact q_1=4/3 and q_2=29/24.

## Uniform finite gap

Run `python3 -B global_gap.py` with NumPy and SciPy installed. It rebuilds the fine grid and checks the certificates of the supremum over the full half-line. Only proposals use floating-point binomial functions. For each proposed event the script uses directed 55-digit Decimal arithmetic for a lower bound on P and upper bound on Q, with respective downward-step probabilities p and p exp(h−t). The same nonnegative Horner argument applies as for fixed.py. The upper axis is used for Q times the likelihood coordinate. The chord test in the paper then covers the whole interval. If a check fails even after subdivision the script stops. Witness budgets for lower bounds are exact terminating decimal grid coordinates. The program includes a replay option to pass a filename prefix from a locally regenerated 8192-subdivision run. Only use this option on that specific run's files.
