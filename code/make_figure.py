#!/usr/bin/env python3
"""Draw figures/adaptivity.pdf from data/fixed_h1_gaps.csv and data/capacities.csv (matplotlib)."""
import csv, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

root = Path(__file__).resolve().parent.parent
h = 1.0
p = 1 / h - 1 / math.expm1(h)
b2 = h * h * p * (1 - p)
a = (h * (1 - 2 * p) / (2 * b2)) ** 2 * b2 / 2

rows = list(csv.DictReader((root / "data/fixed_h1_gaps.csv").open()))
caps = list(csv.DictReader((root / "data/capacities.csv").open()))
plt.rcParams.update({"font.size": 9, "font.family": "serif"})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw={"width_ratios": [1, 1.05]})

for delta, colour, mark in (("0.01", "#174B49", "o"), ("1e-6", "#893552", "s")):
    sel = [r for r in rows if r["delta"] == delta]
    n = [int(r["n"]) for r in sel]
    g = [(float(r["gap_lo"]) + float(r["gap_hi"])) / 2 for r in sel]
    ax1.plot(n, g, mark + "-", color=colour, ms=4, lw=1, label=rf"certified gap, $\delta={delta.replace('1e-6', '10^{-6}')}$")
    ref = [g[-1] + a * math.log(k / n[-1]) for k in n]
    ax1.plot(n, ref, ":", color=colour, lw=1)
ax1.plot([], [], "k:", lw=1, label=r"reference slope $a(h)\,\log n$")
ax1.set_xscale("log")
ax1.set_xticks([25, 50, 100, 200, 400, 800])
ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax1.set_xlabel("number of calls $n$")
ax1.set_ylabel(r"$\varepsilon_{A_n}(\delta)-\varepsilon_{B_n}(\delta)$")
ax1.set_title("(a) Extra $\\varepsilon$ from feedback, $h=1$", fontsize=9)
ax1.legend(fontsize=7, frameon=False, loc="lower right")

names = [r["method"] for r in caps]
vals = [int(r["calls"]) for r in caps]
cert = [r["certified"] == "yes" for r in caps]
y = range(len(names))
ax2.barh(y, vals, color=["#174B49" if c else "#B9C7C6" for c in cert], edgecolor="#174B49", lw=0.6)
for i, v in enumerate(vals):
    ax2.text(v + 10, i, str(v), va="center", fontsize=7)
ax2.set_yticks(list(y)); ax2.set_yticklabels(names, fontsize=7)
ax2.invert_yaxis()
ax2.set_xlim(0, 1060)
ax2.set_xlabel(r"largest number of calls at $(\varepsilon,\delta)=(8,10^{-6})$")
ax2.set_title("(b) Capacity by accountant, $h=0.1$", fontsize=9)
fig.tight_layout()
(root / "figures").mkdir(exist_ok=True)
fig.savefig(root / "figures/adaptivity.pdf")
print("wrote figures/adaptivity.pdf")
