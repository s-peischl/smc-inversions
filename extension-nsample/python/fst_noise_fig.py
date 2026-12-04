"""Figure for fst_noise.py: null sd of windowed F_ST vs window width."""
import os
os.makedirs("../results", exist_ok=True)
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows, hdr = {}, None
for line in open("../results/fst_noise.txt"):
    if line.startswith("w\t"):
        continue
    if line.startswith("#"):
        hdr = line[2:].strip(); rows[hdr] = []
        continue
    rows[hdr].append([float(v) for v in line.split("\t")])

fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
cols = {"rho=200": "C0", "rho=1000 c=0.001": "C1", "rho=5000": "C2", "gc:0.1": "C3"}
for h, r in rows.items():
    r = np.array(r)
    col = next(v for k, v in cols.items() if k in h)
    n = int(h.split("nS=nI=")[1])
    if n == 10:
        lab = h.split(" M(")[0].replace("tract=", "")
        ax[0].plot(r[:, 0], r[:, 3], "o", color=col, label=lab)
        ax[0].plot(r[:, 0], r[:, 4], "-", color=col)
    ax[1].plot(r[:, 4], r[:, 3], "o", color=col, ms=4, alpha=0.8)
ax[0].set_xscale("log"); ax[0].set_xlabel("window width w (fraction of inversion)")
ax[0].set_ylabel("sd of windowed $F_{ST}$"); ax[0].legend(fontsize=7, frameon=False)
ax[0].set_title("n = 10 per arrangement: sim (dots), formula (lines)", fontsize=9)
lim = [0, 0.26]
ax[1].plot(lim, lim, "k:", lw=1); ax[1].set_xlim(lim); ax[1].set_ylim(lim)
ax[1].set_xlabel("predicted sd"); ax[1].set_ylabel("simulated sd")
ax[1].set_title("all cases, n = 5, 10, 25", fontsize=9)
fig.tight_layout(); fig.savefig("../results/F_fst_noise.png", dpi=150)
