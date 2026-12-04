"""Theory-only figures (no simulation needed)."""
import os
os.makedirs("../results", exist_ok=True)
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import theory as th

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(OUT, exist_ok=True)

# D: correlation of T_SI along the inversion, exact two-locus ARG vs formula
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
for ax, p in zip(axs, (0.5, 0.2)):
    for x0, col in ((0.05, "C0"), (0.15, "C1"), (0.5, "C3")):
        d = np.linspace(0.0, 0.35, 36)
        rho, c = 200.0, 0.01
        ex = [th.two_locus_corr((0, 1), x0, x0 + dd, p, rho, c) for dd in d]
        ap = [th.corr_SI_approx(x0, x0 + dd, p, rho) for dd in d]
        M = float(th.M_of_x(x0, rho, c))
        ax.plot(d, ex, "-", color=col, lw=2, alpha=0.6, label=f"x = {x0} (M = {M:.2f}) exact")
        ax.plot(d, ap, "--", color=col, lw=1, label="formula")
    ax.set(xlabel="distance d", ylabel=r"Corr$[T_{SI}(x), T_{SI}(x+d)]$",
           title=f"p = {p}, rho = 200, fixed tracts of length 0.3")
    ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "D_corr_formula.png"), dpi=130)
plt.close(fig)

# E: sample-size dependence of seeing flux-derived ancestry in one arrangement
fig, ax = plt.subplots(figsize=(5, 4))
n = np.arange(2, 201)
for Lam in (0.01, 0.05, 0.2, 1.0):
    ax.plot(n, [1 - th.p_no_escape(k, Lam) for k in n], label=rf"$\Lambda$ = {Lam}")
ax.set(xscale="log", xlabel="chromosomes sampled from one arrangement, n",
       ylabel="P(some lineage escapes before the MRCA)", ylim=(0, 1))
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "E_escape_vs_n.png"), dpi=130)
plt.close(fig)
print("figures written to", OUT)

# A_lowrho: 2013 scheme vs SMC' + left ends at rho = 200 (n = 2, p = 1/2)
import subprocess
BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "smcinv")
rho, c, reps = 200.0, 0.01, 4000
runs = {}
for lab, args, seed in (("2013 scheme (SMC, no left ends)", ["--left", "0", "--smcp", "0"], 7),
                        ("SMC' + left ends", ["--left", "1", "--smcp", "1"], 8)):
    txt = subprocess.run([BIN, "--rho", str(rho), "--c", str(c), "--reps", str(reps), "--seed", str(seed)] + args,
                         check=True, capture_output=True, text=True).stdout
    d = np.loadtxt(txt.strip().split("\n")[1:], usecols=(1, 4))
    x = np.unique(d[:, 0])
    runs[lab] = d[:, 1].reshape(reps, len(x))
TSI = th.pair_times(0.5, th.M_of_x(x, rho, c))[2]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for (lab, T), col in zip(runs.items(), ("C0", "C3")):
    ax[0].plot(x, T.mean(0) / TSI, color=col, lw=1, label=lab)
    i0 = np.argmin(abs(x - 0.5)); sel = np.arange(i0, len(x))
    ax[1].plot(x[sel] - x[i0], [np.corrcoef(T[:, i0], T[:, j])[0, 1] for j in sel], color=col, lw=1, label=lab)
dd = x[sel] - x[i0]
ax[1].plot(dd, [th.two_locus_corr((0, 1), x[i0], x[i0] + e, 0.5, rho, c) for e in dd], "k-", lw=2, alpha=0.5,
           label="exact two-locus ARG")
ax[0].axhline(1, color="grey", lw=0.5)
ax[0].set(xlabel="position x", ylabel=r"mean $T_{SI}$ / exact $(1+1/M)$", ylim=(0.85, 1.15))
ax[1].set(xlabel="distance d", ylabel=r"Corr$[T_{SI}(0.5), T_{SI}(0.5+d)]$", xlim=(0, 0.15))
ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "A_lowrho.png"), dpi=130)
plt.close(fig)

# R12/R3/R4: single-site results for n = 8 (simulated SMC' + left ends vs exact)
nS, nI, p, reps = 4, 4, 0.3, 2000
txt = subprocess.run([BIN, "--nS", str(nS), "--nI", str(nI), "--p", str(p), "--reps", str(reps), "--seed", "21"],
                     check=True, capture_output=True, text=True).stdout
d = np.loadtxt(txt.strip().split("\n")[1:], usecols=range(1, 9))
x = np.unique(d[:, 0]); k = len(x)
col = lambda j: d[:, j].reshape(reps, k)
M = th.M_of_x(x, 10000, 2e-4)
TSS, TII, TSI = th.pair_times(p, M)
thin = slice(2, None, 6)

fig, ax = plt.subplots(figsize=(5.5, 4))
for j, T, lab, c_ in ((1, TSS, r"$T_{SS}$", "C0"), (2, TII, r"$T_{II}$", "C2"), (3, TSI, r"$T_{SI}$", "C3")):
    ax.plot(x, T, color=c_, lw=1.5, label=lab + " exact")
    ax.plot(x[thin], col(j).mean(0)[thin], "o", ms=3, color=c_)
ax.set(yscale="log", xlabel="position x in the inversion", ylabel="mean pairwise coalescence time (2N gens)",
       title=f"Results 1-2: n = {nS}+{nI}, p = {p}")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "R12_pairwise_times.png"), dpi=130); plt.close(fig)

ET = np.array([th.tmrca_and_length(nS, nI, p, m) for m in M])
aS = sum(1 / j for j in range(1, nS)); aI = sum(1 / j for j in range(1, nI))
fig, ax = plt.subplots(figsize=(5.5, 4))
ax.plot(x, ET[:, 1], "k-", lw=1.5, label="E[L] exact")
ax.plot(x, 2 / M + 2 * (1 - p) * aS + 2 * p * aI, "k--", lw=1, label=r"$2/M + 2(1-p)a_{n_S} + 2p\,a_{n_I}$")
ax.plot(x[thin], col(5).mean(0)[thin], "o", ms=3, color="C1", label="simulated")
ax.set(yscale="log", xlabel="position x", ylabel="total tree length L", title="Result 3: weak-flux skeleton")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "R3_tree_length.png"), dpi=130); plt.close(fig)

PS = np.array([th.p_monophyly(nS, nI, p, m) for m in M])
PE = np.array([th.p_no_escape(nS, l) for l in p * (1 - p) * M])
fig, ax = plt.subplots(figsize=(5.5, 4))
ax.plot(x, PE, "g--", lw=1.5, label=r"no S lineage escapes: $\prod j/(j+2\Lambda)$")
ax.plot(x, PS, "k-", lw=1.5, label="S sample monophyletic (exact)")
ax.plot(x[thin], col(6).mean(0)[thin], "o", ms=3, color="C0", label="monophyly simulated")
ax.set(xlabel="position x", ylabel="probability", ylim=(0, 1), title=f"Result 4: n_S = {nS}, p = {p}")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "R4_escape_monophyly.png"), dpi=130); plt.close(fig)
print("single-site figures done")
