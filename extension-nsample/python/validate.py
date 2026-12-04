"""Validation of smcinv against (A) the original two-sample program and
(B, C) the single-site theory in theory.py.

usage: python3 validate.py [path/to/original/binary]
The original program (in the parent directory of this repository) needs boost; pass a build of it to
include check A. Results go to ../results/.
"""
import os
os.makedirs("../results", exist_ok=True)
import os
import subprocess
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import theory as th

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "smcinv")
OUT = os.path.join(HERE, "..", "results")
os.makedirs(OUT, exist_ok=True)

RHO, C, ELL = 10000.0, 2e-4, 0.3   # M(x) = c rho phi(x) / 2 = phi(x)
OLD = ["--left", "0", "--smcp", "0"]   # the 2013 scheme
NEW = ["--left", "1", "--smcp", "1"]   # recommended (default)


def run_grid(args, reps, seed, rho=None, c=None):
    rho = RHO if rho is None else rho
    c = C if c is None else c
    cmd = [BIN, "--rho", str(rho), "--c", str(c), "--tract", f"fixed:{ELL}",
           "--reps", str(reps), "--seed", str(seed)] + args
    txt = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    rows = [l.split("\t") for l in txt.strip().split("\n")[1:]]
    x = np.array(sorted({float(r[1]) for r in rows}))
    nx = len(x)
    def col(k):
        v = np.array([np.nan if r[k] == "NA" else float(r[k]) for r in rows])
        return v.reshape(reps, nx)
    return x, {name: col(k) for k, name in
               zip(range(2, 9), ["TSS", "TII", "TSI", "TMRCA", "L", "monoS", "monoI"])}


def se(a):
    return a.std(0, ddof=1) / np.sqrt(a.shape[0])


# ------------------------------------------------------------------ A
def check_A(orig_bin, reps=4000):
    """n = 2 (one S, one I), p = 1/2: original program vs new code with the
    2013 scheme (SMC, no left ends) vs recommended (SMC', left ends).
    Marginal means vs exact 1 + 1/M(x); correlation of T(x), T(y) vs the
    exact two-locus ARG. Two settings with the same M(x) = phi(x)."""
    lines, fig, axs = [], *plt.subplots(2, 2, figsize=(11, 8))
    keys = ("original", "SMC, no left ends", "SMC', left ends")
    stys = ("k-", "C0--", "C3-")
    for row, (rho, c) in enumerate(((RHO, C), (200.0, 0.01))):
        x, old = run_grid(OLD, reps, 101 + row, rho, c)
        _, new = run_grid(NEW, reps, 111 + row, rho, c)
        res = {keys[1]: old["TSI"], keys[2]: new["TSI"]}
        if orig_bin:
            wd = os.path.dirname(os.path.abspath(orig_bin))
            of = os.path.join(wd, "output.txt")
            if os.path.exists(of):
                os.remove(of)
            env = dict(os.environ, SEED=str(5 + row), NRUNS=str(reps), RHO=str(rho / 2), RHET=str(c))
            subprocess.run([os.path.abspath(orig_bin)], cwd=wd, env=env, check=True)
            res[keys[0]] = np.loadtxt(of)
        TSI = th.pair_times(0.5, th.M_of_x(x, rho, c, "fixed", ELL))[2]
        ax = axs[row, 0]
        for k, sty in zip(keys, stys):
            if k in res:
                ax.plot(x, res[k].mean(0) / TSI, sty, lw=1, label=k)
        ax.axhline(1, color="grey", lw=0.5)
        ax.set(xlabel="position x", ylabel="mean $T_{SI}(x)$ / (1 + 1/M(x))",
               title=f"rho = {rho:g}, c = {c:g}: marginal mean", ylim=(0.8, 1.2))
        ax.legend(fontsize=8)
        # correlation with T at x0 = 0.5
        ax = axs[row, 1]
        i0 = np.argmin(abs(x - 0.5))
        sel = np.arange(i0, len(x))
        for k, sty in zip(keys, stys):
            if k in res:
                T = res[k]
                ax.plot(x[sel] - x[i0], [np.corrcoef(T[:, i0], T[:, j])[0, 1] for j in sel], sty, lw=1, label=k)
        dd = x[sel] - x[i0]
        ex = [th.two_locus_corr((0, 1), x[i0], x[i0] + d, 0.5, rho, c, "fixed", ELL) for d in dd]
        ax.plot(dd, ex, "g-", lw=2, alpha=0.6, label="exact two-locus ARG")
        ax.set(xlabel="distance d", ylabel="corr(T(0.5), T(0.5+d))", xlim=(0, 0.15 if row else 0.02),
               title=f"rho = {rho:g}: correlation along the inversion")
        ax.legend(fontsize=8)
        lines.append(f"A: n=2, p=1/2, rho={rho:g}, c={c:g}, ell={ELL}, reps={reps}")
        lines.append("mean T_SI / (1+1/M)  window\t" + "\t".join(k for k in keys if k in res))
        for lo, hi in ((0, .05), (.05, .3), (.3, .7), (.7, .95), (.95, 1)):
            m = (x > lo) & (x < hi)
            lines.append(f"  {lo:.2f}-{hi:.2f}\t" + "\t".join(
                "%.3f" % (res[k][:, m].mean(0) / TSI[m]).mean() for k in keys if k in res))
        lines.append("corr(T(0.5),T(0.5+d))  d\texact\t" + "\t".join(k for k in keys if k in res))
        for d in ((0.001, 0.003, 0.005, 0.01) if row == 0 else (0.01, 0.03, 0.05, 0.1)):
            j = np.argmin(abs(x - x[i0] - d))
            e = th.two_locus_corr((0, 1), x[i0], x[j], 0.5, rho, c, "fixed", ELL)
            lines.append(f"  {x[j]-x[i0]:.3f}\t{e:.3f}\t" + "\t".join(
                "%.3f" % np.corrcoef(res[k][:, i0], res[k][:, j])[0, 1] for k in keys if k in res))
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "A_n2_original_vs_new.png"), dpi=130)
    plt.close(fig)
    return "\n".join(lines)


# ------------------------------------------------------------------ B
def check_B(reps=3000, nS=4, nI=4, p=0.3):
    """n = 8, p = 0.3: pairwise times, TMRCA, L and monophyly vs exact theory."""
    args = ["--nS", str(nS), "--nI", str(nI), "--p", str(p)]
    x, s0 = run_grid(args + OLD, reps, 201)
    _, s1 = run_grid(args + NEW, reps, 202)
    M = th.M_of_x(x, RHO, C, "fixed", ELL)
    TSS, TII, TSI = th.pair_times(p, M)
    ET = np.array([th.tmrca_and_length(nS, nI, p, m) for m in M])
    PS = np.array([th.p_monophyly(nS, nI, p, m) for m in M])
    PR = np.array([th.p_monophyly(nS, nI, p, m, reciprocal=True) for m in M])
    Lam = p * (1 - p) * M
    PE = np.array([th.p_no_escape(nS, l) for l in Lam])
    theo = {"TSS": TSS, "TII": TII, "TSI": TSI, "TMRCA": ET[:, 0], "L": ET[:, 1]}

    fig, axs = plt.subplots(2, 3, figsize=(13, 7))
    for ax, k in zip(axs.flat, ["TSS", "TII", "TSI", "TMRCA", "L"]):
        for s, sty, lab in ((s0, "C0", "SMC, no left ends (2013)"), (s1, "C3", "SMC', left ends")):
            r = s[k].mean(0) / theo[k]
            ax.plot(x, r, color=sty, lw=1, label=lab)
        ax.axhline(1, color="grey", lw=0.5)
        ax.set(title=f"{k}: simulated mean / exact", xlabel="x", ylim=(0.6, 1.4))
    axs[0, 0].legend(fontsize=8)
    ax = axs[1, 2]
    for s, sty in ((s0, "C0"), (s1, "C3")):
        ax.plot(x, s["monoS"].mean(0), color=sty, lw=1)
        ax.plot(x, (s["monoS"] * s["monoI"]).mean(0), color=sty, lw=1, ls=":")
    ax.plot(x, PS, "k-", lw=1.5, label="S monophyletic (exact)")
    ax.plot(x, PR, "k:", lw=1.5, label="reciprocal (exact)")
    ax.plot(x, PE, "g--", lw=1, label=r"no S escape: $\prod j/(j+2\Lambda)$")
    ax.set(title="monophyly", xlabel="x", ylim=(0, 1))
    ax.legend(fontsize=7)
    fig.suptitle(f"B: nS={nS}, nI={nI}, p={p}, rho={RHO:g}, c={C:g}, fixed tracts ell={ELL}, reps={reps}")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "B_n8_marginals.png"), dpi=130)
    plt.close(fig)

    lines = [f"B: simulated / exact, nS={nS} nI={nI} p={p}, reps={reps}  (2013 scheme | SMC'+left ends)"]
    for lo, hi in ((0, .1), (.1, .3), (.3, .7), (.7, .9), (.9, 1)):
        m = (x > lo) & (x < hi)
        parts = []
        for k in ["TSS", "TII", "TSI", "TMRCA", "L"]:
            a = (s0[k][:, m].mean(0) / theo[k][m]).mean()
            b = (s1[k][:, m].mean(0) / theo[k][m]).mean()
            parts.append(f"{k} {a:.3f}|{b:.3f}")
        a = s0["monoS"][:, m].mean() - PS[m].mean()
        b = s1["monoS"][:, m].mean() - PS[m].mean()
        parts.append(f"monoS diff {a:+.3f}|{b:+.3f}")
        lines.append(f"{lo:.1f}-{hi:.1f}  " + "  ".join(parts))
    return "\n".join(lines)


# ------------------------------------------------------------------ C
def read_ms(txt, n):
    reps = []
    blocks = txt.split("//")[1:]
    for b in blocks:
        ls = b.strip().split("\n")
        k = int(ls[0].split(":")[1])
        if k == 0:
            reps.append((np.zeros(0), np.zeros((n, 0), np.int8)))
            continue
        pos = np.array(ls[1].split()[1:], float)
        hap = np.array([[ch == "1" for ch in l.strip()] for l in ls[2:2 + n]], np.int8)
        reps.append((pos, hap))
    return reps


def check_C(reps=300, nS=20, nI=20, theta=40.0, nb=20):
    """Pooled-sample LD between distant sites vs G(x) G(y)."""
    p = nI / (nS + nI)
    cmd = [BIN, "--rho", str(RHO), "--c", str(C), "--tract", f"fixed:{ELL}", "--nS", str(nS),
           "--nI", str(nI), "--p", str(p), "--reps", str(reps), "--seed", "303"] + NEW + [
           "--out", "ms", "--theta", str(theta)]
    txt = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    n = nS + nI
    data = read_ms(txt, n)
    edges = np.linspace(0, 1, nb + 1)
    D2 = np.zeros((nb, nb)); HH = np.zeros((nb, nb))
    d2 = np.zeros(nb); H1 = np.zeros(nb)
    for pos, hap in data:
        if len(pos) < 2:
            continue
        f = hap.mean(0)
        keep = (f > 0) & (f < 1)
        pos, hap, f = pos[keep], hap[:, keep].astype(float), f[keep]
        b = np.clip(np.searchsorted(edges, pos) - 1, 0, nb - 1)
        H = f * (1 - f)
        delta = hap[nS:].mean(0) - hap[:nS].mean(0)
        np.add.at(d2, b, delta ** 2)
        np.add.at(H1, b, H)
        D = hap.T @ hap / n - np.outer(f, f)
        Bi, Bj = np.meshgrid(b, b, indexing="ij")
        np.add.at(D2, (Bi, Bj), D ** 2)
        np.add.at(HH, (Bi, Bj), np.outer(H, H))
    sig = D2 / HH
    Ghat = p * (1 - p) * d2 / H1                       # from the same samples
    xm = 0.5 * (edges[1:] + edges[:-1])
    Gth = th.G_pooled(p, th.M_of_x(xm, RHO, C, "fixed", ELL))
    far = np.abs(np.subtract.outer(np.arange(nb), np.arange(nb))) >= 2
    pred_hat = np.outer(Ghat, Ghat)
    pred_th = np.outer(Gth, Gth) + 1.0 / n

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    im = ax[0].imshow(np.where(far, sig, np.nan), origin="lower", extent=(0, 1, 0, 1), vmin=0)
    ax[0].set(title=r"simulated $\sigma_d^2(x,y)$, pooled sample", xlabel="x", ylabel="y")
    fig.colorbar(im, ax=ax[0])
    im = ax[1].imshow(np.where(far, pred_th, np.nan), origin="lower", extent=(0, 1, 0, 1), vmin=0,
                      vmax=np.nanmax(np.where(far, sig, np.nan)))
    ax[1].set(title=r"prediction $G(x)G(y) + 1/n$", xlabel="x", ylabel="y")
    fig.colorbar(im, ax=ax[1])
    ax[2].plot(pred_hat[far], sig[far], ".", ms=3, label=r"$\hat G(x)\hat G(y)$ (same data)")
    ax[2].plot(pred_th[far], sig[far], ".", ms=3, label=r"$G(x)G(y)+1/n$ (theory)")
    mx = sig[far].max()
    ax[2].plot([0, mx], [0, mx], "k-", lw=0.5)
    ax[2].set(xlabel="prediction", ylabel="simulated", title="sites at distance > 0.05")
    ax[2].legend(fontsize=8)
    fig.suptitle(f"C: long-range LD, nS={nS}, nI={nI}, theta={theta}, reps={reps}")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "C_longrange_LD.png"), dpi=130)
    plt.close(fig)
    r = np.corrcoef(pred_th[far], sig[far])[0, 1]
    ratio = np.median(sig[far] / pred_th[far])
    return (f"C: pooled LD between bins >= 2 apart: corr(sim, G G + 1/n) = {r:.3f}, "
            f"median sim/pred = {ratio:.3f}; G range (theory) {Gth.min():.2f}-{Gth.max():.2f}")


if __name__ == "__main__":
    orig = sys.argv[1] if len(sys.argv) > 1 else None
    which = sys.argv[2] if len(sys.argv) > 2 else "ABC"
    out = []
    if "A" in which:
        out.append(check_A(orig))
    if "B" in which:
        out.append(check_B())
    if "C" in which:
        out.append(check_C())
    s = "\n\n".join(out)
    print(s)
    with open(os.path.join(OUT, f"validation_{which}.txt"), "w") as f:
        f.write(s + "\n")
