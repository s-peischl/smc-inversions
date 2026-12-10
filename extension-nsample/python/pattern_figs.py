"""Illustrative figures: what neutral F_ST along an inversion looks like.

P1_profiles     single inversions vs the expected profile and the null envelope
P2_anatomy      one inversion: haplotype painting, pi_W, d_XY, F_ST
P3_sample_size  windowed F_ST distribution for small and large samples
P4_statistics   noise of d_XY, F_ST and F_ST with rare haplotypes down-weighted
"""
import os
os.makedirs("../results", exist_ok=True)
import subprocess, io
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import theory as th
import fst_noise as fn

BIN = "../smcinv"
OUT = "../results/"
P, RHO, C, TRACT, ELL, MODEL = 0.5, 1000, 0.001, "fixed:0.3", 0.3, "fixed"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
COL_S, COL_I, GREY = "#2b6ca3", "#d9822b", "0.55"


def grid_run(n, reps, seed, x0=0.001, x1=0.999, rho=RHO, c=C):
    cmd = [BIN, "--nS", str(n), "--nI", str(n), "--p", str(P), "--rho", str(rho), "--c", str(c),
           "--tract", TRACT, "--reps", str(reps), "--seed", str(seed), "--grid", "0.0025",
           "--x0", str(x0), "--x1", str(x1)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    d = np.genfromtxt(io.StringIO(out), names=True, delimiter="\t")
    xs = np.unique(d["x"]); sh = (reps, len(xs))
    return xs, d["T_SS"].reshape(sh), d["T_II"].reshape(sh), d["T_SI"].reshape(sh)


def windows(xs, SS, II, SI, w):
    edges = np.arange(0, 1 + 1e-9, w)
    mids, F = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (xs >= a) & (xs < b)
        piW = (SS[:, m].mean(1) + II[:, m].mean(1)) / 2
        F.append(1 - piW / SI[:, m].mean(1)); mids.append((a + b) / 2)
    return np.array(mids), np.array(F).T          # F: reps x windows


def expected_F(x):
    M = th.M_of_x(x, RHO, C, MODEL, ELL)
    TSS, TII, TSI = th.pair_times(P, M)
    return 1 - (TSS + TII) / 2 / TSI


# ------------------------------------------------------------------ P1
def fig_profiles():
    w = 0.02
    xs, SS, II, SI = grid_run(10, 1000, 21)
    mids, F = windows(xs, SS, II, SI, w)
    x = np.linspace(0.002, 0.998, 400)
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    ax.fill_between(mids, np.quantile(F, 0.05, 0), np.quantile(F, 0.95, 0),
                    step="mid", color="0.88", lw=0, label="null 5–95% range")
    ax.plot(x, expected_F(x), color="k", lw=2, label="expected $F_{ST}$")
    cols = ["#b2182b", "#2166ac", "#1b7837", "#762a83"]
    for k, col in enumerate(cols):
        ax.step(mids, F[k], where="mid", color=col, lw=1, alpha=0.9,
                label="single inversions" if k == 0 else None)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
    ax.set_xlabel("position along the inversion"); ax.set_ylabel("$F_{ST}$ (windows of 2%)")
    ax.legend(frameon=False, loc="lower center", ncol=3, fontsize=8)
    ax.set_title("Neutral inversions: no selected site, yet peaks and troughs everywhere", fontsize=9)
    fig.tight_layout(); fig.savefig(OUT + "P1_profiles.png", dpi=200)


# ------------------------------------------------------------------ P2
def ms_run(n, seed, theta):
    cmd = [BIN, "--nS", str(n), "--nI", str(n), "--p", str(P), "--rho", str(RHO), "--c", str(C),
           "--tract", TRACT, "--reps", "1", "--seed", str(seed), "--out", "ms", "--theta", str(theta)]
    lines = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.split("\n")
    i = next(k for k, l in enumerate(lines) if l.startswith("positions:"))
    pos = np.array(lines[i].split()[1:], float)
    H = (np.frombuffer("".join(lines[i + 1:i + 1 + 2 * n]).encode(), dtype=np.uint8)
         .reshape(2 * n, -1) == ord("1")).astype(np.int8)
    return pos, H


def window_stats(pos, H, n, w):
    """pi within S, within I and between, per window (per unit of window, scaled)."""
    S, I = H[:n], H[n:]
    fS, fI = S.mean(0), I.mean(0)
    piS = 2 * fS * (1 - fS) * n / (n - 1)
    piI = 2 * fI * (1 - fI) * n / (n - 1)
    dxy = fS * (1 - fI) + fI * (1 - fS)
    edges = np.arange(0, 1 + 1e-9, w)
    k = np.digitize(pos, edges) - 1
    agg = lambda v: np.array([v[k == j].sum() for j in range(len(edges) - 1)])
    return (edges[:-1] + edges[1:]) / 2, agg(piS), agg(piI), agg(dxy)


def fig_anatomy(n=10, seed=None, theta=3000):
    w = 0.01
    # choose a replicate with a clear F_ST trough in the central half
    best = None
    for s in range(1, 60) if seed is None else [seed]:
        pos, H = ms_run(n, s, theta)
        mids, piS, piI, dxy = window_stats(pos, H, n, w)
        F = 1 - (piS + piI) / 2 / dxy
        c = (mids > 0.3) & (mids < 0.7)
        score = np.min(F[c])
        if best is None or score < best[0]:
            best = (score, s, pos, H, mids, piS, piI, dxy, F)
    _, s, pos, H, mids, piS, piI, dxy, F = best
    # theta per window -> expected values
    tw = theta / 2 * w                  # E[pi] per window for coalescence time 1 = theta*w/2*2
    x = np.linspace(0.002, 0.998, 400)
    M = th.M_of_x(x, RHO, C, MODEL, ELL)
    TSS, TII, TSI = th.pair_times(P, M)

    # painting: diagnostic SNPs, coloured by which arrangement's majority allele a sample carries
    S, I = H[:n], H[n:]
    diag = np.abs(S.mean(0) - I.mean(0)) >= 0.5
    imaj = (I.mean(0) > 0.5).astype(np.int8)
    Ilike = (H[:, diag] == imaj[diag])        # True: carries the I-type allele
    bins = np.linspace(0, 1, 501)
    kb = np.digitize(pos[diag], bins) - 1
    img = np.full((2 * n, 500), np.nan)
    for j in range(500):
        m = kb == j
        if m.sum():
            img[:, j] = Ilike[:, m].mean(1)

    fig, ax = plt.subplots(4, 1, figsize=(6.5, 7.2), sharex=True,
                           gridspec_kw={"height_ratios": [1.5, 1, 1, 1]})
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("si", [COL_S, "white", COL_I])
    ax[0].imshow(img, aspect="auto", cmap=cmap, vmin=0, vmax=1, extent=[0, 1, 2 * n, 0],
                 interpolation="nearest")
    ax[0].axhline(n, color="k", lw=0.8)
    ax[0].set_yticks([n / 2, 1.5 * n]); ax[0].set_yticklabels(["standard", "inverted"])
    ax[0].set_title("a  Haplotypes at diagnostic SNPs: blue = standard-type allele, orange = inverted-type",
                    fontsize=9, loc="left")
    for sp in ax[0].spines.values():
        sp.set_visible(False)

    ax[1].step(mids, piS / tw, where="mid", color=COL_S, lw=1, label="within standard")
    ax[1].step(mids, piI / tw, where="mid", color=COL_I, lw=1, label="within inverted")
    ax[1].plot(x, TSS, "k--", lw=1, label="expected")
    ax[1].set_ylabel(r"$\pi_W$ / $\theta$"); ax[1].legend(frameon=False, fontsize=7, ncol=3)
    ax[1].set_title("b  Diversity within arrangements: spikes where a sample carries an introgressed tract",
                    fontsize=9, loc="left")

    ax[2].step(mids, dxy / tw, where="mid", color="k", lw=1)
    ax[2].plot(x, TSI, "k--", lw=1)
    ax[2].set_ylabel(r"$d_{XY}$ / $\theta$"); ax[2].set_yscale("log")
    ax[2].set_title("c  Divergence between arrangements: dips where a recent escape shortened the history", fontsize=9, loc="left")

    ax[3].step(mids, F, where="mid", color="#b2182b", lw=1)
    ax[3].plot(x, 1 - (TSS + TII) / 2 / TSI, "k--", lw=1)
    ax[3].set_ylabel("$F_{ST}$"); ax[3].set_ylim(0, 1.02)
    ax[3].set_xlabel("position along the inversion (windows of 1%)")
    ax[3].set_title("d  $F_{ST}$: troughs where (b) spikes or (c) dips, no selection involved",
                    fontsize=9, loc="left")
    fig.tight_layout(); fig.savefig(OUT + "P2_anatomy.png", dpi=200)
    return s


# ------------------------------------------------------------------ P3
def fig_sample_size():
    w = 0.02
    centre = 0.5
    fig, ax = plt.subplots(1, 2, figsize=(7.5, 3.2), gridspec_kw={"width_ratios": [1.3, 1]})
    bins = np.linspace(0, 1, 51)
    for n, col in [(3, "#9ecae1"), (10, "#4292c6"), (50, "#08306b")]:
        xs, SS, II, SI = grid_run(n, 3000, 31, centre - 0.05, centre + 0.05)
        m = (xs >= centre - w / 2) & (xs < centre + w / 2)
        F = 1 - (SS[:, m].mean(1) + II[:, m].mean(1)) / 2 / SI[:, m].mean(1)
        ax[0].hist(F, bins, density=True, histtype="step", color=col, lw=1.6, label=f"n = {n}")
    ax[0].axvline(float(expected_F(np.array([centre]))[0]), color="k", ls="--", lw=1)
    ax[0].text(float(expected_F(np.array([centre]))[0]) - 0.02, ax[0].get_ylim()[1] * 0.92,
               "expected", ha="right", fontsize=8)
    ax[0].set_xlabel("$F_{ST}$ in a 2% window at the centre"); ax[0].set_ylabel("density")
    ax[0].legend(frameon=False, loc="upper left", fontsize=8)
    ax[0].set_title("a  Long tail of low values, piled up near 1", fontsize=9, loc="left")

    ns = [2, 3, 5, 10, 25, 50]
    for w, col in [(0.02, "#b2182b"), (0.1, "#2166ac")]:
        sds, preds = [], []
        for n in ns:
            xs, SS, II, SI = grid_run(n, 1500, 41, centre - 0.05 - 0.003, centre + 0.05 + 0.003)
            m = (xs >= centre - w / 2 - 1e-9) & (xs <= centre + w / 2 + 1e-9)
            piW = (SS[:, m].mean(1) + II[:, m].mean(1)) / 2
            sds.append((1 - piW / SI[:, m].mean(1)).std())
            Mw = float(np.mean(th.M_of_x(xs[m], RHO, C, MODEL, ELL)))
            TSS, TII, TSI = th.pair_times(P, Mw)
            A = fn.avg_factor_numeric(centre - w / 2, centre + w / 2, P, RHO, MODEL, ELL)
            preds.append(fn.sd_prediction(1 - (TSS + TII) / 2 / TSI, Mw, n, P, RHO, w, A)[0])
        ax[1].plot(ns, sds, "o", color=col, label=f"w = {w:g}")
        ax[1].plot(ns, preds, "-", color=col, lw=1)
    ax[1].set_xscale("log"); ax[1].minorticks_off()
    ax[1].set_xticks(ns); ax[1].set_xticklabels(ns)
    ax[1].set_ylim(0, None)
    ax[1].set_xlabel("samples per arrangement, n"); ax[1].set_ylabel("sd of windowed $F_{ST}$")
    ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_title("b  More samples barely help", fontsize=9, loc="left")
    fig.tight_layout(); fig.savefig(OUT + "P3_sample_size.png", dpi=200)


# ------------------------------------------------------------------ P4
def arr_stats(X, mac_min):
    """Within-arrangement diversity of haplotype block X (n x sites):
    mean pairwise differences, the same using only variants with minor
    allele count >= mac_min, and the median over pairs."""
    n = X.shape[0]
    cnt = X.sum(0); mac = np.minimum(cnt, n - cnt)
    het = cnt * (n - cnt) / (n * (n - 1) / 2)
    Xf = X.astype(np.int32)
    D = Xf @ (1 - Xf).T; D = D + D.T
    iu = np.triu_indices(n, 1)
    return het.sum(), het[mac >= mac_min].sum(), np.median(D[iu])


def fig_statistics(theta=10000, reps=500):
    widths = [0.01, 0.02, 0.05, 0.1, 0.2]
    centre = 0.5
    names = ["$F_{ST}$:  $d_{XY}/\\pi_W$", "$d_{XY}/\\pi_W$, singletons dropped",
             "$d_{XY}/\\pi_W$, minor count < 3 dropped", "$d_{XY}/\\pi_W$, median over pairs",
             "$d_{XY}$ alone"]
    cols = ["#b2182b", "#f4a582", "#92c5de", "#2166ac", "k"]
    fig, ax = plt.subplots(1, 2, figsize=(8, 3.4), sharey=True)
    res = {}
    for a, n in zip(ax, (10, 25)):
        vals = np.zeros((reps, len(widths), 5))
        for r in range(reps):
            pos, H = ms_run(n, 1000 + r, theta)
            for j, w in enumerate(widths):
                m = (pos >= centre - w / 2) & (pos < centre + w / 2)
                S, I = H[:n, m], H[n:, m]
                fS, fI = S.mean(0), I.mean(0)
                dxy = (fS * (1 - fI) + fI * (1 - fS)).sum()
                s1 = arr_stats(S, 2); i1 = arr_stats(I, 2)
                s3 = arr_stats(S, 3)[1]; i3 = arr_stats(I, 3)[1]
                piW = [(s1[0] + i1[0]) / 2, (s1[1] + i1[1]) / 2, (s3 + i3) / 2, (s1[2] + i1[2]) / 2]
                vals[r, j, :4] = [np.log(dxy / max(v, 1e-9)) for v in piW]
                vals[r, j, 4] = np.log(dxy)
        sd = vals.std(0)
        res[n] = sd
        for k in range(5):
            a.plot(widths, sd[:, k], "o-", color=cols[k], lw=1.3, ms=4, label=names[k])
        a.set_xscale("log"); a.minorticks_off(); a.set_xticks(widths); a.set_xticklabels([f"{w:g}" for w in widths])
        a.set_xlabel("window width (fraction of the inversion)")
        a.set_title(f"{'ab'[n == 25]}  n = {n} per arrangement", fontsize=9, loc="left")
    ax[0].set_ylabel("sd of log(statistic)\n(same signal, so lower = more power)")
    ax[0].set_ylim(0, None)
    ax[1].legend(frameon=False, fontsize=7, loc="upper right")
    fig.tight_layout(); fig.savefig(OUT + "P4_statistics.png", dpi=200)
    return widths, res


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] in ("P2", "P3"):
        fig_anatomy(seed=33) if sys.argv[1] == "P2" else fig_sample_size()
        raise SystemExit
    if len(sys.argv) > 1 and sys.argv[1] == "P4":
        w, res = fig_statistics()
        for n, sd in res.items():
            print("n", n); print(np.round(sd, 3))
        raise SystemExit
    fig_profiles()
    print("anatomy seed", fig_anatomy())
    fig_sample_size()
