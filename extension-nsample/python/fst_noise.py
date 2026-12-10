"""Null variance of windowed Hudson F_ST inside an inversion.

Checks the back-of-envelope prediction

    sd(F_w) ~ (1 - F) * sqrt(min(1, 2 L_c / w)),
    L_c     = (4 / rho) * ln(1 + rho * ell / 4)        (p = 1/2)

against smcinv. Uses branch-based (expected) diversity from --out grid, so
there is no mutational noise: only the genealogical part is tested.

F_w = 1 - mean(pi_W) / mean(pi_B) over the window, pi_W = (T_SS + T_II)/2,
pi_B = T_SI.
"""
import subprocess, sys, io
import numpy as np
import theory as th

BIN = "../smcinv"
GRID = 0.0025


def run(nS, nI, rho, c, tract, reps, seed, x0, x1):
    cmd = [BIN, "--nS", str(nS), "--nI", str(nI), "--rho", str(rho), "--c", str(c),
           "--tract", tract, "--reps", str(reps), "--seed", str(seed),
           "--grid", str(GRID), "--x0", str(x0), "--x1", str(x1)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    d = np.genfromtxt(io.StringIO(out), names=True, delimiter="\t")
    xs = np.unique(d["x"])
    sh = (reps, len(xs))
    return xs, d["T_SS"].reshape(sh), d["T_II"].reshape(sh), d["T_SI"].reshape(sh)


def Lc_rule(rho, ell):
    return 4 / rho * np.log(1 + rho * ell / 4)


def avg_factor_numeric(a, b, p, rho, model, ell):
    """(1/w^2) * double integral of corr_SI_approx over [a,b]^2."""
    n = 400
    g = a + (np.arange(n) + 0.5) * (b - a) / n
    C = np.array([[th.corr_SI_approx(x, y, p, rho, model, ell) if x != y else 1.0
                   for y in g] for x in g])
    return C.mean()


def avg_factor_within(w, R):
    """(1/w^2) double integral of the neutral two-locus correlation of
    pairwise coalescence times, (R d + 18)/((R d)^2 + 13 R d + 18), over a
    window of width w; R = population recombination rate of the arrangement
    over the whole inversion."""
    n = 2000
    d = (np.arange(n) + 0.5) * w / n
    r = R * d
    corr = (r + 18) / (r ** 2 + 13 * r + 18)
    return 2 * np.sum(corr * (w - d)) * (w / n) / w ** 2


def g_n(n):
    """Weight of introgression on the genealogy of n samples:
    sum over branch classes b (expected length 2/b) of the squared share of
    pairs they separate, 8 sum_b b (n-b)^2 / (n^2 (n-1)^2).  g(2)=2, g(inf)=2/3."""
    b = np.arange(1, n)
    return 8 * np.sum(b * (n - b) ** 2) / (n ** 2 * (n - 1) ** 2)


KAPPA = 2.3   # fitted constant (leading-order theory gives 2)


def sd_prediction(F, M, n, p, rho, w, A):
    """sd(F_w) ~ (1-F) sqrt(CV_B^2 + CV_W^2), window w, A = window-averaged
    Marshall-Olkin correlation.
      CV_B^2 = (1 + 1/M^2)/(1 + 1/M)^2 * A                (escape of S-I pairs)
      CV_W^2 = 1/2 [ KAPPA g(n) p(1-p)/M * A              (rare introgressed tracts)
                     + neutral ]                          (ordinary coalescent noise)
    neutral = Tajima's 2(n^2+n+3)/(9n(n-1)) times the neutral two-locus average
    for each arrangement (R_S = rho (1-p)^2, R_I = rho p^2), weighted by its
    share of E[pi_W]^2."""
    cvB2 = (1 + 1 / M ** 2) / (1 + 1 / M) ** 2 * A
    tajima = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    neutral = tajima * ((1 - p) ** 2 * avg_factor_within(w, rho * (1 - p) ** 2)
                        + p ** 2 * avg_factor_within(w, rho * p ** 2))
    cvW2 = 0.5 * (KAPPA * g_n(n) * p * (1 - p) / M * A + neutral)
    return (1 - F) * np.sqrt(cvB2 + cvW2), np.sqrt(cvW2), np.sqrt(cvB2)


def gamma_model(M, K, nmc=200000, seed=1):
    """F_w ~ G/(1+G), G ~ Gamma(shape K, mean 1/M): escape time averaged over
    K independent crossing histories; within-arrangement times ~ 1."""
    G = np.random.default_rng(seed).gamma(K, 1 / (M * K), nmc)
    F = G / (1 + G)
    return F.mean(), F.std(), np.quantile(F, 0.05)


def main():
    p = 0.5
    cases = [  # rho, c, tract, ell, model
        (200, 0.005, "fixed:0.3", 0.3, "fixed"),
        (1000, 0.001, "fixed:0.3", 0.3, "fixed"),
        (5000, 0.0002, "fixed:0.3", 0.3, "fixed"),
        (1000, 0.003, "gc:0.1", 0.1, "gc"),
    ]
    widths = [0.01, 0.02, 0.05, 0.1, 0.2]
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    centre = 0.5
    x0, x1 = centre - 0.1 - GRID, centre + 0.1 + GRID
    print("w\tF_sim\tF_th\tsd_sim\tsd_pred\tCVW_sim\tCVW_pred\tCVB_sim\tCVB_pred\tq05_sim\tq95_sim")
    for (rho, c, tract, ell, model) in cases:
        for (nS, nI) in [(5, 5), (10, 10), (25, 25)]:
            xs, SS, II, SI = run(nS, nI, rho, c, tract, reps, 7, x0, x1)
            print(f"# rho={rho} c={c} tract={tract} M(0.5)={float(th.M_of_x(centre, rho, c, model, ell)):.3f} "
                  f"nS=nI={nS}")
            for w in widths:
                m = (xs >= centre - w / 2 - 1e-9) & (xs <= centre + w / 2 + 1e-9)
                piW = (SS[:, m].mean(1) + II[:, m].mean(1)) / 2
                piB = SI[:, m].mean(1)
                F = 1 - piW / piB
                Mw = float(np.mean(th.M_of_x(xs[m], rho, c, model, ell)))
                TSS, TII, TSI = th.pair_times(p, Mw)
                Fth = 1 - (TSS + TII) / 2 / TSI
                A = avg_factor_numeric(centre - w / 2, centre + w / 2, p, rho, model, ell)
                sdp, cvw, cvb = sd_prediction(Fth, Mw, nS, p, rho, w, A)
                print(f"{w}\t{F.mean():.3f}\t{Fth:.3f}\t{F.std():.3f}\t{sdp:.3f}\t"
                      f"{piW.std() / piW.mean():.2f}\t{cvw:.2f}\t{piB.std() / piB.mean():.2f}\t{cvb:.2f}\t"
                      f"{np.quantile(F, 0.05):.3f}\t{np.quantile(F, 0.95):.3f}")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
