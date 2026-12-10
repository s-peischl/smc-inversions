"""Check smcinv with a frequency trajectory against the exact two-lineage chain.

For a pair of lineages at one site x the process is a Markov chain on
{SS, SI, II} (+ coalesced) with rates set by p(t) (piecewise constant):
  SS: coalesce 1/(1-p); SS->SI 2 f_S      f_S = (c rho/2) p     phi(x)
  SI: SI->II f_S; SI->SS f_I              f_I = (c rho/2) (1-p) phi(x)
  II: coalesce 1/p;     II->SI 2 f_I
At the origin: SI->SS; II->coalesced (single founder) or ->SS (many).
Above the origin a pair in SS coalesces at rate 1 (E = 1).
E[T] = integral of the survival probability. The scan along the chromosome
(SMC') should reproduce these marginals at every x.

usage: python3 validate_traj.py run.tsv --traj FILE | --p P --age T
       [--founder single|many] [--crho C] (C = c*rho, default 2)
"""
import argparse
import numpy as np


def expm(A):
    """Matrix exponential by scaling and squaring (small matrices)."""
    nrm = np.abs(A).sum(1).max()
    s = max(0, int(np.ceil(np.log2(nrm))) + 1) if nrm > 0 else 0
    B = A / 2 ** s
    E, term = np.eye(len(A)), np.eye(len(A))
    for k in range(1, 20):
        term = term @ B / k
        E = E + term
    for _ in range(s):
        E = E @ E
    return E


def expected_T(t_pts, p_pts, origin, single, crho, phi):
    """E[T_SS], E[T_SI], E[T_II] for the exact chain (states SS, SI, II)."""
    bounds = list(t_pts[1:]) + [origin]
    v = np.eye(3)            # rows: start state, cols: current state prob
    ET = np.zeros(3)
    for k, p in enumerate(p_pts):
        h = bounds[k] - t_pts[k]
        if not np.isfinite(h):
            raise ValueError("need a finite origin")
        fS, fI = 0.5 * crho * p * phi, 0.5 * crho * (1 - p) * phi
        Q = np.array([[-(1 / (1 - p) + 2 * fS), 2 * fS, 0],
                      [fI, -(fS + fI), fS],
                      [0, 2 * fI, -(1 / p + 2 * fI)]])
        # integral of v exp(Qs) ds over [0,h] via augmented matrix
        M = np.zeros((6, 6)); M[:3, :3] = Q; M[:3, 3:] = np.eye(3)
        E = expm(M * h)
        ET += (v @ E[:3, 3:]).sum(1)
        v = v @ E[:3, :3]
    # origin: SI -> SS, II -> coalesced (single) or SS (many); then E = 1
    alive_SS = v[:, 0] + v[:, 1] + (0 if single else v[:, 2])
    ET += alive_SS * 1.0
    return ET  # start SS, SI, II


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tsv")
    ap.add_argument("--traj"); ap.add_argument("--p", type=float); ap.add_argument("--age", type=float)
    ap.add_argument("--founder", default="single"); ap.add_argument("--crho", type=float, default=2.0)
    a = ap.parse_args()
    if a.traj:
        t, p, origin = [], [], np.inf
        for line in open(a.traj):
            tt, pp = map(float, line.split())
            if pp <= 0: origin = tt; break
            t.append(tt); p.append(pp)
    else:
        t, p, origin = [0.0], [a.p], a.age
    d = np.genfromtxt(a.tsv, names=True, delimiter="\t")
    print(f"{'x':>5} {'T_SS sim':>9} {'theory':>7} {'T_SI sim':>9} {'theory':>7} {'T_II sim':>9} {'theory':>7}")
    worst = 0
    for x in np.unique(np.round(d["x"], 4)):
        sel = np.abs(d["x"] - x) < 1e-6
        th = expected_T(t, p, origin, a.founder == "single", a.crho, 2 * x * (1 - x))
        row = [x]
        for col, k in (("T_SS", 0), ("T_SI", 1), ("T_II", 2)):
            v = d[col][sel]
            m, se = v.mean(), v.std() / np.sqrt(len(v))
            row += [m, th[k]]
            worst = max(worst, abs(m - th[k]) / se)
        print(f"{row[0]:5.2f} " + " ".join(f"{r:9.4f}" if i % 2 == 0 else f"{r:7.4f}" for i, r in enumerate(row[1:])))
    print(f"largest |sim - theory| / s.e. = {worst:.1f} (replicates along x are correlated within runs)")


if __name__ == "__main__":
    main()
