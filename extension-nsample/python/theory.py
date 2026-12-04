"""Single-site (marginal) theory for a sample of nS standard and nI inverted
chromosomes at position x inside a polymorphic inversion.

At a single site the genealogy is a two-deme structured coalescent:
  * arrangement I has relative size p, S has relative size 1-p
  * going back in time a lineage switches arrangement through gene flux:
        S -> I at rate a = M p,   I -> S at rate b = M (1-p),
    with M(x) = c rho phi(x) / 2   (time in 2N generations).
In generations, M/2N = c r phi(x) =: m(x) is the total per-generation flux rate
of a site; it does not depend on p.
The scaled flux number is Lambda = p (1-p) M (same in both directions).

Everything here is exact for the single-site model.
"""
import numpy as np
from math import comb


# ------------------------------------------------------------------ tracts
def phi(x, model="fixed", ell=0.3):
    x = np.asarray(x, float)
    if model == "fixed":
        lo = np.maximum(0.0, x - ell)
        hi = np.minimum(x, 1.0 - ell)
        return np.maximum(0.0, hi - lo) / (1.0 - ell)
    if model == "dco":
        return 2 * x * (1 - x)
    if model == "gc":
        return ell * (1 - np.exp(-x / ell))
    raise ValueError(model)


def M_of_x(x, rho, c, model="fixed", ell=0.3):
    return 0.5 * c * rho * phi(x, model, ell)


# ------------------------------------------------------------------ pairs
def pair_times(p, M):
    """Expected pairwise coalescence times (units 2N generations).

    E[T_SI] = 1 + 1/M
    E[T_SS] = (1 - p + 2 p (1-p) + 2 Lambda) / (1 + 2 Lambda)
    E[T_II] = (    p + 2 p (1-p) + 2 Lambda) / (1 + 2 Lambda)
    """
    M = np.asarray(M, float)
    s = 1 - p
    L = p * s * M
    TSI = 1 + 1 / M
    TSS = (s + 2 * p * s + 2 * L) / (1 + 2 * L)
    TII = (p + 2 * p * s + 2 * L) / (1 + 2 * L)
    return TSS, TII, TSI


def fst_hudson(p, M):
    TSS, TII, TSI = pair_times(p, M)
    return 1 - 0.5 * (TSS + TII) / TSI


def G_pooled(p, M):
    """Differentiation that controls long-range LD in a pooled sample
    (fraction p inverted):  G = p(1-p) E[delta^2] / E[H_T]
    with E[delta^2] ~ theta (T_SI - (T_SS+T_II)/2) and
    E[H_T] ~ theta (p^2 T_II + (1-p)^2 T_SS + 2p(1-p) T_SI) / 2."""
    TSS, TII, TSI = pair_times(p, M)
    s = 1 - p
    num = 2 * p * s * (TSI - 0.5 * (TSS + TII))
    den = p * p * TII + s * s * TSS + 2 * p * s * TSI
    return num / den


# ------------------------------------------------------------------ n samples
def tmrca_and_length(nS, nI, p, M):
    """E[TMRCA] and E[total branch length] by first-step analysis on the
    numbers (kS, kI) of lineages in each arrangement."""
    s = 1 - p
    a, b = M * p, M * s
    n = nS + nI
    ET, EL = {}, {}
    for K in range(1, n + 1):
        states = [(k, K - k) for k in range(K + 1)]
        if K == 1:
            for st in states:
                ET[st] = 0.0
                EL[st] = 0.0
            continue
        idx = {st: i for i, st in enumerate(states)}
        A = np.zeros((K + 1, K + 1))
        rT = np.zeros(K + 1)
        rL = np.zeros(K + 1)
        for st, i in idx.items():
            kS, kI = st
            cS = comb(kS, 2) / s
            cI = comb(kI, 2) / p
            fS = kS * a
            fI = kI * b
            tot = cS + cI + fS + fI
            A[i, i] = tot
            rT[i] = 1.0
            rL[i] = float(K)
            if kS:
                A[i, idx[(kS - 1, kI + 1)]] -= fS
            if kI:
                A[i, idx[(kS + 1, kI - 1)]] -= fI
            if kS >= 2:
                rT[i] += cS * ET[(kS - 1, kI)]
                rL[i] += cS * EL[(kS - 1, kI)]
            if kI >= 2:
                rT[i] += cI * ET[(kS, kI - 1)]
                rL[i] += cI * EL[(kS, kI - 1)]
        sol_T = np.linalg.solve(A, rT)
        sol_L = np.linalg.solve(A, rL)
        for st, i in idx.items():
            ET[st] = sol_T[i]
            EL[st] = sol_L[i]
    return ET[(nS, nI)], EL[(nS, nI)]


def p_no_escape(n, Lam):
    """Probability that none of n lineages sampled in one arrangement leaves
    it (by flux) before they have all coalesced:  prod_{j=1}^{n-1} j/(j+2 Lambda).
    Holds for either arrangement with the same Lambda = p(1-p)M."""
    j = np.arange(1, n)
    return float(np.prod(j / (j + 2 * Lam)))


def p_monophyly(nS, nI, p, M, reciprocal=False):
    """Exact probability that the S sample forms a clade at the site
    (reciprocal=True: both S and I samples form clades).

    State (aS, aI, bS, bI): lineages carrying only S-sample material (a) or
    only I-sample material (b), by current arrangement. The S clade fails as
    soon as an a- and a b-lineage coalesce while more than one a-lineage is
    left (reciprocal: or more than one b-lineage)."""
    s = 1 - p
    fl = {0: M * p, 1: M * s}       # flux rate of a lineage in S (0) / I (1)
    sz = {0: s, 1: p}
    memo = {}

    def done(A, B):
        return A == 1 and (B <= 1 or not reciprocal)

    def solve_level(A, B):
        # all states with aS+aI = A, bS+bI = B are coupled by flux
        states = [(aS, A - aS, bS, B - bS) for aS in range(A + 1) for bS in range(B + 1)]
        idx = {st: i for i, st in enumerate(states)}
        N = len(states)
        Mtx = np.zeros((N, N))
        rhs = np.zeros(N)
        for st, i in idx.items():
            aS, aI, bS, bI = st
            tot = 0.0
            for ctx, (na, nb) in ((0, (aS, bS)), (1, (aI, bI))):
                r = 1 / sz[ctx]
                caa, cbb, cab = comb(na, 2) * r, comb(nb, 2) * r, na * nb * r
                tot += caa + cbb + cab
                if caa:
                    nxt = (aS - 1, aI, bS, bI) if ctx == 0 else (aS, aI - 1, bS, bI)
                    rhs[i] += caa * value(nxt)
                if cbb:
                    nxt = (aS, aI, bS - 1, bI) if ctx == 0 else (aS, aI, bS, bI - 1)
                    rhs[i] += cbb * value(nxt)
                if cab:
                    # a and b merge: fails unless the clade(s) are already complete
                    ok = A == 1 and (not reciprocal or B == 1)
                    rhs[i] += cab * (1.0 if ok else 0.0)
                f = fl[ctx]
                if na:
                    tot += na * f
                    nxt = (aS - 1, aI + 1, bS, bI) if ctx == 0 else (aS + 1, aI - 1, bS, bI)
                    Mtx[i, idx[nxt]] -= na * f
                if nb:
                    tot += nb * f
                    nxt = (aS, aI, bS - 1, bI + 1) if ctx == 0 else (aS, aI, bS + 1, bI - 1)
                    Mtx[i, idx[nxt]] -= nb * f
            Mtx[i, i] += tot
        sol = np.linalg.solve(Mtx, rhs)
        for st, i in idx.items():
            memo[st] = sol[i]

    def value(st):
        aS, aI, bS, bI = st
        A, B = aS + aI, bS + bI
        if done(A, B):
            return 1.0
        if st not in memo:
            solve_level(A, B)
        return memo[st]

    return value((nS, 0, 0, nI))


# ------------------------------------------------------------------ two loci
def phi2(x, y, model="fixed", ell=0.3):
    """Probability that one flux tract covers both x and y (x <= y)."""
    x, y = min(x, y), max(x, y)
    if model == "fixed":
        return max(0.0, min(x, 1 - ell) - max(0.0, y - ell)) / (1 - ell)
    if model == "dco":
        return 2 * x * (1 - y)
    if model == "gc":
        return ell * (1 - np.exp(-x / ell)) * np.exp(-(y - x) / ell)
    raise ValueError(model)


def two_locus_moments(ctx0, x, y, p, rho, c, model="fixed", ell=0.3):
    """Exact two-locus ARG (no SMC approximation) for two sampled
    chromosomes with arrangements ctx0 = (c1, c2), 0 = S, 1 = I.
    Returns E[T_x], E[T_y], E[T_x T_y], E[T_x^2], E[T_y^2]
    (pairwise coalescence times at sites x and y).

    Lineages carry material at A (site x) and/or B (site y). Events:
    coalescence of two lineages in the same arrangement (rate 1/p or 1/(1-p));
    homokaryotypic recombination splitting an AB lineage (rate
    (rho/2) w_c |y-x|, w_I = p, w_S = 1-p); flux moving A and/or B to the
    other arrangement (rates (c rho/2) q_c times phi(x,y), phi(x)-phi(x,y),
    phi(y)-phi(x,y), q_S = p, q_I = 1-p)."""
    s = 1 - p
    sz = {0: s, 1: p}
    f = {0: 0.5 * c * rho * p, 1: 0.5 * c * rho * s}
    h = {0: 0.5 * rho * s, 1: 0.5 * rho * p}
    d = abs(y - x)
    pxy = phi2(x, y, model, ell)
    px, py = float(phi(x, model, ell)), float(phi(y, model, ell))

    def norm(lins, cA, cB):
        return (tuple(sorted(lins)), cA, cB)

    def transitions(st):
        lins, cA, cB = st
        lins = list(lins)
        out = []
        n = len(lins)
        for i in range(n):
            for j in range(i + 1, n):
                (a1, b1, k1), (a2, b2, k2) = lins[i], lins[j]
                if k1 != k2:
                    continue
                na, nb = a1 or a2, b1 or b2
                nA = cA or (a1 and a2)
                nB = cB or (b1 and b2)
                rest = [l for t, l in enumerate(lins) if t not in (i, j)]
                new = (0 if nA else na, 0 if nB else nb, k1)
                rest = [(0 if nA else l[0], 0 if nB else l[1], l[2]) for l in rest]
                rest.append(new)
                rest = [l for l in rest if l[0] or l[1]]
                out.append((1 / sz[k1], norm(rest, nA, nB)))
        for i, (a, b, k) in enumerate(lins):
            rest = lins[:i] + lins[i + 1:]
            o = 1 - k
            if a and b:
                if d > 0:
                    out.append((h[k] * d, norm(rest + [(1, 0, k), (0, 1, k)], cA, cB)))
                out.append((f[k] * pxy, norm(rest + [(1, 1, o)], cA, cB)))
                if px - pxy > 0:
                    out.append((f[k] * (px - pxy), norm(rest + [(1, 0, o), (0, 1, k)], cA, cB)))
                if py - pxy > 0:
                    out.append((f[k] * (py - pxy), norm(rest + [(0, 1, o), (1, 0, k)], cA, cB)))
            elif a:
                out.append((f[k] * px, norm(rest + [(1, 0, o)], cA, cB)))
            elif b:
                out.append((f[k] * py, norm(rest + [(0, 1, o)], cA, cB)))
        return out

    start = norm([(1, 1, ctx0[0]), (1, 1, ctx0[1])], False, False)
    # enumerate states
    seen, stack, order = {start}, [start], []
    while stack:
        st = stack.pop()
        order.append(st)
        if st[1] and st[2]:
            continue
        for _, nx in transitions(st):
            if nx not in seen:
                seen.add(nx)
                stack.append(nx)
    idx = {st: i for i, st in enumerate(order)}
    N = len(order)
    Q = np.zeros((N, N))
    lam = np.zeros(N)
    for st, i in idx.items():
        if st[1] and st[2]:
            continue
        for r, nx in transitions(st):
            if nx == st:
                continue
            Q[i, idx[nx]] += r
            lam[i] += r
    activeA = np.array([not st[1] for st in order], float)
    activeB = np.array([not st[2] for st in order], float)
    A = np.diag(lam) - Q
    absorbing = lam == 0
    A[absorbing, :] = 0
    A[absorbing, absorbing] = 1
    # first moments of remaining times: lam u = activeA + Q u
    u = np.linalg.solve(A, np.where(absorbing, 0, activeA))
    v = np.linalg.solve(A, np.where(absorbing, 0, activeB))
    # second moments: E[R_A R_B]: lam w = (activeA*v + activeB*u) + Q w
    # (from E[tau^2]=2/lam^2 and cross terms; valid also when one is stopped)
    w = np.linalg.solve(A, np.where(absorbing, 0, activeA * v + activeB * u))
    uu = np.linalg.solve(A, np.where(absorbing, 0, 2 * activeA * u))
    vv = np.linalg.solve(A, np.where(absorbing, 0, 2 * activeB * v))
    i0 = idx[start]
    return u[i0], v[i0], w[i0], uu[i0], vv[i0]


def two_locus_corr(ctx0, x, y, p, rho, c, model="fixed", ell=0.3):
    ex, ey, exy, exx, eyy = two_locus_moments(ctx0, x, y, p, rho, c, model, ell)
    return (exy - ex * ey) / np.sqrt((exx - ex ** 2) * (eyy - ey ** 2))


def corr_SI_approx(x, y, p, rho, model="fixed", ell=0.3):
    """Approximate correlation of the S-I pairwise coalescence times at
    sites x and y (weak flux, Marshall-Olkin form):

        Corr ~ J / (phi(x) + phi(y) - J),
        J    = phi(x,y) * [ p * l_S + (1-p) * l_I ],
        l_S  = 1 / (1 + rho (1-p)^2 d / 2),   l_I = 1 / (1 + rho p^2 d / 2).

    l_c is the fraction of time the two sites sit on the same chromosome of
    arrangement c (split by homokaryotypic recombination at rate
    rho/2 * (size of c) * d, rejoined by coalescence at rate 1/(size of c)).
    p * l_S + (1-p) * l_I weights by which lineage the flux event hits."""
    d = abs(y - x)
    lS = 1 / (1 + rho * (1 - p) ** 2 * d / 2)
    lI = 1 / (1 + rho * p ** 2 * d / 2)
    J = phi2(x, y, model, ell) * (p * lS + (1 - p) * lI)
    return J / (float(phi(x, model, ell)) + float(phi(y, model, ell)) - J)
