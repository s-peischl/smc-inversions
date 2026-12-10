// smcinv.cpp -- sequential Markovian coalescent (SMC) for a polymorphic
// inversion, for an arbitrary sample of nS standard and nI inverted
// chromosomes.
//
// EXTENSION of the algorithm in
//   Peischl, Koch, Guerrero & Kirkpatrick (2013) A sequential coalescent
//   algorithm for chromosomal inversions. Heredity 111:200-209.
//   doi:10.1038/hdy.2013.38
// The original two-sample program of that paper is in the parent directory
// of this repository and is not modified. This file is a new, general-n
// implementation written in 2026; it is not the code used in the paper.
// STATUS: early-stage, not yet thoroughly tested. Validated against exact
// theory only for the parameter sets in python/validate.py.
//
// ===================================================================
// ANNOTATED WALK-THROUGH (paper section "SMC with inversions")
// ===================================================================
// Paper step                          | where it happens in this file
// ------------------------------------+------------------------------------
// eq. (1)-(2): rates of coalescence   | Sim::Sim (fS, fI, hS, hI),
//   and gene flux at site x           |   coalScale(), flux(), Tract::phi()
// step 1: choose x0, x1               | Params::x0, x1 (--x0, --x1)
// step 2: tree at x0 with its flux    | Sim::initialTree()
//   history                           |
// step 3: distance to the next        | Sim::run(): Wtot, dx
//   homokaryotypic recombination,     |
//   eq. (3)                           |
// step 4: a flux tract ends (b2)      | Sim::run(): bmin / "right end" branch
//   before x + dx -> update the tree  |
// step 5: place the recombination on  | Sim::run(): "pick location" loop
//   the tree (prop. to branch length) |
// step 6: erase the older part of the | floatSim() + reattach()
//   branch, re-attach the lineage     |
// NEW (this extension):               |
//   n samples, any p                  | Node/Switch tree instead of 2 paths
//   flux tracts starting inside the   | Sim::run(): isLeft (--left 1)
//     region ("left ends")            |
//   SMC' re-attachment                | floatSim(): candidate u (--smcp 1)
//   three tract models                | struct Tract
//   ms / Newick output                | main()
//   frequency trajectory p(t), origin | struct Traj; rates are read at the
//     of the inversion (age)          |   current time t everywhere
// ===================================================================
//
// Model (paper notation; time in units of 2N generations)
//   p        frequency of the inverted arrangement; constant, or a given
//            trajectory p(t) with an optional origin (struct Traj, --traj)
//   rho      4Nr, map length of the inverted region in homokaryotypes
//   c        gene-flux coefficient (flux in heterokaryotypes / rho)
//   x        position inside the inversion, breakpoints at 0 and 1
//   phi(x)   probability that a flux tract covers x
// Per pair of lineages in the same arrangement, coalescence rate 1/p (I)
// or 1/(1-p) (S). Per lineage, flux moves the lineage at x to the other
// arrangement at rate (c rho/2)(1-p) phi(x) (I->S) or (c rho/2) p phi(x)
// (S->I). Homokaryotypic recombination happens at rate (rho/2) p per unit
// of I-branch and (rho/2)(1-p) per unit of S-branch.
//
// Mapping to the original program (p = 1/2 hard-wired there):
//   original `rho`   = rho/2  (i.e. rho = 2 * original rho)
//   original `r_het` = c
//   original d_r_length = tract length ell of the "fixed" tract model.
//
// Each flux event is a tract (b1,b2). In the SMC we only need, for every
// flux event recorded on the tree, its right end b2: when the scan along
// the chromosome reaches b2 the lineage reverts to its old arrangement
// above the event time and is re-attached ("right end", as in the paper).
// With --left 1 (default) we also add the left ends b1 > x0 of new tracts
// as we scan: these are the flux events that start inside the region and
// are ignored by the 2013 algorithm. Including them removes the bias of the
// marginal genealogy that the paper notes when phi(x) varies along the
// inversion (see README). --left 0 reproduces the 2013 scheme.
//
// With --smcp 1 (default) the re-attachment follows SMC' (Marjoram & Wall
// 2006): the floating lineage may coalesce back onto its own old branch.
// This matters much more with an inversion than without one: a lineage that
// is alone in its arrangement re-coalesces with its own branch quickly, so
// most recombination events leave the between-arrangement tree unchanged.
// The plain SMC (--smcp 0, as in 2013) erases this and underestimates the
// correlation of genealogies along the inversion by a factor 2-4.
// Use --left 1 --smcp 1 together; --left 0 --smcp 1 is strongly biased.
//
// Build:  make            (C++17, no external libraries)
// Usage:  ./smcinv --help

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

static const double INF = std::numeric_limits<double>::infinity();

// Throughout: time runs backwards from the sample (t = 0) in units of 2N
// generations; position x runs along the inversion from 0 to 1.

// ---------------------------------------------------------------- RNG
struct RNG {
    std::mt19937_64 g;
    std::uniform_real_distribution<double> u{0.0, 1.0};
    explicit RNG(unsigned long long s) : g(s) {}
    double unif() { return u(g); }
    double expo(double rate) {  // Exp(rate); INF if rate == 0
        if (rate <= 0) return INF;
        return -std::log1p(-unif()) / rate;
    }
    int pick(int n) { return std::min(n - 1, (int)(unif() * n)); }
    long poisson(double mean) {
        if (mean <= 0) return 0;
        std::poisson_distribution<long> d(mean);
        return d(g);
    }
};

// ---------------------------------------------------------------- tracts
// A gene-flux event moves the interval (b1, b2) between arrangements. The
// algorithm needs four things from a tract model:
//   phi(x)          P(a random tract covers x)          -> rate of flux at x
//   g1(x)           density of left ends b1 at x        -> tracts starting at x
//   b2Cover(x)      right end, given the tract covers x -> when it stops
//   b2Start(x)      right end, given it starts at x       affecting the scan
// Models:
// fixed : tract of length ell, left end uniform on [0, 1-ell]  (2013 code)
// dco   : two crossover points uniform on (0,1)                (phi = 2x(1-x))
// gc    : gene conversion, start uniform on (0,1), length Exp(mean ell)
struct Tract {
    enum Type { FIXED, DCO, GC } type = FIXED;
    double ell = 0.3;

    double phi(double x) const {
        switch (type) {
            case FIXED: {
                double lo = std::max(0.0, x - ell), hi = std::min(x, 1.0 - ell);
                return std::max(0.0, hi - lo) / (1.0 - ell);
            }
            case DCO: return 2.0 * x * (1.0 - x);
            case GC: return ell * (1.0 - std::exp(-x / ell));
        }
        return 0;
    }
    // density of left ends b1 at x (rate of new tracts starting at x)
    double g1(double x) const {
        switch (type) {
            case FIXED: return x < 1.0 - ell ? 1.0 / (1.0 - ell) : 0.0;
            case DCO: return 2.0 * (1.0 - x);
            case GC: return 1.0;
        }
        return 0;
    }
    // right end b2 of a tract, given that it covers x
    double b2Cover(double x, RNG& r) const {
        switch (type) {
            case FIXED: {
                double lo = std::max(0.0, x - ell), hi = std::min(x, 1.0 - ell);
                return lo + (hi - lo) * r.unif() + ell;
            }
            case DCO: return x + (1.0 - x) * r.unif();
            case GC: return std::min(1.0, x + r.expo(1.0 / ell));  // memoryless
        }
        return 1;
    }
    // right end b2 of a tract whose left end is at x
    double b2Start(double x, RNG& r) const {
        switch (type) {
            case FIXED: return x + ell;
            case DCO: return x + (1.0 - x) * r.unif();
            case GC: return std::min(1.0, x + r.expo(1.0 / ell));
        }
        return 1;
    }
};

// ---------------------------------------------------------------- trajectory
// Frequency p(t) of the inverted arrangement, t = time back from sampling
// (units of 2N generations). Piecewise constant: p(t) = p[k] on
// [t[k], t[k+1]), the last value extends to the origin (or for ever).
// The trajectory is given and fixed (no feedback from the genealogy), as in
// the structured-coalescent treatment of sweeps (Kaplan et al. 1989; mssel,
// msms). Every change point is a breakpoint at which the rates change.
// Origin: at t = origin the inversion did not yet exist (p = 0 above it).
//   single : the inversion arose once; I lineages still present at the
//            origin coalesce there, and the founder lineage becomes S.
//   many   : the inversion was introduced on many chromosomes at once (as in
//            SLiM runs that start the inversion at a given frequency);
//            every I lineage present at the origin becomes S there.
// A switch caused by the origin is stored with b2 = ORIGIN_B2 (beyond the
// region): it holds for every position, so it never reverts in the scan.
static const double ORIGIN_B2 = 2.0;
struct Traj {
    std::vector<double> t{0.0}, p{0.5};
    double origin = INF;
    bool single = true;
    double at(double tau) const {
        if (tau >= origin) return 0.0;
        size_t k = std::upper_bound(t.begin(), t.end(), tau) - t.begin();
        return p[k ? k - 1 : 0];
    }
    // next time > tau at which p(t) changes (INF if none)
    double next(double tau) const {
        size_t k = std::upper_bound(t.begin(), t.end(), tau) - t.begin();
        double nb = k < t.size() ? t[k] : INF;
        if (tau < origin) nb = std::min(nb, origin);
        return nb;
    }
};

// ---------------------------------------------------------------- params
struct Params {
    int nS = 1, nI = 1;
    double p = 0.5, rho = 10000, c = 2e-4;
    Traj traj;
    Tract tract;
    double x0 = 1e-4, x1 = 0.9999;
    bool left = true;
    bool smcp = true;     // SMC' (true) or SMC (false)
    double theta = 0;     // 4N mu for the whole inverted region (ms mode)
    int reps = 100;
    unsigned long long seed = 1;
    std::string out = "grid";  // grid | trees | ms | segs
    double grid = 0.005;
};

// ---------------------------------------------------------------- tree
// The 2013 code stored two lineage paths (class Lineages) and a list of
// pending flux right ends (class RecEvents). With n samples we store a
// binary tree instead; the flux history lives on the branches.
// Context 0 = S (standard), 1 = I (inverted).
// Every node owns the edge above it. A Switch on that edge is a flux event:
// at time t the lineage changes arrangement (going back in time) and the
// tract carrying the site ends at position b2.
// The root owns the lineage above the root, known up to time `horizon`;
// beyond it the root lineage is simulated afresh when needed.
struct Switch { double t, b2; };
struct Node {
    double time = 0;
    int parent = -1;
    int child[2] = {-1, -1};
    int ctx = 0;  // context at the bottom of the edge
    std::vector<Switch> sw;
    bool alive = false;
};

struct Sim {
    Params P;
    RNG rng;
    std::vector<Node> nd;
    std::vector<int> freeSlots;
    int n = 0, root = -1;
    double horizon = 0;
    double dOrig = 0;        // forced coalescences at the origin happen in (origin-dOrig, origin)

    // Rates (paper eqs. 1-3), per lineage and per unit time, p = p(t):
    //   flux S->I : (c rho/2) * p     * phi(x)   (partner is I with prob. p)
    //   flux I->S : (c rho/2) * (1-p) * phi(x)
    //   homokaryotypic recombination, per unit of x:
    //     on an S branch (rho/2)(1-p), on an I branch (rho/2) p
    //   coalescence of two lineages in S: 1/(1-p); in I: 1/p
    explicit Sim(const Params& p) : P(p), rng(p.seed) {
        n = P.nS + P.nI;
        dOrig = 1e-9 * std::max(1.0, P.traj.origin < INF ? P.traj.origin : 1.0);
    }
    double coalScale(int c, double t) const { double q = P.traj.at(t); return c ? q : 1.0 - q; }   // relative size
    double flux(int c, double t) const { double q = P.traj.at(t); return c ? 0.5 * P.c * P.rho * (1.0 - q) : 0.5 * P.c * P.rho * q; }
    double homo(int c, double t) const { double q = P.traj.at(t); return c ? 0.5 * P.rho * q : 0.5 * P.rho * (1.0 - q); }
    // per-unit-x event weight on a branch in context c at time t: (a)+(c) of run()
    double wRate(int c, double t, double g1x) const { return homo(c, t) + flux(c, t) * g1x; }
    // integral of wRate over branch time [a,b) in context c (p(t) piecewise constant)
    double wInt(double a, double b, int c, double g1x) const {
        double tot = 0, lo = a;
        while (lo < b) {
            double nb = std::min(b, P.traj.next(lo));
            tot += (nb - lo) * wRate(c, lo, g1x);
            lo = nb;
        }
        return tot;
    }

    int newNode() {
        int i;
        if (!freeSlots.empty()) { i = freeSlots.back(); freeSlots.pop_back(); nd[i] = Node(); }
        else { i = (int)nd.size(); nd.emplace_back(); }
        nd[i].alive = true;
        return i;
    }
    void freeNode(int i) { nd[i].alive = false; nd[i].sw.clear(); freeSlots.push_back(i); }

    // upper end of node i's edge (root: horizon)
    double topOf(int i) const { return nd[i].parent >= 0 ? nd[nd[i].parent].time : horizon; }

    int ctxAt(int i, double t) const {  // context of lineage i at time t (on its edge)
        int c = nd[i].ctx;
        for (const Switch& s : nd[i].sw) { if (s.t <= t) c ^= 1; else break; }
        return c;
    }

    // ---------------------------------------------- initial tree at x
    // STEP 2. Standard structured coalescent at the first site: lineages
    // coalesce within their arrangement and switch arrangement by flux.
    // Every switch is stored on the branch together with the right end b2
    // of its tract (drawn given that the tract covers x).
    void initialTree(double x) {
        nd.clear(); freeSlots.clear();
        std::vector<int> act; std::vector<int> cur;
        for (int i = 0; i < n; ++i) {
            int k = newNode();
            nd[k].time = 0; nd[k].ctx = (i < P.nS) ? 0 : 1;
            act.push_back(k); cur.push_back(nd[k].ctx);
        }
        double t = 0, ph = P.tract.phi(x);
        // merge two active lineages of context c at time tc
        auto coalesce = [&](int c, double tc) {
            std::vector<int> idx;
            for (size_t j = 0; j < act.size(); ++j) if (cur[j] == c) idx.push_back((int)j);
            int a = rng.pick((int)idx.size()), b = rng.pick((int)idx.size() - 1); if (b >= a) ++b;
            int ja = idx[a], jb = idx[b];
            int m = newNode(); nd[m].time = tc; nd[m].ctx = c;
            nd[m].child[0] = act[ja]; nd[m].child[1] = act[jb];
            nd[act[ja]].parent = m; nd[act[jb]].parent = m;
            if (ja < jb) std::swap(ja, jb);
            act.erase(act.begin() + ja); cur.erase(cur.begin() + ja);
            act.erase(act.begin() + jb); cur.erase(cur.begin() + jb);
            act.push_back(m); cur.push_back(c);
        };
        while (act.size() > 1) {
            int k[2] = {0, 0};
            for (int c : cur) k[c]++;
            double rc[2], rm[2];
            for (int c = 0; c < 2; ++c) {
                rc[c] = k[c] > 1 ? 0.5 * k[c] * (k[c] - 1) / coalScale(c, t) : 0.0;
                rm[c] = k[c] * flux(c, t) * ph;
            }
            double tot = rc[0] + rc[1] + rm[0] + rm[1];
            double tb = P.traj.next(t);
            if (tot <= 0 && tb == INF) throw std::runtime_error("no coalescence possible (phi=0 and mixed sample?)");
            double dt = rng.expo(tot);
            if (t + dt >= tb) {  // rates change at tb: restart there (memoryless)
                t = tb;
                if (t == P.traj.origin) {
                    // origin of the inversion: I lineages coalesce (single) and
                    // the remaining ones become S
                    int kI = 0; for (int c : cur) kI += c;
                    if (P.traj.single && kI > 1) {
                        std::vector<double> ts(kI - 1);
                        for (auto& q : ts) q = t - dOrig * rng.unif();
                        std::sort(ts.begin(), ts.end());
                        for (double q : ts) coalesce(1, q);
                    }
                    for (size_t j = 0; j < act.size(); ++j)
                        if (cur[j] == 1) { nd[act[j]].sw.push_back({t, ORIGIN_B2}); cur[j] = 0; }
                }
                continue;
            }
            t += dt;
            double u = rng.unif() * tot;
            int ev; for (ev = 0; ev < 3; ++ev) { double r = ev < 2 ? rc[ev] : rm[ev - 2]; if (u < r) break; u -= r; }
            if (ev < 2) {  // coalescence in context ev
                coalesce(ev, t);
            } else {       // flux event on a lineage of context ev-2
                int c = ev - 2; std::vector<int> idx;
                for (size_t j = 0; j < act.size(); ++j) if (cur[j] == c) idx.push_back((int)j);
                int j = idx[rng.pick((int)idx.size())];
                nd[act[j]].sw.push_back({t, P.tract.b2Cover(x, rng)});
                cur[j] ^= 1;
            }
        }
        root = act[0]; horizon = nd[root].time;
    }

    // ---------------------------------------------- detach / attach
    // STEP 6, part 1 (pruning). Cut the edge above u at time t (keep switches
    // with s.t < t: the flux history above the cut is erased, as in the
    // paper), remove u's parent node and return the context of u below t.
    int detach(int u, double t) {
        auto& s = nd[u].sw;
        s.erase(std::remove_if(s.begin(), s.end(), [t](const Switch& w) { return w.t >= t; }), s.end());
        int cf = ctxAt(u, t);
        int Pn = nd[u].parent;
        int v = nd[Pn].child[0] == u ? nd[Pn].child[1] : nd[Pn].child[0];
        // v's edge now continues through P's edge
        nd[v].sw.insert(nd[v].sw.end(), nd[Pn].sw.begin(), nd[Pn].sw.end());
        int G = nd[Pn].parent;
        nd[v].parent = G;
        if (G < 0) root = v;
        else { if (nd[G].child[0] == Pn) nd[G].child[0] = v; else nd[G].child[1] = v; }
        freeNode(Pn);
        nd[u].parent = -1;
        return cf;
    }

    int ctxBelow(int i, double t) const {  // context just below time t
        int c = nd[i].ctx;
        for (const Switch& s : nd[i].sw) { if (s.t < t) c ^= 1; else break; }
        return c;
    }

    // STEP 6, part 2 (re-attachment). This is the generalisation of the three
    // "while (mrca == 0)" loops of the 2013 main.cpp ("flux only in lineage
    // 1", "only in lineage 2", "in both"): with n lineages we simply count, at
    // each time, the branches in the floating lineage's arrangement.
    // Floating lineage: the edge above u is cut at time t0; the lineage above
    // the cut starts in context c0 (fsw may already hold a switch at t0).
    // Simulates flux on it (and on the root lineage beyond the horizon) on
    // the intact tree until it coalesces. Returns target node and time.
    // SMC  (--smcp 0): u's own old branch above t0 is not a target.
    // SMC' (--smcp 1): it is (Marjoram & Wall 2006); rejoining it leaves the
    //                  tree unchanged.
    // Only the root lineage's history above the root is modified here.
    std::pair<int, double> floatSim(int u, double t0, int c0, double x, std::vector<Switch>& fsw, int& cEnd) {
        double tau = t0, ph = P.tract.phi(x);
        int c = c0;
        std::vector<int> cand;
        while (true) {
            // Lineages present at tau in context c, and the next breakpoint
            // tb at which that set can change (a node, or a flux switch on
            // another branch). Rates are constant up to tb, so we draw an
            // exponential waiting time and discard it if it passes tb.
            cand.clear();
            double tb = INF;
            for (int i = 0; i < (int)nd.size(); ++i) {
                if (!nd[i].alive || (nd[i].parent < 0 && i != root)) continue;
                // SMC' vs SMC: may the floating lineage rejoin its own old
                // branch? With an inversion this matters a lot.
                if (i == u && !P.smcp) continue;
                double lo = nd[i].time, hi = (i == root) ? INF : nd[nd[i].parent].time;
                if (lo > tau) { tb = std::min(tb, lo); continue; }
                if (tau >= hi) continue;
                if (hi < tb) tb = hi;
                for (const Switch& s : nd[i].sw) if (s.t > tau) { tb = std::min(tb, s.t); break; }
                if (ctxAt(i, tau) == c) cand.push_back(i);
            }
            // Above the horizon the root lineage's arrangement history is not
            // yet known; it is simulated here alongside the floating lineage
            // (the 2013 code did this with age1/age2).
            bool fresh = (tau >= horizon) && (tau >= nd[root].time);
            if (tau < horizon) tb = std::min(tb, horizon);
            tb = std::min(tb, P.traj.next(tau));   // p(t) changes
            int cr = fresh ? ctxAt(root, tau) : 0;
            double rCoal = cand.empty() ? 0.0 : cand.size() / coalScale(c, tau);
            double rFl = flux(c, tau) * ph;
            double rRoot = fresh ? flux(cr, tau) * ph : 0.0;
            double tot = rCoal + rFl + rRoot;
            double dt = rng.expo(tot);
            if (tau + dt >= tb) {
                if (tb == INF) throw std::runtime_error("floating lineage cannot coalesce (phi(x)=0?)");
                tau = tb;
                if (fresh) horizon = std::max(horizon, tau);
                if (tau == P.traj.origin) {
                    // origin: the root lineage (if simulated here) becomes S
                    if (fresh && cr == 1) nd[root].sw.push_back({tau, ORIGIN_B2});
                    if (c == 1) {
                        if (P.traj.single) {
                            // coalesce with the I branch that carries the founder
                            // (its lower node may itself be a forced coalescence just below tau)
                            int w = -1; double wlo = 0;
                            for (int i = 0; i < (int)nd.size() && w < 0; ++i) {
                                if (!nd[i].alive || (nd[i].parent < 0 && i != root)) continue;
                                if (i == u && !P.smcp) continue;
                                double lo = nd[i].time, hi = (i == root) ? INF : nd[nd[i].parent].time;
                                if (lo < tau && tau <= hi && ctxBelow(i, tau) == 1) { w = i; wlo = std::max(lo, tau - dOrig); }
                            }
                            if (w >= 0) { cEnd = 1; return {w, wlo + (tau - wlo) * rng.unif()}; }
                        }
                        fsw.push_back({tau, ORIGIN_B2});   // founder (or one of many)
                        c = 0;
                    }
                }
                continue;
            }
            tau += dt;
            if (fresh) horizon = tau;
            double v = rng.unif() * tot;
            if (v < rCoal) {
                cEnd = c;
                return {cand[rng.pick((int)cand.size())], tau};
            } else if (v < rCoal + rFl) {
                fsw.push_back({tau, P.tract.b2Cover(x, rng)});
                c ^= 1;
            } else {
                nd[root].sw.push_back({tau, P.tract.b2Cover(x, rng)});
            }
        }
    }

    // Re-attach the floating lineage from u (cut at t0) at node w, time T.
    void reattach(int u, double t0, int w, double T, int c, const std::vector<Switch>& fsw) {
        if (w == u) {  // SMC': rejoins its own old branch, topology unchanged
            auto& s = nd[u].sw;
            std::vector<Switch> ns;
            for (const Switch& q : s) if (q.t < t0) ns.push_back(q);
            ns.insert(ns.end(), fsw.begin(), fsw.end());
            for (const Switch& q : s) if (q.t > T) ns.push_back(q);
            s.swap(ns);
            return;
        }
        int Pn = nd[u].parent;
        int v = nd[Pn].child[0] == u ? nd[Pn].child[1] : nd[Pn].child[0];
        detach(u, t0);
        if (w == Pn) w = v;   // P's edge has been merged into v's
        attach(u, w, T, c, fsw);
    }

    void attach(int u, int w, double T, int c, const std::vector<Switch>& fsw) {
        int R = newNode();
        nd[R].time = T; nd[R].ctx = c;
        // split w's edge at T
        auto& s = nd[w].sw;
        auto it = std::find_if(s.begin(), s.end(), [T](const Switch& q) { return q.t > T; });
        nd[R].sw.assign(it, s.end());
        s.erase(it, s.end());
        int Q = nd[w].parent;
        nd[R].parent = Q;
        if (Q < 0) root = R;
        else { if (nd[Q].child[0] == w) nd[Q].child[0] = R; else nd[Q].child[1] = R; }
        nd[R].child[0] = w; nd[R].child[1] = u;
        nd[w].parent = R; nd[u].parent = R;
        nd[u].sw.insert(nd[u].sw.end(), fsw.begin(), fsw.end());
    }

    // ---------------------------------------------- tree statistics
    double totalLength() const {
        double L = 0;
        for (int i = 0; i < (int)nd.size(); ++i)
            if (nd[i].alive && nd[i].parent >= 0) L += nd[nd[i].parent].time - nd[i].time;
        return L;
    }
    double mrcaTime(int a, int b) const {
        // walk up from a marking ancestors
        static thread_local std::vector<int> mark;
        mark.assign(nd.size(), 0);
        for (int i = a; i >= 0; i = nd[i].parent) mark[i] = 1;
        for (int i = b; i >= 0; i = nd[i].parent) if (mark[i]) return nd[i].time;
        return INF;
    }
    // number of leaves of each class below each node
    void leafCounts(std::vector<int>& cS, std::vector<int>& cI) const {
        cS.assign(nd.size(), 0); cI.assign(nd.size(), 0);
        for (int l = 0; l < n; ++l)
            for (int i = l; i >= 0; i = nd[i].parent) { if (l < P.nS) cS[i]++; else cI[i]++; }
    }

    // ---------------------------------------------- output helpers
    std::string newick(int i) const {
        char buf[64];
        std::string s;
        if (i < n) {
            s = (i < P.nS) ? "S" + std::to_string(i + 1) : "I" + std::to_string(i - P.nS + 1);
        } else {
            s = "(" + newick(nd[i].child[0]) + "," + newick(nd[i].child[1]) + ")";
        }
        if (nd[i].parent >= 0) { snprintf(buf, sizeof buf, ":%.6g", nd[nd[i].parent].time - nd[i].time); s += buf; }
        return s;
    }

    // ---------------------------------------------- one replicate
    // Scan along the chromosome from x0 to x1 (STEPS 3-6). Three kinds of
    // events change the tree as we move right:
    //   (a) homokaryotypic recombination on a branch        (paper)
    //   (b) the right end b2 of a recorded flux tract         (paper)
    //   (c) the left end b1 of a new flux tract               (NEW, --left 1)
    // (a) and (c) occur at rates proportional to branch length, so they are
    // drawn together; (b) is deterministic given the recorded b2's.
    template <class F>
    void run(F onSegment) {
        double x = P.x0;
        initialTree(x);
        while (true) {
            // STEP 3: total rate of (a)+(c) per unit x = sum over branch
            // segments of length * (homokaryotypic rate + left-start rate).
            // Includes the root lineage up to the horizon.
            double g1x = P.left ? P.tract.g1(x) : 0.0;
            double Wtot = 0;
            for (int i = 0; i < (int)nd.size(); ++i) {
                if (!nd[i].alive || (nd[i].parent < 0 && i != root)) continue;
                double lo = nd[i].time, hi = topOf(i);
                int c = nd[i].ctx;
                double a = lo;
                for (const Switch& s : nd[i].sw) {
                    if (s.t > hi) break;
                    Wtot += wInt(a, s.t, c, g1x);
                    a = s.t; c ^= 1;
                }
                Wtot += wInt(a, hi, c, g1x);
            }
            double dx = rng.expo(Wtot);
            // STEP 4: the next pending right end of a flux tract (the 2013
            // RecEvents::getNextEvent).
            int bn = -1; size_t bk = 0; double bmin = INF;
            for (int i = 0; i < (int)nd.size(); ++i) {
                if (!nd[i].alive || (nd[i].parent < 0 && i != root)) continue;
                for (size_t k = 0; k < nd[i].sw.size(); ++k)
                    if (nd[i].sw[k].b2 < bmin) { bmin = nd[i].sw[k].b2; bn = i; bk = k; }
            }
            double xn = std::min(x + dx, bmin);
            if (xn >= P.x1) { onSegment(x, P.x1, *this); break; }
            if (bmin <= x + dx) {
                // right end of a flux tract: lineage reverts above the event
                double ts = nd[bn].sw[bk].t;
                if (bn == root) {
                    nd[root].sw.resize(bk);
                    horizon = ts;
                    markUnchanged(x);
                    x = xn; continue;
                }
                // STEP 6 for (b): above the flux event, sites right of b2 are
                // on the original chromosome, i.e. in the old arrangement.
                std::vector<Switch> fsw;
                int cEnd = 0, cf = ctxBelow(bn, ts);
                auto tgt = floatSim(bn, ts, cf, xn, fsw, cEnd);
                applyEvent(bn, ts, tgt, cEnd, fsw, x, xn, onSegment);
                x = xn;
                continue;
            }
            // STEP 5: place event (a) or (c) on the tree, proportional to the
            // weighted branch length; then decide which kind it is.
            double target = rng.unif() * Wtot, acc = 0;
            int hitNode = -1; double hitT = 0, hitW = 0, hitH = 0;
            for (int i = 0; i < (int)nd.size() && hitNode < 0; ++i) {
                if (!nd[i].alive || (nd[i].parent < 0 && i != root)) continue;
                double lo = nd[i].time, hi = topOf(i);
                int c = nd[i].ctx;
                double a = lo;
                auto seg = [&](double b, int cc) {
                    double add = wInt(a, b, cc, g1x);
                    if (hitNode < 0 && acc + add >= target && add > 0) {
                        // locate the event inside [a,b): walk the pieces of p(t)
                        double rem = target - acc, lo = a;
                        while (true) {
                            double nb = std::min(b, P.traj.next(lo));
                            double w = wRate(cc, lo, g1x), piece = (nb - lo) * w;
                            if ((rem <= piece && w > 0) || nb >= b) {
                                hitNode = i; hitT = w > 0 ? std::min(lo + rem / w, nb) : lo;
                                hitW = w; hitH = homo(cc, lo);
                                break;
                            }
                            rem -= piece; lo = nb;
                        }
                    }
                    acc += add;
                };
                for (const Switch& s : nd[i].sw) { if (s.t > hi) break; seg(s.t, c); a = s.t; c ^= 1; }
                seg(hi, c);
            }
            if (hitNode < 0) { x = xn; continue; }  // numerical edge case
            bool isLeft = rng.unif() * hitW >= hitH;
            if (isLeft) {
                // thinning for x-dependent left-start density
                double acc_p = P.tract.g1(xn) / g1x;
                if (rng.unif() >= acc_p) { markUnchanged(x); x = xn; continue; }
            }
            if (hitNode == root) {
                // event on the root lineage above the root: only its history changes
                auto& s = nd[root].sw;
                s.erase(std::remove_if(s.begin(), s.end(), [&](const Switch& w) { return w.t > hitT; }), s.end());
                if (isLeft) s.push_back({hitT, P.tract.b2Start(xn, rng)});
                horizon = hitT;
                markUnchanged(x);
                x = xn; continue;
            }
            // STEP 6 for (a) and (c): the lineage above hitT floats. For (c) it
            // starts in the other arrangement and carries the new tract.
            std::vector<Switch> fsw;
            int cEnd = 0, cf = ctxBelow(hitNode, hitT);
            if (isLeft) {
                // the tract starting at xn moves the lineage to the other arrangement at hitT
                fsw.push_back({hitT, P.tract.b2Start(xn, rng)});
                cf ^= 1;
            }
            auto tgt = floatSim(hitNode, hitT, cf, xn, fsw, cEnd);
            applyEvent(hitNode, hitT, tgt, cEnd, fsw, x, xn, onSegment);
            x = xn;
        }
    }

    template <class F>
    void applyEvent(int u, double t0, std::pair<int, double> tgt, int c, const std::vector<Switch>& fsw,
                    double x, double xn, F& onSegment) {
        if (tgt.first == u) { reattach(u, t0, tgt.first, tgt.second, c, fsw); markUnchanged(x); return; }
        onSegment(x, xn, *this);   // the tree on [x, xn) is the old one
        reattach(u, t0, tgt.first, tgt.second, c, fsw);
    }

    // Events that leave the tree unchanged (they only touch the root
    // lineage's history above the root, or are rejected by thinning) do not
    // end the current segment: it is reported together with the next one.
    double pendingStart = -1;
    void markUnchanged(double a) { if (pendingStart < 0) pendingStart = a; }
};

// ---------------------------------------------------------------- main
static void usage() {
    fprintf(stderr,
"smcinv -- SMC with a polymorphic inversion for nS standard + nI inverted samples\n"
"  --nS k --nI k        sample sizes (default 1 1)\n"
"  --p f                inversion frequency (0.5), constant in time\n"
"  --traj FILE          frequency trajectory instead of --p: lines \"t p\", t = time\n"
"                       back from sampling, increasing, first t = 0; p(t) is\n"
"                       piecewise constant. A last line with p = 0 marks the origin.\n"
"  --age T              origin of the inversion at time T (with --p or --traj)\n"
"  --founder single|many  at the origin I lineages coalesce (single, default:\n"
"                       one mutation) or all become S (many: introduced on many\n"
"                       chromosomes at once, as in SLiM runs)\n"
"  --tunit G            divide trajectory times and --age by G (e.g. 2N to give\n"
"                       them in generations); default 1 = units of 2N generations\n"
"  --rho r              4Nr of the inverted region in homokaryotypes (10000)\n"
"  --c f                gene-flux coefficient (2e-4)\n"
"  --tract fixed:L | dco | gc:L   flux tract model (fixed:0.3)\n"
"  --x0 a --x1 b        simulated interval inside (0,1) (1e-4, 0.9999)\n"
"  --left 0|1           include left ends of new flux tracts (1)\n"
"  --smcp 0|1           1: SMC', the floating lineage may rejoin its own branch\n"
"                       0: SMC as in the 2013 paper (1)\n"
"  --reps k  --seed s\n"
"  --out grid|trees|ms|segs   (grid)\n"
"       grid : per replicate and grid point x: T_SS T_II T_SI TMRCA L monoS monoI\n"
"              (mean pairwise coalescence times within/between arrangements)\n"
"       trees: x_from x_to newick   (one line per segment)\n"
"       ms   : ms-like haplotypes, needs --theta (4N mu for the whole region)\n"
"       segs : x_from x_to TMRCA L  (one line per segment)\n"
"  --grid dx            grid spacing (0.005)\n"
"  --theta t            mutation parameter for --out ms\n"
"Original program corresponds to --p 0.5 --rho 2*rho_old --c r_het --tract fixed:0.3 --left 0 --smcp 0\n");
}

int main(int argc, char** argv) {
    Params P;
    std::string trajFile, founder = "single";
    double age = INF, tunit = 1.0;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nxt = [&]() -> std::string { if (i + 1 >= argc) { usage(); exit(1); } return argv[++i]; };
        if (a == "--nS") P.nS = std::stoi(nxt());
        else if (a == "--nI") P.nI = std::stoi(nxt());
        else if (a == "--p") P.p = std::stod(nxt());
        else if (a == "--rho") P.rho = std::stod(nxt());
        else if (a == "--c") P.c = std::stod(nxt());
        else if (a == "--x0") P.x0 = std::stod(nxt());
        else if (a == "--x1") P.x1 = std::stod(nxt());
        else if (a == "--left") P.left = std::stoi(nxt()) != 0;
        else if (a == "--smcp") P.smcp = std::stoi(nxt()) != 0;
        else if (a == "--reps") P.reps = std::stoi(nxt());
        else if (a == "--seed") P.seed = std::stoull(nxt());
        else if (a == "--out") P.out = nxt();
        else if (a == "--grid") P.grid = std::stod(nxt());
        else if (a == "--theta") P.theta = std::stod(nxt());
        else if (a == "--traj") trajFile = nxt();
        else if (a == "--age") age = std::stod(nxt());
        else if (a == "--founder") founder = nxt();
        else if (a == "--tunit") tunit = std::stod(nxt());
        else if (a == "--tract") {
            std::string t = nxt();
            if (t == "dco") P.tract.type = Tract::DCO;
            else if (t.rfind("fixed:", 0) == 0) { P.tract.type = Tract::FIXED; P.tract.ell = std::stod(t.substr(6)); }
            else if (t.rfind("gc:", 0) == 0) { P.tract.type = Tract::GC; P.tract.ell = std::stod(t.substr(3)); }
            else { usage(); return 1; }
        } else { usage(); return a == "--help" || a == "-h" ? 0 : 1; }
    }
    if (P.nS + P.nI < 2 || P.p <= 0 || P.p >= 1 || P.x0 <= 0 || P.x1 >= 1 || P.x0 >= P.x1 || tunit <= 0) {
        fprintf(stderr, "bad parameters\n"); usage(); return 1;
    }
    // ---- frequency trajectory
    if (founder != "single" && founder != "many") { fprintf(stderr, "--founder single|many\n"); return 1; }
    P.traj.single = founder == "single";
    P.traj.t = {0.0}; P.traj.p = {P.p};
    if (!trajFile.empty()) {
        FILE* fp = fopen(trajFile.c_str(), "r");
        if (!fp) { fprintf(stderr, "cannot open %s\n", trajFile.c_str()); return 1; }
        P.traj.t.clear(); P.traj.p.clear();
        char line[512];
        while (fgets(line, sizeof line, fp)) {
            double tt, pp;
            if (line[0] == '#' || sscanf(line, "%lf %lf", &tt, &pp) != 2) continue;
            tt /= tunit;
            if (pp <= 0) { P.traj.origin = tt; break; }   // origin: rest of file ignored
            if (pp >= 1 || (!P.traj.t.empty() && tt <= P.traj.t.back())) {
                fprintf(stderr, "trajectory: need 0 < p < 1 and increasing t (t=%g p=%g)\n", tt, pp); return 1;
            }
            P.traj.t.push_back(tt); P.traj.p.push_back(pp);
        }
        fclose(fp);
        if (P.traj.t.empty() || P.traj.t[0] != 0.0) { fprintf(stderr, "trajectory must start at t = 0\n"); return 1; }
        if (P.traj.origin <= P.traj.t.back()) { fprintf(stderr, "trajectory: origin must follow the last point\n"); return 1; }
    }
    if (age < INF) {
        age /= tunit;
        if (age <= 0 || (P.traj.origin < INF && age != P.traj.origin)) { fprintf(stderr, "bad --age\n"); return 1; }
        while (!P.traj.t.empty() && P.traj.t.back() >= age) { P.traj.t.pop_back(); P.traj.p.pop_back(); }
        P.traj.origin = age;
    }
    if (P.out == "ms" && P.theta <= 0) { fprintf(stderr, "--out ms needs --theta > 0\n"); return 1; }

    Sim sim(P);
    const int n = P.nS + P.nI;
    if (P.out == "grid") printf("rep\tx\tT_SS\tT_II\tT_SI\tTMRCA\tL\tmonoS\tmonoI\n");
    if (P.out == "ms") {
        printf("smcinv");
        for (int i = 1; i < argc; ++i) printf(" %s", argv[i]);
        printf("\n%llu\n", (unsigned long long)P.seed);
    }

    for (int rep = 0; rep < P.reps; ++rep) {
        double nextGrid = std::ceil(P.x0 / P.grid - 1e-9) * P.grid;
        std::vector<std::pair<double, std::vector<char>>> muts;  // ms mode
        std::vector<int> cS, cI, below;
        auto segment = [&](double a, double b, Sim& s) {
            if (P.out == "trees") { printf("%.8f\t%.8f\t%s;\n", a, b, s.newick(s.root).c_str()); return; }
            if (P.out == "segs") { printf("%.8f\t%.8f\t%.6g\t%.6g\n", a, b, s.nd[s.root].time, s.totalLength()); return; }
            if (P.out == "grid") {
                while (nextGrid < b) {
                    if (nextGrid >= a) {
                        double sum[3] = {0, 0, 0}; long cnt[3] = {0, 0, 0};
                        for (int i = 0; i < n; ++i)
                            for (int j = i + 1; j < n; ++j) {
                                int k = (i < P.nS) + (j < P.nS);  // 2 SS, 1 SI, 0 II
                                int cls = k == 2 ? 0 : (k == 0 ? 1 : 2);
                                sum[cls] += s.mrcaTime(i, j); cnt[cls]++;
                            }
                        s.leafCounts(cS, cI);
                        int monoS = 0, monoI = 0;
                        for (int i = 0; i < (int)s.nd.size(); ++i) {
                            if (!s.nd[i].alive) continue;
                            if (cS[i] == P.nS && cI[i] == 0) monoS = 1;
                            if (cI[i] == P.nI && cS[i] == 0) monoI = 1;
                        }
                        printf("%d\t%.4f", rep, nextGrid);
                        for (int k = 0; k < 3; ++k) { if (cnt[k]) printf("\t%.6g", sum[k] / cnt[k]); else printf("\tNA"); }
                        printf("\t%.6g\t%.6g\t%d\t%d\n", s.nd[s.root].time, s.totalLength(), monoS, monoI);
                    }
                    nextGrid += P.grid;
                }
                return;
            }
            if (P.out == "ms") {
                // infinite sites: Poisson(theta/2 * L * segment length)
                // mutations, each on a branch chosen proportional to length
                double L = s.totalLength();
                long m = s.rng.poisson(0.5 * P.theta * L * (b - a));
                if (m == 0) return;
                std::vector<int> br; std::vector<double> cum; double acc = 0;
                for (int i = 0; i < (int)s.nd.size(); ++i)
                    if (s.nd[i].alive && s.nd[i].parent >= 0) { acc += s.nd[s.nd[i].parent].time - s.nd[i].time; br.push_back(i); cum.push_back(acc); }
                std::vector<double> pos(m);
                for (auto& q : pos) q = a + (b - a) * s.rng.unif();
                std::sort(pos.begin(), pos.end());
                for (double q : pos) {
                    double u = s.rng.unif() * acc;
                    int e = br[std::lower_bound(cum.begin(), cum.end(), u) - cum.begin()];
                    std::vector<char> hap(n, '0');
                    for (int l = 0; l < n; ++l)
                        for (int i = l; i >= 0; i = s.nd[i].parent) if (i == e) { hap[l] = '1'; break; }
                    muts.push_back({q, hap});
                }
            }
        };
        // segments whose tree does not change are reported together
        sim.pendingStart = -1;
        auto wrapped = [&](double a, double b, Sim& s) {
            if (sim.pendingStart >= 0) { a = sim.pendingStart; sim.pendingStart = -1; }
            segment(a, b, s);
        };
        sim.run(wrapped);
        if (P.out == "ms") {
            printf("\n//\nsegsites: %zu\n", muts.size());
            if (!muts.empty()) {
                printf("positions:");
                for (auto& m : muts) printf(" %.6f", m.first);
                printf("\n");
                for (int l = 0; l < n; ++l) {
                    for (auto& m : muts) putchar(m.second[l]);
                    putchar('\n');
                }
            }
        }
        if (P.out == "trees" || P.out == "segs") printf("#end rep %d\n", rep);
    }
    return 0;
}
