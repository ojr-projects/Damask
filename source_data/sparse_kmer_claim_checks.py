# =============================================================================
# sparse_kmer_claim_checks.py
#
# Standalone numerical checks for the claims labelled [checked] in
# sparse_kmer_lattice_tests_proposal.md (Appendix A). Only needs numpy.
# No main(): run top to bottom, or block by block in Spyder.
#
# Everything here uses exact probabilities or noise-free expected counts, so
# it checks the algebra only. It does NOT test calibration under sampling.
#
#   Check A  alphabet-collapse leak: a 4^3 table with pairwise terms only can
#            show a non-zero 3-way interaction after collapsing to match/mismatch
#   Check B  gap shadows: marginalising gap positions of a Markov chain
#   Check C  IPF started at a prior q keeps q's top-order interaction
#   Check D  single-word spike: 4^k cell-indicator G2, 2^k Wald z2, the
#            (3/4)^k attenuation law, the deviance lower bound, and the
#            alternating residual pattern over Hamming neighbours
# =============================================================================
import numpy as np, itertools
rng = np.random.default_rng(0)

def ipf(n, init=None, iters=2000, mask=None):
    """Fit no-top-order-interaction model (all (r-1)-margins) by IPF.
    mask: boolean array, False = structural zero (cell blanked)."""
    r = n.ndim
    m = np.ones_like(n, float) if init is None else init.astype(float).copy()
    nn = n.astype(float).copy()
    if mask is not None:
        m = m * mask; nn = nn * mask
    for _ in range(iters):
        for i in range(r):
            num = nn.sum(axis=i, keepdims=True); den = m.sum(axis=i, keepdims=True)
            m = m * np.where(den > 0, num / np.where(den > 0, den, 1), 0)
    return m

def G2(n, m):
    ok = n > 0
    return 2 * np.sum(n[ok] * np.log(n[ok] / m[ok]))

def top_interaction(logp):
    """tensor product of centring operators = sum-to-zero top-order u_S"""
    u = logp.copy()
    for i in range(u.ndim):
        u = u - u.mean(axis=i, keepdims=True)
    return u

A, C, G, T = 0, 1, 2, 3
# ---------- Check A: alphabet-collapse leak --------------------------------
k = 3
logp = np.zeros((4,) * k)
for x in itertools.product(range(4), repeat=k):
    v = 0.0
    if x[0] == C and x[1] == G: v += np.log(0.25)   # CpG depletion, pairwise only
    if x[1] == C and x[2] == G: v += np.log(0.25)
    if x[0] == C and x[2] == G: v += np.log(0.6)
    logp[x] = v
p = np.exp(logp); p /= p.sum()
print("A: max |u_S| in full 4^3 table (should be 0):", np.abs(top_interaction(np.log(p))).max())
for word in [(A, T, A), (C, G, A), (A, C, G), (C, C, G)]:
    t = np.zeros((2,) * k)
    for x in itertools.product(range(4), repeat=k):
        idx = tuple(int(x[i] == word[i]) for i in range(k))
        t[idx] += p[x]
    u = sum(((-1) ** (k - sum(idx))) * np.log(t[idx]) for idx in itertools.product(range(2), repeat=k))
    se2_unitN = sum(1 / t[idx] for idx in itertools.product(range(2), repeat=k))
    Nneeded = (5.3 ** 2) * se2_unitN / u ** 2 if abs(u) > 1e-12 else np.inf
    print(f"A: word {word}: collapsed 2^3 top log-OR = {u:+.4f}; windows needed for |z|=5.3: {Nneeded:.3g}")

# ---------- Check B: order-2 Markov marginalised onto {1,2,4} --------------
T2 = rng.dirichlet(np.ones(4) * 0.7, size=(4, 4))       # P(x3 | x1,x2)
# stationary dist of pair chain
M = np.zeros((16, 16))
for a in range(4):
    for b in range(4):
        for c in range(4):
            M[a * 4 + b, b * 4 + c] = T2[a, b, c]
w, v = np.linalg.eig(M.T); pi = np.real(v[:, np.argmax(np.real(w))]); pi /= pi.sum(); pi = pi.reshape(4, 4)
joint4 = np.einsum('ab,abc,bcd->abcd', pi, T2, T2)
p124 = joint4.sum(axis=2)
m = ipf(p124)
print("B: KL(p124 || no-3-way fit) =", np.sum(p124 * np.log(p124 / m)), " -> G2 per window =", 2 * np.sum(p124 * np.log(p124 / m)))
p123 = joint4.sum(axis=3); m3 = ipf(p123)
print("B: (contiguous {1,2,3} for reference) G2 per window =", 2 * np.sum(p123 * np.log(p123 / m3)))
# order-1 chain marginalised on {1,3,5}: should have NO 3-way
T1 = rng.dirichlet(np.ones(4) * 0.7, size=4)
w, v = np.linalg.eig(T1.T); s = np.real(v[:, np.argmax(np.real(w))]); s /= s.sum()
Tsq = T1 @ T1
p135 = np.einsum('a,ab,bc->abc', s, Tsq, Tsq)
print("B: order-1 chain on {1,3,5}: max|u_S| =", np.abs(top_interaction(np.log(p135))).max())
p13 = np.einsum('a,ab->ab', s, Tsq)
print("B: order-1 chain on {1,3}: G2 per window vs independence =", 2 * np.sum(p13 * np.log(p13 / np.outer(p13.sum(1), p13.sum(0)))))

# ---------- Check C: prior-initialised IPF keeps the prior's top interaction
q = p124                                   # prior with a gap-induced 3-way term
target = rng.dirichlet(np.ones(64)).reshape(4, 4, 4)   # arbitrary target supplying the 2-margins
mq = ipf(target, init=q)
print("C: max|u_S(m) - u_S(q)| =", np.abs(top_interaction(np.log(mq)) - top_interaction(np.log(q))).max(),
      "; margins matched:", max(np.abs(mq.sum(axis=i) - target.sum(axis=i)).max() for i in range(3)))

# ---------- Check D/E: single-word spike attenuation -----------------------
lam = 0.2
for k in [2, 3, 4, 5]:
    N = 4 ** k * 2000.0                       # E = 2000 per cell
    p = np.ones((4,) * k); a = (0,) * k; p[a] *= np.exp(lam); p /= p.sum()
    n = N * p                                 # noise-free "expected data"
    m0 = ipf(n, iters=300)
    mask = np.ones_like(n, bool); mask[a] = False
    m1 = ipf(n, iters=300, mask=mask); m1[a] = n[a]
    g21 = G2(n, m0) - G2(n, m1)
    d = 2 * (n[a] * np.log(n[a] / m0[a]) - (n[a] - m0[a]))
    E = N / 4 ** k
    # 2^k collapsed Wald
    t = np.zeros((2,) * k)
    for x in itertools.product(range(4), repeat=k):
        t[tuple(int(xi == 0) for xi in x)] += n[x]
    u = sum(((-1) ** (k - sum(i))) * np.log(t[i]) for i in itertools.product(range(2), repeat=k))
    z2 = u ** 2 / sum(1 / t[i] for i in itertools.product(range(2), repeat=k))
    print(f"D: k={k}: G2_1(4^k)={g21:8.2f}  2^k Wald z2={z2:8.2f}  lam^2*E*(3/4)^k={lam**2*E*0.75**k:8.2f}  "
          f"vs fixed-null lam^2*E={lam**2*E:6.1f}; cell deviance d={d:7.2f}  d/G2_1={d/g21:.3f}  (3/4)^k={0.75**k:.3f}")
    # Hamming-neighbour residual signature
    res = (n - m0) / m0
    by_d = {}
    for x in itertools.product(range(4), repeat=k):
        by_d.setdefault(sum(xi != 0 for xi in x), []).append(res[x])
    print("   mean rel. residual by Hamming distance:", {dd: round(float(np.mean(vv)), 4) for dd, vv in by_d.items()})
