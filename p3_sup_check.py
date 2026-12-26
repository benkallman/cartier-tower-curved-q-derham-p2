#!/usr/bin/env python3
"""p3_sup_check.py -- checker for: sup_f m_fail(f) = nu_nm(Q)+2, dimension 2, Paper 3 v0.5 atlas S_Q.
Stdlib only. Writes no files. Normal run: exit 0 iff every check passes.
--perturb injects faults into the computations/claims: exit must be 1.
Machine-checked here: finite/ring computations listed in the report. v2 adds: the endomorphism relation recomputed in the
generic multiplication of B+Bz, an explicit inverse of f_Q mod 2, both readings of the Grok delta, and a finite test of the
exponent indexing of the 2^m-power criterion. NOT machine-checked: the general criterion, Hensel's lemma, the Nakayama step,
the UFD/valuation steps (these are in the TeX proof)."""
import sys
PERT = "--perturb" in sys.argv
RES = []
def check(name, ok, detail=""):
    RES.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + ((" :: " + detail) if detail else ""))

# ---------------- exact integer polynomials in y (lists, low->high) ----------------
def ztrim(a):
    while a and a[-1] == 0: a.pop()
    return a
def zadd(a, b, s=1):
    n = max(len(a), len(b)); r = [0] * n
    for i, v in enumerate(a): r[i] += v
    for i, v in enumerate(b): r[i] += s * v
    return ztrim(r)
def zmul(a, b):
    if not a or not b: return []
    r = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b): r[i + j] += u * v
    return ztrim(r)
def zpow(a, n):
    r, b = [1], list(a)
    while n:
        if n & 1: r = zmul(r, b)
        b = zmul(b, b); n >>= 1
    return r
def zder(a): return ztrim([i * a[i] for i in range(1, len(a))])
def v2(n):
    if n == 0: return 10 ** 9
    n = abs(n); k = 0
    while n % 2 == 0: n //= 2; k += 1
    return k
INF = 10 ** 9
def first_nonconst_level(num_fn, cap=12):
    """least m>=1 such that NO k0 in [0,2^m) has num_fn(k0) = 0 mod 2^m (all coefficients); INF if none up to cap."""
    for m in range(1, cap + 1):
        mod = 1 << m
        if not any(all(c % mod == 0 for c in num_fn(k0)) for k0 in range(mod)): return m
    return INF

# ---------------- ring Z/2^M[x,y][1/E]: elements N/E^k, N = {xdeg: [y-coeffs]} ----------------
MOD = 2; E = [1]; EP = {}
def setring(M, Elist):
    global MOD, E, EP
    MOD = 1 << M; E = [c % MOD for c in Elist]; EP = {0: {0: [1 % MOD]}}
def lt(l):
    while l and l[-1] == 0: l.pop()
    return l
def ladd(a, b, s=1):
    n = max(len(a), len(b)); r = [0] * n
    for i, v in enumerate(a): r[i] = v
    for i, v in enumerate(b): r[i] = r[i] + s * v
    return lt([v % MOD for v in r])
def lmul(a, b):
    if not a or not b: return []
    r = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v: r[i + j] += u * v
    return lt([v % MOD for v in r])
def padd(P, R, s=1):
    out = {}
    for i in set(P) | set(R):
        l = ladd(P.get(i, []), R.get(i, []), s)
        if l: out[i] = l
    return out
def pmul(P, R):
    out = {}
    for i, a in P.items():
        for j, b in R.items():
            l = lmul(a, b)
            if l:
                t = ladd(out.get(i + j, []), l)
                if t: out[i + j] = t
                else: out.pop(i + j, None)
    return out
def pdiv_monic(P):
    d = len(E) - 1; q = {}
    for i, L in P.items():
        L = list(L); ql = [0] * max(0, len(L) - d)
        for j in range(len(L) - 1, d - 1, -1):
            c = L[j]
            if c:
                ql[j - d] = c
                for e, ce in enumerate(E): L[j - d + e] = (L[j - d + e] - c * ce) % MOD
        if any(L[:d]): return None
        ql = lt(ql)
        if ql: q[i] = ql
    return q
class Fr:
    def __init__(s, N, k): s.N = N; s.k = k
def fnorm(f):
    while f.k > 0 and f.N:
        q = pdiv_monic(f.N)
        if q is None: break
        f.N, f.k = q, f.k - 1
    if not f.N: f.k = 0
    return f
def epow(j):
    k = max(EP)
    while k < j:
        EP[k + 1] = pmul(EP[k], {0: lt(list(E))}); k += 1
    return EP[j]
def fadd(a, b, s=1):
    k = max(a.k, b.k)
    A_ = pmul(a.N, epow(k - a.k)) if k > a.k else a.N
    B_ = pmul(b.N, epow(k - b.k)) if k > b.k else b.N
    return fnorm(Fr(padd(A_, B_, s), k))
def fmul(a, b): return fnorm(Fr(pmul(a.N, b.N), a.k + b.k))
def fconst(c): return Fr({0: lt([c % MOD])} if c % MOD else {}, 0)
def mod2zero(f): return all(v % 2 == 0 for L in f.N.values() for v in L)

# ---------------- F_2[y] as bitmasks ----------------
def gmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def gdivmod(a, b):
    q = 0; db = b.bit_length()
    while a.bit_length() >= db:
        sh = a.bit_length() - db; q ^= 1 << sh; a ^= b << sh
    return q, a
def gval(a, p):
    k = 0
    while a:
        q, r = gdivmod(a, p)
        if r: break
        a, k = q, k + 1
    return k
def girred(p):
    d = p.bit_length() - 1
    return d >= 1 and all(gdivmod(p, q)[1] for q in range(2, 1 << (d // 2 + 1)))
def gpow(a, n):
    r = 1
    for _ in range(n): r = gmul(r, a)
    return r
def zbits(a): return sum((c & 1) << i for i, c in enumerate(a))

# ---------------- charts: A = P*(1+2y), P = y^beta * prod Pi_i^e_i ----------------
Y1 = [0, 1]; C1 = [1, 1]; C2 = [1, 1, 1]
CHARTS = [  # name, beta, [(Pi, e)], optional t (A=P*t, t=1 mod 2)
    ("pure (1+y)^4 exact, A=P", 0, [(C1, 4)], [1]),
    ("A_1=(1+y)^2(1+2y)", 0, [(C1, 2)]),
    ("A_2=(1+y)^4(1+2y)", 0, [(C1, 4)]),
    ("A_3=(1+y)^8(1+2y)", 0, [(C1, 8)]),
    ("A_4=(1+y)^16(1+2y)", 0, [(C1, 16)]),
    ("A_5=(1+y)^32(1+2y)", 0, [(C1, 32)]),
    ("A=y(1+2y)=y+2y^2", 1, []),
    ("A=y^2(1+2y)", 2, []),
    ("two factors (1+y)^4(1+y+y^2)^4 (1+2y)", 0, [(C1, 4), (C2, 4)]),
    ("two factors (1+y)^2(1+y+y^2)^4 (1+2y)", 0, [(C1, 2), (C2, 4)]),
    ("y^3(1+y)^4 (1+2y)", 3, [(C1, 4)]),
]
def build(beta, facs, t=None):
    P = zpow(Y1, beta) if beta else [1]
    for pi, e in facs: P = zmul(P, zpow(pi, e))
    A = zmul(P, t or [1, 2]); Q = zadd(A, [1], -1)
    Eint = Y1 if beta > 0 else [1]
    for pi, e in facs: Eint = zmul(Eint, pi)
    K = max([beta] + [e for _, e in facs] + [1])
    W = zpow(Y1, K - beta) if beta > 0 else [1]
    for pi, e in facs: W = zmul(W, zpow(pi, K - e))
    return dict(P=P, A=A, Q=Q, E=Eint, K=K, W=W)
def nu_from_support(A):
    odd = [i for i, c in enumerate(A) if c % 2]
    b = min(odd); rel = [i - b for i in odd if i > b]
    return INF if not rel else min(v2(t) for t in rel)
def nu_from_factors(facs): return INF if not facs else min(v2(e) for _, e in facs)
def kappa(A):
    odd = [i for i, c in enumerate(A) if c % 2]; res = set()
    for a0 in odd:
        res.add(min([v2(A[i]) + v2(i - a0) for i in range(len(A)) if A[i] and i != a0] or [INF]))
    return res
def hensel(ch, M, iters):
    setring(M, ch["E"])
    Pinv = Fr({0: lt([c % MOD for c in ch["W"]])}, ch["K"]); fnorm(Pinv)
    c = fmul(Pinv, Pinv); s = Pinv; r = Fr({}, 0); one = fconst(1)
    Qf = Fr({0: lt([q % MOD for q in ch["Q"]])}, 0)
    xQ = Fr({1: lt([q % MOD for q in ch["Q"]])}, 0)
    def G(r, s):
        g1 = fadd(fadd(fmul(r, r), r), fadd(fmul(fmul(s, s), xQ), fmul(c, xQ), -1))
        t = fadd(fadd(one, s, -1), fmul(fconst(2), r))
        g2 = fadd(fmul(s, t), fmul(c, Qf), -1)
        return g1, g2
    for _ in range(iters):
        g1, g2 = G(r, s); r = fadd(r, g1, -1); s = fadd(s, g2, -1)
    g1, g2 = G(r, s)
    sA = fadd(fmul(s, Fr({0: lt([a % MOD for a in ch["A"]])}, 0)), one, -1)
    return r, s, g1, g2, sA

# ======================= CHECKS =======================
# ---- Galois ring GR(2^M,2) = Z/2^M[w]/(w^2+w+1): elements (a,b)=a+b*w ; independent evaluation path
def gr_add(u, v): return ((u[0] + v[0]) % MOD, (u[1] + v[1]) % MOD)
def gr_mul(u, v):
    a, b = u; c, d = v
    return ((a * c - b * d) % MOD, (a * d + b * c - b * d) % MOD)
def gr_pow(u, n):
    r = (1 % MOD, 0)
    while n:
        if n & 1: r = gr_mul(r, u)
        u = gr_mul(u, u); n >>= 1
    return r
def gr_isunit(u): return (u[0] % 2, u[1] % 2) != (0, 0)
def gr_sub(u, v): return ((u[0] - v[0]) % MOD, (u[1] - v[1]) % MOD)
def gr_inv(u):
    phi = 3 * 4 ** (max(1, MOD.bit_length() - 1) - 1)   # |units| = 3*4^(M-1); u^(phi-1) = u^-1
    return gr_pow(u, phi - 1)
def gr_poly(L, y0):
    r = (0, 0)
    for c in reversed(L): r = gr_add(gr_mul(r, y0), (c % MOD, 0))
    return r
def evalfr(f, x0, y0):
    tot = (0, 0)
    for i, L in f.N.items(): tot = gr_add(tot, gr_mul(gr_poly(L, y0), gr_pow((x0 % MOD, 0), i)))
    return gr_mul(tot, gr_pow(gr_inv(gr_poly(E, y0)), f.k))
def numeric_check(ch, r, s, M):
    """specialise (x,y)->(x0,y0) in GR(2^M,2) and test (i),(ii) with c=P(y0)^-2 by plain arithmetic"""
    bad = n = 0
    for a in range(4):
        for b in range(4):
            y0 = (a % MOD, b % MOD)
            if not gr_isunit(gr_poly(E, y0)): continue
            Pv, Qv = gr_poly(ch["P"], y0), gr_poly(ch["Q"], y0)
            cv = gr_pow(gr_inv(Pv), 2)
            for x0 in range(4):
                rv, sv = evalfr(r, x0, y0), evalfr(s, x0, y0); n += 1
                xv = (x0 % MOD, 0); xQ = gr_mul(xv, Qv)
                lhs1 = gr_add(gr_add(gr_mul(rv, rv), rv), gr_mul(gr_mul(sv, sv), xQ))
                if gr_sub(lhs1, gr_mul(cv, xQ)) != (0, 0): bad += 1
                t = gr_add(gr_sub((1, 0), sv), gr_add(rv, rv))
                if gr_sub(gr_mul(sv, t), gr_mul(cv, Qv)) != (0, 0): bad += 1
    return n, bad
# ---------------- pair ring S/2^M = B + B z, z^2 = xQ - z (generic multiplication) ----------------
def pr_add(a, b, s=1): return (fadd(a[0], b[0], s), fadd(a[1], b[1], s))
def pr_mul(a, b, xQ):
    a1b1 = fmul(a[1], b[1])
    c0 = fadd(fmul(a[0], b[0]), fmul(a1b1, xQ))
    c1 = fadd(fadd(fmul(a[0], b[1]), fmul(a[1], b[0])), a1b1, -1)
    return (c0, c1)
def pr_zero(a): return (not a[0].N) and (not a[1].N)
def pr_same(a, b): return pr_zero(pr_add(a, b, -1))
def ring_consts(ch):
    """call after setring: (Abar^-1 lift, P, Q, xQ, x, 0) as Fr elements of the current ring"""
    Pinv = Fr({0: lt([c % MOD for c in ch["W"]])}, ch["K"]); fnorm(Pinv)
    Pf = Fr({0: lt([c % MOD for c in ch["P"]])}, 0)
    Qf = Fr({0: lt([q % MOD for q in ch["Q"]])}, 0)
    xQ = Fr({1: lt([q % MOD for q in ch["Q"]])}, 0)
    return Pinv, Pf, Qf, xQ, Fr({1: [1 % MOD]}, 0), Fr({}, 0)
def run_pair(name, ch, r, s):
    """ring is (M,E) from the preceding hensel(): F(z)=r+sz, F(x)=c(x+z), c=P^-2; test F(z)^2+F(z)=F(x)Q by generic multiplication"""
    Pinv, Pf, Qf, xQ, X, Z0 = ring_consts(ch)
    c = fmul(Pinv, Pinv)
    Fz = (r, s); Fx = (fmul(c, X), c)
    rel = pr_add(pr_add(pr_mul(Fz, Fz, xQ), Fz), pr_mul(Fx, (Qf, Z0), xQ), -1)
    check("[%s] pair ring: F(z)^2+F(z)=F(x)Q holds (generic multiplication, z^2=xQ-z) mod 2^%d" % (name, MOD.bit_length() - 1), pr_zero(rel))
def run_inverse(name, ch):
    """mod 2: f_Q (z->Abar^-1 z, x->Abar^-2 (x+z)) and g_Q (z->Abar z, x->Abar^2 x+Abar z) are endomorphisms and mutually inverse"""
    setring(1, ch["E"])
    Pinv, Pf, Qf, xQ, X, Z0 = ring_consts(ch)
    one = fconst(1); Pinv2 = fmul(Pinv, Pinv); Pf2 = fmul(Pf, Pf)
    gxz = Pf if not PERT else Z0          # perturbation drops the term Abar*z of g(x)
    fz = (Z0, Pinv); fx = (fmul(Pinv2, X), Pinv2)
    gz = (Z0, Pf); gx = (fmul(Pf2, X), gxz)
    zz = (Z0, one); xx = (X, Z0); Qp = (Qf, Z0)
    def endo(zi, xi): return pr_zero(pr_add(pr_add(pr_mul(zi, zi, xQ), zi), pr_mul(xi, Qp, xQ), -1))
    check("[%s] mod 2: f_Q respects z^2+z=xQ (endomorphism of S_0)" % name, endo(fz, fx))
    check("[%s] mod 2: g_Q respects z^2+z=xQ (endomorphism of S_0)" % name, endo(gz, gx))
    fg_z = pr_mul((Pf, Z0), fz, xQ)                                            # f(g(z)) = Abar f(z)
    fg_x = pr_add(pr_mul((Pf2, Z0), fx, xQ), pr_mul((gxz, Z0), fz, xQ))        # f(g(x)) = Abar^2 f(x) + gxz f(z)
    gf_z = pr_mul((Pinv, Z0), gz, xQ)                                          # g(f(z)) = Abar^-1 g(z)
    gf_x = pr_mul((Pinv2, Z0), pr_add(gx, gz), xQ)                             # g(f(x)) = Abar^-2 (g(x)+g(z))
    check("[%s] mod 2: f_Q o g_Q = id = g_Q o f_Q on x and z (f_Q is an automorphism of S_0)" % name,
          pr_same(fg_z, zz) and pr_same(fg_x, xx) and pr_same(gf_z, zz) and pr_same(gf_x, xx))

def run_charts():
    for spec in CHARTS:
        name, beta, facs = spec[0], spec[1], spec[2]
        ch = build(beta, facs, spec[3] if len(spec) > 3 else None); A, P = ch["A"], ch["P"]
        nu = nu_from_support(A); nuf = nu_from_factors(facs)
        check("[%s] nu_nm: support method == factor method" % name, nu == nuf, "nu=%s" % ("inf" if nu == INF else nu))
        prod = gpow(2, beta)
        for pi, e in facs: prod = gmul(prod, gpow(zbits(pi), e))
        check("[%s] factor data: Abar = y^beta*prod Pi^e over F_2, each Pi irreducible" % name, prod == zbits(A) and all(girred(zbits(pi)) for pi, _ in facs))
        ks = kappa(A); kap = min(ks)
        check("[%s] kappa independent of alpha_0" % name, len(ks) == 1, str(sorted(ks)))
        can = first_nonconst_level(lambda k0: zadd(zmul([0, 2], zder(A)), [k0 * c for c in A], -1))
        check("[%s] canonical m_fail = kappa+2 (direct 2yA'=k0*A test)" % name,
              can == (INF if kap == INF else kap + 2), "m_fail=%s kappa+2=%s" % (can, kap + 2 if kap < INF else "inf"))
        check("[%s] kappa+2 <= nu_nm+2" % name, (kap if kap < INF else INF) <= nu)
        hl = first_nonconst_level(lambda k0: zadd(zmul([0, 2], zder(P)), [k0 * c for c in P], -1))
        want = INF if nu == INF else nu + 2
        if PERT and nu < INF: want += 1
        check("[%s] Hensel-lift first column 2yP'/P: failure level == nu_nm+2" % name, hl == want, "level=%s" % hl)
        # ceiling side (necessary condition, Thm 2.1(1)): exists b with A^-2 y^-b a 2^m-th power in F_2(y)
        ex = {}
        for pi, e in facs: ex[zbits(pi)] = e
        def ok_m(m):
            mod = 1 << m
            for b in range(mod):
                good = all((2 * e) % mod == 0 for p, e in ex.items())
                vy = -2 * beta - b
                if good and vy % mod == 0: return True
            return False
        mm = max([m for m in range(1, 13) if ok_m(m)] or [0])
        up = INF if nu == INF else nu + 1
        check("[%s] ceiling: largest m with A^-2 y^-b a 2^m-th power == nu_nm+1" % name,
              (mm == 12 and up == INF) or mm == up, "m_max=%s" % mm)
        check("[%s] lower level (Hensel) == upper level (ceiling)" % name, (hl == INF and mm == 12) or hl == mm + 1)
        M = 6 if nu == INF else nu + 1
        r, s, g1, g2, sA = hensel(ch, M, 1 if PERT else M)
        check("[%s] Hensel: relation (i) r^2+r+s^2xQ=cxQ holds exactly mod 2^%d" % (name, M), not g1.N)
        check("[%s] Hensel: relation (ii) s(1-s+2r)=cQ holds exactly mod 2^%d" % (name, M), not g2.N)
        check("[%s] Hensel: F = f_Q mod 2 (r=0, s*A=1 mod 2)" % name, mod2zero(r) and mod2zero(sA))
        n, bad = numeric_check(ch, r, s, M)
        check("[%s] Hensel: independent numeric test of (i),(ii) at %d points mod 2^%d" % (name, n, M), n >= 16 and bad == 0, "bad=%d" % bad)
        run_pair(name, ch, r, s)
        r0, s0, h1, h2, _ = hensel(ch, M, 0)
        check("[%s] zero Hensel steps leave a nonzero residual iff P != A" % name, bool(h1.N or h2.N) == (ch["P"] != ch["A"]) or M < 2)
        same = all(co % (1 << M) == 0 for co in zadd(zmul(A, A), zmul(P, P), -1))
        check("[%s] Hensel c=P^-2 equals canonical A^-2 mod 2^%d iff kappa >= nu_nm (no gap)" % (name, M), same == (kap >= nu), "same=%s kappa=%s nu=%s" % (same, kap if kap < INF else "inf", nu if nu < INF else "inf"))
        if beta > 0 and not facs:  # monomial residue: exact constant for all m
            Pz = ch["P"]
            check("[%s] monomial: 2yP'-2*beta*P = 0 over Z (J constant for ALL m)" % name,
                  not zadd(zmul([0, 2], zder(Pz)), [2 * beta * c for c in Pz], -1))
        run_inverse(name, ch)

def run_grok():
    # Reading (a): delta in the base ring (no z-term). Reading (b) (delta in S, may contain z) is checked in run_explicit.
    # A = y+2y^2, claimed F(y)=y, F(x)=y^-2 u, F(z)=y^-1 z + delta.  (ii): y^-1(1-y^-1+2d)=y^-2 Q  <=>  2*y*d = Q-y+1.
    A = [0, 1, 2]; Q = zadd(A, [1], -1)
    rhs = zadd(zadd(Q, [0, 1], -1), [1])
    d = [0, 1] if not PERT else [1, 1]
    check("Grok reading (a), delta in base ring: (ii) forces 2*y*delta = Q-y+1 = 2y^2, so delta=y", zmul([0, 2], d) == rhs and rhs == [0, 0, 2])
    r1 = zadd(zmul(d, d), d)   # (i) with s^2=c: delta^2+delta = 0 needed
    check("Grok reading (a): (i) needs delta^2+delta=0 but delta=y gives y^2+y != 0 mod 2", any(c % 2 for c in r1) and d == [0, 1], "residual=%s" % r1)
    check("Grok reading (a): no base-ring delta exists even mod 4 (residual y(y+1) nonzero mod 2)", any(c % 2 for c in zadd(zmul([0, 1], [0, 1]), [0, 1])))

def run_pgl():
    mats = {"id": (1, 0, 0, 1), "y+1": (1, 1, 0, 1), "1/y": (0, 1, 1, 0), "1/(y+1)": (0, 1, 1, 1), "y/(y+1)": (1, 0, 1, 1), "(y+1)/y": (1, 1, 1, 0)}
    def val(a, b):  # valuations (at y, at y+1) of linear poly a*y+b over F_2
        if a == 0: return (0, 0)
        return (1, 0) if b == 0 else (0, 1)
    surv = {}
    for m in range(1, 9):
        mod = 1 << m; keep = []
        for nm, (a, b, c, d) in mats.items():
            n0, n1 = val(a, b); d0, d1 = val(c, d)
            if (n1 - d1) % mod == 0: keep.append(nm)   # then d free to absorb v_y
        surv[m] = keep
    exp = ["id", "1/y"] if not PERT else ["id", "y+1"]
    check("PGL_2(F_2): only id and y->1/y survive g(y)y^-d in 2^m-th powers (m=1..8)", all(surv[m] == exp for m in surv), str(surv[1]))

def run_gf64():
    def mul(a, b):
        r = 0
        for i in range(6):
            if (b >> i) & 1: r ^= a << i
        for i in range(10, 5, -1):
            if (r >> i) & 1: r ^= 0b1000011 << (i - 6)
        return r
    def inv(a):
        r = 1
        for _ in range(62): r = mul(r, a)
        return r
    ok = True
    for a0 in range(1, 64):
        sols = []
        for al in range(1, 64):
            ia = inv(al)
            for be in range(64):
                if {mul(be, ia), mul(be ^ 1, ia)} == {0, a0}: sols.append((al, be))
        want = sorted([(inv(a0 if not PERT else mul(a0, a0)), 0), (inv(a0 if not PERT else mul(a0, a0)), 1)])
        ok &= sorted(sols) == want
    check("root matching over GF(64): {b/a,(b+1)/a}={0,A0} iff a=A0^-1, b in {0,1} (all 63 values A0)", ok)

def run_inv_example():
    # Abar = y(1+y), Qbar = 1+y+y^2: y->1/y; check y^2 Qbar(1/y) = Qbar, Abar(1/y)*y^2 = 1+y (unit), rho=(1+y)^-2
    Qb = [1, 1, 1] if not PERT else [1, 1, 0, 1]
    rev = lambda p: list(reversed(p))
    check("y->1/y example: Qbar palindromic, so Qbar(y)/Qbar(1/y)=y^2", rev(Qb) == Qb)
    Ab = zbits([0, 1, 1]); ra = zbits(rev([0, 1, 1]))
    check("y->1/y example: Abar(1/y)*y^2 = 1+y (a unit of S_0)", ra == 0b11)
    # rho = Abar^-2 * y^2 = (1+y)^-2 : valuation at prime 1+y is -2, so 2^m | 2 forces m <= 1
    vq = -2 * gval(Ab, 0b11)
    ms = [m for m in range(1, 9) if vq % (1 << m) == 0]
    check("y->1/y example: constant-J lift only at m<=1, so m_fail(f)=2=nu_nm+2 (nu_nm=0)", max(ms) == 1 and nu_from_support([0, 1, 1]) == 0)

def run_explicit():
    # explicit corrected lift for A = y+2y^2 (c = y^-2) mod 8:  s = (5+6y)/y ,  r = 4x(1+y^2)/y
    ch = build(1, [], None)
    r, s, g1, g2, _ = hensel(ch, 3, 3)
    setring(3, [0, 1])
    s_exp = fnorm(Fr({0: [5, 6]}, 1)); r_exp = fnorm(Fr({1: [4, 0, 4] if not PERT else [2, 0, 4]}, 1))
    same = lambda a, b: a.k == b.k and a.N == b.N
    check("A=y+2y^2: Hensel s == (5+6y)/y mod 8", same(s, s_exp))
    check("A=y+2y^2: Hensel r == 4x(1+y^2)/y mod 8 (nonzero, involves x)", same(r, r_exp))
    check("A=y+2y^2: literal s=y^-1 differs from Hensel s mod 8", not same(s, fnorm(Fr({0: [1]}, 1))))
    Pinv, Pf, Qf, xQ, X, Z0 = ring_consts(ch)
    c = fmul(Pinv, Pinv)
    def resid(Fz): return pr_add(pr_add(pr_mul(Fz, Fz, xQ), Fz), pr_mul((fmul(c, X), c), (Qf, Z0), xQ), -1)
    check("A=y+2y^2: F(z)=r+sz, F(x)=y^-2 u satisfy F(z)^2+F(z)=F(x)Q mod 8 (generic multiplication)", pr_zero(resid((r, s))))
    d1 = fadd(s, Pinv, -1)
    d1_exp = fnorm(Fr({0: [4, 6] if not PERT else [4, 4]}, 1))
    check("A=y+2y^2, reading (b) delta in S: z-coefficient s-y^-1 == (4+6y)/y mod 8, so delta = r+(s-y^-1)z exists", same(d1, d1_exp))
    d1m = fadd(d1, fconst(2), -1)
    check("A=y+2y^2, reading (b): delta == 2z mod 4 (r = 0 mod 4 and s-y^-1 = 2 mod 4)",
          all(v % 4 == 0 for L in r.N.values() for v in L) and all(v % 4 == 0 for L in d1m.N.values() for v in L))
    ra = resid((Fr({0: [0, 1]}, 0), Pinv))        # reading (a): F(z) = y + y^-1 z, the only candidate left by (ii)
    check("A=y+2y^2, reading (a): the z-free candidate delta=y leaves a residual y^2+y != 0 in the z^0 coordinate (mod 2)",
          pr_zero(ra) if PERT else (not pr_zero(ra) and not mod2zero(ra[0])))

# ---------------- finite test of the 2^m-power criterion: d(P/S)=0 over Z/2^m  ==>  (P/S) mod 2 is a 2^m-th power ----------------
def dp_mul(a, b, mod):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(i + j for i, j in zip(ea, eb)); v = (out.get(e, 0) + ca * cb) % mod
            if v: out[e] = v
            else: out.pop(e, None)
    return out
def dp_der(a, v):
    out = {}
    for e, c in a.items():
        if e[v]:
            e2 = tuple(k - (1 if i == v else 0) for i, k in enumerate(e)); out[e2] = out.get(e2, 0) + c * e[v]
    return out
def dp_sub(a, b, mod):
    out = dict(a)
    for e, c in b.items(): out[e] = out.get(e, 0) - c
    return {e: c % mod for e, c in out.items() if c % mod}
def crit_levels(S, monos, m, nv):
    """sols[k] = all P (coefficients mod 2^k, supported on monos) with S*dP-P*dS = 0 mod 2^k for every variable"""
    sols = [[dict()]]
    for k in range(1, m + 1):
        mod = 1 << k; new = []
        for P0 in sols[-1]:
            for bits in range(1 << len(monos)):
                P = dict(P0)
                for i, e in enumerate(monos):
                    if (bits >> i) & 1: P[e] = (P.get(e, 0) + (1 << (k - 1))) % mod
                if all(not dp_sub(dp_mul(S, dp_der(P, v), mod), dp_mul(P, dp_der(S, v), mod), mod) for v in range(nv)):
                    new.append({e: c for e, c in P.items() if c})
        sols.append(new)
    return sols
def is_pow(P, S, m):
    """P/S mod 2 is a 2^m-th power in F_2(Y,..) iff P*S^(2^m-1) has every exponent divisible by 2^m (P nonzero mod 2)"""
    N = {e: c % 2 for e, c in P.items() if c % 2}
    if not N: return True
    S2 = {e: c % 2 for e, c in S.items() if c % 2}
    for _ in range((1 << m) - 1): N = dp_mul(N, S2, 2)
    return all(all(k % (1 << m) == 0 for k in e) for e in N)
def sig(P): return frozenset(e for e, c in P.items() if c % 2)
def run_criterion():
    S2 = {(0, 0): 1, (1, 0): 1, (0, 1): 1}                       # S = 1+Y+Z
    mon2 = [(i, j) for i in range(4) for j in range(4) if i + j <= 3]
    L2 = crit_levels(S2, mon2, 2, 2)
    check("criterion m=1 (2 vars, S=1+Y+Z, total degree<=3): every solution of d(P/S)=0 mod 2 has P/S a square", all(is_pow(P, S2, 1) for P in L2[1]), "solutions=%d" % len(L2[1]))
    lev = 1 if PERT else 2
    check("criterion m=2: every solution of d(P/S)=0 mod 4 has P/S a 4th power", all(is_pow(P, S2, 2) for P in L2[lev]), "solutions=%d" % len(L2[lev]))
    lifted = {sig(P) for P in L2[2]}
    sharp = [P for P in L2[1] if not is_pow(P, S2, 2) and sig(P) not in lifted]
    check("criterion m=2 sharp: a mod-2 solution with P/S not a 4th power exists and does not lift mod 4", len(sharp) > 0, "witnesses=%d" % len(sharp))
    S1 = {(0,): 1, (1,): 1}; mon1 = [(i,) for i in range(6)]       # S = 1+Y, degree<=5
    L3 = crit_levels(S1, mon1, 3, 1)
    lev3 = 2 if PERT else 3
    check("criterion m=3 (1 var, S=1+Y, degree<=5): every solution of d(P/S)=0 mod 8 has P/S an 8th power", all(is_pow(P, S1, 3) for P in L3[lev3]), "solutions=%d" % len(L3[lev3]))
    sharp3 = [P for P in L3[2] if not is_pow(P, S1, 3)]
    check("criterion m=3 sharp: a mod-4 solution (e.g. P/S=Y^4) that is not an 8th power exists", len(sharp3) > 0, "witnesses=%d" % len(sharp3))

def main():
    run_charts(); run_explicit(); run_grok(); run_pgl(); run_gf64(); run_inv_example(); run_criterion()
    npass = sum(RES); nfail = len(RES) - npass
    print("SUMMARY: %d PASS, %d FAIL" % (npass, nfail))
    print("ALL PASS" if nfail == 0 else "FAILURES PRESENT")
    return 0 if nfail == 0 else 1
if __name__ == "__main__":
    sys.exit(main())
