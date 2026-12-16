"""Computer-assisted proof for the numerical example (two equilibria with one initial price).

Model: Cobb-Douglas production, log utility when young, CRRA 2 when old, deterministic
dividends d_t = D q^t per young.  Equilibrium paths solve
    H(k_{t+1}, p_t) = W(k_t),   p_{t+1} = r(k_{t+1}) p_t - d_{t+1},
    H(x, p) = G x + p + R(x) (G x + p)^2 / beta.
All checks use outward-rounded interval arithmetic (mpmath.iv).  Floating point is used only
to propose brackets and cutoffs, which are then verified with intervals.
"""

import os as _os, sys as _sys, builtins as _bi
_OUT = []
def print(*a, **k):
    _bi.print(*a, **k, flush=True)
    _OUT.append(' '.join(str(x) for x in a))
def _save(name):
    d = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'results')
    _os.makedirs(d, exist_ok=True)
    with open(_os.path.join(d, name), 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(_OUT) + '\n')

import sys, math
from mpmath import iv, mp

iv.dps = 40
mp.dps = 40

S = lambda s: iv.mpf(s)
# ---- parameters (decimal strings, enclosed exactly by intervals) ----
PAR = dict(alpha='0.12', delta='0.4', G='1.02', A='3.5', beta='0.99', q='0.3', D='3.08', k0='0.078')
al, de, G, A, be, q, D, k0 = (S(PAR[k]) for k in ('alpha', 'delta', 'G', 'A', 'beta', 'q', 'D', 'k0'))
b = 1 - de

def W(k):
    return A * (1 - al) * iv.exp(al * iv.log(k))

def R(x):
    return b + A * al * iv.exp((al - 1) * iv.log(x))

def Rprime(x):
    return A * al * (al - 1) * iv.exp((al - 2) * iv.log(x))

def r(x):
    return R(x) / G

def H(x, p):
    z = G * x + p
    return z + R(x) * z * z / be

def Hx(x, p):
    z = G * x + p
    return G + (Rprime(x) * z * z + 2 * G * R(x) * z) / be

def d(j):
    return D * q ** j

def lt(X, Y):
    return (X < Y) is True

def lo(X):
    return iv.mpf(X.a)

def hi(X):
    return iv.mpf(X.b)

# ---- floating point helpers (proposals only) ----
fl = {k: float(v) for k, v in PAR.items()}
fb = 1 - fl['delta']
def fW(k): return fl['A'] * (1 - fl['alpha']) * k ** fl['alpha']
def fR(x): return fb + fl['A'] * fl['alpha'] * x ** (fl['alpha'] - 1)
def fH(x, p):
    z = fl['G'] * x + p
    return z + fR(x) * z * z / fl['beta']
def fHx(x, p):
    z = fl['G'] * x + p
    return fl['G'] + (fl['A'] * fl['alpha'] * (fl['alpha'] - 1) * x ** (fl['alpha'] - 2) * z * z
                      + 2 * fl['G'] * fR(x) * z) / fl['beta']
def bis(f, a, c, n=200):
    fa = f(a)
    for _ in range(n):
        m = 0.5 * (a + c)
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            c = m
    return 0.5 * (a + c)
def fargmin(p): return bis(lambda y: fHx(y, p), 1e-12, 1e4)
def froots(k, p):
    w = fW(k); xm = fargmin(p)
    if fH(xm, p) >= w:
        return None
    return bis(lambda y: fH(y, p) - w, 1e-15, xm), bis(lambda y: fH(y, p) - w, xm, 1e6), xm

def mpf_str(x):
    return repr(float(x))

# ---- tail constants ----
TAIL = dict(L='1.2', U='1.5', pbar='0.12', ell='0.05')
L, U, pbar, ell = (S(TAIL[k]) for k in ('L', 'U', 'pbar', 'ell'))

def tail_checks(dbar):
    """Checks of the tail lemma that do not depend on the entry box. dbar bounds all later dividends."""
    rho = r(U)          # r is decreasing: min over I
    rmax = r(L)
    ok = {}
    ok['rmax<1'] = lt(rmax, S(1))
    ok['rho>q'] = lt(q, rho)
    ok['H(L,pbar)<W(L)'] = lt(H(L, pbar), W(L))
    ok['H(U,0)>W(U)'] = lt(W(U), H(U, S(0)))
    y = G * (W(ell) + dbar) / R(ell)
    ok['B(ell)<W(L)'] = lt(H(ell, y), W(L))
    # H_x(ell, p) is a concave quadratic in z = G ell + p: check the two endpoints of p in [0,pbar]
    ok['Hx(ell,0)>0'] = lt(S(0), Hx(ell, S(0)))
    ok['Hx(ell,pbar)>0'] = lt(S(0), Hx(ell, pbar))
    ok['investment G L > b U'] = lt(b * U, G * L)
    return ok, rho, rmax

def certify(pa, pb, verbose=False, Tmax=60):
    """Certify both equilibria for all p0 in [pa,pb] (decimal strings). Returns dict of results."""
    P0 = iv.mpf([pa, pb])
    K0 = k0
    fk0 = float(fl['k0'])
    res = {}
    # first-date brackets
    rA = froots(fk0, float(pb)); rB = froots(fk0, float(pa))
    if rA is None or rB is None:
        return None
    # lower root increases in p, upper root decreases in p
    lo_lo, lo_hi = rB[0], rA[0]
    up_lo, up_hi = rA[1], rB[1]
    pad = 1e-12
    y1, y2 = S(mpf_str(lo_lo * (1 - pad))), S(mpf_str(lo_hi * (1 + pad)))
    x1, x2 = S(mpf_str(up_lo * (1 - pad))), S(mpf_str(up_hi * (1 + pad)))
    Plo, Phi = lo(P0), hi(P0)
    checks = [lt(W(K0), H(y1, Plo)), lt(H(y2, Phi), W(K0)), lt(H(x1, Phi), W(K0)), lt(W(K0), H(x2, Plo)),
              lt(y1, y2), lt(y2, x1), lt(x1, x2)]
    if not all(checks):
        res['first_date'] = False
        return res
    res['first_date'] = True
    res['k1_lower'] = (y1, y2); res['k1_upper'] = (x1, x2)
    out = {}
    for name, (a1, a2) in (('lower', (y1, y2)), ('upper', (x1, x2))):
        X = iv.mpf([a1.a, a2.b])
        P = r(X) * P0 - d(1)
        K = X
        prod_r = r(X)
        inv_ok = lt(b * K0, G * lo(X))
        t = 1
        path = [(K, P)]
        status = None
        while t < Tmax:
            if not lt(S(0), lo(P)):
                status = 'price not certified positive at t=%d' % t
                break
            # tail entry?
            dbar = d(t + 1)
            ok, rho, rmax = tail_checks(dbar)
            Sx = dbar / (rho - q)
            if all(ok.values()) and lt(L, lo(K)) and lt(hi(K), U) and lt(hi(P), pbar) and lt(Sx, lo(P)):
                status = 'tail'
                break
            # continuation step: exclusion cutoff and upper-root bracket
            fKlo, fKhi = float(mp.mpf(K.a)), float(mp.mpf(K.b))
            fPlo, fPhi = float(mp.mpf(P.a)), float(mp.mpf(P.b))
            rr1 = froots(fKlo, fPhi); rr2 = froots(fKhi, fPlo)
            if rr1 is None or rr2 is None:
                status = 'no float root at t=%d' % t
                break
            u1 = S(mpf_str(rr1[1] * (1 - pad))); u2 = S(mpf_str(rr2[1] * (1 + pad)))
            if not (lt(u1, u2) and lt(H(u1, hi(P)), W(lo(K))) and lt(W(hi(K)), H(u2, lo(P)))):
                status = 'upper bracket failed at t=%d' % t
                break
            # cutoff c: between the roots and with infeasible next price for every x <= c
            c_ok = None
            cmax = min(rr1[2], rr2[2])
            for j in range(400):
                c = cmax * 0.97 ** j
                C = S(mpf_str(c))
                if lt(H(C, hi(P)), W(lo(K))) and lt(W(C), r(C) * lo(P) - d(t + 1)):
                    c_ok = C
                    break
            if c_ok is None:
                status = 'no exclusion cutoff at t=%d' % t
                break
            X = iv.mpf([u1.a, u2.b])
            inv_ok = inv_ok and lt(b * hi(K), G * lo(X))
            P = r(X) * P - d(t + 1)
            K = X
            prod_r = prod_r * r(X)
            t += 1
            path.append((K, P, c_ok))
        if status != 'tail':
            out[name] = dict(status=status, t=t)
            continue
        T = t
        dbar = d(T + 1)
        ok, rho, rmax = tail_checks(dbar)
        Sx = dbar / (rho - q)
        bT_lo = P - Sx           # b_T >= p_T - S
        b0 = iv.mpf([lo(bT_lo).a, hi(P).b]) / prod_r
        share = b0 / P0
        out[name] = dict(status='tail', T=T, K_T=K, P_T=P, S=Sx, rho=rho, rmax=rmax,
                         bubble0=b0, share0=share, invest_ok=inv_ok, tail_ok=ok, path=path)
    res.update(out)
    return res

def fmt(X, n=6):
    return '[%s, %s]' % (mp.nstr(mp.mpf(X.a), n), mp.nstr(mp.mpf(X.b), n))

if __name__ == '__main__':
    assert iv.dps == 40
    pa, pb, N = (sys.argv[1], sys.argv[2], int(sys.argv[3])) if len(sys.argv) > 3 else ('0.5874', '0.5877', 300)
    a, c = mp.mpf(pa), mp.mpf(pb)
    print('parameters', PAR, 'tail', TAIL)
    allok = True
    share_lo = {'lower': None, 'upper': None}; share_hi = {'lower': None, 'upper': None}
    Tmax_seen = 0
    k1 = {'lower': [None, None], 'upper': [None, None]}
    for i in range(N):
        sa = mp.nstr(a + (c - a) * i / N, 30); sb = mp.nstr(a + (c - a) * (i + 1) / N, 30)
        res = certify(sa, sb)
        good = res is not None and res.get('first_date') and all(
            res[nm]['status'] == 'tail' and res[nm]['invest_ok'] and all(res[nm]['tail_ok'].values())
            and lt(S(0), lo(res[nm]['bubble0'])) for nm in ('lower', 'upper'))
        if not good:
            allok = False
            print('FAIL on', sa, sb, None if res is None else {k: (v['status'] if isinstance(v, dict) else v) for k, v in res.items()})
            continue
        for nm in ('lower', 'upper'):
            sh = res[nm]['share0']
            share_lo[nm] = lo(sh) if share_lo[nm] is None or lt(lo(sh), share_lo[nm]) else share_lo[nm]
            share_hi[nm] = hi(sh) if share_hi[nm] is None or lt(share_hi[nm], hi(sh)) else share_hi[nm]
            Tmax_seen = max(Tmax_seen, res[nm]['T'])
            kk = res['k1_' + nm]
            k1[nm][0] = kk[0] if k1[nm][0] is None or lt(kk[0], k1[nm][0]) else k1[nm][0]
            k1[nm][1] = kk[1] if k1[nm][1] is None or lt(k1[nm][1], kk[1]) else k1[nm][1]
        if i in (0, N - 1):
            for nm in ('lower', 'upper'):
                rr = res[nm]
                print(f'  p0 in [{sa[:12]},{sb[:12]}] {nm}: T={rr["T"]} k_T={fmt(rr["K_T"])} p_T={fmt(rr["P_T"])} '
                      f'S={fmt(rr["S"])} bubble share={fmt(rr["share0"])}')
                for j, row in enumerate(rr['path'][:12], 1):
                    print('     t=%d k=%s p=%s' % (j, fmt(row[0], 8), fmt(row[1], 8)) + ('' if len(row) < 3 else ' (cutoff used at date %d: %s)' % (j - 1, mp.nstr(mp.mpf(row[2].a), 4))))
    print('ALL SUBINTERVALS CERTIFIED' if allok else 'SOME SUBINTERVALS FAILED')
    for nm in ('lower', 'upper'):
        if share_lo[nm] is not None:
            print(f'{nm} first root: k1 in [{mp.nstr(mp.mpf(k1[nm][0].a), 8)}, {mp.nstr(mp.mpf(k1[nm][1].b), 8)}], '
                  f'initial bubble share in [{mp.nstr(mp.mpf(share_lo[nm].a), 6)}, {mp.nstr(mp.mpf(share_hi[nm].b), 6)}]')
    print('largest entry date T =', Tmax_seen)
    ok, rho, rmax = tail_checks(d(Tmax_seen + 1))
    print('tail constants: rho =', fmt(rho), 'max r on I =', fmt(rmax), ok)
    for nm in ('lower', 'upper'):
        X = iv.mpf([k1[nm][0].a, k1[nm][1].b])
        print(f'{nm} first root: gross return R(k1) in {fmt(R(X))}, net investment G k1 - b k0 in {fmt(G * X - b * k0)}')
    # threshold of Theorem 1 (m = 0): smallest R with G al (b/G)^al <= (g-1)(1-al)^2 (R-b)^2 / (R (sqrt2+1)^2)
    lhs = G * al * iv.exp(al * iv.log(b / G))
    c = (1 - al) ** 2 / (iv.sqrt(S(2)) + 1) ** 2
    Rs = mp.findroot(lambda Rv: float(mp.mpf(lhs.a)) - float(mp.mpf(c.a)) * (Rv - 0.6) ** 2 / Rv, 2.0)
    print('Theorem 1 threshold for these parameters: folds with nonnegative net investment need R >= about', mp.nstr(Rs, 6))
    print('RESULT:', 'PASS' if allok else 'FAIL')
    _save('certify_example.out')
