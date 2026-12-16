"""Numerical tests of the analytic statements (Lemma 2, Theorem 1, Proposition 2).

These are tests in high-precision arithmetic over random parameter draws, not proofs.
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

import random
import mpmath as mp

mp.mp.dps = 50
rng = random.Random(20261217)

def model(al, b, G, A, be, sig, g):
    a, m, kap = (g - 1) / sig, g / sig, be ** (-1 / sig)
    W = lambda k: A * (1 - al) * k ** al
    R = lambda x: b + A * al * x ** (al - 1)
    def H(x, p):
        z = G * x + p
        return z + kap * R(x) ** a * z ** m
    return W, R, H

def U(lo, hi):
    return mp.mpf(rng.uniform(lo, hi))

# ---------- Lemma 2: strict convexity of H(., p) when sigma <= 1 + alpha (g - 1) ----------
worst = mp.inf
viol_outside = 0
for i in range(2000):
    al, g = U(0.05, 0.6), U(1.05, 5)
    sig = U(0.2, 1) * (1 + al * (g - 1))
    b, G, A, be = U(0, 0.95), U(0.8, 1.5), U(0.5, 10), U(0.3, 1)
    W, R, H = model(al, b, G, A, be, sig, g)
    x, p = mp.exp(U(-8, 4)), mp.exp(U(-8, 3)) * rng.choice([0, 1])
    h2 = mp.diff(lambda y: H(y, p), x, 2)
    worst = min(worst, h2 / (abs(H(x, p)) / x ** 2))
    # outside the condition: look for a nonconvex point
    sig2 = (1 + al * (g - 1)) * U(1.2, 3)
    if sig2 < g:
        W2, R2, H2 = model(al, U(0, 0.1), G, A, be, sig2, g)
        for xx in (mp.mpf('1e-3'), mp.mpf('1e-6'), mp.mpf('1e-9')):
            if mp.diff(lambda y: H2(y, 0), xx, 2) < 0:
                viol_outside += 1
                break
print('Lemma 2: min of x^2 H_xx / H over 2000 draws inside the condition =', mp.nstr(worst, 6), '(must be > 0)')
print('         draws outside the condition with a nonconvex point found:', viol_outside)

# ---------- Theorem 1: barrier inequality ----------
def barrier_rhs(al, b, g, sig, Rv, mm):
    return (g - 1) * (1 - al) ** 2 * (Rv - b) ** 2 / (Rv * (mp.sqrt(g) + mp.sqrt((1 - mm) * sig)) ** 2)

viol = 0; tested = 0; folds = 0
for i in range(6000):
    al, g, sig = U(0.05, 0.5), U(1.05, 4), U(0.2, 3)
    b, G, A, be = U(0.05, 0.95), U(0.9, 1.3), U(0.5, 10), U(0.3, 1)
    W, R, H = model(al, b, G, A, be, sig, g)
    x, p = mp.exp(U(-6, 2)), mp.exp(U(-6, 2))
    k = (H(x, p) / (A * (1 - al))) ** (1 / al)      # chosen so that x is a root
    if G * x < b * k:
        continue
    tested += 1
    hx = mp.diff(lambda y: H(y, p), x)
    mm = U(0, 0.99)
    if hx <= mm * G:
        folds += 1
        if G * al * (b / G) ** al > barrier_rhs(al, b, g, sig, R(x), mm) * (1 + mp.mpf('1e-30')):
            viol += 1
print('Theorem 1: eligible roots tested', tested, '; with H_x <= mG:', folds, '; violations of the inequality:', viol)

# sharpness: the fold built in the proof (g > sigma): H_x = 0 at a root with R(x) = R,
# and G x >= b k exactly when the barrier inequality holds (equality when G x = b k)
maxerr = 0; agree = 0; n = 0
for i in range(400):
    al, g = U(0.05, 0.5), U(1.05, 4)
    sig = U(0.1, 0.99) * g
    b, G, be, Rv = U(0.05, 0.9), U(0.9, 1.3), U(0.3, 1), U(0.01, 6)
    Rv = b + Rv
    s = mp.sqrt(g) / (mp.sqrt(g) + mp.sqrt(sig))
    e = (1 - al) * (Rv - b) / Rv
    theta = (g - 1) * e / (g + sig * s / (1 - s))
    z = (be * ((1 - s) / s) ** sig / Rv ** (g - 1)) ** (1 / (g - sig))
    x = theta * z / G
    p = (1 - theta) * z
    A = (Rv - b) * x ** (1 - al) / al
    W, R, H = model(al, b, G, A, be, sig, g)
    k = (H(x, p) / (A * (1 - al))) ** (1 / al)
    hx = mp.diff(lambda y: H(y, p), x)
    maxerr = max(maxerr, abs(hx) / G, abs(R(x) / Rv - 1))
    n += 1
    ineq = G * al * (b / G) ** al <= barrier_rhs(al, b, g, sig, Rv, 0)
    agree += (ineq == (G * x >= b * k))
print('Theorem 1 sharpness: max |H_x|/G at constructed folds =', mp.nstr(maxerr, 5),
      '; investment sign agrees with the inequality in', agree, 'of', n)

# ---------- Proposition 2: folds at or above k_a need k/x > (g/((g-1)(1-alpha)))^(1/alpha) ----------
viol = 0; tested = 0
for i in range(6000):
    al, g = U(0.05, 0.5), U(1.05, 4)
    sig = U(0.2, 1) * (1 + al * (g - 1))
    b, G, A, be = U(0, 0.95), U(0.9, 1.3), U(0.5, 10), U(0.3, 1)
    W, R, H = model(al, b, G, A, be, sig, g)
    ka = mp.findroot(lambda lk: mp.log(H(mp.exp(lk), 0)) - mp.log(W(mp.exp(lk))), 0)
    ka = mp.exp(ka)
    x = ka * mp.exp(U(0, 3)); p = mp.exp(U(-4, 6))
    hx = mp.diff(lambda y: H(y, p), x)
    if hx <= 0:
        tested += 1
        k = (H(x, p) / (A * (1 - al))) ** (1 / al)
        if not k / x > (g / ((g - 1) * (1 - al))) ** (1 / al):
            viol += 1
print('Proposition 2: folds found at x >= k_a', tested, '; violations', viol)
_save('check_analytic.out')
