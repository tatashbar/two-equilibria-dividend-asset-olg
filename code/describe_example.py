"""Floating-point description of the whole set of equilibria of the example at k0 = 0.078
(computed, not proved).  For each initial price p0 it follows the equilibrium paths
(lower or upper first root, then the only root that allows a feasible next date) and reports
whether they stay feasible, where they go, and the initial bubble share.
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

import math

al, de, G, A, be, q, D, k0 = 0.12, 0.4, 1.02, 3.5, 0.99, 0.3, 3.08, 0.078
b = 1 - de
W = lambda k: A * (1 - al) * k ** al
R = lambda x: b + A * al * x ** (al - 1)
r = lambda x: R(x) / G
def H(x, p):
    z = G * x + p
    return z + R(x) * z * z / be
def Hx(x, p):
    z = G * x + p
    return G + (A * al * (al - 1) * x ** (al - 2) * z * z + 2 * G * R(x) * z) / be
def bis(f, a, c, n=200):
    fa = f(a)
    for _ in range(n):
        m = 0.5 * (a + c); fm = f(m)
        if (fm > 0) == (fa > 0): a, fa = m, fm
        else: c = m
    return 0.5 * (a + c)
argmin = lambda p: bis(lambda y: Hx(y, p), 1e-12, 1e4)
def roots(k, p):
    w = W(k)
    if p < 1e-3:   # tail: H(., p) is increasing on [0.05, inf) and has its relevant root there
        return None, bis(lambda y: H(y, p) - w, 0.05, 1e6)
    xm = argmin(p)
    if H(xm, p) > w: return None
    return bis(lambda y: H(y, p) - w, 1e-15, xm), bis(lambda y: H(y, p) - w, xm, 1e6)
d = lambda j: D * q ** j

def follow(p0, first, T=400):
    k, p, prod = k0, p0, 1.0
    for t in range(1, T + 1):
        rt = roots(k, p)
        if rt is None: return dict(fate='no root', t=t)
        x = rt[first] if t == 1 else rt[1]
        pn = r(x) * p - d(t)
        if pn <= 0: return dict(fate='price turns negative', t=t)
        if pn >= W(x): return dict(fate='price exceeds next wage', t=t)
        prod *= r(x); k, p = x, pn
        if t >= 60 and d(t + 1) < 1e-300: break
    # bubble share: b0 = b_T / prod r, b_T ~ p_T - (small fundamental tail)
    return dict(fate='feasible', k=k, p=p, share=(p / prod) / p0)

pf = bis(lambda p: H(argmin(p), p) - W(k0), 0.3, 0.9)
PC = bis(lambda p: 1 if follow(p, 1)['fate'] == 'feasible' else -1, 0.585, pf - 1e-13, 80)
PL = bis(lambda p: 1 if follow(p, 0, 120)['fate'] == 'feasible' else -1, 0.585, pf - 1e-13, 80)
print('fold price p_f (largest initial price with a first root) = %.9f' % pf)
print('P_C (lower end of the upper branch)                    = %.9f' % PC)
print('P_L (lower end of the lower branch, 120 dates)          = %.9f' % PL)
print('bubbly steady state: k = %.6f (R = G), no-asset steady state k_a by bisection = %.6f' % (
    bis(lambda k: R(k) - G, 0.01, 100), bis(lambda k: H(k, 0) - W(k), 0.01, 100)))
print()
print('   p0        branch  fate                     k_T        p_T        initial bubble share')
for p0 in (PL + 1e-7, 0.5870, 0.5872, PC + 1e-9, 0.5873, 0.5874, 0.5875, 0.5876, 0.5877, pf - 1e-9):
    for first, nm in ((0, 'lower'), (1, 'upper')):
        o = follow(p0, first)
        if o['fate'] == 'feasible':
            print('%.9f  %s  %-22s  %.6f  %.3e  %.5f' % (p0, nm, o['fate'], o['k'], o['p'], o['share']))
        else:
            print('%.9f  %s  %-22s  (date %d)' % (p0, nm, o['fate'], o['t']))

print()
print('Paths for p0 = 0.5875 (coordinates for Figure 2): t, k_t and p_t for the smaller and the larger k_1')
for first, nm in ((0, 'smaller'), (1, 'larger')):
    k, p = k0, 0.5875
    pts_k, pts_p = ['(0,%.4f)' % k], ['(0,%.4f)' % p]
    for t in range(1, 31):
        rt = roots(k, p)
        x = rt[first] if t == 1 else rt[1]
        p = r(x) * p - d(t); k = x
        pts_k.append('(%d,%.4f)' % (t, k)); pts_p.append('(%d,%.4f)' % (t, p))
    print(nm, 'k:', ' '.join(pts_k))
    print(nm, 'p:', ' '.join(pts_p))
_save('describe_example.out')
