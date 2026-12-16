"""Illustration (not a proof) of the construction in the proof of Theorem 2.

Economy: full depreciation (delta = 1), alpha = 0.3, G = 1.02, A = 1, beta = 0.99, log utility when
young, CRRA 2 when old.  The fold is placed at the no-asset steady state k_a.  The program prints k_a,
p_f, k0*, the dividend parameters, and both equilibrium paths from an initial stock slightly above k0*.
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

import mpmath as mp
mp.mp.dps = 60
al, de, G, A, be = (mp.mpf(s) for s in ('0.3', '1', '1.02', '1', '0.99'))
b = 1 - de
W = lambda k: A * (1 - al) * k ** al
R = lambda x: b + A * al * x ** (al - 1)
r = lambda x: R(x) / G
H = lambda x, p: G * x + p + R(x) * (G * x + p) ** 2 / be
Hx = lambda x, p: mp.diff(lambda y: H(y, p), x)
ka = mp.findroot(lambda k: H(k, 0) - W(k), 0.1)
Rp = A * al * (al - 1) * ka ** (al - 2)
zf = (G * R(ka) + mp.sqrt(G**2 * R(ka)**2 - Rp * G * be)) / (-Rp)
pf = zf - G * ka
assert abs(Hx(ka, pf)) < mp.mpf('1e-30') and pf > 0
Wstar = H(ka, pf)
k0s = (Wstar / (A * (1 - al))) ** (1 / al)
print('k_a =', mp.nstr(ka, 10), ' r(k_a) =', mp.nstr(r(ka), 10), ' p_f =', mp.nstr(pf, 10), ' k0* =', mp.nstr(k0s, 10),
      ' k0*/k_a =', mp.nstr(k0s / ka, 6))
pbar = mp.mpf('0.1')
d1 = r(ka) * pf - pbar / 2
rho = r(ka * mp.mpf('1.1'))
q = mp.mpf('0.001')
D = d1 / q
print('d_1 =', mp.nstr(d1, 8), ' q =', q, ' S =', mp.nstr(q * d1 / (rho - q), 6), '< pbar/4 =', pbar / 4)
k0 = k0s * (1 + mp.mpf('1e-6'))
w = W(k0)
lo_root = mp.findroot(lambda x: H(x, pf) - w, (ka * mp.mpf('0.99'), ka), solver='anderson')
hi_root = mp.findroot(lambda x: H(x, pf) - w, (ka, ka * mp.mpf('1.01')), solver='anderson')
for name, x in (('lower', lo_root), ('upper', hi_root)):
    k, p = x, r(x) * pf - D * q
    prod = r(x)
    for t in range(2, 400):
        x = mp.findroot(lambda y: H(y, p) - W(k), k)
        p = r(x) * p - D * q ** t
        prod *= r(x)
        k = x
        assert p > 0
        if t in (2, 5, 20, 100, 399):
            print(f'  {name}: t={t} k={mp.nstr(k, 10)} p={mp.nstr(p, 6)}')
    print(f'  {name} first root k1={mp.nstr(lo_root if name == "lower" else hi_root, 12)}; '
          f'initial bubble share (p_T / prod r / p_0) approx {mp.nstr(p / prod / pf, 6)}')
_save('illustrate_theorem2.out')
