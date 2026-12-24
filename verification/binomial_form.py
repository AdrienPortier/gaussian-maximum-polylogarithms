"""Theorem 1.2 written with binomial coefficients, and the constants kappa_k = (2k)! U_{k-1} / 4^k.

E max(G_1,...,G_n) = pi^(-1/2) * sum_{k=1}^{floor(n/2)} (C(n,2k) + [n = 2k]) * kappa_k.
The constants are computed from n = 2k by quadrature and the formula is then checked for every n <= 25,
including the odd n, which were not used. The script also checks the one-term form given by Afonja's
formula (3.1) for independent variables: E max = n(n-1)/(2 sqrt(pi)) P(Z_1 > 0, ..., Z_{n-2} > 0), where the
Z_i are standard Gaussian with all correlations 1/3 (checked here for n <= 5, where the orthant
probability is elementary).
"""
from math import comb
import mpmath as mp

mp.mp.dps = 40


def emax(n):
    f = lambda x: x * mp.npdf(x) * mp.ncdf(x) ** (n - 1)
    return n * mp.quad(f, [-mp.inf, -5, -2, 0, 2, 5, mp.inf])


def b(n, k):
    return comb(n, 2 * k) + (1 if n == 2 * k else 0)


kappa = {}
for k in range(1, 13):
    n = 2 * k
    kappa[k] = (mp.sqrt(mp.pi) * emax(n) - sum(b(n, j) * kappa[j] for j in range(1, k))) / b(n, k)

assert abs(kappa[1] - mp.mpf(1) / 2) < mp.mpf(10) ** -30
assert abs(kappa[2] + 3 / mp.pi * mp.atan(1 / mp.sqrt(2))) < mp.mpf(10) ** -30
worst = 0
for n in range(2, 26):
    pred = sum(b(n, k) * kappa[k] for k in range(1, n // 2 + 1)) / mp.sqrt(mp.pi)
    worst = max(worst, abs(pred - emax(n)))
print('binomial form, n <= 25: largest error %s' % mp.nstr(worst, 3))
# one-term form for n <= 5: orthant probabilities of dimension 0, 1, 2, 3 with correlations 1/3
p = [1, mp.mpf(1) / 2, mp.mpf(1) / 4 + mp.asin(mp.mpf(1) / 3) / (2 * mp.pi), mp.mpf(1) / 8 + 3 * mp.asin(mp.mpf(1) / 3) / (4 * mp.pi)]
for n in range(2, 6):
    assert abs(n * (n - 1) / (2 * mp.sqrt(mp.pi)) * p[n - 2] - emax(n)) < mp.mpf(10) ** -30
print('one-term form checked for n <= 5')
for k in range(1, 13):
    print('kappa_%-2d = %s' % (k, mp.nstr(kappa[k], 15)))
