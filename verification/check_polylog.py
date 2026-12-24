"""Numerical checks for the article on the expected maximum of Gaussian variables.   python check_polylog.py"""
import itertools, math, numpy as np
PI = math.pi

def cumint(y, x):
    """cumulative integral on a uniform grid (cubic interpolation)"""
    h = x[1]-x[0]; inc = np.empty(len(y)-1); inc[1:-1] = h/24*(-y[:-3]+13*y[1:-2]+13*y[2:-1]-y[3:])
    inc[0] = h/24*(9*y[0]+19*y[1]-5*y[2]+y[3]); inc[-1] = h/24*(9*y[-1]+19*y[-2]-5*y[-3]+y[-4])
    return np.concatenate([[0], np.cumsum(inc)])

dens = lambda x, s: np.exp(-x*x/(2*s*s))/(s*math.sqrt(2*PI))

def U(gaps, M=20001):
    """E prod_i sgn(N_i-N_{i+1}) for independent centered N_i with variance 1/gap_i, by quadrature"""
    s = 1/np.sqrt(np.array(gaps, float)); x = np.linspace(-9*s.max(), 9*s.max(), M); g = np.ones(M)
    for si in s[:-1]:
        c = cumint(dens(x, si)*g, x); g = c[-1]-2*c
    return cumint(dens(x, s[-1])*g, x)[-1]

def V(gaps, M=20001):
    """P(N_1>...>N_m>0), by quadrature"""
    s = 1/np.sqrt(np.array(gaps, float)); x = np.linspace(0, 9*s.max(), M); h = np.ones(M)
    for si in s:
        c = cumint(dens(x, si)*h, x); h = c[-1]-c
    return h[0]

# ---------- sums over quadrangulations ----------
def quadrangulations(P):
    if len(P) == 2: return [None]
    return [((P[0], P[a], P[b], P[-1]), (t1, t2, t3)) for a in range(1, len(P)-1, 2) for b in range(a+1, len(P)-1, 2)
            for t1 in quadrangulations(P[:a+1]) for t2 in quadrangulations(P[a:b+1]) for t3 in quadrangulations(P[b:])]

K = np.arange(1, 241, 2); IK = np.array([1j**int(k % 4) for k in K])
def cross(x, v): a, b, c = np.diff([x[i] for i in v]); return a*c/(b*(a+b+c))
def labels(x, t):
    v, children = t; e = 1 if v[0] % 2 == 0 else -1; r = 1j*e*IK*cross(x, v)**(e*K/2)/K
    for w in children:
        if w is not None:
            c = np.cumsum(labels(x, w)); r = r*(c if e == 1 else np.concatenate([[0], c[:-1]]))
    return r
def epsilon(s):
    """epsilon algorithm: value of the analytic continuation of an alternating series"""
    e0 = [0j]*(len(s)+1); e1 = list(map(complex, s)); best = e1[-1]
    for j in range(len(s)-1):
        e0, e1 = e1, [e0[i+1]+1/(e1[i+1]-e1[i]) if e1[i+1] != e1[i] else e1[i+1] for i in range(len(e1)-1)]
        if j % 2 == 1 and e1: best = e1[-1]
    return best
def F(x, continuation=False):
    ts = quadrangulations(tuple(range(len(x))))
    return sum((epsilon(np.cumsum(labels(x, t))[:26]) if continuation else labels(x, t).sum()) for t in ts)
def Cmax(x):
    n = len(x); best = 0
    for p in range(1, n//2):
        for mid in itertools.combinations(range(1, n-1), 2*p):
            j = (0,)+mid+(n-1,)
            if all((j[i+1]-j[i]) % 2 for i in range(len(j)-1)):
                d = np.diff([x[i] for i in j]); best = max(best, d[::2].prod()/(d[1::2].prod()*(x[-1]-x[0])))
    return best

# ---------- positive series for V ----------
def V_series(gaps, kmax=4000):
    m = len(gaps); S = np.cumsum(np.array(gaps, float)[::-1]); r = S[:-1]/S[1:]
    k = np.arange(0, kmax+1); lw = np.zeros(kmax+1)                       # log of (k-1)!!/k!!

    for j in range(2, kmax+1): lw[j] = lw[j-2]+math.log((j-1)/j)
    a = np.where(k % 2 == 1, 1., 0.)*np.exp(lw+k/2*math.log(r[0])) if m > 1 else None
    if m == 1: return .5
    for i in range(1, m-1):
        c = np.concatenate([[0], np.cumsum(a)[:-1]]); a = np.where(k % 2 == (i+1) % 2, c, 0.)*np.exp(lw+k/2*math.log(r[i]))
    return (2*PI)**(-m/2)*(math.sqrt(PI/2) if m % 2 else 1.)*np.sqrt(1-r).prod()*a.sum()

def V_exact(gaps):
    """closed form for two and three variables"""
    g = list(gaps); at = lambda a, b, c: math.atan(math.sqrt(a*c/(b*(a+b+c))))*2/PI
    if len(g) == 2: return (1-math.atan(math.sqrt(g[0]/g[1]))*2/PI)/4
    return (1-at(*g)-math.atan(math.sqrt(g[1]/g[2]))*2/PI)/8

def orthant(R, lam, V=V_exact):
    m = len(R); tot = 0
    def cond(A):
        A = list(A); C = R-R[:, A]@np.linalg.solve(R[np.ix_(A, A)], R[A]) if A else R
        return lam@C@lam, C@lam
    for s in itertools.permutations(range(m)):
        sg = 1; S = []
        for j in range(m):
            v, c = cond(s[:j]); S.append(v); sg *= np.sign(c[s[j]])
        tot += sg*V(-np.diff(S+[0.])[::-1])
    return tot

def V_quad(gaps, M=6001):
    """P(N_1>...>N_m>0) by quadrature on a grid that is uniform in asinh(20 x)"""
    s = 1/np.sqrt(np.array(gaps, float)); u = np.linspace(0, math.asinh(20*9*s.max()/s.min()), M); x = np.sinh(u)*s.min()/20; j = np.cosh(u)*s.min()/20; h = np.ones(M)
    for si in s:
        c = cumint(dens(x, si)*h*j, u); h = c[-1]-c
    return h[0]

w = lambda N: 1. if N == 0 else 2.**(N-1)/math.factorial(N)
def emax(n, u): return math.factorial(n)/(2**(n-1)*math.sqrt(PI))*sum(w(n-2-2*q)*u(q) for q in range(n//2))

if __name__ == '__main__':
    rng = np.random.default_rng(3)
    print('Theorem 1, random points in the domain of convergence: largest error')
    for q, N in ((1, 5), (2, 5), (3, 4), (4, 1)):
        err = 0; c = 0
        while c < N:
            g = np.exp(rng.normal(0, .6, 2*q+1)); g[1::2] *= 4; g[3:-3] *= 2; x = np.concatenate([[0], np.cumsum(g)])
            if Cmax(x) < .7: c += 1; err = max(err, abs(F(x)*(2/PI)**q-U(g)))
        print('  q = %d, %d quadrangulations: %.1e' % (q, len(quadrangulations(tuple(range(2*q+2)))), err))
    pts = lambda q: np.array(list(range(2*q+1))+[2*q+2], float)
    up = {0: 1.}; up.update({q: (F(pts(q), True)*(2/PI)**q).real for q in (1, 2, 3)})
    print('Theorem 2 with polylogarithms, n = 2..9:', [round(emax(n, up.get), 7) for n in range(2, 10)])
    x = np.linspace(-9, 9, 40001); Phi = .5+np.array([math.erf(t/math.sqrt(2)) for t in x])/2
    ex = lambda n: cumint(n*x*dens(x, 1)*Phi**(n-1), x)[-1]
    print('direct quadrature:                      ', [round(ex(n), 7) for n in range(2, 10)])
    print('Proposition, positive series, n = 3..10:', [round(math.factorial(n)/(2*math.sqrt(PI))*V_series([n/((n-j)*(n-j+1)) for j in range(1, n-1)]), 7) for n in range(3, 11)], 'exact', round(ex(10), 7))
    g = np.exp(rng.normal(size=5)); print('series and quadrature for P(N_1>...>N_5>0):', V_series(g), V(g))
    err = 0
    for m in (2, 3):
        for _ in range(500):
            A = rng.normal(size=(m, m+1)); C = A@A.T; d = np.sqrt(np.diag(C)); R = C/np.outer(d, d)
            ex_ = .5**m+sum(math.asin(R[i, j]) for i, j in itertools.combinations(range(m), 2))/(2*PI if m == 2 else 4*PI)
            err = max(err, abs(orthant(R, np.exp(rng.normal(size=m)))-ex_))
    print('decomposition, 1000 random correlation matrices of size 2 and 3: %.1e' % err)
    for m in (4, 5):
        A = rng.normal(size=(m, m+1)); C = A@A.T; d = np.sqrt(np.diag(C)); R = C/np.outer(d, d)
        Y = rng.normal(size=(1500000, m))@np.linalg.cholesky(R).T
        print('size %d: two choices of the weights' % m, orthant(R, np.ones(m), V_quad), orthant(R, np.exp(rng.normal(size=m)/2), V_quad), 'simulation', (Y > 0).all(1).mean())
