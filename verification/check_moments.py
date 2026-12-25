"""Moments of Gaussian order statistics, singular covariance matrices, and monodromy.   python check_moments.py [PART]

Part 1: Theorem (independent variables), moments of G_(k) by the recursion and the functions U, against quadrature.
Part 2: orthant formula for vectors of deficient rank, and expected maximum for singular covariance matrices, against simulation.
Part 3: recursion for the moments E[X_(k) X_(l) ...] of dependent variables, against simulation.
Part 4: change of an orthant probability of dimension 4 along closed paths, by integration of Plackett's equation.
"""
import sys, math, itertools, functools, numpy as np
from check_polylog import cumint, dens, U, F, epsilon, V_quad, V_exact, w
PI = math.pi

# ---------- independent variables ----------
@functools.lru_cache(None)
def Us(s, q): return 1. if q == 0 else U([1.]*(2*q) + [float(s)])
@functools.lru_cache(None)
def K(s, N): return math.factorial(N) / (2**N * math.sqrt(s) * (2*PI)**((s-1)/2)) * sum(w(N-2*q) * Us(s, q) for q in range(N//2+1))
def M(p, s, N):
    if p < 0: return 0.
    if p == 0: return K(s, N)
    return ((p-1) * M(p-2, s, N) + (N * M(p-1, s+1, N-1) if N else 0.)) / s
def moment(n, k, p):
    return n * math.comb(n-1, k-1) * sum((-1)**j * math.comb(n-k, j) * M(p, 1, k-1+j) for j in range(n-k+1))

def part1():
    x = np.linspace(-10, 10, 40001); Phi = .5 + np.array([math.erf(t/math.sqrt(2)) for t in x])/2
    err = 0
    for n in range(2, 9):
        for k in range(1, n+1):
            for p in range(1, 5):
                ex = cumint(n*math.comb(n-1, k-1) * x**p * dens(x, 1) * Phi**(k-1) * (1-Phi)**(n-k), x)[-1]
                err = max(err, abs(ex - moment(n, k, p)))
    print('part 1: n = 2..8, all k, p = 1..4, largest error %.1e' % err)
    at = math.atan
    print('  E max^2, n = 5:', moment(5, 5, 2), 1 + 5*math.sqrt(3)/(2*PI)*(1 - 2/PI*at(math.sqrt(.6))))
    print('  E max^2, n = 6:', moment(6, 6, 2), 1 + 45/(2*math.sqrt(3)*PI)*(2/3 - 2/PI*at(math.sqrt(.6))))
    print('  U(0,1,2,3,4,7) by polylogarithms:', (F(np.array([0, 1, 2, 3, 4, 7.]), True)*(2/PI)**2).real, 'quadrature', Us(3, 2))
    for n in range(2, 9): print('  n = %d: E max %.6f, E max^2 %.6f, variance %.6f' % (n, moment(n, n, 1), moment(n, n, 2), moment(n, n, 2)-moment(n, n, 1)**2))

# ---------- general covariance ----------
TOL = 1e-9
def Vm(g): return .5 if len(g) == 1 else V_exact(g) if len(g) in (2, 3) else V_quad(g)
def orthant(C, lam=None):
    """P(Y_k >= 0 for all k), Y centered Gaussian with covariance C of any rank"""
    C = np.array(C, float); n = len(C); lam = np.ones(n) if lam is None else lam
    m = np.linalg.matrix_rank(C, tol=1e-8) if n else 0
    if m == 0: return 1.
    def rec(R, l, sign, S):
        v = lam @ R @ lam
        if l == m: return sign * Vm(-np.diff(S + [0.])[::-1])
        tot = 0; seen = []
        for k in range(n):
            if R[k, k] < TOL: continue
            if any(abs(R[k, j]) > 0 and R[k, j] > 0 and abs(R[k, j]**2 - R[k, k]*R[j, j]) < TOL for j in seen): continue
            seen.append(k); c = R[k] @ lam
            if abs(c) < TOL: continue
            tot += rec(R - np.outer(R[:, k], R[k]) / R[k, k], l+1, sign*np.sign(c), S + [v])
        return tot
    return rec(C, 0, 1., [])

def mixed(Sig, W, Y):
    """E[prod <W_i,X> 1{<Y_k,X> > 0 for all k}], X centered Gaussian with covariance Sig; rows of W and Y are the linear forms"""
    cY = Y @ Sig @ Y.T
    for i, j in itertools.combinations(range(len(Y)), 2):
        if cY[i, j] < 0 and abs(cY[i, j]**2 - cY[i, i]*cY[j, j]) < TOL: return 0.
    if len(W) == 0: return orthant(cY)
    tot = 0.; w1 = W[0]
    for i in range(1, len(W)): tot += w1 @ Sig @ W[i] * mixed(Sig, np.delete(W, [0, i], 0), Y)
    seen = []
    for k in range(len(Y)):
        if any(cY[k, j] > 0 and abs(cY[k, j]**2 - cY[k, k]*cY[j, j]) < TOL for j in seen): continue
        seen.append(k); c = w1 @ Sig @ Y[k]
        if abs(c) < TOL: continue
        S2 = Sig - np.outer(Sig @ Y[k], Y[k] @ Sig) / cY[k, k]
        keep = [j for j in range(len(Y)) if Y[j] @ S2 @ Y[j] > TOL]
        tot += c / math.sqrt(2*PI*cY[k, k]) * mixed(S2, W[1:], Y[keep])
    return tot

def order_moment(Sig, ks):
    n = len(Sig); I = np.eye(n)
    return sum(mixed(Sig, I[[t[k-1] for k in ks]], np.array([I[t[i+1]] - I[t[i]] for i in range(n-1)])) for t in itertools.permutations(range(n)))
def emax(Sig):
    n = len(Sig); I = np.eye(n); tot = 0
    for i, j in itertools.combinations(range(n), 2):
        d = I[i]-I[j]; D = d @ Sig @ d; S2 = Sig - np.outer(Sig @ d, d @ Sig)/D
        Y = np.array([I[i]-I[k] for k in range(n) if k not in (i, j)]).reshape(-1, n)
        tot += math.sqrt(D/(2*PI)) * orthant(Y @ S2 @ Y.T)
    return tot

def part2():
    rng = np.random.default_rng(5)
    for n, r in ((4, 2), (5, 3), (6, 3), (6, 4)):
        A = rng.normal(size=(n, r)); A /= np.linalg.norm(A, axis=1)[:, None]      # points of a sphere: all are extreme points
        X = rng.normal(size=(2000000, r)) @ A.T; m = X.max(1)
        print('part 2: n = %d, rank of the differences %d: formula %.5f, simulation %.5f +- %.5f' % (n, np.linalg.matrix_rank(A[1:]-A[0]), emax(A @ A.T), m.mean(), m.std()/len(m)**.5))
    A = np.array([[1, 0], [0, 1], [-1, 0], [0, -1.]])                             # square: opposite and parallel differences
    print('part 2: square, formula %.6f, exact %.6f' % (emax(A @ A.T), 2/math.sqrt(PI)))

def part3():
    rng = np.random.default_rng(6)
    for n, r in ((3, 3), (4, 4), (4, 2), (5, 5)):
        A = rng.normal(size=(n, r)); Sig = A @ A.T; X = np.sort(rng.normal(size=(2000000, r)) @ A.T, 1)
        for ks in ([n], [n, n], [1, n], [2, 2, 3], [2, n, n, n]):
            if n == 5 and len(ks) > 2: continue
            v = np.prod(X[:, [k-1 for k in ks]], 1)
            print('part 3: n = %d, rank %d, k = %-12s formula %9.5f, simulation %9.5f +- %.5f' % (n, r, ks, order_moment(Sig, ks), v.mean(), v.std()/len(v)**.5))

def pairs(m): return list(itertools.combinations(range(m), 2))
def track(r2, s0):
    r = np.sqrt(r2.astype(complex)); d = np.abs(r[1:]-r[:-1]) > np.abs(r[1:]+r[:-1])
    s = np.concatenate([[1], np.where(np.cumsum(d) % 2, -1, 1)]); r = r*s
    return r if abs(r[0]-s0) < abs(r[0]+s0) else -r
def cont(Rs):
    """continue P_4 along a path of matrices Rs (N, 4, 4) that starts at a real correlation matrix"""
    N = len(Rs); P = np.zeros(N, complex); R0 = Rs[0].real
    a = {}
    for i, j in pairs(4):
        a[i, j] = Rs[:, i, j]
    tot = np.zeros(N, complex)
    for i, j in pairs(4):
        k, l = [t for t in range(4) if t not in (i, j)]
        D = 1-Rs[:, i, j]**2; rD = track(D, math.sqrt(D[0].real))
        def cc(p, q): return Rs[:, p, q] - (Rs[:, p, i]*Rs[:, i, q] + Rs[:, p, j]*Rs[:, j, q] - Rs[:, i, j]*(Rs[:, p, i]*Rs[:, j, q] + Rs[:, p, j]*Rs[:, i, q]))/D
        ckk, cll, ckl = cc(k, k), cc(l, l), cc(k, l)
        v = track(ckk*cll, math.sqrt((ckk*cll)[0].real)); w = track(ckk*cll-ckl**2, math.sqrt((ckk*cll-ckl**2)[0].real))
        z = w + 1j*ckl                                                            # exp(i arcsin rho) = z / v
        ang = np.concatenate([[0], np.cumsum(np.log((z[1:]/v[1:])/(z[:-1]/v[:-1])))])/1j
        P2 = .25 + (math.asin((ckl/v)[0].real) + ang)/(2*PI)
        f = P2/(2*PI*rD); x = Rs[:, i, j]
        tot += np.concatenate([[0], np.cumsum((f[1:]+f[:-1])/2*np.diff(x))])
    return tot
def part4():
    rng = np.random.default_rng(1); B = np.eye(4); B[0, 1] = B[1, 0] = .3; B[2, 3] = B[3, 2] = -.2
    E = rng.normal(size=(4, 4))*.05; E = (E+E.T)/2; np.fill_diagonal(E, 0); R0 = B+E
    def loop(i, j, M=60000):
        """rho_ij goes from its real value to a circle of radius about 2, turns once, and comes back"""
        b = R0[i, j]; s = np.linspace(0, 1, M); z = np.concatenate([b+2j*s, ((b+2j)*np.exp(2j*PI*s))[1:], (b+2j*s[::-1])[1:]])
        Rs = np.repeat(R0[None].astype(complex), len(z), 0); Rs[:, i, j] = Rs[:, j, i] = z; return Rs
    g1, g2 = loop(0, 1), loop(2, 3); v1, v2 = cont(g1)[-1], cont(g2)[-1]
    print('part 4: double variation of an orthant probability of dimension 4, expected +-1: %.6f and %.6f' % tuple((cont(np.concatenate(p))[-1]-v1-v2).real for p in ((g1, g2[1:]), (g2, g1[1:]))))

if __name__ == '__main__':
    parts = {'1': part1, '2': part2, '3': part3, '4': part4}
    for k in (sys.argv[1:] or '1234'): parts[k]()
