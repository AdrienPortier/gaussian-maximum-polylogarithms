"""Values for the figure: expected maximum of n standard Gaussian variables, independent or dependent, n up to 100000.   python figure.py  (prints the TikZ code)"""
import sys, math, numpy as np
from scipy.stats import norm
xg, wg = np.polynomial.legendre.leggauss(16)
def nodes(a, b, k):                                              # composite Gauss rule with k cells on [a, b]
    e = np.linspace(a, b, k+1); h = (b-a)/k/2; return ((e[:-1]+h)[:, None]+h*xg).ravel(), np.tile(h*wg, k)
z, wz = nodes(-9, 12, 200)
def iid(n): F = np.exp(n*norm.logcdf(z)); return float(12-(wz*F).sum())              # E max = 12 - int_{-9}^{12} F(z) dz, up to a negligible error
def pair(n, r): return math.sqrt(1-r)*iid(n)                     # equal correlation r: common factor plus independent parts
def markov(ns, phi):
    """stationary Gaussian sequence with the correlation phi^|i-j|: P(max <= x) by powers of the transition kernel on [-8,x]"""
    x, wx = nodes(-5, 7.5, 7); F = {n: np.zeros(len(x)) for n in ns}; s = math.sqrt(1-phi**2)
    for i, c in enumerate(x):
        y, wy = nodes(-8, c, max(4, int((c+8)/(16*s/6))+3)); q = np.sqrt(wy); A = q[:, None]*norm.pdf((y[None, :]-phi*y[:, None])/s)/s*q; g = q*norm.pdf(y)      # A symmetrized by the stationary density below
        d = np.sqrt(norm.pdf(y)); A = d[:, None]*A/d; lam, U = np.linalg.eigh((A+A.T)/2); b = U.T@(q*d)
        for n in ns: F[n][i] = (b*b*np.sign(lam)**(n-1)*np.abs(lam)**(n-1)).sum()
    return {n: float(7.5-(wx*F[n]).sum()) for n in ns}
if __name__ == '__main__':
    ns = [2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]
    I = [iid(n) for n in ns]; H = [pair(n, .5) for n in ns]; M9 = markov(ns, .9); M99 = markov(ns, .99); T0 = markov((2, 10, 1000), .0)
    print('independent', dict(zip(ns, np.round(I, 4))), '\ncheck of the kernel method for phi=0', T0, '\nn=2: exact', math.sqrt(.1/math.pi), M9[2], math.sqrt(.01/math.pi), M99[2], '\nphi=.9', M9, '\nphi=.99', M99, file=sys.stderr)
    P = lambda v: ' '.join('(%d,%.4f)' % t for t in zip(ns, v)); g = np.geomspace(2, 1e5, 60)
    print(r'''\begin{tikzpicture}
\begin{axis}[illustration, width=12cm, height=7.6cm, xlabel={number $n$ of variables}, ylabel={expected maximum}, xmode=log, xmin=1.8, xmax=130000, ymin=0, ymax=5.9, legend style={at={(0.02,0.98)}, anchor=north west, fill=white}]
\addplot[reference] coordinates {%s};
\addplot[seriesone, series, mark=*, mark size=1.6pt] coordinates {%s};
\addplot[seriestwo, series, mark=square*, mark size=1.5pt] coordinates {%s};
\addplot[seriesthree, series, mark=triangle*, mark size=2pt] coordinates {%s};
\addplot[black!60, series, mark=diamond*, mark size=2pt] coordinates {%s};
\legend{$\sqrt{2\log n}$, independent, {correlation $0.9^{|i-j|}$}, {correlation $0.99^{|i-j|}$}, {correlation $0.5$ for all pairs}}
\end{axis}
\end{tikzpicture}''' % (' '.join('(%.5g,%.4f)' % (t, math.sqrt(2*math.log(t))) for t in g), P(I), P([M9[n] for n in ns]), P([M99[n] for n in ns]), P(H)))
