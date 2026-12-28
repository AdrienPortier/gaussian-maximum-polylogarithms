"""Figures of the README that explain the quadrangulation formula (octagon, q = 3, n = 8 variables).

Usage: python concept_figures.py [output folder]   (default: ../assets)
"""
import os, sys
from fractions import Fraction
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch

plt.rcParams.update({'font.family': 'serif', 'font.size': 11, 'text.usetex': True,
                     'text.latex.preamble': r'\usepackage[T1]{fontenc}\usepackage{lmodern,amsmath}'})
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets')
ROOT_FILL, EVEN_FILL, INK, GREY = '#b8d0eb', '#eef3f8', '#1f2328', '#57606a'
HATCH_EDGE, STRICT_COL = '#8c959f', '#d95f02'


def quadrangulations(i, j):
    """All quadrangulations of the polygon with vertices i < ... < j, as lists of quadrilaterals (v0, v1, v2, v3)."""
    if j - i == 1:
        return [[]]
    out = []
    for a in range(i + 1, j, 2):
        for b in range(a + 1, j, 2):
            for left in quadrangulations(i, a):
                for mid in quadrangulations(a, b):
                    for right in quadrangulations(b, j):
                        out.append([(i, a, b, j)] + left + mid + right)
    return out


def parent(Q, v):
    """The quadrilateral on the other side of the side {v0, v3} (None for the root)."""
    for w in Q:
        if w != v and any((w[s], w[s + 1]) == (v[0], v[3]) for s in range(3)):
            return w
    return None


def positions(N, r=1.0):
    return {i: r * np.array([np.cos(np.radians(270 - 180 / (N + 1) - 360 / (N + 1) * i)),
                             np.sin(np.radians(270 - 180 / (N + 1) - 360 / (N + 1) * i))]) for i in range(N + 1)}


def draw(ax, Q, N, r=1.0, names=True, numbers=True, tree=True, lw=1.4, fs=11, arrow_labels=False):
    P = positions(N, r)
    for v in Q:
        odd = v[0] % 2 == 1
        root = v[0] == 0 and v[3] == N
        face = 'white' if odd else (ROOT_FILL if root else EVEN_FILL)
        if odd:
            ax.add_patch(Polygon([P[k] for k in v], closed=True, facecolor='white', edgecolor=HATCH_EDGE,
                                 lw=0.4, hatch='///', zorder=1))
            ax.add_patch(Polygon([P[k] for k in v], closed=True, facecolor='none', edgecolor=INK, lw=lw, zorder=2))
        else:
            ax.add_patch(Polygon([P[k] for k in v], closed=True, facecolor=face, edgecolor=INK, lw=lw, zorder=1))
    ax.plot([P[0][0], P[N][0]], [P[0][1], P[N][1]], color=INK, lw=3.2 * lw / 1.4, solid_capstyle='round', zorder=3)
    centre = {v: np.mean([P[k] for k in v], axis=0) for v in Q}
    if tree:
        for v in Q:
            w = parent(Q, v)
            if w is not None:
                strict = (w[0] % 2 == 1)
                col = STRICT_COL if strict else INK
                ls = (0, (3.2, 2.0)) if strict else '-'
                ax.add_patch(FancyArrowPatch(centre[w], centre[v], arrowstyle='-|>', mutation_scale=8 + 4 * lw,
                                             color=col, lw=lw * 1.05, linestyle=ls,
                                             shrinkA=6 * lw, shrinkB=6 * lw, zorder=4))
                if arrow_labels:
                    mid = 0.5 * (centre[w] + centre[v])
                    ax.text(mid[0] + 0.14, mid[1], r'$<$' if strict else r'$\le$', ha='left', va='center',
                            fontsize=fs, color=col,
                            bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.9), zorder=6)
        for v in Q:
            ax.plot(*centre[v], 'o', ms=3.5 * lw, color=INK, zorder=5)
    if names:
        for v in Q:
            c = centre[v]
            ax.text(c[0], c[1] - 0.17 * r, ''.join(map(str, v)), ha='center', va='top', fontsize=fs,
                    bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none'), zorder=6)
    if numbers:
        for k, p in P.items():
            ax.text(*(p * 1.13), str(k), ha='center', va='center', fontsize=fs)
    ax.set_aspect('equal'); ax.axis('off')
    return centre


def cross_ratio(x, v):
    a, b, c, d = (x[k] for k in v)
    return Fraction((b - a) * (d - c), (c - b) * (d - a))


# configuration of eight independent variables: (x_0, ..., x_7) = (0, 1, 2, 3, 4, 5, 6, 8)
X = [0, 1, 2, 3, 4, 5, 6, 8]
Q = [(0, 1, 6, 7), (1, 2, 5, 6), (2, 3, 4, 5)]
K = {(0, 1, 6, 7): 5, (1, 2, 5, 6): 3, (2, 3, 4, 5): 1}

# ---------- Figure 1: one quadrangulation, read step by step ----------
fig = plt.figure(figsize=(10.6, 13.8))
ax = fig.add_axes([0.18, 0.625, 0.64, 0.34])
centre = draw(ax, Q, 7, names=False, fs=14, arrow_labels=True)
for v, k in K.items():
    c = centre[v]
    ax.text(c[0] - 0.09, c[1], ''.join(map(str, v)), fontsize=14, ha='right', va='center',
            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none'), zorder=6)
    ax.text(c[0] + 0.09, c[1], r'$k_{%s}=%d$' % (''.join(map(str, v)), k), fontsize=14, ha='left', va='center',
            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none'), zorder=6)
ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.25)
ax.set_title('(a) A quadrangulation of the octagon and its tree', fontsize=15, loc='left')

# legend of the fills and arrows
lg = fig.add_axes([0.05, 0.58, 0.90, 0.038]); lg.axis('off'); lg.set_xlim(0, 10); lg.set_ylim(0, 1)
for x0, face, hatch, text in ((0.1, ROOT_FILL, None, 'root (even)'), (2.05, EVEN_FILL, None, 'even'), (3.45, 'white', '///', 'odd')):
    if hatch:
        lg.add_patch(Polygon([[x0, .22], [x0 + .28, .22], [x0 + .28, .78], [x0, .78]], facecolor='white', edgecolor=HATCH_EDGE, hatch=hatch, lw=0.5))
        lg.add_patch(Polygon([[x0, .22], [x0 + .28, .22], [x0 + .28, .78], [x0, .78]], facecolor='none', edgecolor=INK, lw=1.0))
    else:
        lg.add_patch(Polygon([[x0, .22], [x0 + .28, .22], [x0 + .28, .78], [x0, .78]], facecolor=face, edgecolor=INK, lw=1.0))
    lg.text(x0 + .38, .5, text, va='center', fontsize=12.5)
lg.add_patch(FancyArrowPatch((4.75, .5), (5.35, .5), arrowstyle='-|>', mutation_scale=12, color=INK, lw=1.4))
lg.text(5.45, .5, r'even parent ($\le$)', va='center', fontsize=12.5)
lg.add_patch(FancyArrowPatch((7.45, .5), (8.05, .5), arrowstyle='-|>', mutation_scale=12, color=STRICT_COL, lw=1.4, linestyle=(0, (3.2, 2.0))))
lg.text(8.15, .5, r'odd parent ($<$)', va='center', fontsize=12.5, color=STRICT_COL)

# (b) the number line and the cross-ratios
nb = fig.add_axes([0.03, 0.31, 0.94, 0.235]); nb.axis('off')
nb.set_xlim(-0.6, 8.6); nb.set_ylim(-1.9, 2.75)
nb.plot([-0.4, 8.4], [0, 0], color=INK, lw=1.2)
for i, x in enumerate(X):
    nb.plot([x, x], [-0.12, 0.12], color=INK, lw=1.2)
    nb.text(x, -0.32, r'$x_%d=%d$' % (i, x), ha='center', va='top', fontsize=13)
v = (1, 2, 5, 6)
def bracket(a, b, y, text, up=True):
    s = 1 if up else -1
    nb.plot([X[a], X[a], X[b], X[b]], [y - s * 0.12, y, y, y - s * 0.12], color=INK, lw=1.1)
    nb.text((X[a] + X[b]) / 2, y + s * 0.1, text, ha='center', va='bottom' if up else 'top', fontsize=13)
bracket(1, 2, 0.55, r'$x_2-x_1=1$'); bracket(5, 6, 0.55, r'$x_6-x_5=1$')
bracket(2, 5, 1.25, r'$x_5-x_2=3$')
bracket(1, 6, -1.25, r'$x_6-x_1=5$', up=False)
nb.set_title(r'(b) Cross-ratio of the quadrilateral $1256$ for $n=8$ independent variables', fontsize=15, loc='left')
nb.text(8.5, 2.05, r'$c_{1256}=\dfrac{(x_2-x_1)(x_6-x_5)}{(x_5-x_2)(x_6-x_1)}=\dfrac{1\cdot1}{3\cdot5}=\dfrac{1}{15}$',
        ha='right', va='center', fontsize=14)

# (c) the table of the three quadrilaterals (manifestly real factors)
tb = fig.add_axes([0.03, 0.01, 0.94, 0.255]); tb.axis('off'); tb.set_xlim(0, 10); tb.set_ylim(-1.85, 4.6)
tb.set_title(r'(c) Real factor of each quadrilateral: $\varepsilon_v\,\frac{(-1)^{(k_v+1)/2}}{k_v}\,c_v^{\varepsilon_v k_v/2}$', fontsize=15, loc='left')
cols = [0.1, 1.3, 3.1, 4.6, 5.9]
for xc, h in zip(cols, ['$v$', 'parity $\\varepsilon_v$', 'cross-ratio $c_v$', 'label $k_v$', 'real factor in the product']):
    tb.text(xc, 4.0, h, fontsize=13, va='center', color=GREY)
tb.plot([0, 10], [3.65, 3.65], color=INK, lw=0.8)
for row, v in enumerate(Q):
    y = 3.02 - 0.95 * row
    eps = 1 if v[0] % 2 == 0 else -1
    c = cross_ratio(X, v)
    kv = K[v]
    sign = eps * ((-1) ** ((kv + 1) // 2))
    sgn_str = '+' if sign > 0 else '-'
    exp_str = ('%d/2' % kv) if eps == 1 else ('-%d/2' % kv)
    tb.text(cols[0], y, ''.join(map(str, v)), fontsize=13.5, va='center')
    tb.text(cols[1], y, ('$+1$ (even)' if eps == 1 else '$-1$ (odd)'), fontsize=13.5, va='center')
    tb.text(cols[2], y, r'$%d/%d$' % (c.numerator, c.denominator), fontsize=13.5, va='center')
    tb.text(cols[3], y, '$%d$' % kv, fontsize=13.5, va='center')
    tb.text(cols[4], y, r'$%s\dfrac{1}{%d}\,(%d/%d)^{%s}$' % (sgn_str, kv, c.numerator, c.denominator, exp_str),
            fontsize=13.5, va='center')
tb.plot([0, 10], [0.55, 0.55], color=INK, lw=0.8)
tb.text(0.1, 0.15, r'Admissible labels: odd, a child label $\leq$ an even parent label (solid arrow)', fontsize=13, va='center')
tb.text(0.1, -0.32, r'and $<$ an odd parent label (dashed arrow); here $3\leq5$ and $1<3$.', fontsize=13, va='center')
tb.text(0.1, -0.88, r'$U(x_0,\dots,x_7)=\bigl(\tfrac{2}{\pi}\bigr)^{3}\sum_{Q}\sum_{k}\prod_{v\in Q}\mathrm{factor}(v)$,', fontsize=13, va='center')
tb.text(0.1, -1.38, r'summed over the 12 quadrangulations $Q$ and all admissible labels $k$ (with analytic continuation outside $\mathcal{D}$).', fontsize=12.5, va='center')
fig.savefig(os.path.join(OUT, 'quadrangulation-reading.png'), dpi=150, facecolor='white')
plt.close(fig)

# ---------- Figure 2: the twelve quadrangulations of the octagon ----------
allQ = quadrangulations(0, 7)
assert len(allQ) == 12
fig, axes = plt.subplots(3, 4, figsize=(10.6, 9.0))
for a, Qi in zip(axes.flat, allQ):
    draw(a, Qi, 7, names=False, numbers=True, tree=True, lw=1.0, fs=11)
    a.set_xlim(-1.25, 1.25); a.set_ylim(-1.25, 1.25)
    a.set_title(' + '.join(''.join(map(str, v)) for v in Qi), fontsize=11.5)
fig.subplots_adjust(left=0.01, right=0.99, top=0.955, bottom=0.075, wspace=0.08, hspace=0.18)

# Bottom legend across the octagon grid
lg2 = fig.add_axes([0.04, 0.012, 0.92, 0.045]); lg2.axis('off'); lg2.set_xlim(0, 10); lg2.set_ylim(0, 1)
for x0, face, hatch, text in ((0.05, ROOT_FILL, None, 'root (even)'), (1.85, EVEN_FILL, None, 'even'), (3.10, 'white', '///', 'odd')):
    if hatch:
        lg2.add_patch(Polygon([[x0, .2], [x0 + .26, .2], [x0 + .26, .8], [x0, .8]], facecolor='white', edgecolor=HATCH_EDGE, hatch=hatch, lw=0.5))
        lg2.add_patch(Polygon([[x0, .2], [x0 + .26, .2], [x0 + .26, .8], [x0, .8]], facecolor='none', edgecolor=INK, lw=1.0))
    else:
        lg2.add_patch(Polygon([[x0, .2], [x0 + .26, .2], [x0 + .26, .8], [x0, .8]], facecolor=face, edgecolor=INK, lw=1.0))
    lg2.text(x0 + .35, .5, text, va='center', fontsize=12)
lg2.plot([4.15, 4.55], [.5, .5], color=INK, lw=3.0, solid_capstyle='round')
lg2.text(4.65, .5, r'root edge $\{0,7\}$', va='center', fontsize=12)
lg2.add_patch(FancyArrowPatch((6.35, .5), (6.90, .5), arrowstyle='-|>', mutation_scale=11, color=INK, lw=1.3))
lg2.text(6.98, .5, r'child $\le$ parent', va='center', fontsize=12)
lg2.add_patch(FancyArrowPatch((8.38, .5), (8.93, .5), arrowstyle='-|>', mutation_scale=11, color=STRICT_COL, lw=1.3, linestyle=(0, (3.2, 2.0))))
lg2.text(9.01, .5, r'child $<$ parent', va='center', fontsize=12, color=STRICT_COL)

fig.savefig(os.path.join(OUT, 'octagon-quadrangulations.png'), dpi=150, facecolor='white')
plt.close(fig)
print('wrote', OUT)
