# The Expected Maximum of Gaussian Variables by Multiple Polylogarithms

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/gaussian-maximum-polylogarithms.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

For three independent standard Gaussian variables, $\mathrm{E}[\max(G_1,G_2,G_3)]=3/(2\sqrt\pi)$. Elementary expressions of this kind exist up to five variables, and none is known from six variables on. The [manuscript](paper/gaussian-maximum-polylogarithms.pdf) gives a closed form for every $n$, for independent and for correlated variables with any covariance matrix, and for all moments of all order statistics. The expected maximum is a finite combination of multiple polylogarithms of weight at most $\lfloor n/2\rfloor-1$, and the terms are indexed by the quadrangulations of a polygon. This repository contains the [LaTeX source](paper/gaussian-maximum-polylogarithms.tex) and the scripts that compare the formulas with quadrature and simulation.

## Results

**Independent variables (Theorem 1.2).** For every $n\ge2$,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-max-n-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-max-n-light.svg">
    <img alt="Expected maximum of n independent standard Gaussian variables with binomial coefficients" src="assets/eq-max-n-light.svg">
  </picture>
</p>

The constants $\kappa_k$ do not depend on $n$. This is Theorem 1.2 of the manuscript, in which the weights $w_N=2^{N-1}/N!$ have been multiplied out. Here $U_q$ is the expectation of the product of the signs of the consecutive differences of $2q+1$ independent centered Gaussian variables with explicit variances (equations (1.1) and (1.7)), and Theorem 1.1 below writes it as a manifestly real sum of multiple polylogarithms of weight $q$. The first constants are $\kappa_1=1/2$, $\kappa_2=-(3/\pi)\arctan(1/\sqrt2)$, and $\kappa_3=(45/4)\,U_2$, where $U_2$ admits both a double-series expansion and an explicit closed form in terms of the classical dilogarithm $\mathrm{Li}_2$ (Example 1.2 and Table 2 of the manuscript). Their numerical values are

| *k* | 1 | 2 | 3 | 4 | 5 | 6 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| *κ<sub>k</sub>* | 0.5 | −0.587739828046 | 1.781081107223 | −10.102608597218 | 92.121543225469 | −1232.065297322620 |

For instance, $\mathrm{E}[\max(G_1,\dots,G_4)]=(6\kappa_1+2\kappa_2)/\sqrt\pi$ and $\mathrm{E}[\max(G_1,\dots,G_5)]=(10\kappa_1+5\kappa_2)/\sqrt\pi$. Each pair of sizes $n=2k$ and $n=2k+1$ brings exactly one new constant $\kappa_k$. Up to five variables only $\kappa_1$ and $\kappa_2$ occur, which is why elementary formulas exist there. For six and seven variables $\kappa_3$ enters:

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-max-6-7-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-max-6-7-light.svg">
    <img alt="Expected maximum of six and of seven independent standard Gaussian variables" src="assets/eq-max-6-7-light.svg">
  </picture>
</p>

From eight variables on, a constant of weight three appears, and every two further variables add one of higher weight. A formula with a bounded number of terms for all $n$ would require relations between constants of different weights. No such relation is known, so the sum over $k$ remains. The terms alternate in sign and grow quickly, and for large $n$ the series with positive terms of Proposition 1.4 is the stable way to compute.

**A formula with one term.** For independent variables, the formula of Afonja (1972), equation (3.1) of the manuscript, reads

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-one-term-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-one-term-light.svg">
    <img alt="Expected maximum as an orthant probability of variables with correlation one third" src="assets/eq-one-term-light.svg">
  </picture>
</p>

The probability on the right is an orthant probability in dimension $n-2$, which standard software computes numerically. It is a single term. The formula above writes it with the constants $\kappa_k$, and from six variables on it contains a constant of weight two.

**Quadrangulation formula (Theorem 1.1).** The number $U_q$ depends on $2q+2$ points $x_0\lt x_1\lt \dots\lt x_{2q+1}$; for the expected maximum they are $0,1,\dots,2q,2q+2$. The theorem writes $U_q$ as a sum over the quadrangulations of a convex polygon whose vertices $0,1,\dots,2q+1$ stand for these points.

- A *quadrangulation* cuts the polygon into $q$ quadrilaterals by diagonals that do not cross. The hexagon has 3 of them, the octagon 12, and the polygon with $2q+2$ vertices has $\frac{1}{2q+1}\binom{3q}{q}$.
- The quadrilateral that contains the side $\\{0,2q+1\\}$ is the *root*. Every other quadrilateral $v$, with vertices $v_0\lt v_1\lt v_2\lt v_3$, hangs from the quadrilateral across its side $\\{v_0,v_3\\}$, its *parent*. A quadrangulation is therefore a tree.
- The quadrilateral $v$ is *even* if $v_0$ is even and *odd* otherwise, and its *cross-ratio* is $c_v=\frac{(x_{v_1}-x_{v_0})(x_{v_3}-x_{v_2})}{(x_{v_2}-x_{v_1})(x_{v_3}-x_{v_0})}$.
- A *labeling* gives each quadrilateral an odd number $k_v$. It is *admissible* if the label of a child is at most the label of its parent, and strictly smaller when the parent is odd.
- Each quadrilateral contributes the manifestly real factor $\varepsilon_v\,\frac{(-1)^{(k_v+1)/2}}{k_v}\,c_v^{\varepsilon_v k_v/2}$, where $\varepsilon_v=\pm1$ is its parity, and $U_q$ is $(2/\pi)^q$ times the sum, over all quadrangulations and all admissible labelings, of the products of these factors.

![How one quadrangulation of the octagon enters the formula](assets/quadrangulation-reading.png)

> Made for this page (the manuscript includes an analogous step-by-step walkthrough for the hexagon in Figure 2). (a) One of the 12 quadrangulations of the octagon ($q=3$), which enter $U_3$ and hence the expected maximum of eight and of nine variables. The root contains the thick side $\\{0,7\\}$, and the arrows go from parent to child: solid arrows from an even parent impose $\le$, while dashed orange arrows from an odd (hatched) parent impose $<$. (b) The cross-ratio of $1256$ at the points $(0,1,\dots,6,8)$ of eight independent variables. (c) The three real factors of this quadrangulation for the labels $5$, $3$, and $1$. At these points the series has to be continued analytically, as Theorem 1.1 allows, because from eight variables on the points lie outside its domain of convergence.

![The twelve quadrangulations of the octagon](assets/octagon-quadrangulations.png)

> Made for this page. The 12 quadrangulations of the octagon, each with its tree (arrows from parent to child, with solid arrows for $\le$ and dashed orange arrows for $<$). The root is the shaded blue quadrilateral with the thick side $\\{0,7\\}$, odd quadrilaterals are hatched, and the title of each panel lists its quadrilaterals. The formula for $U_3$ adds the contributions of these 12 quadrangulations.

**Correlated variables (Theorem 1.3).** For any centered Gaussian vector, with a singular or nonsingular covariance matrix, the expected maximum is a finite combination of the numbers $\sqrt{\mathrm{Var}(X_i-X_j)}$. Let $r\le n-1$ be the rank of the covariance matrix of the differences. The coefficients are polynomials in multiple polylogarithms of total weight at most $`\lfloor (r-1)/2\rfloor`$, evaluated at algebraic functions of the covariances (worked out explicitly for four-point Brownian motion in Example 1.4). Proposition 1.4 gives a series with positive terms for numerical evaluation.

![Edges and normal cones for two singular examples](assets/edges-and-normal-cones.png)

> Figure 4 of the manuscript. The variables are $X_i=a_i\cdot G$ for points $a_i$ and a standard Gaussian vector $G$, and only the edges of the convex hull of the points contribute. Left: six points in the plane. Five edges contribute, the normal cone of each edge is a half-line (arrow), and the point inside contributes nothing. Right: the variables $\pm G_1,\pm G_2,\pm G_3$. The normal cone of the thick edge is the shaded sector.

**Moments of the order statistics (Theorem 1.5, Proposition 1.6).** All moments and product moments of the order statistics have formulas of the same type, with weight at most $`\lfloor r/2\rfloor`$ for an even order and $`\lfloor (r-1)/2\rfloor`$ for an odd order. This gives the variance of the maximum. For independent variables:

| *n* | E[max] | E[max<sup>2</sup>] | Var[max] |
| ---: | ---: | ---: | ---: |
| 2 | 0.564190 | 1.000000 | 0.681690 |
| 3 | 0.846284 | 1.275664 | 0.559467 |
| 4 | 1.029375 | 1.551329 | 0.491715 |
| 5 | 1.162964 | 1.800020 | 0.447534 |
| 6 | 1.267206 | 2.021739 | 0.415927 |
| 7 | 1.352178 | 2.220304 | 0.391918 |
| 8 | 1.423600 | 2.399535 | 0.372897 |

**The weight cannot be reduced (Theorem 1.7).** For $r=n-1$, the moments of one order statistic, as functions of the covariance matrix, cannot be written with polylogarithms of a smaller weight on any open set, except the odd moments of the median of an odd number of variables. The product moments are not covered: the product of all the order statistics is the product of the variables, and its expectation is a polynomial in the covariances. In particular, the expected maximum of six correlated variables is not a combination of logarithms and arctangents of algebraic functions with algebraic coefficients. The theorem concerns functions of the covariances. It does not say that the numbers obtained for independent variables cannot be simplified.

![Structure of the proofs (Figure 7 of the manuscript)](assets/proof-structure.png)

The probability of every order of independent centered Gaussian variables is a polynomial in the numbers $U$. If only the first point $x_0$ moves, the derivative of $U$ is a number of the same type with two points less, and the quadrangulation formula has the same derivative: differentiation removes a factor $1/k_v$, a geometric sum over $k_v$ remains, and its boundary terms cancel in the sum over all quadrangulations. For the expected maximum, the formula of Afonja (1972) is combined with a dissection of the orthant into orthoschemes.

## Asymptotics and regimes

Proposition 1.8 establishes the large-$n$ behavior across independent, equicorrelated, and low-rank Gaussian vectors, including the sharp two-term expansion
$\mathrm{E}[\max(G_1,\dots,G_n)] = \sqrt{2\log n} - \frac{\log(4\pi\log n) - 2\gamma}{2\sqrt{2\log n}} + o((\log n)^{-1/2})$
and the exact unit-circle low-rank formula $\frac{n\sin(\pi/n)}{\sqrt{2\pi}} \to \sqrt{\pi/2}$.

![Independent variables, formula regimes, and asymptotic relative error](assets/asymptotics-and-regimes.png)

> Figure 5 of the manuscript. Left: exact expected maximum of $n$ independent standard Gaussian variables ($2\le n\le100\,000$), shaded by exact-formula regime ($n\le5$ elementary, $n=6,7$ classical dilogarithm $\mathrm{Li}_2$, $n\ge8$ higher weight requiring analytic continuation), compared against the coarse bound $\sqrt{2\log n}$ and the sharp two-term asymptotic. Right: relative error (%) of both asymptotic formulas (dropping to $0.37\%$ at $n=100\,000$ for the two-term formula versus $9.45\%$ for $\sqrt{2\log n}$).

![Dependence structures, low-rank saturation, and combinatorial barrier](assets/expected-maximum.png)

> Figure 6 of the manuscript. Left: expected maximum across independent, $\mathrm{AR}(1)$ ($0.9^{|i-j|}$ and $0.99^{|i-j|}$), equicorrelated ($0.5$), and low-rank factor models ($r=2$ unit circle saturating to $\sqrt{\pi/2}$, $r=3$ Fibonacci sphere saturating to $\sqrt{8/\pi}$). Right: exponential explosion of the Fuss--Catalan number of quadrangulations $\frac{1}{2q+1}\binom{3q}{q}$ in full rank (reaching $1.43\times 10^6$ at $n=22$) contrasted with constant complexity in fixed-rank models.

## Reproduce the checks

| Script | What it does |
| :--- | :--- |
| [`check_polylog.py`](verification/check_polylog.py) | Compares the quadrangulation formula for *q* ≤ 4, the expected maximum for *n* ≤ 9, the formula for correlated variables, and the positive series with quadrature, elementary cases, and simulation. |
| [`check_moments.py`](verification/check_moments.py) | Compares the formulas for the moments with quadrature, the formulas for singular covariance matrices and the recursion for dependent variables with simulation, and the change of an orthant probability along closed paths with a numerical continuation. Computes the table of variances. |
| [`binomial_form.py`](verification/binomial_form.py) | Computes the constants *κ<sub>k</sub>* and checks the binomial form for every *n* ≤ 25 and the one-term form for *n* ≤ 5. |
| [`make_figure.py`](verification/make_figure.py) | Computes the curves of Figure 4 and prints their TikZ code. |
| [`concept_figures.py`](verification/concept_figures.py) | Draws the two figures of the octagon on this page. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_polylog.py
python check_moments.py
python binomial_form.py
python make_figure.py
python concept_figures.py
```

The checks run in a few seconds.

## Build the manuscript

```sh
cd paper
latexmk -pdf gaussian-maximum-polylogarithms.tex
```

## Citation

```bibtex
@misc{portier2026gaussianmax,
  title  = {The Expected Maximum of Gaussian Variables by Multiple Polylogarithms},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint}
}
```
