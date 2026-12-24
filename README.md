# The Expected Maximum of Gaussian Variables by Multiple Polylogarithms

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/gaussian-maximum-polylogarithms.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

For three independent standard Gaussian variables, $\mathrm{E}[\max(G_1,G_2,G_3)]=3/(2\sqrt\pi)$. Elementary expressions of this kind exist up to five variables, and none is known from six variables on. The [manuscript](paper/gaussian-maximum-polylogarithms.pdf) gives a closed form for every $n$, for independent and for correlated variables. The expected maximum is a finite combination of multiple polylogarithms of weight at most $\lfloor n/2\rfloor-1$, and the terms are indexed by the quadrangulations of a polygon. This repository contains the [LaTeX source](paper/gaussian-maximum-polylogarithms.tex) and the scripts that compare the formulas with quadrature and simulation.

## Results

**Independent variables (Theorem 1.2).** For every $n\ge2$,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-max-n-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-max-n-light.svg">
    <img alt="Expected maximum of n independent standard Gaussian variables with binomial coefficients" src="assets/eq-max-n-light.svg">
  </picture>
</p>

The constants $\kappa_k$ do not depend on $n$. This is Theorem 1.2 of the manuscript, in which the weights $w_N=2^{N-1}/N!$ have been multiplied out. Here $U_q$ is the expectation of the product of the signs of the consecutive differences of $2q+1$ independent centered Gaussian variables with explicit variances (definitions (1.1) and (1.7)), and Theorem 1.1 below writes it as a sum of multiple polylogarithms of weight $q$. The first constants are $\kappa_1=1/2$, $\kappa_2=-(3/\pi)\arctan(1/\sqrt2)$, and $\kappa_3=(45/4)\\,U_2$, where $U_2$ is an explicit double series of weight two. Their numerical values are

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

The probability on the right is an orthant probability in dimension $n-2$, which standard software computes numerically. It is a single term, but it is not elementary from six variables on, and the formula above says which constants it is made of.

**Quadrangulation formula (Theorem 1.1).** The number $U_q$ depends on $2q+2$ points $x_0\lt x_1\lt \dots\lt x_{2q+1}$; for the expected maximum they are $0,1,\dots,2q,2q+2$. The theorem writes $U_q$ as a sum over the quadrangulations of a convex polygon whose vertices $0,1,\dots,2q+1$ stand for these points.

- A *quadrangulation* cuts the polygon into $q$ quadrilaterals by diagonals that do not cross. The hexagon has 3 of them, the octagon 12, and the polygon with $2q+2$ vertices has $\frac{1}{2q+1}\binom{3q}{q}$.
- The quadrilateral that contains the side $\\{0,2q+1\\}$ is the *root*. Every other quadrilateral $v$, with vertices $v_0\lt v_1\lt v_2\lt v_3$, hangs from the quadrilateral across its side $\\{v_0,v_3\\}$, its *parent*. A quadrangulation is therefore a tree.
- The quadrilateral $v$ is *even* if $v_0$ is even and *odd* otherwise, and its *cross-ratio* is $c_v=\frac{(x_{v_1}-x_{v_0})(x_{v_3}-x_{v_2})}{(x_{v_2}-x_{v_1})(x_{v_3}-x_{v_0})}$.
- A *labeling* gives each quadrilateral an odd number $k_v$. It is *admissible* if the label of a child is at most the label of its parent, and strictly smaller when the parent is odd.
- Each quadrilateral contributes the factor $(i\varepsilon_v/k_v)\\,(i\\,c_v^{\varepsilon_v/2})^{k_v}$, where $\varepsilon_v=\pm1$ is its parity, and $U_q$ is $(2/\pi)^q$ times the sum, over all quadrangulations and all admissible labelings, of the products of these factors.

![How one quadrangulation of the octagon enters the formula](assets/quadrangulation-reading.png)

> Made for this page. (a) One of the 12 quadrangulations of the octagon ($q=3$), which enter $U_3$ and hence the expected maximum of eight and of nine variables. The root contains the thick side $\\{0,7\\}$, and the arrows go from parent to child. The odd quadrilateral $1256$ is hatched; it has a child, so the labels must decrease strictly there. (b) The cross-ratio of $1256$ at the points $(0,1,\dots,6,8)$ of eight independent variables. (c) The three factors of this quadrangulation for the labels $5$, $3$, and $1$. At these points the series has to be continued analytically, as Theorem 1.1 allows, because from eight variables on the points lie outside its domain of convergence.

![The twelve quadrangulations of the octagon](assets/octagon-quadrangulations.png)

> Made for this page. The 12 quadrangulations of the octagon, each with its tree (arrows from parent to child). The root is the dark quadrilateral with the thick side $\\{0,7\\}$, odd quadrilaterals are hatched, and the title of each panel lists its quadrilaterals. The formula for $U_3$ adds the contributions of these 12 quadrangulations.

**Correlated variables (Theorem 1.3).** For a centered Gaussian vector with a nonsingular covariance of the differences, the expected maximum is a finite combination of the numbers $\sqrt{\mathrm{Var}(X_i-X_j)}$. The coefficients are polynomials in multiple polylogarithms of total weight at most $\lfloor n/2\rfloor-1$, evaluated at algebraic functions of the covariances. Proposition 1.4 gives a series with positive terms for numerical evaluation.

![Structure of the proofs (Figure 3 of the manuscript)](assets/proof-structure.png)

The probability of every order of independent centered Gaussian variables is a polynomial in the numbers $U$. If only the first point $x_0$ moves, the derivative of $U$ is a number of the same type with two points less, and the quadrangulation formula has the same derivative: differentiation removes a factor $1/k_v$, a geometric sum over $k_v$ remains, and its boundary terms cancel in the sum over all quadrangulations. For the expected maximum, the formula of Afonja (1972) is combined with a dissection of the orthant into orthoschemes.

## Illustration

This figure complements the manuscript. It shows computed values and is not used in the proofs.

![Expected maximum of n standard Gaussian variables for several correlations](assets/expected-maximum.png)

> Figure 2 of the manuscript, for $2\le n\le100\\,000$ on a logarithmic scale. The bound $\sqrt{2\log n}$ holds for every dependence, but it is still $9\\%$ above the value for independent variables at $n=100\\,000$ ($4.798$ against $4.384$). A correlation that decays geometrically with the distance delays the growth, and the curve then catches up with the independent one: for the correlation $0.9^{|i-j|}$ the difference is $0.76$ at $n=10$ and $0.10$ at $n=100\\,000$. If all pairs have the correlation $1/2$, the expected maximum is the independent one divided by $\sqrt2$, and the gap grows without bound.

## Reproduce the checks

| Script | What it does |
| :--- | :--- |
| [`check_polylog.py`](verification/check_polylog.py) | Compares the quadrangulation formula for *q* ≤ 4, the expected maximum for *n* ≤ 9, the formula for correlated variables, and the positive series with quadrature, elementary cases, and simulation. |
| [`binomial_form.py`](verification/binomial_form.py) | Computes the constants *κ<sub>k</sub>* and checks the binomial form for every *n* ≤ 25 and the one-term form for *n* ≤ 5. |
| [`make_figure.py`](verification/make_figure.py) | Computes the curves of Figure 2 and prints their TikZ code. |
| [`concept_figures.py`](verification/concept_figures.py) | Draws the two figures of the octagon on this page. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_polylog.py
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
