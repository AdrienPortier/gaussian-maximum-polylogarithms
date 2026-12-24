# The Expected Maximum of Gaussian Variables by Multiple Polylogarithms

**Adrien Portier**

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/gaussian-maximum-polylogarithms.pdf)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

For three independent standard Gaussian variables, $\mathrm{E}[\max(G_1,G_2,G_3)]=3/(2\sqrt\pi)$. Elementary expressions of this kind exist up to five variables, and none is known from six variables on. The [manuscript](paper/gaussian-maximum-polylogarithms.pdf) gives a closed form for every $n$, for independent and for correlated variables. The expected maximum is a finite combination of multiple polylogarithms of weight at most $\lfloor n/2\rfloor-1$, and the terms are indexed by the quadrangulations of a polygon. This repository contains the [LaTeX source](paper/gaussian-maximum-polylogarithms.tex) and the scripts that compare the formulas with quadrature and simulation.

## Results

**Independent variables (Theorem 1.2).** For $n\ge2$,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-max-n-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-max-n-light.svg">
    <img alt="Expected maximum of n independent standard Gaussian variables" src="assets/eq-max-n-light.svg">
  </picture>
</p>

where $U_q$ is the expectation of the product of the signs of the consecutive differences of $2q+1$ independent centered Gaussian variables with explicit variances. For six and seven variables,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-max-6-7-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-max-6-7-light.svg">
    <img alt="Expected maximum of six and of seven independent standard Gaussian variables" src="assets/eq-max-6-7-light.svg">
  </picture>
</p>

where $U_2$ is an explicit double series of weight two.

**Quadrangulation formula (Theorem 1.1).** Each number $U_q$ is a sum over the quadrangulations of a polygon with $2q+2$ vertices. Every quadrangulation contributes a sum over labelings of its quadrilaterals by odd numbers, and this sum is a multiple polylogarithm of weight $q$ evaluated at cross-ratios of the vertices.

**Correlated variables (Theorem 1.3).** For a centered Gaussian vector with a nonsingular covariance of the differences, the expected maximum is a finite combination of the numbers $\sqrt{\mathrm{Var}(X_i-X_j)}$. The coefficients are polynomials in multiple polylogarithms of total weight at most $\lfloor n/2\rfloor-1$, evaluated at algebraic functions of the covariances. Proposition 1.4 gives a series with positive terms for numerical evaluation.

![The three quadrangulations of the hexagon](assets/hexagon-quadrangulations.png)

> Figure 1 of the manuscript. The three quadrangulations of the hexagon, which give the three terms of $U_2$ and hence the expected maximum of six and seven variables. The root is the quadrilateral with the thick side. The child in the middle is odd; the other quadrilaterals are even.

![Structure of the proofs (Figure 3 of the manuscript)](assets/proof-structure.png)

The probability of every order of independent centered Gaussian variables is a polynomial in the numbers $U$. If only the first point $x_0$ moves, the derivative of $U$ is a number of the same type with two points less, and the quadrangulation formula has the same derivative: differentiation removes a factor $1/k_v$, a geometric sum over $k_v$ remains, and its boundary terms cancel in the sum over all quadrangulations. For the expected maximum, the formula of Afonja (1972) is combined with a dissection of the orthant into orthoschemes.

## Illustration

This figure complements the manuscript. It shows computed values and is not used in the proofs.

![Expected maximum of n standard Gaussian variables for several correlations](assets/expected-maximum.png)

> Figure 2 of the manuscript, for $2\le n\le100\,000$ on a logarithmic scale. The bound $\sqrt{2\log n}$ holds for every dependence, but it is still $9\%$ above the value for independent variables at $n=100\,000$ ($4.798$ against $4.384$). A correlation that decays geometrically with the distance delays the growth, and the curve then catches up with the independent one: for the correlation $0.9^{|i-j|}$ the difference is $0.76$ at $n=10$ and $0.10$ at $n=100\,000$. If all pairs have the correlation $1/2$, the expected maximum is the independent one divided by $\sqrt2$, and the gap grows without bound.

## Reproduce the checks

| Script | What it does |
| :--- | :--- |
| [`check_polylog.py`](verification/check_polylog.py) | Compares the quadrangulation formula for $q\le4$, the expected maximum for $n\le9$, the formula for correlated variables, and the positive series with quadrature, elementary cases, and simulation. |
| [`make_figure.py`](verification/make_figure.py) | Computes the curves of Figure 2 and prints their TikZ code. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_polylog.py
python make_figure.py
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
