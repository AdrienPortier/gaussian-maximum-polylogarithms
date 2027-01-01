# The Expected Maximum of Gaussian Variables by Multiple Polylogarithms

**Adrien Portier** · Master's student in Actuarial Science, UCLouvain, Belgium

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](paper/gaussian-maximum-polylogarithms.pdf)
[![Hexagon](https://img.shields.io/badge/Hexagon-2612.10392v1-0d7a72.svg)](https://hexagonmath.org/2612.10392v1)
[![Zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.25869650.svg)](https://doi.org/10.5281/zenodo.25869650)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0008--5975--0419-A6CE39.svg)](https://orcid.org/0009-0008-5975-0419)
[![Code license: Apache-2.0](https://img.shields.io/badge/Code-Apache--2.0-blue.svg)](LICENSE)
[![Paper license: CC BY 4.0](https://img.shields.io/badge/Paper_license-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

For three independent standard Gaussian variables, $\mathrm{E}[\max(G_1,G_2,G_3)]=3/(2\sqrt\pi)$. The [manuscript](paper/gaussian-maximum-polylogarithms.pdf) (also on [Hexagon](https://hexagonmath.org/2612.10392), `hexagon:2612.10392`) gives a binomial expansion for every sample size and explicit dilogarithms at $n=6,7$. For a centered Gaussian vector with any covariance matrix, it expresses the expected maximum and the moments of its order statistics in multiple polylogarithms. The starting point is a quadrangulation formula for a signed Gaussian expectation, with a contour that evaluates each term at every ordered real configuration. The [LaTeX source](paper/gaussian-maximum-polylogarithms.tex) and numerical checks are included.

## Comparison with the literature

| Setting | Earlier literature | Gap left open | Established in this paper |
| :--- | :--- | :--- | :--- |
| **Independent max, *n* ≤ 5** | Elementary arctangent formulas ([Jones 1948](https://doi.org/10.1214/aoms/1177730253), [Godwin 1949](https://doi.org/10.1214/aoms/1177730036), [Afonja 1972](https://doi.org/10.1111/j.2517-6161.1972.tb00903.x)). | Stops at *n* = 5 (spherical triangles in *S*²). | Recovered as weight ≤ 1 (Example 1.2, Table 2). |
| **Independent max, *n* = 6, 7** | 4D orthant reduction ([Afonja 1972](https://doi.org/10.1111/j.2517-6161.1972.tb00903.x)); *S*³ orthoscheme volume via Li₂ ([Coxeter 1935](https://doi.org/10.1093/qmath/os-6.1.13)). | No explicit closed form in the Gaussian maxima literature. | Explicit closed form in classical dilogarithms Li₂ inside the unit disc (Example 1.2). |
| **Independent max, *n* ≥ 8** | Orthant probabilities ([Afonja 1972](https://doi.org/10.1111/j.2517-6161.1972.tb00903.x)); spherical simplex contents ([Ruben 1954](https://doi.org/10.1093/biomet/41.1-2.200)). | No unified expansion across all *n*; raw series diverges for *n* ≥ 8. | Binomial expansion in *n*-independent constants *C<sub>k</sub>* (Theorem 1.2), single contour for all *n*, positive series (Prop. 1.4), and sharp two-term asymptotics (Prop. 1.8). |
| **Correlated / singular covariances** | Nonsingular orthant reduction ([Afonja 1972](https://doi.org/10.1111/j.2517-6161.1972.tb00903.x)); edge-angle mean width ([Kabluchko–Zaporozhets 2017](https://arxiv.org/abs/1706.08092)); orthoscheme dissections ([Abrahamson 1964](https://doi.org/10.1214/aoms/1177700391), [Miwa–Hayter–Kuriki 2003](https://doi.org/10.1111/1467-9868.00382)). | External angles remain unevaluated orthant probabilities. | Explicit polylogarithmic edge-angle formula valid for singular matrices, with weight ≤ ⌊(*r* − 1)/2⌋ depending only on rank *r* (Theorem 1.3; elementary for any *n* when *r* ≤ 3). |
| **Orthoscheme quadrangulation** | Spherical Schläfli integrals ([Aomoto 1977](https://doi.org/10.1017/S0027763000017839)); trilogarithms in *H*⁵ ([Kellerhals 1995](https://doi.org/10.1007/BF01902056)); hyperbolic/projective quadrangulations ([Goncharov 1999](https://doi.org/10.1090/S0894-0347-99-00293-3), [Rudenko 2023](https://arxiv.org/abs/2012.05599)). | Hyperbolic/motive setting; no Gaussian convergence criterion or real-slice contour. | Self-contained spherical Gaussian proof via [Plackett (1954)](https://doi.org/10.1093/biomet/41.3-4.351), manifestly real series, exact convergence domain *D*, and one contour handling endpoint poles (Theorem 1.1). |
| **Order-statistic moments & optimality** | Small-sample moments and hyperspherical contents ([Jones 1948](https://doi.org/10.1214/aoms/1177730253), [Ruben 1954](https://doi.org/10.1093/biomet/41.1-2.200), [Bose–Gupta 1959](https://doi.org/10.1093/biomet/46.3-4.433)). | No general covariance formula; no weight lower bound. | All product moments for any centered covariance (Theorem 1.5, Prop. 1.6) and a matching monodromy lower bound in full rank (Theorem 1.7). |
| **Elliptical / radial models** | Radial representation ([Cambanis–Huang–Simons 1981](https://doi.org/10.1016/0047-259X(81)90008-2)); multivariate Student maximum ([Afonja 1972](https://doi.org/10.1111/j.2517-6161.1972.tb00903.x)). | Treated case by case. | Direct radial-factor transfer of all Gaussian product moments to arbitrary integrable radial laws. |

**Scope.** The minimal weight of an individual i.i.d. constant remains unresolved by the lower-bound proof. Rudenko's weight-three depth reduction gives a classical-trilogarithm representation in principle for $n=8,9$. This manuscript evaluates those cases in quadrangulation form. The centered Gaussian formulas leave the general unequal-mean and nonzero-threshold problems outside their scope.

## Results

**Independent variables (Theorem 1.2).** For every $n\ge2$,

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-max-n-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-max-n-light.svg">
    <img alt="Expected maximum of n independent standard Gaussian variables with binomial coefficients" src="assets/eq-max-n-light.svg">
  </picture>
</p>

The constants $\kappa_k$, denoted by $C_k$ in the paper, are independent of $n$. Here $U_q$ is the expectation of the product of the signs of consecutive differences of $2q+1$ independent centered Gaussian variables with explicit variances. The first constants are $\kappa_1=1/2$, $\kappa_2=-(3/\pi)\arctan(1/\sqrt2)$, and $\kappa_3=(45/4)\,U_2$. Example 1.2 evaluates $U_2$ in classical dilogarithms. The first six values are shown below.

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

The displayed expansion uses weight three at $n=8,9$, with one higher-weight term introduced at each subsequent pair of sample sizes. Its alternating terms can suffer cancellation in finite precision. Proposition 1.4 provides a positive series for each orthoscheme probability.

**The classical orthant representation.** In the independent case, Afonja's reduction reads

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/eq-one-term-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/eq-one-term-light.svg">
    <img alt="Expected maximum as an orthant probability of variables with correlation one third" src="assets/eq-one-term-light.svg">
  </picture>
</p>

The right-hand side is an orthant probability in dimension $n-2$. The binomial expansion evaluates this probability using the constants above.

**Quadrangulation formula (Theorem 1.1).** The number $U_q$ depends on $2q+2$ points $x_0\lt x_1\lt \dots\lt x_{2q+1}$; for the expected maximum they are $0,1,\dots,2q,2q+2$. The theorem writes $U_q$ as a sum over the quadrangulations of a convex polygon whose vertices $0,1,\dots,2q+1$ stand for these points.

- A *quadrangulation* cuts the polygon into $q$ quadrilaterals by diagonals that do not cross. The hexagon has 3 of them, the octagon 12, and the polygon with $2q+2$ vertices has $\frac{1}{2q+1}\binom{3q}{q}$.
- The quadrilateral that contains the side $\\{0,2q+1\\}$ is the *root*. Every other quadrilateral $v$, with vertices $v_0\lt v_1\lt v_2\lt v_3$, hangs from the quadrilateral across its side $\\{v_0,v_3\\}$, its *parent*. A quadrangulation is therefore a tree.
- The quadrilateral $v$ is *even* if $v_0$ is even and *odd* otherwise, and its *cross-ratio* is $c_v=\frac{(x_{v_1}-x_{v_0})(x_{v_3}-x_{v_2})}{(x_{v_2}-x_{v_1})(x_{v_3}-x_{v_0})}$.
- A *labeling* gives each quadrilateral an odd number $k_v$. It is *admissible* if the label of a child is at most the label of its parent, and strictly smaller when the parent is odd.
- Each quadrilateral contributes the manifestly real factor $\varepsilon_v\,\frac{(-1)^{(k_v+1)/2}}{k_v}\,c_v^{\varepsilon_v k_v/2}$, where $\varepsilon_v=\pm1$ is its parity, and $U_q$ is $(2/\pi)^q$ times the sum, over all quadrangulations and all admissible labelings, of the products of these factors.

![How one quadrangulation of the octagon enters the formula](assets/quadrangulation-reading.png)

> One of the 12 quadrangulations of the octagon contributing to $U_3$ for $n=8,9$. The thick side identifies the root. Solid arrows impose a weak inequality on the labels, and dashed arrows impose a strict inequality. The contour below evaluates the terms when the original series is outside its convergence domain.

![The twelve quadrangulations of the octagon](assets/octagon-quadrangulations.png)

> Made for this page. The 12 quadrangulations of the octagon, each with its tree (arrows from parent to child, with solid arrows for $\le$ and dashed orange arrows for $<$). The root is the shaded blue quadrilateral with the thick side $\\{0,7\\}$, odd quadrilaterals are hatched, and the title of each panel lists its quadrilaterals. The formula for $U_3$ adds the contributions of these 12 quadrangulations.

**Evaluation outside the convergence domain.** The iterated integral follows the same upper contour for every ordered real configuration. The figure follows a positive pole that reaches the endpoint at the independent configuration for $n=10$. It belongs to an inner integration, where the endpoint singularity is integrable after the outer integration.

![An inner pole approaching one and the contour passing above the real axis](assets/quadrangulation-contour.png)

The [contour check](verification/check_contour.py) compares independent quadratures and the two conjugate contour choices. It includes the endpoint configuration for $n=10,11$. The convergence and the branch prescription are proved in the manuscript.

**Correlated variables (Theorem 1.3).** For any centered Gaussian vector, with a singular or nonsingular covariance matrix, the expected maximum is a finite combination of the numbers $\sqrt{\mathrm{Var}(X_i-X_j)}$. Let $r\le n-1$ be the rank of the covariance matrix of the differences. The coefficients are polynomials in multiple polylogarithms of total weight at most $`\lfloor (r-1)/2\rfloor`$, evaluated at algebraic functions of the covariances (worked out explicitly for four-point Brownian motion in Example 1.4). Proposition 1.4 gives a series with positive terms for numerical evaluation.

![Edges and normal cones for two singular examples](assets/edges-and-normal-cones.png)

> Only the edges of the convex hull of the Gaussian coefficient vectors contribute. The arrows on the left are half-line normal cones. The shaded sector on the right is the normal cone of the thick octahedron edge.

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

**Elliptical examples.** Multiplication by a common nonnegative radius preserves the ordering. The formulas transfer by multiplying each Gaussian product moment by the ratio of the two radial moments. The figure uses equally spaced directions on a circle and three radial laws with the same covariance matrix at each $n$. The second moment of the maximum is shared, while its mean and variance depend on the radial law.

![Exact mean and variance of the maximum for uniform, Gaussian and Student radial laws](assets/elliptical-maxima.png)

**Optimal weight for covariance functions (Theorem 1.7).** The bound is sharp for moments of a single order statistic on open sets of positive definite covariance matrices, with the odd-median exception and the stated weight convention. The product of all order statistics, for example, has an expectation given by a covariance polynomial.

![Structure of the proofs](assets/proof-structure.png)

The probability of every order of independent centered Gaussian variables is a polynomial in the numbers $U$. If only the first point $x_0$ moves, the derivative of $U$ is a number of the same type with two points less, and the quadrangulation formula has the same derivative: differentiation removes a factor $1/k_v$, a geometric sum over $k_v$ remains, and its boundary terms cancel in the sum over all quadrangulations. For the expected maximum, the formula of Afonja (1972) is combined with a dissection of the orthant into orthoschemes.

## Asymptotics and regimes

Proposition 1.8 establishes the large-$n$ behavior across independent, equicorrelated, and low-rank Gaussian vectors, including the sharp two-term expansion
$\mathrm{E}[\max(G_1,\dots,G_n)] = \sqrt{2\log n} - \frac{\log(4\pi\log n) - 2\gamma}{2\sqrt{2\log n}} + o((\log n)^{-1/2})$
and the exact unit-circle low-rank formula $\frac{n\sin(\pi/n)}{\sqrt{2\pi}} \to \sqrt{\pi/2}$.

![Independent variables, formula regimes, and asymptotic relative error](assets/asymptotics-and-regimes.png)

> The independent expected maximum is compared with the upper bound and the two-term asymptotic. The shaded regions track the weight used by the displayed formulas. The right panel reports relative errors.

![Dependence structures, low-rank saturation, and combinatorial barrier](assets/expected-maximum.png)

> The left panel compares Gaussian dependence structures. The right panel counts quadrangulations in the largest polygon for the independent formula. The horizontal lines bound the number of quadrangulations per polygon at fixed rank. The total number of cones and edges can still grow with $n$.

## Reproduce the results

| Script | What it does |
| :--- | :--- |
| [`check_polylog.py`](verification/check_polylog.py) | Compares the quadrangulation formula for *q* ≤ 4, the expected maximum for *n* ≤ 9, the formula for correlated variables, and the positive series with quadrature, elementary cases, and simulation. |
| [`check_contour.py`](verification/check_contour.py) | Checks the contour through *q* = 4, including the endpoint configuration for *n* = 10 and 11. |
| [`check_moments.py`](verification/check_moments.py) | Compares the formulas for the moments with quadrature, the formulas for singular covariance matrices and the recursion for dependent variables with simulation, and the change of an orthant probability along closed paths with a numerical continuation. Computes the table of variances. |
| [`binomial_form.py`](verification/binomial_form.py) | Computes the constants *κ<sub>k</sub>* and checks the binomial form for every *n* ≤ 25 and the one-term form for *n* ≤ 5. |
| [`make_figure.py`](verification/make_figure.py) | Computes the independent, equicorrelated and AR(1) curves and prints TikZ code. |
| [`concept_figures.py`](verification/concept_figures.py) | Draws the two figures of the octagon on this page. |
| [`make_extension_figures.py`](verification/make_extension_figures.py) | Computes the analytic contour and elliptical-law curves. |

```sh
cd verification
python -m pip install -r requirements.txt
python check_polylog.py
python check_contour.py
python check_moments.py
python binomial_form.py
python make_figure.py
python concept_figures.py
python make_extension_figures.py
```

The checks run in a few seconds.

## Build the paper

```sh
cd paper
latexmk -pdf gaussian-maximum-polylogarithms.tex
```

## Use of AI

This paper was written with extensive help from AI tools: Claude Opus (Anthropic), Codex (OpenAI) and Gemini (Google). They assisted with the proofs, the programs and the text. The author directed the work and is responsible for its content. The author has checked and understood some parts of the paper, but not all of them. The paper has not been peer reviewed, and corrections are welcome as issues in this repository.

## Citation

```bibtex
@misc{portier2026gaussianmax,
  title  = {The Expected Maximum of {G}aussian Variables by Multiple Polylogarithms},
  author = {Portier, Adrien},
  year   = {2026},
  note   = {Preprint, Hexagon 2612.10392v1},
  doi    = {10.5281/zenodo.25869650},
  url    = {https://hexagonmath.org/2612.10392v1}
}
```

## License

The paper is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the code under the [Apache License 2.0](LICENSE).
