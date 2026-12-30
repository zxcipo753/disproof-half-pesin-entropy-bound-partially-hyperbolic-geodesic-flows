# Failure of the half-Pesin entropy bound for quantum limits of partially hyperbolic geodesic flows

Qian Peng and Peiwei Wu · December 28, 2026  
Corresponding author · [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

## Main result

For every even $d\ge 4$ and every $0\le\kappa<2$, there is a fixed smooth metric on a connected closed $d$-manifold with simple Laplace spectrum and a globally partially hyperbolic contact geodesic flow. Normalized Liouville measure $\nu_S$ on the unit cotangent bundle of a totally geodesic surface of curvature $-4$ is a quantum limit of real, exact eigenfunctions. For this measure,

$$
h_{\mathrm{KS}}(\nu_S)=2,\qquad
D_{\nu_S}=2+(d-2)\kappa,\qquad
\frac{h_{\mathrm{KS}}(\nu_S)}{D_{\nu_S}}=\frac{2}{2+(d-2)\kappa}.
$$

Entropy is measured at time one with natural logarithms. The sum counts **all** positive exponents on the ambient unit energy shell, with multiplicity. The rate $2$ is tangent to the surface, and the $d-2$ normal rates are $\kappa$. The half bound fails precisely when $\kappa>2/(d-2)$ in this family. At $\kappa=3/2$ and $d=2m$, the sum is $3m-1$, giving $2<5/2$ in dimension four.

The best lower coefficient uniform in dimension is zero. The exact fixed-dimensional range $(1/(d-1),1]$ in Corollary 9.1 concerns surface Liouville limits with a one-dimensional strong unstable bundle tangent to the surface unit bundle. The general fixed-dimensional infimum is not determined here. The examples have conjugate points and a proper trapped region. They are non-Anosov.

At any fixed accuracy on finitely many test symbols, a positive proportion of the eigenfunctions in every sufficiently large relative frequency window approximate $\nu_S$. The proportion may depend on the tests, accuracy, metric and window ratios. Every subsequence converging to this singular limit has density zero.

## Reading the proof

- Sections 2 and 3 deform a tube around a complex geodesic and prove domination on the entire unit bundle.
- Sections 4–6 use a radial Dirichlet channel and a comparison of ordered eigenvalue derivatives. Proposition 6.1 locates exact frequencies near prescribed surface frequencies and gives support on the surface bundle.
- Section 7 uses angular channels and a rank estimate to count exact eigenfunctions at fixed accuracy. Section 8 identifies the limit by projecting trapped trajectories to magnetic flows on the surface.
- Section 9 varies the normal rate, proves simplicity by perturbing the metric outside the tube and establishes the restricted sharp range.

The arguments are analytic. The separate preprint on Anosov flows is cited only for context.

## Revision and reproduction

The first-release date is December 28, 2026. Revision 1.1.0 identifies the limit and its entropy, adds the frequency and counting results, allows the full range of normal rates and arranges simple spectrum. The accompanying PDF incorporates the revised text by direct typesetting. A build from source may paginate differently.

The bibliography is included in the source. To build locally, run `tectonic main.tex`.

With Python 3.8 or later, run the following standard-library checks.

```sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

Expected summary: `PASS: 74557 finite checks in 19 groups.` An unsuccessful check raises an exception and returns a nonzero exit status.

| Sections | Finite checks |
| --- | --- |
| 1–3 | Reference curvature box and normal Hessian, sampled scaled Jacobi and graph estimates, exponent and dimension arithmetic |
| 4–6 | Polynomial multiplier identity, transport factorization, ordered affine sums, clipping on a finite grid, exceptional-set powers at reciprocal integers and a cycle-graph slope identity |
| 7–9 | Angular energy, constant-speed conjugacy identities on rational samples, rate intervals including equality and the domination margin |

The checks use integers and rational numbers. They do not certify the geometry, spectrum, limiting arguments, positive proportions, ergodicity or entropy statements.
