# Failure of the half-Pesin entropy bound for quantum limits of partially hyperbolic geodesic flows

Qian Peng and Peiwei Wu · December 29, 2026  
Corresponding author · [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff)

## Main result

In every real dimension $2m$ with $m\ge 2$, there is a closed manifold with a fixed smooth metric whose unit-speed geodesic flow is globally partially hyperbolic and contact. A sequence of real, exact Laplace eigenfunctions has all its quantum limits supported on the unit cotangent bundle of a totally geodesic surface. For each such limit,

$$
h_{\mathrm{KS}}(\mu)\le 2,\qquad
D_\mu=3m-1,\qquad
\frac{h_{\mathrm{KS}}(\mu)}{D_\mu}\le\frac{2}{3m-1}.
$$

Entropy is measured at time one with natural logarithms. The sum $D_\mu$ counts **all** positive Lyapunov exponents on the ambient energy shell, with multiplicity. On the surface there is one expanding direction of rate $2$. Each of the $2m-2$ normal directions contributes a further rate $3/2$ to the ambient sum.

In dimension four, $h_{\mathrm{KS}}(\mu)\le 2<5/2=D_\mu/2$. Across dimensions the best universal lower coefficient is zero. The estimate need not be optimal in a fixed dimension. The examples are non-Anosov. The universal strict gap above half entropy for prescribed Anosov metrics remains open.

## Reading the proof

- Sections 2 and 3 construct a tube about a complex geodesic and prove domination throughout the unit bundle, including the transition region.
- Section 4 separates the radial Dirichlet problem. A multiplier identity shows that mass concentrates at the core, and a forbidden collar gives exponentially accurate quasimodes.
- Sections 5 and 6 compare the slopes of ordered eigenvalues of the radial and global problems. A single parameter works along the sequence, even in the presence of spectral multiplicities.

The proof uses no unrefereed third-party results from 2025 or 2026. The separate preprint on the Anosov half bound is cited for context only.

## Reproduction

From the directory containing these files, build the paper with Tectonic. All bibliography entries are in the source.

```sh
tectonic main.tex
```

Run the checks with Python 3.8 or later. The script uses only the standard library, with integer and rational arithmetic.

```sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The expected summary is `PASS: 72524 finite checks in 15 groups.` A failed check raises an exception and returns a nonzero exit status.

| Part of the paper | What the program checks |
| --- | --- |
| Sections 1 and 3 | Curvature bounds at all eight corners of the derivative box, sampled Jacobi and graph estimates, and the exponent arithmetic for $2\le m\le100$ |
| Section 4 | The integrated radial multiplier identity on polynomial tests and the transport factorization on rational data |
| Section 5 | Ordered sums of crossing affine levels, clipping for five-segment functions on a finite grid, exceptional-set powers, and a four-vertex cycle analogue of the conformal slope formula |

The program does not construct a manifold, compute its spectrum, or certify the analytic estimates, almost-everywhere parameter selection, semiclassical limits or entropy theorem. Those arguments are in the paper.
