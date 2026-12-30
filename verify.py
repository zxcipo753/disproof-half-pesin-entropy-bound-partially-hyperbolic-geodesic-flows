#!/usr/bin/env python3
"""Exact finite checks accompanying the half-Pesin counterexamples.

Run with Python 3.8 or later. No third-party packages or input files are used.
The program checks algebra and finite models, not geometric or spectral limits.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product


counts = Counter()


def check(label, condition, example=None):
    if not condition:
        raise ArithmeticError((label, example))
    counts[label] += 1


def geometry():
    # Section 3. Test all corners of the affine curvature box.
    for a, ap, app in product((-1, Q(9, 4)), (-Q(1, 20), Q(1, 20)),
                              (-Q(1, 20), Q(1, 20))):
        radial = a + Q(3, 2) * ap + app / 2
        spherical = a + ap / 2
        check("curvature box", max(abs(radial), abs(spherical)) <= Q(47, 20))
        # Taylor coefficient of r^2 a(log r) at (1,0) along (u,v).
        # log r has coefficients u and (v^2-u^2)/2 to second order.
        for u, v in product(range(-4, 5), repeat=2):
            coeff = a*(u*u + v*v) + 2*ap*u*u + (ap*(v*v - u*u) + app*u*u)/2
            check("normal Hessian", coeff == radial*u*u + spherical*v*v)

    # K is a rational orthogonal conjugate of diag(r,s). Only |KY|
    # matters. The scaled generator sends (cY,Z) to (cZ,-KY).
    c2 = Q(5, 2)
    for r, s in product((-c2, -Q(47, 20), Q(11, 10), c2), repeat=2):
        for u, v, z in product(range(-3, 4), repeat=3):
            x, y = Q(3*u - 4*v, 5), Q(4*u + 3*v, 5)
            lhs = c2*z*z + (r*x)**2 + (s*y)**2
            check("scaled Jacobi generator", lhs <= c2*(c2*(u*u + v*v) + z*z))

    # Partial series below exp(2), geometric upper tail above exp(8/5).
    def series(x):
        term = total = Q(1)
        for n in range(1, 9):
            term *= x/n
            total += term
        return total, term

    x = Q(8, 5)
    total, term = series(x)
    check("exponential margins", series(Q(2))[0] > 7 and c2 < x*x
          and total + term*x/9/(1 - x/10) < 5)
    for k in range(11):
        eps = Q(k, 100)
        b = Q(1, 3)
        lower = 7 - eps*(1 + b)
        image = (eps + (5 + eps)*b)/lower
        check("graph transform", image < b and (5 + eps + eps*image)/lower < 1)

    for m in range(2, 101):
        rates = [Q(2)] + [Q(3, 2)]*(2*m - 2)
        pos = sum(rates)
        check("positive exponents", pos == 3*m - 1 and pos/2 - 2 == Q(3*m - 5, 2) > 0)
        check("entropy ratio", 2/pos == Q(2, 3*m - 1) < Q(1, 2))
    for n in range(1, 101):
        # First integer m >= 2 with the ratio strictly below 1/n.
        m = (2*n + 1)//3 + 1
        check("dimension choice", Q(2, 3*m - 1) < Q(1, n)
              and (m == 2 or Q(2, 3*(m-1) - 1) >= Q(1, n)))


# Polynomials in ascending coefficient order. Integrals below are over [0,1].
def add(*polys):
    out = [0]*max(map(len, polys))
    for p in polys:
        for i, a in enumerate(p):
            out[i] += a
    return tuple(out)


def mul(*polys):
    result = (1,)
    for p in polys:
        out = [0]*(len(result) + len(p) - 1)
        for i, a in enumerate(result):
            for j, b in enumerate(p):
                out[i+j] += a*b
        result = tuple(out)
    return result


def deriv(p):
    return tuple(i*p[i] for i in range(1, len(p))) or (0,)


def integral(p):
    return sum(Q(a, i+1) for i, a in enumerate(p))


def radial_multiplier():
    # Section 4. Write U=V+h^2 W-e. For any polynomial w vanishing
    # at both ends, the residual paired with 2bw'+b'w equals the
    # integrated expression before taking a weak limit. Test the two
    # sides separately, without assuming w solves an eigen-equation.
    for i, j, k, ell, n in product(range(1, 5), range(3), range(3),
                                   range(4), (2, 5)):
        w = mul((0, 1, -1), (1, i, -j))
        b = mul((0, 1, -1), (ell-1, j-1, 2*k-1))
        A = (1, k, j)
        U = (ell-2, i, -k, j+1)
        h2 = Q(1, n*n)
        dw, db = deriv(w), deriv(b)
        residual = add(mul((-h2,), deriv(mul(A, dw))), mul(U, w))
        test = add(mul((2,), b, dw), mul(db, w))
        kin = add(mul((2,), A, db), mul((-1,), deriv(A), b))
        pot = add(mul(b, deriv(U)), mul((h2/2,), deriv(mul(A, deriv(db)))))
        lhs = integral(mul(residual, test))
        rhs = h2*integral(mul(kin, dw, dw)) - integral(mul(pot, w, w))
        check("radial multiplier", lhs == rhs, (i, j, k, ell, n))

    # Factorization of the first-order transport integrand with
    # A=x^2, f=y^2 and positive rational x,y. Variables dx,dy,db
    # are arbitrary first derivatives at the test point.
    for x, y in product(range(1, 5), repeat=2):
        for dx, dy, b, db in product(range(-2, 3), repeat=4):
            lhs = 2*y*y*db + (2*y*dy - Q(2*y*y*dx, x))*b
            rhs = 2*x*y*(Q(db*y + b*dy, x) - Q(b*y*dx, x*x))
            check("transport factorization", lhs == rhs)


def ordered_levels():
    # Section 5. Compare the first k level sums of affine branches,
    # including repeated branches, at equally spaced rational parameters.
    lines = list(product(range(-2, 3), repeat=2)) + [(0, 0)]*2
    values = [sorted(10*a + b*j for a, b in lines) for j in range(11)]
    for k in range(1, len(lines) + 1):
        sums = [sum(row[:k]) for row in values]
        for a, b, c in zip(sums, sums[1:], sums[2:]):
            check("ordered spectral sums", a + c <= 2*b)

    # Piecewise affine F on five unit intervals. Compute twice the
    # band integral by range intersection and by discrete integration
    # by parts against the clipped ordinates. The threshold is p/2.
    for y in product(range(-2, 3), repeat=6):
        slopes = [b-a for a, b in zip(y, y[1:])]
        jumps = [b-a for a, b in zip(slopes, slopes[1:])]
        variation = sum(map(abs, jumps))
        for p in (1, 2, 3):
            edges = [max(-p, min(p, 2*v)) for v in y]
            direct = sum(abs(v)*max(0, min(p, 2*max(a, b)) - max(-p, 2*min(a, b)))
                         for a, b, v in zip(y, y[1:], slopes))
            parts = edges[-1]*slopes[-1] - edges[0]*slopes[0]
            parts -= sum(e*j for e, j in zip(edges[1:-1], jumps))
            bound = p*(2*max(map(abs, slopes)) + variation)
            check("clipping and variation", direct == parts <= bound, (y, p))

    for d in range(4, 52, 2):
        for j in range(1, 11):
            h = Q(1, j)
            delta = h**(3*d + 4)
            check("exceptional set exponents", delta*(h**(-d))**3/h**2 == h*h)


def slope_identity():
    # Section 5. Cycle graph with four vertices and Delta <= 0.
    # Along each edge weight the squared difference by the mean of
    # the endpoint values of rho. Both slope formulas are doubled.
    def lap(u):
        return [u[(i+1) % 4] + u[i-1] - 2*u[i] for i in range(4)]

    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))

    modes = [(1, 1, 1, 1), (1, -1, 1, -1)]
    modes += [(a, b, -a, -b) for a, b in product(range(-2, 3), repeat=2) if a or b]
    for u, rho in product(modes, product(range(3), repeat=4)):
        energy = Q(-dot(u, lap(u)), dot(u, u))
        check("cycle eigenvectors", all(-v == energy*a for v, a in zip(lap(u), u)))
        weighted = dot(rho, [x*x for x in u])
        grad2 = sum((rho[i] + rho[i-1])*(u[i] - u[i-1])**2 for i in range(4))
        lap_rho = dot(lap(rho), [x*x for x in u])
        for d in (4, 6, 12):
            lhs = (d-2)*grad2 - 2*d*energy*weighted
            rhs = -4*energy*weighted + (d-2)*lap_rho
            check("conformal slope on a cycle", lhs == rhs, (u, rho, d))


def extended_families():
    # Section 7. Write s = sinh(r)^2. Check the circle coefficient
    # before multiplying the angular energy by the conformal factor.
    for s, z, excess in product((Q(1, 100), Q(1, 3), Q(1), Q(10)),
                                range(-6, 7), range(6)):
        y = z*z + excess
        angular = (y - z*z)/s + z*z/(s*(1+s))
        check("angular energy", angular == y/s - z*z/(1+s) >= 0)

    # Section 8. t = tanh(u/2) gives rational C = cosh u, S = sinh u.
    # Differentiate the shifted point C q + S n/2 in the ambient space.
    for i in range(-49, 50):
        t = Q(i, 50)
        c, s = (1 + t*t)/(1 - t*t), 2*t/(1 - t*t)
        b = 2*s/c
        speed = c - b*s/2
        check("magnetic conjugacy", abs(b) < 2 and c*c - s*s == 1
              and speed*c == 1 and (4*c*speed, 2*s*speed) == (4, b))

    # Section 9. Include zero, half-bound equality, and rates near two.
    for d in range(4, 52, 2):
        threshold = Q(2, d-2)
        rates = {Q(i, 16) for i in range(32)} | {threshold, Q(1999, 1000)}
        for kappa in sorted(rates):
            D = 2 + (d-2)*kappa
            ratio = 2/D
            check("rate interval", Q(1, d-1) < ratio <= 1
                  and (ratio < Q(1, 2)) == (kappa > threshold)
                  and (ratio == Q(1, 2)) == (kappa == threshold)
                  and (ratio == 1) == (kappa == 0))
            upper = max(Q(1), kappa*kappa)
            c2, eps = (upper + 4)/2, (4 - upper)/8
            check("domination margin", upper + 2*eps < c2 < 4)


def main():
    geometry()
    radial_multiplier()
    ordered_levels()
    slope_identity()
    extended_families()
    for name, size in counts.items():
        print("{:>7}  {}".format(size, name))
    print("PASS: {} finite checks in {} groups.".format(sum(counts.values()), len(counts)))
    print("Geometric, spectral and limiting assertions require the analytic proofs.")


if __name__ == "__main__":
    main()
