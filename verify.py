#!/usr/bin/env python3
"""Exact finite models for the Heintze classification argument. Python 3.8+."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, isqrt, prod


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def unit(n, j):
    return tuple(F(i == j) for i in range(n))


def plus(*vs):
    return tuple(map(sum, zip(*vs)))


def mul(c, v):
    return tuple(c * x for x in v)


def diff(v, w):
    return plus(v, mul(-1, w))


def mat(n, m, entry):
    return tuple(tuple(F(entry(i, j)) for j in range(m)) for i in range(n))


def ident(n):
    return mat(n, n, lambda i, j: i == j)


def zero(n):
    return mat(n, n, lambda i, j: 0)


def transpose(A):
    return tuple(zip(*A))


def mv(A, v):
    return tuple(sum(a * b for a, b in zip(row, v)) for row in A)


def mm(A, B):
    return transpose(tuple(mv(A, v) for v in transpose(B)))


def scale(c, A):
    return tuple(mul(c, row) for row in A)


def add(*As):
    return tuple(plus(*rows) for rows in zip(*As))


def eliminate(A):
    """Rank and determinant by rational row operations for square matrices."""
    M = [list(map(F, row)) for row in A]
    n, row, det = len(M), 0, F(1)
    for j in range(n):
        p = next((i for i in range(row, n) if M[i][j]), None)
        if p is None:
            continue
        if p != row:
            M[p], M[row] = M[row], M[p]
            det = -det
        a = M[row][j]
        det *= a
        for i in range(row + 1, n):
            if M[i][j]:
                M[i] = list(diff(M[i], mul(M[i][j] / a, M[row])))
        row += 1
    return row, det if row == n else F(0)


def unipotent(J, t):
    """exp(tJ), i.e. the flow with its scalar exp(weight*t) divided out."""
    n, term = len(J), ident(len(J))
    result = term
    for k in range(1, n + 1):
        term = scale(F(t) / k, mm(term, J))
        if term == zero(n):
            return result
        result = add(result, term)
    raise AssertionError("non-nilpotent input")


def get_generator(U):
    """The finite logarithm at one unit of normalized height."""
    n = len(U)
    W = add(U, scale(-1, ident(n)))
    term, J = W, zero(n)
    for k in range(1, n + 1):
        if term == zero(n):
            return J
        J = add(J, scale(F((-1) ** (k + 1), k), term))
        term = mm(term, W)
    raise AssertionError("input is not unipotent")


def nullities(J):
    n, P = len(J), ident(len(J))
    out = []
    for k in range(1, n + 1):
        P = mm(P, J)
        rank, _ = eliminate(P)
        out.append(n - rank)
        if rank == 0:
            return tuple(out)
    raise AssertionError("bad kernel filtration")


def test_heights():
    # Equal dimension and equal largest block, different second nilpotent type.
    n = 7
    def blocks(ends):
        return mat(n, n, lambda i, j: j == i+1 and j not in ends)
    J, K = blocks({3, 5}), blocks({3, 6})
    check(nullities(J) == (3, 6, 7), "3+2+2")
    check(nullities(K) == (3, 5, 7), "3+3+1")
    # Change coordinates by R = I + H with H^2 = 0.
    H = mat(n, n, lambda i, j: (i+j+1) if i >= 4 and j < 3 else 0)
    R, Ri = add(ident(n), H), add(ident(n), scale(-1, H))
    check(mm(R, Ri) == ident(n), "inverse shear")
    c = F(3, 2)
    Jp = scale(1/c, mm(mm(R, J), Ri))
    check(get_generator(unipotent(Jp, c)) == scale(c, Jp), "matrix log")
    check(nullities(Jp) == nullities(J), "kernel ranks under basis change")
    for t in (-5, -1, F(0), F(1, 3), 1, 4):
        # This transport must be independent of t in (25).
        transport = mm(mm(unipotent(Jp, -c*t), R), unipotent(J, t))
        check(transport == R, "height mismatch")
    check(mm(unipotent(Jp, -1), mm(R, unipotent(J, 1))) != R,
          "omitting the height factor should fail")
    check(unipotent(K, -1) != unipotent(J, -1), "wrong block partition")
    # Equal subdivisions in (21) with n = exp(t) formally remove the scalar.
    head, top = unit(n, 0), unit(n, 2)
    for t in (1, 2, 4, 8):
        check(mv(unipotent(J, t), head) == head, "eigenline")
        check(mv(unipotent(J, t), top)[:3] == (F(t*t, 2), t, 1),
              "quadratic logarithmic obstruction")
    print("PASS  heights with c=3/2 and kernel nullities (3,6,7) vs (3,5,7)")


def orbit(values):
    return {F((a-c)*(b-d), (a-d)*(b-c)) for a, b, c, d in permutations(values)}


def pair(lam, u, w):
    entries = [u[2*i]*w[2*i] + u[2*i+1]*w[2*i+1] for i in range(4)]
    return (sum(entries), sum(x * y for x, y in zip(lam, entries)), F(0))


V0, Z0 = (F(0),)*8, (F(0),)*3


def times2(lam, g, h):
    u, w, z = g
    v, y, c = h
    return plus(u, v), plus(w, y), plus(z, c, pair(lam, u, y))


def inv2(lam, g):
    u, w, z = g
    return mul(-1, u), mul(-1, w), diff(pair(lam, u, w), z)


def edge(lam, g, h):
    return times2(lam, inv2(lam, g), h)


def bracket(lam, u, w):
    g, h = (u, V0, Z0), (V0, w, Z0)
    comm = edge(lam, times2(lam, h, g), times2(lam, g, h))
    check(comm == (V0, V0, pair(lam, u, w)), "ordered commutator")
    return comm[2]


def pencil(lam):
    # Reconstruct from evaluations of the ordered commutators, then take det.
    e = ident(8)
    coeff = [[bracket(lam, u, w) for w in e] for u in e]
    def determinant(s, t):
        return eliminate(mat(8, 8, lambda i, j:
                             s*coeff[i][j][0] + t*coeff[i][j][1]))[1]
    # An 8 by 8 linear pencil has degree <= 8 at t = 1.
    for s in range(-5, 4):
        check(determinant(s, 1) == prod((s+x)**2 for x in lam), "pencil")
    check(determinant(1, 0) == 1, "no root at infinity")
    for x in lam:
        check(determinant(-x, 1) == 0, "missing root")


def sqrt_abs(x):
    x = abs(F(x))
    y = F(isqrt(x.numerator), isqrt(x.denominator))
    check(y*y == x, "test sample must be a rational square")
    return y


def test_pencils():
    lam = tuple(map(F, (0, 1, 2, 3)))
    bad = tuple(map(F, (0, 1, 2, 4)))
    perm = (2, 0, 3, 1)
    # T(1,a,0) = (2+a,1+2a,0). The third generator has resonant weight 3.
    T = ((2, 1, 3), (1, 2, -2), (0, 0, 1))
    good = [None] * 4
    for i, a in enumerate(lam):
        good[perm[i]] = (1+2*a)/(2+a)
    for vals in (lam, good, bad):
        pencil(vals)
    check(orbit(lam) == orbit(good) == orbit([7-5*x for x in lam]), "projective control")
    check(orbit(lam).isdisjoint(orbit(bad)), "pencil collision")
    check(len(orbit(lam)) == len(orbit(bad)) == 6, "six ratios")

    J = mat(8, 8, lambda i, j: i % 2 == 0 and j == i+1)
    K = scale(-1, transpose(J))
    Z = mat(3, 3, lambda i, j: i == 0 and j == 2)
    Zp = mat(3, 3, lambda i, j: (2-i) if i < 2 and j == 2 else 0)
    def block(i, j, dual):
        k = j // 2
        if i // 2 != perm[k]:
            return 0
        h = k + 1
        if dual:
            return (2+lam[k]) * ((1, 0), (-h, 1))[i % 2][j % 2]
        return ((1, h), (0, 1))[i % 2][j % 2]
    P = mat(8, 8, lambda i, j: block(i, j, False))
    Q = mat(8, 8, lambda i, j: block(i, j, True))
    for A, src, dst in ((P, J, J), (Q, K, K), (T, Z, Zp)):
        check(eliminate(A)[1] != 0, "singular witness")
        check(mm(A, src) == mm(dst, A), "nilpotent conjugacy")
        for t in (-3, F(2, 5), 7):
            check(mm(A, unipotent(src, t)) == mm(unipotent(dst, t), A),
                  "resonant block transport")
    check(mm(T, Z) != mm(Z, T), "wrong resonant Jordan alignment should fail")

    E = ident(8)
    def B(u, w):
        return pair(lam, u, w)
    def Bp(u, w):
        return pair(good, u, w)
    def correction(x):
        return (F(2, 3)*x*sqrt_abs(x), F(0), F(0))
    def linear(g):
        u, w, z = g
        return mv(P, u), mv(Q, w), mv(T, z)
    def mapped(g):
        u, w, z = g
        return linear((plus(u, mul(sqrt_abs(w[0]), E[0])), w, plus(z, correction(w[0]))))
    edge_count = 0
    for u, w in product(E, repeat=2):
        b = B(u, w)
        check(mv(T, b) == Bp(mv(P, u), mv(Q, w)), "bracket tensor")
        g1, g2 = (u, w, unit(3, 2)), (w, u, unit(3, 1))
        check(linear(times2(lam, g1, g2)) == times2(good, linear(g1), linear(g2)),
              "linear witness in ordered coordinates")
        for vals, jz in ((lam, Z), (good, Zp), (bad, Z)):
            lhs = mv(jz, pair(vals, u, w))
            rhs = plus(pair(vals, mv(J, u), w), pair(vals, u, mv(K, w)))
            check(lhs == rhs, "derivation identity")
        # Ordered group coordinates. Compare two short edges in the same w-slice.
        for d in (1, 4, 25):
            for sign in (-1, 1):
                h = mul(F(sign, d), w)
                # Start at x=0 in the first w-coordinate. The shear is rough here.
                z = unit(3, 2)
                p, q = (u, V0, z), (V0, V0, plus(z, B(u, h)))
                inc = (V0, h, Z0)
                pe, qe = times2(lam, p, inc), times2(lam, q, inc)
                check(edge(lam, p, pe) == edge(lam, q, qe) == inc, "short input edges")
                p0, p1, q0, q1 = map(mapped, (p, pe, q, qe))
                ep, eq = edge(good, p0, p1), edge(good, q0, q1)
                check(ep == eq and ep[2] == mv(T, correction(h[0])), "common shear defect")
                recovered = diff(diff(p1[2], p0[2]), diff(q1[2], q0[2]))
                check(recovered == mv(T, B(u, h)) == Bp(diff(p0[0], q0[0]), ep[1]),
                      "short-edge recovery")
                check(diff(p1[0], q1[0]) == mv(P, u), "transverse difference")
                if h[0]:
                    check(any(ep[2]) and any(ep[0]), "degenerate shear test")
                edge_count += 1
    print("PASS  3 degree-8 pencils, 192 commutators, 64 mixed basis pairs")
    print("PASS  disjoint cross-ratio orbits and projective positive control")
    print("PASS  %d paired short edges with resonant Jordan mixing" % edge_count)



def test_averaging():
    """A step-six group. The normal fiber is nonabelian, its center moves."""
    n = 6
    top, first = unit(n, n-1), unit(n, 0)
    def action(t, v):
        # exp(t ad X) on the ideal spanned by E_0,...,E_5.
        return tuple(sum(F(t)**(i-j)*v[j]/factorial(i-j) for j in range(i+1))
                     for i in range(n))

    # I = {x=0}, [A,B]=E_5. Use ordered (A,B) coordinates.
    def times(g, h):
        x, a, b, v = g
        y, c, d, w = h
        return (x+y, a+c, b+d, plus(v, action(x, w), mul(a*d, top)))

    def inv(g):
        x, a, b, v = g
        return (-x, -a, -b, action(-x, diff(mul(a*b, top), v)))

    def displ(g, h):
        return times(inv(g), h)

    def dilation(r, g):
        x, a, b, v = g
        return (r**2*x, r**5*a, r**6*b, tuple(r**(1+2*j)*v[j] for j in range(n)))

    def primitive(x):
        s = max(F(0), min(F(1), x))
        return tuple(s**(j+1)/factorial(j+1) for j in range(n))

    def shifted(g):
        x, a, b, v = g
        return (x, a, b, plus(v, primitive(x)))

    def translate(fn, k):
        return lambda g: displ(fn(k), fn(times(k, g)))

    def average(fns):
        def averaged(g):
            x, a, b, _ = g
            vals = [fn(g)[3] for fn in fns]
            return (x, a, b, mul(F(1, len(vals)), plus(*vals)))
        return averaged

    e = (F(0), F(0), F(0), mul(0, first))
    a0, b0 = (0, 1, 0, e[3]), (0, 0, 1, e[3])
    check(displ(times(b0, a0), times(a0, b0))[3] == top, "fiber bracket")
    vals = (F(-3, 2), F(-1, 3), F(0), F(1, 4), F(3, 4), F(1), F(5, 3))
    samples = [(x, i-2, 3-i, plus(mul(x, first), unit(n, i % n)))
               for i, x in enumerate(vals)]
    shifts = [samples[i] for i in (0, 2, 3, 5)]
    translated = [translate(shifted, k) for k in shifts]
    avg = average(translated)
    failed_without_adjoint = 0
    for g, h in product(samples, repeat=2):
        check(times(g, inv(g)) == e == times(inv(g), g), "inverse")
        check(times(dilation(2, g), dilation(2, h)) == dilation(2, times(g, h)),
              "graded product")
        check(times(times(g, h), b0) == times(g, times(h, b0)), "associativity sample")
        base = displ(g, h)
        dt = h[0]-g[0]
        corrections = []
        for fn in translated:
            Sg = displ(g, fn(g))[3]
            Sh = displ(h, fn(h))[3]
            exact = diff(Sh, action(-dt, Sg))
            corrections.append(exact)
            observed = displ(fn(g), fn(h))
            check(observed[:3] == base[:3] and displ(base, observed)[3] == exact,
                  "adjoint displacement (29)")
            if diff(Sh, Sg) != exact:
                failed_without_adjoint += 1
            for j, v in enumerate(exact):
                check(abs(v) <= min(abs(dt), 1)*abs(dt)**j/factorial(j),
                      "integrated displacement bound")
        check(displ(base, displ(avg(g), avg(h)))[3] ==
              mul(F(1, len(shifts)), plus(*corrections)), "affine average")
        rhs = average([translate(shifted, times(k, g)) for k in shifts])
        check(translate(avg, g)(h) == rhs(h), "translation of average (32)")
        for i in (a0, b0):
            check(avg(times(i, g)) == times(i, avg(g)), "left fiber rule")
            check(avg(times(g, i)) == times(avg(g), i), "right fiber rule")
    check(failed_without_adjoint > 0, "adjoint control was vacuous")
    # Vanishing short edges amplified by polynomial conjugation.
    for t in (2, 10, 100):
        u = (t, 0, 0, e[3])
        v = (0, 0, 0, mul(F(1, t**(n-1)), first))
        conjugated = times(times(u, v), inv(u))[3]
        check(conjugated[-1] == F(1, factorial(n-1)), "highest surviving bracket")
        check(all(abs(x) <= F(1, t) for x in conjugated[:-1]), "lower brackets")
    print("PASS  step 6 with 49 translated averages, both fiber rules and adjoint transport")
    print("PASS  dropping Ad fails on %d translated edges" % failed_without_adjoint)


if __name__ == "__main__":
    test_heights()
    test_pencils()
    test_averaging()
    print("PASS (finite exact models only)")

