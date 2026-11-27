"""Check C: the exact geometric certificate (Proposition 3.1 and Appendix B).

All identities are checked exactly in L = Q[r]/(P(r)), P(r) = 16r^6 - 48r^5 + 48r^4 - 16r^3 - 4r^2 + 4r + 1:
* t = 1/(1 - 2c) with c = 4r^4 - 8r^3 + 6r^2 - 2r is a root of x^3 - x^2 - x - 1, and r(1-r) = (1-c)^2;
* the matrices A, B of (3.4): the trace triple of F = A^3 B^2, W = A B^-1 A B A B (after U -> U^2/det U),
  the commutator-trace condition, tr F^[2] + 2 = 2t(t-1), the identities A = F W^-1 F W^-1 F^-1,
  B = W^-1 F^-1 W F^-1 W^-1 F^-1, and the two filled relators, all projectively;
* the vertex coordinates (B.1): every tetrahedron has the stated shape;
* the face pairings and the encoding (B.2) of the pairing maps by M_1, ..., M_5, and
  A = M_1^-1, B = M_3^-1 M_1^2;
* the six edge equations and the filling equation;
* numerically, the signed dilogarithm sum of the shapes equals V = D(beta).
"""

import cmath
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from blib import *

P = [1, 4, -4, -16, 48, -48, 16]       # coefficients of P(r), low degree first
L = NF([Fraction(x, 16) for x in P])   # make it monic: divide by 16
r = L.gen()
one = L([1])
zero = L([0])

print("C1. The field L and the elements c, t")
check(all(peval(P, Fraction(n, d)) != 0 for n in range(-4, 5) for d in (1, 2, 4, 8, 16) if n), "P(r) has no rational root")
c = 4 * r ** 4 - 8 * r ** 3 + 6 * r ** 2 - 2 * r
t = 1 / (1 - 2 * c)
check(t ** 3 - t ** 2 - t - 1 == zero, "t = (1 - 2c)^-1 satisfies t^3 - t^2 - t - 1 = 0 in L")
check(r * (1 - r) == (1 - c) ** 2, "r (1 - r) = (1 - c)^2")
check(c == (t - 1) / (2 * t), "c = (t - 1)/(2t)")
b = 2 / (1 - t)
a = 1 / (1 - c)

print("C2. The holonomy generators")


def mat(a11, a12, a21, a22):
    return [[a11, a12], [a21, a22]]


def mmul(X, Y):
    return [[X[0][0] * Y[0][0] + X[0][1] * Y[1][0], X[0][0] * Y[0][1] + X[0][1] * Y[1][1]],
            [X[1][0] * Y[0][0] + X[1][1] * Y[1][0], X[1][0] * Y[0][1] + X[1][1] * Y[1][1]]]


def det(X):
    return X[0][0] * X[1][1] - X[0][1] * X[1][0]


def minv(X):
    d = det(X)
    return [[X[1][1] / d, -X[0][1] / d], [-X[1][0] / d, X[0][0] / d]]


def tr(X):
    return X[0][0] + X[1][1]


def sq2(X):
    """U^[2] = U^2 / det U"""
    Y = mmul(X, X)
    d = det(X)
    return [[Y[i][j] / d for j in range(2)] for i in range(2)]


def proj_eq(X, Y):
    return all(X[i][j] * Y[k][l] == X[k][l] * Y[i][j] for i in range(2) for j in range(2) for k in range(2) for l in range(2))


def is_scalar(X):
    return X[0][1].is_zero() and X[1][0].is_zero() and X[0][0] == X[1][1]


def word(wd, gens):
    M = mat(one, zero, zero, one)
    for ch in wd:
        M = mmul(M, gens[ch])
    return M


pr = 432 * r ** 5 - 1552 * r ** 4 + 1988 * r ** 3 - 1084 * r ** 2 + 130 * r + 82
qr = -240 * r ** 5 + 768 * r ** 4 - 916 * r ** 3 + 508 * r ** 2 - 84 * r - 22
sr = 64 * r ** 5 - 544 * r ** 4 + 1064 * r ** 3 - 828 * r ** 2 + 192 * r + 20
A = mat(zero, one, -1 / c, 2 * one)
B = mat(pr / 53, qr / 53, sr / 53, one)
gens = {"a": A, "b": B, "A": minv(A), "B": minv(B)}
F = word("aaabb", gens)
Wm = word("aBabab", gens)
F2, W2 = sq2(F), sq2(Wm)
x, y, z = tr(F2), tr(W2), tr(mmul(F2, W2))
check(x == 2 * t ** 2 - 2 * t - 2 and y == 2 * t ** 2 - 2 * t - 2, "tr F^[2] = tr W^[2] = 2t^2 - 2t - 2")
check(z == -2 * t ** 2 + 4 * t, "tr(F^[2] W^[2]) = -2t^2 + 4t")
comm = x * x + y * y + z * z - x * y * z - 2
check(comm - 2 == -16 * t ** 2 + 24 * t + 8 and not (comm - 2).is_zero(),
      "commutator trace x^2 + y^2 + z^2 - xyz - 2 differs from 2 by -16t^2 + 24t + 8 != 0 (irreducible pair)")
check(x + 2 == 2 * t * (t - 1) and not (x + 2).is_zero(), "tr F^[2] + 2 = tr W^[2] + 2 = 2t(t-1) != 0")
check(proj_eq(sq2(F), F2) and proj_eq(mmul(F, F), F2), "U^[2] depends only on the projective class of U")
Fi, Wi = minv(F), minv(Wm)
check(proj_eq(A, mmul(mmul(mmul(mmul(F, Wi), F), Wi), Fi)), "A = F W^-1 F W^-1 F^-1 in PGL_2(L)")
check(proj_eq(B, mmul(mmul(mmul(mmul(mmul(Wi, Fi), Wm), Fi), Wi), Fi)), "B = W^-1 F^-1 W F^-1 W^-1 F^-1 in PGL_2(L)")
for rel in ["aBabbaaabbaBabab", "aabbaBabbaabABAb"]:
    check(is_scalar(word(rel, gens)), f"filled relator {rel} is the identity in PGL_2(L)")

print("C3. The developed triangulation")
INF = None
u = qr / 53
vv = (-1 - 5 * r + 22 * r ** 2 - 36 * r ** 3 + 28 * r ** 4 - 8 * r ** 5) / 2
ww = (27 - 104 * r + 412 * r ** 2 - 644 * r ** 3 + 512 * r ** 4 - 160 * r ** 5) / 77
half = L([Fraction(1, 2)])
Z = [
    [u, c, zero, vv],
    [c, one, ww, half],
    [half, zero, u, c],
    [INF, 2 * c, c, one],
    [c, one, half, zero],
    [INF, zero, one, c],
]
shapes = [a, r, 1 - r, b, b, c]


def hom(p):
    return (one, zero) if p is INF else (p, one)


def cross(z0, z1, z2, z3):
    """[z0, z1; z2, z3] = (z0 - z2)(z1 - z3)/((z0 - z3)(z1 - z2)) with homogeneous coordinates."""
    def dd(p, q):
        (p1, p2), (q1, q2) = hom(p), hom(q)
        return p1 * q2 - p2 * q1
    return (dd(z0, z2) * dd(z1, z3)) / (dd(z0, z3) * dd(z1, z2))


for i in range(6):
    check(cross(*Z[i]) == shapes[i], f"tetrahedron {i}: shape [z0, z1; z2, z3] = {['a','r','1-r','b','b','c'][i]}")

PAIR = [
    ["1/0132", "2/0132", "1/2310", "2/2310"],
    ["0/0132", "0/3201", "4/0132", "3/0132"],
    ["0/3201", "0/0132", "4/2310", "3/2310"],
    ["2/3201", "5/0132", "1/0132", "5/1023"],
    ["5/2310", "2/3201", "5/3201", "1/0132"],
    ["4/2310", "3/0132", "4/3201", "3/1023"],
]
ENC = [[1, -5, -2, 0], [-1, 2, 0, -4], [0, 5, 0, -3], [3, 0, 4, 1], [-1, 0, 0, 0], [0, 0, 1, -1]]


def frame(pts):
    """matrix sending [1:0], [0:1], [1:1] to the three given points."""
    P1, P2, P3 = (hom(p) for p in pts)
    # solve P3 = al P1 + be P2
    dt = P1[0] * P2[1] - P1[1] * P2[0]
    al = (P3[0] * P2[1] - P3[1] * P2[0]) / dt
    be = (P1[0] * P3[1] - P1[1] * P3[0]) / dt
    return [[al * P1[0], be * P2[0]], [al * P1[1], be * P2[1]]]


pairmap = {}
ok_glue = True
for i in range(6):
    for k in range(4):
        j, perm = PAIR[i][k].split("/")
        j = int(j)
        perm = [int(ch) for ch in perm]
        hs = [h for h in range(4) if h != k]
        src = [Z[j][perm[h]] for h in hs]
        dst = [Z[i][h] for h in hs]
        M = mmul(frame(dst), minv(frame(src)))
        pairmap[(i, k)] = M
        # consistency: the face opposite perm[k] of tetrahedron j is glued back by the inverse
        ok_glue &= PAIR[j][perm[k]].split("/")[0] == str(i)
check(ok_glue, "the face pairings are symmetric (each pairing is matched by its inverse)")
Mdef = {1: (0, 0), 2: (1, 1), 3: (3, 0), 4: (3, 2), 5: (2, 1)}
Ms = {e: pairmap[pos] for e, pos in Mdef.items()}
ok = True
for i in range(6):
    for k in range(4):
        e = ENC[i][k]
        target = mat(one, zero, zero, one) if e == 0 else (Ms[e] if e > 0 else minv(Ms[-e]))
        ok &= proj_eq(pairmap[(i, k)], target)
check(ok, "every face-pairing map equals the encoded product of M_1, ..., M_5 (table (B.2))")
check(proj_eq(A, minv(Ms[1])) and proj_eq(B, mmul(minv(Ms[3]), mmul(Ms[1], Ms[1]))),
      "A = M_1^-1 and B = M_3^-1 M_1^2 in PGL_2(L)")

print("C4. Edge equations and filling equation")
EQ = [
    ([2, 1, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0], 1),
    ([0, -2, -2, 0, 0, 0], [-2, 2, 2, -1, -1, 0], 1),
    ([-1, 0, 0, 0, -2, 0], [1, -1, -1, 0, 2, -1], -1),
    ([-1, 0, 0, -2, 0, 0], [1, -1, -1, 2, 0, -1], -1),
    ([0, 1, 1, 2, 2, 2], [0, 0, 0, 0, 0, 0], 1),
    ([0, 0, 0, 0, 0, -2], [0, 0, 0, -1, -1, 2], 1),
    ([1, -2, 0, 1, 1, 1], [-2, 1, 3, -1, -1, 0], 1),
]
for idx, (U, Wexp, eta) in enumerate(EQ):
    val = one
    for zj, uj, wj in zip(shapes, U, Wexp):
        val = val * zj ** uj * (1 - zj) ** wj
    check(val == eta * one, f"equation {idx}: prod z_j^U (1 - z_j)^W = {eta}")

print("C5. The dilogarithm sum")
tc = [rt for rt in poly_roots_complex([-1, -1, -1, 1]) if rt.imag > 0][0]
V = 4 * D(tc) - D(tc ** 2)
rroots = poly_roots_complex(P)
best = None
for rr in rroots:
    tv = t.value(rr)
    if abs(tv - tc) < 1e-8:
        best = rr
check(best is not None, "some root r of P(r) gives the embedding with t in the upper half-plane")
vals = [s.value(best) for s in shapes]
total = sum(D(zv) for zv in vals)
check(abs(abs(total) - V) < 1e-10, f"|sum of D over the six shapes| = {abs(total):.12f} = V = 2D(b) + 2D(c)")
check(abs(D(vals[0]) - D(vals[5])) < 1e-12 and abs(D(vals[1]) + D(vals[2])) < 1e-12,
      "D(a) = D(c) and D(r) + D(1 - r) = 0")

finish("check_C_triangulation")
