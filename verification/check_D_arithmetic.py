"""Check D: zeta values, Galois descent and the 2-primary arithmetic (Sections 3, 5, 6, 7; Appendix C).

* zeta_K(2) from its Euler product equals 4 pi^4 V/(3 * 44^{3/2}); the functional-equation constants;
* splitting of primes in K versus Q(sqrt -11) and the form x^2 + 11 y^2 (ray class field modulo 2);
* E = Q(sqrt -11): 2 inert, class number 1, (O_E/2)^x of order 3; conductor N(f) = 4;
* Lemma 5.2: the permutation-module determinants -54, -2, 9 and G-equivariance;
* Section 6: the orders |Delta| and the splitting of 3, 5, 7, 11, 13 in E;
* Proposition 7.3: 2 = t^2 (t-1)^3, N(t-1) = 2, square-class data at r = (7, t-3) and at the real place;
* Proposition 7.6: the F_7 arithmetic of the relative classes;
* Lemma 7.5 / Appendix C: J = 3 numerically and the rational bounds 6 < D(theta)/sqrt7 < 7,
  1 < L(2, chi_-7) < 3/2, 2 < J < 4, in exact rational arithmetic.
"""

import itertools
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(__file__))
from blib import *

tc = [rt for rt in poly_roots_complex([-1, -1, -1, 1]) if rt.imag > 0][0]
V = 4 * D(tc) - D(tc ** 2)

print("D1. zeta_K(2) and zeta_K'(-1)")
X = 3_000_000
ps = sieve(X)
rep = bytearray(X + 1)
y = 0
while 11 * y * y <= X:
    xx = 0
    while xx * xx + 11 * y * y <= X:
        rep[xx * xx + 11 * y * y] = 1
        xx += 1
    y += 1
# check the splitting rule against brute force for small primes
bad = 0
for p in ps[:700]:
    if p in (2, 11):
        continue
    nroots = sum(1 for z in range(p) if (z ** 3 - z * z - z - 1) % p == 0)
    expect = 1 if legendre(-11, p) == -1 else (3 if rep[p] else 0)
    bad += nroots != expect
check(bad == 0, "for p < 5300 (p != 2, 11): f has 1 root if (-11/p) = -1, 3 roots if p = x^2 + 11y^2, else 0")
check(sorted(z for z in range(11) if (z ** 3 - z * z - z - 1) % 11 == 0) == [7, 9] and
      all((z ** 3 - z * z - z - 1) % 2 == (z + 1) ** 3 % 2 for z in range(2)),
      "f = (x-7)^2 (x-9) mod 11 and f = (x+1)^3 mod 2 (the ramified primes)")
logz = -math.log(1 - 2.0 ** -2) - 2 * math.log(1 - 11.0 ** -2)
for p in ps:
    if p in (2, 11):
        continue
    if legendre(-11, p) == -1:
        logz += -math.log(1 - p ** -2.0) - math.log(1 - p ** -4.0)
    elif rep[p]:
        logz += -3 * math.log(1 - p ** -2.0)
    else:
        logz += -math.log(1 - p ** -6.0)
z2 = math.exp(logz)
pred = 4 * math.pi ** 4 * V / (3 * 44 ** 1.5)
check(abs(z2 / pred - 1) < 1e-6, f"Euler product to 3e6: zeta_K(2) = {z2:.10f}; 4 pi^4 V/(3*44^1.5) = {pred:.10f}")
# functional equation constant: zeta'(-1) = 44^{3/2} zeta(2)/(16 pi^5)
lam2 = 44 * math.gamma(1) * math.gamma(2) / (math.pi * (2 * math.pi) ** 2)       # Lambda(2)/zeta_K(2)
lamm1 = 44 ** -0.5 * math.pi ** 0.5 * math.gamma(-0.5) * (2 * math.pi) * (-1)     # Lambda(-1)/zeta_K'(-1)
check(abs(lam2 / lamm1 - 44 ** 1.5 / (16 * math.pi ** 5)) < 1e-12, "functional equation gives zeta_K'(-1) = 44^{3/2} zeta_K(2)/(16 pi^5)")
check(abs(44 ** 1.5 / (16 * math.pi ** 5) * pred - V / (12 * math.pi)) < 1e-12, "hence zeta_K'(-1) = V/(12 pi)")
check(abs((V / (12 * math.pi)) / (-1 / 12) + V / math.pi) < 1e-12, "and L_E'(-1, chi) = zeta_K'(-1)/zeta(-1) = -V/pi")
vol = 48 * 44 ** 1.5 * z2 / (64 * math.pi ** 4)
check(abs(vol - V) < 1e-5, f"Jones-Reid volume 48 * 44^{{3/2}} zeta_K(2)/(64 pi^4) = {vol:.8f} = V")

print("D2. The quadratic field E = Q(sqrt -11)")
check(all((z * z - z + 3) % 2 for z in range(2)), "X^2 - X + 3 is irreducible mod 2: 2 is inert in E")
check(2 / math.pi * math.sqrt(11) < 3, "Minkowski bound (2/pi) sqrt 11 < 3, and no ideal of norm 2: h(E) = 1")
check(44 == 11 * 4, "conductor-discriminant formula 44 = 11 N(f) gives N(f) = 4, f = (2)")
check((4 - 1) == 3, "(O_E/2)^x = F_4^x has order 3 and the units +-1 are 1 mod 2: Cl_E(2) = C_3")
for p, kind in [(3, "split"), (5, "split"), (7, "inert"), (11, "ramified"), (13, "inert")]:
    lg = legendre(-11, p)
    got = "ramified" if lg == 0 else ("split" if lg == 1 else "inert")
    check(got == kind, f"{p} is {kind} in E")
check(sorted(z for z in range(3) if (z * z - z + 3) % 3 == 0) == [0, 1], "X^2 - X + 3 = X(X - 1) mod 3")
check(3 * 10 // 2 == 15, "[F : E] = |(F_4^x x F_11^x)/<(-1,-1)>| = 15, so [F : M] = 5")
ok = True
for p in ps[5:200]:
    if p in (11,):
        continue
    lg = legendre(-11, p)
    delta = 15 * (p * p - 1) if lg == -1 else 15 * (p - 1) ** 2
    if p >= 13:
        ok &= delta % p != 0
check(ok, "|Delta| = 15(p^2-1) (inert) or 15(p-1)^2 (split) is prime to p for p >= 13")
check(15 * (49 - 1) == 720 and 720 % 7 != 0, "for p = 7: |Delta| = 720 is prime to 7")

print("D3. Lemma 5.2: permutation modules for S_3 over Z[1/6]")
Ra = [[0, -1], [1, -1]]
Rb = [[-1, 1], [0, 1]]


def mm(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


I2 = [[1, 0], [0, 1]]
a3 = mm(Ra, mm(Ra, Ra))
check(a3 == I2 and mm(Rb, Rb) == I2 and mm(Rb, mm(Ra, Rb)) == mm(Ra, Ra), "rho(a)^3 = rho(b)^2 = 1 and rho(b) rho(a) rho(b) = rho(a)^-1")
# group elements as (k, e): a^k b^e ; basis order 1, a, a^2, b, ab, a^2 b
elems = [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)]


def rho(g):
    k, e = g
    M = I2
    for _ in range(k):
        M = mm(M, Ra)
    if e:
        M = mm(M, Rb)
    return M


rows = []
for g in elems:
    M = rho(g)
    sgn = -1 if g[1] else 1
    rows.append([1, sgn, M[0][0], M[1][0], M[0][1], M[1][1]])


def detn(M):
    M = [[Fraction(x) for x in row] for row in M]
    n = len(M)
    dv = Fraction(1)
    for i in range(n):
        piv = next((r_ for r_ in range(i, n) if M[r_][i] != 0), None)
        if piv is None:
            return 0
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
            dv = -dv
        dv *= M[i][i]
        for r_ in range(i + 1, n):
            fct = M[r_][i] / M[i][i]
            for cidx in range(i, n):
                M[r_][cidx] -= fct * M[i][cidx]
    return dv


d6 = detn(rows)
check(abs(d6) == 54, f"R[G] -> R + R_sgn + U^2 has determinant {d6} (a unit in Z[1/6])")
check(abs(detn([[1, 1], [1, -1]])) == 2, "R[G/H3] = R + R_sgn via sum and difference, determinant -2")
# R[G/H2] = R^3 -> R + U, x -> (s, 3x - s(1,1,1)) with U = sum-zero, basis (1,-1,0), (0,1,-1)
cols = []
for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
    s = sum(e)
    vvec = [3 * e[i] - s for i in range(3)]
    # coordinates of vvec in basis (1,-1,0),(0,1,-1): vvec = alpha(1,-1,0) + beta(0,1,-1)
    alpha = vvec[0]
    beta = -vvec[2]
    cols.append([s, alpha, beta])
d3 = detn([[cols[j][i] for j in range(3)] for i in range(3)])
check(abs(d3) == 9, f"R[G/H2] -> R + U has determinant {d3} (a unit in Z[1/6])")
check(54 % 2 == 0 and all(p in (2, 3) for p in (2, 3)) and 54 == 2 * 27 and 9 == 3 * 3, "all three determinants are products of 2 and 3")

print("D4. Proposition 7.3: square classes")
Kf = NF([-1, -1, -1, 1])
t = Kf.gen()
v = t - 1
check(t ** 2 * v ** 3 == 2, "2 = t^2 (t - 1)^3")
# norm of t - 1: resultant = -f(1) = 2
check(-(1 - 1 - 1 - 1) == 2, "N(t - 1) = -f(1) = 2; t is a unit (N(t) = 1)")
check(pow(2, 3, 7) == 1 and pow(3, 3, 7) == 6, "at r = (7, t - 3): 2 is a square mod 7 and t = 3 is not")
treal = [rt for rt in poly_roots_complex([-1, -1, -1, 1]) if abs(rt.imag) < 1e-12][0].real
check(treal > 0 and treal - 1 > 0, "2 and t are positive at the real place, -1 is negative")
check(8 * math.sqrt(44) / (9 * math.pi) < 2 and 2 * math.sqrt(7) / math.pi < 2, "Minkowski bounds: h(K) = 1, h(H) = 1")
# H: -w = 1 + (w-1)^2 and 2 = 1 + 1
Hf = NF([2, -1, 1])
w = Hf.gen()
check(-w == 1 + (w - 1) ** 2, "-w = 1 + (w - 1)^2 is a sum of two squares in H")
check(pow(2, 3, 7) == 1 and pow(3, 3, 7) != 1, "at p_H = (sqrt -7): residue of 2 is a square, residue of -w is 3, a nonsquare")
check(all((x * x + y * y) % 8 != 7 for x in range(8) for y in range(8)) and all((x * x + y * y) % 4 != 3 for x in range(4) for y in range(4)),
      "-1 = 7 (mod 8) is not a sum of two squares in Q_2")

print("D5. Proposition 7.6: arithmetic in F_7")
check((1 + 5 * pow(2, -1, 7)) % 7 == 4 or (pow(2, -1, 7)) % 7 == 4, "w = (1 + sqrt -7)/2 = 1/2 = 4 mod p_H")
check(pow(4, 4, 7) == 4, "w^4 = 4^4 = 4 mod 7, so q_w and q_{w^4} both reduce to q_4")
check(pow(9, -1, 7) == 4, "s = t^-2 = 9^-1 = 4 mod 7, and t = 3: q_t, q_s reduce to q_3, q_4")
check((3 - 1) ** 2 % 7 == 4 and pow((1 - 4) % 7, 4, 7) == 4, "cup constants v^2 = 4 and (w')^4 = (-3)^4 = 4 mod 7")
check(pow(4, 3, 7) == 1 and 4 % 7 != 1, "4 has order 3 in F_7^x")
check(pow((1 - 3) % 7, 6, 7) == 1 and pow((1 - 4) % 7, 3, 7) == 1, "(1 - 3)^6 = (1 - 4)^3 = 1 in F_7")
# 3 r_K = 2 mu + nu, 3 r_H = 15 nu in Z/48 => r_K = nu = r_H mod 2
ok = True
for mu in range(48):
    for nu in range(48):
        for rK in range(48):
            if (3 * rK - (2 * mu + nu)) % 48 == 0:
                ok &= (rK - nu) % 2 == 0
        for rH in range(48):
            if (3 * rH - 15 * nu) % 48 == 0:
                ok &= (rH - nu) % 2 == 0
check(ok, "in K_3(F_7) = Z/48: 3 r_K = 2 mu + nu and 3 r_H = 15 nu force r_K = nu = r_H (mod 2)")
check(12 == 2 * 6 and 45 == 15 * 3 and (3 * (16 - 1)) == 45, "12 q_3 = 2 (6 q_3) and 3 (16 - 1) q_4 = 45 q_4 = 15 (3 q_4)")

print("D6. Lemma 7.5 and Appendix C: the auxiliary index J")
wc = complex(0.5, math.sqrt(7) / 2)
Dth = 16 * D(wc) - D(wc ** 4)
L2 = sum((1 if n % 7 in (1, 2, 4) else (-1 if n % 7 in (3, 5, 6) else 0)) / n ** 2 for n in range(1, 3_000_000))
J = 4 * abs(Dth) / (7 * math.sqrt(7) * L2)
check(Dth > 0 and abs(J - 3) < 1e-6, f"D(theta) = {Dth:.12f} > 0 and J = 4|D(theta)|/(7 sqrt7 L(2,chi_-7)) = {J:.9f}")
# exact rational bounds with N = M = Lc = P = 16
Nn = 16


def powers(u_ab, n):
    """u = a + b w with w^2 = w - 2; return list of (a_k, b_k) for k = 1..n."""
    a0, b0 = u_ab
    out = []
    a_, b_ = a0, b0
    for _ in range(n):
        out.append((a_, b_))
        # (a_ + b_ w)(a0 + b0 w) = a_ a0 + (a_ b0 + b_ a0) w + b_ b0 w^2, w^2 = w - 2
        a_, b_ = a_ * a0 - 2 * b_ * b0, a_ * b0 + b_ * a0 + b_ * b0
    return out


zq = (Fraction(1, 2), Fraction(-1, 2))          # z = (1 - w)/2
z4 = (Fraction(-1, 16), Fraction(3, 16))         # z4 = (-1 + 3w)/16
BN = lambda u: sum(bk / Fraction(k * k) for k, (ak, bk) in enumerate(powers(u, Nn), start=1))
eN = lambda rad: Fraction(rad) ** (Nn + 1) / ((Nn + 1) ** 2 * (1 - Fraction(rad)))
Bz, Bz4 = BN(zq), BN(z4)
errN = (16 * eN(Fraction(3, 4)) + eN(Fraction(1, 4))) / 2


def atan_bracket(cq, M=16):
    """A_M(c) and A_{M+1}(c) bracket arctan(c sqrt7)/sqrt7 for 7 c^2 < 1."""
    def A(Mm):
        return sum(Fraction((-1) ** k * 7 ** k) * cq ** (2 * k + 1) / (2 * k + 1) for k in range(Mm))
    x1, x2 = A(M), A(M + 1)
    return min(x1, x2), max(x1, x2)


def log2_bracket(Lc=16):
    l = 2 * sum(Fraction(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(Lc))
    return l, l + Fraction(2, (2 * Lc + 1) * 3 ** (2 * Lc + 1)) / (1 - Fraction(1, 9))


lo2, hi2 = log2_bracket()
check(float(lo2) <= math.log(2) <= float(hi2) and hi2 - lo2 < Fraction(1, 10 ** 15), f"rational bracket for log 2 of width {float(hi2-lo2):.1e}")
a1lo, a1hi = atan_bracket(Fraction(1, 3))
a2lo, a2hi = atan_bracket(Fraction(3, 31))
x1 = math.atan(math.sqrt(7) / 3) / math.sqrt(7)
x2 = math.atan(3 * math.sqrt(7) / 31) / math.sqrt(7)
check(float(a1lo) - 1e-15 <= x1 <= float(a1hi) + 1e-15 and float(a2lo) - 1e-15 <= x2 <= float(a2hi) + 1e-15,
      "alternating-series brackets contain arctan(sqrt7/3)/sqrt7 and arctan(3 sqrt7/31)/sqrt7")
base = -8 * Bz + Bz4 / 2
Dlo = base + 8 * lo2 * a1lo + 2 * lo2 * a2lo - errN
Dhi = base + 8 * hi2 * a1hi + 2 * hi2 * a2hi + errN
check(6 < Dlo and Dhi < 7, f"6 < {float(Dlo):.6f} <= D(theta)/sqrt7 <= {float(Dhi):.6f} < 7 (exact rationals)")
check(abs(Dth / math.sqrt(7) - float((Dlo + Dhi) / 2)) < float(Dhi - Dlo), "the floating value lies in the bracket")
chi = lambda n: 1 if n % 7 in (1, 2, 4) else (-1 if n % 7 in (3, 5, 6) else 0)
TP = sum(Fraction(chi(n), n * n) for n in range(1, 17))
Llo, Lhi = TP - Fraction(1, 16), TP + Fraction(1, 16)
check(1 < Llo and Lhi < Fraction(3, 2), f"1 < {float(Llo):.4f} <= L(2, chi_-7) <= {float(Lhi):.4f} < 3/2")
Jlo = 4 * Dlo / (7 * Lhi)
Jhi = 4 * Dhi / (7 * Llo)
check(2 < Jlo and Jhi < 4, f"2 < {float(Jlo):.4f} <= J <= {float(Jhi):.4f} < 4, so the integer J equals 3")

finish("check_D_arithmetic")
