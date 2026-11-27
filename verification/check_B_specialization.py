"""Check B: the finite specialization characters (Section 4, Appendix A).

For each (q, N) the weight row w: F_q -> Z/N must satisfy
  w(0) = w(1) = 0,  w(x) + w(1/x) = 0,  w(x) + w(1-x) = 0  (x != 0, 1),
  w(x) - w(y) + w(y/x) - w((1 - 1/x)/(1 - 1/y)) + w((1-x)/(1-y)) = 0  (x != y in F_q minus {0,1}),
so that it defines a homomorphism on the quotient QP(F_q).  We check these exhaustively,
check that the chosen residue of t is a simple root of x^3 - x^2 - x - 1 modulo q, and compute
h(beta) = 4 w(tbar) - w(tbar^2).  For q = 7 we also check the parity identity
h([x]) mod 2 = eps(x) eps(1-x) on units.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from blib import *

ROWS = {
    (7, 4): [0, 0, 2, 1, 2, 3, 2],
    (17, 3): [0, 0, 0, 2, 2, 2, 1, 1, 2, 0, 1, 2, 2, 1, 1, 1, 0],
    (19, 5): [0, 0, 0, 4, 2, 3, 2, 4, 1, 4, 0, 1, 4, 1, 3, 2, 3, 1, 0],
    (13, 7): [0, 0, 0, 6, 2, 6, 6, 0, 1, 1, 5, 1, 0],
    (43, 11): [0, 0, 0, 10, 2, 5, 10, 4, 10, 5, 10, 9, 6, 1, 2,
               10, 5, 10, 5, 10, 5, 10, 0, 1, 6, 1, 6, 1, 6, 1,
               9, 10, 5, 2, 1, 6, 1, 7, 1, 6, 9, 1, 0],
}
# (q, N) -> (tbar, claimed h(beta) mod N)
TABLE = {(7, 4): (3, 2), (17, 3): (14, 1), (19, 5): (13, 3), (13, 7): (7, 2), (43, 11): (4, 3)}
ELL = {(7, 4): 2, (17, 3): 3, (19, 5): 5, (13, 7): 7, (43, 11): 11}

print("B1. The weight rows define homomorphisms on QP(F_q)")
for (q, N), w in ROWS.items():
    check(len(w) == q, f"(q, N) = ({q}, {N}): row has {q} entries")
    inv = lambda x: pow(x, -1, q)
    ok = w[0] % N == 0 and w[1] % N == 0
    for x in range(2, q):
        ok &= (w[x] + w[inv(x)]) % N == 0
        ok &= (w[x] + w[(1 - x) % q]) % N == 0
    five = True
    for x in range(2, q):
        for y in range(2, q):
            if x == y:
                continue
            a1 = (y * inv(x)) % q
            a2 = ((1 - inv(x)) * inv((1 - inv(y)) % q)) % q
            a3 = ((1 - x) * inv((1 - y) % q)) % q
            five &= (w[x] - w[y] + w[a1] - w[a2] + w[a3]) % N == 0
    check(ok and five, f"(q, N) = ({q}, {N}): inverse, complement and five-term identities hold for all x, y")

print("B2. Values on beta")
for (q, N), (tb, hval) in TABLE.items():
    w = ROWS[(q, N)]
    fval = (tb ** 3 - tb ** 2 - tb - 1) % q
    fder = (3 * tb ** 2 - 2 * tb - 1) % q
    h = (4 * w[tb] - w[(tb * tb) % q]) % N
    check(fval == 0 and fder != 0 and h == hval,
          f"prime l = {ELL[(q, N)]}: tbar = {tb} is a simple root mod {q}, h(beta) = 4w({tb}) - w({tb*tb % q}) = {h} mod {N}")
check(all(h != 0 for (_, h) in TABLE.values()), "all values h(beta) are nonzero, so 2, 3, 5, 7, 11 do not divide m")
check(2 * 3 * 5 * 7 * 11 == 2310, "2 * 3 * 5 * 7 * 11 = 2310")

print("B3. The parity identity at q = 7")
w = ROWS[(7, 4)]
sq = {(x * x) % 7 for x in range(1, 7)}
eps = lambda x: 0 if x % 7 in sq else 1
check(all(w[x] % 2 == (eps(x) * eps((1 - x) % 7)) for x in range(2, 7)),
      "h([x]) mod 2 = eps(x) eps(1-x) for every unit residue x != 1 modulo 7")
check(w[3] % 4 == 1 and w[2] % 4 == 2 and (4 * w[3] - w[2]) % 4 == 2,
      "h(beta) = 4 w(3) - w(2) = 2 (mod 4): beta is not twice an element of the free quotient")

finish("check_B_specialization")
