#!/usr/bin/env python3
# prove_s2_boundary.py : rigorous boundary limits for the WZ proofs of S2 and Z2 (prove_s2.cpp).
# Run: python3 prove_s2_boundary.py > results/proof_s2_boundary_check.txt
#
# Every PASS below is an exact (Fraction) computation except the [sanity] lines.
# The written argument that turns these checks into the boundary limits is in
# doc/research/proof_boundary_s2_z2.md.
from fractions import Fraction as Fr
import math, re, sys

fails = 0
def verdict(name, ok, extra=""):
    global fails
    print(("[PASS] " if ok else "[FAIL] ") + name + (" " + extra if extra else ""))
    if not ok: fails += 1

# ---------- bivariate polynomials in (n,k) over Q: dict {(i,j): c} ----------
def pmul(a, b):
    r = {}
    for (i, j), c in a.items():
        for (p, q), d in b.items():
            r[(i+p, j+q)] = r.get((i+p, j+q), 0) + c*d
    return {k: v for k, v in r.items() if v != 0}
def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items(): r[k] = r.get(k, 0) + s*v
    return {k: v for k, v in r.items() if v != 0}
def pscale(a, s): return {k: v*s for k, v in a.items()}
def lin(cn, ck, c0):
    return {k: Fr(v) for k, v in {(1, 0): cn, (0, 1): ck, (0, 0): c0}.items() if v != 0}
def prod(*ps):
    r = {(0, 0): Fr(1)}
    for p in ps: r = pmul(r, p)
    return r
def peval(a, n, k): return sum(c * Fr(n)**i * Fr(k)**j for (i, j), c in a.items())
def all_nonneg(a): return all(v >= 0 for v in a.values())

# ---------- F0 and its exact term ratios (same as prove_s2.cpp rn_, rk_) ----------
# F0(n,k) = (-4)^n (2k+3n+3/2) G(n+1)^2 G(2n+1) G(2k+n+1) G(k+2n+1)^2 / [G(n+1/2)^2 G(k+n+3/2)^2 G(2k+5n+3)]
RN_NUM = prod(lin(3, 2, Fr(9, 2)), lin(1, 0, 1), lin(2, 0, 1), lin(2, 0, 2), lin(1, 2, 1),
              lin(2, 1, 1), lin(2, 1, 2), lin(2, 1, 1), lin(2, 1, 2), lin(1, 0, 1))   # rn = -4*RN_NUM/RN_DEN
RN_DEN = prod(lin(3, 2, Fr(3, 2)), lin(1, 0, Fr(1, 2)), lin(1, 0, Fr(1, 2)), lin(1, 1, Fr(3, 2)), lin(1, 1, Fr(3, 2)),
              lin(5, 2, 3), lin(5, 2, 4), lin(5, 2, 5), lin(5, 2, 6), lin(5, 2, 7))
RK_NUM = prod(lin(3, 2, Fr(7, 2)), lin(1, 2, 1), lin(1, 2, 2), lin(2, 1, 1), lin(2, 1, 1))  # rk = RK_NUM/RK_DEN
RK_DEN = prod(lin(3, 2, Fr(3, 2)), lin(1, 1, Fr(3, 2)), lin(1, 1, Fr(3, 2)), lin(5, 2, 3), lin(5, 2, 4))

def logF0(n, k):   # log|F0(n,k)| from the Gamma formula (floating point, sanity only)
    lg = math.lgamma
    return (n*math.log(4) + math.log(2*k+3*n+1.5) + 2*lg(n+1) + lg(2*n+1) + lg(2*k+n+1) + 2*lg(k+2*n+1)
            - 2*lg(n+0.5) - 2*lg(k+n+1.5) - lg(2*k+5*n+3))

print("== 0. The ratios used below are the ratios of the Gamma-product F0 (floating point sanity)")
mx = 0.0
for n in range(0, 6):
    for k in range(0, 6):
        rn = -4*peval(RN_NUM, n, k)/peval(RN_DEN, n, k)
        rk = peval(RK_NUM, n, k)/peval(RK_DEN, n, k)
        mx = max(mx, abs(math.log(abs(float(rn))) - (logF0(n+1, k) - logF0(n, k))),
                 abs(math.log(float(rk)) - (logF0(n, k+1) - logF0(n, k))))
verdict("[sanity] rn_, rk_ of prove_s2.cpp = ratios of (-4)^n(2k+3n+3/2)G(n+1)^2G(2n+1)G(2k+n+1)G(k+2n+1)^2/[G(n+1/2)^2G(k+n+3/2)^2G(2k+5n+3)], 0<=n,k<6",
        mx < 1e-9, "(max log error %.1e)" % mx)
print("   F0(0,0) = (3/2)/(G(1/2)^2 G(3/2)^2 G(3)) = (3/2)/(pi*(pi/4)*2) = 3/pi^2 > 0; every linear factor of rk, RN_NUM, RN_DEN is > 0 for n,k >= 0,")
print("   so F0(n,k) has sign (-1)^n and F0(0,k) > 0.")

print("\n== 1. Uniform geometric decay in n:  |F0(n+1,k)| <= (1/8)|F0(n,k)|  for all real n,k >= 0")
P1 = padd(RN_DEN, pscale(RN_NUM, 4*8), -1)        # RN_DEN - 8*4*RN_NUM
verdict("RN_DEN(n,k) - 8*4*RN_NUM(n,k) has only nonnegative coefficients (=> |rn| <= 1/8 on [0,inf)^2)",
        all_nonneg(P1) and P1.get((0, 0), 0) > 0, "(%d terms, total degree %d)" % (len(P1), max(i+j for i, j in P1)))
print("   => |F0(N,k)| <= 8^-N F0(0,k)  for all integers N,k >= 0.")

print("\n== 2. Decay in k at n=0:  (k+1)^2 F0(0,k) is nonincreasing, so F0(0,k) <= F0(0,0)/(k+1)^2 = 3/(pi^2 (k+1)^2)")
K1 = {(0, 1): Fr(1), (0, 0): Fr(1)}; K2 = {(0, 1): Fr(1), (0, 0): Fr(2)}
P2 = padd(prod(RK_DEN, K1, K1), prod(RK_NUM, K2, K2), -1)   # (k+1)^2 RK_DEN - (k+2)^2 RK_NUM at n = 0
P2n0 = {k: v for k, v in P2.items() if k[0] == 0}
verdict("(k+1)^2 RK_DEN(0,k) - (k+2)^2 RK_NUM(0,k) has only nonnegative coefficients",
        all_nonneg(P2n0) and len(P2n0) > 0, "(coefficients k^0.. : %s)" % [str(P2n0.get((0, j), 0)) for j in range(6)])
print("   Consequences (with section 1):  sum_k |F0(N,k)| <= 8^-N (3/pi^2) zeta(2) = 8^-N/2,")
print("   sum_k |F0(N,k)| log(k+2) <= 8^-N (3/pi^2) sum_k log(k+2)/(k+1)^2 = 8^-N (3/pi^2) c_log,  c_log < 2  (only finiteness is used; value checked below).")
s = sum(math.log(k+2)/(k+1)**2 for k in range(1, 200000))
tail = (math.log(200002)+1)/200001       # int_{M}^inf log(x+1)/x^2 dx bound
c_log = math.log(2) + s + tail
verdict("[numeric] c_log = sum_{k>=0} log(k+2)/(k+1)^2 < 2", c_log < 2, "(c_log = %.6f)" % c_log)

print("\n== 3. The weights multiplying F0 are controlled")
print("   Lambda(n,k) = log4 + psi(k+2n+1) + psi(k+n+3/2) - 2psi(n+1).  With log x - 1/x < psi(x) < log x - 1/(2x) (x>0):")
print("     upper:  Lambda < log4 + 2log(k+2n+3/2) - 2log(n+1) + 2/(n+1) <= 2 + log4 + 2log(k+2) + 2log(n+1)   [k+2n+3/2 <= (k+2)(n+1)]")
print("     lower:  Lambda > log4 - 1/(k+2n+1) - 1/(k+n+3/2) + 2log((k+n+1)/(n+1)) + 1/(n+1) >= log4 - 5/3 > -1")
print("     so |Lambda| + 2 <= 4 + log4 + 2log(k+2) + 2log(n+1) =: W(n,k).")
ok = True; worst = 0.0
def psi(x):   # asymptotic + recurrence, double precision
    r = 0.0
    while x < 20: r -= 1/x; x += 1
    return r + math.log(x) - 1/(2*x) - 1/(12*x*x) + 1/(120*x**4) - 1/(252*x**6)
for n in range(0, 60):
    for k in list(range(0, 60)) + [10**3, 10**5, 10**7]:
        lam = math.log(4) + psi(k+2*n+1) + psi(k+n+1.5) - 2*psi(n+1)
        Wb = 4 + math.log(4) + 2*math.log(k+2) + 2*math.log(n+1)
        if abs(lam) + 2 > Wb: ok = False
        worst = max(worst, (abs(lam)+2)/Wb)
verdict("[sanity] |Lambda|+2 <= W(n,k) on a grid", ok, "(max ratio %.3f)" % worst)
print("   Y(n,k) = B(n,k) - B(0,0) - X(n),  B = psi'(k+2n+1) - psi'(k+n+3/2) + 4psi'(n+1) - 2psi'(n+1/2),  X(n) = sum_{j<n} 8/(2j+1)^2.")
print("     (Y(0,k), dkY = dkB, dnY = dnB - 8/(2n+1)^2 as in prove_s2.cpp determine Y uniquely, and B - B(0,0) - X satisfies them.)")
print("     psi' is positive and decreasing on (0,inf): |B| <= psi'(1)+psi'(3/2)+4psi'(1)+2psi'(1/2) = 5pi^2/6 + (pi^2/2-4) + pi^2 < 20,")
print("     0 <= X(n) < pi^2 < 10, hence |Y(n,k)| < 50 for all n,k >= 0.")
bnd = 5*math.pi**2/6 + (math.pi**2/2 - 4) + math.pi**2
verdict("[numeric] 5pi^2/6 + pi^2/2 - 4 + pi^2 < 20", bnd < 20, "(= %.4f)" % bnd)
# exact consistency of Y with the difference equations on a grid (rational, no psi needed)
def dnB(n, k):
    a, b, c, d, e = Fr(k+2*n+1), Fr(k+2*n+2), Fr(2*k+2*n+3, 2), Fr(n+1), Fr(2*n+1, 2)
    return -1/(a*a) - 1/(b*b) + 1/(c*c) - 4/(d*d) + 2/(e*e)
def dkB(n, k):
    a, c = Fr(k+2*n+1), Fr(2*k+2*n+3, 2)
    return -1/(a*a) + 1/(c*c)
okY = True
for n in range(0, 8):
    # B(n,k)-B(0,0) via path (0,0)->(n,0)->(n,k) vs (0,0)->(0,k)->(n,k)
    for k in range(0, 8):
        p1 = sum(dnB(i, 0) for i in range(n)) + sum(dkB(n, j) for j in range(k))
        p2 = sum(dkB(0, j) for j in range(k)) + sum(dnB(i, k) for i in range(n))
        if p1 != p2: okY = False
verdict("dnB, dkB of prove_s2.cpp are path-independent (they are differences of one function B), 0<=n,k<8", okY)

print("\n== 4. Certificates are O(K) in k for fixed n (needed for G(n,K) -> 0)")
cert = open("results/proof_s2_certificate.txt").read()
degk = {}
cur = None
for line in cert.splitlines():
    m = re.match(r"(P\w*) numerator", line)
    if m: cur = m.group(1); degk[cur] = -1; continue
    m = re.match(r"\s*n\^(\d+) k\^(\d+) :", line)
    if m and cur: degk[cur] = max(degk[cur], int(m.group(2)))
print("   deg_k of numerators:", degk, "; D(n,k) = (4k+6n+3)(2k+5n+3)(2k+5n+4)(2k+5n+5)(2n+1)^2 has deg_k 4 and D >= 3*3*4*5 > 0 on [0,inf)^2")
verdict("deg_k P0, P1, P_S <= 5 = deg_k D + 1  (so |R(n,K)| <= c_n (K+1) for each fixed n)",
        set(degk) >= {"P0", "P1", "P_S"} and max(degk.values()) <= 5)

print("\n== 5. Assembly (see doc/research/proof_boundary_s2_z2.md)")
print("   For each pair (Phi,Gamma) in {(F0, R0F0), (F0*Lambda, F0(R1+R0*Lambda)), (F0*Y, F0(S+R0*Y))}, with w = 1, |Lambda|+2, |Y|:")
print("   (a) |Phi(N,k)| <= 8^-N * 3/(pi^2 (k+1)^2) * w(N,k), so sum_k Phi(N,k) converges absolutely and")
print("       |sum_k Phi(N,k)| <= 8^-N (3/pi^2) [50 zeta(2) + (4+log4+2log(N+1)) zeta(2) + 2 c_log] -> 0  (N -> inf).")
print("   (b) for fixed n, |Gamma(n,K)| <= c'_n (K+1) * 3/(pi^2 (K+1)^2) * (W(n,K)+50) = O(log K / K) -> 0  (K -> inf).")
print("   Summing the WZ identity over 0<=n<N, 0<=k<K and letting K -> inf, then N -> inf, gives sum_k Phi(0,k) = sum_n Gamma(n,0).")
print("\n== Summary: %d FAIL" % fails)
sys.exit(1 if fails else 0)
