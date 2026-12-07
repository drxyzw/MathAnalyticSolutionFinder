// hankel_alg.cpp : factorial-window Hankel determinants (Davidson-Raja zeta(3), Fauzan zeta(5)).
// How far is P_N (primitive integer polynomial proportional to det H_N(X)) from excluding algebraic zeta(k) of degree <= d ?
// Build: g++ -O2 -std=c++17 hankel_alg.cpp -o hankel_alg -lmpfr -lgmp -pthread
// Usage:
//   ./hankel_alg val <k>                                   validation V1 (quadrature) for k = 3 or 5
//   ./hankel_alg <k> <N> <h> <m_1> ... <m_r>               one case, verbose
//   ./hankel_alg frac <k> <N1,N2,..> <delta> <s_1> ... <s_r>   m_i = round(s_i N), h = round(delta N); s, delta may be a/b
// env HANKEL_THREADS (default 2) : threads for the exact determinant evaluations.
//
// Functional: J_X(t^e) = (-1)^e B_{2e+2} (2e+k)! / ((k-1)! (2e+2)!),
//             J_X(1/(t+j^2)) = j^{k-1}(X - H_j^{(k)}) - 1/(k-1) + 1/(2j).
// R_N = prod_i D_{m_i} / D_N, H_N(X) = [J_X(t^{a+b} R_N)]_{0<=a,b<h}, F_N = det H_N, P_N = primitive integer multiple.
#include <gmpxx.h>
#include <mpfr.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <thread>
#include <vector>
using std::vector;
typedef mpz_class Z;
typedef mpq_class Q;
typedef long long ll;
static const mpfr_rnd_t RN = MPFR_RNDN;

// ---------------------------------------------------------------- tiny MPFR wrapper
static mpfr_prec_t gP = 256;
struct BF {
  mpfr_t v;
  explicit BF(mpfr_prec_t p = 0) { mpfr_init2(v, p ? p : gP); mpfr_set_ui(v, 0, RN); }
  BF(const BF& o) { mpfr_init2(v, mpfr_get_prec(o.v)); mpfr_set(v, o.v, RN); }
  BF(long x, mpfr_prec_t p) { mpfr_init2(v, p ? p : gP); mpfr_set_si(v, x, RN); }
  BF(int x) { mpfr_init2(v, gP); mpfr_set_si(v, x, RN); }
  BF(const Z& z, mpfr_prec_t p = 0) { mpfr_init2(v, p ? p : gP); mpfr_set_z(v, z.get_mpz_t(), RN); }
  BF(const Q& q, mpfr_prec_t p = 0) { mpfr_init2(v, p ? p : gP); mpfr_set_q(v, q.get_mpq_t(), RN); }
  ~BF() { mpfr_clear(v); }
  BF& operator=(const BF& o) { mpfr_set(v, o.v, RN); return *this; }
  mpfr_prec_t prec() const { return mpfr_get_prec(v); }
  double d() const { return mpfr_get_d(v, RN); }
};
static mpfr_prec_t mp(const BF& a, const BF& b) { return std::max(a.prec(), b.prec()); }
#define BIN(op, f) \
  static BF operator op(const BF& a, const BF& b) { BF r(mp(a, b)); f(r.v, a.v, b.v, RN); return r; } \
  static BF operator op(const BF& a, long b) { BF r(a.prec()); BF bb(b, a.prec()); f(r.v, a.v, bb.v, RN); return r; } \
  static BF operator op(long a, const BF& b) { BF r(b.prec()); BF aa(a, b.prec()); f(r.v, aa.v, b.v, RN); return r; }
BIN(+, mpfr_add) BIN(-, mpfr_sub) BIN(*, mpfr_mul) BIN(/, mpfr_div)
static BF operator-(const BF& a) { BF r(a.prec()); mpfr_neg(r.v, a.v, RN); return r; }
static BF bf_abs(const BF& a) { BF r(a.prec()); mpfr_abs(r.v, a.v, RN); return r; }
static BF bf_log(const BF& a) { BF r(a.prec()); mpfr_log(r.v, a.v, RN); return r; }
static BF bf_exp(const BF& a) { BF r(a.prec()); mpfr_exp(r.v, a.v, RN); return r; }
static BF bf_expm1(const BF& a) { BF r(a.prec()); mpfr_expm1(r.v, a.v, RN); return r; }
static BF bf_sinh(const BF& a) { BF r(a.prec()); mpfr_sinh(r.v, a.v, RN); return r; }
static BF bf_cosh(const BF& a) { BF r(a.prec()); mpfr_cosh(r.v, a.v, RN); return r; }
static BF bf_sqrt(const BF& a) { BF r(a.prec()); mpfr_sqrt(r.v, a.v, RN); return r; }
static BF bf_pi(mpfr_prec_t p) { BF r(p); mpfr_const_pi(r.v, RN); return r; }
static BF bf_zeta(int k, mpfr_prec_t p) { BF r(p); mpfr_zeta_ui(r.v, k, RN); return r; }
static BF bf_logZ(const Z& z, mpfr_prec_t p) { BF t(z, p); return bf_log(t); }
static BF bf_logQ(const Q& q, mpfr_prec_t p) { BF t(q, p); return bf_log(t); }
static double lg10(const BF& a) { // log10 |a| as double, safe for huge exponents
  if (mpfr_zero_p(a.v)) return -INFINITY;
  BF t = bf_abs(a); long e; double m = mpfr_get_d_2exp(&e, t.v, RN);
  return (std::log10(m) + e * 0.30102999566398120);
}
static double lg10Z(const Z& z) { if (z == 0) return -INFINITY; long e; double m = mpz_get_d_2exp(&e, z.get_mpz_t()); return std::log10(std::fabs(m)) + e * 0.30102999566398120; }
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// ---------------------------------------------------------------- exact functional and Hankel data
static vector<Q> bernoulli(int n) { // B_0..B_n, B_1 = -1/2
  vector<Q> B(n + 1);
  B[0] = 1;
  for (int m = 1; m <= n; m++) {
    if (m >= 3 && (m & 1)) { B[m] = 0; continue; }
    Q s = 0; Z c = 1; // C(m+1, i)
    for (int i = 0; i < m; i++) { s += Q(c) * B[i]; c = c * (m + 1 - i) / (i + 1); }
    B[m] = -s / (m + 1);
  }
  return B;
}
static Q mkQ(const Z& n, const Z& d) { Q q(n, d); q.canonicalize(); return q; }
static Z factZ(int n) { Z f = 1; for (int i = 2; i <= n; i++) f *= i; return f; }

struct Cfg { int k, N, h; vector<int> m; int mmax() const { return *std::max_element(m.begin(), m.end()); } };

struct Hank {
  Cfg c;
  int S;                  // 2h-1 values of s
  vector<Q> al, be;       // entry(a,b) = al[a+b] + X be[a+b]
  vector<Q> cj;           // residues, index j (0..N), zero for j<=mmax
  vector<Q> Jt;           // J(t^e)
};

static Hank buildHank(const Cfg& c) {
  Hank H; H.c = c; int k = c.k, N = c.N, h = c.h; int S = 2 * h - 1; H.S = S;
  int mmax = c.mmax(); long sumM = 0; for (int x : c.m) sumM += x;
  int degRp = (sumM >= N) ? (int)(sumM - N) : -1;
  // residues c_j = P(-j^2)/Q'(-j^2)
  H.cj.assign(N + 1, Q(0));
  for (int j = mmax + 1; j <= N; j++) {
    Z P = 1, Qd = 1; long j2 = (long)j * j;
    for (int mi : c.m) for (int l = 1; l <= mi; l++) P *= (long)(l * (ll)l - j2);
    for (int i = 1; i <= N; i++) if (i != j) Qd *= (long)(i * (ll)i - j2);
    H.cj[j] = Q(P, Qd); H.cj[j].canonicalize();
  }
  // polynomial part of R (monic division)
  vector<Z> rp;
  if (degRp >= 0) {
    auto prodPoly = [&](int mm, vector<Z>& p) { // p(t) *= D_mm(t); coefficients low->high
      for (int j = 1; j <= mm; j++) {
        Z j2 = (long)(j * (ll)j); p.push_back(0);
        for (int i = (int)p.size() - 1; i >= 0; i--) { Z lower = (i > 0) ? p[i - 1] : Z(0); p[i] = p[i] * j2 + lower; }
      }
    };
    vector<Z> Pn{1}; for (int mi : c.m) prodPoly(mi, Pn);
    vector<Z> Qn{1}; prodPoly(N, Qn);
    int dq = N; rp.assign(degRp + 1, 0);
    for (int i = (int)Pn.size() - 1; i >= dq; i--) { Z co = Pn[i]; rp[i - dq] = co; for (int t = 0; t <= dq; t++) Pn[i - dq + t] -= co * Qn[t]; }
  }
  // J(t^e)
  int emax = std::max(S - 1 + std::max(degRp, 0), S) + 1;
  vector<Q> B = bernoulli(2 * emax + 2);
  H.Jt.assign(emax + 1, Q(0));
  for (int e = 0; e <= emax; e++) {
    Z num = factZ(2 * e + k), den = factZ(k - 1) * factZ(2 * e + 2);
    Q v = B[2 * e + 2] * mkQ(num, den); if (e & 1) v = -v; H.Jt[e] = v;
  }
  // harmonic numbers
  vector<Q> Hk(N + 1); Hk[0] = 0;
  for (int j = 1; j <= N; j++) { Z p = 1; for (int i = 0; i < k; i++) p *= j; Hk[j] = Hk[j - 1] + Q(1, p); }
  vector<Q> T(S, Q(0)), U(S, Q(0)), G(S, Q(0));
  for (int j = mmax + 1; j <= N; j++) {
    Z jk1 = 1; for (int i = 0; i < k - 1; i++) jk1 *= j;
    Q g = -Q(jk1) * Hk[j] - Q(1, k - 1) + Q(1, 2 * j);
    Q cp = H.cj[j]; Z mj2 = -(long)((ll)j * j);
    for (int s = 0; s < S; s++) {
      T[s] += cp; U[s] += cp * jk1; G[s] += cp * g;
      cp *= mj2;
    }
  }
  H.al.assign(S, Q(0)); H.be = U;
  for (int s = 0; s < S; s++) {
    Q a = G[s];
    for (int e = 0; e <= degRp; e++) a += Q(rp[e]) * H.Jt[e + s];
    for (int u = 0; u < s; u++) a += T[s - 1 - u] * H.Jt[u];
    H.al[s] = a;
  }
  return H;
}

// ---------------------------------------------------------------- exact determinant (Bareiss)
static Z bareissDet(vector<vector<Z>>& M) {
  int n = (int)M.size(); Z prev = 1; int sign = 1; Z t1, t2;
  for (int k = 0; k < n - 1; k++) {
    if (M[k][k] == 0) {
      int p = -1; for (int i = k + 1; i < n; i++) if (M[i][k] != 0) { p = i; break; }
      if (p < 0) return 0;
      std::swap(M[k], M[p]); sign = -sign;
    }
    for (int i = k + 1; i < n; i++) {
      for (int j = k + 1; j < n; j++) {
        mpz_mul(t1.get_mpz_t(), M[i][j].get_mpz_t(), M[k][k].get_mpz_t());
        mpz_mul(t2.get_mpz_t(), M[i][k].get_mpz_t(), M[k][j].get_mpz_t());
        mpz_sub(t1.get_mpz_t(), t1.get_mpz_t(), t2.get_mpz_t());
        mpz_divexact(M[i][j].get_mpz_t(), t1.get_mpz_t(), prev.get_mpz_t());
      }
    }
    prev = M[k][k];
  }
  return sign * M[n - 1][n - 1];
}

// ---------------------------------------------------------------- polynomial result
struct PolyRes {
  vector<Z> P;          // primitive integer coefficients (low->high), P(zeta) > 0
  Z content_num, content_den; // F = (P * g/D) / L^h  where F(X) = det H_N(X)  (g = gcd, D = common denominator)
  Z L; int h;
  Q lcRaw;              // exact [X^rho'] det H_N (unnormalised)
  bool exact1, exact2;  // interpolation exactness at the 2 extra points
  int degBound;
  double tDet;
};

static PolyRes computePoly(const Hank& H, int threads) {
  PolyRes R; int h = H.c.h; R.h = h;
  int rho = std::min(H.c.N - H.c.mmax(), h); R.degBound = rho;
  int S = H.S;
  Z L = 1; for (int s = 0; s < S; s++) { mpz_lcm(L.get_mpz_t(), L.get_mpz_t(), H.al[s].get_den_mpz_t()); mpz_lcm(L.get_mpz_t(), L.get_mpz_t(), H.be[s].get_den_mpz_t()); }
  R.L = L;
  vector<Z> Ai(S), Bi(S);
  for (int s = 0; s < S; s++) { Ai[s] = Z(H.al[s] * Q(L)); Bi[s] = Z(H.be[s] * Q(L)); }
  int npts = rho + 3; vector<Z> f(npts);
  std::atomic<int> nxt(0); double t0 = now();
  auto work = [&]() {
    for (;;) {
      int x = nxt++; if (x >= npts) break;
      vector<vector<Z>> M(h, vector<Z>(h));
      for (int a = 0; a < h; a++) for (int b = 0; b < h; b++) M[a][b] = Ai[a + b] + Bi[a + b] * x;
      f[x] = bareissDet(M);
    }
  };
  vector<std::thread> th; for (int i = 0; i < threads; i++) th.emplace_back(work);
  for (auto& t : th) t.join();
  R.tDet = now() - t0;
  // Newton forward differences
  vector<Z> d = f; vector<Z> D0(npts);
  for (int i = 0; i < npts; i++) { D0[i] = d[0]; for (size_t j = 0; j + 1 < d.size(); j++) d[j] = d[j + 1] - d[j]; d.pop_back(); }
  R.exact1 = (D0[rho + 1] == 0); R.exact2 = (D0[rho + 2] == 0);
  vector<Q> poly(rho + 1, Q(0)); vector<Z> ff{1}; Z fi = 1;
  for (int i = 0; i <= rho; i++) {
    if (i > 0) fi *= i;
    Q co = mkQ(D0[i], fi);
    for (int e = 0; e <= i; e++) poly[e] += co * ff[e];
    // ff *= (X - i)
    vector<Z> nf(ff.size() + 1, Z(0));
    for (size_t e = 0; e < ff.size(); e++) { nf[e + 1] += ff[e]; nf[e] -= ff[e] * i; }
    ff = nf;
  }
  Z Ld = L; Z Lh; mpz_pow_ui(Lh.get_mpz_t(), Ld.get_mpz_t(), h);
  R.lcRaw = poly[rho] / Q(Lh);
  Z Dm = 1; for (auto& q : poly) mpz_lcm(Dm.get_mpz_t(), Dm.get_mpz_t(), q.get_den_mpz_t());
  vector<Z> ints(rho + 1); Z g = 0;
  for (int i = 0; i <= rho; i++) { ints[i] = Z(poly[i] * Q(Dm)); mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), ints[i].get_mpz_t()); }
  for (auto& z : ints) z /= g;
  while (ints.size() > 1 && ints.back() == 0) ints.pop_back();
  R.P = ints; R.content_num = g; R.content_den = Dm;
  return R;
}

// ---------------------------------------------------------------- evaluation of P at zeta(k), adaptive precision
struct EvalRes { BF val; double digits; mpfr_prec_t prec; };
static bool evalAt(const vector<Z>& P, const BF& z, BF& val, BF& absSum) {
  int d = (int)P.size() - 1; mpfr_prec_t p = z.prec();
  BF v(p), s(p); BF cz = bf_abs(z);
  for (int i = d; i >= 0; i--) {
    v = v * z + BF(P[i], p);
    s = s * cz + bf_abs(BF(P[i], p));
  }
  val = v; absSum = s; return true;
}
static EvalRes evalZeta(const vector<Z>& P, int k) {
  size_t bits = 0; for (auto& c : P) bits = std::max(bits, mpz_sizeinbase(c.get_mpz_t(), 2));
  mpfr_prec_t p = bits + 128 + 4 * P.size();
  for (;;) {
    BF z = bf_zeta(k, p), v(p), s(p); evalAt(P, z, v, s);
    bool ok = !mpfr_zero_p(v.v) && (mpfr_get_exp(v.v) > mpfr_get_exp(s.v) - (long)p + 250);
    if (ok) {
      mpfr_prec_t p2 = 2 * p; BF z2 = bf_zeta(k, p2), v2(p2), s2(p2); evalAt(P, z2, v2, s2);
      BF df = bf_abs(v2 - v); double dg = (mpfr_zero_p(df.v)) ? 999 : -(lg10(df) - lg10(v2));
      EvalRes r{v2, dg, p2}; return r;
    }
    p *= 2;
  }
}

// ---------------------------------------------------------------- roots (Aberth) + exact sign certificate
struct RootRes { bool ok = false; vector<BF> roots; /* roots Y = root - zeta(k), sorted */ BF zeta; mpfr_prec_t prec = 0, precA = 0; int iters = 0; double floor10 = 0; int found = 0; double step = 0; };

// Real-root isolation for a polynomial that is claimed to have only real simple roots, via Rolle's theorem:
// the roots of q^(j) interlace those of q^(j+1), so every root of q^(j) is bracketed by two consecutive roots of q^(j+1)
// (or by +-Cauchy bound) and found by safeguarded Newton.  Here q(Y) = P(zeta+Y), which resolves clusters near zeta.
// The critical points (roots of q') then separate the roots of q; an EXACT integer sign test of P at d+1 dyadic points
// (-B, critical points, +B) certifies that all d roots are real and simple.
// p  : precision for the Taylor shift and for the dyadic certificate points
// pA : precision of the numerical root-finding (coefficients rounded to pA bits relative)
static RootRes findRoots(const vector<Z>& P, int k, mpfr_prec_t p, mpfr_prec_t pA) {
  RootRes RR; int d = (int)P.size() - 1; RR.prec = p; RR.precA = pA; RR.zeta = bf_zeta(k, p); if (d == 0) { RR.ok = true; return RR; }
  vector<BF> a0; for (int i = 0; i <= d; i++) a0.push_back(BF(P[i], p));
  for (int i = 0; i < d; i++) for (int j = d - 1; j >= i; j--) a0[j] = a0[j] + RR.zeta * a0[j + 1];
  vector<vector<BF>> D(d + 1); // D[j] = coefficients of q^(j)/(lc) , degree d-j
  { BF lc = a0[d]; for (int i = 0; i <= d; i++) { BF q = a0[i] / lc; BF r(pA); mpfr_set(r.v, q.v, RN); D[0].push_back(r); } }
  for (int j = 1; j <= d; j++) for (int i = 0; i + 1 < (int)D[j - 1].size(); i++) D[j].push_back(D[j - 1][i + 1] * (long)(i + 1));
  // Cauchy bound on |Y|
  BF B(pA); { double lb = -1e18; for (int i = 0; i < d; i++) { if (mpfr_zero_p(D[0][i].v)) continue; long e; double m = mpfr_get_d_2exp(&e, D[0][i].v, RN); lb = std::max(lb, (std::log2(std::fabs(m)) + e) / (d - i)); }
    mpfr_set_ui_2exp(B.v, 1, (long)std::ceil(lb) + 2, RN); }
  auto evalPoly = [&](const vector<BF>& c, const BF& Y, BF& f, BF* df) {
    int n = (int)c.size() - 1; f = c[n]; if (df) { *df = BF(pA); }
    for (int i = n - 1; i >= 0; i--) { if (df) *df = *df * Y + f; f = f * Y + c[i]; }
  };
  vector<BF> prevRoots; // roots of q^(j+1)
  bool fail = false; vector<BF> crit;
  for (int j = d - 1; j >= 0 && !fail; j--) {
    int n = d - j; // degree of q^(j)
    vector<BF> endpoints; endpoints.push_back(-B); for (auto& r : prevRoots) endpoints.push_back(r); endpoints.push_back(B);
    vector<BF> roots;
    for (int t = 0; t + 1 < (int)endpoints.size() && !fail; t++) {
      BF lo = endpoints[t], hi = endpoints[t + 1]; BF flo(pA), fhi(pA);
      evalPoly(D[j], lo, flo, nullptr); evalPoly(D[j], hi, fhi, nullptr);
      int slo = mpfr_sgn(flo.v), shi = mpfr_sgn(fhi.v);
      if (slo == 0) { roots.push_back(lo); continue; }
      if (slo * shi >= 0) { fail = true; break; }
      BF x = lo + hi; mpfr_div_2ui(x.v, x.v, 1, RN);
      double bestdx = 1e300; int lastBest = 0;
      for (int it = 0; it < 4 * (int)pA; it++) {
        BF f(pA), df(pA); evalPoly(D[j], x, f, &df); int sf = mpfr_sgn(f.v);
        if (sf == 0) break;
        if (sf == slo) lo = x; else hi = x;
        BF xn(pA); bool useN = !mpfr_zero_p(df.v); if (useN) { xn = x - f / df; if (!(mpfr_cmp(xn.v, lo.v) > 0 && mpfr_cmp(xn.v, hi.v) < 0)) useN = false; }
        if (!useN) { xn = lo + hi; mpfr_div_2ui(xn.v, xn.v, 1, RN); }
        BF dx = bf_abs(xn - x); BF sc = bf_abs(xn); BF tolr(pA); mpfr_set_ui_2exp(tolr.v, 1, -(long)(pA - 24), RN);
        x = xn;
        if (mpfr_cmp(dx.v, (tolr * sc).v) <= 0 && useN) break;
        { BF w = bf_abs(hi - lo); if (mpfr_cmp(w.v, (tolr * sc).v) <= 0) break; }
        RR.iters++;
      }
      roots.push_back(x);
    }
    if (!fail && (int)roots.size() != n) fail = true;
    if (fail) break;
    if (j == 1) crit = roots;
    prevRoots = roots;
  }
  RR.found = fail ? 0 : d;
  if (fail) return RR;
  // exact certificate points: -B-1, critical points, +B+1  (as Y offsets from zeta)
  vector<BF> reps; reps.push_back(-(B + 1)); for (auto& c : crit) reps.push_back(c); reps.push_back(B + 1);
  if ((int)reps.size() != d + 1) { if (d == 1) { /* no crit points */ } else return RR; }
  long e = (long)p - 8; int prevSign = 0; bool good = true;
  for (size_t i = 0; i < reps.size() && good; i++) {
    BF x = RR.zeta + reps[i];
    Z a2; mpfr_t t; mpfr_init2(t, x.prec()); mpfr_mul_2si(t, x.v, e, RN); mpfr_get_z(a2.get_mpz_t(), t, RN); mpfr_clear(t);
    Z v = P[d];
    for (int q = d - 1; q >= 0; q--) { v = v * a2 + P[q] * (Z(1) << (e * (d - q))); }
    int sg = sgn(v); if (sg == 0) { good = false; break; }
    if (i > 0 && sg == prevSign) good = false;
    prevSign = sg;
  }
  RR.ok = good;
  if (!good) return RR;
  for (auto& r : prevRoots) { BF y(p); mpfr_set(y.v, r.v, RN); RR.roots.push_back(y); }
  std::sort(RR.roots.begin(), RR.roots.end(), [](const BF& x, const BF& y) { return mpfr_cmp(x.v, y.v) < 0; });
  if (getenv("HK_ROOTS")) for (int i = 0; i < d; i++) { char buf[80]; mpfr_snprintf(buf, sizeof buf, "%.30Re", RR.roots[i].v); fprintf(stderr, "   Y[%d] = %s\n", i, buf); }
  return RR;
}

// cheap root information without root finding: Taylor shift at zeta, Cauchy bound B on |Y| (all roots in zeta +- B),
// and Newton-polygon estimate of the smallest |Y| (correct within a factor <= d). Both returned as log10.
static void approxRootInfo(const vector<Z>& P, int k, mpfr_prec_t p, double& log10B, double& log10rminEst) {
  int d = (int)P.size() - 1; BF z = bf_zeta(k, p);
  vector<BF> a0; for (int i = 0; i <= d; i++) a0.push_back(BF(P[i], p));
  for (int i = 0; i < d; i++) for (int j = d - 1; j >= i; j--) a0[j] = a0[j] + z * a0[j + 1];
  vector<double> lg(d + 1, -INFINITY);
  for (int i = 0; i <= d; i++) if (!mpfr_zero_p(a0[i].v)) { long e; double m = mpfr_get_d_2exp(&e, a0[i].v, RN); lg[i] = std::log2(std::fabs(m)) + e; }
  double lb = -1e18; for (int i = 0; i < d; i++) if (lg[i] != -INFINITY) lb = std::max(lb, (lg[i] - lg[d]) / (d - i));
  log10B = (lb + 1.0) * 0.30102999566;
  vector<int> hull;
  for (int i = 0; i <= d; i++) { if (lg[i] == -INFINITY) continue;
    while (hull.size() >= 2) { int i1 = hull[hull.size() - 2], i2 = hull.back(); double cr = (lg[i2] - lg[i1]) * (i - i1) - (lg[i] - lg[i1]) * (i2 - i1); if (cr <= 0) hull.pop_back(); else break; }
    hull.push_back(i); }
  double lr = 1e18; for (size_t h = 0; h + 1 < hull.size(); h++) lr = std::min(lr, (lg[hull[h]] - lg[hull[h + 1]]) / (hull[h + 1] - hull[h]));
  log10rminEst = lr * 0.30102999566;
}

// ---------------------------------------------------------------- Cholesky
// returns false if some pivot <= 0; logdet = sum log pivots
static bool choleskyLogDet(const Hank& H, const BF& zeta, BF& logdet, BF& minPivotLog) {
  int h = H.c.h; mpfr_prec_t p = zeta.prec();
  vector<BF> ent; for (int s = 0; s < H.S; s++) ent.push_back(BF(H.al[s], p) + BF(H.be[s], p) * zeta);
  vector<vector<BF>> M(h, vector<BF>(h, BF(p)));
  for (int a = 0; a < h; a++) for (int b = 0; b < h; b++) M[a][b] = ent[a + b];
  logdet = BF(p); minPivotLog = BF(1000000, p); bool ok = true;
  for (int k = 0; k < h; k++) {
    if (mpfr_sgn(M[k][k].v) <= 0) { ok = false; break; }
    BF l = bf_log(M[k][k]); logdet = logdet + l; if (mpfr_cmp(l.v, minPivotLog.v) < 0) minPivotLog = l;
    for (int i = k + 1; i < h; i++) {
      BF f = M[i][k] / M[k][k];
      for (int j = k + 1; j < h; j++) M[i][j] = M[i][j] - f * M[k][j];
    }
  }
  return ok;
}

// ---------------------------------------------------------------- quadrature (V1)
static BF eulerianSum(int n, const BF& q) { // sum_{l>=1} l^n q^l = q E_n(q)/(1-q)^{n+1}; returned as numerator E_n(q) * q ; denominator separate
  vector<vector<long>> A(n + 1, vector<long>(n + 1, 0)); A[1][0] = 1;
  for (int r = 2; r <= n; r++) for (int m = 0; m < r; m++) A[r][m] = (r - m) * (m > 0 ? A[r - 1][m - 1] : 0) + (m + 1) * A[r - 1][m];
  BF E(q.prec()); BF pw(1, q.prec());
  for (int m = 0; m < n; m++) { E = E + pw * A[n][m]; pw = pw * q; }
  return E * q;
}
// integral over x in (0,inf) of f(x^2) w_k(x)
static BF quadJ(int k, const std::function<BF(const BF&)>& f, mpfr_prec_t p, double step) {
  BF pi = bf_pi(p); BF twopi = pi * 2; BF pref(p);
  { BF num = twopi; BF acc(1, p); for (int i = 0; i < k - 1; i++) acc = acc * twopi; pref = acc * 2 / BF(factZ(k - 1), p); }
  BF sum(p); BF hstep(p); mpfr_set_d(hstep.v, step, RN);
  long nmin = (long)(-6.0 / step), nmax = (long)(4.5 / step);
  BF halfpi = pi / 2;
  for (long n = nmin; n <= nmax; n++) {
    BF u = hstep * n; BF x = bf_exp(halfpi * bf_sinh(u)); BF dxdu = x * halfpi * bf_cosh(u);
    BF em = bf_expm1(-(twopi * x)); BF q = em + 1; BF omq = -em;
    BF num = eulerianSum(k - 1, q); BF den(1, p); for (int i = 0; i < k; i++) den = den * omq;
    BF wx(p); wx = pref; for (int i = 0; i < k; i++) wx = wx * x; wx = wx * num / den;
    sum = sum + f(x * x) * wx * dxdu;
  }
  return sum * hstep;
}

static int runVal(int k) {
  int fails = 0; mpfr_prec_t p = 400; gP = p;
  Cfg dummy{k, 1, 1, {0}};
  BF zeta = bf_zeta(k, p);
  vector<Q> B = bernoulli(40);
  auto Jte = [&](int e) { Z num = factZ(2 * e + k), den = factZ(k - 1) * factZ(2 * e + 2); Q v = B[2 * e + 2] * mkQ(num, den); if (e & 1) v = -v; return v; };
  auto Jpl = [&](int j) { // numeric BF
    BF Hj(p); for (int i = 1; i <= j; i++) { BF t(1, p); BF ii(i, p); BF pw(1, p); for (int r = 0; r < k; r++) pw = pw * ii; Hj = Hj + t / pw; }
    BF jk1(1, p); for (int r = 0; r < k - 1; r++) jk1 = jk1 * j;
    return jk1 * (zeta - Hj) - BF(Q(1, k - 1), p) + BF(Q(1, 2 * j), p);
  };
  printf("V1 (k=%d): J functional vs quadrature of f(x^2) w_k(x) dx (exp-sinh, 400 bits, step 1/16 vs 1/32)\n", k);
  struct T { std::string name; std::function<BF(const BF&)> f; BF ex; };
  vector<T> tests;
  tests.push_back({"1", [&](const BF&) { return BF(1, p); }, BF(Jte(0), p)});
  tests.push_back({"t", [&](const BF& t) { return t; }, BF(Jte(1), p)});
  tests.push_back({"t^2", [&](const BF& t) { return t * t; }, BF(Jte(2), p)});
  for (int j : {1, 2, 3}) tests.push_back({"1/(t+" + std::to_string(j * j) + ")", [&, j](const BF& t) { return BF(1, p) / (t + (long)(j * j)); }, Jpl(j)});
  for (auto& t : tests) {
    BF q1 = quadJ(k, t.f, p, 1.0 / 16), q2 = quadJ(k, t.f, p, 1.0 / 32);
    BF d = bf_abs(q2 - t.ex); double dg = mpfr_zero_p(d.v) ? 999 : -(lg10(d) - lg10(t.ex));
    BF d12 = bf_abs(q1 - q2); double dg12 = mpfr_zero_p(d12.v) ? 999 : -(lg10(d12) - lg10(t.ex));
    bool ok = dg >= 30; if (!ok) fails++;
    char buf[64]; mpfr_snprintf(buf, sizeof buf, "%.25Rg", t.ex.v);
    printf("  f=%-10s J=%s  agree digits (J vs quad) = %.1f  (quad h vs h/2: %.1f)  %s\n", t.name.c_str(), buf, dg, dg12, ok ? "PASS" : "FAIL");
  }
  // V1b: matrix entries of H_N(zeta) against quadrature with R
  Cfg c; c.k = k;
  if (k == 3) { c.N = 8; c.h = 4; c.m = {1, 2, 3, 5}; } else { c.N = 7; c.h = 4; c.m = {2, 2, 2, 2, 2, 2}; }
  Hank H = buildHank(c);
  printf("V1b (k=%d): H_N(zeta)[a][b] (exact assembly) vs quadrature with R_N, N=%d windows", k, c.N); for (int x : c.m) printf(" %d", x); printf("\n");
  for (int s : {0, 1, 4, 6}) {
    auto f = [&](const BF& t) {
      BF num(1, p), den(1, p);
      for (int mi : c.m) for (int l = 1; l <= mi; l++) num = num * (t + (long)(l * l));
      for (int l = 1; l <= c.N; l++) den = den * (t + (long)(l * l));
      BF ts(1, p); for (int r = 0; r < s; r++) ts = ts * t;
      return ts * num / den;
    };
    BF q = quadJ(k, f, p, 1.0 / 128), q1 = quadJ(k, f, p, 1.0 / 64);
    BF ex = BF(H.al[s], p) + BF(H.be[s], p) * zeta;
    BF d = bf_abs(q - ex); double dg = mpfr_zero_p(d.v) ? 999 : -(lg10(d) - lg10(ex));
    BF d12 = bf_abs(q1 - q); double dg12 = mpfr_zero_p(d12.v) ? 999 : -(lg10(d12) - lg10(ex));
    bool ok = dg >= 30; if (!ok) fails++;
    char buf[64]; mpfr_snprintf(buf, sizeof buf, "%.25Rg", ex.v);
    printf("  s=a+b=%d : %s  agree digits = %.1f (quad h vs h/2: %.1f) %s\n", s, buf, dg, dg12, ok ? "PASS" : "FAIL");
  }
  printf("V1 total: %s\n", fails ? "FAIL" : "PASS");
  (void)dummy;
  return fails;
}

// ---------------------------------------------------------------- full analysis of one case
struct Row { int N, deg; double eps, lc, lM, lH, w, wH, wLc, rmin, rmax, dist, l10P, l10M; bool v2, v3, v4, v5ok, v5run, certSkipped; double t; };

static Row analyze(const Cfg& c, bool verbose, int threads) {
  Row rw{}; double t0 = now(); int k = c.k, N = c.N;
  Hank H = buildHank(c); double tb = now() - t0;
  if (verbose) fprintf(stderr, "built %.2fs\n", tb);
  PolyRes R = computePoly(H, threads); double tdet = R.tDet;
  if (verbose) fprintf(stderr, "dets %.2fs deg %zu\n", tdet, R.P.size());
  // positivity of P(zeta)
  if (verbose) fprintf(stderr, "evalZeta...\n");
  EvalRes ev = evalZeta(R.P, k);
  if (mpfr_sgn(ev.val.v) < 0) { for (auto& z : R.P) z = -z; ev.val = -ev.val; }
  int deg = (int)R.P.size() - 1;
  gP = 256; mpfr_prec_t pw = 256;
  double N2 = (double)N * N;
  BF logPz = bf_log(ev.val);
  double eps = -logPz.d() / N2;
  size_t bits = 0; for (auto& z : R.P) bits = std::max(bits, mpz_sizeinbase(z.get_mpz_t(), 2));
  Z maxc = 0; for (auto& z : R.P) if (abs(z) > maxc) maxc = abs(z);
  double lc = bf_logZ(abs(R.P[deg]), pw).d() / N2, lH = bf_logZ(maxc, pw).d() / N2;
  if (verbose) fprintf(stderr, "roots...\n");
  int certMax = 48; if (const char* e = getenv("HANKEL_CERT_MAXN")) certMax = atoi(e);
  rw.certSkipped = (N > certMax);
  RootRes RR; double trt = 0; double sumLogRoots = 0, rmin = 0, rmax = 0; BF distBF(256); bool first = true; double distLog10 = NAN; double log10B = NAN, log10rEst = NAN;
  if (!rw.certSkipped) {
    mpfr_prec_t prA = std::max<mpfr_prec_t>(1024, ev.prec / 6), pr = ev.prec + prA + 256; double tr0 = now();
    for (int attempt = 0; attempt < 8; attempt++) {
      RR = findRoots(R.P, k, pr, prA);
      if (verbose) fprintf(stderr, "  roots: shift prec %ld scan prec %ld : found %d (need %d) cert %d (%.1fs)\n", (long)pr, (long)prA, RR.found, deg, (int)RR.ok, now() - tr0);
      if (RR.ok) break;
      prA = prA * 3 / 2; pr = ev.prec + prA + 256;
    }
    trt = now() - tr0;
    rw.v3 = RR.ok && deg <= R.degBound;
    if (RR.ok && deg > 0) {
      mpfr_prec_t pp = RR.prec; gP = pp; BF acc(pp); distBF = BF(pp);
      for (auto& Y : RR.roots) { BF r = RR.zeta + Y; BF a = bf_abs(r); if (mpfr_cmp_ui(a.v, 1) > 0) acc = acc + bf_log(a); BF dd = bf_abs(Y); if (first || mpfr_cmp(dd.v, distBF.v) < 0) { distBF = dd; first = false; } }
      sumLogRoots = acc.d(); rmin = (RR.zeta + RR.roots.front()).d(); rmax = (RR.zeta + RR.roots.back()).d(); gP = 256; distLog10 = lg10(distBF);
    }
  } else {
    double tr0 = now();
    approxRootInfo(R.P, k, ev.prec + 256, log10B, log10rEst);
    trt = now() - tr0; rw.v3 = deg <= R.degBound;
    BF z = bf_zeta(k, 256); sumLogRoots = bf_log(z).d() * deg; rmin = rmax = z.d(); distLog10 = log10rEst;
  }
  double lM = (bf_logZ(abs(R.P[deg]), pw).d() + sumLogRoots) / N2;
  rw.N = N; rw.deg = deg; rw.eps = eps; rw.lc = lc; rw.lM = lM; rw.lH = lH; rw.w = eps / lM; rw.wH = eps / lH; rw.wLc = eps / lc;
  rw.rmin = rmin; rw.rmax = rmax; rw.dist = distLog10; rw.l10P = lg10(ev.val); rw.l10M = lM * N2 / std::log(10.0);
  rw.v4 = R.exact1 && R.exact2; { Z g = 0; for (auto& z : R.P) mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), z.get_mpz_t()); rw.v4 = rw.v4 && (g == 1); }
  if (verbose) fprintf(stderr, "chol...\n");
  {
    mpfr_prec_t pc = 1024, pcMax = 1 << 18; bool ok = false; double ld1 = 0, ld2 = 0, ldref = 0; double minPiv = 0;
    for (; pc <= pcMax; pc *= 2) {
      BF z1 = bf_zeta(k, pc), z2 = bf_zeta(k, 2 * pc), l1(pc), l2(2 * pc), m1(pc), m2(2 * pc);
      gP = pc; bool o1 = choleskyLogDet(H, z1, l1, m1); gP = 2 * pc; bool o2 = choleskyLogDet(H, z2, l2, m2); gP = 256;
      if (o1 && o2) {
        ld1 = l1.d(); ld2 = l2.d(); minPiv = m2.d();
        if (std::fabs(ld1 - ld2) < 1e-6 * std::max(1.0, std::fabs(ld2))) {
          // reference: log det = log P(zeta) + log g - log D - h log L
          gP = 2 * pc; BF ref = bf_log(ev.val) + bf_logZ(R.content_num, 2 * pc) - bf_logZ(R.content_den, 2 * pc) - bf_logZ(R.L, 2 * pc) * (long)c.h; gP = 256;
          ldref = ref.d(); ok = std::fabs(ld2 - ldref) < 1e-6 * std::max(1.0, std::fabs(ldref)); break;
        }
      }
    }
    rw.v2 = ok;
    if (verbose) printf("  V2: Cholesky(prec %ld/%ld) logdet=%.10g vs %.10g, from P(zeta): %.10g, min log pivot %.6g  %s\n", (long)pc, (long)2 * pc, ld1, ld2, ldref, minPiv, ok ? "PASS" : "FAIL");
  }
  // V5: leading coefficient formula
  rw.v5run = (c.h == R.degBound && R.degBound == N - c.mmax());
  if (rw.v5run) {
    int mm = c.mmax(); Q prod = 1; int hh = c.h;
    for (int j = mm + 1; j <= N; j++) {
      Z Pj = 1, Dm = 1; long j2 = (long)j * j;
      for (int mi : c.m) for (int l = 1; l <= mi; l++) Pj *= (long)(l * (ll)l - j2);
      for (int l = 1; l <= mm; l++) Dm *= (long)(l * (ll)l - j2);
      Z jk = 1; for (int i = 0; i < k - 1; i++) jk *= j;
      prod *= mkQ(jk * Pj, Dm);
    }
    if (((long)hh * (hh - 1) / 2) & 1) prod = -prod;
    rw.v5ok = (prod == R.lcRaw);
    if (verbose) printf("  V5: lc formula (-1)^{h(h-1)/2} prod j^{k-1} P(-j^2)/D_mmax(-j^2) %s exact [X^h]det\n", rw.v5ok ? "==" : "!=");
  }
  rw.t = now() - t0;
  if (verbose) {
    printf("  build %.2fs, dets %.2fs (threads %d, %d points), roots %.2fs (shift prec %ld, root-finder prec %ld, %d Newton/bisect steps)\n", tb, tdet, threads, R.degBound + 3, trt, (long)RR.prec, (long)RR.precA, RR.iters);
    if (rw.certSkipped) printf("  V3: deg=%d <= rho=%d: %s ; root cert SKIPPED (N>%d; set HANKEL_CERT_MAXN). Cauchy bound |root-zeta| <= 1e%.1f, polygon estimate of nearest root distance ~1e%.1f; lM uses all roots ~ zeta (error <= d*B/(zeta N^2))\n", deg, R.degBound, rw.v3 ? "PASS" : "FAIL", certMax, log10B, log10rEst);
    else printf("  V3: deg=%d <= rho=%d, %d real simple roots certified by exact sign alternation: %s\n", deg, R.degBound, deg, rw.v3 ? "PASS" : "FAIL");
    printf("  V4: interpolation exact at 2 extra points: %d %d, P primitive: %s\n", (int)R.exact1, (int)R.exact2, rw.v4 ? "PASS" : "FAIL");
    printf("  P(zeta) evaluated at %ld bits, double-precision agreement %.1f digits; coefficient bits max %zu\n", (long)ev.prec, ev.digits, bits);
  }
  return rw;
}

static void printHeader() {
  printf("%5s %5s %9s %9s %9s %9s %8s %8s %8s %12s %12s %9s %10s %10s %3s %3s %3s %3s %7s\n", "N", "deg", "eps", "lc", "lM", "lH", "w=e/lM", "e/lH", "e/lc", "rootmin", "rootmax", "log10dist", "log10P(z)", "log10M(P)", "V2", "V3", "V4", "V5", "sec");
}
static void printRow(const Row& r) {
  printf("%5d %5d %9.5f %9.5f %9.5f %9.5f %8.4f %8.4f %8.4f %12.5g %12.5g %9.3f %10.2f %10.2f %3s %3s %3s %3s %7.1f\n", r.N, r.deg, r.eps, r.lc, r.lM, r.lH, r.w, r.wH, r.wLc, r.rmin, r.rmax, r.dist, r.l10P, r.l10M,
         r.v2 ? "ok" : "BAD", r.certSkipped ? (r.v3 ? "deg" : "BAD") : (r.v3 ? "ok" : "BAD"), r.v4 ? "ok" : "BAD", r.v5run ? (r.v5ok ? "ok" : "BAD") : "-", r.t);
  fflush(stdout);
}
static double parseFrac(const std::string& s) { size_t p = s.find('/'); if (p == std::string::npos) return atof(s.c_str()); return atof(s.substr(0, p).c_str()) / atof(s.substr(p + 1).c_str()); }

int main(int argc, char** argv) {
  int threads = 2; if (const char* e = getenv("HANKEL_THREADS")) threads = std::max(1, atoi(e));
  if (argc < 3) { fprintf(stderr, "usage: see file header\n"); return 1; }
  std::string a1 = argv[1];
  if (a1 == "val") return runVal(atoi(argv[2])) ? 1 : 0;
  if (a1 == "frac") {
    int k = atoi(argv[2]); vector<int> Ns; { std::string s = argv[3]; size_t p = 0; while (p < s.size()) { size_t q = s.find(',', p); if (q == std::string::npos) q = s.size(); Ns.push_back(atoi(s.substr(p, q - p).c_str())); p = q + 1; } }
    double delta = parseFrac(argv[4]); vector<double> ss; for (int i = 5; i < argc; i++) ss.push_back(parseFrac(argv[i]));
    printf("# k=%d delta=%.8f s=", k, delta); for (double x : ss) printf(" %.8f", x); printf("\n"); printHeader();
    for (int N : Ns) { Cfg c; c.k = k; c.N = N; c.h = (int)std::llround(delta * N); for (double x : ss) c.m.push_back((int)std::llround(x * N)); printRow(analyze(c, false, threads)); }
    return 0;
  }
  if (argc < 6) { fprintf(stderr, "usage: hankel_alg <k> <N> <h> <m_1> ...\n"); return 1; }
  Cfg c; c.k = atoi(argv[1]); c.N = atoi(argv[2]); c.h = atoi(argv[3]); for (int i = 4; i < argc; i++) c.m.push_back(atoi(argv[i]));
  printf("k=%d N=%d h=%d windows", c.k, c.N, c.h); for (int x : c.m) printf(" %d", x); printf("\n");
  printHeader(); printRow(analyze(c, true, threads));
  return 0;
}
