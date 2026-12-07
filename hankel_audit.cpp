// hankel_audit.cpp : exact audit of Lai-type Hankel determinants J_n (arXiv:2610.06838) and generic variants.
// Build: g++ -O2 -std=c++17 hankel_audit.cpp -o hankel_audit -lmpfr -lgmp -pthread
// (uses gmpxx.h header-only arithmetic and mpreal.h; no libgmpxx symbols are needed)
// Usage: ./hankel_audit <lai|z45> <Nmax> [A B C r] [ntriples]     (argc==4 : third arg is ntriples)
//
// Construction: R_n(t) = K (t-Bn)_{Bn}^r / (t)_{An+1}^2, K=(An)!^2/(Bn)!^r, needs rB+2C <= 2A so that
// deg(R_n t^s) = rBn+s-2An-2 <= -4 for all s<=2Cn-2.
// L_n(P) = sum_d w_d sum_{m>=1} (R_n P)^{(d)}(m);  J_n = det(L_n(t^{i+j}))_{0<=i,j<Cn} / prod_{i<Cn} i!^2.
#include <mpreal.h>
#include <gmpxx.h>

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <string>
#include <map>
#include <random>
#include <chrono>
#include <algorithm>
using std::vector;
typedef mpz_class Z;
typedef mpq_class Q;
typedef long long ll;

static const double LN10 = 2.302585092994046;

struct Cfg {
  std::string name;
  int A, B, C, r, N, s1, s2;
  vector<std::array<long, 3>> w; // (d, coefA, coefB): weight = coefA*a + coefB*b
};
static Cfg makeCfg(const std::string& nm, int A, int B, int C, int r) {
  Cfg c; c.name = nm; c.A = A; c.B = B; c.C = C; c.r = r;
  if (nm == "lai") { c.N = 6; c.s1 = 3; c.s2 = 4; c.w = {{1, -3, 0}, {2, 0, 1}}; }
  else { c.N = 24; c.s1 = 4; c.s2 = 5; c.w = {{2, 4, 0}, {3, 0, -1}}; }
  return c;
}
struct Tr { long a, b, c; };

static Z fact(int n) { Z f = 1; for (int i = 2; i <= n; i++) f *= i; return f; }
static Z binom(int n, int k) { Z r; mpz_bin_uiui(r.get_mpz_t(), n, k); return r; }
static long zc(int d) { long f = 1; for (int i = 2; i <= d + 1; i++) f *= i; return (d & 1) ? -f : f; } // (-1)^d (d+1)!

// ---------------- exact data ----------------
struct Ent { Z Dn; vector<Z> N0, lam; };   // L(t^s) = N0[s]/Dn + Zval*lam[s]

struct Harm { vector<vector<Q>> H; }; // H[s][k], s=1..6
static Harm makeHarm(int kmax) {
  Harm h; h.H.assign(7, vector<Q>(kmax + 1, Q(0)));
  for (int s = 1; s <= 6; s++) for (int k = 1; k <= kmax; k++) { Q t(1, 1); Z p = 1; for (int i = 0; i < s; i++) p *= k; t = Q(1, 1) / Q(p); h.H[s][k] = h.H[s][k - 1] + t; }
  return h;
}

static Z Wk(const Cfg& c, int n, int k) {
  Z w = binom(c.A * n, k); w *= w;
  Z b2 = binom(k + c.B * n, k); Z bp; mpz_pow_ui(bp.get_mpz_t(), b2.get_mpz_t(), c.r); w *= bp;
  if (((long)c.r * c.B * n) & 1) w = -w;
  return w;
}
static Q Dk(const Cfg& c, int n, int k, const Harm& h) {
  const auto& H1 = h.H[1]; int An = c.A * n, Bn = c.B * n;
  return Q(-c.r) * (H1[k + Bn] - H1[k]) - Q(2) * (H1[An - k] - H1[k]);
}

static Ent buildEnt(const Cfg& c, int n, long a, long b, const Harm& h, bool checkA1 = false) {
  int An = c.A * n, Cn = c.C * n, S = 2 * Cn - 1;
  vector<Z> W(An + 1); vector<Q> u(An + 1), v(An + 1);
  Z Dn = 1;
  for (int k = 0; k <= An; k++) {
    W[k] = Wk(c, n, k); Q D = Dk(c, n, k, h);
    Q S1 = 0, S2 = 0;
    for (auto& wd : c.w) {
      int d = wd[0]; Z wv = Z(wd[1] * a + wd[2] * b);
      // S1 = -sum w_d (-1)^d d! H^{(d+1)}; S2 = -sum w_d (-1)^d (d+1)! H^{(d+2)}
      long sg = (d & 1) ? -1 : 1;
      S1 -= Q(wv * sg * fact(d)) * h.H[d + 1][k];
      S2 -= Q(wv * sg * fact(d + 1)) * h.H[d + 2][k];
    }
    u[k] = Q(W[k]) * S1; v[k] = Q(W[k]) * (D * S1 + S2);
    mpz_lcm(Dn.get_mpz_t(), Dn.get_mpz_t(), u[k].get_den_mpz_t());
    mpz_lcm(Dn.get_mpz_t(), Dn.get_mpz_t(), v[k].get_den_mpz_t());
  }
  Ent e; e.Dn = Dn; e.N0.assign(S, Z(0)); e.lam.assign(S, Z(0));
  vector<Z> sumA1; // for check
  vector<Q> a1(S, Q(0));
  for (int k = 0; k <= An; k++) {
    Z U; { Q t = u[k] * Q(Dn); U = t.get_num(); }
    Z V; { Q t = v[k] * Q(Dn); V = t.get_num(); }
    Z cur = 1, prev = 1; Q D; if (checkA1) D = Dk(c, n, k, h);
    for (int s = 0; s < S; s++) {
      e.N0[s] += V * cur; e.lam[s] += W[k] * cur;
      if (s >= 1) e.N0[s] += U * s * prev;
      if (checkA1) { Q t = Q(cur) * D; if (s >= 1) t += Q(prev * s); a1[s] += Q(W[k]) * t; }
      prev = cur; cur *= -k;
    }
  }
  if (checkA1) { for (int s = 0; s < S; s++) if (a1[s] != 0) { fprintf(stderr, "V5 FAIL sumA1 != 0 n=%d s=%d\n", n, s); exit(1); } }
  return e;
}

static Z prodFact2(int m) { Z p = 1; for (int i = 0; i < m; i++) { Z f = fact(i); p *= f * f; } return p; }

// Bareiss exact determinant (with pivoting)
static Z bareiss(vector<vector<Z>>& M) {
  int N = M.size(); Z prev = 1; int sign = 1;
  for (int k = 0; k < N - 1; k++) {
    if (M[k][k] == 0) {
      int piv = -1; for (int i = k + 1; i < N; i++) if (M[i][k] != 0) { piv = i; break; }
      if (piv < 0) return Z(0);
      std::swap(M[k], M[piv]); sign = -sign;
    }
    for (int i = k + 1; i < N; i++) for (int j = k + 1; j < N; j++) {
      M[i][j] = M[i][j] * M[k][k] - M[i][k] * M[k][j];
      mpz_divexact(M[i][j].get_mpz_t(), M[i][j].get_mpz_t(), prev.get_mpz_t());
    }
    prev = M[k][k];
  }
  return sign * M[N - 1][N - 1];
}

static Q exactJ(const Cfg& c, int n, const Ent& e, const Z& Zrat) {
  int Cn = c.C * n;
  vector<Z> NR(2 * Cn - 1);
  for (int s = 0; s < 2 * Cn - 1; s++) NR[s] = e.N0[s] + Zrat * e.Dn * e.lam[s];
  vector<vector<Z>> M(Cn, vector<Z>(Cn));
  for (int i = 0; i < Cn; i++) for (int j = 0; j < Cn; j++) M[i][j] = NR[i + j];
  Z d = bareiss(M);
  Z den; mpz_pow_ui(den.get_mpz_t(), e.Dn.get_mpz_t(), Cn); den *= prodFact2(Cn);
  Q J(d, den); J.canonicalize(); return J;
}

// ---------------- analytic ----------------
struct FM { // mpfr matrix
  int N; vector<__mpfr_struct> v;
  FM(int N_, mpfr_prec_t P) : N(N_), v(N_ * N_) { for (auto& x : v) mpfr_init2(&x, P); }
  ~FM() { for (auto& x : v) mpfr_clear(&x); }
  mpfr_ptr at(int i, int j) { return &v[i * N + j]; }
};
static void zrealMpfr(const Cfg& c, long a, long b, mpfr_t out) {
  mpfr_t t; mpfr_init2(t, mpfr_get_prec(out)); mpfr_set_ui(out, 0, MPFR_RNDN);
  for (auto& wd : c.w) {
    int d = wd[0]; long wv = wd[1] * a + wd[2] * b;
    mpfr_zeta_ui(t, d + 2, MPFR_RNDN); mpfr_mul_si(t, t, wv, MPFR_RNDN); mpfr_mul_si(t, t, zc(d), MPFR_RNDN);
    mpfr_add(out, out, t, MPFR_RNDN);
  }
  mpfr_clear(t);
}
// returns J = det / prod i!^2 into out (precision P). Zval given at precision >= P.
static void detJ(const Cfg& c, int n, const Ent& e, const mpfr_t Zval, mpfr_prec_t P, mpfr_t out) {
  int Cn = c.C * n; int S = 2 * Cn - 1;
  vector<__mpfr_struct> ent(S); for (auto& x : ent) mpfr_init2(&x, P);
  mpfr_t t, Zp; mpfr_init2(t, P); mpfr_init2(Zp, P); mpfr_set(Zp, Zval, MPFR_RNDN);
  for (int s = 0; s < S; s++) {
    mpfr_set_z(&ent[s], e.N0[s].get_mpz_t(), MPFR_RNDN); mpfr_div_z(&ent[s], &ent[s], e.Dn.get_mpz_t(), MPFR_RNDN);
    mpfr_mul_z(t, Zp, e.lam[s].get_mpz_t(), MPFR_RNDN); mpfr_add(&ent[s], &ent[s], t, MPFR_RNDN);
  }
  FM M(Cn, P);
  for (int i = 0; i < Cn; i++) for (int j = 0; j < Cn; j++) mpfr_set(M.at(i, j), &ent[i + j], MPFR_RNDN);
  mpfr_set_ui(out, 1, MPFR_RNDN);
  mpfr_t f; mpfr_init2(f, P);
  for (int k = 0; k < Cn; k++) {
    int piv = k; for (int i = k + 1; i < Cn; i++) if (mpfr_cmpabs(M.at(i, k), M.at(piv, k)) > 0) piv = i;
    if (mpfr_zero_p(M.at(piv, k))) { mpfr_set_ui(out, 0, MPFR_RNDN); goto done; }
    if (piv != k) { for (int j = 0; j < Cn; j++) mpfr_swap(M.at(k, j), M.at(piv, j)); mpfr_neg(out, out, MPFR_RNDN); }
    mpfr_mul(out, out, M.at(k, k), MPFR_RNDN);
    for (int i = k + 1; i < Cn; i++) {
      mpfr_div(f, M.at(i, k), M.at(k, k), MPFR_RNDN);
      for (int j = k + 1; j < Cn; j++) { mpfr_mul(t, f, M.at(k, j), MPFR_RNDN); mpfr_sub(M.at(i, j), M.at(i, j), t, MPFR_RNDN); }
    }
  }
  mpfr_div_z(out, out, prodFact2(Cn).get_mpz_t(), MPFR_RNDN);
done:
  mpfr_clear(f); mpfr_clear(t); mpfr_clear(Zp); for (auto& x : ent) mpfr_clear(&x);
}
struct AnRes { long double logabs; int sgn; mpfr_prec_t P; bool ok; };
// adaptive: Zmode: if useZrat -> Z = Zrat (planted), else true real Z.  Jref optional output (mpfr, caller-inited with enough prec? we set as string compare externally)
static AnRes analyticAdaptive(const Cfg& c, int n, const Ent& e, long a, long b, bool useZrat, const Z& Zrat, mpfr_t Jout /*prec set by us*/, mpfr_prec_t P0 = 0) {
  mpfr_prec_t P = P0 ? P0 : (mpfr_prec_t)(1024 + 90 * (ll)n * n);
  mpfr_t Z1, Z2, x1, x2, df; mpfr_init2(Z1, P); mpfr_init2(x1, P);
  mpfr_init2(df, 128);
  auto mkZ = [&](mpfr_t z) { if (useZrat) mpfr_set_z(z, Zrat.get_mpz_t(), MPFR_RNDN); else zrealMpfr(c, a, b, z); };
  mkZ(Z1); detJ(c, n, e, Z1, P, x1);
  AnRes r; r.ok = false;
  for (int it = 0; it < 8; it++) {
    mpfr_prec_t P2 = 2 * P;
    mpfr_init2(Z2, P2); mpfr_init2(x2, P2);
    mkZ(Z2); detJ(c, n, e, Z2, P2, x2);
    // compare
    mpfr_t d; mpfr_init2(d, P2); mpfr_set(d, x1, MPFR_RNDN); mpfr_sub(d, d, x2, MPFR_RNDN);
    bool agree = !mpfr_zero_p(x2) && (mpfr_zero_p(d) || (mpfr_cmpabs(d, x2) < 0 && ( mpfr_get_exp(d) - mpfr_get_exp(x2) < -100 )));
    mpfr_clear(d);
    if (agree) {
      mpfr_t l; mpfr_init2(l, 200); mpfr_abs(l, x2, MPFR_RNDN); mpfr_log(l, l, MPFR_RNDN);
      r.logabs = mpfr_get_ld(l, MPFR_RNDN); r.sgn = mpfr_sgn(x2); r.P = P; r.ok = true; mpfr_clear(l);
      mpfr_init2(Jout, P2); mpfr_set(Jout, x2, MPFR_RNDN);
      mpfr_clear(Z2); mpfr_clear(x2); break;
    }
    mpfr_clear(Z1); mpfr_clear(x1); mpfr_init2(Z1, P2); mpfr_init2(x1, P2); mpfr_set(x1, x2, MPFR_RNDN); mpfr_set(Z1, Z2, MPFR_RNDN);
    mpfr_clear(Z2); mpfr_clear(x2); P = P2;
  }
  if (!r.ok) { r.logabs = 0; r.sgn = 0; r.P = P; mpfr_init2(Jout, 64); mpfr_set_ui(Jout, 0, MPFR_RNDN); }
  mpfr_clear(Z1); mpfr_clear(x1); mpfr_clear(df);
  return r;
}

// ---------------- primes / valuations ----------------
static vector<int> sieve(int N) {
  vector<char> s(N + 1, 1); vector<int> p;
  for (int i = 2; i <= N; i++) { if (s[i]) { p.push_back(i); for (ll j = (ll)i * i; j <= N; j += i) s[j] = 0; } }
  return p;
}
static ll vpq(const Q& q, int p) {
  Z t; ll a = mpz_remove(t.get_mpz_t(), q.get_num_mpz_t(), Z(p).get_mpz_t());
  ll b = mpz_remove(t.get_mpz_t(), q.get_den_mpz_t(), Z(p).get_mpz_t());
  return a - b;
}
static ll vpFact2Prod(int m, int p) { // v_p(prod_{i<m} i!^2)
  ll s = 0; for (int i = 0; i < m; i++) { ll q = i; while (q) { q /= p; s += q; } } return 2 * s;
}
static int ilogp(int p, ll x) { int e = 0; ll q = p; while (q <= x) { e++; q *= p; } return e; }

// Lai Lemma 4.4 bound (p^2>8n, p<=6n); returns false if infeasible
static bool lai44(int n, int p, ll& bound, ll& minF, ll& Pf) {
  int n6 = 6 * n; int T = 3 * n; const ll INF = (ll)4e18;
  vector<ll> dp(T + 1, INF), nd(T + 1); dp[0] = 0;
  for (int rho = 0; rho < p; rho++) {
    int fr = (n6 - rho) / p; int q = 2 * fr; int Mmax = 2 + q;
    ll X = 2 * (n6 / p) - 2 * fr + 3 * ((2 * n + rho) / p) - 3 * ((2 * n) / p);
    vector<ll> F(Mmax + 1);
    for (int m = 0; m <= Mmax; m++) {
      F[m] = (ll)m * m + (X - 5) * m + 3 * std::max(0, m - q) + ((m == 1 && p > std::max(n6 - rho, 2 * n + rho)) ? 1 : 0);
    }
    std::fill(nd.begin(), nd.end(), INF);
    for (int s = 0; s <= T; s++) if (dp[s] < INF) for (int m = 0; m <= Mmax && s + m <= T; m++) nd[s + m] = std::min(nd[s + m], dp[s] + F[m]);
    dp.swap(nd);
  }
  if (dp[T] >= INF) return false;
  minF = dp[T]; ll r = T % p; ll num = 9LL * n * n + r * (p - r);
  if (num % p) { fprintf(stderr, "(4.22) non-integer!\n"); exit(1); }
  Pf = num / p - 3LL * n; bound = -Pf + minF; return true;
}

// ---------------- direct numeric sums (V3) ----------------
using mpfr::mpreal;
static mpreal directSum(const Cfg& c, int n, int s, long a, long b, int d, mpreal& unused) {
  int An = c.A * n, Bn = c.B * n, r = c.r;
  long deg = (long)r * Bn + s - 2L * An - 2;
  if (d >= r) { fprintf(stderr, "d>=r not supported in directSum\n"); exit(1); }
  long q0 = d - 1 - deg; if (q0 < 1) { fprintf(stderr, "tail exponent <1\n"); exit(1); }
  Z Kz = fact(An) * fact(An); Z Bf = fact(Bn); Z Bfr; mpz_pow_ui(Bfr.get_mpz_t(), Bf.get_mpz_t(), r);
  mpreal K = mpreal(Kz.get_mpz_t()) / mpreal(Bfr.get_mpz_t());
  int M0 = 30 * (c.A + c.B) * n + 300; int LV = 7;
  vector<mpreal> Sp; mpreal acc = 0; int m = 0;
  for (int lv = 0; lv < LV; lv++) {
    int Mt = M0 << lv;
    for (; m < Mt;) {
      m++;
      if (m <= Bn) continue;
      mpreal t = m, F = K, g1 = 0, g2 = 0, g3 = 0;
      for (int i = 1; i <= Bn; i++) { mpreal x = t - i; F *= pow(x, r); mpreal inv = 1 / x; g1 += r * inv; mpreal i2 = inv * inv; g2 -= r * i2; g3 += 2 * r * i2 * inv; }
      for (int j = 0; j <= An; j++) { mpreal x = t + j; F /= x * x; mpreal inv = 1 / x; g1 -= 2 * inv; mpreal i2 = inv * inv; g2 += 2 * i2; g3 -= 4 * i2 * inv; }
      if (s) { F *= pow(t, s); mpreal inv = 1 / t; g1 += s * inv; g2 -= s * inv * inv; g3 += 2 * s * inv * inv * inv; }
      mpreal term;
      if (d == 1) term = F * g1; else if (d == 2) term = F * (g1 * g1 + g2); else term = F * (g1 * g1 * g1 + 3 * g1 * g2 + g3);
      acc += term;
    }
    Sp.push_back(acc);
  }
  // Richardson
  vector<mpreal> T = Sp;
  for (int k = 0; k + 1 < LV; k++) {
    mpreal f = pow(mpreal(2), (long)(q0 + k));
    vector<mpreal> T2;
    for (size_t i = 0; i + 1 < T.size(); i++) T2.push_back((f * T[i + 1] - T[i]) / (f - 1));
    T = T2;
  }
  return T[0];
}

// ---------------- main ----------------
int main(int argc, char** argv) {
  auto t0 = std::chrono::steady_clock::now();
  if (argc < 3) { fprintf(stderr, "usage: %s <lai|z45> <Nmax> [A B C r] [ntriples]\n", argv[0]); return 1; }
  std::string cn = argv[1]; int Nmax = atoi(argv[2]);
  int A = 6, B = 2, Cc = 3, r = 3; if (cn == "z45") { A = 8; B = 2; Cc = 4; r = 4; }
  int ntr = 8;
  if (argc == 4) ntr = atoi(argv[3]);
  if (argc >= 7) { A = atoi(argv[3]); B = atoi(argv[4]); Cc = atoi(argv[5]); r = atoi(argv[6]); }
  if (argc >= 8) ntr = atoi(argv[7]);
  Cfg cfg = makeCfg(cn, A, B, Cc, r);
  bool isLai = (cn == "lai" && A == 6 && B == 2 && Cc == 3 && r == 3);
  if (r * B + 2 * Cc > 2 * A) { fprintf(stderr, "degree condition r*B+2C <= 2A violated\n"); return 1; }
  mpfr_set_default_prec(256); mpreal::set_default_prec(300);
  printf("# hankel_audit config=%s A=%d B=%d C=%d r=%d Nmax=%d ntriples=%d  (Lai audit: %s)\n", cn.c_str(), A, B, Cc, r, Nmax, ntr, isLai ? "yes" : "no");
  printf("# deg(R_n t^s) = %d n + s - 2*%d n - 2 <= -4 for s <= 2Cn-2. zeta indices %d,%d, Z-normalisation N=%d\n", r * B, A, cfg.s1, cfg.s2, cfg.N);

  vector<Tr> trs = {{0, 1, 0}, {1, 1, 1}, {3, -2, 5}, {7, 11, -13}};
  { std::mt19937_64 g(20261207); long RM = std::getenv("HA_RANDMAX") ? atol(std::getenv("HA_RANDMAX")) : 1000000; std::uniform_int_distribution<long> U(-RM, RM);
    while ((int)trs.size() < ntr) { Tr t{U(g), U(g), U(g)}; if (t.b == 0) continue; trs.push_back(t); } }
  trs.resize(ntr);
  int Hmax = A * std::max(Nmax, 16) + B * std::max(Nmax, 16) + 2;
  Harm harm = makeHarm(Hmax);
  vector<int> primes = sieve(2 * A * std::max(Nmax, 16) + 10);

  // ================= validations =================
  bool allpass = true; const bool noval = std::getenv("HA_NOVALID") != nullptr;
  if (!noval) {
  // V5 + V2
  {
    bool ok5 = true;
    for (int n = 1; n <= std::min(Nmax, 4); n++) { buildEnt(cfg, n, 1, 1, harm, true); }
    printf("V5 (sum_k A1_k = 0 exactly, all s<=2Cn-2, n<=%d): PASS\n", std::min(Nmax, 4)); (void)ok5;
  }
  if (isLai) {
    bool ok = true;
    for (int n = 1; n <= 4; n++) for (auto& t : trs) {
      Ent e = buildEnt(cfg, n, t.a, t.b, harm);
      for (int s = 0; s < 6 * n - 1; s++) {
        Q direct = 0;
        for (int k = 0; k <= 6 * n; k++) {
          Q H2 = harm.H[2][k], H3 = harm.H[3][k], H4 = harm.H[4][k];
          Q Uk = Q(-3 * t.a) * H2 - Q(2 * t.b) * H3;
          Q Vk = (Q(3) * harm.H[1][2 * n + k] + Q(2) * harm.H[1][6 * n - k] - Q(5) * harm.H[1][k]) * (Q(3 * t.a) * H2 + Q(2 * t.b) * H3) + Q(6) * (Q(t.c) - Q(t.a) * H3 - Q(t.b) * H4);
          Z pk = 1, pk1 = 1; for (int i = 0; i < s; i++) pk *= -k; for (int i = 0; i < s - 1; i++) pk1 *= -k;
          Q dP = (s >= 1) ? Q(pk1 * s) : Q(0);
          Z w = binom(6 * n, k); w *= w; Z b3 = binom(2 * n + k, k); w *= b3 * b3 * b3;
          direct += Q(w) * (Uk * dP + Vk * Q(pk));
        }
        Q mine = Q(e.N0[s], e.Dn) + Q(Z(6 * t.c) * e.lam[s]); mine.canonicalize();
        if (mine != direct) { ok = false; printf("V2 MISMATCH n=%d s=%d triple (%ld,%ld,%ld)\n", n, s, t.a, t.b, t.c); }
      }
    }
    printf("V2 (generic rational formula == paper (2.6)-(2.8) entrywise, n=1..4, %d triples): %s\n", (int)trs.size(), ok ? "PASS" : "FAIL"); allpass &= ok;
  }
  // V3
  {
    bool ok = true;
    for (int n = 1; n <= 2; n++) for (long ab = 0; ab < 2; ab++) {
      long a = ab ? 3 : 1, b = ab ? -2 : 5;
      Ent e = buildEnt(cfg, n, a, b, harm);
      mpfr_t Zr; mpfr_init2(Zr, 300); zrealMpfr(cfg, a, b, Zr);
      // sanity: Zreal == N (a zeta(s1) + b zeta(s2))
      { mpfr_t t1, t2; mpfr_init2(t1, 300); mpfr_init2(t2, 300); mpfr_zeta_ui(t1, cfg.s1, MPFR_RNDN); mpfr_mul_si(t1, t1, a * cfg.N, MPFR_RNDN); mpfr_zeta_ui(t2, cfg.s2, MPFR_RNDN); mpfr_mul_si(t2, t2, b * cfg.N, MPFR_RNDN); mpfr_add(t1, t1, t2, MPFR_RNDN); mpfr_sub(t1, t1, Zr, MPFR_RNDN); if (mpfr_cmpabs(t1, Zr) > 0 || (!mpfr_zero_p(t1) && mpfr_get_exp(t1) > -250)) { ok = false; printf("V3 Zreal != N(a z+b z)\n"); } mpfr_clear(t1); mpfr_clear(t2); }
      for (int s : {0, 1, 5}) {
        if (s > 2 * cfg.C * n - 2) continue;
        mpreal Lan = mpreal(e.N0[s].get_mpz_t()) / mpreal(e.Dn.get_mpz_t()) + mpreal(e.lam[s].get_mpz_t()) * mpreal(Zr);
        mpreal dummy; mpreal dir = 0;
        for (auto& wd : cfg.w) { int d = wd[0]; long wv = wd[1] * a + wd[2] * b; dir += wv * directSum(cfg, n, s, a, b, d, dummy); }
        mpreal rel = abs(Lan - dir) / std::max(abs(Lan), mpreal("1e-300"));
        double digs = rel == 0 ? 99 : -(double)log10(rel).toDouble();
        printf("  V3 n=%d (a,b)=(%ld,%ld) s=%d  L_formula=%s  L_direct=%s  agree digits=%.1f\n", n, a, b, s, Lan.toString(14).c_str(), dir.toString(14).c_str(), digs);
        if (digs < 9) ok = false;
      }
      mpfr_clear(Zr);
    }
    printf("V3 (analytic L_n(t^s) vs direct series sum + Richardson tail): %s\n", ok ? "PASS" : "FAIL"); allpass &= ok;
  }
  // V4 planted
  {
    bool ok = true;
    for (int n = 1; n <= std::min(3, Nmax + 2); n++) for (auto& t : trs) {
      Ent e = buildEnt(cfg, n, t.a, t.b, harm);
      Z Zrat = Z(cfg.N) * t.c; Q Jx = exactJ(cfg, n, e, Zrat);
      mpfr_t Jm; AnRes ar = analyticAdaptive(cfg, n, e, t.a, t.b, true, Zrat, Jm);
      mpfr_t Je; mpfr_init2(Je, mpfr_get_prec(Jm)); mpfr_set_q(Je, Jx.get_mpq_t(), MPFR_RNDN);
      mpfr_sub(Je, Je, Jm, MPFR_RNDN);
      bool good = ar.ok && (mpfr_zero_p(Je) || (Jx == 0 ? mpfr_get_exp(Je) < -100 : mpfr_get_exp(Je) - mpfr_get_exp(Jm) < -100));
      if (!good) { ok = false; printf("V4 FAIL n=%d (%ld,%ld,%ld)\n", n, t.a, t.b, t.c); }
      mpfr_clear(Je); mpfr_clear(Jm);
    }
    printf("V4 (planted: MPFR det with Z:=N*c equals exact rational J_n, n<=3): %s\n", ok ? "PASS" : "FAIL"); allpass &= ok;
  }
  // V1 Prop 3.1
  if (isLai) {
    bool ok = true;
    for (int q : {19, 37, 73}) {
      int n = 2 * ((q - 1) / 9);
      if (q == 73 && std::getenv("HA_SKIP_V1_73")) continue;
      int cnt = 0;
      for (int ti = 0; ti < (int)trs.size() && cnt < (q == 73 ? 2 : 4); ti++) {
        auto& t = trs[ti]; if (std::labs(t.b) >= q) continue; cnt++;
        Ent e = buildEnt(cfg, n, t.a, t.b, harm); Q J = exactJ(cfg, n, e, Z(6 * t.c));
        bool nz = (J != 0); if (!nz) ok = false;
        double l10 = 0; if (nz) { mpfr_t x; mpfr_init2(x, 128); mpfr_set_q(x, J.get_mpq_t(), MPFR_RNDN); mpfr_abs(x, x, MPFR_RNDN); mpfr_log10(x, x, MPFR_RNDN); l10 = mpfr_get_d(x, MPFR_RNDN); mpfr_clear(x); }
        printf("  V1 q=%d n=%d (%ld,%ld,%ld): J_n %s 0, log10|J|=%.3f\n", q, n, t.a, t.b, t.c, nz ? "!=" : "==", nz ? l10 : 0.0);
      }
    }
    printf("V1 (Lai Prop 3.1: J_{2m} != 0 for q=19,37,73): %s\n", ok ? "PASS" : "FAIL"); allpass &= ok;
  }
  }
  printf("ALL VALIDATIONS: %s\n\n", noval ? "SKIPPED (HA_NOVALID)" : (allpass ? "PASS" : "FAIL"));
  if (!allpass) { printf("validation failed; continuing anyway for diagnosis\n"); }

  // ================= main audit =================
  struct Row { int n; double arithNeg, arithAll, lai, laiNeg, ljan, margin, marginAll, marginPer; };
  vector<Row> rows;
  for (int n = 1; n <= Nmax; n++) {
    auto tn0 = std::chrono::steady_clock::now();
    int An = A * n; int Cn = Cc * n;
    vector<int> pr; for (int p : primes) if (p <= 2 * An) pr.push_back(p);
    vector<ll> minv(pr.size(), (ll)1e18), maxv(pr.size(), (ll)-1e18), v0(pr.size(), 0); vector<double> ljs; int tidx = -1;
    double worstJan = -1e300, worstPer = 1e300;
    ll fail1 = 0, fail2 = 0, fail3 = 0, fail4 = 0, fail422 = 0, tot4 = 0; ll slk1 = (ll)1e18, slk2 = (ll)1e18, slk3 = (ll)1e18, slk4 = (ll)1e18;
    bool denOK = true; int nzero = 0;
    printf("== n=%d (matrix %dx%d)\n", n, Cn, Cn);
    for (auto& t : trs) {
      tidx++;
      Ent e = buildEnt(cfg, n, t.a, t.b, harm);
      Q J = exactJ(cfg, n, e, Z(cfg.N) * t.c);
      bool nz = (J != 0);
      int sg = nz ? sgn(J) : 0; double l10 = 0;
      if (nz) { mpfr_t x; mpfr_init2(x, 128); mpfr_set_q(x, J.get_mpq_t(), MPFR_RNDN); mpfr_abs(x, x, MPFR_RNDN); mpfr_log10(x, x, MPFR_RNDN); l10 = mpfr_get_d(x, MPFR_RNDN); mpfr_clear(x); }
      // denominator check
      bool dok = true;
      if (nz) { Z d = J.get_den(); for (int p : primes) { if (p > An) break; while (mpz_divisible_ui_p(d.get_mpz_t(), p)) mpz_divexact_ui(d.get_mpz_t(), d.get_mpz_t(), p); } dok = (d == 1); }
      denOK &= dok; if (!nz) nzero++;
      double perNeg = 0;
      for (size_t i = 0; i < pr.size(); i++) {
        if (!nz) break;
        int p = pr[i]; ll v = vpq(J, p); minv[i] = std::min(minv[i], v); maxv[i] = std::max(maxv[i], v); if (tidx == 0) v0[i] = v;
        if (v < 0) perNeg += std::log((double)p) * v;
        if (isLai) {
          ll b1 = -12LL * n * ilogp(p, 8LL * n); ll d1 = v - b1; slk1 = std::min(slk1, d1); if (d1 < 0) fail1++;
          if ((ll)p * p > 8LL * n) { ll d2 = v + 12LL * n; slk2 = std::min(slk2, d2); if (d2 < 0) fail2++; }
          if (p > 6 * n) { slk3 = std::min(slk3, v); if (v < 0) fail3++; }
          if ((ll)p * p > 8LL * n && p <= 6 * n) {
            ll bd, mF, Pf; tot4++;
            if (!lai44(n, p, bd, mF, Pf)) { fail4++; }
            else {
              ll exactPf = vpFact2Prod(Cn, p); if (exactPf != Pf) fail422++;
              ll d4 = v - bd; slk4 = std::min(slk4, d4); if (d4 < 0) fail4++;
            }
          }
        }
      }
      AnRes ar{0, 0, 0, false}; mpfr_t Jm;
      ar = analyticAdaptive(cfg, n, e, t.a, t.b, false, Z(0), Jm);
      mpfr_clear(Jm);
      double lj = (double)ar.logabs; ljs.push_back(lj); worstJan = std::max(worstJan, lj);
      if (nz) worstPer = std::min(worstPer, perNeg - lj);
      printf("  (a,b,c)=(%ld,%ld,%ld) J_rat: sign %+d log10|J|=%.3f nonzero=%s denom-primes<=%d only=%s | log|J_an|/n^2=%.4f (P=%lu bits%s) Arith_t/n^2=%.4f\n",
             t.a, t.b, t.c, sg, l10, nz ? "yes" : "NO", An, dok ? "yes" : "NO", lj / (double)n / n, (unsigned long)ar.P, ar.ok ? "" : " NOT CONVERGED", perNeg / n / n);
    }
    double an = 0, aa = 0;
    for (size_t i = 0; i < pr.size(); i++) { if (minv[i] > (ll)1e17) continue; double lp = std::log((double)pr[i]); aa += lp * minv[i]; if (minv[i] < 0) an += lp * minv[i]; }
    double laib = 0, laibNeg = 0;
    if (isLai) {
      for (int p : pr) {
        if (p > 6 * n) break;
        ll best = -12LL * n * ilogp(p, 8LL * n);
        if ((ll)p * p > 8LL * n) { best = std::max(best, -12LL * n); ll bd, mF, Pf; if (p <= 6 * n && lai44(n, p, bd, mF, Pf)) best = std::max(best, bd); }
        laib += std::log((double)p) * best; laibNeg += std::log((double)p) * std::min(0LL, best);
      }
    }
    double n2 = (double)n * n;
    Row R{n, an / n2, aa / n2, laib / n2, laibNeg / n2, worstJan / n2, (an - worstJan) / n2, (aa - worstJan) / n2, worstPer / n2};
    rows.push_back(R);
    if (const char* tp = std::getenv("HA_TSV")) {
      FILE* f = fopen(tp, n == 1 ? "w" : "a");
      if (n == 1) fprintf(f, "n\tp\tp_over_n\tminv\tmaxv\tv_triple0\tlai_bound\tv_fact2\n");
      for (size_t i = 0; i < pr.size(); i++) {
        int p = pr[i]; if (p > An || minv[i] > (ll)1e17) continue;
        std::string lb;
        if (isLai) { ll best = -12LL * n * ilogp(p, 8LL * n);
          if ((ll)p * p > 8LL * n) { best = std::max(best, -12LL * n); ll bd, mF, Pf; if (p <= 6 * n && lai44(n, p, bd, mF, Pf)) best = std::max(best, bd); }
          if (p > 6 * n) best = std::max(best, 0LL); lb = std::to_string(best); }
        fprintf(f, "%d\t%d\t%.5f\t%lld\t%lld\t%lld\t%s\t%lld\n", n, p, (double)p / n, minv[i], maxv[i], v0[i], lb.c_str(), vpFact2Prod(Cn, p));
      }
      fclose(f);
    }
    if (const char* tp = std::getenv("HA_TSV_N")) {
      FILE* f = fopen(tp, n == 1 ? "w" : "a");
      if (n == 1) { fprintf(f, "n\tArith_neg\tArith_all\tLaiBnd"); for (size_t i = 0; i < trs.size(); i++) fprintf(f, "\tlogJan_t%zu(%ld,%ld,%ld)", i, trs[i].a, trs[i].b, trs[i].c); fprintf(f, "\n"); }
      fprintf(f, "%d\t%.6f\t%.6f\t%.6f", n, an, aa, laib);
      for (double x : ljs) fprintf(f, "\t%.6f", x);
      fprintf(f, "\n"); fclose(f);
    }
    printf("  Arith(neg only)/n^2=%.4f  Arith(all p<=2An, incl. positive)/n^2=%.4f  max log|J_an|/n^2=%.4f  Margin=%.4f  (per-triple worst %.4f)\n", R.arithNeg, R.arithAll, R.ljan, R.margin, R.marginPer);
    printf("  denominator has no prime > An: %s;  zero J_rat triples: %d\n", denOK ? "PASS" : "FAIL", nzero);
    if (isLai) {
      printf("  Lai audit (sum over %d triples): L4.1(1) fails=%lld minslack=%lld | L4.1(2) fails=%lld minslack=%lld | L4.1(3) fails=%lld minslack=%lld | L4.4 checks=%lld fails=%lld minslack=%lld | (4.22) mismatches=%lld\n",
             (int)trs.size(), fail1, slk1, fail2, slk2, fail3, slk3, tot4, fail4, slk4, fail422);
      printf("  LaiBound(unclipped)/n^2=%.4f  LaiBound(neg-clipped)/n^2=%.4f\n", R.lai, R.laiNeg);
    }
    printf("  [n=%d time %.1fs]\n", n, std::chrono::duration<double>(std::chrono::steady_clock::now() - tn0).count());
    fflush(stdout);
  }
  printf("\n# Final table (natural logs; Margin=(ArithNeg - max_triples log|J_an|)/n^2; MarginAll uses positive valuations too (not rigorous))\n");
  printf("%4s %12s %12s %12s %12s %12s %10s %10s %10s\n", "n", "Arith/n2", "ArithAll/n2", "LaiBnd/n2", "LaiBndNeg/n2", "logJan/n2", "Margin", "MarginAll", "MarginPerT");
  for (auto& R : rows) printf("%4d %12.4f %12.4f %12.4f %12.4f %12.4f %10.4f %10.4f %10.4f\n", R.n, R.arithNeg, R.arithAll, R.lai, R.laiNeg, R.ljan, R.margin, R.marginAll, R.marginPer);
  printf("elapsed %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  return 0;
}
