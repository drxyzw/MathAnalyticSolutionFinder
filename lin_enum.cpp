// lin_enum: short linear relations with transcendental-monomial coefficients, exponents rational (den <= D).
// Z-values {1, z3, z5, z7, z9} (slot 5 = zeta2, validation only).
//  L1: c1 Z1 + c2 g^e Z2 + c3 Z3 = 0            g in WIDE (1530), e in Q_D, |e|<=E   (30 configs)
//  L2: c1 Z1 + c2 g^a Z2 + c3 g^b Z3 = 0        g in PRIMARY (126), a,b in Q_D       (30 configs)
//  L3: c0 Za + c1 g1^e1 Zb + c2 g2^e2 Zc + c3 = 0, {a,b,c} in {3,5,7,9}, g1!=g2 in PRIMARY (12 configs)
// Detection: 3D/4D lattice reduction (staged LLL in doubles, exact int128 fixed-point residuals, 110-bit),
// accept relation if max|c|<=H and |residual| < H*1e-30 (normalized); candidates re-verified with MPFR (1000 and 2000 bits).
//
// Build: g++ -O2 -std=c++17 lin_enum.cpp -o lin_enum /usr/lib64/libquadmath.so.0 -lmpfr -lgmp -pthread
// Usage: ./lin_enum <threads> L1 <E> <D> <H> [lo hi]          (lo..hi slice of WIDE generator indices)
//        ./lin_enum <threads> L2 <E> <D> <H> [lo hi]          (slice of PRIMARY generators)
//        ./lin_enum <threads> L3 <E> <D> <H> [lo hi]          (slice of PRIMARY g1)
//        ./lin_enum <threads> val                              (validation only)
// Validation always runs first. Default H: n=3 -> 1e7, n=4 -> 1e5 (pass H explicitly).
#include <mpreal.h>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
#include <algorithm>
using mpfr::mpreal;
typedef __float128 f128;
typedef __int128 i128;
typedef unsigned __int128 u128;
typedef long long ll;
extern "C" f128 expq(f128);
extern "C" f128 frexpq(f128, int*);
extern "C" f128 ldexpq(f128, int);

static int STAGE_DIGITS = 8;  // staged-LLL weight step (10^8 per stage); 4 is slower, >=10 misses relations

// ---------------- generators ----------------
struct Gen { std::string name; int kind, a, b; f128 L; };  // kind 0 pi,1 e,2 gamma,3 catalan,4 log p (a=p),5 Gamma(a/b)
static f128 toQ(const mpreal& v) {
    mpreal r = v; double a = r.toDouble(); r -= a; double b = r.toDouble(); r -= b; double c = r.toDouble();
    return (f128)a + (f128)b + (f128)c;
}
static mpreal mpGen(const Gen& g) {
    switch (g.kind) {
        case 0: return mpfr::const_pi();
        case 1: return mpfr::exp(mpreal(1));
        case 2: return mpfr::const_euler();
        case 3: return mpfr::const_catalan();
        case 4: return mpfr::log(mpreal(g.a));
        default: return mpfr::gamma(mpreal(g.a) / g.b);
    }
}
static std::vector<Gen> WIDE;
static std::vector<int> PRIM;
static void buildGens() {
    mpreal::set_default_prec(1000);
    auto add = [&](const std::string& n, int k, int a, int b) {
        Gen g{n, k, a, b, 0}; g.L = toQ(mpfr::log(mpGen(g))); WIDE.push_back(g);
    };
    add("pi", 0, 0, 0); add("e", 1, 0, 0); add("gamma", 2, 0, 0); add("Catalan", 3, 0, 0);
    const int primes[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
    for (int p : primes) add("log" + std::to_string(p), 4, p, 0);
    for (int N = 2; N <= 99; N++) for (int k = 1; 2 * k < N; k++) if (std::gcd(k, N) == 1)
        add("Gamma(" + std::to_string(k) + "/" + std::to_string(N) + ")", 5, k, N);
    for (size_t i = 0; i < WIDE.size(); i++) {
        const Gen& g = WIDE[i];
        if (g.kind < 5 || (g.a == 1 && g.b >= 3)) PRIM.push_back((int)i);
    }
}
static int findGen(const std::string& n) { for (size_t i = 0; i < WIDE.size(); i++) if (WIDE[i].name == n) return (int)i; return -1; }

// ---------------- Z values ----------------
static const char* ZN[6] = {"1", "z3", "z5", "z7", "z9", "z2*"};
struct MpZ { mpreal Z[6]; };
// mode 0 real, 1..3 planted (validation), 4 = real values (slot 5 zeta2 used)
static MpZ buildMpZ(int mode) {
    MpZ m;
    m.Z[0] = 1; m.Z[1] = mpfr::zeta(mpreal(3)); m.Z[2] = mpfr::zeta(mpreal(5)); m.Z[3] = mpfr::zeta(mpreal(7));
    m.Z[4] = mpfr::zeta(mpreal(9)); m.Z[5] = mpfr::zeta(mpreal(2));
    auto G = [&](const char* n) { return mpGen(WIDE[findGen(n)]); };
    if (mode == 1) m.Z[2] = (7 * m.Z[1] - 2) / (3 * mpfr::pow(G("Gamma(5/17)"), mpreal(37) / 100));
    if (mode == 2) m.Z[3] = (5 * m.Z[1] + 2 * mpfr::pow(G("Gamma(1/13)"), mpreal(-41) / 29) * m.Z[2]) / (3 * mpfr::pow(G("Gamma(1/13)"), mpreal(3) / 7));
    if (mode == 3) m.Z[3] = (7 * m.Z[1] - 7 * mpfr::pow(G("log89"), mpreal(5) / 12) * m.Z[2] - 1) * mpfr::pow(G("Gamma(1/7)"), mpreal(7) / 11) / 7;
    return m;
}

// ---------------- exponents and terms ----------------
struct Ex { int p, q; f128 e; };
static std::vector<Ex> makeQ(int D, int E) {
    std::vector<Ex> v;
    for (int q = 1; q <= D; q++) for (int p = -E * q; p <= E * q; p++)
        if (p != 0 && std::gcd(std::abs(p), q) == 1) v.push_back({p, q, (f128)p / (f128)q});
    return v;
}
struct Term { i128 X; int k; };
static inline Term makeTerm(f128 x) {
    int k; f128 m = frexpq(x, &k);
    return {(i128)ldexpq(m, 111), k};
}

// ---------------- lattice reduction ----------------
struct LLLCfg { int ns; double W[40]; double tol; ll H; };
static LLLCfg makeCfg(int N, ll H) {
    LLLCfg c; c.H = H;
    double wf = std::pow(30.0 * (double)H, N);
    c.ns = (int)std::ceil(std::log10(wf) / STAGE_DIGITS);
    double F = std::pow(wf, 1.0 / c.ns), w = 1;
    for (int t = 0; t < c.ns; t++) { w *= F; c.W[t] = w; }
    c.tol = (double)H * 1e-30;
    return c;
}
static const double SC = 0x1p-111;
template <int N>
static inline bool relFind(const Term* const* t, const LLLCfg& cf, ll* out) {
    int emax = t[0]->k;
    for (int i = 1; i < N; i++) emax = std::max(emax, t[i]->k);
    i128 R[N]; ll c[N][N];
    for (int i = 0; i < N; i++) {
        int sh = emax - t[i]->k;
        R[i] = sh >= 120 ? 0 : (t[i]->X >> sh);
        for (int j = 0; j < N; j++) c[i][j] = (i == j);
    }
    double b[N][N + 1], mu[N][N], r[N][N], Bs[N];
    for (int st = 0; st < cf.ns; st++) {
        double w = cf.W[st] * SC;
        for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) b[i][j] = (double)c[i][j]; b[i][N] = w * (double)R[i]; }
        for (int it = 0; it < 300; it++) {
            auto gs = [&]() {
                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < i; j++) {
                        double s = 0; for (int l = 0; l <= N; l++) s += b[i][l] * b[j][l];
                        for (int l = 0; l < j; l++) s -= mu[j][l] * r[i][l];
                        r[i][j] = s; mu[i][j] = s / Bs[j];
                    }
                    double s = 0; for (int l = 0; l <= N; l++) s += b[i][l] * b[i][l];
                    for (int l = 0; l < i; l++) s -= mu[i][l] * r[i][l];
                    Bs[i] = s;
                }
            };
            gs();
            bool changed = false;
            for (int i = 1; i < N; i++) {
                bool ch = false;
                for (int j = i - 1; j >= 0; j--) {
                    double qd = std::nearbyint(mu[i][j]);
                    if (qd == 0) continue;
                    if (std::fabs(qd) > 4e18) return false;
                    ll q = (ll)qd;
                    for (int l = 0; l < N; l++) c[i][l] -= q * c[j][l];
                    R[i] = (i128)((u128)R[i] - (u128)(i128)q * (u128)R[j]);
                    for (int l = 0; l < j; l++) mu[i][l] -= qd * mu[j][l];
                    mu[i][j] -= qd; ch = true;
                }
                if (ch) { changed = true; for (int j = 0; j < N; j++) b[i][j] = (double)c[i][j]; b[i][N] = w * (double)R[i]; }
            }
            if (changed) gs();
            int sw = -1;
            for (int i = 1; i < N; i++) if (Bs[i] < (0.99 - mu[i][i - 1] * mu[i][i - 1]) * Bs[i - 1]) { sw = i; break; }
            if (sw < 0) break;
            for (int l = 0; l < N; l++) std::swap(c[sw][l], c[sw - 1][l]);
            std::swap(R[sw], R[sw - 1]);
            for (int l = 0; l <= N; l++) std::swap(b[sw][l], b[sw - 1][l]);
        }
    }
    int best = -1; ll bm = 0;
    for (int i = 0; i < N; i++) {
        if (std::fabs((double)R[i] * SC) >= cf.tol) continue;
        ll m = 0; for (int j = 0; j < N; j++) m = std::max(m, std::llabs(c[i][j]));
        if (m == 0 || m > cf.H) continue;
        if (best < 0 || m < bm) { best = i; bm = m; }
    }
    if (best < 0) return false;
    for (int j = 0; j < N; j++) out[j] = c[best][j];
    for (int j = 0; j < N; j++) { if (out[j] > 0) break; if (out[j] < 0) { for (int l = 0; l < N; l++) out[l] = -out[l]; break; } }
    return true;
}

// ---------------- candidates ----------------
struct Cand { int fam, n; int z[3]; int g1, g2; int p1, q1, p2, q2; ll c[4]; };
struct RunRes { std::vector<Cand> cands; ll ncand = 0; ll tests = 0; double sec = 0; };

template <class F>
static RunRes runItems(int nitems, int threads, bool progress, const char* label, F body) {
    std::atomic<int> next(0), done(0);
    std::mutex mtx; RunRes R;
    auto t0 = std::chrono::steady_clock::now();
    int lastDecile = 0;
    auto worker = [&]() {
        std::vector<Cand> cs; ll tests = 0, nc = 0;
        for (;;) {
            int it = next.fetch_add(1); if (it >= nitems) break;
            body(it, cs, tests, nc);
            int d = ++done;
            if (progress) {
                std::lock_guard<std::mutex> lk(mtx);
                int dec = (int)((long long)d * 10 / nitems);
                if (dec > lastDecile) { lastDecile = dec;
                    printf("[%s] %d%% (%d/%d items) elapsed %.0f s\n", label, dec * 10, d, nitems,
                           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); fflush(stdout); }
            }
        }
        std::lock_guard<std::mutex> lk(mtx);
        R.tests += tests; R.ncand += nc;
        for (auto& c : cs) if (R.cands.size() < 20000) R.cands.push_back(c);
    };
    std::vector<std::thread> th;
    for (int i = 0; i < threads; i++) th.emplace_back(worker);
    for (auto& t : th) t.join();
    R.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return R;
}

struct ZTab { f128 q[6]; Term t[6]; };
static ZTab buildZTab(const MpZ& m) {
    ZTab z; for (int i = 0; i < 6; i++) { z.q[i] = toQ(m.Z[i]); z.t[i] = makeTerm(z.q[i]); } return z;
}

// L1
static RunRes runL1(const std::vector<int>& gens, const ZTab& Z, const std::vector<int>& zset, const std::vector<Ex>& Q,
                    ll H, int threads, bool prog) {
    struct C1 { int z1, z2, z3; }; std::vector<C1> cfg;
    for (int z2 : zset) for (size_t a = 0; a < zset.size(); a++) for (size_t b = a + 1; b < zset.size(); b++)
        if (zset[a] != z2 && zset[b] != z2) cfg.push_back({zset[a], z2, zset[b]});
    LLLCfg cf = makeCfg(3, H);
    return runItems((int)gens.size(), threads, prog, "L1", [&](int it, std::vector<Cand>& cs, ll& tests, ll& nc) {
        const Gen& g = WIDE[gens[it]];
        std::vector<f128> xe(Q.size());
        for (size_t i = 0; i < Q.size(); i++) xe[i] = expq(Q[i].e * g.L);
        std::vector<std::vector<Term>> TT(6);
        for (int z : zset) { TT[z].resize(Q.size()); for (size_t i = 0; i < Q.size(); i++) TT[z][i] = makeTerm(xe[i] * Z.q[z]); }
        for (auto& c : cfg) for (size_t i = 0; i < Q.size(); i++) {
            const Term* tp[3] = {&Z.t[c.z1], &TT[c.z2][i], &Z.t[c.z3]};
            ll out[3]; tests++;
            if (relFind<3>(tp, cf, out)) {
                nc++; Cand k{}; k.fam = 1; k.n = 3; k.z[0] = c.z1; k.z[1] = c.z2; k.z[2] = c.z3; k.g1 = gens[it]; k.g2 = -1;
                k.p1 = Q[i].p; k.q1 = Q[i].q; for (int j = 0; j < 3; j++) k.c[j] = out[j];
                if (cs.size() < 5000) cs.push_back(k);
            }
        }
    });
}
// L2
static RunRes runL2(const std::vector<int>& gens, const ZTab& Z, const std::vector<int>& zset, const std::vector<Ex>& Q,
                    ll H, int threads, bool prog) {
    struct C2 { int z1, z2, z3; }; std::vector<C2> cfg;
    for (int z1 : zset) for (size_t a = 0; a < zset.size(); a++) for (size_t b = a + 1; b < zset.size(); b++)
        if (zset[a] != z1 && zset[b] != z1) cfg.push_back({z1, zset[a], zset[b]});
    LLLCfg cf = makeCfg(3, H);
    int nc_ = (int)cfg.size();
    return runItems((int)gens.size() * nc_, threads, prog, "L2", [&](int it, std::vector<Cand>& cs, ll& tests, ll& nc) {
        const Gen& g = WIDE[gens[it / nc_]]; const C2& c = cfg[it % nc_];
        std::vector<Term> U(Q.size()), V(Q.size());
        for (size_t i = 0; i < Q.size(); i++) { f128 x = expq(Q[i].e * g.L); U[i] = makeTerm(x * Z.q[c.z2]); V[i] = makeTerm(x * Z.q[c.z3]); }
        for (size_t a = 0; a < Q.size(); a++) for (size_t b = 0; b < Q.size(); b++) {
            const Term* tp[3] = {&Z.t[c.z1], &U[a], &V[b]};
            ll out[3]; tests++;
            if (relFind<3>(tp, cf, out)) {
                nc++; Cand k{}; k.fam = 2; k.n = 3; k.z[0] = c.z1; k.z[1] = c.z2; k.z[2] = c.z3; k.g1 = gens[it / nc_]; k.g2 = k.g1;
                k.p1 = Q[a].p; k.q1 = Q[a].q; k.p2 = Q[b].p; k.q2 = Q[b].q; for (int j = 0; j < 3; j++) k.c[j] = out[j];
                if (cs.size() < 5000) cs.push_back(k);
            }
        }
    });
}
// L3: items = cfg(12) x g1
static RunRes runL3(const std::vector<int>& gens, const ZTab& Z, const std::vector<Ex>& Q, ll H, int threads, bool prog) {
    struct C3 { int a, b, c; }; std::vector<C3> cfg;
    for (int a = 1; a <= 4; a++) for (int b = 1; b <= 4; b++) for (int c = b + 1; c <= 4; c++) if (a != b && a != c) cfg.push_back({a, b, c});
    LLLCfg cf = makeCfg(4, H);
    Term one = makeTerm((f128)1);
    int nc_ = (int)cfg.size();
    return runItems((int)gens.size() * nc_, threads, prog, "L3", [&](int it, std::vector<Cand>& cs, ll& tests, ll& nc) {
        const Gen& g1 = WIDE[gens[it / nc_]]; const C3& c = cfg[it % nc_];
        std::vector<Term> T1(Q.size()), T2(Q.size());
        for (size_t i = 0; i < Q.size(); i++) T1[i] = makeTerm(expq(Q[i].e * g1.L) * Z.q[c.b]);
        for (int g2i : gens) {   // g2 ranges over the same generator list (PRIMARY)
            if (g2i == gens[it / nc_]) continue;
            const Gen& g2 = WIDE[g2i];
            for (size_t i = 0; i < Q.size(); i++) T2[i] = makeTerm(expq(Q[i].e * g2.L) * Z.q[c.c]);
            for (size_t a = 0; a < Q.size(); a++) for (size_t b = 0; b < Q.size(); b++) {
                const Term* tp[4] = {&Z.t[c.a], &T1[a], &T2[b], &one};
                ll out[4]; tests++;
                if (relFind<4>(tp, cf, out)) {
                    nc++; Cand k{}; k.fam = 3; k.n = 4; k.z[0] = c.a; k.z[1] = c.b; k.z[2] = c.c; k.g1 = gens[it / nc_]; k.g2 = g2i;
                    k.p1 = Q[a].p; k.q1 = Q[a].q; k.p2 = Q[b].p; k.q2 = Q[b].q; for (int j = 0; j < 4; j++) k.c[j] = out[j];
                    if (cs.size() < 5000) cs.push_back(k);
                }
            }
        }
    });
}

// ---------------- verification ----------------
static std::string describe(const Cand& k) {
    char b[600]; std::string n1 = k.g1 >= 0 ? WIDE[k.g1].name : "", n2 = k.g2 >= 0 ? WIDE[k.g2].name : "";
    if (k.fam == 1) snprintf(b, sizeof b, "%lld*%s + %lld*%s^(%d/%d)*%s + %lld*%s", k.c[0], ZN[k.z[0]], k.c[1], n1.c_str(), k.p1, k.q1, ZN[k.z[1]], k.c[2], ZN[k.z[2]]);
    else if (k.fam == 2) snprintf(b, sizeof b, "%lld*%s + %lld*%s^(%d/%d)*%s + %lld*%s^(%d/%d)*%s", k.c[0], ZN[k.z[0]], k.c[1], n1.c_str(), k.p1, k.q1, ZN[k.z[1]], k.c[2], n1.c_str(), k.p2, k.q2, ZN[k.z[2]]);
    else snprintf(b, sizeof b, "%lld*%s + %lld*%s^(%d/%d)*%s + %lld*%s^(%d/%d)*%s + %lld", k.c[0], ZN[k.z[0]], k.c[1], n1.c_str(), k.p1, k.q1, ZN[k.z[1]], k.c[2], n2.c_str(), k.p2, k.q2, ZN[k.z[2]], k.c[3]);
    return b;
}
static mpreal mpResidual(const Cand& k, int mode, int prec) {
    mpreal::set_default_prec(prec);
    MpZ m = buildMpZ(mode);
    std::vector<mpreal> t;
    auto pw = [&](int gi, int p, int q) { return mpfr::pow(mpGen(WIDE[gi]), mpreal(p) / q); };
    if (k.fam == 1) { t = {m.Z[k.z[0]], pw(k.g1, k.p1, k.q1) * m.Z[k.z[1]], m.Z[k.z[2]]}; }
    else if (k.fam == 2) { t = {m.Z[k.z[0]], pw(k.g1, k.p1, k.q1) * m.Z[k.z[1]], pw(k.g1, k.p2, k.q2) * m.Z[k.z[2]]}; }
    else { t = {m.Z[k.z[0]], pw(k.g1, k.p1, k.q1) * m.Z[k.z[1]], pw(k.g2, k.p2, k.q2) * m.Z[k.z[2]], mpreal(1)}; }
    mpreal s = 0, mx = 0;
    for (int i = 0; i < k.n; i++) { mpreal v = t[i] * mpreal((long)k.c[i]); s += v; mx = std::max(mx, mpfr::abs(v)); }
    return mpfr::abs(s) / mx;
}
// 0 spurious, 1 real nontrivial, 2 real trivial (all zeta coefficients zero)
static int classify(const Cand& k, int mode, mpreal& r1) {
    mpreal a = mpResidual(k, mode, 1000), b = mpResidual(k, mode, 2000);
    r1 = a;
    bool real = a < mpreal("1e-250") && b < mpreal("1e-550");
    mpreal::set_default_prec(1000);
    if (!real) return 0;
    bool triv = true;
    for (int i = 0; i < 3; i++) { int zi = k.z[i]; if (zi != 0 && k.c[i] != 0) triv = false; }
    return triv ? 2 : 1;
}
struct Summary { ll nReal = 0, nTriv = 0, nSpur = 0, nUnver = 0; };
static Summary verifyAll(const RunRes& R, int mode, bool printAll) {
    Summary s; int lim = 3000, cnt = 0;
    for (auto& k : R.cands) {
        if (cnt++ >= lim) { s.nUnver++; continue; }
        mpreal r; int c = classify(k, mode, r);
        if (c == 1) s.nReal++; else if (c == 2) s.nTriv++; else s.nSpur++;
        if (printAll || c != 0) printf("  %s: %s  resid=%s\n", c == 1 ? "REAL" : c == 2 ? "REAL-trivial" : "spurious", describe(k).c_str(), r.toString("%.2Re").c_str());
    }
    s.nUnver += std::max<ll>(0, R.ncand - (ll)R.cands.size());
    return s;
}

static bool hasCand(const RunRes& R, int fam, int g1, int p1, int q1, int g2, int p2, int q2, std::vector<ll> c) {
    for (auto& k : R.cands) {
        if (k.fam != fam || k.g1 != g1 || k.p1 != p1 || k.q1 != q1) continue;
        if (fam >= 2 && (k.p2 != p2 || k.q2 != q2)) continue;
        if (fam == 3 && k.g2 != g2) continue;
        bool ok = true; for (int i = 0; i < k.n; i++) if (k.c[i] != c[i]) ok = false;
        if (ok) return true;
    }
    return false;
}

static bool validate(int threads) {
    printf("=== VALIDATION ===\n"); bool all = true;
    int thr = threads;
    auto gi = [&](const char* n) { return findGen(n); };
    std::vector<int> zall = {0, 1, 2, 3, 4};
    {   // V1
        MpZ m = buildMpZ(1); ZTab Z = buildZTab(m);
        std::vector<int> gens = {gi("Gamma(5/17)"), 0, 1, 2, 3, gi("log2"), gi("Gamma(1/3)"), gi("Gamma(1/7)")};
        RunRes R = runL1(gens, Z, zall, makeQ(100, 2), 10000000, thr, false);
        // 3 g z5' - 7 z3 + 2  with terms order (Z1<Z3 by zset order): Z1=1(c=2), Z2=z5 (c=3), Z3=z3 (c=-7) -> zset order: z1=0? a<b => (1, z3)
        bool ok = hasCand(R, 1, gens[0], 37, 100, -1, 0, 0, {2, 3, -7}) || hasCand(R, 1, gens[0], 37, 100, -1, 0, 0, {-7, 3, 2}) ;
        printf("V1 L1 planted z5'=(7z3-2)/(3 Gamma(5/17)^(37/100)): tests=%lld cand=%lld %s\n", R.tests, R.ncand, ok ? "PASS" : "FAIL");
        verifyAll(R, 1, true); all &= ok;
    }
    {   // V2
        MpZ m = buildMpZ(2); ZTab Z = buildZTab(m);
        std::vector<Ex> Q; for (auto& e : makeQ(7, 2)) Q.push_back(e);
        Q.push_back({-41, 29, (f128)-41 / 29}); Q.push_back({3, 7, (f128)3 / 7});  // 3/7 duplicates; harmless
        std::vector<int> gens = {gi("Gamma(1/13)"), 0};
        RunRes R = runL2(gens, Z, zall, Q, 10000000, thr, false);
        bool ok = hasCand(R, 2, gens[0], -41, 29, -1, 3, 7, {5, 2, -3});
        printf("V2 L2 planted z7'=(5z3+2 G^(-41/29) z5)/(3 G^(3/7)), G=Gamma(1/13): tests=%lld cand=%lld %s\n", R.tests, R.ncand, ok ? "PASS" : "FAIL");
        verifyAll(R, 2, true); all &= ok;
    }
    {   // V3
        MpZ m = buildMpZ(3); ZTab Z = buildZTab(m);
        std::vector<int> gens = {gi("log89"), gi("Gamma(1/7)"), 0, 2};
        RunRes R = runL3(gens, Z, makeQ(12, 2), 100000, thr, false);
        bool ok = hasCand(R, 3, gens[0], 5, 12, gens[1], -7, 11, {7, -7, -7, -1});
        printf("V3 L3 planted 7z3 = 7 log89^(5/12) z5 + 7 Gamma(1/7)^(-7/11) z7' + 1: tests=%lld cand=%lld %s\n", R.tests, R.ncand, ok ? "PASS" : "FAIL");
        verifyAll(R, 3, true); all &= ok;
    }
    {   // V4 true identity zeta2 = pi^2/6
        MpZ m = buildMpZ(4); ZTab Z = buildZTab(m);
        std::vector<int> gens = {0};
        std::vector<int> zs = {5, 0, 1};
        RunRes R = runL1(gens, Z, zs, makeQ(100, 2), 10000000, thr, false);
        bool ok = hasCand(R, 1, 0, 2, 1, -1, 0, 0, {6, -1, 0}) || hasCand(R, 1, 0, 2, 1, -1, 0, 0, {-1, 6, 0}) || hasCand(R, 1, 0, 2, 1, -1, 0, 0, {6, -1, 0});
        // configs with Z2=1: Z1=z2*,Z3=z3 -> terms (z2*, pi^2*1, z3): 6 z2* - pi^2 + 0
        printf("V4 L1 true identity zeta2 = pi^2/6: tests=%lld cand=%lld %s\n", R.tests, R.ncand, ok ? "PASS" : "FAIL");
        verifyAll(R, 4, true); all &= ok;
    }
    printf("=== VALIDATION %s ===\n\n", all ? "ALL PASS" : "FAILED");
    return all;
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: lin_enum <threads> <L1|L2|L3|val> [E D H [lo hi]]\n"); return 1; }
    int threads = std::min(10, atoi(argv[1])); std::string fam = argv[2];
    auto T0 = std::chrono::steady_clock::now();
    if (getenv("LIN_STAGE")) STAGE_DIGITS = atoi(getenv("LIN_STAGE"));
    buildGens();
    printf("lin_enum threads=%d WIDE=%zu PRIMARY=%zu\n", threads, WIDE.size(), PRIM.size());
    if (!getenv("LIN_NOVAL") && !validate(threads)) return 1;  // LIN_NOVAL=1 skips validation (trial slices only)
    if (fam == "val") return 0;
    if (argc < 6) { fprintf(stderr, "need E D H\n"); return 1; }
    int E = atoi(argv[3]), D = atoi(argv[4]); ll H = (ll)atof(argv[5]);
    int lo = argc > 7 ? atoi(argv[6]) : 0, hi = argc > 7 ? atoi(argv[7]) : 1 << 30;
    MpZ m = buildMpZ(0); ZTab Z = buildZTab(m);
    std::vector<Ex> Q = makeQ(D, E);
    std::vector<int> zset = {0, 1, 2, 3, 4};
    std::vector<int> gens;
    if (fam == "L1") { for (int i = lo; i < std::min<int>(hi, WIDE.size()); i++) gens.push_back(i); }
    else { for (int i = lo; i < std::min<int>(hi, PRIM.size()); i++) gens.push_back(PRIM[i]); }
    printf("family %s E=%d D=%d H=%lld |Q|=%zu gens=%zu [%d,%d)\n", fam.c_str(), E, D, H, Q.size(), gens.size(), lo, hi);
    RunRes R;
    if (fam == "L1") R = runL1(gens, Z, zset, Q, H, threads, true);
    else if (fam == "L2") R = runL2(gens, Z, zset, Q, H, threads, true);
    else if (fam == "L3") R = runL3(gens, Z, Q, H, threads, true);
    else { fprintf(stderr, "bad family\n"); return 1; }
    printf("search done: tests=%lld candidates=%lld  %.1f s  (%.3g tests/s)\n", R.tests, R.ncand, R.sec, R.tests / R.sec);
    Summary s = verifyAll(R, 0, false);
    printf("\n=== SUMMARY %s ===\ntests=%lld candidates=%lld REAL=%lld REAL-trivial=%lld spurious=%lld unverified=%lld\n", fam.c_str(), R.tests, R.ncand, s.nReal, s.nTriv, s.nSpur, s.nUnver);
    printf("elapsed %.1f s (search %.1f s)\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count(), R.sec);
    return 0;
}
