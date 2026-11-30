// Two-term relation enumeration:  Zform = q * M,  q rational or its sqrt / cbrt / 6th root.
//   x = Zform / M ;  test whether x^k (k in {1,2,3,6}) is a rational p/q with p,q <= Q = 1e10
//   (continued fraction in __float128, relative tolerance 1e-28), candidates re-checked with MPFR 300 digits.
// Generators: pi, e, gamma, Catalan, log p (p<100), Gamma(k/N) (2<=N<=99, 1<=k<N/2, gcd=1).
// M = g1^e1 or g1^e1 g2^e2 (g1<g2), e in {+-1/2,+-1,+-3/2,+-2}.
// Zform = zeta3^a zeta5^b zeta7^c zeta9^d, |a|+|b|+|c|+|d| in {1,2}, inverse pairs identified (20 forms).
//
// Build: g++ -O2 -std=c++17 ratio_enum.cpp -o ratio_enum /usr/lib64/libquadmath.so.0 -lmpfr -lgmp -pthread   (if quadmath.h is installed, use #include <quadmath.h> and -lquadmath)
// Usage: ./ratio_enum <threads> [maxGenerators]     (maxGenerators limits generator count for trial runs)
// Production output is meant to be redirected to results/zeta_two_term_enum_float128_Q1e10.txt
#include <mpreal.h>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
#include <algorithm>
using mpfr::mpreal;
typedef __float128 f128;
typedef unsigned __int128 u128;
// quadmath.h is not installed here; declare the two libquadmath functions we need.
extern "C" f128 expq(f128);
extern "C" f128 floorq(f128);

static const uint64_t QMAX = 10000000000ULL;
static const double WINDOW = 23.1;  // ln(1e10)=23.026 (+margin)
static const int E2[8] = {-4, -3, -2, -1, 1, 2, 3, 4};  // twice the exponent
static const int KS[4] = {1, 2, 3, 6};
static const int MPBITS = 1000;

struct Gen { std::string name; mpreal lg; f128 L; };
struct ZForm { std::string name; mpreal lg; f128 L; };

static f128 toQ(const mpreal& v) {
    mpreal r = v;
    double a = r.toDouble(); r -= a;
    double b = r.toDouble(); r -= b;
    double c = r.toDouble();
    return (f128)a + (f128)b + (f128)c;
}

struct Hit { int z, i, e2i, j, e2j, k; uint64_t p, q; };
struct Counters {
    uint64_t tests = 0, skipBig = 0, outWin = 0;
    uint64_t perK[4] = {0, 0, 0, 0};
    uint64_t rawHits[4] = {0, 0, 0, 0};
    void add(const Counters& o) {
        tests += o.tests; skipBig += o.skipBig; outWin += o.outWin;
        for (int t = 0; t < 4; t++) { perK[t] += o.perK[t]; rawHits[t] += o.rawHits[t]; }
    }
};

// Continued fraction test: is y within relative 1e-28 of p/q with p,q<=QMAX ?
static inline bool cfTest(f128 y, uint64_t& P, uint64_t& Qd) {
    u128 hm2 = 0, km2 = 1, hm1 = 1, km1 = 0;
    f128 t = y;
    for (int it = 0; it < 60; it++) {
        f128 a = floorq(t);
        if (a > (f128)QMAX) break;
        u128 A = (u128)(uint64_t)a;
        u128 h = A * hm1 + hm2, k = A * km1 + km2;
        if (h > QMAX || k > QMAX) break;
        hm2 = hm1; km2 = km1; hm1 = h; km1 = k;
        f128 fr = t - a;
        if (fr < (f128)1e-28) break;
        t = 1 / fr;
    }
    if (km1 == 0 || hm1 == 0) return false;
    f128 d = (f128)(uint64_t)hm1 / (f128)(uint64_t)km1 - y;
    if (d < 0) d = -d;
    if (d <= (f128)1e-28 * y) { P = (uint64_t)hm1; Qd = (uint64_t)km1; return true; }
    return false;
}

struct Result { std::vector<Hit> hits; Counters c; };

static std::string fmtE(int e2) {
    char b[32];
    if (e2 % 2 == 0) snprintf(b, sizeof b, "%d", e2 / 2); else snprintf(b, sizeof b, "%d/2", e2);
    return b;
}

static Result runEnum(const std::vector<Gen>& G, const std::vector<ZForm>& Zs, int ngen, int nthreads,
                      bool progress, const char* label) {
    std::vector<f128> L(ngen), Zq(Zs.size());
    for (int i = 0; i < ngen; i++) L[i] = G[i].L;
    for (size_t z = 0; z < Zs.size(); z++) Zq[z] = Zs[z].L;
    std::atomic<int> nextI(0);
    std::mutex mtx;
    Result R;
    auto t0 = std::chrono::steady_clock::now();
    double lastPrint = 0;
    int doneI = 0;
    auto worker = [&]() {
        Counters c;
        std::vector<Hit> hits;
        auto process = [&](f128 lM, int i, int ei, int j, int ej) {
            for (size_t z = 0; z < Zq.size(); z++) {
                f128 lx = Zq[z] - lM;
                double d = (double)lx;
                double ad = fabs(d);
                c.tests++;
                if (ad > 200) { c.skipBig++; continue; }
                if (ad > WINDOW) { c.outWin++; continue; }
                f128 y = expq(lx);
                f128 ys[4];
                ys[0] = y; ys[1] = y * y; ys[2] = ys[1] * y; ys[3] = ys[2] * ys[2];
                for (int t = 0; t < 4; t++) {
                    if (ad * KS[t] > WINDOW) break;
                    c.perK[t]++;
                    uint64_t P, Qd;
                    if (cfTest(ys[t], P, Qd)) {
                        c.rawHits[t]++;
                        if (hits.size() < 200000) hits.push_back({(int)z, i, ei, j, ej, KS[t], P, Qd});
                        break;  // report smallest k only
                    }
                }
            }
        };
        for (;;) {
            int i = nextI.fetch_add(1);
            if (i >= ngen) break;
            for (int ei = 0; ei < 8; ei++) {
                f128 li = (f128)E2[ei] / 2 * L[i];
                process(li, i, E2[ei], -1, 0);
                for (int j = i + 1; j < ngen; j++)
                    for (int ej = 0; ej < 8; ej++)
                        process(li + (f128)E2[ej] / 2 * L[j], i, E2[ei], j, E2[ej]);
            }
            if (progress) {
                std::lock_guard<std::mutex> lk(mtx);
                doneI++;
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el - lastPrint > 60 || doneI == ngen) {
                    lastPrint = el;
                    // work is proportional to (ngen - i); estimate fraction of pair work done
                    printf("[%s] progress: %d/%d outer indices done, elapsed %.0f s\n", label, doneI, ngen, el);
                    fflush(stdout);
                }
            }
        }
        std::lock_guard<std::mutex> lk(mtx);
        R.c.add(c);
        R.hits.insert(R.hits.end(), hits.begin(), hits.end());
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nthreads; t++) th.emplace_back(worker);
    for (auto& t : th) t.join();
    return R;
}

static std::string describeM(const std::vector<Gen>& G, const Hit& h) {
    std::string s = G[h.i].name + "^" + fmtE(h.e2i);
    if (h.j >= 0) s += " * " + G[h.j].name + "^" + fmtE(h.e2j);
    return s;
}

// MPFR re-check; returns residual (relative) of x^k vs p/q
static mpreal mpCheck(const std::vector<Gen>& G, const std::vector<ZForm>& Zs, const Hit& h) {
    mpreal lx = Zs[h.z].lg - mpreal(h.e2i) / 2 * G[h.i].lg;
    if (h.j >= 0) lx -= mpreal(h.e2j) / 2 * G[h.j].lg;
    mpreal y = mpfr::exp(lx * h.k);
    mpreal r = mpfr::abs(y - mpreal((unsigned long)h.p) / mpreal((unsigned long)h.q)) / y;
    return r;
}

int main(int argc, char** argv) {
    int nthreads = argc > 1 ? atoi(argv[1]) : 10;
    int maxGen = argc > 2 ? atoi(argv[2]) : 1 << 30;
    auto T0 = std::chrono::steady_clock::now();
    mpreal::set_default_prec(MPBITS);
    printf("ratio_enum: threads=%d maxGen=%d Q=1e10 tol=1e-28 float128 enumeration\n", nthreads, maxGen);
    printf("production output file (redirect): results/zeta_two_term_enum_float128_Q1e10.txt\n");

    // generators
    std::vector<Gen> G;
    auto addGen = [&](const std::string& n, const mpreal& lg) { G.push_back({n, lg, toQ(lg)}); };
    addGen("pi", mpfr::log(mpfr::const_pi()));
    addGen("e", mpreal(1));
    addGen("gamma", mpfr::log(mpfr::const_euler()));
    addGen("Catalan", mpfr::log(mpfr::const_catalan()));
    const int primes[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
    for (int p : primes) addGen("log" + std::to_string(p), mpfr::log(mpfr::log(mpreal(p))));
    for (int N = 2; N <= 99; N++)
        for (int k = 1; 2 * k < N; k++)
            if (std::gcd(k, N) == 1)
                addGen("Gamma(" + std::to_string(k) + "/" + std::to_string(N) + ")",
                       mpfr::log(mpfr::gamma(mpreal(k) / N)));
    int nAll = (int)G.size();
    printf("generators total: %d\n", nAll);
    auto findGen = [&](const std::string& n) { for (int i = 0; i < nAll; i++) if (G[i].name == n) return i; return -1; };

    // zeta values
    mpreal z3 = mpfr::zeta(mpreal(3)), z5 = mpfr::zeta(mpreal(5)), z7 = mpfr::zeta(mpreal(7)), z9 = mpfr::zeta(mpreal(9));
    const char* zn[4] = {"zeta3", "zeta5", "zeta7", "zeta9"};
    // Zform exponent vectors
    std::vector<std::array<int, 4>> ex;
    for (int i = 0; i < 4; i++) {
        std::array<int, 4> a{}; a[i] = 1; ex.push_back(a);
        a[i] = 2; ex.push_back(a);
    }
    for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) for (int s = 0; s < 2; s++) {
        std::array<int, 4> a{}; a[i] = 1; a[j] = s ? -1 : 1; ex.push_back(a);
    }
    auto zname = [&](const std::array<int, 4>& a) {
        std::string s;
        for (int i = 0; i < 4; i++) if (a[i]) { if (!s.empty()) s += "*"; s += zn[i]; if (a[i] != 1) s += "^" + std::to_string(a[i]); }
        return s;
    };
    auto buildZ = [&](const mpreal zv[4]) {
        mpreal lz[4];
        for (int i = 0; i < 4; i++) lz[i] = mpfr::log(zv[i]);
        std::vector<ZForm> Z;
        for (auto& a : ex) {
            mpreal l = 0;
            for (int i = 0; i < 4; i++) l += a[i] * lz[i];
            Z.push_back({zname(a), l, toQ(l)});
        }
        return Z;
    };

    // ---------------- verification ----------------
    printf("\n=== VERIFICATION (planted relations, first <=100 generators) ===\n");
    mpreal z5p = z3 * 7 / (3 * mpfr::pow(mpfr::gamma(mpreal(1) / 7), mpreal(3) / 2) * mpfr::log(mpreal(97)));
    mpreal z7p = z3 * z5 * mpfr::sqrt(mpreal(2) / 3) / mpfr::sqrt(mpfr::const_pi()) * mpfr::sqr(mpfr::const_euler());
    mpreal zv[4] = {z3, z5p, z7, z9};
    std::vector<ZForm> Zv = buildZ(zv);
    auto addExtra = [&](const std::string& n, const mpreal& l) { Zv.push_back({n, l, toQ(l)}); };
    int zV1 = -1;
    for (size_t z = 0; z < Zv.size(); z++) if (Zv[z].name == "zeta3*zeta5^-1") zV1 = (int)z;
    int zV2 = (int)Zv.size(); addExtra("V2:zeta3*zeta5/zeta7'", mpfr::log(z3) + mpfr::log(z5) - mpfr::log(z7p));
    int zV3 = (int)Zv.size(); addExtra("V3:zeta2", mpfr::log(mpfr::zeta(mpreal(2))));
    int zV4 = (int)Zv.size(); addExtra("V4:Gamma(1/6)", mpfr::log(mpfr::gamma(mpreal(1) / 6)));
    int nv = std::min(nAll, 100);
    Result RV = runEnum(G, Zv, nv, nthreads, false, "verify");
    struct Exp { int z, k; std::vector<std::pair<std::string, int>> m; const char* desc; };
    std::vector<Exp> exps = {
        {zV1, 1, {{"Gamma(1/7)", 3}, {"log97", 2}}, "V1 zeta3/zeta5' = (3/7) Gamma(1/7)^(3/2) log97"},
        {zV2, 2, {{"pi", 1}, {"gamma", -4}}, "V2 sqrt: zeta3 zeta5/zeta7' = sqrt(3/2) pi^(1/2) gamma^-2"},
        {zV3, 1, {{"pi", 4}}, "V3 zeta2/pi^2 = 1/6"},
        {zV4, 6, {{"Gamma(1/3)", 4}, {"pi", -1}}, "V4 Gamma(1/6)/(Gamma(1/3)^2 pi^-1/2): x^6 rational"},
    };
    // note: log97 is stored with name "log97" and exponent 1 => e2=2 ; zv1 exponent for Gamma(1/7) is 3/2 => e2=3
    exps[0].m = {{"Gamma(1/7)", 3}, {"log97", 2}};
    bool allOk = true;
    int realV = 0, spurV = 0;
    std::vector<bool> found(exps.size(), false);
    for (auto& h : RV.hits) {
        mpreal r = mpCheck(G, Zv, h);
        bool real = r < mpreal("1e-250");
        if (real) realV++; else spurV++;
        printf("  hit: Z=%s M=%s k=%d p/q=%llu/%llu resid=%s -> %s\n", Zv[h.z].name.c_str(), describeM(G, h).c_str(), h.k,
               (unsigned long long)h.p, (unsigned long long)h.q, r.toString("%.2Re").c_str(), real ? "REAL" : "spurious");
        if (!real) continue;
        for (size_t e = 0; e < exps.size(); e++) {
            if (h.z != exps[e].z || h.k != exps[e].k) continue;
            std::vector<std::pair<std::string, int>> m;
            m.push_back({G[h.i].name, h.e2i});
            if (h.j >= 0) m.push_back({G[h.j].name, h.e2j});
            auto a = m, b = exps[e].m;
            std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
            if (a == b) found[e] = true;
        }
    }
    for (size_t e = 0; e < exps.size(); e++) {
        printf("verification %s : %s\n", exps[e].desc, found[e] ? "PASS" : "FAIL");
        allOk &= found[e];
    }
    printf("verification tests=%llu realHits=%d spurious=%d => %s\n", (unsigned long long)RV.c.tests, realV, spurV,
           allOk ? "ALL PASS" : "SOME FAILED");
    if (!allOk) { printf("verification failed; aborting production\n"); return 1; }

    // ---------------- production ----------------
    int ng = std::min(nAll, maxGen);
    printf("\n=== PRODUCTION: generators=%d (of %d), Zforms=20 ===\n", ng, nAll);
    mpreal zr[4] = {z3, z5, z7, z9};
    std::vector<ZForm> Zp = buildZ(zr);
    for (auto& z : Zp) printf("  Zform %s\n", z.name.c_str());
    auto tp0 = std::chrono::steady_clock::now();
    Result RP = runEnum(G, Zp, ng, nthreads, true, "prod");
    double tprod = std::chrono::duration<double>(std::chrono::steady_clock::now() - tp0).count();
    int real = 0, spur = 0;
    for (auto& h : RP.hits) {
        mpreal r = mpCheck(G, Zp, h);
        bool isReal = r < mpreal("1e-250");
        if (isReal) real++; else spur++;
        printf("%s: Z=%s M=%s k=%d p/q=%llu/%llu resid=%s\n", isReal ? "REAL" : "spurious", Zp[h.z].name.c_str(),
               describeM(G, h).c_str(), h.k, (unsigned long long)h.p, (unsigned long long)h.q, r.toString("%.2Re").c_str());
    }
    const Counters& c = RP.c;
    printf("\n=== SUMMARY ===\n");
    printf("(Zform,M) tests=%llu  skipped(|log x|>200)=%llu  outside window(|log x|>23.1)=%llu\n",
           (unsigned long long)c.tests, (unsigned long long)c.skipBig, (unsigned long long)c.outWin);
    printf("REAL=%d spurious=%d\n", real, spur);
    double rate = 0.61 * 1e20 * 2e-28 / (2 * 23.026);
    for (int t = 0; t < 4; t++)
        printf("k=%d: tested=%llu rawHits=%llu ; power: x^%d rational with p,q<=1e10, rel tol 1e-28 (x height ~<= 1e%.1f); "
               "random-hit prob/test ~ %.1e (log-uniform approx)\n",
               KS[t], (unsigned long long)c.perK[t], (unsigned long long)c.rawHits[t], KS[t], 10.0 / KS[t], rate);
    printf("production throughput: %.3g tests/s (%.3g x-evaluations/s) over %.1f s\n", c.tests / tprod,
           (double)(c.tests - c.skipBig - c.outWin) / tprod, tprod);
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
    printf("elapsed %.1f s\n", el);
    return 0;
}
