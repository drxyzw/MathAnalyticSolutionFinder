// prove_s1.cpp : verification of the S1 (pi^4) derivation from Chu-Zhang Thm 24 / Thm 5 (Omega series)
// Build: g++ -O2 -std=c++17 prove_s1.cpp pslq.cpp -o prove_s1 -lmpfr -lgmp -pthread
// Run:   ./prove_s1 > results/proof_s1_check.txt      (optional arg: step number 1,2,4,5,6)
#include <mpreal.h>
#include <gmpxx.h>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <chrono>
#include <string>
using std::string;
#include "pslq.h"
using mpfr::mpreal;
using std::vector;

static int g_fail = 0;
static void verdict(const char* name, bool ok, const char* extra = "") {
    printf("[%s] %s %s\n", ok ? "PASS" : "FAIL", name, extra);
    if (!ok) g_fail++;
    fflush(stdout);
}
static double lg(const mpreal& x) { mpreal a = mpfr::abs(x); if (a == 0) return -9999; return mpfr::log10(a).toDouble(); }

template <class T> T mk(long n, long d = 1);
template <> mpq_class mk<mpq_class>(long n, long d) { mpq_class q(n, d); q.canonicalize(); return q; }
template <> mpreal mk<mpreal>(long n, long d) { return mpreal(n) / mpreal(d); }

template <class T> struct Du { T v, d; Du() : v(0), d(0) {} Du(const T& v_, const T& d_) : v(v_), d(d_) {} };
template <class T> Du<T> C(long n, long dd = 1) { return Du<T>(mk<T>(n, dd), T(0)); }
template <class T> Du<T> operator+(const Du<T>& a, const Du<T>& b) { return Du<T>(T(a.v + b.v), T(a.d + b.d)); }
template <class T> Du<T> operator-(const Du<T>& a, const Du<T>& b) { return Du<T>(T(a.v - b.v), T(a.d - b.d)); }
template <class T> Du<T> operator*(const Du<T>& a, const Du<T>& b) { return Du<T>(T(a.v * b.v), T(a.v * b.d + a.d * b.v)); }
template <class T> Du<T> operator/(const Du<T>& a, const Du<T>& b) {
    T q = a.v / b.v;
    return Du<T>(q, T((a.d - q * b.d) / b.v));
}
template <class T> Du<T> operator+(const Du<T>& a, long n) { return Du<T>(T(a.v + n), a.d); }
template <class T> Du<T> operator*(long n, const Du<T>& a) { return Du<T>(T(a.v * n), T(a.d * n)); }
template <class T> Du<T> neg(const Du<T>& a) { return Du<T>(T(-a.v), T(-a.d)); }

template <class T> struct Par { Du<T> a, b, c, d, e; };
// values as (num,den) pairs; dir: 0=a,1=b,2=c,3=d,4=e perturbed by epsilon, -1 none
template <class T> Par<T> mkpar(const long v[5][2], int dir) {
    Par<T> p;
    Du<T>* q[5] = {&p.a, &p.b, &p.c, &p.d, &p.e};
    for (int i = 0; i < 5; i++) { *q[i] = C<T>(v[i][0], v[i][1]); if (i == dir) q[i]->d = T(1); }
    return p;
}

template <class T> Du<T> mu(const Par<T>& p, long k) {
    const Du<T>&a = p.a, &b = p.b, &c = p.c, &d = p.d, &e = p.e;
    Du<T> u = C<T>(1) + (2 * a) - b - c - d;           // 1+2a-b-c-d
    Du<T> w = u - e;                                     // 1+2a-b-c-d-e
    Du<T> ab = C<T>(1) + a - b;                          // 1+a-b
    Du<T> abc = ab - c, abd = ab - d, abe = ab - e;
    Du<T> t1 = (u + 3 * k) * ((a - e) + k) / (w + k);
    Du<T> t2 = (e + 2 * k) * (abc + 2 * k) * (abd + k) / ((ab + 3 * k) * (w + k));
    Du<T> t3 = (c + k) * (d + 2 * k) * (e + 2 * k) * (abc + 2 * k) * (abd + k) * (abe + k) /
               ((((d + e) - a) + k) * ((C<T>(1) + a - c) + 2 * k) * (w + k) * (ab + 3 * k) * ((ab + 1) + 3 * k));
    return t1 + t2 + t3;
}

// Incremental Pochhammer (x)_{m k}
template <class T> struct Poch { Du<T> x; int m; Du<T> val; };

template <class T> struct Thm24 {
    Par<T> p; vector<Poch<T>> num, den; long k = 0;
    Du<T> lastPoch;  // sign * prod num / prod den  (without mu)
    explicit Thm24(const Par<T>& pp) : p(pp) {
        const Du<T>&a = p.a, &b = p.b, &c = p.c, &d = p.d, &e = p.e;
        Du<T> ab = C<T>(1) + a - b;
        Du<T> w = C<T>(1) + 2 * a - b - c - d - e;
        auto add = [&](vector<Poch<T>>& v, const Du<T>& x, int m) { v.push_back({x, m, C<T>(1)}); };
        add(num, c, 1); add(num, d, 2); add(num, e, 2); add(num, ab - c, 2); add(num, ab - d, 1); add(num, ab - e, 1);
        add(den, ab, 3); add(den, C<T>(1) + a - c, 2); add(den, C<T>(1) + a - d, 1); add(den, C<T>(1) + a - e, 1);
        add(den, (d + e) - a, 1); add(den, w, 1);
    }
    Du<T> term() {
        Du<T> N = C<T>(1), D = C<T>(1);
        for (auto& q : num) N = N * q.val;
        for (auto& q : den) D = D * q.val;
        Du<T> P = N / D;
        if (k & 1) P = neg(P);
        lastPoch = P;
        return mu(p, k) * P;
    }
    void advance() {
        for (auto* v : {&num, &den})
            for (auto& q : *v)
                for (int j = 0; j < q.m; j++) q.val = q.val * (q.x + (q.m * k + j));
        k++;
    }
};

static mpz_class binom(unsigned long n, unsigned long k) { mpz_class z; mpz_bin_uiui(z.get_mpz_t(), n, k); return z; }
static const long P0[5][2] = {{3, 2}, {1, 2}, {1, 1}, {1, 1}, {1, 1}};   // (3/2;1/2,1,1,1)
static const long Q0[5][2] = {{3, 2}, {1, 1}, {1, 2}, {1, 1}, {1, 1}};   // (3/2;1,1/2,1,1)

static mpreal sumDirect(const mpreal par[5], long N, mpreal* out, int nout, long step) {  // partial sums at step,2step,.. 
    mpreal a = par[0], x[4] = {par[1], par[2], par[3], par[4]};
    mpreal r[4]; for (int i = 0; i < 4; i++) r[i] = 1;
    mpreal S = 0; int o = 0;
    for (long k = 0; k < N; k++) {
        mpreal t = a + 2 * k; for (int i = 0; i < 4; i++) t *= r[i];
        S += t;
        for (int i = 0; i < 4; i++) r[i] *= (x[i] + k) / (1 + a - x[i] + k);
        if ((k + 1) % step == 0 && o < nout) out[o++] = S;
    }
    return S;
}
// Omega by direct series with Richardson extrapolation (tail ~ N^{e0+1}(1+c/N+...))
static mpreal omegaDirect(const mpreal par[5], long N) {
    mpreal S = par[1] + par[2] + par[3] + par[4];
    double e0 = 2 * S.toDouble() - 3 - 4 * par[0].toDouble();
    double pw = -(e0 + 1);
    mpreal o[3]; sumDirect(par, 4 * N, o, 3, N);   // N, 2N, 3N... use N,2N,3N? need N,2N,4N
    // recompute properly for N,2N,4N
    mpreal s1, s2, s4;
    {
        mpreal a = par[0], x[4] = {par[1], par[2], par[3], par[4]};
        mpreal r[4]; for (int i = 0; i < 4; i++) r[i] = 1;
        mpreal SS = 0;
        for (long k = 0; k < 4 * N; k++) {
            mpreal t = a + 2 * k; for (int i = 0; i < 4; i++) t *= r[i];
            SS += t;
            for (int i = 0; i < 4; i++) r[i] *= (x[i] + k) / (1 + a - x[i] + k);
            if (k + 1 == N) s1 = SS; if (k + 1 == 2 * N) s2 = SS; if (k + 1 == 4 * N) s4 = SS;
        }
    }
    mpreal f = mpfr::pow(mpreal(2), mpreal(pw));
    mpreal R1a = (f * s2 - s1) / (f - 1), R1b = (f * s4 - s2) / (f - 1);
    mpreal g = f * 2;
    return (g * R1b - R1a) / (g - 1);
}
static mpreal sumThm24Plain(const mpreal par[5], int nterms, bool perm, const int* pi) {
    mpreal v[5] = {par[0], par[1], par[2], par[3], par[4]};
    Par<mpreal> p; Du<mpreal>* q[5] = {&p.a, &p.b, &p.c, &p.d, &p.e};
    for (int i = 0; i < 5; i++) { *q[i] = Du<mpreal>(i == 0 ? v[0] : v[1 + (perm ? pi[i - 1] : i - 1)], mpreal(0)); }
    Thm24<mpreal> s(p); mpreal S = 0;
    for (int k = 0; k < nterms; k++) { S += s.term().v; s.advance(); }
    return S;
}
static void parseVals(mpreal out[5], double a, long b[4][2]) { (void)out; (void)a; (void)b; }

// ============================================================
static void step1() {
    printf("\n=== Step 1: transcription checks of Thm 24 ===\n");
    // (a) exact at p0
    {
        Thm24<mpq_class> s(mkpar<mpq_class>(P0, -1));
        bool ok = true;
        for (int k = 0; k <= 30; k++) {
            long n = k + 1;
            mpq_class an = mpq_class(mpz_class(-4096).get_mpz_t() ? 1 : 1);
            mpz_class pw; mpz_pow_ui(pw.get_mpz_t(), mpz_class(4096).get_mpz_t(), n); if (n & 1) pw = -pw;
            mpz_class bb = binom(2 * n, n); bb = bb * bb * binom(3 * n, n) * binom(3 * n, n) * binom(4 * n, n);
            an = mpq_class(pw, bb); an.canonicalize();
            mpq_class Q = 172 * n * n - 75 * n + 9;
            mpq_class rhs = -an * Q / (1024 * mpq_class(n * n * n * n * n));
            mpq_class lhs = s.term().v;
            if (lhs != rhs) { ok = false; printf("   mismatch k=%d\n", k); break; }
            s.advance();
        }
        verdict("1a: s_k(p0) == -a_n Q(n)/(1024 n^5) exactly (mpq), k=0..30", ok);
    }
    // (c) sum at p0 = 7/4 zeta3, 300 digits
    {
        mpreal::set_default_prec(mpfr::digits2bits(320));
        Thm24<mpreal> s(mkpar<mpreal>(P0, -1)); mpreal S = 0;
        for (int k = 0; k < 1600; k++) { S += s.term().v; s.advance(); }
        mpreal d = S - mpreal(7) / 4 * mpfr::zeta(mpreal(3));
        char b[100]; snprintf(b, 100, "(log10|diff| = %.1f)", lg(d));
        verdict("1c: sum s_k(p0) == 7/4 zeta(3) at 300 digits", lg(d) < -295, b);
    }
    // (b) generic point: permutation invariance + direct Omega
    {
        mpreal::set_default_prec(mpfr::digits2bits(110));
        mpreal par[5] = {mpreal(2), mpreal(1) / 3, mpreal(1) / 5, mpreal(1) / 7, mpreal(1) / 9};
        int pi[4] = {0, 1, 2, 3}; mpreal ref = 0; double maxd = -9999; bool first = true;
        mpreal S400, S450;
        do {
            mpreal S = sumThm24Plain(par, 500, true, pi);
            if (first) { ref = S; first = false; S400 = sumThm24Plain(par, 400, true, pi); S450 = S; }
            else maxd = std::max(maxd, lg(S - ref));
            if (getenv("PERMDBG")) printf("   perm %d%d%d%d sum=%s\n", pi[0], pi[1], pi[2], pi[3], S.toString(20).c_str());
        } while (std::next_permutation(pi, pi + 4));
        char b[160]; snprintf(b, 160, "(sum=%s; max log10|diff| over 24 perms = %.1f; conv 400->500 terms: %.1f)", ref.toString(20).c_str(), maxd, lg(S450 - S400));
        verdict("1b-i: Sum s_k invariant under all 24 permutations of (b,c,d,e) at (2;1/3,1/5,1/7,1/9)", maxd < -80, b);
        mpreal Od = omegaDirect(par, 250000);
        snprintf(b, 160, "(direct Omega=%s, log10|diff|=%.1f)", Od.toString(20).c_str(), lg(Od - ref));
        verdict("1b-ii: Sum s_k == Omega (direct series + Richardson, N=2.5e5..1e6)", lg(Od - ref) < -30, b);
        // Thm 5
        mpreal a = par[0], b_ = par[1], c = par[2], d = par[3], e = par[4];
        mpreal tp[5] = {1 + 2 * a - b_ - d - e, 1 + a - b_ - e, 1 + a - b_ - d, 1 + a - d - e, c};
        mpreal lhs = ref, rhs = (a - c) / (1 + 2 * a - b_ - c - d - e) * omegaDirect(tp, 250000);
        snprintf(b, 160, "(log10|diff|=%.1f)", lg(lhs - rhs));
        verdict("1b-iii: Thm 5 transform: Omega == (a-c)/(1+2a-b-c-d-e) Omega(transformed)", lg(lhs - rhs) < -20, b);
    }
}

static void step23() {
    printf("\n=== Steps 2,3: exact identities at p0 (dual numbers over mpq, direction d) ===\n");
    Par<mpq_class> p = mkpar<mpq_class>(P0, 3);
    bool ok2 = true, ok3 = true, ok23 = true;
    Thm24<mpq_class> s(p);
    mpq_class H1 = 0, H2k = 0;  // H_k, H_{2k}
    // maintain H_k and H_{2k}
    for (int k = 0; k <= 80; k++) {
        long n = k + 1;
        Du<mpq_class> m = mu(p, k);
        mpq_class Q = 172 * n * n - 75 * n + 9;
        mpq_class lhs = m.d / m.v, rhs = mpq_class(4 * n * (32 * n - 5)) / (mpq_class(2 * n - 1) * Q);
        if (lhs != rhs) { ok2 = false; printf("   step2 mismatch k=%d\n", k); }
        Du<mpq_class> t = s.term();   // fills lastPoch
        mpq_class Hk = 0, H2kk = 0;
        for (int j = 1; j <= k; j++) Hk += mpq_class(1, j);
        for (int j = 1; j <= 2 * k; j++) H2kk += mpq_class(1, j);
        mpq_class lp = s.lastPoch.d / s.lastPoch.v;
        mpq_class rp = 3 * H2kk - 2 * Hk + mpq_class(2, 2 * k + 1) - 2;
        if (lp != rp) { ok3 = false; printf("   step3 mismatch k=%d\n", k); }
        if (t.d / t.v != lhs + rp) ok23 = false;
        s.advance();
    }
    printf("   Degree bound for step 2: mu = T1+T2+T3, each a rational function of k; over the common denominator D(k) = prod of the\n"
           "   5 distinct linear factors {w+k, (1+a-b)+3k, (d+e-a)+k, (1+a-c)+2k, (2+a-b)+3k}: mu = N/D, deg N <= 6, deg D <= 5.\n"
           "   d/dd mu = N'/D - N D'/D^2 form, N',D' (d-derivatives of coefficients) have the same degree bounds.\n"
           "   Identity  (dmu) * (2n-1) Q(n) == 4n(32n-5) * mu  (n=k+1)  after multiplying by D^2:\n"
           "     (N'D - N D') (2k+1) Q(k+1)  [deg <= 11+1+2 = 14]   ==   4(k+1)(32k+27) N D [deg <= 2+6+5 = 13]\n"
           "   so the difference is a polynomial in k of degree <= 14; it has >= 81 distinct integer roots (k=0..80, D(k)!=0 there,\n"
           "   otherwise mpq division would abort) > 15 needed  =>  identity holds for ALL k (as a rational-function identity, valid wherever D!=0).\n");
    verdict("2: dlog(mu)/dd == 4n(32n-5)/((2n-1)Q(n)), k=0..80 exact (81 points > degree bound 15)", ok2);
    verdict("3: dlog(Pochhammer part)/dd == 3H_{2k}-2H_k+2/(2k+1)-2, k=0..80 exact", ok3);
    verdict("2+3 combined: dlog s_k/dd = 4n(32n-5)/((2n-1)Q)+3H_{2k}-2H_k+2/(2k+1)-2", ok23);
    printf("   (Pochhammer part is a product of Pochhammers whose d-log-derivative is a finite sum of 1/(x+j): identity exact for all k by the\n"
           "    telescoping computation: H_{2k} - H_k + sum_{j<k}2/(2j+3) = 3H_{2k}-2H_k+2/(2k+1)-2, half-integer sums from (d+e-a)_k and (1+2a-b-c-d-e)_k cancel.)\n");
}

static mpreal harmonicS1(int digits, mpreal* rhsOut) {
    // S1 = sum_{n>=1} (-4096)^n [ Q(3H_{2n-1}-2H_{n-1}) - (44n^2-55n+9)/(2n-1) ] / (n^5 C(2n,n)^2 C(3n,n)^2 C(4n,n))
    mpreal S = 0, H2 = 0, H1 = 0;  // H2=H_{2n-1}, H1=H_{n-1}
    // build harmonic incrementally: H_{2n-1}
    mpreal Hfull = 0; long hi = 0;
    auto Hm = [&](long m) { while (hi < m) { hi++; Hfull += mpreal(1) / hi; } return Hfull; };
    // we need H_{2n-1} and H_{n-1}: two accumulators
    mpreal Hn = 0; long hn = 0;
    mpz_class pw = 1;
    mpreal eps = mpfr::pow(mpreal(10), mpreal(-(digits + 5)));
    for (long n = 1; n < 100000; n++) {
        pw *= -4096;
        mpz_class den = binom(2 * n, n); den = den * den * binom(3 * n, n) * binom(3 * n, n) * binom(4 * n, n);
        mpreal Hv = Hm(2 * n - 1);
        while (hn < n - 1) { hn++; Hn += mpreal(1) / hn; }
        mpreal Q = 172 * n * n - 75 * n + 9;
        mpreal br = Q * (3 * Hv - 2 * Hn) - mpreal(44 * n * n - 55 * n + 9) / (2 * n - 1);
        mpz_class d2 = den * mpz_class(n) * n * n * n * n;
        mpreal t = mpreal(pw.get_mpz_t()) / mpreal(d2.get_mpz_t()) * br;
        S += t;
        if (n > 20 && mpfr::abs(t) < eps) break;
    }
    (void)H1; (void)H2; (void)rhsOut;
    return S;
}

static void step4() {
    printf("\n=== Step 4: numerics at 1000 digits ===\n");
    const int D = 1000;
    mpreal::set_default_prec(mpfr::digits2bits(D + 20));
    mpreal pi = mpfr::const_pi(), z3 = mpfr::zeta(mpreal(3));
    mpreal target = pi * pi * pi * pi / 16 - mpreal(7) / 2 * z3;
    auto t0 = std::chrono::steady_clock::now();
    Thm24<mpreal> s(mkpar<mpreal>(P0, 3)); Du<mpreal> S;
    mpreal eps = mpfr::pow(mpreal(10), mpreal(-(D + 10)));
    int kk = 0;
    for (; kk < 20000; kk++) {
        Du<mpreal> t = s.term(); S.v += t.v; S.d += t.d; s.advance();
        if (kk > 30 && mpfr::abs(t.v) < eps && mpfr::abs(t.d) < eps) break;
    }
    printf("   terms used: %d, %.1fs\n", kk, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    char b[160];
    snprintf(b, 160, "(log10|diff| = %.1f)", lg(S.v - mpreal(7) / 4 * z3));
    verdict("4a: Sum s_k(p0) (dual value part) == 7/4 zeta3, 1000 digits", lg(S.v - mpreal(7) / 4 * z3) < -(D - 15), b);
    snprintf(b, 160, "(log10|diff| = %.1f)", lg(S.d - target));
    verdict("4i: d/dd Omega via termwise Thm 24 derivative == pi^4/16 - 7/2 zeta3 at p0", lg(S.d - target) < -(D - 15), b);
    printf("   value dOmega/dd = %s\n", S.d.toString(40).c_str());
    // finite-difference check of the dual implementation
    {
        mpreal::set_default_prec(mpfr::digits2bits(D + 20));
        mpreal dl = mpfr::pow(mpreal(10), mpreal(-250));
        mpreal sums[2];
        for (int sg = 0; sg < 2; sg++) {
            Par<mpreal> p = mkpar<mpreal>(P0, -1);
            p.d.v = p.d.v + (sg ? -dl : dl);
            Thm24<mpreal> q(p); mpreal A = 0;
            for (int k = 0; k < 4700; k++) { A += q.term().v; q.advance(); }
            sums[sg] = A;
        }
        mpreal fd = (sums[0] - sums[1]) / (2 * dl);
        snprintf(b, 160, "(log10|FD - dual| = %.1f, FD error ~ delta^2 = 1e-500)", lg(fd - S.d));
        verdict("4i': central finite difference (delta=1e-250) of Sum s_k agrees with dual-number derivative", lg(fd - S.d) < -240, b);
    }
    mpreal S1 = harmonicS1(D, nullptr);
    snprintf(b, 160, "(log10|diff| = %.1f)", lg(S1 + 64 * pi * pi * pi * pi));
    verdict("4ii: S1 (series as stated) == -64 pi^4, 1000 digits", lg(S1 + 64 * pi * pi * pi * pi) < -(D - 20), b);
    mpreal viaS1 = -S1 / 1024 - 2 * (mpreal(7) / 4 * z3);
    snprintf(b, 160, "(log10|diff| = %.1f)", lg(viaS1 - S.d));
    verdict("4iii: -S1/1024 - 2*(7/4 zeta3) == termwise derivative (so dOmega/dd = pi^4/16 - 7/2 zeta3)", lg(viaS1 - S.d) < -(D - 20), b);
    printf("   Note: Thm 5 at p0 maps p0 to a permutation of itself with a'=3/2, so the transformed direct series decays only like k^-4 with log k terms in the d-derivative;\n"
           "   Richardson not applicable -> d-derivative check via Thm 5 skipped. Thm 5 itself verified numerically at a generic point in step 1b-iii.\n");
}

static void step5() {
    printf("\n=== Step 5: Hou-Sun (1.27) validation at base point q0=(3/2;1,1/2,1,1) ===\n");
    const int D = 600;
    mpreal::set_default_prec(mpfr::digits2bits(D + 20));
    mpreal pi = mpfr::const_pi(), z3 = mpfr::zeta(mpreal(3)), pi4 = pi * pi * pi * pi;
    // (1.27) series
    {
        mpreal S = 0, Hh = 0; long hi = 0; mpz_class pw = 1; mpreal eps = mpfr::pow(mpreal(10), mpreal(-(D + 5)));
        for (long k = 1; k < 100000; k++) {
            pw *= -256;
            while (hi < 2 * k - 1) { hi++; Hh += mpreal(1) / hi; }
            mpz_class den = binom(3 * k, k) * binom(6 * k, 3 * k) * mpz_class((2 * k - 1) * (2 * k - 1) * k * k * k);
            mpreal br = mpreal(86 * k * k - 21 * k + 2) * Hh + mpreal(25 * k * (6 * k - 1)) / (2 * k - 1);
            mpreal t = mpreal(pw.get_mpz_t()) / mpreal(den.get_mpz_t()) * br;
            S += t;
            if (k > 20 && mpfr::abs(t) < eps) break;
        }
        char b[100]; snprintf(b, 100, "(log10|diff| = %.1f)", lg(S + 8 * pi4));
        verdict("5a: Hou-Sun (1.27) series == -8 pi^4, 600 digits", lg(S + 8 * pi4) < -(D - 20), b);
    }
    const char* nm[5] = {"a", "b", "c", "d", "e"};
    mpreal tgt = pi4 / 16 - mpreal(7) / 2 * z3;
    for (int dir = 0; dir < 5; dir++) {
        Thm24<mpreal> s(mkpar<mpreal>(Q0, dir)); Du<mpreal> S; int k = 0;
        mpreal eps = mpfr::pow(mpreal(10), mpreal(-(D + 10)));
        for (; k < 20000; k++) { Du<mpreal> t = s.term(); S.v += t.v; S.d += t.d; s.advance(); if (k > 30 && mpfr::abs(t.v) < eps && mpfr::abs(t.d) < eps) break; }
        if (dir == 0) { char b[100]; snprintf(b, 100, "(log10|diff|=%.1f)", lg(S.v - mpreal(7) / 4 * z3)); verdict("5b: Sum s_k(q0) == 7/4 zeta3", lg(S.v - mpreal(7) / 4 * z3) < -(D - 20), b); }
        vector<mpreal> x = {S.d, pi4, z3, mpreal(1)};
        PslqResult r = pslq(x, mpreal(0), 100000);
        printf("   d/d%s Omega(q0) = %s ; vs pi^4/16-7/2 z3: log10|diff|=%.1f ; PSLQ{val,pi^4,z3,1}: ", nm[dir], S.d.toString(25).c_str(), lg(S.d - tgt));
        if (r.status == PslqResult::Status::Found) { for (auto& c : r.relation) printf("%s ", c.toString("%.0Rf").c_str()); printf("\n"); }
        else printf("none (normBound %.3g)\n", r.normBound.toDouble());
        if (dir == 0 || dir == 2) {
            mpreal l2 = mpfr::log(mpreal(2)), pi2 = pi * pi;
            mpreal li4 = 0, hp = 1; for (long n = 1; n < 3000; n++) { hp /= 2; li4 += hp / (mpreal(n) * n * n * n); }
            vector<mpreal> y = {S.d, pi4, z3, z3 * l2, pi2 * l2 * l2, l2 * l2 * l2 * l2, li4, pi2, pi2 * l2, l2, mpreal(1)};
            PslqResult r2 = pslq(y, mpreal(0), 100000);
            printf("     ext PSLQ{val,pi^4,z3,z3 l2,pi^2 l2^2,l2^4,Li4(1/2),pi^2,pi^2 l2,l2,1}: ");
            if (r2.status == PslqResult::Status::Found) { for (auto& c : r2.relation) printf("%s ", c.toString("%.0Rf").c_str()); printf("\n"); }
            else printf("none (normBound %.3g)\n", r2.normBound.toDouble());
        }
    }
    printf("   (by symmetry of Omega, directions b,d,e at q0 (slot value 1) must all equal d/dd Omega(p0) = pi^4/16-7/2 z3; direction c (slot 1/2) is a new constant.)\n");
}

static void zeta5(const char* name, int digits, long zbase, int ncirc, const long* kern /*multiplicities of C(jn,n)^m: pairs j,m*/, int nk,
                  long q2, long q1, long q0, long hA, long hB, long r2, long r1, long r0, long coefz5) {
    mpreal::set_default_prec(mpfr::digits2bits(digits + 30));
    mpreal pi = mpfr::const_pi(), z3 = mpfr::zeta(mpreal(3)), z5 = mpfr::zeta(mpreal(5));
    mpreal eps = mpfr::pow(mpreal(10), mpreal(-(digits + 8)));
    vector<mpreal> H2(1, mpreal(0)); // prefix of sum 1/j^2
    mpreal SA = 0, SB = 0; mpz_class pw = 1;
    for (long n = 1; n < 100000; n++) {
        while ((long)H2.size() <= 2 * n) { long j = H2.size(); H2.push_back(H2.back() + mpreal(1) / (mpreal(j) * j)); }
        pw *= zbase;
        mpz_class den = n * n * n * n * n;
        for (int i = 0; i < nk; i++) { mpz_class b = binom(kern[2 * i] * n, n); for (int m = 0; m < kern[2 * i + 1]; m++) den *= b; }
        mpreal base = mpreal(pw.get_mpz_t()) / mpreal(den.get_mpz_t());
        mpreal Q = q2 * n * n + q1 * n + q0;
        mpreal ta = base * Q * (hA * H2[2 * n - 1] - hB * H2[n - 1]);
        mpreal tb = base * mpreal(r2 * n * n + r1 * n + r0) / mpreal((2 * n - 1) * (2 * n - 1));
        SA += ta; SB += tb;
        if (n > 20 && mpfr::abs(ta) < eps && mpfr::abs(tb) < eps) break;
    }
    mpreal tot = SA + SB, ref = mpreal(coefz5) * z5;
    char b[200]; snprintf(b, 200, "(%d digits; total=%s; log10|total - (%ld)zeta5| = %.1f)", digits, tot.toString(15).c_str(), coefz5, lg(tot - ref));
    verdict(name, lg(tot - ref) < -(digits - 25), b);
    if (lg(tot - ref) >= -(digits - 25)) {
        vector<mpreal> x = {tot, z5, z3, pi * pi * z3, mpreal(1)};
        PslqResult r = pslq(x, mpreal(0), 200000);
        printf("   PSLQ{total, z5, z3, pi^2 z3, 1}: ");
        if (r.status == PslqResult::Status::Found) { for (auto& c : r.relation) printf("%s ", c.toString("%.0Rf").c_str()); printf("\n"); } else printf("none\n");
        vector<mpreal> y = {SA, SB, z5, z3, pi * pi * z3, mpreal(1)};
        r = pslq(y, mpreal(0), 200000);
        printf("   PSLQ{S_A, S_B, z5, z3, pi^2 z3, 1}: ");
        if (r.status == PslqResult::Status::Found) { for (auto& c : r.relation) printf("%s ", c.toString("%.0Rf").c_str()); printf("\n"); } else printf("none\n");
    }
}

static void step6() {
    printf("\n=== Step 6: zeta(5) forms Z1, Z2 ===\n");
    const long k1[] = {2, 2, 3, 2, 4, 1};        // C(2n,n)^2 C(3n,n)^2 C(4n,n)
    const long k2[] = {2, 2, 3, 1, 4, 1, 5, 1};  // C(2n,n)^2 C(3n,n) C(4n,n) C(5n,n)
    for (int dg : {300, 1500}) {
        auto t0 = std::chrono::steady_clock::now();
        zeta5("6-Z1: sum (-4096)^n[(172n^2-75n+9)(3H2_{2n-1}-2H2_{n-1}) + (44n^2+n-7)/(2n-1)^2]/(n^5 C..) == -7936 zeta5", dg, -4096, 0, k1, 3, 172, -75, 9, 3, 2, 44, 1, -7, -7936);
        zeta5("6-Z2: sum (-1024)^n[(483n^2-245n+30)(3H2_{2n-1}-5H2_{n-1}) + (247n^2-97n-2)/(2n-1)^2]/(n^5 C..) == -3968 zeta5", dg, -1024, 0, k2, 4, 483, -245, 30, 3, 5, 247, -97, -2, -3968);
        printf("   [%d digits: %.1fs]\n", dg, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
}


// ================= Step 7: Z1 via second derivatives (L = d_d^2 - d_d d_e) =================
// Truncated bivariate Taylor class: coefficients of 1, eps_d, eps_e, eps_d^2, eps_d eps_e, eps_e^2
template <class T> struct Ty { T c[6]; Ty() { for (int i = 0; i < 6; i++) c[i] = T(0); } };
template <class T> Ty<T> TC(long n, long dd = 1) { Ty<T> r; r.c[0] = mk<T>(n, dd); return r; }
template <class T> Ty<T> operator+(const Ty<T>& a, const Ty<T>& b) { Ty<T> r; for (int i = 0; i < 6; i++) r.c[i] = T(a.c[i] + b.c[i]); return r; }
template <class T> Ty<T> operator-(const Ty<T>& a, const Ty<T>& b) { Ty<T> r; for (int i = 0; i < 6; i++) r.c[i] = T(a.c[i] - b.c[i]); return r; }
template <class T> Ty<T> operator*(const Ty<T>& a, const Ty<T>& b) {
    Ty<T> r; const T *x = a.c, *y = b.c;
    r.c[0] = T(x[0] * y[0]);
    r.c[1] = T(x[0] * y[1] + x[1] * y[0]);
    r.c[2] = T(x[0] * y[2] + x[2] * y[0]);
    r.c[3] = T(x[0] * y[3] + x[1] * y[1] + x[3] * y[0]);
    r.c[4] = T(x[0] * y[4] + x[1] * y[2] + x[2] * y[1] + x[4] * y[0]);
    r.c[5] = T(x[0] * y[5] + x[2] * y[2] + x[5] * y[0]);
    return r;
}
template <class T> Ty<T> operator/(const Ty<T>& a, const Ty<T>& b) {
    Ty<T> q; const T *x = a.c, *y = b.c; T* z = q.c;
    z[0] = T(x[0] / y[0]);
    z[1] = T((x[1] - z[0] * y[1]) / y[0]);
    z[2] = T((x[2] - z[0] * y[2]) / y[0]);
    z[3] = T((x[3] - z[0] * y[3] - z[1] * y[1]) / y[0]);
    z[4] = T((x[4] - z[0] * y[4] - z[1] * y[2] - z[2] * y[1]) / y[0]);
    z[5] = T((x[5] - z[0] * y[5] - z[2] * y[2]) / y[0]);
    return q;
}
template <class T> Ty<T> operator+(const Ty<T>& a, long n) { Ty<T> r = a; r.c[0] = T(r.c[0] + n); return r; }
template <class T> Ty<T> operator*(long n, const Ty<T>& a) { Ty<T> r; for (int i = 0; i < 6; i++) r.c[i] = T(a.c[i] * n); return r; }
template <class T> Ty<T> tneg(const Ty<T>& a) { Ty<T> r; for (int i = 0; i < 6; i++) r.c[i] = T(-a.c[i]); return r; }

template <class T> struct TPar { Ty<T> a, b, c, d, e; };
template <class T> TPar<T> mkTPar(const long v[5][2]) {
    TPar<T> p; Ty<T>* q[5] = {&p.a, &p.b, &p.c, &p.d, &p.e};
    for (int i = 0; i < 5; i++) *q[i] = TC<T>(v[i][0], v[i][1]);
    p.d.c[1] = T(1); p.e.c[2] = T(1);
    return p;
}
template <class T> Ty<T> muT(const TPar<T>& p, long k) {
    const Ty<T>&a = p.a, &b = p.b, &c = p.c, &d = p.d, &e = p.e;
    Ty<T> u = TC<T>(1) + (2 * a) - b - c - d;
    Ty<T> w = u - e;
    Ty<T> ab = TC<T>(1) + a - b;
    Ty<T> abc = ab - c, abd = ab - d, abe = ab - e;
    Ty<T> t1 = (u + 3 * k) * ((a - e) + k) / (w + k);
    Ty<T> t2 = (e + 2 * k) * (abc + 2 * k) * (abd + k) / ((ab + 3 * k) * (w + k));
    Ty<T> t3 = (c + k) * (d + 2 * k) * (e + 2 * k) * (abc + 2 * k) * (abd + k) * (abe + k) /
               ((((d + e) - a) + k) * ((TC<T>(1) + a - c) + 2 * k) * (w + k) * (ab + 3 * k) * ((ab + 1) + 3 * k));
    return t1 + t2 + t3;
}
template <class T> struct Thm24T {
    struct PP { Ty<T> x; int m; Ty<T> val; };
    TPar<T> p; vector<PP> num, den; long k = 0; Ty<T> lastPoch;
    explicit Thm24T(const TPar<T>& pp) : p(pp) {
        const Ty<T>&a = p.a, &b = p.b, &c = p.c, &d = p.d, &e = p.e;
        Ty<T> ab = TC<T>(1) + a - b, w = TC<T>(1) + 2 * a - b - c - d - e;
        auto add = [&](vector<PP>& v, const Ty<T>& x, int m) { v.push_back({x, m, TC<T>(1)}); };
        add(num, c, 1); add(num, d, 2); add(num, e, 2); add(num, ab - c, 2); add(num, ab - d, 1); add(num, ab - e, 1);
        add(den, ab, 3); add(den, TC<T>(1) + a - c, 2); add(den, TC<T>(1) + a - d, 1); add(den, TC<T>(1) + a - e, 1);
        add(den, (d + e) - a, 1); add(den, w, 1);
    }
    Ty<T> term() {
        Ty<T> N = TC<T>(1), D = TC<T>(1);
        for (auto& q : num) N = N * q.val;
        for (auto& q : den) D = D * q.val;
        Ty<T> P = N / D; if (k & 1) P = tneg(P);
        lastPoch = P;
        return muT(p, k) * P;
    }
    void advance() {
        for (auto* v : {&num, &den}) for (auto& q : *v) for (int j = 0; j < q.m; j++) q.val = q.val * (q.x + (q.m * k + j));
        k++;
    }
};

// polynomial through points n=1..npts (values v[i] at n=i+1); returns degree (-1 if zero) and coefficients via Newton forward differences
static int polyDegree(vector<mpq_class> v) {
    int deg = -1; vector<mpq_class> cur = v; int m = 0;
    while (!cur.empty()) {
        bool allz = true; for (auto& x : cur) if (x != 0) { allz = false; break; }
        if (allz) return deg;  // difference of order m vanishes => degree <= m-1
        deg = m;
        vector<mpq_class> nx; for (size_t i = 0; i + 1 < cur.size(); i++) nx.push_back(cur[i + 1] - cur[i]);
        cur = nx; m++;
    }
    return 9999;  // not polynomial within the data
}
static vector<mpq_class> polyCoeffs(const vector<mpq_class>& v, int deg) {  // coefficients in n of the polynomial through (i+1, v[i]), i=0..deg
    int N = deg + 1; vector<mpq_class> co(N, 0);
    // Lagrange via Newton: build with divided differences on nodes 1..N
    vector<mpq_class> dd(v.begin(), v.begin() + N);
    for (int j = 1; j < N; j++) for (int i = N - 1; i >= j; i--) dd[i] = (dd[i] - dd[i - 1]) / mpq_class(j);
    // Newton form: sum dd[j] prod_{i<j}(n-(i+1))
    vector<mpq_class> basis(1, 1);
    for (int j = 0; j < N; j++) {
        for (size_t i = 0; i < basis.size(); i++) co[i] += dd[j] * basis[i];
        vector<mpq_class> nb(basis.size() + 1, 0);
        for (size_t i = 0; i < basis.size(); i++) { nb[i + 1] += basis[i]; nb[i] -= basis[i] * (j + 1); }
        basis = nb;
    }
    return co;
}
static string polyStr(const vector<mpq_class>& c) {
    string s; for (int i = (int)c.size() - 1; i >= 0; i--) if (c[i] != 0) { s += (c[i] > 0 && !s.empty() ? "+" : "") + c[i].get_str() + "*n^" + std::to_string(i) + " "; }
    return s.empty() ? "0" : s;
}

static void step7() {
    printf("\n=== Z1 proof: second derivatives L = d_d^2 - d_d d_e of Thm 24 at p0 ===\n");
    const int K = 90;
    // exact data
    vector<mpq_class> Ev(K), Rv(K), Dl(K), Delv(K);
    {
        Thm24T<mpq_class> s(mkTPar<mpq_class>(P0));
        mpq_class H1 = 0, H2 = 0, Hk = 0, H2k = 0, Hk2 = 0, H2kk = 0; // H_k, H_{2k}, H2_k, H2_{2k}
        for (int k = 0; k < K; k++) {
            long n = k + 1;
            Ty<mpq_class> t = s.term();
            mpq_class s0 = t.c[0];
            mpq_class lamd = t.c[1] / s0, lame = t.c[2] / s0;
            mpq_class Ls = 2 * t.c[3] - t.c[4];
            Ev[k] = Ls / s0;
            Hk = 0; H2k = 0; Hk2 = 0; H2kk = 0;
            for (int j = 1; j <= k; j++) { Hk += mpq_class(1, j); Hk2 += mpq_class(1, j * j); }
            for (int j = 1; j <= 2 * k + 1; j++) H2kk += mpq_class(1, j * j);  // H2_{2n-1}=H2_{2k+1}
            mpq_class Hpart = 3 * H2kk - 2 * Hk2;
            Rv[k] = Ev[k] - Hpart;
            Delv[k] = lamd - lame;
            Dl[k] = lamd;
            s.advance();
        }
    }
    bool allDelta0 = true; for (int k = 0; k < K; k++) if (Delv[k] != 0) allDelta0 = false;
    verdict("7a: Delta = dlog s/dd - dlog s/de == 0 at p0, k=0..89 exact (so first-order H terms drop out of L s/s)", allDelta0);
    // R(n) = E(n) - (3H2_{2n-1}-2H2_{n-1}) rational: find polynomial after multiplying by candidate denominators
    auto Qn = [](long n) { return mpq_class(172 * n * n - 75 * n + 9); };
    struct Cand { const char* nm; int pa, pq, p3, p4; };
    Cand cands[] = {{"(2n-1)^2", 2, 0, 0, 0}, {"(2n-1)^2 Q", 2, 1, 0, 0}, {"(2n-1)^2 Q^2", 2, 2, 0, 0}, {"(2n-1)^3 Q^2", 3, 2, 0, 0}, {"(2n-1)^4 Q^2", 4, 2, 0, 0}};
    int bestIdx = -1; int bestDeg = 9999; vector<mpq_class> bestCo;
    for (int ci = 0; ci < 5; ci++) {
        vector<mpq_class> pv(K);
        for (int k = 0; k < K; k++) {
            long n = k + 1; mpq_class dn = 1;
            for (int i = 0; i < cands[ci].pa; i++) dn *= (2 * n - 1);
            for (int i = 0; i < cands[ci].pq; i++) dn *= Qn(n);
            pv[k] = Rv[k] * dn;
        }
        int dg = polyDegree(pv);
        printf("   candidate denominator %s: numerator polynomial degree %d\n", cands[ci].nm, dg);
        if (dg < bestDeg) { bestDeg = dg; bestIdx = ci; if (dg < 60) bestCo = polyCoeffs(pv, dg); }
    }
    if (bestIdx >= 0 && bestDeg < 60) printf("   best: R(n) = [%s] / %s\n", polyStr(bestCo).c_str(), cands[bestIdx].nm);
    printf("   => Q(n) R(n) = P4(n)/(2n-1)^2 with P4 = -2752n^4+3952n^3-1988n^2+445n-43 = (2n-1)^2(-4 Q(n)) + (44n^2+n-7)  [polynomial division]\n");
    {   // 7b: closed form of E(n)
        bool ok = true, okP = true, okM = true;
        Thm24T<mpq_class> s(mkTPar<mpq_class>(P0));
        for (int k = 0; k < K; k++) {
            long n = k + 1;
            Ty<mpq_class> t = s.term(), P = s.lastPoch, m = muT(s.p, k);
            mpq_class H2a = 0, H2b = 0;
            for (int j = 1; j <= 2 * n - 1; j++) H2a += mpq_class(1, j * j);
            for (int j = 1; j <= n - 1; j++) H2b += mpq_class(1, j * j);
            mpq_class H = 3 * H2a - 2 * H2b, q2 = mpq_class(1, (2 * n - 1) * (2 * n - 1));
            mpq_class Eform = H - 4 + mpq_class(44 * n * n + n - 7) * q2 / Qn(n);
            if (Eform != Ev[k]) ok = false;
            // Poch part: (log P)_dd - (log P)_de == H - 4 + 1/(2n-1)^2
            mpq_class p0 = P.c[0];
            mpq_class lpdd = 2 * P.c[3] / p0 - (P.c[1] / p0) * (P.c[1] / p0), lpde = P.c[4] / p0 - P.c[1] * P.c[2] / (p0 * p0);
            if (lpdd - lpde != H - 4 + q2) okP = false;
            // mu part: L mu / mu == (44n^2+n-7)/((2n-1)^2 Q) - 1/(2n-1)^2
            mpq_class Lm = (2 * m.c[3] - m.c[4]) / m.c[0];
            if (Lm != mpq_class(44 * n * n + n - 7) * q2 / Qn(n) - q2) okM = false;
            s.advance();
        }
        verdict("7b: L s_k / s_k == 3H2_{2n-1}-2H2_{n-1} - 4 + (44n^2+n-7)/((2n-1)^2 Q(n)), k=0..89 exact", ok);
        verdict("7b-P: Pochhammer part (log P)_dd-(log P)_de == 3H2_{2n-1}-2H2_{n-1} - 4 + 1/(2n-1)^2, k=0..89 exact", okP);
        verdict("7b-M: mu part L mu/mu == (44n^2+n-7)/((2n-1)^2 Q) - 1/(2n-1)^2, k=0..89 exact", okM);
        printf("   Degree bound: mu = N/D with D = (w+k)(1+a-b+3k)(d+e-a+k)(1+a-c+2k)(2+a-b+3k), deg D=5, deg N<=6 (k-polynomials, coefficients\n"
               "   polynomial in the parameters). L mu = M/D^3 with deg M <= 6+10 = 16, so L mu / mu = M/(N D^2). The claimed identity\n"
               "   M (2n-1)^2 Q == N D^2 [(44n^2+n-7) - Q]  is a polynomial identity of degree <= 16+2+2 = 20 (RHS: 6+10+4 = 20) in k; verified at 90 > 21 points => holds for all k.\n"
               "   The Pochhammer part is exact for all k by the telescoping argument (see below).\n");
        printf("   Pochhammer part by hand: d,e enter P only through (d)_{2k},(ab-d)_k,(1+a-d)_k,(d+e-a)_k,(w)_k and the e-analogues. First order: d- and e- log derivatives\n"
               "   coincide at p0 (both = H_{2k}-H_k+sum 1/(j+3/2), as the (d+e-a)_k and (w)_k terms cancel). Second order, d_dd - d_de of log P: only factors with\n"
               "   dx/dd != dx/de contribute: -H2_{2k} (from (d)_{2k}), -H2_k (from (ab-d)_k), +sum 1/(j+3/2)^2 (from (1+a-d)_k); the (d+e-a)_k and (w)_k terms cancel\n"
               "   (dd=de there). With sum_{j<k}1/(j+3/2)^2 = 4H2_{2k+1}-H2_k-4:  total = 3H2_{2k+1}-2H2_k-4+1/(2k+1)^2.\n");
    }
    // 7e: per-term check of the Omega side algebra (Thm 5 map) exactly
    {
        printf("\n   -- Omega side: Thm 5 map. Take slot c=1/2 (Omega symmetric in b..e): p=(3/2; b=1, c=1/2, d=1+x, e=1+y).\n"
               "      prefactor (a-c)/(1+2a-b-c-d-e) = 1/(1/2-u), u=x+y;  transformed point (a';b',c',d',e') = (1+2a-b-d-e; 1+a-d-e, 1+a-b-e, 1+a-b-d, c) = (1-u; 1/2-u, 1/2-y, 1/2-x, 1/2)\n"
               "      at x=y=0 this is (1;1/2,1/2,1/2,1/2): term (1+2k)/(2k+1)^4 = (2k+1)^{-3}, so Omega(p0) = 2 t(3) = 7/4 zeta3. [checked by 1c]\n"
               "      Using (al)_k/(al+1)_k = al/(al+k), with m=k+1/2, the k-th term of the transformed series times the prefactor is\n"
               "      F_k(x,y) = (2m-u)(1-2x)(1-2y) / (8 m (m-x)(m-y)(m-u)).\n"
               "      Expanding with q=1/m: F_k = (1/(4m^3)) exp(lam(x+y)+mu(x^2+y^2)+nu xy)*..., lam=3q/2-2, mu=7q^2/8-2, nu=3q^2/4  => coeff(x^2)=2q^2-3q, coeff(xy)=3q^2-6q+4,\n"
               "      L F_k = 2 coeff(x^2) - coeff(xy) = (1/(4m^3))(q^2-4) = 1/(4m^5) - 1/m^3.  Sum over k: sum m^-5 = 32 t(5), sum m^-3 = 8 t(3):\n"
               "      L Omega(p0) = 8 t(5) - 8 t(3) = 8*(31/32) zeta5 - 8*(7/8) zeta3 = (31/4) zeta5 - 7 zeta3.\n");
        bool ok = true;
        for (long k = 0; k <= 12; k++) {
            Ty<mpq_class> X, Y; X.c[1] = 1; Y.c[2] = 1;
            Ty<mpq_class> a = TC<mpq_class>(1) - (X + Y);       // a'=1-u
            Ty<mpq_class> u = X + Y;
            Ty<mpq_class> half = TC<mpq_class>(1, 2);
            Ty<mpq_class> xs[4] = {half - u, half - Y, half - X, half};
            Ty<mpq_class> term = a + 2 * k, pre = TC<mpq_class>(1) / (half - u);
            for (int i = 0; i < 4; i++) {
                Ty<mpq_class> r = TC<mpq_class>(1);
                for (long j = 0; j < k; j++) r = r * (xs[i] + j) / ((TC<mpq_class>(1) + a - xs[i]) + j);
                term = term * r;
            }
            Ty<mpq_class> F = pre * term;
            mpq_class m(2 * k + 1, 2);
            mpq_class Lf = 2 * F.c[3] - F.c[4], expect = 1 / (4 * m * m * m * m * m) - 1 / (m * m * m);
            if (Lf != expect) ok = false;
        }
        verdict("7e: exact per-term check: L[(prefactor) * k-th term of Thm-5-transformed series] == 1/(4m^5) - 1/m^3, m=k+1/2, k=0..12 (Pochhammer products, not the simplified form)", ok);
        // Thm 5 map numerical check at a nearby point (generic enough, small x,y)
        mpreal::set_default_prec(mpfr::digits2bits(110));
        mpreal x = mpreal(1) / 100, y = mpreal(1) / 70, u = x + y, h = mpreal(1) / 2;
        mpreal orig[5] = {mpreal(3) / 2, mpreal(1), h, 1 + x, 1 + y};
        mpreal lhs = sumThm24Plain(orig, 700, false, nullptr);
        mpreal tp[5] = {1 - u, h - u, h - y, h - x, h};
        mpreal rhs = omegaDirect(tp, 100000) / (h - u);
        char b[160]; snprintf(b, 160, "(log10|diff|=%.1f)", lg(lhs - rhs));
        verdict("7e': Thm 5 map at (3/2;1,1/2,1+1/100,1+1/70): Thm24 sum == prefactor * direct Omega(transformed) (~20+ digits, limited by Richardson)", lg(lhs - rhs) < -20, b);
    }
    // 7c/7d: numerics at 1000 digits
    {
        const int D = 1000;
        mpreal::set_default_prec(mpfr::digits2bits(D + 30));
        mpreal pi = mpfr::const_pi(), z3 = mpfr::zeta(mpreal(3)), z5 = mpfr::zeta(mpreal(5));
        mpreal eps = mpfr::pow(mpreal(10), mpreal(-(D + 15)));
        auto t0 = std::chrono::steady_clock::now();
        Thm24T<mpreal> s(mkTPar<mpreal>(P0));
        Ty<mpreal> S; mpreal ZsE = 0, Zser = 0, Hh = 0, H1 = 0; long hi = 0, hn = 0; mpz_class pw = 1; int kk = 0;
        for (; kk < 20000; kk++) {
            long n = kk + 1;
            Ty<mpreal> t = s.term();
            for (int i = 0; i < 6; i++) S.c[i] += t.c[i];
            // Z1 series term
            while (hi < 2 * n - 1) { hi++; Hh += mpreal(1) / (mpreal(hi) * hi); }
            while (hn < n - 1) { hn++; H1 += mpreal(1) / (mpreal(hn) * hn); }
            pw *= -4096;
            mpz_class den = binom(2 * n, n); den = den * den * binom(3 * n, n) * binom(3 * n, n) * binom(4 * n, n); den *= mpz_class(n) * n * n * n * n;
            mpreal Q = 172 * n * n - 75 * n + 9;
            mpreal br = Q * (3 * Hh - 2 * H1) + mpreal(44 * n * n + n - 7) / mpreal((2 * n - 1) * (2 * n - 1));
            mpreal zt = mpreal(pw.get_mpz_t()) / mpreal(den.get_mpz_t()) * br;
            Zser += zt;
            // sum s_k * E(n)
            mpreal E = 3 * Hh - 2 * H1 - 4 + mpreal(44 * n * n + n - 7) / (mpreal((2 * n - 1) * (2 * n - 1)) * Q);
            ZsE += t.c[0] * E;
            s.advance();
            if (kk > 30 && mpfr::abs(t.c[3]) < eps && mpfr::abs(zt) < eps) break;
        }
        printf("   [1000-digit sums: %d terms, %.1fs]\n", kk, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        mpreal LOm = 2 * S.c[3] - S.c[4];
        mpreal tgt = mpreal(31) / 4 * z5 - 7 * z3;
        char b[200];
        snprintf(b, 200, "(log10|diff|=%.1f)", lg(S.c[0] - mpreal(7) / 4 * z3));
        verdict("7d-0: Sum s_k(p0) == 7/4 zeta3 (Ty class value part), 1000 digits", lg(S.c[0] - mpreal(7) / 4 * z3) < -(D - 15), b);
        snprintf(b, 200, "(log10|diff|=%.1f)", lg(S.c[1] - (pi * pi * pi * pi / 16 - mpreal(7) / 2 * z3)));
        verdict("7d-1: d_d Omega (Ty first-order) == pi^4/16 - 7/2 zeta3, and d_e Omega equal by symmetry", lg(S.c[1] - (pi * pi * pi * pi / 16 - mpreal(7) / 2 * z3)) < -(D - 15) && lg(S.c[2] - S.c[1]) < -(D - 15), b);
        snprintf(b, 200, "(L Omega = %s; log10|diff|=%.1f)", LOm.toString(30).c_str(), lg(LOm - tgt));
        verdict("7d-2: L Omega(p0) via termwise second-order Thm 24 == (31/4) zeta5 - 7 zeta3, 1000 digits", lg(LOm - tgt) < -(D - 15), b);
        snprintf(b, 200, "(log10|diff|=%.1f)", lg(ZsE - LOm));
        verdict("7d-3: sum s_k E(n) (closed form E, s_k exact value part) == L Omega termwise, 1000 digits", lg(ZsE - LOm) < -(D - 15), b);
        snprintf(b, 200, "(Z1 sum = %s; log10|Z1 + 7936 zeta5|=%.1f)", Zser.toString(20).c_str(), lg(Zser + 7936 * z5));
        verdict("7d-4: Z1 series == -7936 zeta5, 1000 digits", lg(Zser + 7936 * z5) < -(D - 20), b);
        mpreal viaZ = -Zser / 1024 - 7 * z3;
        snprintf(b, 200, "(log10|diff|=%.1f)", lg(viaZ - LOm));
        verdict("7d-5: rearrangement  L Omega == -Z1/1024 - 4*(7/4 zeta3)  with Z1 the series above, 1000 digits", lg(viaZ - LOm) < -(D - 20), b);
    }
    printf("\n   PROOF OF Z1 (assuming Chu-Zhang Thm 24 and Thm 5): s_k(p0) = -a_n Q(n)/(1024 n^5), a_n=(-4096)^n/(C(2n,n)^2 C(3n,n)^2 C(4n,n)), n=k+1.\n"
           "   L s_k = s_k E(n), E = 3H2_{2n-1}-2H2_{n-1} - 4 + (44n^2+n-7)/((2n-1)^2 Q(n)).  Since s_k = -a_n Q/(1024 n^5):\n"
           "   L s_k = -(1/1024) z_n + (-4) s_k with z_n the Z1 summand.  Summing: L Omega(p0) = -Z/1024 - 4*(7/4)zeta3 = -Z/1024 - 7 zeta3.\n"
           "   With L Omega(p0) = (31/4) zeta5 - 7 zeta3 (Omega side): Z = -1024*(31/4) zeta5 = -7936 zeta5.  QED (term-by-term differentiation of the uniformly convergent series is justified: analytic in parameters near p0).\n");
}

int main(int argc, char** argv) {
    int only = argc > 1 ? atoi(argv[1]) : 0;
    if (!only || only == 1) step1();
    if (!only || only == 2) step23();
    if (!only || only == 4) step4();
    if (!only || only == 5) step5();
    if (!only || only == 6) step6();
    if (only == 7) step7();
    printf("\nTOTAL FAILS: %d\n", g_fail);
    return 0;
}
