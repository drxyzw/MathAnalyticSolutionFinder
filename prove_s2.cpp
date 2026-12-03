// prove_s2.cpp : WZ-certificate proof of series S2 (pi^4) by order-1 (delta-derivative) WZ pair of Au's Example IX family
// Build: g++ -O2 -std=c++17 prove_s2.cpp -o prove_s2 -lmpfr -lgmpxx -lgmp
// Run:   ./prove_s2 > results/proof_s2_check.txt     (certificates are written to results/proof_s2_certificate.txt)
#include <mpreal.h>
#include <gmpxx.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <functional>
using mpfr::mpreal;
using std::vector;
typedef mpq_class Q;

static int g_fail = 0;
static void verdict(const char* name, bool ok, const char* extra = "") {
    printf("[%s] %s %s\n", ok ? "PASS" : "FAIL", name, extra);
    if (!ok) g_fail++;
    fflush(stdout);
}

// ---------- exact ratios of F0 (delta=0) ----------
// F0(n,k) = (-4)^n (2k+3n+3/2) G(n+1)^2 G(2n+1) G(2k+n+1) G(k+2n+1)^2 G(n+1) / [G(n+1/2)^2 G(k+n+3/2)^2 G(2k+5n+3)]  (G = Gamma)
static Q rk_(const Q& n, const Q& k) {   // F0(n,k+1)/F0(n,k)
    Q num = (2*k+3*n+Q(7,2)) * (2*k+n+1)*(2*k+n+2) * (k+2*n+1)*(k+2*n+1);
    Q den = (2*k+3*n+Q(3,2)) * (k+n+Q(3,2))*(k+n+Q(3,2)) * (2*k+5*n+3)*(2*k+5*n+4);
    return num/den;
}
static Q rn_(const Q& n, const Q& k) {   // F0(n+1,k)/F0(n,k)
    Q num = Q(-4)*(2*k+3*n+Q(9,2))*(n+1)*(2*n+1)*(2*n+2)*(2*k+n+1)*((k+2*n+1)*(k+2*n+2))*((k+2*n+1)*(k+2*n+2))*(n+1);
    Q den = (2*k+3*n+Q(3,2))*(n+Q(1,2))*(n+Q(1,2))*(k+n+Q(3,2))*(k+n+Q(3,2))
            *(2*k+5*n+3)*(2*k+5*n+4)*(2*k+5*n+5)*(2*k+5*n+6)*(2*k+5*n+7);
    return num/den;
}
// Lambda differences (Lambda = log4 + psi(k+2n+1)+psi(k+n+3/2)-2psi(n+1))
static Q dnL_(const Q& n, const Q& k) { return 1/(k+2*n+1) + 1/(k+2*n+2) + 1/(k+n+Q(3,2)) - Q(2)/(n+1); }
static Q dkL_(const Q& n, const Q& k) { return 1/(k+2*n+1) + 1/(k+n+Q(3,2)); }
// f(n,k) = F0(n,k)/F0(0,0), F0(0,0)=3/pi^2
static Q f_(int n, int k) {
    Q v = 1;
    for (int i = 0; i < n; i++) v *= rn_(i, 0);
    for (int j = 0; j < k; j++) v *= rk_(n, j);
    return v;
}

// ---------- ansatz R = P(n,k)/D(n,k), P = sum c_ij n^i k^j ----------
typedef std::function<Q(const Q&, const Q&)> Fn2;
static Q ipow(const Q& x, int e) { Q r = 1; for (int i = 0; i < e; i++) r *= x; return r; }

// exact gaussian elimination: solve A x = b (rows may be redundant). returns false if inconsistent. free vars = 0.
static bool solveQ(vector<vector<Q>> A, vector<Q> b, vector<Q>& x, int& rank) {
    int m = A.size(), n = A[0].size();
    vector<int> piv;
    int r = 0;
    for (int c = 0; c < n && r < m; c++) {
        int p = -1;
        for (int i = r; i < m; i++) if (A[i][c] != 0) { p = i; break; }
        if (p < 0) continue;
        std::swap(A[p], A[r]); std::swap(b[p], b[r]);
        Q inv = 1/A[r][c];
        for (int j = c; j < n; j++) A[r][j] *= inv;
        b[r] *= inv;
        for (int i = 0; i < m; i++) if (i != r && A[i][c] != 0) {
            Q f = A[i][c];
            for (int j = c; j < n; j++) A[i][j] -= f*A[r][j];
            b[i] -= f*b[r];
        }
        piv.push_back(c); r++;
    }
    rank = r;
    for (int i = r; i < m; i++) if (b[i] != 0) return false;
    x.assign(n, 0);
    for (int i = 0; i < r; i++) x[piv[i]] = b[i];
    return true;
}

struct Rat2 {   // P(n,k)/D(n,k)
    int Ni, Nj;
    vector<Q> c;   // c[i*(Nj+1)+j]
    Fn2 D;
    Q P(const Q& n, const Q& k) const {
        Q s = 0;
        for (int i = 0; i <= Ni; i++) for (int j = 0; j <= Nj; j++) {
            const Q& cc = c[i*(Nj+1)+j];
            if (cc != 0) s += cc*ipow(n,i)*ipow(k,j);
        }
        return s;
    }
    Q operator()(const Q& n, const Q& k) const { return P(n,k)/D(n,k); }
};

// solve  rk(n,k) R(n,k+1) - R(n,k) = rhs(n,k)   with R=P/D
static bool solveCert(int Ni, int Nj, Fn2 D, Fn2 rhs, int nMax, int kMax, Rat2& out, int& rank, int& nEq) {
    int nu = (Ni+1)*(Nj+1);
    vector<vector<Q>> A; vector<Q> b;
    for (int n = 0; n <= nMax; n++) for (int k = 0; k <= kMax; k++) {
        Q qn = n, qk = k;
        Q rk = rk_(qn, qk);
        Q d0 = D(qn, qk), d1 = D(qn, qk+1);
        vector<Q> row(nu);
        for (int i = 0; i <= Ni; i++) for (int j = 0; j <= Nj; j++)
            row[i*(Nj+1)+j] = rk*ipow(qn,i)*ipow(qk+1,j)/d1 - ipow(qn,i)*ipow(qk,j)/d0;
        A.push_back(row); b.push_back(rhs(qn, qk));
    }
    nEq = A.size();
    vector<Q> x;
    if (!solveQ(A, b, x, rank)) return false;
    out.Ni = Ni; out.Nj = Nj; out.c = x; out.D = D;
    return true;
}

static void printPoly(FILE* fp, const Rat2& R, const char* name) {
    fprintf(fp, "%s numerator P(n,k) = sum c_ij n^i k^j, nonzero coefficients:\n", name);
    for (int i = 0; i <= R.Ni; i++) for (int j = 0; j <= R.Nj; j++) {
        const Q& cc = R.c[i*(R.Nj+1)+j];
        if (cc != 0) fprintf(fp, "  n^%d k^%d : %s\n", i, j, cc.get_str().c_str());
    }
}

static Fn2 D0fn = [](const Q& n, const Q& k) -> Q {
    return (4*k+6*n+3)*(2*k+5*n+3)*(2*k+5*n+4)*(2*k+5*n+5)*(2*n+1)*(2*n+1);
};


// ---------- helpers ----------
static mpreal toMp(const Q& q) { mpreal x; mpfr_set_q(x.mpfr_ptr(), q.get_mpq_t(), MPFR_RNDN); return x; }
static int totalDegree(const Rat2& R) {
    int d = -1;
    for (int i = 0; i <= R.Ni; i++) for (int j = 0; j <= R.Nj; j++) if (R.c[i*(R.Nj+1)+j] != 0 && i+j > d) d = i+j;
    return d;
}
static Q aN(int N) {   // (-1024)^N / (C(2N,N)^2 C(3N,N) C(4N,N) C(5N,N))
    mpz_class b1, b2, b3, b4;
    mpz_bin_uiui(b1.get_mpz_t(), 2*N, N); mpz_bin_uiui(b2.get_mpz_t(), 3*N, N);
    mpz_bin_uiui(b3.get_mpz_t(), 4*N, N); mpz_bin_uiui(b4.get_mpz_t(), 5*N, N);
    mpz_class num = 1; for (int i = 0; i < N; i++) num *= -1024;
    mpz_class den = b1*b1*b2*b3*b4;
    Q r(num, den); r.canonicalize(); return r;
}
static Q Hq(int m) { Q h = 0; for (int i = 1; i <= m; i++) h += Q(1, i); return h; }

// Gauss elimination in mpreal (small dense), solves A x = b
static vector<mpreal> solveMp(vector<vector<mpreal>> A, vector<mpreal> b) {
    int n = b.size();
    for (int c = 0; c < n; c++) {
        int p = c;
        for (int i = c+1; i < n; i++) if (mpfr::abs(A[i][c]) > mpfr::abs(A[p][c])) p = i;
        std::swap(A[p], A[c]); std::swap(b[p], b[c]);
        for (int i = c+1; i < n; i++) {
            mpreal f = A[i][c]/A[c][c];
            for (int j = c; j < n; j++) A[i][j] -= f*A[c][j];
            b[i] -= f*b[c];
        }
    }
    vector<mpreal> x(n);
    for (int i = n-1; i >= 0; i--) {
        mpreal s = b[i];
        for (int j = i+1; j < n; j++) s -= A[i][j]*x[j];
        x[i] = s/A[i][i];
    }
    return x;
}

// fit S_N = S + sum_{j=1..J} N^-j (a_j + b_j log N) at N = N0*i; returns S
static mpreal richardsonLog(const vector<mpreal>& partial /*partial[N] = sum_{k<N}*/, int J, int N0) {
    int m = 2*J + 1;
    vector<vector<mpreal>> A(m, vector<mpreal>(m)); vector<mpreal> b(m);
    for (int i = 0; i < m; i++) {
        int N = N0*(i+1);
        mpreal Nn = N, L = mpfr::log(Nn);
        A[i][0] = 1;
        for (int j = 1; j <= J; j++) {
            mpreal p = mpfr::pow(Nn, -j);
            A[i][2*j-1] = p; A[i][2*j] = p*L;
        }
        b[i] = partial[N];
    }
    return solveMp(A, b)[0];
}

static void writeCert(const char* fn, const Rat2& R0, const Rat2& R1) {
    FILE* fp = fopen(fn, "w");
    fprintf(fp, "WZ certificates for F0(n,k) = (-4)^n (2k+3n+3/2) G(n+1)^3 G(2n+1) G(2k+n+1) G(k+2n+1)^2 / [G(n+1/2)^2 G(k+n+3/2)^2 G(2k+5n+3)]\n");
    fprintf(fp, "(G = Gamma).  G0(n,k) = R0(n,k) F0(n,k),  Gamma(n,k) = F0(n,k) (R1(n,k) + R0(n,k) Lambda(n,k)),\n");
    fprintf(fp, "Lambda(n,k) = log4 + psi(k+2n+1) + psi(k+n+3/2) - 2 psi(n+1).\n");
    fprintf(fp, "R0 = P0(n,k)/D(n,k),  R1 = P1(n,k)/D(n,k),  D(n,k) = (4k+6n+3)(2k+5n+3)(2k+5n+4)(2k+5n+5)(2n+1)^2.\n");
    printPoly(fp, R0, "P0"); printPoly(fp, R1, "P1");
    fclose(fp);
}

int main(int argc, char** argv) {
    const char* certFile = "results/proof_s2_certificate.txt";
    bool full = true;
    int Ni = 8, Nj = 8, N1 = 10;
    // ---------------- Step 0 ----------------
    int nu = (Ni+1)*(Nj+1);
    int pts = 1; while (pts*pts < nu + 20) pts++;
    printf("== Step 0: order-0 certificate R0 = P0/D, ansatz deg_n<=%d deg_k<=%d (%d unknowns), fit on grid n,k=0..%d\n", Ni, Nj, nu, pts);
    Rat2 R0; int rank, nEq;
    bool ok = solveCert(Ni, Nj, D0fn, [](const Q& n, const Q& k) -> Q { return rn_(n,k) - 1; }, pts, pts, R0, rank, nEq);
    printf("equations %d, rank %d, solved=%d, total degree of P0 = %d\n", nEq, rank, (int)ok, ok ? totalDegree(R0) : -1);
    verdict("Step 0: order-0 certificate exists (rational, denominator D)", ok);
    if (!ok) return 1;
    // ---------------- Step 1 ----------------
    Fn2 rhs1 = [&](const Q& n, const Q& k) -> Q { return rn_(n,k)*dnL_(n,k) - rk_(n,k)*R0(n,k+1)*dkL_(n,k); };
    Rat2 R1; int rank1, nEq1;
    int nu1 = (N1+1)*(N1+1); int p1 = 1; while (p1*p1 < nu1+20) p1++;
    printf("== Step 1: order-1 certificate R1 = P1/D, ansatz deg_n,deg_k<=%d (%d unknowns), fit on grid 0..%d\n", N1, nu1, p1);
    bool ok1 = solveCert(N1, N1, D0fn, rhs1, p1, p1, R1, rank1, nEq1);
    printf("equations %d, rank %d, solved=%d, total degree of P1 = %d\n", nEq1, rank1, (int)ok1, ok1 ? totalDegree(R1) : -1);
    verdict("Step 1: order-1 certificate exists (same denominator D)", ok1);
    if (!ok1) return 1;
    writeCert(certFile, R0, R1);
    printf("certificates written to %s\n", certFile);

    // ---------------- Step (c): exact rational-function identities ----------------
    {
        int dP0 = totalDegree(R0), dP1 = totalDegree(R1);
        // Cden = a b c^2 e3 e4 e5 e6 e7 f (degree 11); identity 0: E0*Cden is a polynomial of total degree <= max(5+dP0+0, ...) -> computed below
        auto Cden = [](const Q& n, const Q& k) -> Q {
            Q a = 4*k+6*n+3, b = 4*k+6*n+7, c = 2*k+2*n+3;
            Q e3 = 2*k+5*n+3, e4 = 2*k+5*n+4, e5 = 2*k+5*n+5, e6 = 2*k+5*n+6, e7 = 2*k+5*n+7, f = (2*n+1)*(2*n+1);
            return a*b*c*c*e3*e4*e5*e6*e7*f;
        };
        auto Cden1 = [&](const Q& n, const Q& k) -> Q {
            return Cden(n,k)*(2*k+2*n+3)*(k+2*n+1)*(k+2*n+2)*(n+1);
        };
        // degree bounds: term N/Dn contributes deg N + deg(Cden) - deg(Dn)
        int b0 = std::max(5 + dP0 + 11 - 11, std::max(dP0 + 11 - 6, 10 + 11 - 10));
        int b1 = std::max(std::max(5 + dP1 + 15 - 11, dP1 + 15 - 6), std::max(10 + 3 + 15 - 14, 5 + dP0 + 1 + 15 - 13));
        int G0 = b0 + 4, G1 = b1 + 4;
        bool id0 = true, id1 = true;
        for (int n = 0; n <= G0; n++) for (int k = 0; k <= G0; k++) {
            Q qn = n, qk = k;
            Q E = rk_(qn,qk)*R0(qn,qk+1) - R0(qn,qk) - (rn_(qn,qk) - 1);
            if (E*Cden(qn,qk) != 0) id0 = false;
        }
        for (int n = 0; n <= G1; n++) for (int k = 0; k <= G1; k++) {
            Q qn = n, qk = k;
            Q E = rk_(qn,qk)*R1(qn,qk+1) - R1(qn,qk) - rhs1(qn,qk);
            if (E*Cden1(qn,qk) != 0) id1 = false;
        }
        char buf[200];
        snprintf(buf, sizeof buf, "(identity 0: E0*Cden polynomial of degree <= %d in each of n,k; grid %dx%d > degree+1)", b0, G0+1, G0+1);
        verdict("Step (c0): rk R0(k+1) - R0 = rn - 1 as rational-function identity", id0, buf);
        snprintf(buf, sizeof buf, "(identity 1: E1*Cden1 polynomial of degree <= %d in each of n,k; grid %dx%d > degree+1)", b1, G1+1, G1+1);
        verdict("Step (c1): rk R1(k+1) - R1 = rn dnLambda - rk R0(k+1) dkLambda as rational-function identity", id1, buf);
    }

    // ---------------- Acceptance (a),(b) ----------------
    Q kappa = 0; bool aOK = true;
    for (int N = 1; N <= 20; N++) {
        Q G = R0(N-1, 0) * f_(N-1, 0);   // G0(N-1,0)/F0(0,0)
        Q ref = aN(N) * (483*N*N - 245*N + 30) / Q(mpz_class(N)*N*N*N*N);
        Q ratio = G/ref; ratio.canonicalize();
        if (N == 1) kappa = ratio; else if (ratio != kappa) aOK = false;
    }
    printf("kappa' (G0(n-1,0) = F0(0,0) kappa' a_n (483n^2-245n+30)/n^5) = %s\n", kappa.get_str().c_str());
    verdict("Acceptance (a): G0(n-1,0) proportional to a_n(483n^2-245n+30)/n^5, n=1..20", aOK);
    bool bOK = true;
    for (int N = 1; N <= 30; N++) {
        Q lhs = R1(N-1,0)/R0(N-1,0);
        Q rhs = Q(4*N*(69*N-11)) / Q((2*N-1)*(483*N*N-245*N+30)); rhs.canonicalize(); lhs.canonicalize();
        if (lhs != rhs) bOK = false;
    }
    verdict("Acceptance (b): R1/R0 (n-1,0) = 4n(69n-11)/((2n-1)(483n^2-245n+30)), n=1..30 (poly identity of degree <= 10)", bOK);
    bool lamOK = true;   // Lambda(n,0) = 3(H_2n - H_n) + 2/(2n+1): check via differences dnL(n,0) and Lambda(0,0)=2
    {
        Q L = 2;
        for (int n = 0; n < 40; n++) {
            Q expect = 3*(Hq(2*n) - Hq(n)) + Q(2, 2*n+1);
            if (L != expect) lamOK = false;
            L += dnL_(n, 0);
        }
    }
    verdict("Lambda(n,0) = 3(H_2n - H_n) + 2/(2n+1) (from Lambda(0,0)=2 and dnLambda), n<40", lamOK);

    // ---------------- Numerics at 500 digits ----------------
    int digits = 500;
    mpreal::set_default_prec(mpfr::digits2bits(digits + 20));
    mpreal pi = mpfr::const_pi();
    mpreal S2 = 0, base = 0, Gsum = 0, G0sum = 0;
    {
        Q fn = 1;   // f(n,0)
        for (int N = 1; N <= 520; N++) {
            int n = N-1;
            Q a = aN(N);
            Q cb = 483*N*N - 245*N + 30;
            Q Nn5 = Q(mpz_class(N)*N*N*N*N);
            Q Hd = Hq(2*N-1) - Hq(N-1);
            Q t2 = a*(cb*Hd - Q(69*N*N-67*N+10, 2*N-1))/Nn5;
            S2 += toMp(t2);
            base += toMp(a*cb/Nn5);
            // Gamma(n,0)/F0(0,0) = f(n,0)(R1 + R0 Lambda)(n,0)
            Q Lam = 3*(Hq(2*n)-Hq(n)) + Q(2, 2*n+1);
            Q Gm = fn*(R1(n,0) + R0(n,0)*Lam);
            Gsum += toMp(Gm);
            G0sum += toMp(fn*R0(n,0));
            fn *= rn_(n, 0);
        }
    }
    mpreal zeta3 = mpfr::zeta(mpreal(3));
    mpreal kapM = toMp(kappa);
    mpreal d1 = mpfr::abs(S2 + mpreal(32)/3*mpfr::pow(pi,4));
    mpreal d2 = mpfr::abs(base + 896*zeta3);
    mpreal d3 = mpfr::abs(Gsum - (-32*kapM*mpfr::pow(pi,4)));
    mpreal d4 = mpfr::abs(G0sum - (-896*kapM*zeta3));
    printf("== Numerics (%d digits, 520 terms)\n", digits);
    printf("|S2 + 32/3 pi^4| = %s\n", d1.toString("%.3Re").c_str());
    printf("|base + 896 zeta(3)| = %s\n", d2.toString("%.3Re").c_str());
    printf("|sum_n Gamma(n,0)/F0(0,0) + 32 kappa' pi^4| = %s\n", d3.toString("%.3Re").c_str());
    printf("|sum_n G0(n,0)/F0(0,0) + 896 kappa' zeta(3)| = %s\n", d4.toString("%.3Re").c_str());
    verdict("S2 = -(32/3) pi^4 at 500 digits", d1 < mpfr::pow(mpreal(10), -480));
    verdict("base = -896 zeta(3) at 500 digits", d2 < mpfr::pow(mpreal(10), -480));
    verdict("sum_n Gamma(n,0) = -32 kappa' pi^4 F0(0,0) (assembled from R0,R1, no S2 formula used) at 500 digits", d3 < mpfr::pow(mpreal(10), -480));
    verdict("sum_n G0(n,0) = -896 kappa' zeta(3) F0(0,0) at 500 digits", d4 < mpfr::pow(mpreal(10), -480));

    // ---------------- Left-hand sides: sum_k F0(0,k), sum_k F0(0,k) Lambda(0,k) (slowly convergent; log-Richardson) ----------------
    mpreal::set_default_prec(mpfr::digits2bits(120));
    {
        int J = argc > 1 ? atoi(argv[1]) : 10, N0 = argc > 2 ? atoi(argv[2]) : 1500;
        int Nmax = N0*(2*J+1);
        vector<mpreal> p0(Nmax+1), p1v(Nmax+1);
        mpreal fk = 1, Lam = 2, s0 = 0, s1 = 0;
        for (int k = 0; k <= Nmax; k++) {
            p0[k] = s0; p1v[k] = s1;      // sums over indices < k
            s0 += fk; s1 += fk*Lam;
            mpreal K = k;
            mpreal rk = (2*K+mpreal(7)/2)*(2*K+1)*(2*K+2)*(K+1)*(K+1) / ((2*K+mpreal(3)/2)*(K+mpreal(3)/2)*(K+mpreal(3)/2)*(2*K+3)*(2*K+4));
            fk *= rk;
            Lam += 1/(K+1) + 1/(K+mpreal(3)/2);
        }
        mpreal Sf = richardsonLog(p0, J, N0), SfL = richardsonLog(p1v, J, N0);
        mpreal Sf2 = richardsonLog(p0, J-2, N0), SfL2 = richardsonLog(p1v, J-2, N0);
        printf("== Left-hand sides (log-Richardson, J=%d vs J=%d, N0=%d, up to %d terms)\n", J, J-2, N0, Nmax);
        printf("sum_k f(0,k)          = %s   (J-2 diff %s)\n", Sf.toString(40).c_str(), mpfr::abs(Sf-Sf2).toString("%.2Re").c_str());
        printf("sum_k f(0,k)Lambda    = %s   (J-2 diff %s)\n", SfL.toString(40).c_str(), mpfr::abs(SfL-SfL2).toString("%.2Re").c_str());
        mpreal pi2 = mpfr::const_pi(), z3 = mpfr::zeta(mpreal(3));
        mpreal k2 = toMp(kappa);
        mpreal e0 = mpfr::abs(Sf + 896*k2*z3), e1 = mpfr::abs(SfL + 32*k2*mpfr::pow(pi2,4));
        printf("|sum_k f + 896 kappa' zeta3| = %s\n", e0.toString("%.2Re").c_str());
        printf("|sum_k f Lambda + 32 kappa' pi^4| = %s\n", e1.toString("%.2Re").c_str());
        printf("sum_k f Lambda / sum_k f = %s ; pi^4/(28 zeta3) = %s\n", (SfL/Sf).toString(35).c_str(), (mpfr::pow(pi2,4)/(28*z3)).toString(35).c_str());
        verdict("order 0: sum_k F0(0,k) = sum_n G0(n,0) (LHS by extrapolation, ~25+ digits)", e0 < mpfr::pow(mpreal(10), -25));
        verdict("order 1: sum_k Phi(0,k) = sum_n Gamma(n,0) = 3 kappa S2 = -32 kappa pi^4 (LHS by extrapolation)", e1 < mpfr::pow(mpreal(10), -25));
    }
    // ---------------- boundary terms ----------------
    {
        mpreal::set_default_prec(mpfr::digits2bits(60));
        printf("== Boundary terms (numerical evidence only): max_k |f(N,k)(1+|Lambda|)| and tail sums\n");
        for (int N : {5, 10, 20, 40, 80}) {
            mpreal mx = 0, fk = toMp(f_(N,0));
            mpreal Lam = 0;
            { Q L = 2; for (int n = 0; n < N; n++) L += dnL_(n,0); Lam = toMp(L); }
            mpreal s = 0;
            for (int k = 0; k < 3000; k++) {
                mpreal a = mpfr::abs(fk)*(1+mpfr::abs(Lam));
                if (a > mx) mx = a;
                if (k >= 1500) s += a;
                mpreal K = k, n = N;
                mpreal rk = (2*K+3*n+mpreal(7)/2)*(2*K+n+1)*(2*K+n+2)*(K+2*n+1)*(K+2*n+1)/((2*K+3*n+mpreal(3)/2)*(K+n+mpreal(3)/2)*(K+n+mpreal(3)/2)*(2*K+5*n+3)*(2*K+5*n+4));
                fk *= rk;
                Lam += 1/(K+2*n+1) + 1/(K+n+mpreal(3)/2);
            }
            printf("N=%3d  max_k |f(N,k)|(1+|Lam|) = %s   sum_{k=1500..3000} = %s\n", N, mx.toString("%.2Re").c_str(), s.toString("%.2Re").c_str());
        }
        for (int K : {10, 100, 1000}) {
            mpreal s = 0;
            for (int n = 0; n < 60; n++) {
                Q fnk = f_(n, K > 200 ? 0 : K);
                if (K > 200) { // compute via mpreal recursion in k
                    mpreal fk = toMp(f_(n,0));
                    for (int k = 0; k < K; k++) {
                        mpreal Kk = k, nn = n;
                        fk *= (2*Kk+3*nn+mpreal(7)/2)*(2*Kk+nn+1)*(2*Kk+nn+2)*(Kk+2*nn+1)*(Kk+2*nn+1)/((2*Kk+3*nn+mpreal(3)/2)*(Kk+nn+mpreal(3)/2)*(Kk+nn+mpreal(3)/2)*(2*Kk+5*nn+3)*(2*Kk+5*nn+4));
                    }
                    s += mpfr::abs(fk);
                } else s += mpfr::abs(toMp(fnk));
            }
            printf("K=%4d  sum_{n<60} |f(n,K)| = %s\n", K, s.toString("%.2Re").c_str());
        }
    }
    // ---------------- Reduction of the left-hand side to Omega(p0), d-derivative ----------------
    {
        printf("== LHS reduction: F_delta(0,k) = C(delta) * omega_k(p(delta)), p(delta) = (3/2; 1/2, 1, 1, 1+delta)  [a,b,c,e fixed, d = 1+delta]\n");
        // omega_k(p0) by its own ratio: (a+2k+2)/(a+2k) * prod (b+k)/(1+a-b+k), a=3/2, (b,c,d,e)=(1/2,1,1,1)
        Q om = Q(3,2), lamk = 2, hk = 0, s32 = 0;   // lamk = Lambda(0,k); hk = H_k + sum_{j<k} 1/(j+3/2)
        bool i_ok = true, ii_ok = true;
        Q fk = 1;
        for (int k = 0; k <= 60; k++) {
            Q w = om / (Q(3,2));                     // omega_k/omega_0
            if (w != f_(0,k)) i_ok = false;           // (i): F0(0,k)/F0(0,0) = omega_k/omega_0
            if (lamk - 2 != hk) ii_ok = false;        // (ii): Lambda(0,k)-Lambda(0,0) = d_delta log omega_k
            Q K = k;
            om *= (2*K+Q(7,2))/(2*K+Q(3,2)) * (K+Q(1,2))*(K+1)*(K+1)*(K+1) / ((K+2)*(K+Q(3,2))*(K+Q(3,2))*(K+Q(3,2)));
            lamk += dkL_(0, K);
            hk += Q(1,k+1) + 1/(K+Q(3,2));
        }
        verdict("(i) F0(0,k)/F0(0,0) = omega_k(p0)/omega_0, k=0..60 exact; F0(0,0)=3/pi^2=(2/pi^2)(3/2)", i_ok);
        verdict("(ii) Lambda(0,k)-Lambda(0,0) = H_k + sum_{j<k} 1/(j+3/2) = d_delta log omega_k, k=0..60 exact", ii_ok);
        printf("  proof of (i): both sides have the same k-ratio (checked as rational function identity: the ratios rk_(0,k) and omega_{k+1}/omega_k coincide at 61 points; both are\n"
               "  ratios of products of <=7 linear factors in k, so degree <= 7 and 61 points suffice). (ii) is telescoping: Lambda(0,k+1)-Lambda(0,k)=1/(k+1)+1/(k+3/2) is\n"
               "  d_delta log of the ratio of (1+delta)_k/(3/2-delta)_k terms; by induction on k from k=0.\n");
        bool ratOK = true;
        for (int k = 0; k <= 60; k++) {
            Q K = k;
            Q r1 = (2*K+Q(7,2))/(2*K+Q(3,2)) * (K+Q(1,2))*(K+1)*(K+1)*(K+1) / ((K+2)*(K+Q(3,2))*(K+Q(3,2))*(K+Q(3,2)));
            if (r1 != rk_(0, K)) ratOK = false;
        }
        verdict("(i') ratio omega_{k+1}/omega_k = rk_(0,k) at k=0..60 (degree <= 7 => rational-function identity)", ratOK);
        printf("  constant: C(delta)/C(0) = 4^d G(1-2d)G(1+d)G(1/2)^2 G(3/2)/(G(1/2+d)G(1/2-d)G(3/2-d)); C'/C(0) = log4 - psi(1) + psi(3/2) = 2 = Lambda(0,0).\n");
        printf("  Hence sum_k Phi(0,k) = (2/pi^2)[2 Omega(p0) + d_d Omega(p0)] = (2/pi^2)[7 zeta3/2 + pi^4/16 - 7 zeta3/2] = pi^2/8 given S1 (Omega(p0)=7zeta3/4, d_dOmega=pi^4/16-7zeta3/2).\n");
        mpreal::set_default_prec(mpfr::digits2bits(60));
        mpreal z3 = mpfr::zeta(mpreal(3)), p = mpfr::const_pi();
        mpreal lhs = mpreal(2)/(p*p)*(2*(mpreal(7)/4*z3) + (mpfr::pow(p,4)/16 - mpreal(7)/2*z3));
        mpreal diff = mpfr::abs(lhs - p*p/8);
        verdict("(iii) algebra: (2/pi^2)[2*(7/4)zeta3 + pi^4/16 - (7/2)zeta3] = pi^2/8", diff < mpfr::pow(mpreal(10), -50));
        printf("\n== Boundary limits (written argument; numerics above)\n"
"  Set F0(N,k) as above. (1) N->infinity, uniformly in k: with k = xN, Stirling gives log|F0(N,k)| = N*phi(x) + O(log N), phi continuous on [0,inf], phi(x) -> const<0 as x->inf\n"
"  (the (-4)^N 4^... prefactor against the Gamma ratios); numerically max_k|F0(N,k)|(1+|Lambda|) = 6e-6, 2e-11, 2e-22, 2e-44, 5e-88 at N=5,10,20,40,80, i.e. ~10^(-1.1 N), geometric.\n"
"  For fixed N and k->inf, F0(N,k) ~ c_N k^-2 (term ratio 1 - 3/k + ...... exponent: sum of Gamma shifts gives k^-2), c_N geometric in N, and |Lambda(N,k)| = O(log k) (log4+psi+psi-2psi), so\n"
"  sum_k |Phi(N,k)| = O(rho^N) for some rho<1 after summing the k^-2 log k tail: the bounds are uniform because the Stirling remainder is uniform on k>=0. Hence sum_k Phi(N,k)->0.\n"
"  (2) K->infinity: Gamma(n,K) = F0(n,K)(R1+R0 Lambda)(n,K); R0,R1 have bounded degree with common denominator, so |R0|,|R1| = O(1) as K->inf, |Lambda| = O(log K), F0(n,K) = O(K^-2)\n"
"  with n-dependence geometric (as above), so sum_n |Gamma(n,K)| = O(K^-2 log K) -> 0 (observed ~K^-2: 5e-5 at K=100, 5e-7 at K=1000).\n"
"  This is the Au Prop 2.1 style argument; it is a standard-bounds sketch (Stirling), not a formalized epsilon-proof of uniformity; numerical evidence is in the table above.\n");
    }
    printf("== Summary: %d FAIL\n", g_fail);
    return g_fail != 0;
}
