// pslq_cert.cpp : independent verification of PSLQ "no relation of norm < B" claims with interval arithmetic.
// Build: g++ -O2 -std=c++17 pslq_cert.cpp pslq.cpp -o pslq_cert -lmpfr -lgmpxx -lgmp -pthread
// Usage:
//   ./pslq_cert val                                   validation suite
//   ./pslq_cert gen    <spec> <digits> <fileA> [maxIter]   run PSLQ (PSLQ_ALGO=m2l honoured) on x(spec) at <digits>, write A
//   ./pslq_cert verify <spec> <enclDigits> <fileA>     recompute x as an interval enclosure, check A, print certified bound
//   ./pslq_cert run    <spec> <digits> [enclFactor=1] [fileA]   gen + verify (A written to fileA, default a scratch file); use enclFactor 2.2
//   spec: poly:<scalar>:<deg>  -> x = (1, t, ..., t^deg), t a scalar target of rig_targets.h (z3_pi3, z3, z5_pi5, z3z7_z5sq, phi_cbrt2, ...)
//         lin:A|B|C|D|E        -> fixed linear vectors: A=(log z3,1,log pi) B=(log z3,log pi,log2,log3,log5,log7) C=(log z3,1,log pi,log2,log3,log5,log7,log gamma)
//                                 D=(z3,pi^3,pi^2 log2,pi log^2 2,log^3 2,pi G,G log2) E=(z3,1,e,gamma,pi,log2,G)
//         planted:A|B|D        -> same shapes with a planted relation (A: (1,-1,-2), B: (1,-1,-1,0,0,0), D: (1,-3,5,0,0,-1,0))
//         zodd:<smax>          -> x = (1, zeta(3), zeta(5), ..., zeta(smax))
//
// ---------------------------------------------------------------------------------------------------
// THEOREM (certificate).  Let x in R^n, x != 0, P = I - x x^T/|x|^2 (orthogonal projector onto x^perp), and let A be ANY
// integer n x n matrix (PSLQ delivers a unimodular one, but that is not needed for validity).  Let F be the first n-1 rows
// of A and G = F P F^T ((n-1)x(n-1), symmetric).  Suppose G is positive definite with Cholesky factor G = L L^T (L lower
// triangular, l_jj > 0).  Then every integer vector m != 0 with m.x = 0 satisfies |m|_2 >= 1 / max_j l_jj.
// Proof.  m.x = 0 means P m = m.  Put w = F m (an integer vector).  K := L^-1 F P has K K^T = L^-1 (F P F^T) L^-T = I, so K has
// orthonormal rows; with K = K P its rows lie in x^perp, and |K v| <= |v| for all v.  Also K m = L^-1 F P m = L^-1 w.
// (a) w != 0: if w = F m = 0 then K m = 0, so m is orthogonal to the n-1 orthonormal rows of K; these span x^perp (dimension n-1,
//     n-1 independent vectors), and m in x^perp, hence m = 0, a contradiction.
// (b) Let j be the first index with w_j != 0.  Forward substitution c = L^-1 w gives c_i = 0 (i<j) and c_j = w_j / l_jj, so
//     |c_j| >= 1/l_jj because w_j is a nonzero integer.  Therefore |m| >= |K m| = |c| >= |c_j| >= 1/l_jj >= 1/max_j l_jj.  QED.
// Relation to Ferguson-Bailey-Arno: G = (A H_x Q)(A H_x Q)^T restricted to the first n-1 rows, because H_x H_x^T = P
// (H_x has orthonormal columns orthogonal to x), and l_jj = |h_jj| of H = A H_x Q (lower trapezoidal).  The bound is the
// FBA bound 1/max|h_jj|, but here A enters only as given integer data: the verifier does not trust PSLQ's internal state.
// Rigor of the computation.  x is replaced by an interval vector X containing the true x.  G = (A A^T)_top - (A x)(A x)^T/|x|^2 is
// evaluated in interval arithmetic: (A A^T) exactly in integers (mpz), A x and |x|^2 as intervals.  The Cholesky recurrence
// is evaluated in interval arithmetic with directed rounding; if all pivot intervals are > 0 then for the TRUE x the real
// Cholesky recurrence succeeds (induction: the real values lie in the interval values), so G(true x) is positive definite and
// the true l_jj lie in the computed intervals; the bound 1/max(upper ends of l_jj) (rounded down) is then valid for the true x.
// We also verify exactly that det A = +-1 (Bareiss, mpz) -- not needed for the theorem, but it shows A is a basis change.
// ---------------------------------------------------------------------------------------------------

#include "rig_targets.h"
#include "pslq.h"
#include <gmpxx.h>
#include <chrono>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }
using ZMat = std::vector<std::vector<mpz_class>>;

static bool readA(const std::string& file, ZMat& A)
{
	std::ifstream f(file);
	if (!f) return false;
	std::string tag; int ver; size_t n;
	f >> tag >> ver >> n;
	if (tag != "PSLQ-A" || ver != 1) return false;
	A.assign(n, std::vector<mpz_class>(n));
	for (size_t i = 0; i < n; ++i)
		for (size_t j = 0; j < n; ++j) { std::string s; f >> s; A[i][j] = mpz_class(s); }
	return (bool)f;
}

// Bareiss determinant (exact)
static mpz_class bareissDet(ZMat M)
{
	const size_t n = M.size();
	mpz_class prev = 1, sign = 1;
	for (size_t k = 0; k + 1 < n; ++k)
	{
		size_t p = k;
		while (p < n && M[p][k] == 0) ++p;
		if (p == n) return 0;
		if (p != k) { std::swap(M[p], M[k]); sign = -sign; }
		for (size_t i = k + 1; i < n; ++i)
			for (size_t j = k + 1; j < n; ++j)
			{
				mpz_class t = M[k][k] * M[i][j] - M[i][k] * M[k][j];
				mpz_divexact(M[i][j].get_mpz_t(), t.get_mpz_t(), prev.get_mpz_t());
			}
		prev = M[k][k];
	}
	return sign * M[n - 1][n - 1];
}

struct CertOut
{
	bool ok = false;
	std::string why;
	mpfr_t bound;     // lower bound for |m|_2 over all integer relations m != 0 (valid iff ok)
	double log10Bound = -1e300;
	double log10MaxA = 0;
	bool unimodular = false;
	CertOut() { mpfr_init2(bound, 64); mpfr_set_zero(bound, 1); }
	~CertOut() { mpfr_clear(bound); }
};

// Certify with the current Ival::prec.
static void certify(const std::vector<Ival>& X, const ZMat& A, CertOut& out, bool checkDet = true)
{
	const size_t n = X.size();
	out.ok = false;
	if (A.size() != n) { out.why = "dimension mismatch"; return; }
	if (checkDet)
	{
		mpz_class d = bareissDet(A);
		out.unimodular = (d == 1 || d == -1);
	}
	mpz_class maxA = 0;
	for (auto& r : A) for (auto& v : r) if (abs(v) > maxA) maxA = abs(v);
	out.log10MaxA = maxA == 0 ? 0 : (double)mpz_sizeinbase(maxA.get_mpz_t(), 2) * 0.30103;

	// |x|^2 and A x (top n-1 rows)
	Ival N2 = Ival::fromInt(0);
	for (auto& xi : X) N2 = N2 + sqr(xi);
	if (!N2.positive()) { out.why = "|x|^2 not positive"; return; }
	const size_t m = n - 1;
	std::vector<Ival> v(m);
	for (size_t i = 0; i < m; ++i)
	{
		Ival s = Ival::fromInt(0);
		for (size_t k = 0; k < n; ++k)
			if (A[i][k] != 0) s = s + mulZ(X[k], A[i][k].get_mpz_t());
		v[i] = std::move(s);
	}
	// G = S - v v^T / N2, S = F F^T exact
	std::vector<std::vector<Ival>> G(m, std::vector<Ival>(m));
	for (size_t i = 0; i < m; ++i)
		for (size_t j = 0; j <= i; ++j)
		{
			mpz_class s = 0;
			for (size_t k = 0; k < n; ++k) s += A[i][k] * A[j][k];
			Ival t = (v[i] * v[j]) / N2;
			G[i][j] = Ival::fromZ(s.get_mpz_t()) - t;
		}
	// interval Cholesky
	std::vector<std::vector<Ival>> L(m, std::vector<Ival>(m));
	mpfr_t maxUp; mpfr_init2(maxUp, Ival::prec); mpfr_set_zero(maxUp, 1);
	for (size_t j = 0; j < m; ++j)
	{
		Ival d = G[j][j];
		for (size_t k = 0; k < j; ++k) d = d - sqr(L[j][k]);
		if (!d.positive())
		{
			std::ostringstream os;
			os << "Cholesky pivot " << j << " not provably positive (interval lower end <= 0; relation may exist or precision too low)";
			out.why = os.str();
			mpfr_clear(maxUp);
			return;
		}
		L[j][j] = sqrtI(d);
		if (mpfr_cmp(L[j][j].hi, maxUp) > 0) mpfr_set(maxUp, L[j][j].hi, MPFR_RNDU);
		for (size_t i = j + 1; i < m; ++i)
		{
			Ival s = G[i][j];
			for (size_t k = 0; k < j; ++k) s = s - L[i][k] * L[j][k];
			L[i][j] = s / L[j][j];
		}
	}
	// bound = 1/maxUp rounded down
	mpfr_t b; mpfr_init2(b, 64);
	mpfr_ui_div(b, 1, maxUp, MPFR_RNDD);
	mpfr_set(out.bound, b, MPFR_RNDD);
	mpfr_log10(b, b, MPFR_RNDN);
	out.log10Bound = mpfr_get_d(b, MPFR_RNDN);
	mpfr_clear(b); mpfr_clear(maxUp);
	out.ok = true;
}

// ---------------------------------------------------------------------------------------------------
// target vectors
static bool buildVector(const std::string& spec, std::vector<Ival>& X, std::string& err)
{
	X.clear();
	if (spec.rfind("poly:", 0) == 0)
	{
		const size_t c = spec.rfind(':');
		const std::string name = spec.substr(5, c - 5);
		const int deg = atoi(spec.c_str() + c + 1);
		Ival t;
		if (!rig::scalarTarget(name, t, true)) { err = "unknown scalar target " + name; return false; }
		Ival p = Ival::fromInt(1);
		for (int k = 0; k <= deg; ++k) { X.push_back(p); p = p * t; }
		return true;
	}
	if (spec.rfind("lin:", 0) == 0 || spec.rfind("planted:", 0) == 0)
	{
		const bool planted = spec[0] == 'p';
		const std::string nm = spec.substr(spec.find(':') + 1);
		auto L = [](int n) { return rig::logI(Ival::fromInt(n)); };
		Ival lz3 = rig::logI(rig::zetaI(3, true)), lpi = rig::logI(rig::piI());
		if (nm == "A")   // (log z3, 1, log pi): z3 = e^r pi^s
		{
			if (planted) X = { Ival::fromInt(1) + Ival::fromInt(2) * lpi, Ival::fromInt(1), lpi };   // relation (1,-1,-2)
			else X = { lz3, Ival::fromInt(1), lpi };
			return true;
		}
		if (nm == "B")   // (log z3, log pi, log2, log3, log5, log7): z3 = pi^s 2^a 3^b 5^c 7^d
		{
			if (planted) X = { rig::logI(Ival::fromInt(2) * rig::piI()), lpi, L(2), L(3), L(5), L(7) };   // relation (1,-1,-1,0,0,0)
			else X = { lz3, lpi, L(2), L(3), L(5), L(7) };
			return true;
		}
		if (nm == "C")   // (log z3, 1, log pi, log2, log3, log5, log7, log gamma)
		{
			X = { lz3, Ival::fromInt(1), lpi, L(2), L(3), L(5), L(7), rig::logI(rig::eulerI()) };
			return true;
		}
		if (nm == "D")   // (z3, pi^3, pi^2 log2, pi log^2 2, log^3 2, pi G, G log2)
		{
			Ival pi = rig::piI(), l2 = rig::log2I(), G = rig::catalanI();
			Ival z = rig::zetaI(3, true);
			Ival p3 = pi * pi * pi, p2l = pi * pi * l2, pl2 = pi * l2 * l2, l3 = l2 * l2 * l2, piG = pi * G, Gl = G * l2;
			if (planted) z = mulZ(p3, mpz_class(3).get_mpz_t()) - mulZ(p2l, mpz_class(5).get_mpz_t()) + piG;   // relation (1,-3,5,0,0,-1,0)
			X = { z, p3, p2l, pl2, l3, piG, Gl };
			return true;
		}
		if (nm == "E")   // (z3, 1, e, gamma, pi, log2, G)
		{
			X = { rig::zetaI(3, true), Ival::fromInt(1), rig::expHalfI(2), rig::eulerI(), rig::piI(), rig::log2I(), rig::catalanI() };
			return true;
		}
		err = "unknown lin spec " + nm;
		return false;
	}
	if (spec.rfind("zodd:", 0) == 0)
	{
		const int smax = atoi(spec.c_str() + 5);
		X.push_back(Ival::fromInt(1));
		for (int s = 3; s <= smax; s += 2) X.push_back(rig::zetaI(s, s == 3));
		return true;
	}
	err = "unknown spec " + spec;
	return false;
}

static std::vector<mpreal> toMpreal(const std::vector<Ival>& X, mpfr_prec_t bits)
{
	std::vector<mpreal> v;
	for (auto& x : X)
	{
		mpreal m(0, bits);
		mpfr_add(m.mpfr_ptr(), x.lo, x.hi, MPFR_RNDN);
		mpfr_div_2ui(m.mpfr_ptr(), m.mpfr_ptr(), 1, MPFR_RNDN);
		v.push_back(m);
	}
	return v;
}

static const double LOG2_10 = 3.3219280948873623;

static int doGen(const std::string& spec, long digits, const std::string& file, int maxIter)
{
	const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
	Ival::prec = bits;
	mpreal::set_default_prec(bits);
	std::vector<Ival> X; std::string err;
	auto t0 = Clock::now();
	if (!buildVector(spec, X, err)) { fprintf(stderr, "%s\n", err.c_str()); return 2; }
	printf("[gen] enclosure of %zu numbers computed in %.1f s\n", X.size(), since(t0)); fflush(stdout);
	std::vector<mpreal> x = toMpreal(X, bits);
	t0 = Clock::now();
	PslqResult r = pslqCertificate(x, file, 0, maxIter);
	printf("[gen] pslq status=%s iterations=%d normBound=%s time %.1f s\n", toString(r.status), r.iterations, r.normBound.toString(6).c_str(), since(t0));
	if (r.status == PslqResult::Status::Found)
	{
		mpreal nn = 0; for (auto& c : r.relation) nn += c * c;
		printf("[gen] relation found, norm %s\n", mpfr::sqrt(nn).toString(6).c_str());
	}
	return 0;
}

static int doVerify(const std::string& spec, long enclDigits, const std::string& file, double* log10Out = nullptr)
{
	const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(enclDigits * LOG2_10) + 64;
	Ival::prec = bits;
	std::vector<Ival> X; std::string err;
	auto t0 = Clock::now();
	if (!buildVector(spec, X, err)) { fprintf(stderr, "%s\n", err.c_str()); return 2; }
	printf("[verify] enclosure computed in %.1f s (max log10 width %.1f)\n", since(t0), [&] { double w = -1e300; for (auto& x : X) w = std::max(w, x.log10Width()); return w; }());
	ZMat A;
	if (!readA(file, A)) { fprintf(stderr, "cannot read %s\n", file.c_str()); return 2; }
	t0 = Clock::now();
	CertOut c;
	certify(X, A, c);
	printf("[verify] n=%zu log10 max|A_ij| ~ %.1f, det A = +-1: %s, time %.1f s\n", A.size(), c.log10MaxA, c.unimodular ? "yes (exact)" : "NO", since(t0));
	if (!c.ok) { printf("[verify] NO CERTIFICATE: %s\n", c.why.c_str()); return 1; }
	mpfr_t b; mpfr_init2(b, 64); mpfr_set(b, c.bound, MPFR_RNDN);
	char buf[64]; mpfr_snprintf(buf, sizeof buf, "%.6Re", b); mpfr_clear(b);
	printf("[verify] CERTIFIED: every integer relation m != 0 of x has |m|_2 >= %s (log10 = %.3f)\n", buf, c.log10Bound);
	if (log10Out) *log10Out = c.log10Bound;
	return 0;
}

// ---------------------------------------------------------------------------------------------------
static int g_fail = 0;
static void check(bool ok, const std::string& what)
{
	printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
	if (!ok) ++g_fail;
}

static std::string tmpFile(const char* tag)
{
	// scratch directory: env PSLQ_CERT_TMP, else the session scratchpad
	const char* d = std::getenv("PSLQ_CERT_TMP");
	return std::string(d ? d : "/tmp/claude-1000/s/473556438793/scratchpad") + "/cert_" + tag + ".A";
}

static double lg10(const mpfr_t b) { mpfr_t t; mpfr_init2(t, 64); mpfr_log10(t, b, MPFR_RNDN); double r = mpfr_get_d(t, MPFR_RNDN); mpfr_clear(t); return r; }

static int runVal()
{
	for (int algoIdx = 0; algoIdx < 2; ++algoIdx)
	{
		setPslqAlgorithm(algoIdx == 0 ? PslqAlgo::Standard : PslqAlgo::Multipair2L);
		const char* aname = algoIdx == 0 ? "standard" : "m2l";
		printf("======== algorithm %s ========\n", aname);
		// ---- V1: (1, zeta2, pi^2), relation (0,6,-1) norm sqrt(37)
		{
			printf("== V1: x=(1,zeta(2),pi^2), relation 6 zeta(2) - pi^2 = 0 (norm sqrt37=6.083)\n");
			const long digits = 200;
			const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
			Ival::prec = bits; mpreal::set_default_prec(bits);
			std::vector<Ival> X = { Ival::fromInt(1), rig::zetaMpfr(2), sqr(rig::piI()) };
			std::vector<mpreal> x = toMpreal(X, bits);
			bool allBelow = true; bool anyNoRel = false; bool foundCert = false;
			for (int maxIter : { 0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 40, 100000 })
			{
				const std::string f = tmpFile("v1");
				PslqResult r = pslqCertificate(x, f, 0, maxIter);
				ZMat A; readA(f, A);
				CertOut c; certify(X, A, c);
				const double b = c.ok ? std::pow(10.0, c.log10Bound) : -1;
				printf("  maxIter=%d status=%s it=%d: cert %s bound=%.4f (pslq normBound %s) det=%d\n", maxIter, toString(r.status), r.iterations,
					c.ok ? "ok" : "none", b, r.normBound.toString(4).c_str(), (int)c.unimodular);
				if (c.ok) { if (b > std::sqrt(37.0) * (1 + 1e-9)) allBelow = false; if (r.status != PslqResult::Status::Found) anyNoRel = true; else foundCert = true; }
				if (!c.unimodular) allBelow = false;
			}
			check(allBelow, "certified bound <= sqrt(37) for every stopping point");
			check(anyNoRel, "certificate obtained for at least one early (relation not yet found) stop");
			(void)foundCert;
		}
		// ---- V2: planted relations of known norm, several n
		{
			printf("== V2: planted relations (random coefficients), bound must never exceed the planted norm\n");
			std::mt19937_64 rng(2024 + algoIdx);
			bool allBelow = true; int nCert = 0, nTot = 0;
			double maxRatio = 0;
			for (int trial = 0; trial < 12; ++trial)
			{
				const int n = 3 + (int)(rng() % 6);
				const long digits = 150;
				const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
				Ival::prec = bits; mpreal::set_default_prec(bits);
				// x_i = log(i+2) (i<n-1), x_{n-1} = -(sum m_i x_i)/m_{n-1} is not integral; instead x_{n-1} = sum_{i<n-1} m_i x_i with m_{n-1} = -1
				std::vector<Ival> X; std::vector<long> m(n);
				long norm2 = 1;
				for (int i = 0; i < n - 1; ++i)
				{
					mpfr_t t; mpfr_init2(t, 64); mpfr_set_ui(t, i + 2, MPFR_RNDN);
					Ival lg; mpfr_log(lg.lo, t, MPFR_RNDD); mpfr_log(lg.hi, t, MPFR_RNDU); mpfr_clear(t);
					X.push_back(lg);
					m[i] = (long)(rng() % 41) - 20; norm2 += m[i] * m[i];
				}
				m[n - 1] = -1;
				Ival last = Ival::fromInt(0);
				for (int i = 0; i < n - 1; ++i) last = last + mulZ(X[i], mpz_class(m[i]).get_mpz_t());
				X.push_back(last);
				std::vector<mpreal> x = toMpreal(X, bits);
				const double pn = std::sqrt((double)norm2);
				for (int maxIter : { 0, 1, 3, 6, 10, 20, 50, 100000 })
				{
					const std::string f = tmpFile("v2");
					PslqResult r = pslqCertificate(x, f, 0, maxIter);
					ZMat A; readA(f, A);
					CertOut c; certify(X, A, c);
					++nTot;
					if (c.ok)
					{
						++nCert;
						const double b = std::pow(10.0, c.log10Bound);
						if (b > pn * (1 + 1e-9)) { allBelow = false; printf("   VIOLATION n=%d maxIter=%d bound %.4f > planted norm %.4f\n", n, maxIter, b, pn); }
						maxRatio = std::max(maxRatio, b / pn);
					}
					if (!c.unimodular) allBelow = false;
				}
			}
			printf("  certificates obtained: %d of %d; max (bound / planted norm) = %.4f\n", nCert, nTot, maxRatio);
			check(allBelow, "bound <= planted norm in every certified case, det A = +-1 always");
			check(nCert > nTot / 2, "certificates are obtained for most stopping points");
		}
		// ---- V3: no-relation cases, compare with pslq normBound
		{
			printf("== V3: x=(1,t,..,t^d), t=zeta3/pi^3 (no relation expected), 400 digits; verification enclosure at 1x, 2x, 4x digits\n");
			const long digits = 400;
			const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
			bool allClose = true;
			for (int d : { 2, 3, 4, 6, 8, 12 })
			{
				Ival::prec = bits; mpreal::set_default_prec(bits);
				std::vector<Ival> X; std::string err; buildVector("poly:z3_pi3:" + std::to_string(d), X, err);
				std::vector<mpreal> x = toMpreal(X, bits);
				const std::string f = tmpFile("v3");
				auto t0 = Clock::now();
				PslqResult r = pslqCertificate(x, f);
				const double tp = since(t0);
				ZMat A; readA(f, A);
				const double lp = std::log10(r.normBound.toDouble() > 0 ? r.normBound.toDouble() : 1e-300);
				printf("  d=%d status=%s it=%d pslq normBound 10^%.2f (pslq %.2fs)\n", d, toString(r.status), r.iterations, lp, tp);
				bool anyClose = false;
				for (int fac : { 1, 2, 4 })
				{
					const mpfr_prec_t vb = (mpfr_prec_t)std::ceil(digits * fac * LOG2_10) + 64;
					Ival::prec = vb;
					std::vector<Ival> XV; buildVector("poly:z3_pi3:" + std::to_string(d), XV, err);
					t0 = Clock::now();
					CertOut c; certify(XV, A, c);
					const double tc = since(t0);
					if (c.ok)
					{
						const double diff = c.log10Bound - lp;
						printf("      verify %dx: certified 10^%.2f (diff %.2f vs pslq) log10max|A|=%.0f det=%d  %.3fs\n", fac, c.log10Bound, diff, c.log10MaxA, (int)c.unimodular, tc);
						if (diff <= 0.3 && diff >= -2.0) anyClose = true;
					}
					else printf("      verify %dx: NONE (%s) log10max|A|=%.0f\n", fac, c.why.c_str(), c.log10MaxA);
				}
				if (!anyClose) allClose = false;
			}
			check(allClose, "certified bound within [10^-2, 10^0.3] x pslq normBound for every d (at some verification precision)");
		}
		// ---- V6: planted linear specs: relation must be found, certified bounds <= planted norm at every stop
		{
			printf("== V6: planted linear specs (log(2 pi)=log2+log pi in the shape of lin:B; e*pi^2 in shape of lin:A; 3pi^3-5pi^2 log2+pi G in lin:D)\n");
			struct PL { const char* spec; double norm; std::vector<long> rel; };
			std::vector<PL> pls = { { "planted:A", std::sqrt(6.0), { 1, -1, -2 } }, { "planted:B", std::sqrt(3.0), { 1, -1, -1, 0, 0, 0 } }, { "planted:D", std::sqrt(36.0), { 1, -3, 5, 0, 0, -1, 0 } } };
			for (auto& pl : pls)
			{
				const long digits = 300;
				const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
				Ival::prec = bits; mpreal::set_default_prec(bits);
				std::vector<Ival> X; std::string err; buildVector(pl.spec, X, err);
				std::vector<mpreal> x = toMpreal(X, bits);
				bool below = true; bool foundOk = false; int nc = 0;
				for (int maxIter : { 0, 1, 3, 6, 12, 30, 100000 })
				{
					const std::string f = tmpFile("v6");
					PslqResult r = pslqCertificate(x, f, 0, maxIter);
					ZMat A; readA(f, A);
					Ival::prec = bits * 2;
					std::vector<Ival> XV; buildVector(pl.spec, XV, err);
					Ival::prec = bits;
					CertOut c; certify(XV, A, c);
					if (c.ok) { ++nc; if (std::pow(10.0, c.log10Bound) > pl.norm * (1 + 1e-9)) below = false; }
					if (r.status == PslqResult::Status::Found)
					{
						bool same = true; bool neg = true;
						for (size_t i = 0; i < pl.rel.size(); ++i) { same = same && (r.relation[i] == pl.rel[i]); neg = neg && (r.relation[i] == -pl.rel[i]); }
						foundOk = same || neg;
					}
				}
				printf("  %s: relation found exactly %s, certificates %d/7, all <= planted norm %.3f: %s\n", pl.spec, foundOk ? "yes" : "NO", nc, pl.norm, below ? "yes" : "NO");
				check(foundOk && below && nc >= 4, std::string(pl.spec) + " planted linear relation detected, bounds <= norm");
			}
		}
		// ---- V4: algebraic number of degree 6
		{
			printf("== V4: x = (1,a,..,a^6), a=(1+sqrt5)/2+2^(1/3): relation of degree 6 must be found / certified bound below its norm\n");
			const long digits = 300;
			const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
			Ival::prec = bits; mpreal::set_default_prec(bits);
			std::vector<Ival> X; std::string err; buildVector("poly:phi_cbrt2:6", X, err);
			std::vector<mpreal> x = toMpreal(X, bits);
			const std::string f = tmpFile("v4");
			PslqResult r = pslqCertificate(x, f);
			printf("  status=%s relation:", toString(r.status));
			mpreal nn = 0; for (auto& cc : r.relation) { printf(" %s", cc.toString(0).c_str()); nn += cc * cc; }
			printf("  (norm %.3f)\n", mpfr::sqrt(nn).toDouble());
			check(r.status == PslqResult::Status::Found, "degree-6 relation detected");
			ZMat A; readA(f, A);
			CertOut c; certify(X, A, c);
			if (c.ok) check(std::pow(10.0, c.log10Bound) <= mpfr::sqrt(nn).toDouble() * (1 + 1e-9), "certified bound (if any) <= relation norm");
			else printf("  (no certificate at the Found state: %s)\n", c.why.c_str());
			// early stop
			PslqResult r2 = pslqCertificate(x, f, 0, 30);
			readA(f, A); CertOut c2; certify(X, A, c2);
			printf("  early stop (30 iterations): status=%s, certificate %s 10^%.2f\n", toString(r2.status), c2.ok ? "ok" : "none", c2.log10Bound);
			if (c2.ok) check(std::pow(10.0, c2.log10Bound) <= mpfr::sqrt(nn).toDouble() * (1 + 1e-9), "early-stop certified bound <= relation norm");
		}
	}
	// ---- V5: the theorem holds for ARBITRARY integer matrices A (random, not unimodular): bound <= planted norm
	{
		printf("== V5: random integer matrices A (not unimodular) with a planted relation: bound must never exceed the planted norm\n");
		std::mt19937_64 rng(99);
		int nCert = 0, nBad = 0, nTot = 0; double maxRatio = 0;
		for (int trial = 0; trial < 400; ++trial)
		{
			const int n = 3 + (int)(rng() % 5);
			const long digits = 60;
			const mpfr_prec_t bits = (mpfr_prec_t)std::ceil(digits * LOG2_10) + 64;
			Ival::prec = bits;
			std::vector<Ival> X; std::vector<long> m(n); long norm2 = 1;
			for (int i = 0; i < n - 1; ++i)
			{
				mpfr_t t; mpfr_init2(t, 64); mpfr_set_ui(t, i + 2, MPFR_RNDN);
				Ival lg; mpfr_log(lg.lo, t, MPFR_RNDD); mpfr_log(lg.hi, t, MPFR_RNDU); mpfr_clear(t);
				X.push_back(lg); m[i] = (long)(rng() % 11) - 5; norm2 += m[i] * m[i];
			}
			m[n - 1] = -1;
			Ival last = Ival::fromInt(0);
			for (int i = 0; i < n - 1; ++i) last = last + mulZ(X[i], mpz_class(m[i]).get_mpz_t());
			X.push_back(last);
			ZMat A(n, std::vector<mpz_class>(n));
			for (auto& r : A) for (auto& v : r) v = (long)(rng() % 7) - 3;
			CertOut c; certify(X, A, c, false);
			++nTot;
			if (c.ok)
			{
				++nCert;
				const double b = std::pow(10.0, c.log10Bound), pn = std::sqrt((double)norm2);
				if (b > pn * (1 + 1e-9)) ++nBad;
				maxRatio = std::max(maxRatio, b / pn);
			}
		}
		printf("  certificates: %d of %d, violations %d, max bound/planted norm = %.4f\n", nCert, nTot, nBad, maxRatio);
		check(nBad == 0 && nCert > 20, "no violation for arbitrary integer A");
	}
	printf("== validation %s (%d failures)\n", g_fail == 0 ? "PASSED" : "FAILED", g_fail);
	return g_fail == 0 ? 0 : 1;
}

int main(int argc, char** argv)
{
	if (argc >= 2 && !strcmp(argv[1], "val")) return runVal();
	if (argc >= 5 && !strcmp(argv[1], "gen")) return doGen(argv[2], atol(argv[3]), argv[4], argc >= 6 ? atoi(argv[5]) : 1000000);
	if (argc >= 5 && !strcmp(argv[1], "verify")) return doVerify(argv[2], atol(argv[3]), argv[4]);
	if (argc >= 4 && !strcmp(argv[1], "run"))
	{
		const long digits = atol(argv[3]);
		const double fac = argc >= 5 ? atof(argv[4]) : 1.0;
		std::string tag = std::string("run_") + argv[2] + "_" + argv[3];
		for (auto& ch : tag) if (ch == ':') ch = '_';
		const std::string f = argc >= 6 ? argv[5] : tmpFile(tag.c_str());
		int rc = doGen(argv[2], digits, f, 1000000);
		if (rc) return rc;
		return doVerify(argv[2], (long)(digits * fac), f);
	}
	fprintf(stderr, "usage: see header of pslq_cert.cpp\n");
	return 2;
}
