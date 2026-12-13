// cf_bound.cpp : rigorous lower bounds on the denominator of x if x is rational, from a rigorous enclosure of x.
// Build: g++ -O2 -std=c++17 cf_bound.cpp -o cf_bound -lmpfr -lgmpxx -lgmp -pthread
// Usage: ./cf_bound val                      validation suite
//        ./cf_bound <target> <digits> [bs|mpfr]   targets: z3 z5 z7 z3_pi3 z5_pi5 z7_pi7 z3_pi2 z5_pi4 z3z7_z5sq z3sq_piz5
//        ./cf_bound scan <digits> [maxAbs=3]  zeta3/(e^r pi^s), half-integer r,s, |r|,|s|<=maxAbs
//        targets also: exp_z3 cos_z3 tan_z3 log_z3 z3_gamma z3_e z3_log2 z3_G z3_piG z3_pi2log2 z3_er_pis_<r2>_<s2>
//        ./cf_bound zeta3cmp <digits>        compare zeta(3) binary splitting vs mpfr_zeta (and timings)
//        ./cf_bound ztime <digits>           timing of mpfr_zeta_ui for s=3,5,7 at the given digits
//
// ---------------------------------------------------------------------------------------------------
// THEOREM (what is certified).
// Let [lo,hi] (lo<hi, rationals) be a rigorous enclosure of x.  Let lo = [l0;l1,...,lp], hi = [u0;u1,...,uq] be
// the canonical (Euclid) continued fractions and let N be maximal with l_i = u_i for 0<=i<=N (N<=min(p,q)).
// Put a_i = l_i (i<=N), M_N = prod_{i<=N} [[a_i,1],[1,0]] = [[p_N,p_{N-1}],[q_N,q_{N-1}]]  (p_{-1}=1,q_{-1}=0).
// Every real y whose continued fraction begins [a_0;...,a_N] (finite or infinite) is
//     y = (p_N t + p_{N-1}) / (q_N t + q_{N-1}),   t in [1, +inf]  (t=[a_{N+1};a_{N+2},...], t=+inf if the CF stops),
// i.e. lies in the closed cylinder C_N between p_N/q_N (t=inf) and m_N=(p_N+p_{N-1})/(q_N+q_{N-1}) (t=1).
// lo and hi are such y, hence [lo,hi] subset C_N (also checked below by exact integer comparisons).
// Since |p_N q_{N-1} - p_{N-1} q_N| = 1 the two endpoints are Farey neighbours, and every rational strictly between
// Farey neighbours a/b < c/d has denominator >= b+d (if P/Q is strictly between them, Q = Q(bc-ad)... precisely:
// P b - Q a >= 1 and Q c - P d >= 1, so Q = Q(bc-ad) = b(Qc-Pd)+d(Pb-Qa) >= b+d).
// So: every rational in the open cylinder has denominator >= q_N+q_{N-1}; the endpoint m_N has denominator exactly
// q_N+q_{N-1} (in lowest terms, determinant 1), and the other endpoint p_N/q_N has denominator q_N (lowest terms).
// CLAIM: if x in [lo,hi] is rational, x = P/Q in lowest terms, then either x = p_N/q_N or Q >= q_N+q_{N-1}.
// The exceptional point p_N/q_N is excluded by an exact test: if p_N/q_N in [lo,hi] we back off to the level k<N with
// p_k/q_k not in [lo,hi] (C_k contains C_N, so [lo,hi] subset C_k remains true) and claim Q >= q_k+q_{k-1}.
// (If no level works, no claim is made.)  All steps use exact integers; nothing depends on floating point except
// the enclosure [lo,hi] itself, which comes from correctly rounded MPFR operations / exact binary splitting.
//
// REFINEMENT (also exact, classical): the rational of smallest denominator in [lo,hi] is
//     [a_0;...,a_N, min(l_{N+1},u_{N+1})+1]  (or the endpoint p_N/q_N if lo or hi stops at N);
// its denominator d_min is the best possible bound of this kind: every rational in [lo,hi] has denominator >= d_min.
// We report d_min as well; it is verified (exact test: lies in [lo,hi]) and cross-checked by brute force in `val`.
// ---------------------------------------------------------------------------------------------------

#include "rig_targets.h"
#include <gmpxx.h>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <thread>

using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

struct Frac { mpz_class n, d; };

static void mpfrToFrac(const mpfr_t f, Frac& r)
{
	mpz_t z; mpz_init(z);
	const mpfr_exp_t e = mpfr_get_z_2exp(z, f);
	mpz_set(r.n.get_mpz_t(), z);
	mpz_clear(z);
	if (e >= 0) { mpz_mul_2exp(r.n.get_mpz_t(), r.n.get_mpz_t(), (unsigned long)e); r.d = 1; }
	else { r.d = 1; mpz_mul_2exp(r.d.get_mpz_t(), r.d.get_mpz_t(), (unsigned long)(-e)); }
}
static void ivalToFracs(const Ival& x, Frac& lo, Frac& hi) { mpfrToFrac(x.lo, lo); mpfrToFrac(x.hi, hi); }

static int cmpFrac(const mpz_class& n1, const mpz_class& d1, const mpz_class& n2, const mpz_class& d2)
{
	// d1,d2 > 0
	mpz_class a = n1 * d2, b = n2 * d1;
	return cmp(a, b);
}

static void cfExpand(const Frac& f, std::vector<mpz_class>& out)
{
	mpz_class u = f.n, v = f.d, q, r;
	out.clear();
	while (v != 0)
	{
		mpz_fdiv_qr(q.get_mpz_t(), r.get_mpz_t(), u.get_mpz_t(), v.get_mpz_t());
		out.push_back(q);
		u.swap(v);
		v.swap(r);
	}
}

struct M2 { mpz_class p, pp, q, qq; };  // [[p,pp],[q,qq]]

static M2 mulM(const M2& l, const M2& r)
{
	M2 o;
	o.p = l.p * r.p + l.pp * r.q;
	o.pp = l.p * r.pp + l.pp * r.qq;
	o.q = l.q * r.p + l.qq * r.q;
	o.qq = l.q * r.pp + l.qq * r.qq;
	return o;
}
static M2 prodTree(const std::vector<mpz_class>& a, size_t b, size_t e, int depth)
{
	if (e - b <= 8)
	{
		M2 m; m.p = 1; m.pp = 0; m.q = 0; m.qq = 1;
		for (size_t i = b; i < e; ++i)
		{
			mpz_class np = m.p * a[i] + m.pp, nq = m.q * a[i] + m.qq;
			m.pp = m.p; m.qq = m.q; m.p = np; m.q = nq;
		}
		return m;
	}
	const size_t mid = (b + e) / 2;
	if (depth > 0)
	{
		auto f = std::async(std::launch::async, [&] { return prodTree(a, b, mid, depth - 1); });
		M2 r = prodTree(a, mid, e, depth - 1);
		M2 l = f.get();
		return mulM(l, r);
	}
	return mulM(prodTree(a, b, mid, 0), prodTree(a, mid, e, 0));
}

static double log10Z(const mpz_class& z)
{
	mpfr_t t; mpfr_init2(t, 64);
	mpfr_set_z(t, z.get_mpz_t(), MPFR_RNDN);
	mpfr_log10(t, t, MPFR_RNDN);
	double r = mpfr_get_d(t, MPFR_RNDN);
	mpfr_clear(t);
	return r;
}

struct CfResult
{
	long N = -1;           // last common index
	size_t lenLo = 0, lenHi = 0;
	long kUsed = -1;       // level actually used for the claim
	bool claimOk = false;  // cylinder containment verified exactly
	mpz_class bound;       // q_k + q_{k-1}
	mpz_class dmin;        // smallest denominator of a rational in [lo,hi]
	bool dminOk = false;
	mpz_class pN, qN;      // convergent at N
	bool convInside = false; // p_N/q_N in [lo,hi]
	std::vector<mpz_class> head;
	bool loEndsAtN = false, hiEndsAtN = false;
	mpz_class simpN, simpD; // simplest rational
};

static CfResult analyze(const Frac& lo, const Frac& hi, int threads = 2, double* tCf = nullptr, double* tTree = nullptr)
{
	CfResult R;
	std::vector<mpz_class> L, U;
	auto t0 = Clock::now();
	if (threads > 1)
	{
		auto f = std::async(std::launch::async, [&] { cfExpand(lo, L); });
		cfExpand(hi, U);
		f.get();
	}
	else { cfExpand(lo, L); cfExpand(hi, U); }
	if (tCf) *tCf = since(t0);
	R.lenLo = L.size(); R.lenHi = U.size();
	long N = -1;
	while ((size_t)(N + 1) < L.size() && (size_t)(N + 1) < U.size() && L[N + 1] == U[N + 1]) ++N;
	R.N = N;
	if (N < 0) return R;
	for (long i = 0; i <= N && i < 20; ++i) R.head.push_back(L[i]);
	R.loEndsAtN = ((size_t)(N + 1) == L.size());
	R.hiEndsAtN = ((size_t)(N + 1) == U.size());

	t0 = Clock::now();
	std::vector<mpz_class> a(L.begin(), L.begin() + (N + 1));
	M2 M = prodTree(a, 0, a.size(), 3);
	if (tTree) *tTree = since(t0);
	R.pN = M.p; R.qN = M.q;

	// back off until p_k/q_k is not in [lo,hi]
	mpz_class pk = M.p, pk1 = M.pp, qk = M.q, qk1 = M.qq;
	long k = N;
	while (k >= 0)
	{
		const bool ge = cmpFrac(pk, qk, lo.n, lo.d) >= 0, le = cmpFrac(pk, qk, hi.n, hi.d) <= 0;
		const bool inside = ge && le;
		if (k == N) R.convInside = inside;
		if (!inside) break;
		const mpz_class p2 = pk - a[k] * pk1, q2 = qk - a[k] * qk1;
		pk = pk1; qk = qk1; pk1 = p2; qk1 = q2;
		--k;
	}
	R.kUsed = k;
	if (k >= 0)
	{
		// exact verification: Farey determinant, and [lo,hi] within the cylinder
		mpz_class det = pk * qk1 - pk1 * qk;
		const mpz_class sn = pk + pk1, sd = qk + qk1;
		const bool cmp1 = cmpFrac(pk, qk, sn, sd) <= 0;
		const mpz_class &an = cmp1 ? pk : sn, &ad = cmp1 ? qk : sd, &bn = cmp1 ? sn : pk, &bd = cmp1 ? sd : qk;
		const bool inCyl = cmpFrac(lo.n, lo.d, an, ad) >= 0 && cmpFrac(hi.n, hi.d, bn, bd) <= 0;
		R.claimOk = (abs(det) == 1) && inCyl;
		R.bound = qk + qk1;
	}

	// smallest-denominator rational in [lo,hi]
	{
		const bool lEnd = R.loEndsAtN, uEnd = R.hiEndsAtN;
		if (lEnd || uEnd)
		{
			// the endpoint that ends at N equals p_N/q_N
			R.simpN = M.p; R.simpD = M.q;
		}
		else
		{
			mpz_class t = (L[N + 1] < U[N + 1] ? L[N + 1] : U[N + 1]) + 1;
			R.simpN = M.p * t + M.pp; R.simpD = M.q * t + M.qq;
		}
		R.dmin = R.simpD;
		R.dminOk = cmpFrac(R.simpN, R.simpD, lo.n, lo.d) >= 0 && cmpFrac(R.simpN, R.simpD, hi.n, hi.d) <= 0;
	}
	return R;
}

static void printResult(const std::string& name, long digits, const Ival& x, const CfResult& R, double secs, FILE* out = stdout)
{
	fprintf(out, "target=%s digits=%ld enclosure_log10_width=%.2f\n", name.c_str(), digits, x.log10Width());
	fprintf(out, "  common prefix: N=%ld (=> %ld partial quotients a_0..a_N; CF lengths lo=%zu hi=%zu)\n", R.N, R.N + 1, R.lenLo, R.lenHi);
	fprintf(out, "  first quotients: [");
	for (size_t i = 0; i < R.head.size(); ++i) fprintf(out, "%s%s", i == 1 ? "; " : (i ? ", " : ""), R.head[i].get_str().c_str());
	fprintf(out, "%s]\n", R.N + 1 > 20 ? ", ..." : "");
	if (R.N >= 0)
	{
		fprintf(out, "  convergent p_N/q_N inside [lo,hi]? %s ; level used for the claim k=%ld\n", R.convInside ? "YES (backed off)" : "no", R.kUsed);
		if (R.kUsed >= 0)
			fprintf(out, "  CLAIM (cylinder, exact check %s): if x is rational P/Q (lowest terms) then Q >= q_k+q_{k-1}, log10 = %.3f  (= %.4f x digits)\n",
				R.claimOk ? "PASS" : "FAIL", log10Z(R.bound), log10Z(R.bound) / digits);
		fprintf(out, "  REFINEMENT (smallest denominator of any rational in [lo,hi], exact, in-interval check %s): log10 d_min = %.3f\n", R.dminOk ? "PASS" : "FAIL", log10Z(R.dmin));
	}
	fprintf(out, "  time %.1f s\n", secs);
	fflush(out);
}

static void mpqToFrac(const mpq_class& q, Frac& f) { f.n = q.get_num(); f.d = q.get_den(); }

// outward-rounded enclosure of the exact rational p/q at `bits` bits
static Ival ratIval(const mpz_class& p, const mpz_class& q, mpfr_prec_t bits)
{
	const mpfr_prec_t old = Ival::prec; Ival::prec = bits;
	Ival r;
	mpfr_t a, b; mpfr_init2(a, p.get_mpz_t()->_mp_size == 0 ? 64 : (mpfr_prec_t)mpz_sizeinbase(p.get_mpz_t(), 2) + 2);
	mpfr_init2(b, (mpfr_prec_t)mpz_sizeinbase(q.get_mpz_t(), 2) + 2);
	mpfr_set_z(a, p.get_mpz_t(), MPFR_RNDN); mpfr_set_z(b, q.get_mpz_t(), MPFR_RNDN);
	mpfr_div(r.lo, a, b, MPFR_RNDD); mpfr_div(r.hi, a, b, MPFR_RNDU);
	mpfr_clear(a); mpfr_clear(b);
	Ival::prec = old;
	return r;
}

// ------------------------------------------------------------------------------------------------
static int g_fail = 0;
static void check(bool ok, const std::string& what)
{
	printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
	if (!ok) ++g_fail;
}

static int runVal()
{
	// 1. pi
	{
		printf("== CF of pi\n");
		Ival::prec = 6000;
		Ival p = rig::piI();
		Frac lo, hi; ivalToFracs(p, lo, hi);
		CfResult R = analyze(lo, hi);
		const long ref[] = { 3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2, 1, 84, 2, 1, 1, 15, 3, 13, 1, 4, 2, 6, 6, 99, 1, 2, 2, 6, 3, 5, 1, 1, 6, 8, 1, 7, 1, 2, 3, 7, 1, 2, 1, 1, 12, 1, 1, 1, 3, 1, 1, 8, 1, 1, 2, 1, 6, 1, 1, 5, 2, 2, 3, 1, 2, 4, 4, 16, 1, 161, 45, 1, 22, 1, 2, 2, 1, 4, 1, 2, 24, 1, 2, 1, 3, 1, 2, 1 };
		std::vector<mpz_class> a;
		cfExpand(lo, a);
		bool ok = true;
		for (size_t i = 0; i < sizeof(ref) / sizeof(ref[0]); ++i) ok = ok && a[i] == ref[i];
		check(ok, "first 100 partial quotients of pi (A001203) match");
		check(R.N > 1000, "common prefix of lo/hi is long: N=" + std::to_string(R.N) + " (6000 bits ~ 1806 digits)");
		// convergents 355/113
		mpz_class pk, qk;
		{ std::vector<mpz_class> b(a.begin(), a.begin() + 4); M2 m = prodTree(b, 0, 4, 0); check(m.p == 355 && m.q == 113, "convergent a0..a3 = 355/113"); }
		printResult("pi", 1800, p, R, 0);
		check(R.claimOk && R.dminOk, "claim exact checks for pi");
	}
	// 2. e
	{
		printf("== CF of e\n");
		Ival::prec = 20000;
		Ival e = rig::eI();
		Frac lo, hi; ivalToFracs(e, lo, hi);
		CfResult R = analyze(lo, hi);
		std::vector<mpz_class> a; cfExpand(lo, a);
		bool ok = R.N >= 1000;
		for (long i = 0; i < 1000 && ok; ++i)
		{
			const long expect = (i == 0) ? 2 : ((i % 3 == 2) ? 2 * (i + 1) / 3 : 1);
			ok = (a[i] == expect);
		}
		check(ok, "e = [2;1,2,1,1,4,1,1,6,...] pattern for 1000 terms; N=" + std::to_string(R.N));
		check(R.claimOk && R.dminOk, "claim exact checks for e");
	}
	// 3. planted rationals
	{
		printf("== planted rationals (~1000 digit denominators)\n");
		gmp_randclass rng(gmp_randinit_default);
		rng.seed(12345);
		bool allRec = true, allBound = true, allChecks = true;
		for (int trial = 0; trial < 5; ++trial)
		{
			mpz_class q = rng.get_z_bits(3320) + 1, p = rng.get_z_bits(3320) % q;
			mpz_class g; mpz_gcd(g.get_mpz_t(), p.get_mpz_t(), q.get_mpz_t());
			p /= g; q /= g;
			// p/q with enclosure 8000 bits (>> 2*3320): the CF of the enclosure endpoints agrees with that of p/q up to near its end
			Ival x = ratIval(p, q + 0, 8000);
			Frac lo, hi; ivalToFracs(x, lo, hi);
			CfResult R = analyze(lo, hi);
			// the smallest-denominator rational in the enclosure must be p/q (denominator ~3320 bits << 4000 bits)
			bool rec = (R.simpN == p && R.simpD == q);
			// claim must not overclaim: p/q is in [lo,hi], so either p/q == p_k/q_k (k excluded by back-off) or q >= bound
			bool bnd = R.claimOk && (R.bound <= q);
			allRec = allRec && rec; allBound = allBound && bnd; allChecks = allChecks && R.dminOk && R.dmin == q;
			printf("  trial %d: q has %zu digits, N=%ld, k=%ld, bound %.1f digits, d_min == q: %s, recovered: %s\n", trial,
				mpz_sizeinbase(q.get_mpz_t(), 10), R.N, R.kUsed, log10Z(R.bound), (R.dmin == q) ? "yes" : "NO", rec ? "yes" : "NO");
		}
		check(allRec, "planted p/q recovered exactly as the simplest rational of the enclosure");
		check(allBound, "bound <= q (no overclaim) and exact cylinder check passes");
		check(allChecks, "d_min == q");
		// exactly rational x with the *point* interval: lo==hi not supported; use tiny enclosure instead (done above)
	}
	// 4. brute-force theorem test
	{
		printf("== brute-force test of the claim on random intervals (denominators up to ~2^40)\n");
		std::mt19937_64 rng(777);
		int nTest = 3000, bad = 0, badMin = 0, nBack = 0;
		for (int t = 0; t < nTest; ++t)
		{
			// random lo = a/b, width random in 10^-1 .. 10^-9
			const long b = (long)(rng() % 1000000007ULL) + 1000;
			const long a = (long)(rng() % (5 * b));
			const double w = std::pow(10.0, -1.0 - 8.0 * (rng() % 1000) / 1000.0);
			const long b2 = b * 1000003L;  // common denominator for hi
			Frac lo, hi;
			lo.n = mpz_class(a) * 1000003L; lo.d = b2;
			long wn = (long)(w * (double)b2); if (wn < 1) wn = 1;
			hi.n = lo.n + wn; hi.d = b2;
			if (t % 7 == 0) { // make the left endpoint a "nice" rational sometimes
				lo.n = a % 50 * (b2 / 50 + 0); lo.n = mpz_class(rng() % 40) * mpz_class(b2); lo.d = b2 * 40; hi.n = lo.n + wn; hi.d = lo.d; (void)0;
			}
			CfResult R = analyze(lo, hi, 1);
			if (R.N < 0) continue;
			// brute force: minimal denominator of a rational in [lo,hi], and minimal denominator excluding point p_N/q_N
			// (exclusion relevant only if the convergent is inside).
			mpz_class dminBrute = 0, dminBruteExcl = 0;
			const long limit = 3000000;
			long lim = (R.bound > limit) ? limit : R.bound.get_si() + 5;  // only need to look up to bound
			if (R.kUsed < 0) lim = 50;
			for (long d = 1; d <= lim && dminBrute == 0; ++d)
			{
				// smallest integer n with n/d >= lo : n = ceil(lo.n*d/lo.d)
				mpz_class n; { mpz_class nn = lo.n * d; mpz_cdiv_q(n.get_mpz_t(), nn.get_mpz_t(), lo.d.get_mpz_t()); }
				if (cmpFrac(n, mpz_class(d), hi.n, hi.d) <= 0) dminBrute = d;
			}
			// check claim: a rational in [lo,hi] other than p_k/q_k  with denominator < bound must not exist
			if (R.kUsed >= 0)
			{
				// recompute p_k/q_k
				// use brute force over d < bound: all rationals n/d (any n) in interval; each must equal p_k/q_k
				// (rationals equal to p_k/q_k are excluded by the back-off, i.e. not in the interval at all, so none expected)
				const long lim2 = (R.bound > 400000) ? 400000 : R.bound.get_si() - 1;
				bool found = false;
				for (long d = 1; d <= lim2 && !found; ++d)
				{
					mpz_class n; { mpz_class nn = lo.n * d; mpz_cdiv_q(n.get_mpz_t(), nn.get_mpz_t(), lo.d.get_mpz_t()); }
					if (cmpFrac(n, mpz_class(d), hi.n, hi.d) <= 0) found = true;
				}
				if (found) { ++bad; printf("  VIOLATION: rational with denominator < bound %s found\n", R.bound.get_str().c_str()); }
				if (R.convInside) ++nBack;
			}
			if (R.dmin <= limit && dminBrute != 0 && R.dmin != dminBrute) { ++badMin; printf("  d_min mismatch: formula %s brute %s\n", R.dmin.get_str().c_str(), dminBrute.get_str().c_str()); }
			if ((R.kUsed >= 0 && !R.claimOk) || !R.dminOk) { ++bad; printf("  check fail: claimOk=%d dminOk=%d N=%ld k=%ld loEnd=%d hiEnd=%d lo=%s/%s hi=%s/%s\n", R.claimOk, R.dminOk, R.N, R.kUsed, R.loEndsAtN, R.hiEndsAtN, lo.n.get_str().c_str(), lo.d.get_str().c_str(), hi.n.get_str().c_str(), hi.d.get_str().c_str()); }
		}
		printf("  tests=%d, back-off cases=%d, violations=%d, d_min mismatches=%d\n", nTest, nBack, bad, badMin);
		check(bad == 0, "no rational in [lo,hi] has denominator below the claimed bound (brute force)");
		check(badMin == 0, "d_min formula equals brute-force smallest denominator");
	}
	// 5. zeta(3) binary splitting vs mpfr_zeta and vs data file
	{
		printf("== zeta(3): binary splitting vs mpfr_zeta (20000 bits) and data/zeta/zeta3.txt\n");
		Ival::prec = 40000;
		Ival a = rig::zeta3BS(40000, 2);
		Ival b = rig::zetaMpfr(3);
		bool overlap = mpfr_cmp(a.lo, b.hi) <= 0 && mpfr_cmp(b.lo, a.hi) <= 0;
		check(overlap, "enclosures overlap");
		printf("  log10 widths: bs %.1f mpfr %.1f\n", a.log10Width(), b.log10Width());
		// compare first 9990 digits to the data file
		FILE* f = fopen("data/zeta/zeta3.txt", "r");
		if (f)
		{
			std::string s; int c; while ((c = fgetc(f)) != EOF) if (c != '\n' && c != '\r' && c != ' ') s.push_back((char)c);
			fclose(f);
			mpfr_t v; mpfr_init2(v, 40000);
			mpfr_set(v, a.lo, MPFR_RNDN);
			char* buf = nullptr; mpfr_exp_t ex;
			buf = mpfr_get_str(nullptr, &ex, 10, 9995, v, MPFR_RNDN);
			std::string d1(buf); mpfr_free_str(buf);
			std::string d2; for (char ch : s) if (isdigit((unsigned char)ch)) d2.push_back(ch);
			size_t agree = 0; while (agree < d1.size() && agree < d2.size() && d1[agree] == d2[agree]) ++agree;
			printf("  file digits=%zu, agreement of bs value with file: %zu digits (first 9990 expected)\n", d2.size(), agree);
			check(agree >= 9990, "bs zeta(3) matches data/zeta/zeta3.txt for 9990 digits");
			mpfr_clear(v);
		}
		else printf("  (data file not found, skipped)\n");
	}
	printf("== validation %s (%d failures)\n", g_fail == 0 ? "PASSED" : "FAILED", g_fail);
	return g_fail == 0 ? 0 : 1;
}

int main(int argc, char** argv)
{
	if (argc >= 2 && !strcmp(argv[1], "val")) return runVal();
	if (argc >= 3 && !strcmp(argv[1], "ztime"))
	{
		const long digits = atol(argv[2]);
		Ival::prec = (mpfr_prec_t)std::ceil(digits * 3.3219280948873623) + 64;
		for (int s : { 3, 5, 7 })
		{
			auto t0 = Clock::now();
			Ival z = rig::zetaMpfr(s);
			printf("mpfr_zeta_ui(%d) at %ld digits: %.2f s (width 10^%.1f)\n", s, digits, since(t0), z.log10Width());
			fflush(stdout);
		}
		return 0;
	}
	if (argc >= 3 && !strcmp(argv[1], "zeta3cmp"))
	{
		const long digits = atol(argv[2]);
		Ival::prec = (mpfr_prec_t)std::ceil(digits * 3.3219280948873623) + 64;
		auto t0 = Clock::now();
		Ival a = rig::zeta3BS(Ival::prec);
		printf("zeta3 binary splitting: %.2f s (width 10^%.1f)\n", since(t0), a.log10Width());
		t0 = Clock::now();
		Ival b = rig::zetaMpfr(3);
		printf("mpfr_zeta_ui(3): %.2f s (width 10^%.1f)\n", since(t0), b.log10Width());
		const bool overlap = mpfr_cmp(a.lo, b.hi) <= 0 && mpfr_cmp(b.lo, a.hi) <= 0;
		// stronger: the two midpoints agree to ~digits
		mpfr_t d; mpfr_init2(d, 64);
		mpfr_sub(d, a.lo, b.lo, MPFR_RNDN); mpfr_abs(d, d, MPFR_RNDN);
		printf("enclosures overlap: %s ; |a.lo-b.lo| = %s\n", overlap ? "yes" : "NO", [&] { static char buf[64]; mpfr_snprintf(buf, 64, "%.3Re", d); return buf; }());
		return overlap ? 0 : 1;
	}
	if (argc >= 3 && !strcmp(argv[1], "scan"))
	{
		// zeta3 / (e^r pi^s), r = r2/2, s = s2/2, |r2|,|s2| <= 2*maxAbs (default maxAbs=3 -> 13x13 = 169 targets)
		const long digits = atol(argv[2]);
		const int maxAbs = argc >= 4 ? atoi(argv[3]) : 3;
		const int M = 2 * maxAbs;
		Ival::prec = (mpfr_prec_t)std::ceil(digits * 3.3219280948873623) + 64;
		auto t0 = Clock::now();
		Ival z3 = rig::zetaI(3, true), sp = sqrtI(rig::piI()), eh = rig::expHalfI(1);
		std::vector<Ival> pe(2 * M + 1), ps(2 * M + 1);
		for (int k = -M; k <= M; ++k) { pe[k + M] = rig::powSI(eh, k); ps[k + M] = rig::powSI(sp, k); }
		printf("scan zeta3/(e^r pi^s), r,s half-integers |.|<=%d, %ld digits; base enclosures %.1f s\n", maxAbs, digits, since(t0));
		int nOk = 0, nTot = 0; double minB = 1e300, maxB = -1e300;
		for (int r2 = -M; r2 <= M; ++r2)
			for (int s2 = -M; s2 <= M; ++s2)
			{
				auto t1 = Clock::now();
				Ival x = z3 / (pe[r2 + M] * ps[s2 + M]);
				Frac lo, hi; ivalToFracs(x, lo, hi);
				CfResult R = analyze(lo, hi, 2);
				const bool ok = R.kUsed >= 0 && R.claimOk && R.dminOk;
				const double lb = ok ? log10Z(R.bound) : -1;
				++nTot; if (ok) { ++nOk; minB = std::min(minB, lb); maxB = std::max(maxB, lb); }
				printf("r=%+.1f s=%+.1f: N=%ld k=%ld backoff=%s claim=%s log10q>=%.2f log10dmin=%.2f (%.1fs)\n", r2 / 2.0, s2 / 2.0, R.N, R.kUsed, R.convInside ? "yes" : "no", ok ? "PASS" : "FAIL", lb, log10Z(R.dmin), since(t1));
				fflush(stdout);
			}
		printf("SUMMARY: %d of %d targets certified; log10 q bound in [%.2f, %.2f] (digits %ld); total %.1f s\n", nOk, nTot, minB, maxB, digits, since(t0));
		return nOk == nTot ? 0 : 1;
	}
	if (argc >= 3)
	{
		const std::string name = argv[1];
		const long digits = atol(argv[2]);
		std::string mode = argc >= 4 ? argv[3] : "";
		Ival::prec = (mpfr_prec_t)std::ceil(digits * 3.3219280948873623) + 64;
		const bool bs = (mode == "bs") || (mode.empty() && digits >= 200000);
		auto t0 = Clock::now();
		Ival x;
		if (!rig::scalarTarget(name, x, bs)) { fprintf(stderr, "unknown target %s\n", name.c_str()); return 2; }
		printf("enclosure computed in %.1f s (zeta3 via %s)\n", since(t0), bs ? "binary splitting" : "mpfr_zeta");
		fflush(stdout);
		Frac lo, hi; ivalToFracs(x, lo, hi);
		double tCf = 0, tTree = 0;
		CfResult R = analyze(lo, hi, 2, &tCf, &tTree);
		printf("(CF expansion %.1f s, convergent tree %.1f s)\n", tCf, tTree);
		printResult(name, digits, x, R, since(t0));
		return (R.claimOk && R.dminOk) ? 0 : 1;
	}
	fprintf(stderr, "usage: see header of cf_bound.cpp\n");
	return 2;
}
