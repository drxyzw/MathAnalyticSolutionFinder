#pragma once
// Rigorous enclosures (Ival) of the constants used by cf_bound.cpp and pslq_cert.cpp.
// All values are computed independently of the PSLQ code, from their definitions, with MPFR
// (correctly rounded; we additionally widen by 2 ulp) or exact binary splitting (zeta(3)).

#include "ival.h"
#include <future>
#include <map>
#include <cstdio>
#include <cmath>

namespace rig
{
	// ---------------- Amdeberhan-Zeilberger series for zeta(3) by exact binary splitting ----------------
	// zeta(3) = (1/64) sum_{n>=0} (-1)^n (205 n^2 + 250 n + 77) (n!)^10 / ((2n+1)!)^5.
	// t_n = (-1)^n c(n) a_n with a_n = prod_{k=1}^n k^5 / (32 (2k+1)^5) (a_n/a_{n-1} = n^10/(2n(2n+1))^5).
	// Tail bound: a_n/a_{n-1} < 2^-10 (since n/(2(2n+1)) < 1/4), and c(n+1)/c(n) <= c(1)/c(0) = 532/77 < 6.92,
	// so |t_{n+1}|/|t_n| < 6.92 * 2^-10 < 1 for all n >= 0: |t_n| is strictly decreasing, the series alternates,
	// hence |sum_{n>=N} t_n| <= |t_N| <= c(N) 2^(-10 N).  We choose N with bitlength(c(N)) <= 10 N - bits - 10,
	// which gives tail < 2^-(bits+10).
	struct BS { mpz_t P, Q, T; BS() { mpz_init(P); mpz_init(Q); mpz_init(T); } ~BS() { mpz_clear(P); mpz_clear(Q); mpz_clear(T); } };

	inline void bsLeaf(BS& r, unsigned long n)
	{
		mpz_t t; mpz_init(t);
		if (n == 0) { mpz_set_ui(r.P, 1); mpz_set_ui(r.Q, 1); mpz_set_ui(r.T, 77); }
		else
		{
			mpz_ui_pow_ui(r.P, n, 5); mpz_neg(r.P, r.P);
			mpz_set_ui(t, 2 * n + 1); mpz_pow_ui(r.Q, t, 5); mpz_mul_ui(r.Q, r.Q, 32);
			mpz_set_ui(t, 205 * n * n + 250 * n + 77);   // n < 2^31 fits
			mpz_mul(r.T, t, r.P);
		}
		mpz_clear(t);
	}
	// range [a, b)
	inline void bsRange(BS& r, unsigned long a, unsigned long b, int depth)
	{
		if (b - a == 1) { bsLeaf(r, a); return; }
		const unsigned long m = (a + b) / 2;
		BS l, rr;
		if (depth > 0)
		{
			auto f = std::async(std::launch::async, [&] { bsRange(l, a, m, depth - 1); });
			bsRange(rr, m, b, depth - 1);
			f.get();
		}
		else { bsRange(l, a, m, 0); bsRange(rr, m, b, 0); }
		// T = Q2 T1 + P1 T2 ; P = P1 P2 ; Q = Q1 Q2
		mpz_t t; mpz_init(t);
		mpz_mul(r.T, rr.Q, l.T);
		mpz_mul(t, l.P, rr.T);
		mpz_add(r.T, r.T, t);
		mpz_mul(r.P, l.P, rr.P);
		mpz_mul(r.Q, l.Q, rr.Q);
		mpz_clear(t);
	}
	// Enclosure of zeta(3) at Ival::prec bits (width ~ 2^-(prec-8)).
	inline Ival zeta3BS(mpfr_prec_t bits, int depth = 3)
	{
		unsigned long N = (bits > 200) ? (unsigned long)((bits - 100) / 10) : 2;
		for (;; ++N)
		{
			mpz_t c; mpz_init_set_ui(c, 205 * N * N + 250 * N + 77);
			const long bl = (long)mpz_sizeinbase(c, 2);
			mpz_clear(c);
			if (bl <= 10 * (long)N - (long)bits - 10) break;
		}
		BS s;
		bsRange(s, 0, N, depth);
		// S_N = T/Q ; X = floor(T 2^bits / Q); S_N in [X/2^bits, (X+1)/2^bits); tail < 2^-(bits+10) < 2^-bits
		mpz_t X; mpz_init(X);
		mpz_mul_2exp(X, s.T, bits);
		mpz_fdiv_q(X, X, s.Q);
		// zeta3 in [(X-1)/2^(bits+6), (X+2)/2^(bits+6)]
		Ival r;
		mpz_t t; mpz_init(t);
		mpz_sub_ui(t, X, 1); mpfr_set_z(r.lo, t, MPFR_RNDD); mpfr_div_2ui(r.lo, r.lo, bits + 6, MPFR_RNDD);
		mpz_add_ui(t, X, 2); mpfr_set_z(r.hi, t, MPFR_RNDU); mpfr_div_2ui(r.hi, r.hi, bits + 6, MPFR_RNDU);
		mpz_clear(t); mpz_clear(X);
		return r;
	}

	// ---------------- MPFR based enclosures ----------------
	inline Ival zetaMpfr(int s)
	{
		mpfr_t v; mpfr_init2(v, Ival::prec);
		mpfr_zeta_ui(v, s, MPFR_RNDN);
		Ival r = Ival::aroundUlp(v, 2);
		mpfr_clear(v);
		return r;
	}
	inline Ival zetaI(int s, bool bs = false)
	{
		if (s == 3 && bs) return zeta3BS(Ival::prec);
		return zetaMpfr(s);
	}
	inline Ival piI()
	{
		mpfr_t v; mpfr_init2(v, Ival::prec);
		mpfr_const_pi(v, MPFR_RNDN);
		Ival r = Ival::aroundUlp(v, 2);
		mpfr_clear(v);
		return r;
	}
	inline Ival eI()
	{
		Ival r; mpfr_t one; mpfr_init2(one, 8); mpfr_set_ui(one, 1, MPFR_RNDN);
		mpfr_exp(r.lo, one, MPFR_RNDD); mpfr_exp(r.hi, one, MPFR_RNDU); mpfr_clear(one);
		return r;
	}
	inline Ival powI(const Ival& x, int k)
	{
		Ival r = Ival::fromInt(1);
		for (int i = 0; i < k; ++i) r = r * x;
		return r;
	}


	// ---------------- constants and monotone functions (E2) ----------------
	inline Ival constI(int(*f)(mpfr_t, mpfr_rnd_t))
	{
		mpfr_t v; mpfr_init2(v, Ival::prec);
		f(v, MPFR_RNDN);
		Ival r = Ival::aroundUlp(v, 2);   // correctly rounded constants; +-2 ulp
		mpfr_clear(v);
		return r;
	}
	inline Ival eulerI() { return constI(mpfr_const_euler); }
	inline Ival catalanI() { return constI(mpfr_const_catalan); }
	inline Ival log2I() { return constI(mpfr_const_log2); }
	// f applied to the endpoints of a monotone function on the interval, directed rounding, widened by 1 ulp.
	// inc: true if increasing on the interval (the caller guarantees monotonicity there).
	typedef int (*MpfrFn)(mpfr_t, const mpfr_t, mpfr_rnd_t);
	inline Ival monoI(MpfrFn f, const Ival& x, bool inc)
	{
		Ival r;
		f(r.lo, inc ? x.lo : x.hi, MPFR_RNDD);
		f(r.hi, inc ? x.hi : x.lo, MPFR_RNDU);
		mpfr_nextbelow(r.lo); mpfr_nextabove(r.hi);
		return r;
	}
	// exp (increasing everywhere), log (increasing, x>0), cos (decreasing on [0,pi]), tan (increasing on [0,pi/2)).
	inline Ival expI(const Ival& x) { return monoI(mpfr_exp, x, true); }
	inline Ival logI(const Ival& x)
	{
		if (!x.positive()) throw std::runtime_error("logI: nonpositive");
		return monoI(mpfr_log, x, true);
	}
	inline Ival cosI(const Ival& x)
	{
		if (mpfr_sgn(x.lo) < 0 || mpfr_cmp_ui(x.hi, 3) > 0) throw std::runtime_error("cosI: outside [0,3]");
		return monoI(mpfr_cos, x, false);
	}
	inline Ival tanI(const Ival& x)
	{
		if (mpfr_sgn(x.lo) < 0 || mpfr_cmp_d(x.hi, 1.5) > 0) throw std::runtime_error("tanI: outside [0,1.5]");
		return monoI(mpfr_tan, x, true);
	}
	// exponent via exp of an exact rational n/2 (n integer): e^(n/2)
	inline Ival expHalfI(long n)
	{
		Ival r;
		mpfr_t t; mpfr_init2(t, Ival::prec);
		mpfr_set_si(t, n, MPFR_RNDN); mpfr_div_2ui(t, t, 1, MPFR_RNDN);   // exact
		mpfr_exp(r.lo, t, MPFR_RNDD); mpfr_exp(r.hi, t, MPFR_RNDU);
		mpfr_clear(t);
		return r;
	}
	// base^k for integer k (negative k: reciprocal of the positive power)
	inline Ival powSI(const Ival& x, int k)
	{
		if (k >= 0) return powI(x, k);
		return Ival::fromInt(1) / powI(x, -k);
	}
	inline long parseSigned(const std::string& t) { return (t[0] == 'm') ? -atol(t.c_str() + 1) : atol(t.c_str()); }

	// Named scalar targets (names contain no special characters).
	//   z3 z5 z7 ; z3_pi3 z5_pi5 z7_pi7 z3_pi2 z5_pi4 ; z3z7_z5sq (zeta3 zeta7/zeta5^2) ; z3sq_piz5 (zeta3^2/(pi zeta5))
	//   phi_cbrt2 = (1+sqrt5)/2 + 2^(1/3)   (algebraic of degree 6; validation)
	inline bool scalarTarget(const std::string& name, Ival& out, bool bsZ3)
	{
		if (name == "z3") { out = zetaI(3, bsZ3); return true; }
		if (name == "z5") { out = zetaI(5); return true; }
		if (name == "z7") { out = zetaI(7); return true; }
		if (name == "z3_pi3") { Ival p = piI(); out = zetaI(3, bsZ3) / (p * p * p); return true; }
		if (name == "z5_pi5") { Ival p = piI(); out = zetaI(5) / powI(p, 5); return true; }
		if (name == "z7_pi7") { Ival p = piI(); out = zetaI(7) / powI(p, 7); return true; }
		if (name == "z3_pi2") { Ival p = piI(); out = zetaI(3, bsZ3) / (p * p); return true; }
		if (name == "z5_pi4") { Ival p = piI(); out = zetaI(5) / powI(p, 4); return true; }
		if (name == "z3z7_z5sq") { Ival z5 = zetaI(5); out = zetaI(3, bsZ3) * zetaI(7) / (z5 * z5); return true; }
		if (name == "z3sq_piz5") { Ival z3 = zetaI(3, bsZ3); out = z3 * z3 / (piI() * zetaI(5)); return true; }
		if (name == "exp_z3") { out = expI(zetaI(3, bsZ3)); return true; }
		if (name == "cos_z3") { out = cosI(zetaI(3, bsZ3)); return true; }
		if (name == "tan_z3") { out = tanI(zetaI(3, bsZ3)); return true; }
		if (name == "log_z3") { out = logI(zetaI(3, bsZ3)); return true; }
		if (name == "z3_gamma") { out = zetaI(3, bsZ3) / eulerI(); return true; }
		if (name == "z3_e") { out = zetaI(3, bsZ3) / expHalfI(2); return true; }
		if (name == "z3_log2") { out = zetaI(3, bsZ3) / log2I(); return true; }
		if (name == "z3_G") { out = zetaI(3, bsZ3) / catalanI(); return true; }
		if (name == "z3_piG") { out = zetaI(3, bsZ3) / (piI() * catalanI()); return true; }
		if (name == "z3_pi2log2") { Ival p = piI(); out = zetaI(3, bsZ3) / (p * p * log2I()); return true; }
		if (name.rfind("z3_er_pis_", 0) == 0)   // z3_er_pis_<r2>_<s2>: zeta3/(e^(r2/2) pi^(s2/2)), m = minus
		{
			const size_t u = name.rfind('_');
			const long r2 = parseSigned(name.substr(10, u - 10)), s2 = parseSigned(name.substr(u + 1));
			Ival sp = sqrtI(piI());
			out = zetaI(3, bsZ3) / (expHalfI(r2) * powSI(sp, (int)s2));
			return true;
		}
		if (name == "phi_cbrt2")
		{
			Ival five = Ival::fromInt(5), two = Ival::fromInt(2), one = Ival::fromInt(1);
			Ival phi = (one + sqrtI(five)) / two;
			Ival c; mpfr_t t; mpfr_init2(t, 8); mpfr_set_ui(t, 2, MPFR_RNDN);
			mpfr_cbrt(c.lo, t, MPFR_RNDD); mpfr_cbrt(c.hi, t, MPFR_RNDU); mpfr_clear(t);
			out = phi + c;
			return true;
		}
		return false;
	}
}
