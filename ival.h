#pragma once
// Minimal rigorous interval arithmetic on MPFR (directed rounding, no mpreal).
// An Ival is [lo, hi] with lo <= hi; every operation returns an interval that contains the exact result
// for any choice of operands inside the argument intervals.
// All intervals are created at the global precision Ival::prec (set it before creating objects).
// MPFR functions used here (add, sub, mul, div, sqrt, zeta_ui, const_pi) are correctly rounded
// w.r.t. the requested rounding mode, so the RNDD / RNDU results are valid lower / upper bounds.

#if __has_include(<gmp_util.h>)
#include <gmp_util.h>
#else
#include <mpreal.h>   // must come before mpfr.h (defines MPFR_USE_NO_MACRO)
#endif
#include <gmp.h>
#include <mpfr.h>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

struct Ival
{
	static inline mpfr_prec_t prec = 256;
	mpfr_t lo, hi;

	Ival() { mpfr_init2(lo, prec); mpfr_init2(hi, prec); mpfr_set_zero(lo, 1); mpfr_set_zero(hi, 1); }
	Ival(const Ival& o)
	{
		mpfr_init2(lo, mpfr_get_prec(o.lo)); mpfr_init2(hi, mpfr_get_prec(o.hi));
		mpfr_set(lo, o.lo, MPFR_RNDN); mpfr_set(hi, o.hi, MPFR_RNDN); // same precision: exact
	}
	Ival(Ival&& o) noexcept
	{
		mpfr_init2(lo, 2); mpfr_init2(hi, 2);
		mpfr_swap(lo, o.lo); mpfr_swap(hi, o.hi);
	}
	Ival& operator=(const Ival& o)
	{
		if (this != &o)
		{
			mpfr_set_prec(lo, mpfr_get_prec(o.lo)); mpfr_set_prec(hi, mpfr_get_prec(o.hi));
			mpfr_set(lo, o.lo, MPFR_RNDN); mpfr_set(hi, o.hi, MPFR_RNDN);
		}
		return *this;
	}
	Ival& operator=(Ival&& o) noexcept { mpfr_swap(lo, o.lo); mpfr_swap(hi, o.hi); return *this; }
	~Ival() { mpfr_clear(lo); mpfr_clear(hi); }

	static Ival fromInt(long v) { Ival r; mpfr_set_si(r.lo, v, MPFR_RNDD); mpfr_set_si(r.hi, v, MPFR_RNDU); return r; }
	static Ival fromZ(const mpz_t z) { Ival r; mpfr_set_z(r.lo, z, MPFR_RNDD); mpfr_set_z(r.hi, z, MPFR_RNDU); return r; }
	// Enclosure of a value that is known to lie within `ulps` units in the last place of the MPFR number v.
	static Ival aroundUlp(const mpfr_t v, int ulps)
	{
		Ival r;
		mpfr_set(r.lo, v, MPFR_RNDD); mpfr_set(r.hi, v, MPFR_RNDU);
		for (int i = 0; i < ulps; ++i) { mpfr_nextbelow(r.lo); mpfr_nextabove(r.hi); }
		return r;
	}
	static Ival hull(const mpfr_t a, const mpfr_t b)
	{
		Ival r; mpfr_set(r.lo, a, MPFR_RNDD); mpfr_set(r.hi, b, MPFR_RNDU); return r;
	}

	bool positive() const { return mpfr_sgn(lo) > 0; }
	bool negative() const { return mpfr_sgn(hi) < 0; }
	bool containsZero() const { return mpfr_sgn(lo) <= 0 && mpfr_sgn(hi) >= 0; }
	// Upper bound on |x| for x in the interval.
	void absUpper(mpfr_t out) const
	{
		mpfr_t a; mpfr_init2(a, 2);
		// out is assumed to have its own precision; round upward
		mpfr_abs(out, lo, MPFR_RNDU);
		mpfr_abs(a, hi, MPFR_RNDU);
		if (mpfr_cmp(a, out) > 0) mpfr_set(out, a, MPFR_RNDU);
		mpfr_clear(a);
	}
	// log10 of the width (approximate, for diagnostics)
	double log10Width() const
	{
		mpfr_t w; mpfr_init2(w, 64);
		mpfr_sub(w, hi, lo, MPFR_RNDU);
		double r;
		if (mpfr_zero_p(w)) r = -1e300;
		else
		{
			mpfr_log10(w, w, MPFR_RNDN);
			r = mpfr_get_d(w, MPFR_RNDN);
		}
		mpfr_clear(w);
		return r;
	}
	double midD() const { return mpfr_get_d(hi, MPFR_RNDN); }
};

inline Ival operator+(const Ival& a, const Ival& b)
{
	Ival r; mpfr_add(r.lo, a.lo, b.lo, MPFR_RNDD); mpfr_add(r.hi, a.hi, b.hi, MPFR_RNDU); return r;
}
inline Ival operator-(const Ival& a, const Ival& b)
{
	Ival r; mpfr_sub(r.lo, a.lo, b.hi, MPFR_RNDD); mpfr_sub(r.hi, a.hi, b.lo, MPFR_RNDU); return r;
}
inline Ival operator-(const Ival& a)
{
	Ival r; mpfr_neg(r.lo, a.hi, MPFR_RNDD); mpfr_neg(r.hi, a.lo, MPFR_RNDU); return r;
}
inline Ival operator*(const Ival& a, const Ival& b)
{
	Ival r;
	const int sa = mpfr_sgn(a.lo) >= 0 ? 1 : (mpfr_sgn(a.hi) <= 0 ? -1 : 0);
	const int sb = mpfr_sgn(b.lo) >= 0 ? 1 : (mpfr_sgn(b.hi) <= 0 ? -1 : 0);
	if (sa == 1 && sb == 1) { mpfr_mul(r.lo, a.lo, b.lo, MPFR_RNDD); mpfr_mul(r.hi, a.hi, b.hi, MPFR_RNDU); }
	else if (sa == -1 && sb == -1) { mpfr_mul(r.lo, a.hi, b.hi, MPFR_RNDD); mpfr_mul(r.hi, a.lo, b.lo, MPFR_RNDU); }
	else if (sa == 1 && sb == -1) { mpfr_mul(r.lo, a.hi, b.lo, MPFR_RNDD); mpfr_mul(r.hi, a.lo, b.hi, MPFR_RNDU); }
	else if (sa == -1 && sb == 1) { mpfr_mul(r.lo, a.lo, b.hi, MPFR_RNDD); mpfr_mul(r.hi, a.hi, b.lo, MPFR_RNDU); }
	else
	{
		// general case: min / max of the four products
		mpfr_t p[4]; for (auto& q : p) mpfr_init2(q, Ival::prec);
		mpfr_mul(p[0], a.lo, b.lo, MPFR_RNDD); mpfr_mul(p[1], a.lo, b.hi, MPFR_RNDD);
		mpfr_mul(p[2], a.hi, b.lo, MPFR_RNDD); mpfr_mul(p[3], a.hi, b.hi, MPFR_RNDD);
		mpfr_set(r.lo, p[0], MPFR_RNDD);
		for (int i = 1; i < 4; ++i) if (mpfr_cmp(p[i], r.lo) < 0) mpfr_set(r.lo, p[i], MPFR_RNDD);
		mpfr_mul(p[0], a.lo, b.lo, MPFR_RNDU); mpfr_mul(p[1], a.lo, b.hi, MPFR_RNDU);
		mpfr_mul(p[2], a.hi, b.lo, MPFR_RNDU); mpfr_mul(p[3], a.hi, b.hi, MPFR_RNDU);
		mpfr_set(r.hi, p[0], MPFR_RNDU);
		for (int i = 1; i < 4; ++i) if (mpfr_cmp(p[i], r.hi) > 0) mpfr_set(r.hi, p[i], MPFR_RNDU);
		for (auto& q : p) mpfr_clear(q);
	}
	return r;
}
// Interval times exact integer.
inline Ival mulZ(const Ival& a, const mpz_t z)
{
	Ival r;
	if (mpz_sgn(z) >= 0) { mpfr_mul_z(r.lo, a.lo, z, MPFR_RNDD); mpfr_mul_z(r.hi, a.hi, z, MPFR_RNDU); }
	else { mpfr_mul_z(r.lo, a.hi, z, MPFR_RNDD); mpfr_mul_z(r.hi, a.lo, z, MPFR_RNDU); }
	return r;
}
// Division; requires that b does not contain zero (checked by the caller via b.positive() || b.negative()).
inline Ival operator/(const Ival& a, const Ival& b)
{
	if (b.containsZero()) throw std::runtime_error("Ival: division by interval containing zero");
	Ival r;
	mpfr_t p[4]; for (auto& q : p) mpfr_init2(q, Ival::prec);
	mpfr_div(p[0], a.lo, b.lo, MPFR_RNDD); mpfr_div(p[1], a.lo, b.hi, MPFR_RNDD);
	mpfr_div(p[2], a.hi, b.lo, MPFR_RNDD); mpfr_div(p[3], a.hi, b.hi, MPFR_RNDD);
	mpfr_set(r.lo, p[0], MPFR_RNDD);
	for (int i = 1; i < 4; ++i) if (mpfr_cmp(p[i], r.lo) < 0) mpfr_set(r.lo, p[i], MPFR_RNDD);
	mpfr_div(p[0], a.lo, b.lo, MPFR_RNDU); mpfr_div(p[1], a.lo, b.hi, MPFR_RNDU);
	mpfr_div(p[2], a.hi, b.lo, MPFR_RNDU); mpfr_div(p[3], a.hi, b.hi, MPFR_RNDU);
	mpfr_set(r.hi, p[0], MPFR_RNDU);
	for (int i = 1; i < 4; ++i) if (mpfr_cmp(p[i], r.hi) > 0) mpfr_set(r.hi, p[i], MPFR_RNDU);
	for (auto& q : p) mpfr_clear(q);
	return r;
}
// Square of an interval (tight when it straddles zero).
inline Ival sqr(const Ival& a)
{
	Ival r;
	if (mpfr_sgn(a.lo) >= 0) { mpfr_mul(r.lo, a.lo, a.lo, MPFR_RNDD); mpfr_mul(r.hi, a.hi, a.hi, MPFR_RNDU); }
	else if (mpfr_sgn(a.hi) <= 0) { mpfr_mul(r.lo, a.hi, a.hi, MPFR_RNDD); mpfr_mul(r.hi, a.lo, a.lo, MPFR_RNDU); }
	else
	{
		mpfr_set_zero(r.lo, 1);
		mpfr_t t; mpfr_init2(t, Ival::prec);
		mpfr_mul(r.hi, a.lo, a.lo, MPFR_RNDU);
		mpfr_mul(t, a.hi, a.hi, MPFR_RNDU);
		if (mpfr_cmp(t, r.hi) > 0) mpfr_set(r.hi, t, MPFR_RNDU);
		mpfr_clear(t);
	}
	return r;
}
// Square root; requires a.lo >= 0 (otherwise throws).
inline Ival sqrtI(const Ival& a)
{
	if (mpfr_sgn(a.lo) < 0) throw std::runtime_error("Ival: sqrt of interval containing negative numbers");
	Ival r; mpfr_sqrt(r.lo, a.lo, MPFR_RNDD); mpfr_sqrt(r.hi, a.hi, MPFR_RNDU); return r;
}
