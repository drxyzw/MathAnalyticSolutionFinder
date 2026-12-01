#pragma once
// High-precision Bessel moments IKM(a,b;c) = int_0^inf I0(t)^a K0(t)^b t^c dt (b > a, c >= 1 odd).
#include <vector>
#include <array>
#include <map>

#if __has_include(<gmp_util.h>)
#include <gmp_util.h>
#else
#include <mpreal.h>
#endif

namespace bessel
{
	using mpfr::mpreal;

	// Request moments IKM(a,b;c) for odd c = 1,3,...,cmax.
	struct Request { int a, b, cmax; };

	struct MomentTable
	{
		int digits = 0;           // digits requested
		double agreeDigits = 0;   // min over moments of -log10 |fine - coarse| / |fine| (coarse = every other node)
		double secs = 0;
		long nodes = 0;
		int stepsPerUnit = 0;
		std::map<std::array<int, 3>, mpreal> v;    // fine-grid values, precision digits2bits(digits)
		const mpreal& get(int a, int b, int c) const { return v.at({ a, b, c }); }
	};

	// I0(t), K0(t) to about `digits` correct digits (relative); guard precision added internally.
	void I0K0(mpreal& i0, mpreal& k0, const mpreal& t, int digits);

	// Double-exponential-type trapezoid in x with t = exp(x - e^{-x}). Node spacing 1/stepsPerUnit
	// (stepsPerUnit = ceil(stepFactor*(digits+20)), made even). All requested moments share nodes.
	MomentTable computeMoments(int digits, const std::vector<Request>& reqs, int threads = 10, double stepFactor = 1.0);
}
