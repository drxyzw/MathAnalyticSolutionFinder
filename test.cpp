#include <random>
#include <filesystem>
#include <string>
#include <numeric>
#include <atomic>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <thread>
#include <mutex>
#include <chrono>
#include <functional>
#include <array>
#include <map>
#include <memory>
#include <set>
#include <cstdio>
#include <sstream>
#include <gmpxx.h>
#include "check_recurring_decimal.h"
#include "pslq.h"
#include "bessel.h"
#include "test.h"

using mutex_t = std::mutex;
mutex_t mutex;

void test_mpreal()
{
	//const int digits = 500;

	mpreal::set_default_prec(mpfr::digits2bits(digits));

	const mpreal pi = mpfr::const_pi();

	std::cout.precision(digits);

	std::cout << "pi = " << pi << std::endl;

	std::fstream fs;

	fs.open("pi.txt", std::ios::out);
	fs.precision(digits);
	fs << pi << std::endl;
	fs.close();
	std::cout << std::filesystem::current_path() << std::endl;

	mpreal apery;
	std::fstream fi;
	fi.open("apery.txt", std::ios::in);
	fi.precision(digits);
	fi >> apery;

	std::cout << "apery: " << apery << std::endl;
}

void test_multithreading_trigonometric_functions()
{
	const mpreal pi = mpfr::const_pi();

	std::cout.precision(digits);

	const mpreal pi_over_180 = pi / 180.;

	// conver degree to radian
	auto rad = [&pi_over_180](const auto& x_deg) -> mpreal
		{
			return x_deg * pi_over_180; // in rad
		};

	//std::cout << "sin (45 deg) = " << sin(rad(mpreal(45.))) << std::endl;

	std::thread t1([&rad](auto x)
		{
			std::unique_lock lock(mutex);
			std::cout << "sin (" << x << "deg) = " << sin(rad(mpreal(x))) << std::endl;
		}, mpreal(45.));

	std::thread t2([&rad](auto x)
		{
			std::unique_lock lock(mutex);
			std::cout << "cos (" << x << "deg) = " << sin(rad(mpreal(x))) << std::endl;
		}, mpreal(45.));

	t1.join();
	t2.join();
}

void test_check_recurring_decimal_performance()
{
	mpreal::set_default_prec(mpfr::digits2bits(digits));
	std::cout.precision(digits);

	// const mpreal x = (mpreal)(2.) / (mpreal)(3.);
	// const mpreal x = (mpreal)(7777768117.11) + (mpreal)(2.) / (mpreal)(71.) / (mpreal)(100.);
	// const mpreal x = mpfr::const_pi();
	const mpreal x = mpfr::sqrt(6);
	int p, n;
	auto t0 = std::chrono::steady_clock::now();
	bool r = checkRecurringDecimal(x, p, n);
	auto t1 = std::chrono::steady_clock::now();
	int p_fast, n_fast;
	bool r_fast = checkRecurringDecimalFast(x, p_fast, n_fast);
	auto t2 = std::chrono::steady_clock::now();
	std::cout << "x: " << x << std::endl;
	std::cout << "p: " << p << std::endl;
	std::cout << "n: " << n << std::endl;
	std::cout << "recurring decimal?: " << (r ? "true" : "false") << ", period: " << p << std::endl;
	std::cout << "fast: recurring decimal?: " << (r_fast ? "true" : "false") << ", period: " << p_fast << ", n: " << n_fast
		<< ((r == r_fast && p == p_fast && n == n_fast) ? " (same)" : " (DIFFERENT)") << std::endl;
	std::cout << "elapsed: original " << std::chrono::duration<double, std::milli>(t1 - t0).count() << " ms, fast "
		<< std::chrono::duration<double, std::milli>(t2 - t1).count() << " ms" << std::endl;
}

namespace
{
	std::string polynomialToString(const std::vector<mpreal>& c)
	{
		std::string out;
		for (size_t k = c.size(); k-- > 0;)
		{
			if (c[k] == 0)
				continue;
			const bool neg = c[k] < 0;
			const std::string a = mpfr::abs(c[k]).toString("%.0Rf");
			if (!out.empty())
				out += neg ? " - " : " + ";
			else if (neg)
				out += "-";
			if (k == 0 || a != "1")
				out += a;
			if (k >= 1)
				out += "x";
			if (k >= 2)
				out += "^" + std::to_string(k);
		}
		return out + " = 0";
	}

	void reportPolynomialSearch(const char* name, const mpreal& x, int maxDegree)
	{
		std::cout << "=== " << name << " ===" << std::endl;
		for (int d = 1; d <= maxDegree; ++d)
		{
			const auto t0 = std::chrono::steady_clock::now();
			const PslqResult r = findIntegerPolynomial(x, d);
			const auto t1 = std::chrono::steady_clock::now();
			std::cout << "degree " << d << ": " << toString(r.status) << ", iter " << r.iterations << ", "
				<< std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count() << " ms";
			if (r.status == PslqResult::Status::Found)
			{
				std::cout << "\n    " << polynomialToString(r.relation)
					<< "   (residual " << r.residual.toString("%.3Re") << ")" << std::endl;
				break;
			}
			std::cout << ", no polynomial with |coeffs|_2 < " << r.normBound.toString("%.3Re") << std::endl;
		}
	}
}

void test_pslq_apery_over_pi_cubed()
{
	const int pslqDigits = 1000;
	const int maxDegree = 20;
	mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
	std::cout.precision(50);

	// sanity checks with known algebraic numbers
	reportPolynomialSearch("sqrt(2) + sqrt(3)", mpfr::sqrt(mpreal(2)) + mpfr::sqrt(mpreal(3)), 8);
	reportPolynomialSearch("2^(1/5) + 1", mpfr::pow(mpreal(2), mpreal(1) / 5) + 1, 8);
	reportPolynomialSearch("zeta(2) / pi^2", mpfr::zeta(mpreal(2)) / mpfr::pow(mpfr::const_pi(), 2), 8);

	const mpreal zeta3 = mpfr::zeta(mpreal(3));
	const mpreal pi = mpfr::const_pi();
	const mpreal x = zeta3 / (pi * pi * pi);
	std::cout << "zeta(3)       = " << zeta3 << std::endl;
	std::cout << "zeta(3)/pi^3  = " << x << std::endl;
	reportPolynomialSearch("zeta(3) / pi^3", x, maxDegree);
}

namespace
{
	struct LogBasis
	{
		std::string name; // symbol printed for the base, e.g. "pi", "2", "(1+sqrt2)"
		mpreal log;       // log of the base; for "e" this is 1
	};

	std::string rationalToString(long long num, long long den)
	{
		if (den < 0)
		{
			num = -num;
			den = -den;
		}
		const long long g = std::gcd(num < 0 ? -num : num, den);
		num /= g;
		den /= g;
		return den == 1 ? std::to_string(num) : std::to_string(num) + "/" + std::to_string(den);
	}

	// Searches x = prod_i base_i^(rational_i) via PSLQ on (log x, log base_1, ..., log base_k).
	void reportMultiplicativeSearch(const char* name, const mpreal& x, const std::vector<LogBasis>& basis)
	{
		std::cout << "=== " << name << " ===" << std::endl;
		std::vector<mpreal> v;
		v.push_back(mpfr::log(x));
		for (const auto& b : basis)
			v.push_back(b.log);

		const auto t0 = std::chrono::steady_clock::now();
		const PslqResult r = pslq(v);
		const auto t1 = std::chrono::steady_clock::now();
		std::cout << toString(r.status) << ", iter " << r.iterations << ", "
			<< std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count() << " ms" << std::endl;

		if (r.status != PslqResult::Status::Found)
		{
			std::cout << "    no relation q*log(x) = sum c_i*log(base_i) with |(q, c)|_2 < "
				<< r.normBound.toString("%.3Re") << std::endl;
			return;
		}
		const long long q = r.relation[0].toLLong();
		if (q == 0)
		{
			std::cout << "    relation among basis constants only (x not involved):";
			for (size_t i = 0; i < basis.size(); ++i)
				std::cout << " " << r.relation[i + 1].toLLong() << "*log(" << basis[i].name << ")";
			std::cout << std::endl;
			return;
		}
		// q*log x + sum c_i log b_i = 0  =>  x = prod b_i^(-c_i/q)
		std::cout << "    x =";
		bool first = true;
		for (size_t i = 0; i < basis.size(); ++i)
		{
			const long long c = r.relation[i + 1].toLLong();
			if (c == 0)
				continue;
			std::cout << (first ? " " : " * ") << basis[i].name << "^(" << rationalToString(-c, q) << ")";
			first = false;
		}
		if (first)
			std::cout << " 1";
		std::cout << "   (residual " << r.residual.toString("%.3Re") << ")" << std::endl;
	}
}

// Tests whether zeta(3)/pi^3 = alpha * exp(r) * pi^s with r, s rational and alpha in the
// multiplicative group generated by rational powers of primes and of a few quadratic units.
// (A general algebraic alpha cannot be handled this way: log(alpha) has no finite basis.)
void test_pslq_apery_multiplicative()
{
	const int pslqDigits = 1000;
	mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
	std::cout.precision(50);

	const mpreal pi = mpfr::const_pi();
	const mpreal sqrt2 = mpfr::sqrt(mpreal(2)), sqrt3 = mpfr::sqrt(mpreal(3)), sqrt5 = mpfr::sqrt(mpreal(5));

	std::vector<LogBasis> basis;
	basis.push_back({ "e", mpreal(1) });
	basis.push_back({ "pi", mpfr::log(pi) });
	for (int p : { 2, 3, 5, 7, 11, 13, 17, 19, 23 })
		basis.push_back({ std::to_string(p), mpfr::log(mpreal(p)) });
	basis.push_back({ "((1+sqrt5)/2)", mpfr::log((1 + sqrt5) / 2) });
	basis.push_back({ "(1+sqrt2)", mpfr::log(1 + sqrt2) });
	basis.push_back({ "(2+sqrt3)", mpfr::log(2 + sqrt3) });

	// sanity check: 3^(1/3) * e^(2/5) * pi^(-7/4) * (1+sqrt2)^(1/2) / 7^(2/3)
	const mpreal known = mpfr::cbrt(mpreal(3)) * mpfr::exp(mpreal(2) / 5) * mpfr::pow(pi, mpreal(-7) / 4)
		* mpfr::sqrt(1 + sqrt2) / mpfr::pow(mpreal(7), mpreal(2) / 3);
	reportMultiplicativeSearch("3^(1/3) * e^(2/5) * pi^(-7/4) * (1+sqrt2)^(1/2) * 7^(-2/3)", known, basis);

	const mpreal x = mpfr::zeta(mpreal(3)) / (pi * pi * pi);
	reportMultiplicativeSearch("zeta(3) / pi^3", x, basis);
}

namespace
{
	struct Rational
	{
		long long num, den;
		std::string str() const { return rationalToString(num, den); }
	};

	// All reduced fractions p/q with 1 <= q <= maxDen and |p/q| <= maxAbs, sorted by value.
	std::vector<Rational> enumerateRationals(int maxDen, int maxAbs)
	{
		std::vector<Rational> out;
		for (long long q = 1; q <= maxDen; ++q)
			for (long long p = -maxAbs * q; p <= maxAbs * q; ++p)
				if (std::gcd(p < 0 ? -p : p, q) == 1)
					out.push_back({ p, q });
		std::sort(out.begin(), out.end(), [](const Rational& a, const Rational& b) { return a.num * b.den < b.num * a.den; });
		return out;
	}

	// Searches x = alpha * e^r * pi^s with alpha algebraic of degree <= degree and
	// r, s rational (denominator <= maxDen, |r|, |s| <= maxAbs), by running PSLQ on
	// (1, y, ..., y^degree) for y = x * e^(-r) * pi^(-s) over the whole (r, s) grid.
	// xAtPrec(digits) must return x computed at the given number of digits (used to verify hits).
	template <class XAtPrec>
	void reportAlgebraicExpPiSearch(const char* name, XAtPrec xAtPrec, int pslqDigits, int degree, int maxDen, int maxAbs, bool piGrid = true)
	{
		std::cout << "=== " << name << " ===" << std::endl;
		mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
		const mpreal x = xAtPrec(pslqDigits);
		const mpreal pi = mpfr::const_pi();
		const std::vector<Rational> rats = enumerateRationals(maxDen, maxAbs);
		// without the pi grid, s is fixed to 0
		const std::vector<Rational> ratsS = piGrid ? rats : std::vector<Rational>{ { 0, 1 } };
		const size_t nr = rats.size(), ns = ratsS.size();
		std::vector<mpreal> expMinus(nr), piMinus(ns);
		for (size_t i = 0; i < nr; ++i)
			expMinus[i] = mpfr::exp(-mpreal(rats[i].num) / rats[i].den);
		for (size_t i = 0; i < ns; ++i)
			piMinus[i] = mpfr::pow(pi, -mpreal(ratsS[i].num) / ratsS[i].den);
		const size_t total = nr * ns;
		std::cout << "degree <= " << degree << ", " << pslqDigits << " digits, denominators <= " << maxDen
			<< (piGrid ? ", |r|,|s| <= " : ", |r| <= ") << maxAbs << ": " << total << (piGrid ? " (r, s) pairs" : " values of r (s = 0)") << std::endl;

		std::vector<PslqResult> results(total);
		std::atomic<size_t> next{ 0 }, done{ 0 };
		const unsigned nThreads = std::max(1u, std::thread::hardware_concurrency());
		const auto t0 = std::chrono::steady_clock::now();
		std::vector<std::thread> threads;
		for (unsigned t = 0; t < nThreads; ++t)
		{
			threads.emplace_back([&]()
				{
					mpreal::set_default_prec(mpfr::digits2bits(pslqDigits)); // default precision is thread-local
					for (size_t k; (k = next++) < total;)
					{
						const mpreal y = x * expMinus[k / ns] * piMinus[k % ns];
						results[k] = findIntegerPolynomial(y, degree);
						const size_t d = ++done;
						if (d % 1000 == 0)
						{
							std::unique_lock lock(mutex);
							std::cout << "  " << d << " / " << total << std::endl;
						}
					}
				});
		}
		for (auto& th : threads)
			th.join();
		const auto t1 = std::chrono::steady_clock::now();
		std::cout << "elapsed " << std::chrono::duration_cast<std::chrono::seconds>(t1 - t0).count() << " s" << std::endl;

		// Verify hits at doubled precision; collect the weakest norm bound among the non-hits.
		mpreal minBound = -1;
		size_t minBoundIdx = 0;
		int hits = 0;
		for (size_t k = 0; k < total; ++k)
		{
			PslqResult& r = results[k];
			const Rational& er = rats[k / ns];
			const Rational& ps = ratsS[k % ns];
			if (r.status != PslqResult::Status::Found)
			{
				if (minBound < 0 || r.normBound < minBound)
				{
					minBound = r.normBound;
					minBoundIdx = k;
				}
				continue;
			}
			// PSLQ may return a multiple of the minimal polynomial; retry with increasing degree.
			{
				const mpreal y = x * expMinus[k / ns] * piMinus[k % ns];
				for (int d = 1; d < degree; ++d)
				{
					PslqResult rd = findIntegerPolynomial(y, d);
					if (rd.status == PslqResult::Status::Found)
					{
						r = std::move(rd);
						break;
					}
				}
			}
			mpreal::set_default_prec(mpfr::digits2bits(2 * pslqDigits));
			const mpreal er2 = mpreal(er.num) / er.den, ps2 = mpreal(ps.num) / ps.den;
			const mpreal y2 = xAtPrec(2 * pslqDigits) * mpfr::exp(-er2) * mpfr::pow(mpfr::const_pi(), -ps2);
			mpreal v = 0;
			for (size_t i = r.relation.size(); i-- > 0;)
				v = v * y2 + r.relation[i];
			mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
			const bool genuine = mpfr::abs(v) < mpfr::pow(mpreal(10), -1.5 * pslqDigits);
			hits += genuine;
			std::cout << (genuine ? "  HIT" : "  spurious (failed verification)") << ": r = " << er.str() << ", s = " << ps.str()
				<< ", alpha = x*e^(-r)*pi^(-s) is a root of " << polynomialToString(r.relation)
				<< "   (residual at " << 2 * pslqDigits << " digits: " << mpfr::abs(v).toString("%.3Re") << ")" << std::endl;
		}
		std::cout << hits << " verified hit(s)." << std::endl;
		if (minBound >= 0)
			std::cout << "For every other (r, s): no integer polynomial of degree <= " << degree
				<< " with |coeffs|_2 < " << minBound.toString("%.3Re") << " (weakest at r = " << rats[minBoundIdx / ns].str()
				<< ", s = " << ratsS[minBoundIdx % ns].str() << ")" << std::endl;
	}
}

void test_pslq_apery_algebraic_exp_pi_grid()
{
	std::cout.precision(50);

	// sanity check: (2^(1/3) + 1) * e^(1/2) * pi^(-2/3)
	reportAlgebraicExpPiSearch("(2^(1/3) + 1) * e^(1/2) * pi^(-2/3)  [small grid]", [](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			return (mpfr::cbrt(mpreal(2)) + 1) * mpfr::exp(mpreal(1) / 2) * mpfr::pow(mpfr::const_pi(), mpreal(-2) / 3);
		}, 500, 8, 3, 1);

	reportAlgebraicExpPiSearch("zeta(3) / pi^3", [](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal pi = mpfr::const_pi();
			return mpfr::zeta(mpreal(3)) / (pi * pi * pi);
		}, 500, 8, 6, 6);
}

namespace
{
	// Runs findIntegerPolynomial for every degree 1..maxDegree on each target, in parallel over (target, degree).
	// xAtPrec(digits) must return x at the given number of digits (Found results are re-checked at 2x digits).
	struct PolySearchTarget
	{
		std::string name;
		std::function<mpreal(int)> xAtPrec;
	};

	struct PolySearchSummary
		{
			std::vector<std::vector<PslqResult>> results; // [target][degree]
			std::vector<int> verified;
		};

		PolySearchSummary reportPolynomialSearchParallel(const std::vector<PolySearchTarget>& targets, int pslqDigits, int maxDegree,
			bool onlyMaxDegree = false, unsigned maxThreads = 0)
	{
		mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
		// onlyMaxDegree: run only degree == maxDegree (the vector (1,x,..,x^d) contains every lower-degree polynomial).
		const int minDeg = onlyMaxDegree ? maxDegree : 1;
		const size_t nt = targets.size();
		std::vector<mpreal> xs(nt);
		for (size_t t = 0; t < nt; ++t)
			xs[t] = targets[t].xAtPrec(pslqDigits);

		// jobs: (target, degree), biggest degree first for load balancing
		std::vector<std::pair<size_t, int>> jobs;
		for (int d = maxDegree; d >= minDeg; --d)
			for (size_t t = 0; t < nt; ++t)
				jobs.push_back({ t, d });
		std::vector<std::vector<PslqResult>> results(nt, std::vector<PslqResult>(maxDegree + 1));
		std::vector<std::vector<double>> seconds(nt, std::vector<double>(maxDegree + 1));

		std::atomic<size_t> next{ 0 }, done{ 0 };
		const unsigned nThreads = maxThreads ? maxThreads : std::max(1u, std::thread::hardware_concurrency());
		const auto t0 = std::chrono::steady_clock::now();
		std::vector<std::thread> threads;
		for (unsigned th = 0; th < nThreads; ++th)
		{
			threads.emplace_back([&]()
				{
					mpreal::set_default_prec(mpfr::digits2bits(pslqDigits)); // default precision is thread-local
					for (size_t k; (k = next++) < jobs.size();)
					{
						const auto [t, d] = jobs[k];
						const auto s0 = std::chrono::steady_clock::now();
						results[t][d] = findIntegerPolynomial(xs[t], d);
						seconds[t][d] = std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count();
						const size_t c = ++done;
						std::unique_lock lock(mutex);
						std::cout << "  [" << c << " / " << jobs.size() << "] " << targets[t].name << ", degree " << d << ": "
							<< toString(results[t][d].status) << " (" << static_cast<long>(seconds[t][d] * 1000) << " ms, normBound "
								<< results[t][d].normBound.toString("%.2Re") << ", elapsed "
								<< static_cast<long>(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()) << " s)" << std::endl;
					}
				});
		}
		for (auto& th : threads)
			th.join();
		std::cout << "elapsed " << std::chrono::duration_cast<std::chrono::seconds>(std::chrono::steady_clock::now() - t0).count()
			<< " s" << std::endl;

		std::vector<int> verifiedCounts(nt, 0);
		for (size_t t = 0; t < nt; ++t)
		{
			std::cout << "=== " << targets[t].name << " (" << pslqDigits << " digits) ===" << std::endl;
			int verified = 0;
			for (int d = minDeg; d <= maxDegree; ++d)
			{
				const PslqResult& r = results[t][d];
				std::cout << "degree " << d << ": " << toString(r.status) << ", iter " << r.iterations << ", "
					<< std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::duration<double>(seconds[t][d])).count() << " ms";
				if (r.status != PslqResult::Status::Found)
				{
					std::cout << ", no polynomial with |coeffs|_2 < " << r.normBound.toString("%.3Re") << std::endl;
					continue;
				}
				mpreal::set_default_prec(mpfr::digits2bits(2 * pslqDigits));
				const mpreal x2 = targets[t].xAtPrec(2 * pslqDigits);
				mpreal v = 0;
				for (size_t i = r.relation.size(); i-- > 0;)
					v = v * x2 + r.relation[i];
				const bool genuine = mpfr::abs(v) < mpfr::pow(mpreal(10), -1.5 * pslqDigits);
				mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
				verified += genuine;
				int trueDeg = 0;
				for (size_t i = 0; i < r.relation.size(); ++i)
					if (r.relation[i] != 0) trueDeg = static_cast<int>(i);
				std::cout << (genuine ? "  VERIFIED" : "  SPURIOUS") << " (true degree " << trueDeg << ")\n    " << polynomialToString(r.relation)
					<< "   (residual at " << 2 * pslqDigits << " digits: " << mpfr::abs(v).toString("%.3Re") << ")" << std::endl;
			}
			std::cout << verified << " verified relation(s) for " << targets[t].name << std::endl;
			verifiedCounts[t] = verified;
		}
		return { results, verifiedCounts };
	}
}

void test_pslq_zeta3_zeta5_ratio_parallel(int maxDegree)
{
	const int pslqDigits = 500;
	std::cout.precision(60);
	auto zetaRatio = [](int p, int q)
		{
			return [p, q](int digits)
				{
					mpreal::set_default_prec(mpfr::digits2bits(digits));
					return mpfr::pow(mpfr::zeta(mpreal(3)), mpreal(1) / p) / mpfr::pow(mpfr::zeta(mpreal(5)), mpreal(1) / q);
				};
		};
	reportPolynomialSearchParallel({
		{ "zeta(3)^(1/3) / zeta(5)^(1/5)", zetaRatio(3, 5) },
		{ "zeta(3)^(1/2) / zeta(5)^(1/4)", zetaRatio(2, 4) },
		}, pslqDigits, maxDegree);
}

void test_pslq_zeta3_zeta7_over_zeta5_squared(int pslqDigits, int maxDegree)
{
	std::cout.precision(60);
	reportPolynomialSearchParallel({
		{ "zeta(3) * zeta(7) / zeta(5)^2", [](int digits)
			{
				mpreal::set_default_prec(mpfr::digits2bits(digits));
				const mpreal z5 = mpfr::zeta(mpreal(5));
				return mpfr::zeta(mpreal(3)) * mpfr::zeta(mpreal(7)) / (z5 * z5);
			} },
		}, pslqDigits, maxDegree);
}

void test_pslq_zeta3_zeta7_over_zeta5_squared_exp_grid(int pslqDigits, int degree, int maxDen, int maxAbs)
{
	std::cout.precision(50);

	// sanity check: (2^(1/3) + 1) * e^(5/7)
	reportAlgebraicExpPiSearch("(2^(1/3) + 1) * e^(5/7)  [sanity]", [](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			return (mpfr::cbrt(mpreal(2)) + 1) * mpfr::exp(mpreal(5) / 7);
		}, pslqDigits, degree, maxDen, maxAbs, false);

	reportAlgebraicExpPiSearch("zeta(3) * zeta(7) / zeta(5)^2", [](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal z5 = mpfr::zeta(mpreal(5));
			return mpfr::zeta(mpreal(3)) * mpfr::zeta(mpreal(7)) / (z5 * z5);
		}, pslqDigits, degree, maxDen, maxAbs, false);
}

// Tests whether zeta(3)*zeta(7)/zeta(5)^2 = alpha * e^r with r rational (any denominator) and alpha in the
// multiplicative group generated by rational powers of primes and of a few quadratic units,
// via PSLQ on (log x, 1, log 2, log 3, ..., log units).
void test_pslq_zeta3_zeta7_over_zeta5_squared_multiplicative(int pslqDigits, int maxPrime)
{
	mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
	std::cout.precision(50);

	const mpreal sqrt2 = mpfr::sqrt(mpreal(2)), sqrt3 = mpfr::sqrt(mpreal(3)), sqrt5 = mpfr::sqrt(mpreal(5));
	std::vector<LogBasis> basis;
	basis.push_back({ "e", mpreal(1) });
	for (int p = 2; p <= maxPrime; ++p)
	{
		bool isPrime = true;
		for (int d = 2; d * d <= p && isPrime; ++d)
			isPrime = p % d != 0;
		if (isPrime)
			basis.push_back({ std::to_string(p), mpfr::log(mpreal(p)) });
	}
	basis.push_back({ "((1+sqrt5)/2)", mpfr::log((1 + sqrt5) / 2) });
	basis.push_back({ "(1+sqrt2)", mpfr::log(1 + sqrt2) });
	basis.push_back({ "(2+sqrt3)", mpfr::log(2 + sqrt3) });
	std::cout << "primes <= " << maxPrime << ", " << pslqDigits << " digits, PSLQ vector length " << basis.size() + 1 << std::endl;

	// sanity check with a large-denominator r: 2^(1/3) * e^(357/1000) * (1+sqrt2)^(-1/2) * 11^(3/7)
	const mpreal known = mpfr::cbrt(mpreal(2)) * mpfr::exp(mpreal(357) / 1000) / mpfr::sqrt(1 + sqrt2)
		* mpfr::pow(mpreal(11), mpreal(3) / 7);
	reportMultiplicativeSearch("2^(1/3) * e^(357/1000) * (1+sqrt2)^(-1/2) * 11^(3/7)  [sanity]", known, basis);

	const mpreal z5 = mpfr::zeta(mpreal(5));
	const mpreal x = mpfr::zeta(mpreal(3)) * mpfr::zeta(mpreal(7)) / (z5 * z5);
	reportMultiplicativeSearch("zeta(3) * zeta(7) / zeta(5)^2", x, basis);
}

namespace
{
	// PSLQ on (log b_1, ..., log b_n): searches prod b_i^(c_i) = 1 with integers c_i.
	void reportLogRelationSearch(const char* name, const std::vector<LogBasis>& basis)
	{
		std::cout << "=== " << name << " ===" << std::endl;
		std::vector<mpreal> v;
		for (const auto& b : basis)
			v.push_back(b.log);
		const auto t0 = std::chrono::steady_clock::now();
		const PslqResult r = pslq(v);
		const auto t1 = std::chrono::steady_clock::now();
		std::cout << toString(r.status) << ", iter " << r.iterations << ", "
			<< std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count() << " ms" << std::endl;
		if (r.status != PslqResult::Status::Found)
		{
			std::cout << "    no relation prod base_i^(c_i) = 1 with integer c, |c|_2 < " << r.normBound.toString("%.3Re") << std::endl;
			return;
		}
		std::cout << "    ";
		bool first = true;
		for (size_t i = 0; i < basis.size(); ++i)
		{
			const std::string c = r.relation[i].toString("%.0Rf");
			if (c == "0" || c == "-0")
				continue;
			std::cout << (first ? "" : " * ") << basis[i].name << "^(" << c << ")";
			first = false;
		}
		std::cout << " = 1   (residual " << r.residual.toString("%.3Re") << ")" << std::endl;
	}
}

// PSLQ on (log zeta(3), log zeta(5), log zeta(7), 1, log 2, log 3, ..., log p, log units):
// searches zeta(3)^a * zeta(5)^b * zeta(7)^c = e^r * prod p^(a_p) * units with rational exponents.
void test_pslq_zeta357_multiplicative(int pslqDigits, int maxPrime)
{
	mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
	std::cout.precision(50);

	const mpreal sqrt2 = mpfr::sqrt(mpreal(2)), sqrt3 = mpfr::sqrt(mpreal(3)), sqrt5 = mpfr::sqrt(mpreal(5));
	const mpreal z3 = mpfr::zeta(mpreal(3)), z5 = mpfr::zeta(mpreal(5)), z7 = mpfr::zeta(mpreal(7));
	std::vector<LogBasis> rest;
	rest.push_back({ "e", mpreal(1) });
	for (int p = 2; p <= maxPrime; ++p)
	{
		bool isPrime = true;
		for (int d = 2; d * d <= p && isPrime; ++d)
			isPrime = p % d != 0;
		if (isPrime)
			rest.push_back({ std::to_string(p), mpfr::log(mpreal(p)) });
	}
	rest.push_back({ "((1+sqrt5)/2)", mpfr::log((1 + sqrt5) / 2) });
	rest.push_back({ "(1+sqrt2)", mpfr::log(1 + sqrt2) });
	rest.push_back({ "(2+sqrt3)", mpfr::log(2 + sqrt3) });
	std::cout << "primes <= " << maxPrime << ", " << pslqDigits << " digits, PSLQ vector length " << rest.size() + 3 << std::endl;

	// sanity check: replace zeta(7) by y = zeta(3)^2 * zeta(5)^(-1/3) * 2^(1/3) * e^(357/1000)
	{
		const mpreal y = z3 * z3 / mpfr::cbrt(z5) * mpfr::cbrt(mpreal(2)) * mpfr::exp(mpreal(357) / 1000);
		std::vector<LogBasis> basis{ { "zeta(3)", mpfr::log(z3) }, { "zeta(5)", mpfr::log(z5) }, { "y", mpfr::log(y) } };
		basis.insert(basis.end(), rest.begin(), rest.end());
		reportLogRelationSearch("y = zeta(3)^2 * zeta(5)^(-1/3) * 2^(1/3) * e^(357/1000)  [sanity]", basis);
	}

	std::vector<LogBasis> basis{ { "zeta(3)", mpfr::log(z3) }, { "zeta(5)", mpfr::log(z5) }, { "zeta(7)", mpfr::log(z7) } };
	basis.insert(basis.end(), rest.begin(), rest.end());
	reportLogRelationSearch("zeta(3), zeta(5), zeta(7)", basis);
}

// PSLQ on (log zeta(s_1), ..., log zeta(s_k), [log pi], 1, log 2, ..., log p, log units):
// searches prod zeta(s_i)^(a_i) * pi^b = e^r * prod p^(a_p) * units with rational exponents.
void test_pslq_zeta_multiplicative(int pslqDigits, int maxPrime, const std::vector<int>& zetaArgs, bool includePi, bool includeEuler)
{
	mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
	std::cout.precision(50);

	const mpreal sqrt2 = mpfr::sqrt(mpreal(2)), sqrt3 = mpfr::sqrt(mpreal(3)), sqrt5 = mpfr::sqrt(mpreal(5));
	std::vector<LogBasis> zetas;
	for (int s : zetaArgs)
		zetas.push_back({ "zeta(" + std::to_string(s) + ")", mpfr::log(mpfr::zeta(mpreal(s))) });
	std::vector<LogBasis> rest;
	if (includePi)
		rest.push_back({ "pi", mpfr::log(mpfr::const_pi()) });
	if (includeEuler)
		rest.push_back({ "gamma", mpfr::log(mpfr::const_euler()) });
	rest.push_back({ "e", mpreal(1) });
	for (int p = 2; p <= maxPrime; ++p)
	{
		bool isPrime = true;
		for (int d = 2; d * d <= p && isPrime; ++d)
			isPrime = p % d != 0;
		if (isPrime)
			rest.push_back({ std::to_string(p), mpfr::log(mpreal(p)) });
	}
	rest.push_back({ "((1+sqrt5)/2)", mpfr::log((1 + sqrt5) / 2) });
	rest.push_back({ "(1+sqrt2)", mpfr::log(1 + sqrt2) });
	rest.push_back({ "(2+sqrt3)", mpfr::log(2 + sqrt3) });
	std::cout << "primes <= " << maxPrime << ", " << pslqDigits << " digits, PSLQ vector length "
		<< zetas.size() + rest.size() << std::endl;

	// sanity check: replace the last zeta by y = zeta(s_1)^2 * zeta(s_2)^(-1/3) * pi^(5/4) * 2^(1/3) * e^(357/1000)
	if (zetas.size() >= 3)
	{
		const mpreal z1 = mpfr::zeta(mpreal(zetaArgs[0])), z2 = mpfr::zeta(mpreal(zetaArgs[1]));
		mpreal y = z1 * z1 / mpfr::cbrt(z2) * mpfr::cbrt(mpreal(2)) * mpfr::exp(mpreal(357) / 1000);
		if (includePi)
			y *= mpfr::pow(mpfr::const_pi(), mpreal(5) / 4);
		if (includeEuler)
			y *= mpfr::pow(mpfr::const_euler(), mpreal(-2) / 7);
		std::vector<LogBasis> basis(zetas.begin(), zetas.end() - 1);
		basis.push_back({ "y", mpfr::log(y) });
		basis.insert(basis.end(), rest.begin(), rest.end());
		const std::string name = "y = " + zetas[0].name + "^2 * " + zetas[1].name + "^(-1/3)"
			+ (includePi ? " * pi^(5/4)" : "") + (includeEuler ? " * gamma^(-2/7)" : "") + " * 2^(1/3) * e^(357/1000)  [sanity]";
		reportLogRelationSearch(name.c_str(), basis);
	}

	std::vector<LogBasis> basis = zetas;
	basis.insert(basis.end(), rest.begin(), rest.end());
	std::string name;
	for (const auto& z : zetas)
		name += (name.empty() ? "" : ", ") + z.name;
	if (includePi)
		name += ", pi";
	if (includeEuler)
		name += ", gamma";
	reportLogRelationSearch(name.c_str(), basis);
}

void test_pslq_zeta3_zeta5_ratio(int p, int q)
{
	// x = zeta(3)^(1/p) / zeta(5)^(1/q): search for an integer polynomial P with P(x) = 0
	// via PSLQ on (1, x, ..., x^d) at 500 digits.
	const int pslqDigits = 500;
	const int maxDegree = 24;
	mpreal::set_default_prec(mpfr::digits2bits(pslqDigits));
	std::cout.precision(60);

	const std::string expo = "^(1/" + std::to_string(p) + ") / ";
	const std::string expq = "^(1/" + std::to_string(q) + ")";

	// sanity check with a known algebraic number of the same shape
	const std::string sanityName = "2" + expo + "3" + expq;
	reportPolynomialSearch(sanityName.c_str(),
		mpfr::pow(mpreal(2), mpreal(1) / p) / mpfr::pow(mpreal(3), mpreal(1) / q), maxDegree);

	const mpreal zeta3 = mpfr::zeta(mpreal(3));
	const mpreal zeta5 = mpfr::zeta(mpreal(5));
	const mpreal x = mpfr::pow(zeta3, mpreal(1) / p) / mpfr::pow(zeta5, mpreal(1) / q);
	const std::string name = "zeta(3)" + expo + "zeta(5)" + expq;
	std::cout << name << " = " << x << std::endl;
	reportPolynomialSearch(name.c_str(), x, maxDegree);
}

// Li_3(z) = sum z^k / k^3 for real |z| <= 1/2, at the current default precision.
mpreal polylog3(const mpreal& z)
{
	const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 40);
	mpreal sum = 0, zk = 1;
	for (long k = 1;; ++k)
	{
		zk *= z;
		const mpreal term = zk / mpreal(k * k * k);
		sum += term;
		if (mpfr::abs(term) < eps) break;
	}
	return sum;
}

// PSLQ on the vector computeVector(digits); prints the relation with labels and verifies it at 2*digits.
struct LinearSearchOutcome { bool found = false; bool verified = false; std::string normBound; std::vector<std::string> coeffs; };
LinearSearchOutcome reportLinearRelationSearch(std::ostream& out, const std::string& name, const std::function<std::vector<mpreal>(int digits)>& computeVector,
	const std::vector<std::string>& labels, int digits)
{
	LinearSearchOutcome outcome;
	const auto t0 = std::chrono::steady_clock::now();
	mpreal::set_default_prec(mpfr::digits2bits(digits));
	const std::vector<mpreal> c = computeVector(digits);
	const int n = (int)c.size();
	out << "=== " << name << " (n = " << n << ", digits = " << digits << ")" << std::endl;
	PslqResult r = pslq(c);
	outcome.normBound = r.normBound.toString("%.2Re");
	out << "status = " << toString(r.status) << ", iterations = " << r.iterations
		<< ", normBound = " << r.normBound.toString("%.3Re") << std::endl;
	if (r.status == PslqResult::Status::Found)
	{
		std::string s;
		for (int i = 0; i < n; ++i)
		{
			if (r.relation[i] == 0) continue;
			const std::string v = r.relation[i].toString("%.0Rf");
			s += (v[0] == '-' ? " " : " +") + v + "*" + labels[i];
		}
		out << "relation:" << s << std::endl;
		for (int i = 0; i < n; ++i) outcome.coeffs.push_back(r.relation[i].toString("%.0Rf"));
		mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
		const std::vector<mpreal> c2 = computeVector(2 * digits);
		mpreal v = 0;
		for (int i = 0; i < n; ++i) v += r.relation[i] * c2[i];
		const bool ok = mpfr::abs(v) < mpfr::pow(mpreal(10), -1.6 * digits);
		out << "residual at " << 2 * digits << " digits = " << mpfr::abs(v).toString("%.3Re")
			<< (ok ? "  VERIFIED" : "  FAILED verification") << std::endl;
		outcome.found = true; outcome.verified = ok;
		mpreal::set_default_prec(mpfr::digits2bits(digits));
	}
	out << "power estimate 10^(0.8*D/n) = 1e" << (int)(0.8 * digits / n) << std::endl;
	out << "elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
	return outcome;
}

void reportLinearRelationSearch(const std::string& name, const std::function<std::vector<mpreal>(int digits)>& computeVector,
	const std::vector<std::string>& labels, int digits)
{
	reportLinearRelationSearch(std::cout, name, computeVector, labels, digits);
}

void test_pslq_zeta3_additive_elementary(int digits, bool includeLog5)
{
	std::cout.precision(30);
	// letters
	std::vector<std::string> let = { "pi", "log2", "log3" };
	if (includeLog5) let.push_back("log5");
	const int nl = (int)let.size();
	auto letters = [nl](int) {
		std::vector<mpreal> v = { mpfr::const_pi(), mpfr::log(mpreal(2)), mpfr::log(mpreal(3)) };
		if (nl == 4) v.push_back(mpfr::log(mpreal(5)));
		return v;
	};
	std::vector<std::string> baseLabels;
	std::vector<std::function<mpreal(const std::vector<mpreal>&, const mpreal&)>> unused;
	std::vector<std::array<int, 3>> mons;
	for (int a = 0; a < nl; ++a)
		for (int b = a; b < nl; ++b)
			for (int c = b; c < nl; ++c)
			{
				mons.push_back({ a, b, c });
				baseLabels.push_back(let[a] + "*" + let[b] + "*" + let[c]);
			}
	for (int a = 0; a < nl; ++a) baseLabels.push_back("G*" + let[a]);
	auto basis = [=](int d) {
		const std::vector<mpreal> L = letters(d);
		std::vector<mpreal> v;
		for (auto& m : mons) v.push_back(L[m[0]] * L[m[1]] * L[m[2]]);
		const mpreal G = mpfr::const_catalan();
		for (int a = 0; a < nl; ++a) v.push_back(G * L[a]);
		return v;
	};
	auto withPrefix = [&](std::vector<std::string> pre, std::function<std::vector<mpreal>(int)> pf) {
		std::vector<std::string> lab = pre;
		lab.insert(lab.end(), baseLabels.begin(), baseLabels.end());
		return std::make_pair(lab, [=](int d) {
			std::vector<mpreal> v = pf(d);
			const std::vector<mpreal> b = basis(d);
			v.insert(v.end(), b.begin(), b.end());
			return v;
		});
	};
	auto z3 = [](int) { return mpfr::zeta(mpreal(3)); };

	// V1
	reportLinearRelationSearch("V1 [sanity] Li3(1/2), zeta3, pi^2 log2, log2^3  expect (24,-21,2,-4)",
		[&](int d) {
			const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2));
			return std::vector<mpreal>{ polylog3(mpreal(1) / 2), z3(d), pi * pi * l2, l2 * l2 * l2 };
		},
		{ "Li3(1/2)", "zeta(3)", "pi^2*log2", "log2^3" }, digits);
	// V2
	{
		auto p = withPrefix({ "Li3(1/2)", "zeta(3)" }, [&](int d) { return std::vector<mpreal>{ polylog3(mpreal(1) / 2), z3(d) }; });
		reportLinearRelationSearch("V2 [sanity] Li3(1/2), zeta3, full basis  expect same as V1", p.second, p.first, digits);
	}
	// V3
	{
		auto p = withPrefix({ "Li3(1/3)", "Li3(-1/3)", "zeta(3)" },
			[&](int d) { return std::vector<mpreal>{ polylog3(mpreal(1) / 3), polylog3(mpreal(-1) / 3), z3(d) }; });
		reportLinearRelationSearch("V3 [sanity] Li3(1/3), Li3(-1/3), zeta3, full basis  expect (-12, 6, 13) & pi^2 log3 -1, log3^3 +1", p.second, p.first, digits);
	}
	// M
	{
		auto p = withPrefix({ "zeta(3)" }, [&](int d) { return std::vector<mpreal>{ z3(d) }; });
		reportLinearRelationSearch("M zeta3, full basis", p.second, p.first, digits);
	}
}

// Homogeneous weight-w monomials pi^(2a) * prod zeta(k)^(b_k) (k odd, 3 <= k <= maxZetaArg), one PSLQ job per weight,
// each paired with a check job that appends a known-dependent element.
void test_pslq_zeta_weight_homogeneous(int digits, int minWeight, int maxWeight, int maxZetaArg)
{
	std::cout.precision(30);
	struct Job { int w; bool check; };
	struct Mono { int a; std::vector<int> b; }; // pi^(2a) * prod zeta(3+2i)^b[i]
	const int nz = (maxZetaArg >= 3) ? (maxZetaArg - 3) / 2 + 1 : 0;
	auto enumerate = [&](int w) {
		std::vector<Mono> res;
		std::vector<int> b(nz, 0);
		std::function<void(int, int)> rec = [&](int i, int rem) {
			if (i == nz) { if (rem % 2 == 0) res.push_back({ rem / 2, b }); return; }
			const int k = 3 + 2 * i;
			for (int e = 0; e * k <= rem; ++e) { b[i] = e; rec(i + 1, rem - e * k); }
			b[i] = 0;
		};
		rec(0, w);
		return res;
	};
	auto label = [&](const Mono& m) {
		std::string s;
		if (m.a) s += "pi^" + std::to_string(2 * m.a);
		for (int i = 0; i < nz; ++i) if (m.b[i])
			s += (s.empty() ? "" : "*") + std::string("z") + std::to_string(3 + 2 * i) + (m.b[i] > 1 ? "^" + std::to_string(m.b[i]) : "");
		return s;
	};
	std::vector<Job> jobs;
	for (int w = maxWeight; w >= minWeight; --w) { jobs.push_back({ w, false }); jobs.push_back({ w, true }); }
	const int nW = maxWeight + 1;
	std::vector<LinearSearchOutcome> mainOut(nW), checkOut(nW);
	std::vector<int> sizes(nW, 0);
	std::mutex outMutex;
	std::atomic<size_t> next{ 0 };
	const auto t0 = std::chrono::steady_clock::now();
	std::vector<std::thread> threads;
	for (int th = 0; th < 10; ++th)
		threads.emplace_back([&]() {
			for (size_t k; (k = next++) < jobs.size();)
			{
				const Job job = jobs[k];
				const int w = job.w;
				mpreal::set_default_prec(mpfr::digits2bits(digits)); // thread-local
				const std::vector<Mono> monos = enumerate(w);
				sizes[w] = (int)monos.size();
				std::vector<std::string> labels;
				for (auto& m : monos) labels.push_back(label(m));
				const bool even = (w % 2 == 0);
				std::string checkName;
				if (job.check)
				{
					if (!even && monos.size() < 3) continue;
					if (even) { labels.push_back("zeta(" + std::to_string(w) + ")"); checkName = "adds zeta(w); expect rational*pi^w"; }
					else { labels.push_back("y=3m1-7m2+2m_last"); checkName = "adds y; expect (3,-7,..,2,-1)"; }
				}
				auto compute = [&](int) {
					const mpreal pi = mpfr::const_pi();
					std::vector<mpreal> z(nz);
					for (int i = 0; i < nz; ++i) z[i] = mpfr::zeta(mpreal(3 + 2 * i));
					std::vector<mpreal> v;
					for (auto& m : monos)
					{
						mpreal t = mpfr::pow(pi, mpreal(2 * m.a));
						for (int i = 0; i < nz; ++i) if (m.b[i]) t *= mpfr::pow(z[i], mpreal(m.b[i]));
						v.push_back(t);
					}
					if (job.check)
					{
						if (even) v.push_back(mpfr::zeta(mpreal(w)));
						else v.push_back(3 * v[0] - 7 * v[1] + 2 * v[monos.size() - 1]);
					}
					return v;
				};
				std::ostringstream os;
				os.precision(30);
				const std::string name = std::string(job.check ? "CHECK" : "MAIN") + " w=" + std::to_string(w) + " " + checkName;
				const LinearSearchOutcome o = reportLinearRelationSearch(os, name, compute, labels, digits);
				std::lock_guard<std::mutex> lk(outMutex);
				std::cout << os.str() << std::flush;
				(job.check ? checkOut : mainOut)[w] = o;
			}
		});
	for (auto& t : threads) t.join();
	std::cout << "=== SUMMARY (digits = " << digits << ", maxZetaArg = " << maxZetaArg << ")" << std::endl;
	for (int w = minWeight; w <= maxWeight; ++w)
	{
		const bool canCheck = (w % 2 == 0) || sizes[w] >= 3;
		const bool checkOk = canCheck && checkOut[w].found && checkOut[w].verified;
		std::cout << "w=" << w << " n=" << sizes[w] << " power~1e" << (int)(0.8 * digits / std::max(1, sizes[w]))
			<< " check=" << (canCheck ? (checkOk ? "PASS" : "FAIL") : "N/A") << " main=";
		if (canCheck && !checkOk) std::cout << "INVALID";
		else if (mainOut[w].found) std::cout << (mainOut[w].verified ? "RELATION FOUND (VERIFIED)" : "found but spurious");
		else std::cout << "no relation";
		std::cout << std::endl;
	}
	std::cout << "elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
}

// Corrected weight-w constant columns (P1, 2026-12-14); defined at the end of this file. Computed at the current default precision.
// w=3: pi^3, pi^2 log2, log2^3, sqrt3 pi^3, pi Cl2(pi/3), pi G, G log2, pi log2^2, Im Li3((1+i)/2), pi^2 log3, log3^3, Li3(1/3), Li3(1/4);
// w=5: pi^2 z3, z3 log2^2, pi^4 log2, pi^2 log2^3, log2^5, pi^5, sqrt3 pi^5, pi Cl4(pi/3), pi^3 G, pi beta(4), Li5(1/2), Li4(1/2) log2. Optional leading "1".
struct NewCol { std::string lab; mpreal v; };
std::vector<NewCol> newWeightCols(int w, bool withOne);
// S(s,j,k) = sum_{n>=1} s^n / (n^j C(2n,n)^k); if h2, the extra factor H_{n-1}^{(2)} is inserted.
static mpreal centralBinomialSeries(long s, int j, int k, bool h2 = false)
{
	const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 40);
	mpreal sum = 0, q = 1, H = 0;
	for (long n = 1;; ++n)
	{
		// q_n = s^n / C(2n,n)^k
		q *= mpreal(s);
		for (int i = 0; i < k; ++i) q = q * mpreal(n) / mpreal(2 * (2 * n - 1));
		mpreal nj = 1;
		for (int i = 0; i < j; ++i) nj *= mpreal(n);
		if (n > 1) H += mpreal(1) / (mpreal(n - 1) * mpreal(n - 1));
		const mpreal term = h2 ? q * H / nj : q / nj;
		sum += term;
		if (n > 10 && mpfr::abs(term) < eps) break;
	}
	return sum;
}

// zeta(3) (or zeta(5)) against central-binomial series S(s,w,k) and weight-w elementary constants.
// Sanity: V1/V2 (Koecher zeta(3), pi^2/18), V1b (Koecher zeta(5) with H^(2) series), and the main basis once with and once without the Koecher series.
void test_pslq_zeta_central_binomial(int digits, int targetZeta)
{
	std::cout.precision(30);
	const int w = targetZeta;
	struct Ser { long s; int j, k; bool h2; };
	typedef std::vector<std::string> Labels;
	auto lab = [](const Ser& x) {
		return std::string(x.h2 ? "H2*" : "") + "S(" + std::to_string(x.s) + "," + std::to_string(x.j) + "," + std::to_string(x.k) + ")";
	};
	auto zt = [w](int) { return mpfr::zeta(mpreal(w)); };
	// elementary constants of weight w
	Labels eLab;
	std::function<std::vector<mpreal>()> elem;
	if (w == 3)
	{
		eLab = { "pi^3", "pi^2*log2", "log2^3" };
		elem = []() { const mpreal pi = mpfr::const_pi(), l = mpfr::log(mpreal(2)); return std::vector<mpreal>{ pi * pi * pi, pi * pi * l, l * l * l }; };
	}
	else
	{
		eLab = { "pi^2*zeta3", "zeta3*log2^2", "pi^4*log2", "pi^2*log2^3", "log2^5" };
		elem = []() {
			const mpreal pi = mpfr::const_pi(), l = mpfr::log(mpreal(2)), z3 = mpfr::zeta(mpreal(3));
			const mpreal pi2 = pi * pi;
			return std::vector<mpreal>{ pi2 * z3, z3 * l * l, pi2 * pi2 * l, pi2 * l * l * l, l * l * l * l * l };
		};
	}
	// P1: corrected constant columns by default; CB_OLDCOLS=1 reproduces the 2026-11-14 basis.
	const bool oldCols = std::getenv("CB_OLDCOLS") && std::atoi(std::getenv("CB_OLDCOLS")) != 0;
	if (!oldCols)
	{
		const auto sp = mpreal::get_default_prec();
		mpreal::set_default_prec(256);
		eLab.clear();
		for (auto& c : newWeightCols(w, false)) eLab.push_back(c.lab);
		mpreal::set_default_prec(sp);
		elem = [w]() { std::vector<mpreal> v; for (auto& c : newWeightCols(w, false)) v.push_back(c.v); return v; };
	}
	std::cout << "CB constant columns (" << (oldCols ? "OLD" : "NEW") << "): ";
	for (auto& l : eLab) std::cout << l << "; ";
	std::cout << std::endl;
	auto build = [&](const std::vector<Ser>& sers, bool useElem, bool useZeta) {
		Labels L;
		if (useZeta) L.push_back("zeta(" + std::to_string(w) + ")");
		for (auto& x : sers) L.push_back(lab(x));
		if (useElem) L.insert(L.end(), eLab.begin(), eLab.end());
		auto f = [=](int d) {
			std::vector<mpreal> v;
			if (useZeta) v.push_back(mpfr::zeta(mpreal(w)));
			for (auto& x : sers) v.push_back(centralBinomialSeries(x.s, x.j, x.k, x.h2));
			if (useElem) { auto e = elem(); v.insert(v.end(), e.begin(), e.end()); }
			return v;
		};
		return std::make_pair(L, std::function<std::vector<mpreal>(int)>(f));
	};
	auto run = [&](const std::string& name, const std::vector<Ser>& sers, bool useElem, bool useZeta) {
		auto p = build(sers, useElem, useZeta);
		reportLinearRelationSearch(name, p.second, p.first, digits);
	};
	// sanity
	if (w == 3)
	{
		run("V1 [sanity] zeta3, S(-1,3,1)  expect 2*zeta3 + 5*S(-1,3,1) = 0", { {-1,3,1,false} }, false, true);
		{
			auto L = Labels{ "S(1,2,1)", "pi^2" };
			reportLinearRelationSearch("V2 [sanity] S(1,2,1), pi^2  expect 18*S - pi^2 = 0",
				[](int) { return std::vector<mpreal>{ centralBinomialSeries(1, 2, 1), mpfr::const_pi() * mpfr::const_pi() }; }, L, digits);
		}
	}
	else
	{
		run("V1b [sanity] zeta5, S(-1,5,1), H2*S(-1,3,1)  expect 2*zeta5 + 4*S(-1,5,1) - 5*H2*S(-1,3,1) = 0", { {-1,5,1,false}, {-1,3,1,true} }, false, true);
		{
			auto L = Labels{ "S(1,2,1)", "pi^2" };
			reportLinearRelationSearch("V2 [sanity] S(1,2,1), pi^2  expect 18*S - pi^2 = 0",
				[](int) { return std::vector<mpreal>{ centralBinomialSeries(1, 2, 1), mpfr::const_pi() * mpfr::const_pi() }; }, L, digits);
		}
	}
	if (!oldCols)
	{
		// P1 validations with the NEW columns: target series vs [zeta(w), all new constants]; expected closed forms are also checked directly.
		const int vd = (int)(std::getenv("CB_VALDIGITS") ? std::atoi(std::getenv("CB_VALDIGITS")) : std::min(digits, 1500));
		// sum_{n>=1} 1/(n^j C(3n,n) 2^n)
		auto series3n = [](int j) {
			const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 40);
			mpreal sum = 0, q = mpreal(1) / 2; // n=1: 1/(C(3,1) 2) is q/3 ; keep q_n = 1/(C(3n,n) 2^n)
			q = mpreal(1) / 6;
			for (long n = 1;; ++n)
			{
				mpreal nj = 1; for (int i = 0; i < j; ++i) nj *= mpreal(n);
				const mpreal term = q / nj; sum += term;
				if (n > 10 && mpfr::abs(term) < eps) break;
				// C(3n+3,n+1)/C(3n,n) = (3n+3)(3n+2)(3n+1)/((n+1)(2n+2)(2n+1)); 2^{n+1}
				q = q * mpreal((n + 1) * (2 * n + 2) * (2 * n + 1)) / (mpreal(3 * n + 3) * mpreal(3 * n + 2) * mpreal(3 * n + 1) * 2);
			}
			return sum;
		};
		struct Val { std::string name; std::function<mpreal()> ser; std::function<mpreal()> expect; int wt; };
		std::vector<Val> vals;
		if (w == 3)
		{
			vals.push_back({ "VA [sanity] S(1,3,1) = (2pi/3)Cl2(pi/3) - (4/3)zeta3", []() { return centralBinomialSeries(1, 3, 1); },
				[]() { const auto c = newWeightCols(3, false); return 2 * c[4].v / 3 - 4 * mpfr::zeta(mpreal(3)) / 3; }, 3 });
			vals.push_back({ "VB [sanity] S(2,3,1) = pi G - (35/16)zeta3 + (pi^2/8)log2", []() { return centralBinomialSeries(2, 3, 1); },
				[]() { const auto c = newWeightCols(3, false); return c[5].v - 35 * mpfr::zeta(mpreal(3)) / 16 + c[1].v / 8; }, 3 });
			vals.push_back({ "VC [sanity] sum 1/(n^3 C(3n,n) 2^n) = pi G - (33/16)zeta3 + log^3 2/6 - pi^2 log2/24", [series3n]() { return series3n(3); },
				[]() { const auto c = newWeightCols(3, false); return c[5].v - 33 * mpfr::zeta(mpreal(3)) / 16 + c[2].v / 6 - c[1].v / 24; }, 3 });
		}
		else
			vals.push_back({ "VD [sanity] S(1,5,1) = 2 pi Cl4(pi/3) - (19/3)zeta5 + (pi^2/9)zeta3", []() { return centralBinomialSeries(1, 5, 1); },
				[]() { const auto c = newWeightCols(5, false); return 2 * c[7].v - 19 * mpfr::zeta(mpreal(5)) / 3 + c[0].v / 9; }, 5 });
		int vp = 0;
		for (auto& v : vals)
		{
			mpreal::set_default_prec(mpfr::digits2bits(vd));
			const mpreal d = v.ser() - v.expect();
			std::cout << v.name << ": direct check log10|series - closed form| = " << (d == 0 ? std::string("-inf") : mpfr::log10(mpfr::abs(d)).toString("%.1Rf")) << std::endl;
			auto fvec = [&](int dd) {
				std::vector<mpreal> r; r.push_back(v.ser()); r.push_back(mpfr::zeta(mpreal(w)));
				for (auto& c : newWeightCols(w, false)) r.push_back(c.v);
				return r;
			};
			Labels L = { "series", "zeta(" + std::to_string(w) + ")" };
			L.insert(L.end(), eLab.begin(), eLab.end());
			const auto o = reportLinearRelationSearch(std::cout, v.name + " PSLQ over zeta + NEW columns (digits " + std::to_string(vd) + ")", fvec, L, vd);
			const bool ok = o.found && o.verified && !o.coeffs.empty() && o.coeffs[0] != "0" && o.coeffs[0] != "-0";
			if (ok) ++vp;
			std::cout << (ok ? "PASS " : "FAIL ") << v.name << std::endl;
		}
		std::cout << "CB VALIDATION: " << vp << "/" << vals.size() << " PASS" << std::endl;
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		{
			auto fc = [&](int) { return elem(); };
			reportLinearRelationSearch("C0 [sanity] NEW constants alone (any relation here means a redundant column)", fc, eLab, digits);
			auto fz = [&](int) { auto v = elem(); v.insert(v.begin(), mpfr::zeta(mpreal(w))); return v; };
			Labels Lz = { "zeta(" + std::to_string(w) + ")" }; Lz.insert(Lz.end(), eLab.begin(), eLab.end());
			reportLinearRelationSearch("C1 [sanity] zeta(w) with NEW constants (must be independent)", fz, Lz, digits);
		}
	}
	// main bases
	std::vector<Ser> base;
	for (long s : { 1, 2, 3, -2, -3 }) base.push_back({ s, w, 1, false });
	for (long s : { 1, -1, 4, -4 }) base.push_back({ s, w, 2, false });
	std::vector<Ser> withK = base;
	withK.push_back({ -1, w, 1, false });
	if (w == 5) withK.push_back({ -1, 3, 1, true });
	run("V3 [sanity] main basis WITH Koecher series: relation must appear", withK, true, true);
	// Main run with peeling: a found relation involving series is "known" (a series that is itself a closed form in zeta(w) and the constants);
	// the last series column of the relation is removed and the search repeated until no relation remains.
	{
		std::vector<Ser> cur = base;
		int round = 0;
		for (;; ++round)
		{
			auto p = build(cur, true, true);
			const auto o = reportLinearRelationSearch(std::cout, "M" + std::to_string(round) + " main basis WITHOUT Koecher series, peeling round " + std::to_string(round), p.second, p.first, digits);
			if (!o.found) break;
			int last = -1;
			for (size_t i = 1; i <= cur.size() && i < o.coeffs.size(); ++i) if (o.coeffs[i] != "0" && o.coeffs[i] != "-0") last = (int)i - 1;
			if (last < 0 || !o.verified) { std::cout << "M: relation without series columns (or unverified): stop" << std::endl; break; }
			std::cout << "M: peel series " << lab(cur[last]) << " (a closed form in zeta(" << w << ") and the constants, known)" << std::endl;
			cur.erase(cur.begin() + last);
		}
		std::cout << "M: peeled " << round << " series; remaining " << cur.size() << " series columns" << std::endl;
	}
}

void test_pslq_zeta3_elementary_functions(int digits, int maxDegree)
{
	std::cout.precision(60);
	struct Fn
	{
		std::string name;
		std::function<mpreal(const mpreal&)> f;
		std::function<mpreal(int)> checkC; // known x0 with f(x0) algebraic
		int checkK;
		std::string checkNote;
	};
	auto pi = []() { return mpfr::const_pi(); };
	const std::vector<Fn> fns = {
		{ "exp", [](const mpreal& t) { return mpfr::exp(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "exp(x0)=1+2^(1/3): deg 3" },
		{ "log", [](const mpreal& t) { return mpfr::log(t); }, [](int) { return mpfr::exp(mpfr::sqrt(mpreal(2))); }, 0, "x0=exp(sqrt2): log=sqrt2" },
		{ "sin", [](const mpreal& t) { return mpfr::sin(t); }, [](int) { return mpfr::const_pi() / 5; }, 0, "c=pi/5: deg 4" },
		{ "cos", [](const mpreal& t) { return mpfr::cos(t); }, [](int) { return mpfr::const_pi() / 7; }, 0, "c=pi/7: deg 3" },
		{ "tan", [](const mpreal& t) { return mpfr::tan(t); }, [](int) { return mpfr::const_pi() / 5; }, 0, "c=pi/5: deg 4" },
		{ "sinh", [](const mpreal& t) { return mpfr::sinh(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "c=log(1+2^(1/3)): deg 3" },
		{ "cosh", [](const mpreal& t) { return mpfr::cosh(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "c=log(1+2^(1/3)): deg 3" },
		{ "tanh", [](const mpreal& t) { return mpfr::tanh(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "c=log(1+2^(1/3)): deg 3" },
		{ "arctan", [](const mpreal& t) { return mpfr::atan(t); }, [](int) { return mpfr::tan(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=tan(sqrt2/3): sqrt2/3" },
		{ "arcsinh", [](const mpreal& t) { return mpfr::asinh(t); }, [](int) { return mpfr::sinh(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=sinh(sqrt2/3): sqrt2/3" },
		{ "arccosh", [](const mpreal& t) { return mpfr::acosh(t); }, [](int) { return mpfr::cosh(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=cosh(sqrt2/3): sqrt2/3" },
		{ "arcsin(1/t)", [](const mpreal& t) { return mpfr::asin(1 / t); }, [](int) { return 1 / mpfr::sin(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=1/sin(sqrt2/3): sqrt2/3" },
		{ "arccos(1/t)", [](const mpreal& t) { return mpfr::acos(1 / t); }, [](int) { return 1 / mpfr::cos(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=1/cos(sqrt2/3): sqrt2/3" },
		{ "log(t-1)", [](const mpreal& t) { return mpfr::log(t - 1); }, [](int) { return 1 + mpfr::exp(mpfr::sqrt(mpreal(2))); }, 0, "x0=1+exp(sqrt2): sqrt2" },
		{ "t^t", [](const mpreal& t) { return mpfr::pow(t, t); }, [](int) {
				// solve c^c = 2 by Newton on g(c) = c log c - log 2
				const mpreal l2 = mpfr::log(mpreal(2));
				mpreal c = 1.5;
				for (int i = 0; i < 200; ++i)
					c -= (c * mpfr::log(c) - l2) / (mpfr::log(c) + 1);
				return c; }, 0, "c^c=2: rational 2" },
		{ "Gamma", [](const mpreal& t) { return mpfr::gamma(t); }, [](int) { return mpreal(4); }, 0, "c=4: Gamma=6 (weak check)" },
		{ "exp(1/t)", [](const mpreal& t) { return mpfr::exp(1 / t); }, [](int) { return 1 / mpfr::log(mpreal(2)); }, 0, "c=1/log2: 2" },
	};
	(void)pi;
	const std::vector<int> ks = { -2, -1, 0, 1, 2, 3 }; // targets f(zeta(3) / pi^k)
	std::vector<PolySearchTarget> targets;
	for (const auto& fn : fns)
		for (int k : ks)
		{
			mpreal::set_default_prec(mpfr::digits2bits(50));
			if (mpfr::isnan(fn.f(mpfr::zeta(mpreal(3)) / mpfr::pow(mpfr::const_pi(), mpreal(k)))))
			{
				std::cout << "skip " << fn.name << "(zeta3 / pi^" << k << "): outside the domain of the function" << std::endl;
				continue;
			}
			targets.push_back({ fn.name + "(zeta3 / pi^" + std::to_string(k) + ")", [fn, k](int d)
				{
					mpreal::set_default_prec(mpfr::digits2bits(d));
					return fn.f(mpfr::zeta(mpreal(3)) / mpfr::pow(mpfr::const_pi(), mpreal(k)));
				} });
		}
	const size_t nMain = targets.size();
	for (const auto& fn : fns)
		targets.push_back({ "[CHECK] " + fn.name + "(c / pi^2), c = x0 pi^2  (" + fn.checkNote + ")", [fn](int d)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				const mpreal pi2 = mpfr::const_pi() * mpfr::const_pi();
				const mpreal c = fn.checkC(d) * pi2; // known x0 times pi^2, so that c / pi^2 = x0
				return fn.f(c / pi2);
			} });
	std::cout << "NOTE: targets are f(zeta(3)/pi^k). [CHECK] targets replace zeta(3)/pi^k by a known x0 (built as c/pi^2 with c = x0 pi^2) with f(x0) algebraic. "
		"t^t uses x0^x0=2, Gamma uses x0=4 (weak), exp(1/t) uses x0=1/log2." << std::endl;

	const auto sm = reportPolynomialSearchParallel(targets, digits, maxDegree);

	std::cout << "\n===== SUMMARY (" << digits << " digits, degree <= " << maxDegree << ") =====" << std::endl;
	std::cout << "target | verified relations (first degree) | norm bound at max degree / degree 4 / degree 8" << std::endl;
	for (size_t t = 0; t < targets.size(); ++t)
	{
		if (t == nMain)
			std::cout << "--- validation cases ---" << std::endl;
		int firstDeg = 0;
		for (int d = 1; d <= maxDegree && !firstDeg; ++d)
			if (sm.results[t][d].status == PslqResult::Status::Found)
				firstDeg = d;
		std::cout << targets[t].name << " | ";
		if (sm.verified[t] > 0)
			std::cout << "FOUND (verified), first at degree " << firstDeg;
		else if (firstDeg)
			std::cout << "SPURIOUS only";
		else
			std::cout << "none";
		auto nb = [&](int d) { return d <= maxDegree ? sm.results[t][d].normBound.toString("%.2Re") : std::string("n/a"); };
		if (firstDeg == 0)
			std::cout << " | " << nb(maxDegree) << " / " << nb(4) << " / " << nb(8);
		std::cout << std::endl;
	}
}

void test_pslq_zeta3_elementary_functions_relations(int digits)
{
	std::cout.precision(30);
	struct Fn
	{
		std::string name;
		std::function<mpreal(const mpreal&)> f;
		std::function<mpreal(const mpreal&)> inv; // x0 with f(x0) = v
		bool small; // true: value range is bounded/small, use v/4
	};
	auto newton = [](const std::function<mpreal(const mpreal&)>& g, const std::function<mpreal(const mpreal&)>& dg, mpreal x)
	{
		const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() + 20);
		for (int i = 0; i < 200; ++i)
		{
			const mpreal dx = g(x) / dg(x);
			x -= dx;
			if (mpfr::abs(dx) < eps) break;
		}
		return x;
	};
	const std::vector<Fn> fns = {
		{ "exp", [](const mpreal& t) { return mpfr::exp(t); }, [](const mpreal& v) { return mpfr::log(v); }, false },
		{ "log", [](const mpreal& t) { return mpfr::log(t); }, [](const mpreal& v) { return mpfr::exp(v); }, false },
		{ "sin", [](const mpreal& t) { return mpfr::sin(t); }, [](const mpreal& v) { return mpfr::asin(v); }, true },
		{ "cos", [](const mpreal& t) { return mpfr::cos(t); }, [](const mpreal& v) { return mpfr::acos(v); }, true },
		{ "tan", [](const mpreal& t) { return mpfr::tan(t); }, [](const mpreal& v) { return mpfr::atan(v); }, true },
		{ "sinh", [](const mpreal& t) { return mpfr::sinh(t); }, [](const mpreal& v) { return mpfr::asinh(v); }, false },
		{ "cosh", [](const mpreal& t) { return mpfr::cosh(t); }, [](const mpreal& v) { return mpfr::acosh(v); }, false },
		{ "tanh", [](const mpreal& t) { return mpfr::tanh(t); }, [](const mpreal& v) { return mpfr::atanh(v); }, true },
		{ "arctan", [](const mpreal& t) { return mpfr::atan(t); }, [](const mpreal& v) { return mpfr::tan(v); }, true },
		{ "arcsinh", [](const mpreal& t) { return mpfr::asinh(t); }, [](const mpreal& v) { return mpfr::sinh(v); }, false },
		{ "arccosh", [](const mpreal& t) { return mpfr::acosh(t); }, [](const mpreal& v) { return mpfr::cosh(v); }, false },
		{ "arcsin(1/t)", [](const mpreal& t) { return mpfr::asin(1 / t); }, [](const mpreal& v) { return 1 / mpfr::sin(v); }, true },
		{ "arccos(1/t)", [](const mpreal& t) { return mpfr::acos(1 / t); }, [](const mpreal& v) { return 1 / mpfr::cos(v); }, true },
		{ "log(t-1)", [](const mpreal& t) { return mpfr::log(t - 1); }, [](const mpreal& v) { return 1 + mpfr::exp(v); }, false },
		{ "t^t", [](const mpreal& t) { return mpfr::pow(t, t); }, [newton](const mpreal& v) {
				const mpreal lv = mpfr::log(v);
				return newton([&](const mpreal& c) { return c * mpfr::log(c) - lv; }, [](const mpreal& c) { return mpfr::log(c) + 1; }, mpreal(2)); }, false },
		{ "Gamma", [](const mpreal& t) { return mpfr::gamma(t); }, [newton](const mpreal& v) {
				const mpreal lv = mpfr::log(v);
				return newton([&](const mpreal& c) { return mpfr::lngamma(c) - lv; }, [](const mpreal& c) { return mpfr::digamma(c); }, mpreal(3)); }, false },
		{ "exp(1/t)", [](const mpreal& t) { return mpfr::exp(1 / t); }, [](const mpreal& v) { return 1 / mpfr::log(v); }, false },
	};
	const std::vector<std::string> labelsA = { "log|y|", "1", "log(pi)", "log2", "log3", "log5", "log7", "log11", "log13", "log(gamma)",
		"log(1+sqrt2)", "log(phi)", "log(2+sqrt3)" };
	const std::vector<std::string> labelsB = { "y", "1", "pi", "pi^2", "pi^3", "log2", "log3", "e", "gamma", "G", "sqrt2", "sqrt3", "sqrt5", "zeta3" };
	auto vecA = [](const mpreal& y)
	{
		return std::vector<mpreal>{ mpfr::log(mpfr::abs(y)), mpreal(1), mpfr::log(mpfr::const_pi()), mpfr::log(mpreal(2)), mpfr::log(mpreal(3)),
			mpfr::log(mpreal(5)), mpfr::log(mpreal(7)), mpfr::log(mpreal(11)), mpfr::log(mpreal(13)), mpfr::log(mpfr::const_euler()),
			mpfr::log(1 + mpfr::sqrt(mpreal(2))), mpfr::log((1 + mpfr::sqrt(mpreal(5))) / 2), mpfr::log(2 + mpfr::sqrt(mpreal(3))) };
	};
	auto vecB = [](const mpreal& y)
	{
		const mpreal pi = mpfr::const_pi();
		return std::vector<mpreal>{ y, mpreal(1), pi, pi * pi, pi * pi * pi, mpfr::log(mpreal(2)), mpfr::log(mpreal(3)), mpfr::exp(mpreal(1)),
			mpfr::const_euler(), mpfr::const_catalan(), mpfr::sqrt(mpreal(2)), mpfr::sqrt(mpreal(3)), mpfr::sqrt(mpreal(5)), mpfr::zeta(mpreal(3)) };
	};
	auto valA = [](bool small) { return mpfr::cbrt(mpreal(2)) * mpfr::sqrt(mpfr::const_pi()) * mpfr::exp(mpreal(1) / 5) / (small ? 4 : 1); };
	auto valB = [](bool small)
	{
		return (2 * mpfr::const_pi() - 3 - mpfr::log(mpreal(2)) / 5 - mpfr::sqrt(mpreal(3)) / 7) / (small ? 4 : 1);
	};

	struct Job
	{
		std::string name;
		bool isCheck, isA;
		std::function<std::vector<mpreal>(int)> compute;
		const std::vector<std::string>* labels;
		std::string text;
		LinearSearchOutcome oc;
		bool skipped = false;
	};
	std::vector<Job> jobs;
	const std::vector<int> ks = { -3, -2, -1, 0 };
	std::cout << "NOTE: targets y = f(zeta3 * pi^k), k in {-3,-2,-1,0}. (A) multiplicative basis n=13, (B) additive basis n=14. "
		"[CHECK] jobs use x0 = f^-1(v) with v = 2^(1/3) pi^(1/2) e^(1/5) [/4 for bounded-range f] (A), v = 2pi-3-log2/5-sqrt3/7 [/4] (B)." << std::endl;
	for (const auto& fn : fns)
	{
		for (int k : ks)
		{
			mpreal::set_default_prec(mpfr::digits2bits(50));
			const mpreal y50 = fn.f(mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)));
			if (mpfr::isnan(y50) || mpfr::isinf(y50))
			{
				std::cout << "skip " << fn.name << "(zeta3 * pi^" << k << "): outside the domain" << std::endl;
				continue;
			}
			auto yOf = [fn, k](int d)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				return fn.f(mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)));
			};
			const std::string nm = fn.name + "(zeta3*pi^" + std::to_string(k) + ")";
			jobs.push_back({ "(A) " + nm, false, true, [yOf, vecA](int d) { return vecA(yOf(d)); }, &labelsA });
			jobs.push_back({ "(B) " + nm, false, false, [yOf, vecB](int d) { return vecB(yOf(d)); }, &labelsB });
		}
		const bool sm = fn.small;
		auto chk = [fn, sm](int d, bool isA, const std::function<mpreal(bool)>& val)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			(void)isA;
			return fn.f(fn.inv(val(sm)));
		};
		jobs.push_back({ "(A) [CHECK] " + fn.name + "(x0), f(x0) = " + std::string(sm ? "2^(1/3)pi^(1/2)e^(1/5)/4" : "2^(1/3)pi^(1/2)e^(1/5)"), true, true,
			[chk, vecA, valA](int d) { return vecA(chk(d, true, valA)); }, &labelsA });
		jobs.push_back({ "(B) [CHECK] " + fn.name + "(x0), f(x0) = " + std::string(sm ? "(2pi-3-log2/5-sqrt3/7)/4" : "2pi-3-log2/5-sqrt3/7"), true, false,
			[chk, vecB, valB](int d) { return vecB(chk(d, false, valB)); }, &labelsB });
	}

	std::mutex mtx;
	std::atomic<size_t> next(0);
	const auto t0 = std::chrono::steady_clock::now();
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t i = next++;
			if (i >= jobs.size()) return;
			std::ostringstream os;
			os.precision(30);
			Job& j = jobs[i];
			j.oc = reportLinearRelationSearch(os, j.name, j.compute, *j.labels, digits);
			j.text = os.str();
			std::lock_guard<std::mutex> lk(mtx);
			std::cout << j.text << std::endl;
		}
	};
	std::vector<std::thread> th;
	for (int t = 0; t < 10; ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();

	std::cout << "\n===== SUMMARY (" << digits << " digits) =====" << std::endl;
	// validity per (function, type)
	int nFail = 0;
	for (const auto& j : jobs)
		if (j.isCheck && !(j.oc.found && j.oc.verified)) { ++nFail; std::cout << "CHECK FAIL: " << j.name << std::endl; }
	std::cout << "validation: " << (jobs.size() ? "" : "") << (nFail == 0 ? "all PASS" : "some FAIL") << std::endl;
	for (const auto& j : jobs)
	{
		if (j.isCheck)
		{
			std::cout << (j.oc.found && j.oc.verified ? "PASS " : "FAIL ") << j.name << std::endl;
			continue;
		}
		// find corresponding check
		bool valid = true;
		const std::string fname = j.name.substr(4, j.name.find('(', 4) - 4);
		for (const auto& c : jobs)
			if (c.isCheck && c.isA == j.isA && c.name.compare(4 + 8, fname.size() + 1, fname + "(") == 0 && !(c.oc.found && c.oc.verified)) valid = false;
		std::cout << j.name << " | ";
		if (!valid) std::cout << "INVALID (check failed)";
		else if (j.oc.found) std::cout << (j.oc.verified ? "FOUND (verified)" : "found but NOT verified");
		else std::cout << "none, normBound " << j.oc.normBound;
		std::cout << std::endl;
	}
	std::cout << "total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
}

// Compositions y = f(g(zeta3 * pi^k)), k in {-3..0}, f,g in 12 elementary functions (inverse pairs and f = g excluded).
// (1) doAlgebraic: y algebraic of degree <= maxDegree?  (2) doRelations: multiplicative (A) / additive (B) PSLQ vectors, as in
// test_pslq_zeta3_elementary_functions_relations.
// Env ZCOMP_STRIDE=N (smoke test only): keep every N-th main target.
void test_pslq_zeta3_composite_functions(int digits, int maxDegree, bool doAlgebraic, bool doRelations)
{
	std::cout.precision(30);
	struct Fn
	{
		std::string name;
		std::function<mpreal(const mpreal&)> f;
		std::function<mpreal(const mpreal&)> inv;
		bool small;
	};
	const std::vector<Fn> fns = {
		{ "exp", [](const mpreal& t) { return mpfr::exp(t); }, [](const mpreal& v) { return mpfr::log(v); }, false },
		{ "log", [](const mpreal& t) { return mpfr::log(t); }, [](const mpreal& v) { return mpfr::exp(v); }, false },
		{ "sin", [](const mpreal& t) { return mpfr::sin(t); }, [](const mpreal& v) { return mpfr::asin(v); }, true },
		{ "cos", [](const mpreal& t) { return mpfr::cos(t); }, [](const mpreal& v) { return mpfr::acos(v); }, true },
		{ "tan", [](const mpreal& t) { return mpfr::tan(t); }, [](const mpreal& v) { return mpfr::atan(v); }, true },
		{ "sinh", [](const mpreal& t) { return mpfr::sinh(t); }, [](const mpreal& v) { return mpfr::asinh(v); }, false },
		{ "cosh", [](const mpreal& t) { return mpfr::cosh(t); }, [](const mpreal& v) { return mpfr::acosh(v); }, false },
		{ "tanh", [](const mpreal& t) { return mpfr::tanh(t); }, [](const mpreal& v) { return mpfr::atanh(v); }, true },
		{ "arctan", [](const mpreal& t) { return mpfr::atan(t); }, [](const mpreal& v) { return mpfr::tan(v); }, true },
		{ "arcsinh", [](const mpreal& t) { return mpfr::asinh(t); }, [](const mpreal& v) { return mpfr::sinh(v); }, false },
		{ "arcsin", [](const mpreal& t) { return mpfr::asin(t); }, [](const mpreal& v) { return mpfr::sin(v); }, true },
		{ "arccos", [](const mpreal& t) { return mpfr::acos(t); }, [](const mpreal& v) { return mpfr::cos(v); }, true },
	};
	auto isInversePair = [](const std::string& a, const std::string& b)
	{
		static const std::vector<std::pair<std::string, std::string>> inv = { { "exp", "log" }, { "sin", "arcsin" }, { "tan", "arctan" }, { "sinh", "arcsinh" }, { "cos", "arccos" } };
		for (auto& p : inv) if ((p.first == a && p.second == b) || (p.first == b && p.second == a)) return true;
		return false;
	};
	const std::vector<int> ks = { -3, -2, -1, 0 };
	auto tOf = [](int k) { return mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)); };
	struct Tgt { std::string name; std::function<mpreal(int)> y; };
	std::vector<Tgt> main;
	int nDomain = 0, nRange = 0;
	for (const auto& f : fns)
		for (const auto& g : fns)
		{
			if (f.name == g.name || isInversePair(f.name, g.name)) continue;
			for (int k : ks)
			{
				mpreal::set_default_prec(mpfr::digits2bits(50));
				const mpreal y50 = f.f(g.f(tOf(k)));
				if (mpfr::isnan(y50) || mpfr::isinf(y50)) { ++nDomain; continue; }
				const mpreal ay = mpfr::abs(y50);
				if (ay < mpreal("1e-30") || ay > mpreal("1e30")) { ++nRange; continue; }
				main.push_back({ f.name + "(" + g.name + "(zeta3*pi^" + std::to_string(k) + "))", [f, g, k, tOf](int d)
					{
						mpreal::set_default_prec(mpfr::digits2bits(d));
						return f.f(g.f(tOf(k)));
					} });
			}
		}
	if (const char* s = std::getenv("ZCOMP_STRIDE"))
	{
		const size_t st = std::max(1, std::atoi(s));
		std::vector<Tgt> kept;
		for (size_t i = 0; i < main.size(); i += st) kept.push_back(main[i]);
		main = kept;
		std::cout << "SMOKE: ZCOMP_STRIDE=" << st << std::endl;
	}
	std::cout << "NOTE: targets y = f(g(zeta3*pi^k)), k in {-3..0}; dropped " << nDomain << " (domain error), " << nRange << " (|y|<1e-30 or >1e30). "
		"FINAL TARGET COUNT = " << main.size() << std::endl;

	const auto t0 = std::chrono::steady_clock::now();
	if (doAlgebraic)
	{
		std::vector<PolySearchTarget> targets;
		for (auto& m : main) targets.push_back({ m.name, m.y });
		const size_t nMain = targets.size();
		auto addChk = [&](const std::string& nm, std::function<mpreal()> v)
		{
			targets.push_back({ "[CHECK] " + nm, [v](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return v(); } });
		};
		addChk("cos(arcsin(1/3)) = sqrt8/3 (deg 2)", []() { return mpfr::cos(mpfr::asin(mpreal(1) / 3)); });
		addChk("sin(arctan(2)) = 2/sqrt5 (deg 2)", []() { return mpfr::sin(mpfr::atan(mpreal(2))); });
		addChk("cosh(arcsinh(sqrt3)) = 2 (deg 1)", []() { return mpfr::cosh(mpfr::asinh(mpfr::sqrt(mpreal(3)))); });
		addChk("cos(arctan(3^(1/4))) = 1/sqrt(1+sqrt3) (deg 4)", []() { return mpfr::cos(mpfr::atan(mpfr::root(mpreal(3), 4))); });
		addChk("tanh(log 5) = 12/13 (deg 1)", []() { return mpfr::tanh(mpfr::log(mpreal(5))); });
		addChk("sin(arccos(2^(1/3)/2)) (deg 6)", []() { return mpfr::sin(mpfr::acos(mpfr::cbrt(mpreal(2)) / 2)); });
		const std::vector<int> expectDeg = { 2, 2, 1, 4, 1, 6 };

		const auto sm = reportPolynomialSearchParallel(targets, digits, maxDegree);

		std::cout << "\n===== ALGEBRAIC SUMMARY (" << digits << " digits, degree <= " << maxDegree << ", " << nMain << " targets) =====" << std::endl;
		int nFound = 0;
		for (size_t t = 0; t < nMain; ++t)
		{
			int firstDeg = 0;
			for (int d = 1; d <= maxDegree && !firstDeg; ++d)
				if (sm.results[t][d].status == PslqResult::Status::Found) firstDeg = d;
			if (firstDeg) { ++nFound; std::cout << targets[t].name << " | " << (sm.verified[t] > 0 ? "FOUND (verified)" : "SPURIOUS only") << ", first at degree " << firstDeg << std::endl; }
		}
		std::cout << "main targets with a relation: " << nFound << std::endl;
		std::cout << "min normBound per degree over all main targets without relation:" << std::endl;
		for (int d = 1; d <= maxDegree; ++d)
		{
			bool have = false; mpreal mn; std::string who;
			for (size_t t = 0; t < nMain; ++t)
			{
				bool anyFound = false;
				for (int e = 1; e <= maxDegree; ++e) if (sm.results[t][e].status == PslqResult::Status::Found) anyFound = true;
				if (anyFound) continue;
				const mpreal nb = sm.results[t][d].normBound;
				if (!have || nb < mn) { mn = nb; who = targets[t].name; have = true; }
			}
			if (have) std::cout << "  degree " << d << ": " << mn.toString("%.3Re") << "  (" << who << ")" << std::endl;
		}
		int nFail = 0;
		for (size_t c = 0; c < expectDeg.size(); ++c)
		{
			const size_t t = nMain + c;
			int firstDeg = 0;
			for (int d = 1; d <= maxDegree && !firstDeg; ++d)
				if (sm.results[t][d].status == PslqResult::Status::Found) firstDeg = d;
			if (expectDeg[c] > maxDegree) { std::cout << "SKIP (needs maxDegree >= " << expectDeg[c] << ") " << targets[t].name << std::endl; continue; }
			const bool ok = firstDeg == expectDeg[c] && sm.verified[t] > 0;
			if (!ok) ++nFail;
			std::cout << (ok ? "PASS " : "FAIL ") << targets[t].name << " : first degree " << firstDeg << ", verified " << sm.verified[t] << std::endl;
		}
		std::cout << "algebraic validation: " << (nFail == 0 ? "all PASS" : "some FAIL") << std::endl;
		std::cout << "elapsed (algebraic) " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
	}

	if (doRelations)
	{
		const auto t1 = std::chrono::steady_clock::now();
		const std::vector<std::string> labelsA = { "log|y|", "1", "log(pi)", "log2", "log3", "log5", "log7", "log11", "log13", "log(gamma)",
			"log(1+sqrt2)", "log(phi)", "log(2+sqrt3)" };
		const std::vector<std::string> labelsB = { "y", "1", "pi", "pi^2", "pi^3", "log2", "log3", "e", "gamma", "G", "sqrt2", "sqrt3", "sqrt5", "zeta3" };
		auto vecA = [](const mpreal& y)
		{
			return std::vector<mpreal>{ mpfr::log(mpfr::abs(y)), mpreal(1), mpfr::log(mpfr::const_pi()), mpfr::log(mpreal(2)), mpfr::log(mpreal(3)),
				mpfr::log(mpreal(5)), mpfr::log(mpreal(7)), mpfr::log(mpreal(11)), mpfr::log(mpreal(13)), mpfr::log(mpfr::const_euler()),
				mpfr::log(1 + mpfr::sqrt(mpreal(2))), mpfr::log((1 + mpfr::sqrt(mpreal(5))) / 2), mpfr::log(2 + mpfr::sqrt(mpreal(3))) };
		};
		auto vecB = [](const mpreal& y)
		{
			const mpreal pi = mpfr::const_pi();
			return std::vector<mpreal>{ y, mpreal(1), pi, pi * pi, pi * pi * pi, mpfr::log(mpreal(2)), mpfr::log(mpreal(3)), mpfr::exp(mpreal(1)),
				mpfr::const_euler(), mpfr::const_catalan(), mpfr::sqrt(mpreal(2)), mpfr::sqrt(mpreal(3)), mpfr::sqrt(mpreal(5)), mpfr::zeta(mpreal(3)) };
		};
		auto valA = [](bool small) { return mpfr::cbrt(mpreal(2)) * mpfr::sqrt(mpfr::const_pi()) * mpfr::exp(mpreal(1) / 5) / (small ? 4 : 1); };
		auto valB = [](bool small) { return (2 * mpfr::const_pi() - 3 - mpfr::log(mpreal(2)) / 5 - mpfr::sqrt(mpreal(3)) / 7) / (small ? 4 : 1); };

		struct Job
		{
			std::string name;
			bool isCheck, isA;
			std::function<std::vector<mpreal>(int)> compute;
			const std::vector<std::string>* labels;
			std::string text;
			LinearSearchOutcome oc;
		};
		std::vector<Job> jobs;
		for (auto& m : main)
		{
			auto yOf = m.y;
			jobs.push_back({ "(A) " + m.name, false, true, [yOf, vecA](int d) { return vecA(yOf(d)); }, &labelsA });
			jobs.push_back({ "(B) " + m.name, false, false, [yOf, vecB](int d) { return vecB(yOf(d)); }, &labelsB });
		}
		// single-function checks (same as the single-function test)
		for (const auto& fn : fns)
		{
			const bool sm = fn.small;
			auto chk = [fn, sm](int d, const std::function<mpreal(bool)>& val)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				return fn.f(fn.inv(val(sm)));
			};
			jobs.push_back({ "(A) [CHECK] " + fn.name + "(x0), f(x0) = 2^(1/3)pi^(1/2)e^(1/5)" + (sm ? "/4" : ""), true, true,
				[chk, vecA, valA](int d) { return vecA(chk(d, valA)); }, &labelsA });
			jobs.push_back({ "(B) [CHECK] " + fn.name + "(x0), f(x0) = 2pi-3-log2/5-sqrt3/7" + (sm ? " over 4" : ""), true, false,
				[chk, vecB, valB](int d) { return vecB(chk(d, valB)); }, &labelsB });
		}
		// composite checks: y = f(g(x0)) with x0 = g^-1(f^-1(v))
		for (const auto& f : fns)
			for (const auto& g : fns)
			{
				const bool pickA = (f.name == "cosh" && g.name == "arcsinh") || (f.name == "sin" && g.name == "arctan") || (f.name == "exp" && g.name == "arcsinh");
				if (!pickA) continue;
				const bool sm = f.small;
				auto chk = [f, g, sm](int d, const std::function<mpreal(bool)>& val)
				{
					mpreal::set_default_prec(mpfr::digits2bits(d));
					return f.f(g.f(g.inv(f.inv(val(sm)))));
				};
				jobs.push_back({ "(A) [CHECK] composite " + f.name + "(" + g.name + "(x0))", true, true, [chk, vecA, valA](int d) { return vecA(chk(d, valA)); }, &labelsA });
				jobs.push_back({ "(B) [CHECK] composite " + f.name + "(" + g.name + "(x0))", true, false, [chk, vecB, valB](int d) { return vecB(chk(d, valB)); }, &labelsB });
			}
		// fixed known composites (B): sinh(log 2) = 3/4 ; log(sinh(log 2)) = log3 - 2 log2 ; log(cosh(log 3)) = log5 - log3 (A: y = log(5/3) not in basis; tested as B-like via explicit relation below)
		jobs.push_back({ "(B) [CHECK] sinh(log 2) = 3/4", true, false, [vecB](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return vecB(mpfr::sinh(mpfr::log(mpreal(2)))); }, &labelsB });
		jobs.push_back({ "(B) [CHECK] log(sinh(log 2)) = log3 - 2log2", true, false, [vecB](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return vecB(mpfr::log(mpfr::sinh(mpfr::log(mpreal(2))))); }, &labelsB });
		jobs.push_back({ "(B') [CHECK] log(cosh(log 3)) = log5 - log3 (vector y, 1, log3, log5)", true, false, [](int d) {
			mpreal::set_default_prec(mpfr::digits2bits(d));
			return std::vector<mpreal>{ mpfr::log(mpfr::cosh(mpfr::log(mpreal(3)))), mpreal(1), mpfr::log(mpreal(3)), mpfr::log(mpreal(5)), mpfr::const_pi() }; },
			&labelsB });
		jobs.back().labels = nullptr;
		static const std::vector<std::string> labelsBp = { "y", "1", "log3", "log5", "pi" };
		jobs.back().labels = &labelsBp;

		std::cout << "RELATIONS: " << jobs.size() << " jobs (" << main.size() << " main targets x 2 + checks); (A) n=13 multiplicative, (B) n=14 additive." << std::endl;
		std::mutex mtx;
		std::atomic<size_t> next(0);
		auto worker = [&]()
		{
			for (;;)
			{
				const size_t i = next++;
				if (i >= jobs.size()) return;
				std::ostringstream os;
				os.precision(30);
				Job& j = jobs[i];
				const auto tj = std::chrono::steady_clock::now();
				j.oc = reportLinearRelationSearch(os, j.name, j.compute, *j.labels, digits);
				os << "elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tj).count() << " s" << std::endl;
				j.text = os.str();
				std::lock_guard<std::mutex> lk(mtx);
				std::cout << j.text << std::endl;
			}
		};
		std::vector<std::thread> th;
		for (int t = 0; t < 10; ++t) th.emplace_back(worker);
		for (auto& t : th) t.join();

		std::cout << "\n===== RELATIONS SUMMARY (" << digits << " digits) =====" << std::endl;
		int nFail = 0, nFound = 0;
		for (const auto& j : jobs)
			if (j.isCheck)
			{
				const bool ok = j.oc.found && j.oc.verified;
				if (!ok) ++nFail;
				std::cout << (ok ? "PASS " : "FAIL ") << j.name << std::endl;
			}
		std::cout << "relations validation: " << (nFail == 0 ? "all PASS" : "some FAIL") << std::endl;
		for (const auto& j : jobs)
			if (!j.isCheck && j.oc.found)
			{
				++nFound;
				std::cout << j.name << " | " << (j.oc.verified ? "FOUND (verified)" : "found but NOT verified") << std::endl;
			}
		std::cout << "main jobs with a relation: " << nFound << std::endl;
		// min normBound over A and B separately (normBound is a string)
		for (int isA = 1; isA >= 0; --isA)
		{
			bool have = false; mpreal mn; std::string who;
			for (const auto& j : jobs)
				if (!j.isCheck && !j.oc.found && (j.isA == (bool)isA) && !j.oc.normBound.empty())
				{
					mpreal nb(j.oc.normBound);
					if (!have || nb < mn) { mn = nb; who = j.name; have = true; }
				}
			if (have) std::cout << "min normBound " << (isA ? "(A)" : "(B)") << ": " << mn.toString("%.3Re") << "  (" << who << ")" << std::endl;
		}
		std::cout << "elapsed (relations) " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count() << " s" << std::endl;
	}
	std::cout << "total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
}


namespace
{
	// Shared by the *_highdeg wrappers. Prints per-target status, summary, min normBound, and validation results.
	struct HdCheck
	{
		size_t index;      // index into targets
		int minTrueDeg;    // required true degree of the found relation (>= ; 0 = any)
	};

	void reportHighDegSummary(const std::vector<PolySearchTarget>& targets, size_t nMain, const PolySearchSummary& sm,
		const std::vector<int>& checkMinDeg, int digits, int degree)
	{
		auto trueDegOf = [](const PslqResult& r)
		{
			int td = 0;
			for (size_t i = 0; i < r.relation.size(); ++i) if (r.relation[i] != 0) td = static_cast<int>(i);
			return td;
		};
		std::cout << "\n===== HIGHDEG SUMMARY (" << digits << " digits, only degree " << degree << " [covers all degrees <= " << degree << "], "
			<< nMain << " main targets) =====" << std::endl;
		int nFound = 0;
		bool have = false; mpreal mn; std::string who;
		for (size_t t = 0; t < nMain; ++t)
		{
			const PslqResult& r = sm.results[t][degree];
			const bool found = r.status == PslqResult::Status::Found;
			std::cout << targets[t].name << " | " << toString(r.status) << " | ";
			if (found)
			{
				++nFound;
				std::cout << (sm.verified[t] > 0 ? "FOUND (verified)" : "SPURIOUS") << ", true degree " << trueDegOf(r) << std::endl;
			}
			else
			{
				std::cout << "normBound " << r.normBound.toString("%.3Re") << std::endl;
				if (!have || r.normBound < mn) { mn = r.normBound; who = targets[t].name; have = true; }
			}
		}
		std::cout << "main targets with a relation: " << nFound << " / " << nMain << std::endl;
		if (have) std::cout << "MIN normBound over targets without relation: " << mn.toString("%.3Re") << "  (" << who << ")" << std::endl;
		int nFail = 0;
		for (size_t c = 0; c < checkMinDeg.size(); ++c)
		{
			const size_t t = nMain + c;
			const PslqResult& r = sm.results[t][degree];
			const bool found = r.status == PslqResult::Status::Found;
			const int td = found ? trueDegOf(r) : -1;
			const bool ok = found && sm.verified[t] > 0 && td >= checkMinDeg[c];
			if (!ok) ++nFail;
			std::cout << (ok ? "PASS " : "FAIL ") << targets[t].name << " : status " << toString(r.status) << ", true degree " << td
				<< " (required >= " << checkMinDeg[c] << "), verified " << sm.verified[t] << std::endl;
		}
		std::cout << "validation: " << (nFail == 0 ? "all PASS" : "some FAIL") << " (" << checkMinDeg.size() << " cases)" << std::endl;
	}

	void applyStrideEnv(std::vector<PolySearchTarget>& main)
	{
		if (const char* s = std::getenv("ZHD_STRIDE"))
		{
			const size_t st = std::max(1, std::atoi(s));
			std::vector<PolySearchTarget> kept;
			for (size_t i = 0; i < main.size(); i += st) kept.push_back(main[i]);
			main = kept;
			std::cout << "SMOKE: ZHD_STRIDE=" << st << std::endl;
		}
	}
}

// Single functions f(t), t = zeta3 * pi^k (k in ks; NOTE: opposite sign convention to test_pslq_zeta3_elementary_functions),
// algebraic of degree <= `degree`?  Only degree == `degree` is run (the vector (1,..,x^d) contains all lower degrees).
void test_pslq_zeta3_elementary_functions_highdeg(int digits, int degree, std::vector<int> ks)
{
	std::cout.precision(60);
	struct Fn
	{
		std::string name;
		std::function<mpreal(const mpreal&)> f;
		std::function<mpreal(int)> checkC; // known x0 with f(x0) algebraic
		int checkK;
		std::string checkNote;
	};
	const std::vector<Fn> fns = {
		{ "exp", [](const mpreal& t) { return mpfr::exp(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "exp(x0)=1+2^(1/3): deg 3" },
		{ "log", [](const mpreal& t) { return mpfr::log(t); }, [](int) { return mpfr::exp(mpfr::sqrt(mpreal(2))); }, 0, "x0=exp(sqrt2): log=sqrt2" },
		{ "sin", [](const mpreal& t) { return mpfr::sin(t); }, [](int) { return mpfr::const_pi() / 5; }, 0, "c=pi/5: deg 4" },
		{ "cos", [](const mpreal& t) { return mpfr::cos(t); }, [](int) { return mpfr::const_pi() / 7; }, 0, "c=pi/7: deg 3" },
		{ "tan", [](const mpreal& t) { return mpfr::tan(t); }, [](int) { return mpfr::const_pi() / 5; }, 0, "c=pi/5: deg 4" },
		{ "sinh", [](const mpreal& t) { return mpfr::sinh(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "c=log(1+2^(1/3)): deg 3" },
		{ "cosh", [](const mpreal& t) { return mpfr::cosh(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "c=log(1+2^(1/3)): deg 3" },
		{ "tanh", [](const mpreal& t) { return mpfr::tanh(t); }, [](int) { return mpfr::log(1 + mpfr::cbrt(mpreal(2))); }, 0, "c=log(1+2^(1/3)): deg 3" },
		{ "arctan", [](const mpreal& t) { return mpfr::atan(t); }, [](int) { return mpfr::tan(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=tan(sqrt2/3): sqrt2/3" },
		{ "arcsinh", [](const mpreal& t) { return mpfr::asinh(t); }, [](int) { return mpfr::sinh(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=sinh(sqrt2/3): sqrt2/3" },
		{ "arccosh", [](const mpreal& t) { return mpfr::acosh(t); }, [](int) { return mpfr::cosh(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=cosh(sqrt2/3): sqrt2/3" },
		{ "arcsin(1/t)", [](const mpreal& t) { return mpfr::asin(1 / t); }, [](int) { return 1 / mpfr::sin(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=1/sin(sqrt2/3): sqrt2/3" },
		{ "arccos(1/t)", [](const mpreal& t) { return mpfr::acos(1 / t); }, [](int) { return 1 / mpfr::cos(mpfr::sqrt(mpreal(2)) / 3); }, 0, "x0=1/cos(sqrt2/3): sqrt2/3" },
		{ "log(t-1)", [](const mpreal& t) { return mpfr::log(t - 1); }, [](int) { return 1 + mpfr::exp(mpfr::sqrt(mpreal(2))); }, 0, "x0=1+exp(sqrt2): sqrt2" },
		{ "t^t", [](const mpreal& t) { return mpfr::pow(t, t); }, [](int) {
				// solve c^c = 2 by Newton on g(c) = c log c - log 2
				const mpreal l2 = mpfr::log(mpreal(2));
				mpreal c = 1.5;
				for (int i = 0; i < 200; ++i)
					c -= (c * mpfr::log(c) - l2) / (mpfr::log(c) + 1);
				return c; }, 0, "c^c=2: rational 2" },
		{ "Gamma", [](const mpreal& t) { return mpfr::gamma(t); }, [](int) { return mpreal(4); }, 0, "c=4: Gamma=6 (weak check)" },
		{ "exp(1/t)", [](const mpreal& t) { return mpfr::exp(1 / t); }, [](int) { return 1 / mpfr::log(mpreal(2)); }, 0, "c=1/log2: 2" },
	};
	std::vector<PolySearchTarget> main;
	for (const auto& fn : fns)
		for (int k : ks)
		{
			mpreal::set_default_prec(mpfr::digits2bits(50));
			if (mpfr::isnan(fn.f(mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)))))
			{
				std::cout << "skip " << fn.name << "(zeta3*pi^" << k << "): outside the domain of the function" << std::endl;
				continue;
			}
			main.push_back({ fn.name + "(zeta3*pi^" + std::to_string(k) + ")", [fn, k](int d)
				{
					mpreal::set_default_prec(mpfr::digits2bits(d));
					return fn.f(mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)));
				} });
		}
	applyStrideEnv(main);
	std::vector<PolySearchTarget> targets = main;
	const size_t nMain = targets.size();
	std::vector<int> checkMinDeg;
	for (const auto& fn : fns)
	{
		targets.push_back({ "[CHECK] " + fn.name + "(c / pi^2), c = x0 pi^2  (" + fn.checkNote + ")", [fn](int d)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				const mpreal pi2 = mpfr::const_pi() * mpfr::const_pi();
				const mpreal c = fn.checkC(d) * pi2;
				return fn.f(c / pi2);
			} });
		checkMinDeg.push_back(1);
	}
	// high-degree checks: cos(2 pi/65) has degree phi(65)/2 = 24; log(exp(2^(1/3)+3^(1/8))) = 2^(1/3)+3^(1/8) has degree 24.
	const int hd = 24;
	if (degree >= hd)
	{
		targets.push_back({ "[CHECK] cos(c / pi^2), x0 = 2 pi/65 (algebraic degree 24)", [](int d)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				const mpreal pi2 = mpfr::const_pi() * mpfr::const_pi();
				const mpreal c = (2 * mpfr::const_pi() / 65) * pi2;
				return mpfr::cos(c / pi2);
			} });
		checkMinDeg.push_back(hd);
		targets.push_back({ "[CHECK] log(c / pi^2), x0 = exp(2^(1/3)+3^(1/8)) (algebraic degree 24)", [](int d)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				const mpreal pi2 = mpfr::const_pi() * mpfr::const_pi();
				const mpreal c = mpfr::exp(mpfr::cbrt(mpreal(2)) + mpfr::root(mpreal(3), 8)) * pi2;
				return mpfr::log(c / pi2);
			} });
		checkMinDeg.push_back(hd);
	}
	std::cout << "NOTE: targets f(zeta3*pi^k), k in {";
	for (int k : ks) std::cout << " " << k;
	std::cout << " }. TARGET COUNT = " << nMain << " main + " << checkMinDeg.size() << " validation" << std::endl;
	const auto sm = reportPolynomialSearchParallel(targets, digits, degree, true, 10);
	reportHighDegSummary(targets, nMain, sm, checkMinDeg, digits, degree);
}

// Compositions y = f(g(zeta3 * pi^k)), k in ks, algebraicity only (degree == `degree` only).
void test_pslq_zeta3_composite_functions_highdeg(int digits, int degree, std::vector<int> ks)
{
	std::cout.precision(30);
	struct Fn
	{
		std::string name;
		std::function<mpreal(const mpreal&)> f;
		std::function<mpreal(const mpreal&)> inv;
		bool small;
	};
	const std::vector<Fn> fns = {
		{ "exp", [](const mpreal& t) { return mpfr::exp(t); }, [](const mpreal& v) { return mpfr::log(v); }, false },
		{ "log", [](const mpreal& t) { return mpfr::log(t); }, [](const mpreal& v) { return mpfr::exp(v); }, false },
		{ "sin", [](const mpreal& t) { return mpfr::sin(t); }, [](const mpreal& v) { return mpfr::asin(v); }, true },
		{ "cos", [](const mpreal& t) { return mpfr::cos(t); }, [](const mpreal& v) { return mpfr::acos(v); }, true },
		{ "tan", [](const mpreal& t) { return mpfr::tan(t); }, [](const mpreal& v) { return mpfr::atan(v); }, true },
		{ "sinh", [](const mpreal& t) { return mpfr::sinh(t); }, [](const mpreal& v) { return mpfr::asinh(v); }, false },
		{ "cosh", [](const mpreal& t) { return mpfr::cosh(t); }, [](const mpreal& v) { return mpfr::acosh(v); }, false },
		{ "tanh", [](const mpreal& t) { return mpfr::tanh(t); }, [](const mpreal& v) { return mpfr::atanh(v); }, true },
		{ "arctan", [](const mpreal& t) { return mpfr::atan(t); }, [](const mpreal& v) { return mpfr::tan(v); }, true },
		{ "arcsinh", [](const mpreal& t) { return mpfr::asinh(t); }, [](const mpreal& v) { return mpfr::sinh(v); }, false },
		{ "arcsin", [](const mpreal& t) { return mpfr::asin(t); }, [](const mpreal& v) { return mpfr::sin(v); }, true },
		{ "arccos", [](const mpreal& t) { return mpfr::acos(t); }, [](const mpreal& v) { return mpfr::cos(v); }, true },
	};
	auto isInversePair = [](const std::string& a, const std::string& b)
	{
		static const std::vector<std::pair<std::string, std::string>> inv = { { "exp", "log" }, { "sin", "arcsin" }, { "tan", "arctan" }, { "sinh", "arcsinh" }, { "cos", "arccos" } };
		for (auto& p : inv) if ((p.first == a && p.second == b) || (p.first == b && p.second == a)) return true;
		return false;
	};
	auto tOf = [](int k) { return mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)); };
	std::vector<PolySearchTarget> main;
	int nDomain = 0, nRange = 0;
	for (const auto& f : fns)
		for (const auto& g : fns)
		{
			if (f.name == g.name || isInversePair(f.name, g.name)) continue;
			for (int k : ks)
			{
				mpreal::set_default_prec(mpfr::digits2bits(50));
				const mpreal y50 = f.f(g.f(tOf(k)));
				if (mpfr::isnan(y50) || mpfr::isinf(y50)) { ++nDomain; continue; }
				const mpreal ay = mpfr::abs(y50);
				if (ay < mpreal("1e-30") || ay > mpreal("1e30")) { ++nRange; continue; }
				main.push_back({ f.name + "(" + g.name + "(zeta3*pi^" + std::to_string(k) + "))", [f, g, k, tOf](int d)
					{
						mpreal::set_default_prec(mpfr::digits2bits(d));
						return f.f(g.f(tOf(k)));
					} });
			}
		}
	applyStrideEnv(main);
	std::vector<PolySearchTarget> targets = main;
	const size_t nMain = targets.size();
	std::vector<int> checkMinDeg;
	auto addChk = [&](const std::string& nm, std::function<mpreal()> v, int minDeg)
	{
		targets.push_back({ "[CHECK] " + nm, [v](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return v(); } });
		checkMinDeg.push_back(minDeg);
	};
	addChk("cos(arcsin(1/3)) = sqrt8/3 (deg 2)", []() { return mpfr::cos(mpfr::asin(mpreal(1) / 3)); }, 2);
	addChk("sin(arctan(2)) = 2/sqrt5 (deg 2)", []() { return mpfr::sin(mpfr::atan(mpreal(2))); }, 2);
	addChk("cosh(arcsinh(sqrt3)) = 2 (deg 1)", []() { return mpfr::cosh(mpfr::asinh(mpfr::sqrt(mpreal(3)))); }, 1);
	addChk("cos(arctan(3^(1/4))) = 1/sqrt(1+sqrt3) (deg 4)", []() { return mpfr::cos(mpfr::atan(mpfr::root(mpreal(3), 4))); }, 4);
	addChk("tanh(log 5) = 12/13 (deg 1)", []() { return mpfr::tanh(mpfr::log(mpreal(5))); }, 1);
	addChk("sin(arccos(2^(1/3)/2)) (deg 6)", []() { return mpfr::sin(mpfr::acos(mpfr::cbrt(mpreal(2)) / 2)); }, 6);
	// high-degree: cosh(arccosh(a)) with a = 2^(1/4)+3^(1/4) (degree 16); cos(arctan(tan(2 pi/51))) = cos(2 pi/51) (degree phi(51)/2 = 16)
	const int hd = 16;
	if (degree >= hd)
	{
		addChk("cosh(arccosh(2^(1/4)+3^(1/4))) (deg 16)", []() { return mpfr::cosh(mpfr::acosh(mpfr::root(mpreal(2), 4) + mpfr::root(mpreal(3), 4))); }, hd);
		addChk("cos(arctan(tan(2 pi/51))) = cos(2 pi/51) (deg 16)", []() { return mpfr::cos(mpfr::atan(mpfr::tan(2 * mpfr::const_pi() / 51))); }, hd);
	}
	std::cout << "NOTE: targets y = f(g(zeta3*pi^k)), k in {";
	for (int k : ks) std::cout << " " << k;
	std::cout << " }; dropped " << nDomain << " (domain error), " << nRange << " (|y|<1e-30 or >1e30). TARGET COUNT = " << nMain
		<< " main + " << checkMinDeg.size() << " validation" << std::endl;
	const auto sm = reportPolynomialSearchParallel(targets, digits, degree, true, 10);
	reportHighDegSummary(targets, nMain, sm, checkMinDeg, digits, degree);
}


// Multi-level compositions y = f1(f2(...(fL(t)))), t = zeta3 * pi^k, L = minLevel..maxLevel; algebraicity only (degree == `degree` only).
// Pruning: adjacent equal or mutually inverse functions are dropped; domain/range errors, numerical duplicates (also against levels < minLevel)
// and targets that lose precision are dropped. Env ZHD_STRIDE (smoke test only) subsamples the final targets.
void test_pslq_zeta3_multilevel_composite(int digits, int degree, std::vector<int> ks, int minLevel, int maxLevel)
{
	std::cout.precision(30);
	enum Dom { None, Pos, Unit, Tan };
	struct Fn
	{
		std::string name;
		std::function<mpreal(const mpreal&)> f;
		Dom dom;
	};
	const std::vector<Fn> fns = {
		{ "exp", [](const mpreal& t) { return mpfr::exp(t); }, None },
		{ "log", [](const mpreal& t) { return mpfr::log(t); }, Pos },
		{ "sin", [](const mpreal& t) { return mpfr::sin(t); }, None },
		{ "cos", [](const mpreal& t) { return mpfr::cos(t); }, None },
		{ "tan", [](const mpreal& t) { return mpfr::tan(t); }, Tan },
		{ "sinh", [](const mpreal& t) { return mpfr::sinh(t); }, None },
		{ "cosh", [](const mpreal& t) { return mpfr::cosh(t); }, None },
		{ "tanh", [](const mpreal& t) { return mpfr::tanh(t); }, None },
		{ "arctan", [](const mpreal& t) { return mpfr::atan(t); }, None },
		{ "arcsinh", [](const mpreal& t) { return mpfr::asinh(t); }, None },
		{ "arcsin", [](const mpreal& t) { return mpfr::asin(t); }, Unit },
		{ "arccos", [](const mpreal& t) { return mpfr::acos(t); }, Unit },
	};
	const int NF = static_cast<int>(fns.size());
	auto idx = [&](const std::string& n) { for (int i = 0; i < NF; ++i) if (fns[i].name == n) return i; return -1; };
	std::vector<std::vector<char>> forbidden(NF, std::vector<char>(NF, 0)); // forbidden[a][b]: a adjacent to b is dropped
	for (int i = 0; i < NF; ++i) forbidden[i][i] = 1;
	const char* invs[][2] = { { "exp", "log" }, { "sin", "arcsin" }, { "cos", "arccos" }, { "tan", "arctan" }, { "sinh", "arcsinh" } };
	for (auto& p : invs) { forbidden[idx(p[0])][idx(p[1])] = 1; forbidden[idx(p[1])][idx(p[0])] = 1; }
	// algebraic pairs {outer, inner}: outer(inner(x)) is an algebraic function A(x), so A(h) is algebraic iff h is.
	// Outermost-pair case is exactly covered by the shorter composite; for inner pairs the reduction is NOT valid
	// (f1(A(t)) is a new target), so by default only the outermost pair is pruned. ZML_ALGPAIR_ALL=1 prunes every adjacent pair.
	const char* algs[][2] = { { "cos", "arcsin" }, { "tan", "arcsin" }, { "sin", "arccos" }, { "tan", "arccos" }, { "sin", "arctan" }, { "cos", "arctan" },
		{ "cosh", "arcsinh" }, { "tanh", "arcsinh" }, { "exp", "arcsinh" }, { "sinh", "log" }, { "cosh", "log" }, { "tanh", "log" } };
	std::vector<std::vector<char>> algOI(NF, std::vector<char>(NF, 0)); // algOI[outer][inner]
	for (auto& p : algs) algOI[idx(p[0])][idx(p[1])] = 1;
	const bool algAll = std::getenv("ZML_ALGPAIR_ALL") && std::atoi(std::getenv("ZML_ALGPAIR_ALL")) != 0;
	if (algAll)
		for (int o = 0; o < NF; ++o) for (int in = 0; in < NF; ++in) if (algOI[o][in]) forbidden[in][o] = 1;

	// apply(i, x): reason 0 = ok, 1 = domain/nan/inf, 2 = range (|y|>1e30 or <1e-30)
	const mpreal big("1e30"), small("1e-30"), poleEps("1e-10");
	auto apply = [&](int i, const mpreal& x, mpreal& out) -> int
	{
		const Fn& fn = fns[i];
		if (fn.dom == Pos && !(x > 0)) return 1;
		if (fn.dom == Unit && mpfr::abs(x) > 1) return 1;
		if (fn.dom == Tan && mpfr::abs(mpfr::cos(x)) < poleEps) return 1;
		out = fn.f(x);
		if (mpfr::isnan(out) || mpfr::isinf(out)) return 1;
		const mpreal a = mpfr::abs(out);
		if (a > big || a < small) return 2;
		return 0;
	};
	// zeta(3) and pi are cached per precision (thread-local): recomputing mpfr::zeta for each of ~35k targets
	// made the serial target-evaluation phase take hours.
	auto tOf = [](int k)
	{
		thread_local mp_prec_t cachedPrec = 0;
		thread_local mpreal z3, piV;
		const mp_prec_t p = mpreal::get_default_prec();
		if (cachedPrec != p) { z3 = mpfr::zeta(mpreal(3)); piV = mpfr::const_pi(); cachedPrec = p; }
		return z3 * mpfr::pow(piV, mpreal(k));
	};

	// number of rule-valid continuations (outward) of length n after function `last`
	std::vector<std::vector<double>> comp(maxLevel + 1, std::vector<double>(NF, 1.0));
	for (int n = 1; n <= maxLevel; ++n)
		for (int a = 0; a < NF; ++a)
		{
			double s = 0;
			for (int b = 0; b < NF; ++b) if (!forbidden[a][b]) s += comp[n - 1][b];
			comp[n][a] = s;
		}

	struct Entry
	{
		mpreal v;
		int level, k;
		std::vector<int> app; // application order: app[0] innermost
		int fate = 0;         // 0 keep; 3 dup of lower level; 4 dup within run; 5 precision loss; 6 algebraic outermost pair
		bool ref = false;     // reference entry (not a target)
	};
	std::vector<Entry> all;
	const int nk = static_cast<int>(ks.size());
	std::vector<double> algTop(maxLevel + 1, 0), dropDomain(maxLevel + 1, 0), dropRange(maxLevel + 1, 0), valid(maxLevel + 1, 0), total(maxLevel + 1, 0);
	mpreal::set_default_prec(256);
	for (int L = 1; L <= maxLevel; ++L)
	{
		double tot = nk;
		for (int i = 0; i < L; ++i) tot *= NF;
		total[L] = tot;
		double v = 0;
		for (int a = 0; a < NF; ++a) v += comp[L - 1][a];
		valid[L] = v * nk;
	}
	for (int ki = 0; ki < nk; ++ki)
	{
		const mpreal t = tOf(ks[ki]);
		std::vector<int> app;
		std::function<void(const mpreal&)> dfs = [&](const mpreal& x)
		{
			const int depth = static_cast<int>(app.size());
			if (depth >= maxLevel) return;
			for (int i = 0; i < NF; ++i)
			{
				if (depth > 0 && forbidden[app.back()][i]) continue;
				mpreal y;
				const int r = apply(i, x, y);
				if (r)
				{
					for (int l = depth + 1; l <= maxLevel; ++l)
						(r == 1 ? dropDomain : dropRange)[l] += comp[l - depth - 1][i];
					continue;
				}
				app.push_back(i);
				all.push_back({ y, depth + 1, ks[ki], app, 0, false });
				if (!algAll && depth >= 1 && depth + 1 >= minLevel && algOI[i][app[app.size() - 2]]) { all.back().fate = 6; ++algTop[depth + 1]; }
				dfs(y);
				app.pop_back();
			}
		};
		dfs(t);
	}
	std::cout << "enumerated " << all.size() << " raw composites" << std::endl;
	// generation order: level, then outer-first lexicographic sequence, then k
	std::vector<size_t> ord(all.size());
	std::iota(ord.begin(), ord.end(), 0);
	auto outerFirst = [&](const Entry& e) { std::vector<int> s(e.app.rbegin(), e.app.rend()); return s; };
	std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b)
		{
			if (all[a].level != all[b].level) return all[a].level < all[b].level;
			const auto sa = outerFirst(all[a]), sb = outerFirst(all[b]);
			if (sa != sb) return sa < sb;
			return all[a].k < all[b].k;
		});
	std::vector<size_t> rank(all.size());
	for (size_t r = 0; r < ord.size(); ++r) rank[ord[r]] = r;

	// numerical dedup, per k (same t): key = max(|v|, 1/|v|) so that y, -y, 1/y, -1/y coincide.
	// Reference entries: t itself (level 0) and every composite of level < minLevel (already tested).
	const mpreal tol("1e-40");
	std::vector<double> dupLower(maxLevel + 1, 0), dupRun(maxLevel + 1, 0), precLoss(maxLevel + 1, 0);
	std::vector<double> dupLowerInv(maxLevel + 1, 0), dupRunInv(maxLevel + 1, 0);
	for (int k : ks)
	{
		all.push_back({ tOf(k), 0, k, {}, 0, true });
		all.back().ref = true;
		rank.push_back(0);
	}
	auto keyOf = [&](const Entry& e) { const mpreal a = mpfr::abs(e.v); return a < 1 ? 1 / a : a; };
	for (int k : ks)
	{
		std::vector<size_t> ids;
		for (size_t i = 0; i < all.size(); ++i) if (all[i].k == k && all[i].fate != 6) ids.push_back(i);
		std::vector<mpreal> key(all.size());
		for (size_t i : ids) key[i] = keyOf(all[i]);
		std::sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return key[a] < key[b]; });
		for (size_t s = 0; s < ids.size();)
		{
			size_t e = s + 1;
			while (e < ids.size() && key[ids[e]] - key[ids[e - 1]] <= tol * key[ids[e]]) ++e;
			if (e - s > 1)
			{
				bool hasRef = false;
				size_t best = ids[s];
				bool bestSet = false;
				for (size_t j = s; j < e; ++j)
				{
					const Entry& en = all[ids[j]];
					if (en.ref || en.level < minLevel) hasRef = true;
					else if (!bestSet || rank[ids[j]] < rank[best]) { best = ids[j]; bestSet = true; }
				}
				for (size_t j = s; j < e; ++j)
				{
					Entry& en = all[ids[j]];
					if (en.ref || en.level < minLevel) continue;
					if (!hasRef && ids[j] == best) continue;
					// direct (+-y) match or via 1/y? compare |v| with some reference/best entry
					bool direct = false;
					for (size_t q = s; q < e; ++q)
					{
						if (q == j) continue;
						const Entry& o = all[ids[q]];
						const bool oRef = o.ref || o.level < minLevel;
						if (hasRef ? !oRef : ids[q] != best) continue;
						if (mpfr::abs(mpfr::abs(o.v) - mpfr::abs(en.v)) <= tol * mpfr::abs(en.v)) { direct = true; break; }
					}
					if (hasRef) { en.fate = 3; ++(direct ? dupLower : dupLowerInv)[en.level]; }
					else { en.fate = 4; ++(direct ? dupRun : dupRunInv)[en.level]; }
				}
			}
			s = e;
		}
	}
	std::cout << "dedup done" << std::endl;
	// precision check on survivors: recompute at 2 precisions, need >= `digits` agreeing digits
	const mpfr_prec_t bitsD = mpfr::digits2bits(digits);
	std::map<std::pair<int, mpfr_prec_t>, mpreal> tCache;
	for (int k : ks)
		for (mpfr_prec_t bits : { bitsD + 50, bitsD + 150 })
		{
			mpreal::set_default_prec(bits);
			tCache[{ k, bits }] = tOf(k);
		}
	auto evalSeq = [&](const std::vector<int>& app, int k, mpfr_prec_t bits, mpreal& out) -> bool
	{
		mpreal::set_default_prec(bits);
		mpreal x = tCache.at({ k, bits });
		for (int i : app)
		{
			mpreal y;
			if (apply(i, x, y)) return false;
			x = y;
		}
		out = x;
		return true;
	};
	{
		std::vector<size_t> todo;
		for (size_t i = 0; i < all.size(); ++i)
			if (!all[i].ref && all[i].level >= minLevel && !all[i].fate) todo.push_back(i);
		std::atomic<size_t> nxt{ 0 };
		std::vector<std::thread> pool;
		for (int th = 0; th < 10; ++th)
			pool.emplace_back([&]()
				{
					for (size_t q; (q = nxt++) < todo.size();)
					{
						Entry& en = all[todo[q]];
						mpreal a, b;
						bool ok = evalSeq(en.app, en.k, bitsD + 50, a) && evalSeq(en.app, en.k, bitsD + 150, b);
						if (ok)
						{
							mpreal::set_default_prec(bitsD + 150);
							ok = mpfr::abs(a - b) < mpfr::abs(b) * mpfr::pow(mpreal(10), -digits);
						}
						if (!ok) en.fate = 5;
					}
				});
		for (auto& th : pool) th.join();
		for (size_t i : todo) if (all[i].fate == 5) ++precLoss[all[i].level];
	}
	auto seqName = [&](const Entry& e)
	{
		std::string s;
		for (size_t i = e.app.size(); i-- > 0;) s += fns[e.app[i]].name + "(";
		s += "zeta3*pi^" + std::to_string(e.k);
		s += std::string(e.app.size(), ')');
		return s;
	};
	std::cout << "NOTE: multilevel targets, k in {";
	for (int k : ks) std::cout << " " << k;
	std::cout << " }, levels " << minLevel << ".." << maxLevel << ", " << digits << " digits, degree " << degree << std::endl;
	std::vector<PolySearchTarget> main;
	for (size_t r = 0; r < ord.size(); ++r)
	{
		const Entry& en = all[ord[r]];
		if (en.ref || en.level < minLevel || en.fate) continue;
		auto cache = std::make_shared<std::map<mpfr_prec_t, mpreal>>(); // t at given bits (xAtPrec is called from one thread only)
		const std::vector<int> app = en.app;
		const int k = en.k;
		main.push_back({ seqName(en), [=](int d)
			{
				const mpfr_prec_t bits = mpfr::digits2bits(d) + 50;
				mpreal::set_default_prec(bits);
				auto it = cache->find(bits);
				if (it == cache->end()) it = cache->emplace(bits, tOf(k)).first;
				mpreal x = it->second;
				for (int i : app)
				{
					x = fns[i].f(x);
				}
				mpreal::set_default_prec(mpfr::digits2bits(d));
				mpreal r(0, mpfr::digits2bits(d));
				r = x;
				return r;
			} });
	}
	// funcs captured by reference above would dangle; fns is local to this function, which outlives reportPolynomialSearchParallel. OK.
	for (int L = minLevel; L <= maxLevel; ++L)
	{
		double kept = 0;
		for (const auto& en : all) if (!en.ref && en.level == L && !en.fate) ++kept;
		std::cout << "LEVEL " << L << ": all sequences " << total[L] << ", rule-pruned (equal/inverse neighbours) " << total[L] - valid[L]
			<< ", algebraic outermost pair " << algTop[L] << ", domain errors " << dropDomain[L] << ", range (|y|>1e30 or <1e-30) " << dropRange[L]
			<< ", dup of lower-level composite/t (+-y) " << dupLower[L] << " (via 1/y) " << dupLowerInv[L]
			<< ", dup within run (+-y) " << dupRun[L] << " (via 1/y) " << dupRunInv[L]
			<< ", precision loss " << precLoss[L] << ", FINAL " << kept << std::endl;
	}
	std::cout << "TOTAL TARGETS BEFORE RANGE/SKIP: " << main.size() << std::endl;
	if (const char* r = std::getenv("ZML_RANGE")) // a:b -> main targets with index in [a, b)
	{
		size_t lo = 0, hi = main.size();
		if (std::sscanf(r, "%zu:%zu", &lo, &hi) == 2)
		{
			hi = std::min(hi, main.size());
			lo = std::min(lo, hi);
			main = std::vector<PolySearchTarget>(main.begin() + lo, main.begin() + hi);
			std::cout << "RESUME: ZML_RANGE=" << lo << ":" << hi << std::endl;
		}
	}
	if (const char* f = std::getenv("ZML_SKIP_DONE")) // previous output: skip targets whose job line shows a non-Found status at this degree
	{
		std::ifstream in(f);
		std::set<std::string> done;
		std::string line;
		const std::string tag = ", degree " + std::to_string(degree) + ": ";
		while (std::getline(in, line))
		{
			const size_t b = line.find("] ");
			const size_t e = line.rfind(tag);
			if (line.find("  [") != 0 || b == std::string::npos || e == std::string::npos || e < b) continue;
			const std::string st = line.substr(e + tag.size());
			if (st.rfind("Found", 0) == 0 || st.rfind("Precision", 0) == 0) continue; // re-run (need verification / unreliable)
			done.insert(line.substr(b + 2, e - b - 2));
		}
		std::vector<PolySearchTarget> rest;
		for (auto& t : main) if (!done.count(t.name)) rest.push_back(t);
		std::cout << "RESUME: ZML_SKIP_DONE=" << f << ": skipped " << main.size() - rest.size() << " done targets, " << rest.size() << " remain" << std::endl;
		main = rest;
	}
	applyStrideEnv(main);
	std::vector<PolySearchTarget> targets = main;
	const size_t nMain = targets.size();
	std::vector<int> checkMinDeg;
	auto addChk = [&](const std::string& nm, std::function<mpreal()> v, int minDeg)
	{
		targets.push_back({ "[CHECK] " + nm, [v](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return v(); } });
		checkMinDeg.push_back(minDeg);
	};
	addChk("cos(arctan(sinh(arcsinh(2)))) = 1/sqrt5 (deg 2)", []() { return mpfr::cos(mpfr::atan(mpfr::sinh(mpfr::asinh(mpreal(2))))); }, 2);
	addChk("tanh(log(cosh(arccosh(3)))) = 4/5 (deg 1)", []() { return mpfr::tanh(mpfr::log(mpfr::cosh(mpfr::acosh(mpreal(3))))); }, 1);
	addChk("cosh(arcsinh(sin(arcsin(2^(-1/3))))) = sqrt(1+2^(-2/3)) (deg 6)", []() { return mpfr::cosh(mpfr::asinh(mpfr::sin(mpfr::asin(mpfr::cbrt(mpreal(1) / 2))))); }, 6);
	addChk("sin(arctan(sinh(arcsinh(3^(1/8))))) = c/sqrt(1+c^2), c=3^(1/8) (deg 8)", []() { return mpfr::sin(mpfr::atan(mpfr::sinh(mpfr::asinh(mpfr::root(mpreal(3), 8))))); }, 8);
	{
		const int D = degree;
		addChk("tanh(log(cosh(arccosh(2^(1/D)+1)))) = (a^2-1)/(a^2+1), D=" + std::to_string(D) + " (deg D)",
			[D]() { return mpfr::tanh(mpfr::log(mpfr::cosh(mpfr::acosh(mpfr::root(mpreal(2), D) + 1)))); }, D);
		addChk("tan(arctan(cos(arccos(2^(-1/D))))) = 2^(-1/D), D=" + std::to_string(D) + " (deg D)",
			[D]() { return mpfr::tan(mpfr::atan(mpfr::cos(mpfr::acos(mpreal(1) / mpfr::root(mpreal(2), D))))); }, D);
	}
	std::cout << "TARGET COUNT = " << nMain << " main + " << checkMinDeg.size() << " validation" << std::endl;
	const auto sm = reportPolynomialSearchParallel(targets, digits, degree, true, 10);
	reportHighDegSummary(targets, nMain, sm, checkMinDeg, digits, degree);
}

// y = f(zeta3 * (a x)^(b w)) algebraic (= alpha), a algebraic, b rational, x and w transcendental.  u = g(alpha) > 0,  g = f^-1.
//   log zeta3 = log u - b w (log a + log x).
// Forms (what is absorbed into the PSLQ basis, so that no alpha grid is needed):
//   GEN (sin, cos, tan, sinh, ..., alpha inside a transcendental g; alpha from a grid):
//        (L = log u - log zeta3, w*{log2,log3,log5,log7,log(1+sqrt2),log phi,1,log pi,log gamma,log log2,log log3} [, 1])         n = 12 [13]
//   identity (u = alpha):  (log zeta3, log2,log3,log5,log7,log(1+sqrt2),log phi, w*{...11})                                       n = 18 [19]
//   log (u = exp(alpha)):  (log zeta3, 1,sqrt2,sqrt3,sqrt5,sqrt6, w*{...11})                                                      n = 17
//   exp (u = log(alpha)):  (log zeta3, log2,log3,log5,log7, loglog2,loglog3,loglog5,loglog7, w*{...11} [, 1])                    n = 20 [21]
// When w = 1, the w*X columns that duplicate plain columns are dropped.
// Env vars (smoke tests): ZETA3_TE_THREADS (default 10), ZETA3_TE_JOBS (evenly spaced sample of that many production jobs),
//   ZETA3_TE_PMAX / ZETA3_TE_QMAX (rational grid, default 60 / 30), ZETA3_TE_QUAD (0/1, default 1), ZETA3_TE_COUNT_ONLY (1: print job counts only),
//   ZETA3_TE_SKIP_DONE=<old output path> (resume: skip production jobs whose old line has status none; others and CHECK jobs rerun).
// variant: 0 = without constant column, 1 = with constant column only, 2 = both.
static void zeta3TranscendentalExponentImpl(int digits, int variant, bool absorbedMode, int maxPrime, int maxPrimeLogLog, bool extMode = false)
{
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto envInt = [](const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; };
	const int pMax = envInt("ZETA3_TE_PMAX", 60), qMax = envInt("ZETA3_TE_QMAX", 30), useQuad = envInt("ZETA3_TE_QUAD", 1);
	const int nThreads = std::max(1, envInt("ZETA3_TE_THREADS", 10)), sampleJobs = envInt("ZETA3_TE_JOBS", 0), countOnly = envInt("ZETA3_TE_COUNT_ONLY", 0);
	auto nanv = []() { mpreal r; r.setNan(); return r; };
	const auto savedPrec = mpreal::get_default_prec();
	mpreal::set_default_prec(mpfr::digits2bits(50));

	// ---- functions f with the branches of g = f^-1 (u values; NaN when outside the domain) ----
	typedef std::function<std::vector<mpreal>(const mpreal&)> InvFn;
	struct TFn { std::string name; int form; std::vector<std::string> bl; InvFn inv; };
	enum { GEN = 0, ID = 1, LOG = 2, EXP = 3 };
	auto newton = [](const std::function<mpreal(const mpreal&)>& g, const std::function<mpreal(const mpreal&)>& dg, mpreal x)
	{
		const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() + 20);
		for (int i = 0; i < 300; ++i)
		{
			const mpreal dx = g(x) / dg(x);
			x -= dx;
			if (mpfr::abs(dx) < eps) break;
		}
		return x;
	};
	auto single = [](const std::function<mpreal(const mpreal&)>& g) { return InvFn([g](const mpreal& a) { return std::vector<mpreal>{ g(a) }; }); };
	const std::vector<TFn> fns = {
		{ "identity", ID, { "u=alpha" }, single([](const mpreal& a) { return a; }) },
		{ "log", LOG, { "exp(alpha)" }, single([](const mpreal& a) { return mpfr::exp(a); }) },
		{ "exp", EXP, { "log(alpha)" }, single([](const mpreal& a) { return mpfr::log(a); }) },
		{ "sin", GEN, { "u0", "u0+2pi", "pi-u0", "3pi-u0" }, [](const mpreal& a) {
				const mpreal u0 = mpfr::asin(a), p = mpfr::const_pi();
				return std::vector<mpreal>{ u0, u0 + 2 * p, p - u0, 3 * p - u0 }; } },
		{ "cos", GEN, { "u0", "u0+2pi", "2pi-u0", "4pi-u0" }, [](const mpreal& a) {
				const mpreal u0 = mpfr::acos(a), p = mpfr::const_pi();
				return std::vector<mpreal>{ u0, u0 + 2 * p, 2 * p - u0, 4 * p - u0 }; } },
		{ "tan", GEN, { "u0", "u0+pi", "u0+2pi" }, [](const mpreal& a) {
				const mpreal u0 = mpfr::atan(a), p = mpfr::const_pi();
				return std::vector<mpreal>{ u0, u0 + p, u0 + 2 * p }; } },
		{ "sinh", GEN, { "asinh(alpha)" }, single([](const mpreal& a) { return mpfr::asinh(a); }) },
		{ "cosh", GEN, { "acosh(alpha)" }, single([](const mpreal& a) { return mpfr::acosh(a); }) },
		{ "tanh", GEN, { "atanh(alpha)" }, single([](const mpreal& a) { return mpfr::atanh(a); }) },
		{ "arctan", GEN, { "tan(alpha)" }, single([nanv](const mpreal& a) { return (a > 0 && a < mpfr::const_pi() / 2) ? mpfr::tan(a) : nanv(); }) },
		{ "arcsinh", GEN, { "sinh(alpha)" }, single([](const mpreal& a) { return mpfr::sinh(a); }) },
		{ "arccosh", GEN, { "cosh(alpha)" }, single([](const mpreal& a) { return mpfr::cosh(a); }) },
		{ "arcsin(1/t)", GEN, { "1/sin(alpha)" }, single([nanv](const mpreal& a) { return (a > 0 && a <= mpfr::const_pi() / 2) ? 1 / mpfr::sin(a) : nanv(); }) },
		{ "arccos(1/t)", GEN, { "1/cos(alpha)" }, single([nanv](const mpreal& a) { return (a > 0 && a < mpfr::const_pi() / 2) ? 1 / mpfr::cos(a) : nanv(); }) },
		{ "log(t-1)", GEN, { "1+exp(alpha)" }, single([](const mpreal& a) { return 1 + mpfr::exp(a); }) },
		{ "t^t", GEN, { "u^u=alpha, u>1/e" }, single([nanv, newton](const mpreal& a) {
				if (!(a >= mpfr::exp(-1 / mpfr::exp(mpreal(1))))) return nanv();
				if (a == 1) return mpreal(1);
				const mpreal la = mpfr::log(a);
				return newton([&](const mpreal& c) { return c * mpfr::log(c) - la; }, [](const mpreal& c) { return mpfr::log(c) + 1; }, a > 1 ? a + 1 : mpreal(1)); }) },
		{ "Gamma", GEN, { "Gamma(u)=alpha, u>1.4616" }, single([nanv, newton](const mpreal& a) {
				if (!(a >= mpfr::gamma(mpreal("1.46163214496836234126265954232572132846819620400644")))) return nanv();
				const mpreal la = mpfr::log(a);
				return newton([&](const mpreal& c) { return mpfr::lngamma(c) - la; }, [](const mpreal& c) { return mpfr::digamma(c); }, a + 2); }) },
		{ "exp(1/t)", GEN, { "1/log(alpha)" }, single([](const mpreal& a) { return 1 / mpfr::log(a); }) },
	};
	auto findF = [&](const std::string& n) { for (size_t i = 0; i < fns.size(); ++i) if (fns[i].name == n) return (int)i; return -1; };

	// ---- alpha grid (GEN functions only) ----
	struct Alpha { std::string name; std::function<mpreal()> val; };
	std::vector<Alpha> alphas;
	for (int p = 1; !absorbedMode && p <= pMax; ++p)
		for (int q = 1; q <= qMax; ++q)
			if (std::gcd(p, q) == 1)
			{
				alphas.push_back({ std::to_string(p) + "/" + std::to_string(q), [p, q]() { return mpreal(p) / q; } });
				alphas.push_back({ "-" + std::to_string(p) + "/" + std::to_string(q), [p, q]() { return -mpreal(p) / q; } });
			}
	if (useQuad && !absorbedMode)
	{
		for (int d : { 2, 3, 5 })
			for (int u = -3; u <= 3; ++u)
				for (int v = -3; v <= 3; ++v)
					for (int c = 1; c <= 4; ++c)
					{
						if (v == 0 || std::gcd(std::gcd(std::abs(u), std::abs(v)), c) != 1) continue;
						alphas.push_back({ "(" + std::to_string(u) + "+" + std::to_string(v) + "*sqrt" + std::to_string(d) + ")/" + std::to_string(c),
							[=]() { return (mpreal(u) + v * mpfr::sqrt(mpreal(d))) / c; } });
					}
		for (int b : { 2, 3 })
			for (int inv = 0; inv < 2; ++inv)
				for (int sg = 0; sg < 2; ++sg)
					alphas.push_back({ std::string(sg ? "-" : "") + (inv ? "1/" : "") + std::to_string(b) + "^(1/3)",
						[=]() { mpreal r = mpfr::cbrt(mpreal(b)); if (inv) r = 1 / r; return sg ? -r : r; } });
	}

	std::vector<int> primes;
	for (int q = 2; q <= std::max(maxPrime, maxPrimeLogLog); ++q)
	{
		bool pr = true;
		for (int d = 2; d * d <= q; ++d) if (q % d == 0) pr = false;
		if (pr) primes.push_back(q);
	}
	// ---- w ----
	struct WSpec { std::string name; std::function<mpreal()> val; };
	std::vector<WSpec> ws = {
		{ "1", []() { return mpreal(1); } }, { "pi", []() { return mpfr::const_pi(); } }, { "e", []() { return mpfr::exp(mpreal(1)); } },
		{ "gamma", []() { return mpfr::const_euler(); } }, { "log2", []() { return mpfr::log(mpreal(2)); } },
		{ "log3", []() { return mpfr::log(mpreal(3)); } }, { "pi^2", []() { return mpfr::const_pi() * mpfr::const_pi(); } },
		{ "sqrt2*pi", []() { return mpfr::sqrt(mpreal(2)) * mpfr::const_pi(); } },
	};
	if (extMode)
	{
		// extended w set: 1, pi, e, gamma, G, log p (p <= maxPrime), pi^2, pi^3, sqrt2*pi, sqrt3*pi, log pi
		ws.clear();
		ws.push_back({ "1", []() { return mpreal(1); } }); ws.push_back({ "pi", []() { return mpfr::const_pi(); } });
		ws.push_back({ "e", []() { return mpfr::exp(mpreal(1)); } }); ws.push_back({ "gamma", []() { return mpfr::const_euler(); } });
		ws.push_back({ "G", []() { return mpfr::const_catalan(); } });
		for (int q : primes) if (q <= maxPrime) ws.push_back({ "log" + std::to_string(q), [q]() { return mpfr::log(mpreal(q)); } });
		ws.push_back({ "pi^2", []() { return mpfr::const_pi() * mpfr::const_pi(); } });
		ws.push_back({ "pi^3", []() { return mpfr::pow(mpfr::const_pi(), 3); } });
		ws.push_back({ "sqrt2*pi", []() { return mpfr::sqrt(mpreal(2)) * mpfr::const_pi(); } });
		ws.push_back({ "sqrt3*pi", []() { return mpfr::sqrt(mpreal(3)) * mpfr::const_pi(); } });
		ws.push_back({ "log(pi)", []() { return mpfr::log(mpfr::const_pi()); } });
	}
	auto findW = [&](const std::string& n) { for (size_t i = 0; i < ws.size(); ++i) if (ws[i].name == n) return (int)i; return -1; };

	// ---- columns ----
	std::map<std::string, std::function<mpreal()>> base = {
		{ "1", []() { return mpreal(1); } },
		{ "log(1+sqrt2)", []() { return mpfr::log(1 + mpfr::sqrt(mpreal(2))); } },
		{ "log(phi)", []() { return mpfr::log((1 + mpfr::sqrt(mpreal(5))) / 2); } },
		{ "log(pi)", []() { return mpfr::log(mpfr::const_pi()); } }, { "log(gamma)", []() { return mpfr::log(mpfr::const_euler()); } },
		{ "log(G)", []() { return mpfr::log(mpfr::const_catalan()); } },
		{ "sqrt2", []() { return mpfr::sqrt(mpreal(2)); } }, { "sqrt3", []() { return mpfr::sqrt(mpreal(3)); } },
		{ "sqrt5", []() { return mpfr::sqrt(mpreal(5)); } }, { "sqrt6", []() { return mpfr::sqrt(mpreal(6)); } },
	};
	for (int q : primes)
	{
		base["log" + std::to_string(q)] = [q]() { return mpfr::log(mpreal(q)); };
		base["log(log" + std::to_string(q) + ")"] = [q]() { return mpfr::log(mpfr::log(mpreal(q))); };
	}
	typedef std::vector<std::pair<std::string, bool>> ColSpec; // (base name, multiplied by w)
	auto colSpec = [&](int form, const std::string& wname, bool wc)
	{
		std::vector<std::string> plain, logP, llP, wf;
		for (int q : primes) { if (q <= maxPrime) logP.push_back("log" + std::to_string(q)); if (q <= maxPrimeLogLog) llP.push_back("log(log" + std::to_string(q) + ")"); }
		if (form == ID) { plain = logP; plain.push_back("log(1+sqrt2)"); plain.push_back("log(phi)"); }
		if (form == LOG) plain = { "1", "sqrt2", "sqrt3", "sqrt5", "sqrt6" };
		if (form == EXP) { plain = logP; plain.insert(plain.end(), llP.begin(), llP.end()); }
		wf = logP;
		if (extMode)
		{
			for (const char* n : { "log(1+sqrt2)", "log(phi)", "1", "log(pi)", "log(gamma)", "log(G)" }) wf.push_back(n);
			for (int q : primes) if (q <= maxPrime) wf.push_back("log(log" + std::to_string(q) + ")");
		}
		else for (const char* n : { "log(1+sqrt2)", "log(phi)", "1", "log(pi)", "log(gamma)", "log(log2)", "log(log3)" }) wf.push_back(n);
		auto has = [&](const std::string& n) { return std::find(plain.begin(), plain.end(), n) != plain.end(); };
		ColSpec cs;
		for (const auto& p : plain) cs.push_back({ p, false });
		for (const auto& n : wf)
		{
			// drop w*X when it numerically equals a plain column
			if (wname == "1" && has(n)) continue;
			if (n == "1" && wname == "log2" && has("log2")) continue;
			if (n == "1" && wname == "log3" && has("log3")) continue;
			if (extMode && n == "1" && wname.compare(0, 3, "log") == 0 && wname != "log(pi)" && has(wname)) continue;
			cs.push_back({ n, true });
		}
		if (wc) cs.push_back({ "1", false });
		return cs;
	};

	// ---- jobs ----
	struct Job
	{
		int fi = 0, ai = -1, br = 0, wi = 0, wc = 0, ci = -1;
		LinearSearchOutcome oc;
		double secs = 0;
		std::string kind, name;
		bool checkPass = false;
	};
	auto probeBranches = [&](const TFn& fn, const mpreal& a)
	{
		std::vector<int> keep;
		const std::vector<mpreal> us = fn.inv(a);
		for (size_t b = 0; b < us.size(); ++b)
		{
			const mpreal& u = us[b];
			if (!mpfr::isfinite(u) || !(u > mpreal("1e-8"))) continue;
			bool dup = false;
			for (int k : keep) if (mpfr::abs(us[k] - u) < mpreal("1e-30")) dup = true;
			if (!dup) keep.push_back((int)b);
		}
		return keep;
	};
	// validation cases: c = g(alpha0) / (a0 x0)^(b0 w0); expected relation given by labels
	struct ChkSpec
	{
		std::string f; Alpha al; int br; std::string w, desc; std::function<mpreal()> a0, x0; long bp, bq;
		std::vector<std::pair<std::string, long>> exp;
		int needPrime = 0;
		bool ext = false;
	};
	const std::vector<ChkSpec> specs = {
		{ "tan", { "1/2", []() { return mpreal(1) / 2; } }, 0, "e", "a0=3, x0=pi, b0=2/5",
			[]() { return mpreal(3); }, []() { return mpfr::const_pi(); }, 2, 5, { { "L", 5 }, { "w*log3", -2 }, { "w*log(pi)", -2 } } },
		{ "sin", { "1/3", []() { return mpreal(1) / 3; } }, 2, "gamma", "reflected branch pi-asin(1/3), a0=5/7, x0=log3, b0=1",
			[]() { return mpreal(5) / 7; }, []() { return mpfr::log(mpreal(3)); }, 1, 1, { { "L", 1 }, { "w*log5", -1 }, { "w*log7", 1 }, { "w*log(log3)", -1 } } },
		{ "exp", { "3", []() { return mpreal(3); } }, 0, "log2", "alpha0=3 (on grid), a0=sqrt2, x0=gamma, b0=-3/4",
			[]() { return mpfr::sqrt(mpreal(2)); }, []() { return mpfr::const_euler(); }, -3, 4, { { "logz", 8 }, { "log(log3)", -8 }, { "w*log2", -3 }, { "w*log(gamma)", -6 } } },
		{ "identity", { "1/sqrt2", []() { return 1 / mpfr::sqrt(mpreal(2)); } }, 0, "pi", "alpha0=1/sqrt2 (on grid), a0=phi, x0=e, b0=1/3",
			[]() { return (1 + mpfr::sqrt(mpreal(5))) / 2; }, []() { return mpfr::exp(mpreal(1)); }, 1, 3, { { "logz", 6 }, { "log2", 3 }, { "w*log(phi)", 2 }, { "w*1", 2 } } },
		{ "identity", { "2^(3/7)*3^(-1/5)", []() { return mpfr::pow(mpreal(2), mpreal(3) / 7) * mpfr::pow(mpreal(3), -mpreal(1) / 5); } }, 0, "e",
			"alpha0=2^(3/7)3^(-1/5) (off grid), a0=1+sqrt2, x0=gamma, b0=3/4",
			[]() { return 1 + mpfr::sqrt(mpreal(2)); }, []() { return mpfr::const_euler(); }, 3, 4,
			{ { "logz", 140 }, { "log2", -60 }, { "log3", 28 }, { "w*log(1+sqrt2)", 105 }, { "w*log(gamma)", 105 } } },
		{ "log", { "1/3+sqrt5/7", []() { return mpreal(1) / 3 + mpfr::sqrt(mpreal(5)) / 7; } }, 0, "log3",
			"alpha0=1/3+sqrt5/7 (off grid), a0=2, x0=pi, b0=-2/3",
			[]() { return mpreal(2); }, []() { return mpfr::const_pi(); }, -2, 3, { { "logz", 21 }, { "1", -7 }, { "sqrt5", -3 }, { "w*log2", -14 }, { "w*log(pi)", -14 } } },
		{ "exp", { "5^(2/9)", []() { return mpfr::pow(mpreal(5), mpreal(2) / 9); } }, 0, "gamma",
			"alpha0=5^(2/9) (off grid), a0=3, x0=e, b0=1/2",
			[]() { return mpreal(3); }, []() { return mpfr::exp(mpreal(1)); }, 1, 2,
			{ { "logz", 2 }, { "log2", -2 }, { "log3", 4 }, { "log(log5)", -2 }, { "w*log3", 1 }, { "w*1", 1 } } },
		{ "identity", { "29^(1/3)/2", []() { return mpfr::cbrt(mpreal(29)) / 2; } }, 0, "pi",
			"alpha0=29^(1/3)/2 (prime 29, off grid), a0=phi, x0=e, b0=2/3",
			[]() { return (1 + mpfr::sqrt(mpreal(5))) / 2; }, []() { return mpfr::exp(mpreal(1)); }, 2, 3,
			{ { "logz", 3 }, { "log29", -1 }, { "log2", 3 }, { "w*log(phi)", 2 }, { "w*1", 2 } }, 29 },
		// ---- extended-set validations (ext mode only) ----
		{ "identity", { "7^(2/5)/3", []() { return mpfr::pow(mpreal(7), mpreal(2) / 5) / 3; } }, 0, "log29",
			"[ext] x=G, w=log29: alpha0=7^(2/5)/3 (off grid), a0=5, b0=1/2",
			[]() { return mpreal(5); }, []() { return mpfr::const_catalan(); }, 1, 2,
			{ { "logz", 10 }, { "log7", -4 }, { "log3", 10 }, { "w*log5", 5 }, { "w*log(G)", 5 } }, 29, true },
		{ "exp", { "11^(3/4)", []() { return mpfr::pow(mpreal(11), mpreal(3) / 4); } }, 0, "G",
			"[ext] x=log23, w=G: alpha0=11^(3/4) (off grid), a0=7, b0=-1/3",
			[]() { return mpreal(7); }, []() { return mpfr::log(mpreal(23)); }, -1, 3,
			{ { "logz", 3 }, { "log3", -3 }, { "log2", 6 }, { "log(log11)", -3 }, { "w*log7", -1 }, { "w*log(log23)", -1 } }, 23, true },
		{ "log", { "2/5+sqrt6/3", []() { return mpreal(2) / 5 + mpfr::sqrt(mpreal(6)) / 3; } }, 0, "pi^3",
			"[ext] x=log31, w=pi^3: alpha0=2/5+sqrt6/3 (off grid), a0=13, b0=1/3",
			[]() { return mpreal(13); }, []() { return mpfr::log(mpreal(31)); }, 1, 3,
			{ { "logz", 15 }, { "1", -6 }, { "sqrt6", -5 }, { "w*log13", 5 }, { "w*log(log31)", 5 } }, 31, true },
		{ "log", { "3/7+sqrt5/2", []() { return mpreal(3) / 7 + mpfr::sqrt(mpreal(5)) / 2; } }, 0, "sqrt3*pi",
			"[ext] x=pi, w=sqrt3*pi, f=log: alpha0=3/7+sqrt5/2 (off grid), a0=phi, b0=1/2",
			[]() { return (1 + mpfr::sqrt(mpreal(5))) / 2; }, []() { return mpfr::const_pi(); }, 1, 2,
			{ { "logz", 14 }, { "1", -6 }, { "sqrt5", -7 }, { "w*log(phi)", 7 }, { "w*log(pi)", 7 } }, 0, true },
		{ "identity", { "3^(1/4)*13^(-1/2)", []() { return mpfr::pow(mpreal(3), mpreal(1) / 4) * mpfr::pow(mpreal(13), -mpreal(1) / 2); } }, 0, "e",
			"alpha0=3^(1/4)13^(-1/2), a0=23 (prime 23 in w*log), x0=gamma, b0=-1/2",
			[]() { return mpreal(23); }, []() { return mpfr::const_euler(); }, -1, 2,
			{ { "logz", 4 }, { "log3", -1 }, { "log13", 2 }, { "w*log23", -2 }, { "w*log(gamma)", -2 } }, 23 },
	};

	std::vector<Job> checks, prod;
	for (size_t ci = 0; ci < specs.size(); ++ci)
	{
		const int fi = findF(specs[ci].f);
		if ((fns[fi].form == GEN) == absorbedMode || specs[ci].needPrime > maxPrime || (specs[ci].ext && !extMode)) continue;
		for (int wc = 0; wc < 2; ++wc)
		{
			if (wc && fns[fi].form == LOG) continue; // plain 1 is already in the basis
			Job j; j.fi = fi; j.br = specs[ci].br; j.wi = findW(specs[ci].w); j.wc = wc; j.ci = (int)ci;
			checks.push_back(j);
		}
	}
	std::vector<long> jobsPerF(fns.size(), 0);
	for (size_t fi = 0; fi < fns.size(); ++fi)
	{
		if ((fns[fi].form == GEN) == absorbedMode) continue;
		std::vector<std::pair<int, int>> abList; // (alpha index, branch)
		if (fns[fi].form == GEN)
		{
			for (size_t ai = 0; ai < alphas.size(); ++ai)
				for (int b : probeBranches(fns[fi], alphas[ai].val()))
					abList.push_back({ (int)ai, b });
		}
		else abList.push_back({ -1, 0 });
		for (const auto& ab : abList)
			for (size_t wi = 0; wi < ws.size(); ++wi)
				for (int wc = 0; wc < 2; ++wc)
				{
					if (wc == 0 && variant == 1) continue;
					if (wc == 1 && variant == 0) continue;
					if (wc == 1 && (ws[wi].name == "1" || fns[fi].form == LOG)) continue;
					Job j; j.fi = (int)fi; j.ai = ab.first; j.br = ab.second; j.wi = (int)wi; j.wc = wc;
					prod.push_back(j);
					++jobsPerF[fi];
				}
	}
	const size_t totalProd = prod.size();
	std::cout << "NOTE: y = f(zeta3 (a x)^(b w)) algebraic. log zeta3 = log u - b w (log a + log x), u = g(alpha) > 0. digits = " << digits
		<< ", variant = " << variant << ", threads = " << nThreads << ", rational grid p<=" << pMax << " q<=" << qMax << ", quad/cuberoot grid = " << useQuad
		<< ", alphas = " << alphas.size() << std::endl;
	std::cout << "TOTAL production jobs = " << totalProd << " + " << checks.size() << " validation jobs" << std::endl;
	for (size_t i = 0; i < fns.size(); ++i) std::cout << "  jobs for f=" << fns[i].name << ": " << jobsPerF[i] << std::endl;
	if (extMode)
	{
		std::cout << "EXT MODE: x set = e, pi, gamma, G, log p (p<=" << maxPrime << ", as loglog p); w set size = " << ws.size() << ", loglog plain p<=" << maxPrimeLogLog << std::endl;
		std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_transcendental_exponent_absorbed_ext_" << digits << "digits_p" << maxPrime << ".txt" << std::endl;
		std::map<int, int> nHist;
		for (const auto& j : prod) ++nHist[(int)colSpec(fns[j.fi].form, ws[j.wi].name, j.wc != 0).size() + 1];
		for (const auto& kv : nHist)
			std::cout << "  n = " << kv.first << ": " << kv.second << " jobs, PSLQ power ~ 10^" << (int)(0.8 * digits / kv.first) << " (coefficient norm)" << std::endl;
		std::cout << "  total production jobs " << prod.size() << ", n range " << (nHist.empty() ? 0 : nHist.begin()->first) << ".." << (nHist.empty() ? 0 : nHist.rbegin()->first) << std::endl;
	}
	mpreal::set_default_prec(savedPrec);
	struct Built { std::string name; std::vector<std::string> labels; std::function<std::vector<mpreal>(int)> compute; };
	auto build = [&](const Job& j)
	{
		Built b;
		const TFn& fn = fns[j.fi];
		const int form = fn.form;
		const WSpec& w = ws[j.wi];
		const bool isChk = j.ci >= 0;
		const Alpha* al = isChk ? &specs[j.ci].al : (j.ai >= 0 ? &alphas[j.ai] : nullptr);
		const ColSpec cs = colSpec(form, w.name, j.wc != 0);
		b.labels.push_back(form == GEN ? "L" : "logz");
		for (const auto& c : cs) b.labels.push_back((c.second ? "w*" : "") + c.first);
		b.name = std::string(isChk ? "[CHECK] " : "") + "f=" + fn.name + (al ? " alpha=" + al->name + " branch=" + fn.bl[j.br] : std::string(" (alpha absorbed)"))
			+ " w=" + w.name + (j.wc ? " [const]" : "") + " n=" + std::to_string(b.labels.size()) + (isChk ? " " + specs[j.ci].desc : std::string());
		const InvFn inv = fn.inv;
		const auto av = al ? al->val : std::function<mpreal()>();
		const auto wv = w.val;
		const int br = j.br;
		std::function<mpreal()> zfn = []() { return mpfr::zeta(mpreal(3)); };
		if (isChk)
		{
			const ChkSpec& sp = specs[j.ci];
			const auto a0 = sp.a0, x0 = sp.x0;
			const long bp = sp.bp, bq = sp.bq;
			zfn = [=]() { return inv(av())[br] / mpfr::pow(a0() * x0(), mpreal(bp) / bq * wv()); };
		}
		const std::map<std::string, std::function<mpreal()>>* basep = &base;
		b.compute = [=](int)
		{
			mpreal first = mpfr::log(zfn());
			if (form == GEN) first = mpfr::log(inv(av())[br]) - first;
			std::vector<mpreal> v = { first };
			const mpreal wvv = wv();
			for (const auto& c : cs)
			{
				const mpreal x = basep->at(c.first)();
				v.push_back(c.second ? wvv * x : x);
			}
			return v;
		};
		return b;
	};

	// ---- resume: skip production jobs that a previous output shows as finished with status "none" ----
	// Key = full job name (f, alpha, branch, w, [const], n) = text between "JOB i/N " and " | kind | normBound ...". The counter is ignored.
	// Lines with [CHECK] and lines with any status other than none are never skipped.
	if (const char* skipPath = std::getenv("ZETA3_TE_SKIP_DONE"))
	{
		std::map<std::string, int> nameCount;
		for (const auto& j : prod) ++nameCount[build(j).name];
		size_t dupNames = 0;
		for (const auto& kv : nameCount) if (kv.second > 1) ++dupNames;
		std::map<std::string, double> done; // name -> normBound
		std::set<std::string> ambiguous;
		std::ifstream in(skipPath);
		std::string line;
		size_t oldLines = 0;
		while (std::getline(in, line))
		{
			if (line.compare(0, 4, "JOB ") != 0) continue;
			const size_t sp = line.find(' ', 4);
			if (sp == std::string::npos) continue;
			const size_t sep = line.find(" | ", sp + 1);
			if (sep == std::string::npos) continue;
			const std::string name = line.substr(sp + 1, sep - sp - 1);
			if (name.compare(0, 8, "[CHECK] ") == 0) continue;
			const size_t sep2 = line.find(" | ", sep + 3);
			if (sep2 == std::string::npos) continue;
			const std::string kind = line.substr(sep + 3, sep2 - sep - 3);
			const size_t nb = line.find("normBound ", sep2);
			if (nb == std::string::npos) continue;
			++oldLines;
			if (kind != "none") { ambiguous.insert(name); continue; }
			if (done.count(name)) ambiguous.insert(name);
			done[name] = std::strtod(line.c_str() + nb + 10, nullptr);
		}
		// conservative: a name that also appears with a non-none status (or twice) is rerun
		size_t skipped = 0;
		double minSkippedNb = 1e300;
		std::vector<Job> rest;
		for (const auto& j : prod)
		{
			const std::string nm = build(j).name;
			const auto it = done.find(nm);
			if (it != done.end() && !ambiguous.count(nm) && nameCount[nm] == 1) { ++skipped; minSkippedNb = std::min(minSkippedNb, it->second); }
			else rest.push_back(j);
		}
		prod.swap(rest);
		std::cout << "RESUME from " << skipPath << ": old job lines parsed = " << oldLines << ", duplicate production names in this run = " << dupNames
			<< ", skipped = " << skipped << ", remaining = " << prod.size() << std::endl;
		std::cout << "RESUME skipped jobs: min normBound = " << minSkippedNb << " (combine with the min of this run's summary)" << std::endl;
	}
	if (countOnly) return;
	if (sampleJobs > 0 && (size_t)sampleJobs < prod.size())
	{
		std::vector<Job> sub;
		for (size_t i = 0; i < (size_t)sampleJobs; ++i) sub.push_back(prod[i * prod.size() / sampleJobs]);
		prod.swap(sub);
	}

	// ---- run: validation first, then production ----
	// ZETA3_TE_ONLY=<index>: run only that production job (0-based, no validation) -- timing tests.
	if (const char* only = std::getenv("ZETA3_TE_ONLY")) { const size_t k = std::min((size_t)std::atol(only), prod.size() - 1); Job jj = prod[k]; prod.assign(1, jj); checks.clear(); }
	std::vector<Job*> all;
	for (auto& j : checks) all.push_back(&j);
	for (auto& j : prod) all.push_back(&j);
	std::mutex mtx;
	std::atomic<size_t> next(0);
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t i = next++;
			if (i >= all.size()) return;
			Job& j = *all[i];
			const Built bt = build(j);
			j.name = bt.name;
			const auto t0 = std::chrono::steady_clock::now();
			std::ostringstream os;
			os.precision(30);
			j.oc = reportLinearRelationSearch(os, bt.name, bt.compute, bt.labels, digits);
			j.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			bool l0 = true;
			if (j.oc.found)
			{
				l0 = j.oc.coeffs[0].find_first_not_of("-0") == std::string::npos;
				j.kind = !j.oc.verified ? "unverified" : (l0 ? "degenerate" : "real");
			}
			else j.kind = "none";
			std::string chkMsg;
			if (j.ci >= 0)
			{
				bool ok = j.oc.found && j.oc.verified && !l0 && j.oc.coeffs.size() == bt.labels.size();
				if (ok)
				{
					std::map<std::string, long> ex(specs[j.ci].exp.begin(), specs[j.ci].exp.end());
					const long s = std::atol(j.oc.coeffs[0].c_str()) > 0 ? 1 : -1;
					for (size_t k = 0; k < bt.labels.size(); ++k)
					{
						const auto it = ex.find(bt.labels[k]);
						if (std::atol(j.oc.coeffs[k].c_str()) != s * (it == ex.end() ? 0 : it->second)) ok = false;
					}
				}
				j.checkPass = ok;
				chkMsg = std::string("  check: ") + (ok ? "DETECTED, VERIFIED, coefficients match expected" : "FAILED (not detected or coefficients differ)");
			}
			std::lock_guard<std::mutex> lk(mtx);
			if (j.ci >= 0 || j.oc.found) std::cout << os.str();
			std::cout << "JOB " << (i + 1) << "/" << all.size() << " " << bt.name << " | " << j.kind << " | normBound " << j.oc.normBound
				<< " | " << j.secs << " s" << std::endl;
			if (!chkMsg.empty()) std::cout << chkMsg << std::endl;
		}
	};
	std::vector<std::thread> th;
	for (int t = 0; t < nThreads; ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();

	// ---- summary ----
	std::cout << "\n===== SUMMARY (" << digits << " digits, variant " << variant << ") =====" << std::endl;
	int nReal = 0, nDeg = 0, nUnv = 0;
	double minAll = 1e300;
	std::vector<double> minF(fns.size(), 1e300), secF(fns.size(), 0);
	std::vector<int> cntF(fns.size(), 0), realF(fns.size(), 0), degF(fns.size(), 0);
	for (const auto& j : prod)
	{
		++cntF[j.fi]; secF[j.fi] += j.secs;
		if (j.kind == "real") { ++nReal; ++realF[j.fi]; std::cout << "REAL RELATION: " << j.name << std::endl; }
		else if (j.kind == "degenerate") { ++nDeg; ++degF[j.fi]; std::cout << "DEGENERATE (coefficient of first column is 0): " << j.name << std::endl; }
		else if (j.kind == "unverified") { ++nUnv; std::cout << "UNVERIFIED: " << j.name << std::endl; }
		else
		{
			const double nb = std::strtod(j.oc.normBound.c_str(), nullptr);
			minAll = std::min(minAll, nb); minF[j.fi] = std::min(minF[j.fi], nb);
		}
	}
	std::cout << "jobs run = " << prod.size() << ", real relations = " << nReal << ", degenerate = " << nDeg << ", unverified = " << nUnv << std::endl;
	std::cout << "min normBound (jobs without relation) overall = " << minAll << std::endl;
	for (size_t i = 0; i < fns.size(); ++i)
		std::cout << "  f=" << fns[i].name << ": jobs " << cntF[i] << ", real " << realF[i] << ", degenerate " << degF[i]
		<< ", min normBound " << minF[i] << ", mean time " << (cntF[i] ? secF[i] / cntF[i] : 0.0) << " s" << std::endl;
	std::cout << "--- validation ---" << std::endl;
	int chkFail = 0;
	for (const auto& j : checks)
	{
		if (!j.checkPass) ++chkFail;
		std::cout << (j.checkPass ? "PASS " : "FAIL ") << j.name << std::endl;
	}
	std::cout << "validation: " << (chkFail == 0 ? "all PASS" : "some FAIL") << std::endl;
	std::cout << "total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s" << std::endl;
}

void test_pslq_zeta3_transcendental_exponent_absorbed(int digits, int maxPrime, int maxPrimeLogLog)
{
	zeta3TranscendentalExponentImpl(digits, 2, true, maxPrime, maxPrimeLogLog);
}

void test_pslq_zeta3_transcendental_exponent_absorbed_ext(int digits, int maxPrime, int maxPrimeLogLog)
{
	zeta3TranscendentalExponentImpl(digits, 2, true, maxPrime, maxPrimeLogLog, true);
}

void test_pslq_zeta3_transcendental_exponent_grid(int digits, int maxPrime, int variant)
{
	zeta3TranscendentalExponentImpl(digits, variant, false, maxPrime, 3);
}

// ===================================================================================================================
// y = f(zeta3 * (a x)^(b w)) with a GENERAL algebraic number y (degree <= `degree`): polynomial PSLQ on (1, y, ..., y^degree).
// Targets: f in {identity, log, exp, sin, cos, tan, sinh, cosh, tanh, arctan, arcsinh, arccosh, arcsin(1/t), arccos(1/t), log(t-1), t^t, Gamma, exp(1/t)},
//   a in {1,2,3,5,1/2,1/3,2/3,3/2}, x in {e,pi,gamma,G,log2,log3}, w in {1,pi,e,gamma,G,log2,log3,log5,pi^2,pi^3,sqrt2*pi,sqrt3*pi,log pi},
//   b in {+-1,+-2,+-3,+-1/2,+-1/3,+-2/3,+-3/2}.
// Dedup stages (per f, counts printed): (1) trivial rule, (2) symbolic key of u, (3) domain/non-finite, (4) range |y|>1e30 or <1e-30 (also pre-checks
//   for overflow), (5) y within 10^-(D/2) of an integer (saturation artifacts), (6) ill-conditioned y: within 10^-(0.4 D/degree) of an integer,
//   (7) numeric duplicates up to +-y and 1/y within 10^-(D/2) (global over all f; the earliest target is kept).
// Env vars: ZETA3_TEP_THREADS (default 10), ZETA3_TEP_COUNT_ONLY=1 (dedup counts only), ZETA3_TEP_SKIP_DONE=<old output> (skip jobs with status none),
//   ZETA3_TEP_ONLY=<idx> (run only the idx-th job after dedup, 0-based, no validation), ZETA3_TEP_JOBS=<n> (evenly spaced sample of n jobs),
//   ZETA3_TEP_CHECK_ONLY=1 (run validation only), ZETA3_TEP_NOCHECK=1 (skip validation).
// Output: results/zeta3_transcendental_exponent_polynomial_<digits>digits_deg<degree>.txt (redirect stdout).
namespace
{
	struct TepQ
	{
		long n = 0, d = 1;
		TepQ() {}
		TepQ(long n_, long d_ = 1) { const long g = std::gcd(std::labs(n_), std::labs(d_)); n = n_ / (g ? g : 1); d = d_ / (g ? g : 1); if (d < 0) { n = -n; d = -d; } }
		TepQ operator+(const TepQ& o) const { return TepQ(n * o.d + o.n * d, d * o.d); }
		TepQ operator*(const TepQ& o) const { return TepQ(n * o.n, d * o.d); }
		std::string str() const { return d == 1 ? std::to_string(n) : std::to_string(n) + "/" + std::to_string(d); }
		mpreal val() const { return mpreal(n) / d; }
	};

	struct TepGrid
	{
		std::vector<TepQ> A, B;
		std::vector<std::string> X, W, XAtom, WAtom;
		std::vector<std::function<mpreal()>> xv, wv;
	};
	struct TepSpec { int f, a, x, w, b; const TepGrid* g; }; // indices into the grid g

	const char* const kTepF[] = { "identity", "log", "exp", "sin", "cos", "tan", "sinh", "cosh", "tanh", "arctan", "arcsinh", "arccosh",
		"arcsin(1/t)", "arccos(1/t)", "log(t-1)", "t^t", "Gamma", "exp(1/t)" };
	const int kTepNF = 18;
	const long kTepPrimes[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 }; // primes expanded in the symbolic key (all grids)
	const int kTepNPrimes = 12;

	// W atom names / X atom names share one namespace so that equal products collide
	void tepAddLogX(TepGrid& g, long p) { g.X.push_back("log" + std::to_string(p)); g.XAtom.push_back("loglog" + std::to_string(p)); g.xv.push_back([p]() { return mpfr::log(mpreal(p)); }); }
	void tepAddLogW(TepGrid& g, long p) { g.W.push_back("log" + std::to_string(p)); g.WAtom.push_back("log" + std::to_string(p)); g.wv.push_back([p]() { return mpfr::log(mpreal(p)); }); }
	void tepAddCommonX(TepGrid& g)
	{
		g.X = { "e", "pi", "gamma", "G" }; g.XAtom = { "1", "logpi", "loggamma", "logG" };
		g.xv = { []() { return mpfr::exp(mpreal(1)); }, []() { return mpfr::const_pi(); }, []() { return mpfr::const_euler(); }, []() { return mpfr::const_catalan(); } };
	}
	void tepAddCommonW(TepGrid& g, bool withG)
	{
		(void)withG;
		g.W = { "1", "pi", "e", "gamma", "G" }; g.WAtom = { "1", "pi", "e", "gamma", "G" };
		g.wv = { []() { return mpreal(1); }, []() { return mpfr::const_pi(); }, []() { return mpfr::exp(mpreal(1)); }, []() { return mpfr::const_euler(); }, []() { return mpfr::const_catalan(); } };
	}
	void tepAddTailW(TepGrid& g)
	{
		g.W.push_back("pi^2"); g.WAtom.push_back("pi2"); g.wv.push_back([]() { const mpreal p = mpfr::const_pi(); return p * p; });
		g.W.push_back("pi^3"); g.WAtom.push_back("pi3"); g.wv.push_back([]() { const mpreal p = mpfr::const_pi(); return p * p * p; });
		g.W.push_back("sqrt2*pi"); g.WAtom.push_back("sqrt2pi"); g.wv.push_back([]() { return mpfr::sqrt(mpreal(2)) * mpfr::const_pi(); });
		g.W.push_back("sqrt3*pi"); g.WAtom.push_back("sqrt3pi"); g.wv.push_back([]() { return mpfr::sqrt(mpreal(3)) * mpfr::const_pi(); });
		g.W.push_back("log(pi)"); g.WAtom.push_back("logpi"); g.wv.push_back([]() { return mpfr::log(mpfr::const_pi()); });
	}
	// previous production grid (600 digits, degree 12)
	const TepGrid& tepOldGrid()
	{
		static TepGrid g;
		if (g.A.empty())
		{
			g.A = { TepQ(1), TepQ(2), TepQ(3), TepQ(5), TepQ(1, 2), TepQ(1, 3), TepQ(2, 3), TepQ(3, 2) };
			g.B = { TepQ(1), TepQ(-1), TepQ(2), TepQ(-2), TepQ(3), TepQ(-3), TepQ(1, 2), TepQ(-1, 2), TepQ(1, 3), TepQ(-1, 3),
				TepQ(2, 3), TepQ(-2, 3), TepQ(3, 2), TepQ(-3, 2) };
			tepAddCommonX(g); tepAddLogX(g, 2); tepAddLogX(g, 3);
			tepAddCommonW(g, true); tepAddLogW(g, 2); tepAddLogW(g, 3); tepAddLogW(g, 5);
			// old order: 1 pi e gamma G log2 log3 log5 pi^2 pi^3 sqrt2*pi sqrt3*pi log(pi)
			tepAddTailW(g);
		}
		return g;
	}
	// new grid: primes up to 37
	const TepGrid& tepP37Grid()
	{
		static TepGrid g;
		if (g.A.empty())
		{
			g.A.push_back(TepQ(1));
			for (int i = 0; i < kTepNPrimes; ++i) g.A.push_back(TepQ(kTepPrimes[i]));
			g.B = { TepQ(1), TepQ(-1), TepQ(2), TepQ(-2), TepQ(1, 2), TepQ(-1, 2), TepQ(1, 3), TepQ(-1, 3) };
			tepAddCommonX(g);
			for (int i = 0; i < kTepNPrimes; ++i) tepAddLogX(g, kTepPrimes[i]);
			tepAddCommonW(g, true);
			tepAddTailW(g);
			for (int i = 0; i < kTepNPrimes; ++i) tepAddLogW(g, kTepPrimes[i]);
		}
		return g;
	}

	mpreal tepXVal(const TepSpec& s) { return s.g->xv[s.x](); }
	mpreal tepWVal(const TepSpec& s) { return s.g->wv[s.w](); }

	std::string tepName(const TepSpec& s)
	{
		return std::string("f=") + kTepF[s.f] + " a=" + s.g->A[s.a].str() + " x=" + s.g->X[s.x] + " w=" + s.g->W[s.w] + " b=" + s.g->B[s.b].str();
	}

	// ---- symbolic key of log u - log zeta3 = b w (log a + log x) ----
	typedef std::map<std::pair<std::string, std::string>, TepQ> TepKey;
	TepKey tepKey(const TepSpec& s)
	{
		TepKey k;
		auto add = [&](std::string p, std::string q, const TepQ& c)
		{
			if (p > q) std::swap(p, q);
			auto it = k.find({ p, q });
			if (it == k.end()) k[{p, q}] = c; else it->second = it->second + c;
		};
		const std::string wa = s.g->WAtom[s.w];
		const TepQ& b = s.g->B[s.b];
		for (int pi = 0; pi < kTepNPrimes; ++pi)
		{
			const long p = kTepPrimes[pi];
			long e = 0, nn = s.g->A[s.a].n, dd = s.g->A[s.a].d;
			while (nn % p == 0) { nn /= p; ++e; }
			while (dd % p == 0) { dd /= p; --e; }
			if (e) add(wa, "log" + std::to_string(p), b * TepQ(e));
		}
		add(wa, s.g->XAtom[s.x], b);
		for (auto it = k.begin(); it != k.end();)
			if (it->second.n == 0) it = k.erase(it); else ++it;
		return k;
	}
	bool tepIsLogPrime(const std::string& a)
	{
		for (int i = 0; i < kTepNPrimes; ++i) if (a == "log" + std::to_string(kTepPrimes[i])) return true;
		return false;
	}
	bool tepAlgebraicPair(const std::pair<std::string, std::string>& p)
	{
		return (p.first == "1" && tepIsLogPrime(p.second)) || (p.second == "1" && tepIsLogPrime(p.first));
	}
	std::string tepKeyStr(const TepKey& k)
	{
		std::string s;
		for (const auto& e : k) s += e.first.first + "*" + e.first.second + ":" + e.second.str() + ";";
		return s;
	}

	// zeta(3) cache, accurate to (2*digits + 400) digits (rounded to the working precision on use)
	mpreal& tepZ3(int digits)
	{
		static std::mutex mtx;
		static std::map<int, mpreal> cache;
		std::lock_guard<std::mutex> lk(mtx);
		auto it = cache.find(digits);
		if (it == cache.end())
		{
			const auto saved = mpreal::get_default_prec();
			mpreal::set_default_prec(mpfr::digits2bits(2 * digits + 400));
			mpreal z = mpfr::zeta(mpreal(3));
			mpreal::set_default_prec(saved);
			it = cache.emplace(digits, z).first;
		}
		return it->second;
	}

	mpreal tepRound(const mpreal& y, mp_prec_t bits) { mpreal o; o.set_prec(bits); o = y; return o; }
	enum { TEP_OK = 0, TEP_DOMAIN = 1, TEP_RANGE = 2 };
	// Evaluates y = f(c * (a x)^(b w)) with guard digits. cFn() is called at the working (default) precision.
	// Returns y rounded to `digits` digits (mpreal prec set accordingly). st: TEP_OK / TEP_DOMAIN / TEP_RANGE.
	mpreal tepEval(const TepSpec& s, const std::function<mpreal()>& cFn, int digits, int& st, bool wide = false)
	{
		const auto saved = mpreal::get_default_prec();
		st = TEP_OK;
		auto uAt = [&](int dg)
		{
			mpreal::set_default_prec(mpfr::digits2bits(dg));
			const mpreal ax = s.g->A[s.a].val() * tepXVal(s);
			return cFn() * mpfr::pow(ax, s.g->B[s.b].val() * tepWVal(s));
		};
		const mpreal u0 = uAt(60);
		mpreal::set_default_prec(mpfr::digits2bits(60));
		const double l10 = (double)mpfr::log10(mpfr::abs(u0));
		double lm1 = 0;
		{ const mpreal d = mpfr::abs(u0 - 1); lm1 = d == 0 ? 400 : -(double)mpfr::log10(d); }
		if (!(l10 < 150))
		{
			mpreal::set_default_prec(saved); st = TEP_RANGE; return mpreal(0);
		}
		const double u0d = (double)u0;
		const int f = s.f;
		// cheap pre-checks (domain and overflow) in double precision; margins are generous, final checks are done on y
		bool dom = true, rng = false;
		switch (f)
		{
		case 11: case 12: case 13: dom = u0d >= 1; break;                                   // arccosh, arcsin(1/t), arccos(1/t)
		case 14: dom = u0d > 1; break;                                                      // log(t-1)
		case 15: dom = wide ? u0d > 0 : u0d > 0.36787944117144233; rng = u0d > 40; break;   // t^t (old: u > 1/e; wide: every u > 0, y = u^u needs no inverse)
		case 16: dom = wide ? u0d > 0 : u0d >= 1.4616321449683623; rng = u0d > 40; break;   // Gamma (old: u >= argmin; wide: every u > 0, y = Gamma(u) needs no inverse)
		case 2: case 6: case 7: rng = u0d > 100; break;                                     // exp, sinh, cosh
		case 17: rng = u0d < 1.0 / 100; break;                                              // exp(1/t)
		default: break;
		}
		if (!dom) { mpreal::set_default_prec(saved); st = TEP_DOMAIN; return mpreal(0); }
		if (rng) { mpreal::set_default_prec(saved); st = TEP_RANGE; return mpreal(0); }
		const int guard = 40 + (int)std::max(0.0, l10) + (int)std::min(150.0, std::max(0.0, lm1));
		const int dg = digits + guard;
		const mpreal u = uAt(dg);
		mpreal::set_default_prec(mpfr::digits2bits(dg));
		mpreal y;
		switch (f)
		{
		case 0: y = u; break;
		case 1: y = mpfr::log(u); break;
		case 2: y = mpfr::exp(u); break;
		case 3: y = mpfr::sin(u); break;
		case 4: y = mpfr::cos(u); break;
		case 5: y = mpfr::tan(u); break;
		case 6: y = mpfr::sinh(u); break;
		case 7: y = mpfr::cosh(u); break;
		case 8: y = mpfr::tanh(u); break;
		case 9: y = mpfr::atan(u); break;
		case 10: y = mpfr::asinh(u); break;
		case 11: y = mpfr::acosh(u); break;
		case 12: y = mpfr::asin(1 / u); break;
		case 13: y = mpfr::acos(1 / u); break;
		case 14: y = mpfr::log(u - 1); break;
		case 15: y = mpfr::pow(u, u); break;
		case 16: y = mpfr::gamma(u); break;
		default: y = mpfr::exp(1 / u); break;
		}
		if (!mpfr::isfinite(y)) { mpreal::set_default_prec(saved); st = TEP_DOMAIN; return mpreal(0); }
		const mpreal ay = mpfr::abs(y);
		if (ay > mpreal("1e30") || ay < mpreal("1e-30")) st = TEP_RANGE;
		mpreal out = tepRound(y, mpfr::digits2bits(digits));
		mpreal::set_default_prec(saved);
		return out;
	}

	// distance from y to the nearest integer (log10); y finite and |y| <= 1e30
	double tepLogDistInt(const mpreal& y)
	{
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(y.get_prec());
		const mpreal d = mpfr::abs(y - mpfr::round(y));
		double r = d == 0 ? -1e9 : (double)mpfr::log10(d);
		mpreal::set_default_prec(saved);
		return r;
	}

	mpreal tepPolyRoot(const std::vector<long>& c, mpreal x) // Newton; c[k] = coefficient of t^k
	{
		for (int it = 0; it < 500; ++it)
		{
			mpreal p = 0, dp = 0;
			for (size_t i = c.size(); i-- > 0;) { dp = dp * x + p; p = p * x + c[i]; }
			const mpreal dx = p / dp;
			x -= dx;
			if (dx == 0 || mpfr::abs(dx) < mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() + 10)) break;
		}
		return x;
	}

	template <class Fn> void tepParallelFor(size_t n, unsigned nThreads, int digits, Fn fn)
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					mpreal::set_default_prec(mpfr::digits2bits(digits));
					for (size_t i; (i = next++) < n;) fn(i);
				});
		for (auto& t : th) t.join();
	}

	struct TepTarget { TepSpec s; std::string name; mpreal y; };
	struct TepJobRes { PslqResult r; double secs = 0; bool verified = false; int trueDeg = 0; std::string poly; std::string resid; };

	// Runs PSLQ on target y and verifies at 2x precision (y2 = recomputed y at 2*digits).
	TepJobRes tepRunJob(const mpreal& y, const std::function<mpreal(int)>& yAt, int digits, int degree)
	{
		TepJobRes jr;
		const auto t0 = std::chrono::steady_clock::now();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		jr.r = findIntegerPolynomial(y, degree);
		jr.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		if (jr.r.status == PslqResult::Status::Found)
		{
			const mpreal y2 = yAt(2 * digits);
			mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
			mpreal v = 0;
			for (size_t i = jr.r.relation.size(); i-- > 0;) v = v * y2 + jr.r.relation[i];
			jr.verified = mpfr::abs(v) < mpfr::pow(mpreal(10), -1.5 * digits);
			jr.resid = mpfr::abs(v).toString("%.3Re");
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			for (size_t i = 0; i < jr.r.relation.size(); ++i)
				if (jr.r.relation[i] != 0) jr.trueDeg = (int)i;
			std::string out;
			for (size_t k = jr.r.relation.size(); k-- > 0;)
				if (jr.r.relation[k] != 0) out += (out.empty() ? "" : " ") + jr.r.relation[k].toString("%.0Rf") + "*t^" + std::to_string(k);
			jr.poly = out;
		}
		return jr;
	}
}


namespace
{
	// extra grid for the widened p37 run: union of the old and p37 grids (b: full 14 values)
	const TepGrid& tepWideGrid()
	{
		static TepGrid g;
		if (g.A.empty())
		{
			g.A.push_back(TepQ(1));
			for (int i = 0; i < kTepNPrimes; ++i) g.A.push_back(TepQ(kTepPrimes[i]));
			g.A.push_back(TepQ(1, 2)); g.A.push_back(TepQ(1, 3)); g.A.push_back(TepQ(2, 3)); g.A.push_back(TepQ(3, 2));
			g.B = { TepQ(1), TepQ(-1), TepQ(2), TepQ(-2), TepQ(3), TepQ(-3), TepQ(1, 2), TepQ(-1, 2), TepQ(1, 3), TepQ(-1, 3),
				TepQ(2, 3), TepQ(-2, 3), TepQ(3, 2), TepQ(-3, 2) };
			tepAddCommonX(g);
			for (int i = 0; i < kTepNPrimes; ++i) tepAddLogX(g, kTepPrimes[i]);
			tepAddCommonW(g, true);
			tepAddTailW(g);
			for (int i = 0; i < kTepNPrimes; ++i) tepAddLogW(g, kTepPrimes[i]);
		}
		return g;
	}

	// C3 grid: a = 1, b in {1,-1,1/2,-1/2}, x over {e,pi,gamma,G,log p (25 primes <100),Gamma(1/N) N=3..99}, w over {1} + same set
	const TepGrid& tepC3Grid()
	{
		static TepGrid g;
		if (g.A.empty())
		{
			g.A.push_back(TepQ(1));
			g.B = { TepQ(1), TepQ(-1), TepQ(1, 2), TepQ(-1, 2) };
			tepAddCommonX(g);
			tepAddCommonW(g, true);
			for (long p : { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 }) { tepAddLogX(g, p); tepAddLogW(g, p); }
			for (int N = 3; N <= 99; ++N)
			{
				const std::string nm = "Gam(1/" + std::to_string(N) + ")";
				g.X.push_back(nm); g.XAtom.push_back("log" + nm); g.xv.push_back([N]() { return mpfr::gamma(mpreal(1) / N); });
				g.W.push_back(nm); g.WAtom.push_back(nm); g.wv.push_back([N]() { return mpfr::gamma(mpreal(1) / N); });
			}
		}
		return g;
	}

	struct TepEnum
	{
		std::vector<TepSpec> cand;
		std::vector<std::string> keys; // symbolic key string of every candidate
		std::vector<long> cTotal, cRule4, cSym, dSymTriv, dSymDup, dSymPi, dOld;
	};
	// all specs of the grid, after rule 4 and symbolic dedup; skipKeys (optional): (f,key) pairs removed (already tested)
	TepEnum tepEnumerate(const TepGrid& G, const std::set<std::pair<int, std::string>>* skipKeys)
	{
		TepEnum E;
		for (auto* v : { &E.cTotal, &E.cRule4, &E.cSym, &E.dSymTriv, &E.dSymDup, &E.dSymPi, &E.dOld }) v->assign(kTepNF, 0);
		const int NA = (int)G.A.size(), NX = (int)G.X.size(), NW = (int)G.W.size(), NB = (int)G.B.size();
		for (int f = 0; f < kTepNF; ++f)
		{
			std::set<std::string> seen;
			for (int a = 0; a < NA; ++a)
				for (int x = 0; x < NX; ++x)
					for (int w = 0; w < NW; ++w)
						for (int b = 0; b < NB; ++b)
						{
							++E.cTotal[f];
							const TepSpec s{ f, a, x, w, b, &G };
							const bool isInt = G.B[b].d == 1 && std::labs(G.B[b].n) <= 3;
							if (w == 0 && x == 1 && a == 0 && isInt) continue; // rule 4: f(zeta3 pi^k), k integer |k|<=3, already tested
							++E.cRule4[f];
							TepKey key = tepKey(s);
							if (f == 0) // identity: algebraic factors do not matter
								for (auto it = key.begin(); it != key.end();)
									if (tepAlgebraicPair(it->first)) it = key.erase(it); else ++it;
							if (f == 0)
							{
								if (key.empty()) { ++E.dSymTriv[f]; continue; } // zeta3 * algebraic
								if (key.size() == 1 && key.begin()->second.d == 1 && std::labs(key.begin()->second.n) <= 3 &&
									((key.begin()->first.first == "1" && key.begin()->first.second == "logpi") ||
										(key.begin()->first.second == "1" && key.begin()->first.first == "logpi")))
								{ ++E.dSymPi[f]; continue; } // zeta3 * pi^k * algebraic
							}
							const std::string ks = tepKeyStr(key);
							if (!seen.insert(ks).second) { ++E.dSymDup[f]; continue; }
							if (skipKeys && skipKeys->count({ f, ks })) { ++E.dOld[f]; continue; }
							++E.cSym[f];
							E.cand.push_back(s);
							E.keys.push_back(ks);
						}
		}
		return E;
	}

	enum { TR_ALIVE = 0, TR_DOM = 1, TR_RNG = 2, TR_NEAR = 3, TR_ILL = 4, TR_NUMDUP = 5 };
	// y = f(zeta3 (a x)^(b w)) for all candidates (parallel), then domain/range/near-integer/ill-conditioned filters and the global numeric dedup (+-y, 1/y).
	// reason[i] = TR_*; ys[i] of dead candidates is released.
	void tepEvaluateFilter(const std::vector<TepSpec>& cand, int digits, int degree, unsigned nThreads, bool wide, std::vector<mpreal>& ys, std::vector<char>& reason)
	{
		auto z3 = [digits]() { return tepRound(tepZ3(digits), mpreal::get_default_prec()); };
		const size_t n = cand.size();
		ys.assign(n, mpreal());
		reason.assign(n, TR_ALIVE);
		tepParallelFor(n, nThreads, digits, [&](size_t i)
			{
				int s;
				ys[i] = tepEval(cand[i], z3, digits, s, wide);
				if (s == TEP_DOMAIN) reason[i] = TR_DOM;
				else if (s == TEP_RANGE) reason[i] = TR_RNG;
				else
				{
					const double ld = tepLogDistInt(ys[i]);
					if (ld < -0.5 * digits) reason[i] = TR_NEAR;
					else if (ld < -0.4 * digits / degree) reason[i] = TR_ILL;
				}
				if (reason[i] != TR_ALIVE) ys[i] = mpreal(0.0, (mp_prec_t)8);
			});
		std::vector<size_t> idx;
		for (size_t i = 0; i < n; ++i) if (reason[i] == TR_ALIVE) idx.push_back(i);
		std::vector<mpreal> fold(idx.size());
		for (size_t k = 0; k < idx.size(); ++k)
		{
			mpreal c = mpfr::abs(ys[idx[k]]);
			if (c > 1) c = 1 / c;
			fold[k] = c;
		}
		std::vector<size_t> ord(idx.size());
		for (size_t k = 0; k < ord.size(); ++k) ord[k] = k;
		std::sort(ord.begin(), ord.end(), [&](size_t p, size_t q) { return fold[p] < fold[q] || (fold[p] == fold[q] && p < q); });
		const mpreal tol = mpfr::pow(mpreal(10), -0.5 * digits);
		size_t g = 0;
		while (g < ord.size())
		{
			size_t e = g + 1;
			while (e < ord.size() && mpfr::abs(fold[ord[e]] - fold[ord[e - 1]]) < tol * std::max(mpreal(1e-30), fold[ord[e]])) ++e;
			if (e - g > 1)
			{
				size_t keep = ord[g];
				for (size_t k = g; k < e; ++k) keep = std::min(keep, ord[k]);
				for (size_t k = g; k < e; ++k) if (ord[k] != keep) { reason[idx[ord[k]]] = TR_NUMDUP; ys[idx[ord[k]]] = mpreal(0.0, (mp_prec_t)8); }
			}
			g = e;
		}
	}
}

// mode 0: old grid; 1: p37 grid (skips every old-grid key); 2: wide grid (union of old and p37, full b set, Gamma/t^t on all u > 0,
// skips only the (f,key) pairs that are in the final job list of the old 600-digit run, rebuilt with the old filters and domains)
static void tepImpl(int digits, int degree, int mode)
{
	const bool p37 = mode == 1 || mode == 2, wide = mode >= 2, c3 = mode == 3;
	const std::string PF = c3 ? "ZETA3_TEPC3_" : wide ? "ZETA3_TEP37W_" : p37 ? "ZETA3_TEP37_" : "ZETA3_TEP_";
	const TepGrid& G = c3 ? tepC3Grid() : wide ? tepWideGrid() : p37 ? tepP37Grid() : tepOldGrid();
	const TepGrid& OG = tepOldGrid();
		std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto envInt = [](const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1, envInt((PF + "THREADS").c_str(), 10));
	const int countOnly = envInt((PF + "COUNT_ONLY").c_str(), 0), sampleJobs = envInt((PF + "JOBS").c_str(), 0);
	const int checkOnly = envInt((PF + "CHECK_ONLY").c_str(), 0), noCheck = envInt((PF + "NOCHECK").c_str(), 0);
	const auto savedPrec = mpreal::get_default_prec();
	mpreal::set_default_prec(mpfr::digits2bits(digits));
	if (c3) std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_transc_exponent_wide_C3_" << digits << "digits_deg" << degree << ".txt" << std::endl;
	else std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_transcendental_exponent_polynomial_" << (wide ? "p37w_" : p37 ? "p37_" : "") << digits << "digits_deg" << degree << ".txt" << std::endl;
	std::cout << "digits " << digits << ", degree " << degree << " (only max degree, covers all lower), threads " << nThreads << std::endl;
	if (wide) setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
	tepZ3(digits); // warm the cache
	auto z3 = [digits]() { return tepRound(tepZ3(digits), mpreal::get_default_prec()); };

	// ---------------- validation ----------------
	struct Check { std::string name; TepSpec s; std::function<mpreal()> uTarget; std::vector<long> poly; bool pass = false; std::string msg; };
	auto findFn = [](const char* n) { for (int i = 0; i < kTepNF; ++i) if (std::string(n) == kTepF[i]) return i; return -1; };
	auto idxA = [](const TepGrid& g, TepQ q) { for (int i = 0; i < (int)g.A.size(); ++i) if (g.A[i].n == q.n && g.A[i].d == q.d) return i; return -1; };
	auto idxB = [](const TepGrid& g, TepQ q) { for (int i = 0; i < (int)g.B.size(); ++i) if (g.B[i].n == q.n && g.B[i].d == q.d) return i; return -1; };
	auto idxS = [](const std::vector<std::string>& L, const char* nm) { for (int i = 0; i < (int)L.size(); ++i) if (std::string(nm) == L[i]) return i; return -1; };
	std::vector<Check> checks;
	{
		// alpha = root of poly near x0;  u = g(alpha);  c = u / (a x)^(b w);  the spec's (a,x,w,b) is used in the generic pipeline.
		const TepGrid* curG = &OG;
		auto add = [&](const char* nm, const char* f, TepQ a, const char* x, const char* w, TepQ b, std::vector<long> poly, double x0,
			std::function<mpreal(const mpreal&)> g)
		{
			Check c;
			c.name = nm;
			c.s = { findFn(f), idxA(*curG, a), idxS(curG->X, x), idxS(curG->W, w), idxB(*curG, b), curG };
			if (c.s.f < 0 || c.s.a < 0 || c.s.x < 0 || c.s.w < 0 || c.s.b < 0) { std::cout << "BAD CHECK SPEC " << nm << std::endl; std::exit(1); }
			c.poly = poly;
			c.uTarget = [poly, x0, g]() { return g(tepPolyRoot(poly, mpreal(x0))); };
			checks.push_back(c);
		};
		auto newtonU = [](const std::function<mpreal(const mpreal&)>& h, const std::function<mpreal(const mpreal&)>& dh, mpreal x)
		{
			for (int i = 0; i < 500; ++i)
			{
				const mpreal dx = h(x) / dh(x);
				x -= dx;
				if (dx == 0 || mpfr::abs(dx) < mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() + 10)) break;
			}
			return x;
		};
		if (!c3) {
		add("identity: y = root of t^7-t-1, c = alpha (2e)^(-pi/3)", "identity", TepQ(2), "e", "pi", TepQ(1, 3), { -1, -1, 0, 0, 0, 0, 0, 1 }, 1.1,
			[](const mpreal& a) { return a; });
		add("sin: y = root of t^5-3t+1 in (0,1), sin(c pi^(gamma/2))", "sin", TepQ(1), "pi", "gamma", TepQ(1, 2), { 1, -3, 0, 0, 0, 1 }, 0.33,
			[](const mpreal& a) { return mpfr::asin(a); });
		add("Gamma: y = root of t^7-t-3, Gamma(u) = y", "Gamma", TepQ(3, 2), "G", "e", TepQ(-2, 3), { -3, -1, 0, 0, 0, 0, 0, 1 }, 1.3,
			[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
				return newtonU([&](const mpreal& c) { return mpfr::lngamma(c) - la; }, [](const mpreal& c) { return mpfr::digamma(c); }, mpreal(2.5)); });
		add("t^t: y = root of t^8-2t-2, u^u = y", "t^t", TepQ(1, 3), "log3", "pi^2", TepQ(1, 2), { -2, -2, 0, 0, 0, 0, 0, 0, 1 }, 1.3,
			[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
				return newtonU([&](const mpreal& c) { return c * mpfr::log(c) - la; }, [](const mpreal& c) { return mpfr::log(c) + 1; }, mpreal(1.2)); });
		add("degree 12: y = root of t^12-2t-2 (Eisenstein), identity", "identity", TepQ(2, 3), "gamma", "log(pi)", TepQ(-3, 2),
			{ -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1 }, 1.3, [](const mpreal& a) { return a; });
		add("log: y = root of t^7-t-1, u = exp(y)", "log", TepQ(5), "log2", "sqrt2*pi", TepQ(2, 3), { -1, -1, 0, 0, 0, 0, 0, 1 }, 1.1,
			[](const mpreal& a) { return mpfr::exp(a); });
		add("exp: y = root of t^7-t-1, u = log(y)", "exp", TepQ(1, 2), "G", "pi^3", TepQ(-1, 3), { -1, -1, 0, 0, 0, 0, 0, 1 }, 1.1,
			[](const mpreal& a) { return mpfr::log(a); });
		}
		if (c3)
		{
			curG = &G;
			add("C3 identity: y = root of t^7-t-1, x=Gam(1/17) w=log89 b=-1/2", "identity", TepQ(1), "Gam(1/17)", "log89", TepQ(-1, 2), { -1, -1, 0, 0, 0, 0, 0, 1 }, 1.1,
				[](const mpreal& a) { return a; });
			add("C3 sin: y = root of t^5-3t+1 in (0,1), x=log71 w=Gam(1/23) b=1/2", "sin", TepQ(1), "log71", "Gam(1/23)", TepQ(1, 2), { 1, -3, 0, 0, 0, 1 }, 0.33,
				[](const mpreal& a) { return mpfr::asin(a); });
			add("C3 exp: y = root of t^7-t-1, u = log(y), x=Gam(1/3) w=G b=-1", "exp", TepQ(1), "Gam(1/3)", "G", TepQ(-1), { -1, -1, 0, 0, 0, 0, 0, 1 }, 1.1,
				[](const mpreal& a) { return mpfr::log(a); });
			add("C3 log: y = root of t^12-2t-2, u = exp(y), x=gamma w=Gam(1/97) b=1", "log", TepQ(1), "gamma", "Gam(1/97)", TepQ(1), { -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1 }, 1.1,
				[](const mpreal& a) { return mpfr::exp(a); });
			add("C3 Gamma u<1: y = root of t^4-82, Gamma(u) = y, u~0.29, x=pi w=log89 b=-1/2", "Gamma", TepQ(1), "pi", "log89", TepQ(-1, 2), { -82, 0, 0, 0, 1 }, 3.0,
				[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
					return newtonU([&](const mpreal& c) { return mpfr::lngamma(c) - la; }, [](const mpreal& c) { return mpfr::digamma(c); }, mpreal(0.3)); });
			add("C3 t^t u<1/e: y = root of t^5+2t-2, u^u = y, u~0.085, x=Gam(1/50) w=e b=1/2", "t^t", TepQ(1), "Gam(1/50)", "e", TepQ(1, 2), { -2, 2, 0, 0, 0, 1 }, 0.8,
				[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
					return newtonU([&](const mpreal& c) { return c * mpfr::log(c) - la; }, [](const mpreal& c) { return mpfr::log(c) + 1; }, mpreal(0.08)); });
		}
		if (p37)
		{
			curG = &G;
			add("p37 identity: y = root of t^9-2t-2, a=37 x=log29 w=log31", "identity", TepQ(37), "log29", "log31", TepQ(1, 2),
				{ -2, -2, 0, 0, 0, 0, 0, 0, 0, 1 }, 1.3, [](const mpreal& a) { return a; });
			add("p37 sin: y = root of t^9-3t+1 in (0,1), sin(u)", "sin", TepQ(1), "log17", "G", TepQ(-1, 2), { 1, -3, 0, 0, 0, 0, 0, 0, 0, 1 }, 0.33,
				[](const mpreal& a) { return mpfr::asin(a); });
			add("p37 Gamma: y = root of t^10-t-3, Gamma(u) = y, a=11 x=e w=log23", "Gamma", TepQ(11), "e", "log23", TepQ(-1, 3), { -3, -1, 0, 0, 0, 0, 0, 0, 0, 0, 1 }, 1.3,
				[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
					return newtonU([&](const mpreal& c) { return mpfr::lngamma(c) - la; }, [](const mpreal& c) { return mpfr::digamma(c); }, mpreal(2.5)); });
			add("p37 t^t: y = root of t^8-2t-2, u^u = y, a=19 x=pi w=log37", "t^t", TepQ(19), "pi", "log37", TepQ(-1, 2), { -2, -2, 0, 0, 0, 0, 0, 0, 1 }, 1.3,
				[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
					return newtonU([&](const mpreal& c) { return c * mpfr::log(c) - la; }, [](const mpreal& c) { return mpfr::log(c) + 1; }, mpreal(1.2)); });
			add("p37 log: y = root of t^12-2t-2, u = exp(y), a=7 x=log37 w=log13", "log", TepQ(7), "log37", "log13", TepQ(2), { -2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1 }, 1.1,
				[](const mpreal& a) { return mpfr::exp(a); });
			if (wide)
			{
				add("wide Gamma u<1: y = root of t^4-82 (Eisenstein), Gamma(u) = y with u ~ 0.29, a=5 x=gamma w=log29", "Gamma", TepQ(5), "gamma", "log29", TepQ(-2, 3), { -82, 0, 0, 0, 1 }, 3.0,
					[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
						return newtonU([&](const mpreal& c) { return mpfr::lngamma(c) - la; }, [](const mpreal& c) { return mpfr::digamma(c); }, mpreal(0.3)); });
				add("wide t^t u<1/e: y = root of t^5+2t-2 (Eisenstein), u^u = y with u ~ 0.085, a=3/2 x=G w=log19", "t^t", TepQ(3, 2), "G", "log19", TepQ(1, 3), { -2, 2, 0, 0, 0, 1 }, 0.8,
					[newtonU](const mpreal& a) { const mpreal la = mpfr::log(a);
						return newtonU([&](const mpreal& c) { return c * mpfr::log(c) - la; }, [](const mpreal& c) { return mpfr::log(c) + 1; }, mpreal(0.08)); });
			}
		}
	}
	// c(prec) = u / (a x)^(b w) is computed per call at the working precision
	auto checkC = [](const Check& ch) -> std::function<mpreal()>
	{
		const TepSpec s = ch.s;
		auto uT = ch.uTarget;
		return [s, uT]() { return uT() / mpfr::pow(s.g->A[s.a].val() * tepXVal(s), s.g->B[s.b].val() * tepWVal(s)); };
	};
	if (!countOnly && !noCheck && !std::getenv((PF + "ONLY").c_str()))
	{
		std::cout << "--- validation (synthetic c replaces zeta(3); y is a known algebraic number) ---" << std::endl;
		tepParallelFor(checks.size(), nThreads, digits, [&](size_t i)
			{
				Check& ch = checks[i];
				const auto cf = checkC(ch);
				int st;
				const mpreal y = tepEval(ch.s, cf, digits, st, wide);
				auto yAt = [&](int dg) { int s2; const auto sv = mpreal::get_default_prec(); mpreal r = tepEval(ch.s, cf, dg, s2, wide); mpreal::set_default_prec(sv); return r; };
				const TepJobRes jr = tepRunJob(y, yAt, digits, degree);
				bool ok = jr.r.status == PslqResult::Status::Found && jr.verified;
				std::string why = ok ? "" : "not found or not verified";
				if (ok)
				{
					// monic expected polynomial p must divide the found relation r exactly (integer long division)
					std::vector<long long> r;
					for (const auto& v : jr.r.relation) r.push_back(v.toLong());
					const std::vector<long>& p = ch.poly;
					const int dp = (int)p.size() - 1;
					for (int k = (int)r.size() - 1; k >= dp; --k)
					{
						const long long q = r[k];
						for (int j = 0; j <= dp; ++j) r[k - dp + j] -= q * p[j];
					}
					bool zero = true;
					for (int k = 0; k < dp; ++k) if (r[k] != 0) zero = false;
					ok = zero;
					if (!zero) why = "relation is not a multiple of the expected polynomial";
				}
				ch.pass = ok;
				std::ostringstream os;
				os << (ok ? "PASS " : "FAIL ") << ch.name << " [" << tepName(ch.s) << "] : " << toString(jr.r.status) << ", verified " << jr.verified
					<< ", true degree " << jr.trueDeg << ", " << jr.secs << " s; relation: " << jr.poly << " (residual@" << 2 * digits << ": " << jr.resid << ")" << (why.empty() ? "" : " -- " + why);
				ch.msg = os.str();
			});
		int nfail = 0;
		for (const auto& c : checks) { std::cout << c.msg << std::endl; nfail += !c.pass; }
		std::cout << "validation: " << (nfail == 0 ? "all PASS" : "SOME FAIL") << std::endl;
		if (checkOnly) { mpreal::set_default_prec(savedPrec); return; }
	}
	if (checkOnly) { mpreal::set_default_prec(savedPrec); return; }

	// ---------------- enumeration and dedup ----------------
	const int NF = kTepNF;
	std::set<std::pair<int, std::string>> skipKeys; // (f, key) pairs that are not enumerated again
	std::map<std::pair<int, std::string>, int> oldDropped; // mode 2: old-grid keys NOT in the old final list, with the reason (TR_*)
	std::vector<mpreal> oldFolds; // mode 2: sorted fold values (|y| or 1/|y|) of the old final list
	int oldDigits = digits;
	long oldFinalCount = 0;
	if (mode == 1)
	{
		// keys of every target of the previous grid (same canonical form, identity-only erasure of algebraic pairs)
		for (int f = 0; f < NF; ++f)
			for (int a = 0; a < (int)OG.A.size(); ++a)
				for (int x = 0; x < (int)OG.X.size(); ++x)
					for (int w = 0; w < (int)OG.W.size(); ++w)
						for (int b = 0; b < (int)OG.B.size(); ++b)
						{
							TepKey key = tepKey(TepSpec{ f, a, x, w, b, &OG });
							if (f == 0)
								for (auto it = key.begin(); it != key.end();)
									if (tepAlgebraicPair(it->first)) it = key.erase(it); else ++it;
							skipKeys.insert({ f, tepKeyStr(key) });
						}
		std::cout << "old-grid distinct (f,key) pairs: " << skipKeys.size() << std::endl;
	}
	if (mode == 2)
	{
		// rebuild the final job list of the old 600-digit / degree-12 run with the old grid, old filters and old (narrow) Gamma / t^t domains
		oldDigits = envInt((PF + "OLD_DIGITS").c_str(), 600);
		const int oldDegree = 12;
		const auto tOld = std::chrono::steady_clock::now();
		mpreal::set_default_prec(mpfr::digits2bits(oldDigits));
		tepZ3(oldDigits);
		TepEnum OE = tepEnumerate(OG, nullptr);
		std::vector<mpreal> oys; std::vector<char> orsn;
		tepEvaluateFilter(OE.cand, oldDigits, oldDegree, nThreads, false, oys, orsn);
		std::vector<long> oFinal(NF, 0), oDom(NF, 0);
		for (size_t i = 0; i < OE.cand.size(); ++i)
		{
			const int f = OE.cand[i].f;
			if (orsn[i] == TR_ALIVE)
			{
				skipKeys.insert({ f, OE.keys[i] }); ++oFinal[f]; ++oldFinalCount;
				mpreal c = mpfr::abs(oys[i]); if (c > 1) c = 1 / c;
				oldFolds.push_back(c);
			}
			else { oldDropped[{ f, OE.keys[i] }] = orsn[i]; if (orsn[i] == TR_DOM) ++oDom[f]; }
		}
		std::sort(oldFolds.begin(), oldFolds.end());
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		tepZ3(digits);
		std::cout << "old run rebuilt (" << oldDigits << " digits, degree " << oldDegree << "): raw " << OE.cTotal[0] * 0 + [&] { long t = 0; for (long v : OE.cTotal) t += v; return t; }()
			<< ", candidates " << OE.cand.size() << ", FINAL old job list " << oldFinalCount << " (expected 122889 for 600 digits); " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tOld).count() << " s" << std::endl;
		std::cout << "  old final per f:"; for (int f = 0; f < NF; ++f) std::cout << " " << kTepF[f] << "=" << oFinal[f];
		std::cout << "\n  old domain drops per f:"; for (int f = 0; f < NF; ++f) std::cout << " " << kTepF[f] << "=" << oDom[f];
		std::cout << std::endl;
	}
	TepEnum E = tepEnumerate(G, p37 ? &skipKeys : nullptr);
	std::vector<TepSpec>& cand = E.cand;
	std::vector<long> cTotal = E.cTotal, cRule4 = E.cRule4, cSym = E.cSym, dSymTriv = E.dSymTriv, dSymDup = E.dSymDup, dSymPi = E.dSymPi, dOld = E.dOld;
	std::vector<long> cDom(NF), cRng(NF), cNear(NF), cIll(NF), cNum(NF), cOldNum(NF), cFinal(NF);

	// y values (parallel), filters, numeric dedup
	std::vector<mpreal> ys;
	std::vector<char> reason;
	tepEvaluateFilter(cand, digits, degree, nThreads, wide, ys, reason);
	// mode 2: drop targets numerically equal to a target of the old final list (same test, different symbolic key)
	if (wide && !oldFolds.empty())
	{
		const mpreal tol = mpfr::pow(mpreal(10), -0.5 * std::min(digits, oldDigits));
		for (size_t i = 0; i < cand.size(); ++i)
			if (reason[i] == TR_ALIVE)
			{
				mpreal c = mpfr::abs(ys[i]); if (c > 1) c = 1 / c;
				auto it = std::lower_bound(oldFolds.begin(), oldFolds.end(), c);
				bool hit = false;
				if (it != oldFolds.end() && mpfr::abs(*it - c) < tol * std::max(mpreal(1e-30), c)) hit = true;
				if (!hit && it != oldFolds.begin() && mpfr::abs(*(it - 1) - c) < tol * std::max(mpreal(1e-30), c)) hit = true;
				if (hit) { reason[i] = 6; ++cOldNum[cand[i].f]; ys[i] = mpreal(0.0, (mp_prec_t)8); }
			}
	}
	std::vector<TepTarget> targets;
	std::map<int, long> reinc; // mode 2: final targets whose (f,key) was dropped by the old run, by old reason
	std::vector<long> reincF(NF, 0);
	for (size_t i = 0; i < cand.size(); ++i)
	{
		const int f = cand[i].f;
		switch (reason[i])
		{
		case TR_DOM: ++cDom[f]; break;
		case TR_RNG: ++cRng[f]; break;
		case TR_NEAR: ++cNear[f]; break;
		case TR_ILL: ++cIll[f]; break;
		case TR_NUMDUP: ++cNum[f]; break;
		case 6: break;
		default:
			targets.push_back({ cand[i], std::string(), std::move(ys[i]) }); ++cFinal[f];
			if (wide)
			{
				auto it = oldDropped.find({ f, E.keys[i] });
				if (it != oldDropped.end()) { ++reinc[it->second]; ++reincF[f]; }
			}
		}
	}
	{ std::vector<mpreal>().swap(ys); }

	std::cout << "--- job counts per f ---" << std::endl;
	std::cout << "f | all | after rule4 | symbolic: trivial(identity), zeta3*pi^k(identity), duplicate | after symbolic | domain | range | near-integer(D/2) | ill-conditioned | numeric dup | FINAL" << std::endl;
	long tot[11] = {};
	for (int f = 0; f < kTepNF; ++f)
	{
		const long v[11] = { cTotal[f], cRule4[f], dSymTriv[f], dSymPi[f], dSymDup[f], cSym[f], cDom[f], cRng[f], cNear[f], cIll[f], cNum[f] };
		std::cout << kTepF[f] << " | " << v[0] << " | " << v[1] << " | " << v[2] << ", " << v[3] << ", " << v[4] << " | " << v[5] << " | " << v[6] << " | " << v[7]
			<< " | " << v[8] << " | " << v[9] << " | " << v[10] << " | " << cFinal[f] << std::endl;
		for (int k = 0; k < 11; ++k) tot[k] += v[k];
	}
	if (p37)
	{
		long to = 0; for (int f = 0; f < kTepNF; ++f) to += dOld[f];
		std::cout << "already tested in previous run (removed after symbolic dedup), per f:";
		for (int f = 0; f < kTepNF; ++f) std::cout << " " << kTepF[f] << "=" << dOld[f];
		std::cout << "\nTOTAL already tested (removed): " << to << std::endl;
	}
	if (wide)
	{
		long to = 0; for (int f = 0; f < kTepNF; ++f) to += cOldNum[f];
		std::cout << "numerically equal to an old final target (removed), per f:";
		for (int f = 0; f < kTepNF; ++f) std::cout << " " << kTepF[f] << "=" << cOldNum[f];
		std::cout << "\nTOTAL numerically equal to an old final target (removed): " << to << std::endl;
		long rt = 0; for (auto& kv : reinc) rt += kv.second;
		std::cout << "RE-INCLUDED targets (final now, but (f,key) was dropped by the old run): " << rt
			<< "  [old reason: domain " << reinc[TR_DOM] << ", range " << reinc[TR_RNG] << ", near-integer " << reinc[TR_NEAR] << ", ill-cond " << reinc[TR_ILL] << ", numeric dup " << reinc[TR_NUMDUP] << "]" << std::endl;
		std::cout << "  re-included per f:"; for (int f = 0; f < kTepNF; ++f) if (reincF[f]) std::cout << " " << kTepF[f] << "=" << reincF[f];
		std::cout << "\n  Gamma / t^t final now: " << cFinal[16] << " / " << cFinal[15] << std::endl;
	}
	std::cout << "TOTAL | " << tot[0] << " | " << tot[1] << " | " << tot[2] << ", " << tot[3] << ", " << tot[4] << " | " << tot[5] << " | " << tot[6] << " | " << tot[7]
		<< " | " << tot[8] << " | " << tot[9] << " | " << tot[10] << " | " << targets.size() << std::endl;
	std::cout << "JOB COUNT after dedup: " << targets.size() << std::endl;
	if (countOnly) { std::cout << "total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s" << std::endl; mpreal::set_default_prec(savedPrec); return; }

	// ---------------- selection, resume ----------------
	if (const char* only = std::getenv((PF + "ONLY").c_str()))
	{
		const size_t k = std::min((size_t)std::atol(only), targets.size() - 1);
		const TepTarget t = targets[k];
		targets.assign(1, t);
	}
	else if (sampleJobs > 0 && (size_t)sampleJobs < targets.size())
	{
		std::vector<TepTarget> sel;
		for (int i = 0; i < sampleJobs; ++i) sel.push_back(targets[(size_t)((double)i * targets.size() / sampleJobs)]);
		targets = sel;
	}
	{
		const long fr = envInt((PF + "FROM").c_str(), 0), to2 = envInt((PF + "TO").c_str(), -1);
		if (fr > 0 || to2 >= 0)
		{
			std::vector<TepTarget> sel;
			for (size_t i = 0; i < targets.size(); ++i) if ((long)i >= fr && (to2 < 0 || (long)i < to2)) sel.push_back(std::move(targets[i]));
			std::cout << "RANGE FROM=" << fr << " TO=" << to2 << ": " << sel.size() << " jobs" << std::endl;
			targets = sel;
		}
	}
	if (const char* sk = std::getenv((PF + "SKIP_DONE").c_str()))
	{
		std::ifstream in(sk);
		std::set<std::string> done;
		std::string line;
		while (std::getline(in, line))
		{
			if (line.compare(0, 4, "JOB ") != 0) continue;
			const size_t sp = line.find(' ', 4), bar = line.find(" | ");
			if (sp == std::string::npos || bar == std::string::npos) continue;
			const size_t bar2 = line.find(" | ", bar + 3);
			if (line.substr(bar + 3, bar2 - bar - 3) == "none") done.insert(line.substr(sp + 1, bar - sp - 1));
		}
		std::vector<TepTarget> rest;
		for (auto& t : targets) if (!done.count(tepName(t.s))) rest.push_back(std::move(t));
		std::cout << "RESUME: " << PF << "SKIP_DONE=" << sk << ": skipped " << targets.size() - rest.size() << " done jobs, " << rest.size() << " remain" << std::endl;
		targets = rest;
	}

	// ---------------- PSLQ jobs ----------------
	std::cout << "--- production: " << targets.size() << " jobs ---" << std::endl;
	std::mutex outMtx;
	std::vector<TepJobRes> res(targets.size());
	std::atomic<size_t> done{ 0 };
	tepParallelFor(targets.size(), nThreads, digits, [&](size_t i)
		{
			const TepSpec s = targets[i].s;
			auto yAt = [&](int dg) { int s2; const auto sv = mpreal::get_default_prec(); mpreal r = tepEval(s, z3, dg, s2, wide); mpreal::set_default_prec(sv); return r; };
			TepJobRes jr = tepRunJob(targets[i].y, yAt, digits, degree);
			res[i] = jr;
			const bool found = jr.r.status == PslqResult::Status::Found;
			std::lock_guard<std::mutex> lk(outMtx);
			const size_t c = ++done;
			if (found)
				std::cout << "RELATION " << tepName(targets[i].s) << ": " << (jr.verified ? "VERIFIED" : "SPURIOUS") << ", true degree " << jr.trueDeg << ", " << jr.poly
					<< " (residual@" << 2 * digits << ": " << jr.resid << ")" << std::endl;
			std::cout << "JOB " << c << "/" << targets.size() << " " << tepName(targets[i].s) << " | " << (!found ? "none" : (jr.verified ? "FOUND-VERIFIED" : "FOUND-SPURIOUS"))
				<< " | " << toString(jr.r.status) << ", normBound " << jr.r.normBound.toString("%.2Re") << " | " << jr.secs << " s" << std::endl;
		});

	// ---------------- summary ----------------
	int nVer = 0, nSp = 0;
	double minNb = 1e300, sumSecs = 0;
	for (size_t i = 0; i < res.size(); ++i)
	{
		sumSecs += res[i].secs;
		if (res[i].r.status == PslqResult::Status::Found) { (res[i].verified ? nVer : nSp)++; if (res[i].verified) std::cout << "REAL RELATION: " << tepName(targets[i].s) << ": " << res[i].poly << std::endl; }
		else minNb = std::min(minNb, (double)res[i].r.normBound);
	}
	std::cout << "\n===== SUMMARY (" << digits << " digits, degree " << degree << ") =====" << std::endl;
	std::cout << "jobs run = " << targets.size() << ", verified relations = " << nVer << ", spurious = " << nSp << ", min normBound (jobs without relation) = " << minNb
		<< ", mean job time " << (targets.empty() ? 0.0 : sumSecs / targets.size()) << " s" << std::endl;
	std::cout << "total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

void test_pslq_zeta3_transcendental_exponent_polynomial(int digits, int degree) { tepImpl(digits, degree, 0); }

// Same search on the extended grid (primes up to 37), skipping every target already tested by the previous grid.
// a in {1} u {p<=37}, x in {e,pi,gamma,G} u {log p}, w in {1,pi,e,gamma,G,pi^2,pi^3,sqrt2 pi,sqrt3 pi,log pi} u {log p}, b in {+-1,+-2,+-1/2,+-1/3}.
// Env vars as for the old function with prefix ZETA3_TEP37_. Output: results/zeta3_transcendental_exponent_polynomial_p37_<digits>digits_deg<degree>.txt
void test_pslq_zeta3_transcendental_exponent_polynomial_p37(int digits, int degree) { tepImpl(digits, degree, 1); }

// Widened p37 run: union grid (a in {1, p<=37, 1/2, 1/3, 2/3, 3/2}, b full 14 values), Gamma and t^t on every u > 0, skips only the (f,key) pairs
// of the final job list of the old 600-digit run (rebuilt) and targets numerically equal to one of them. Env prefix ZETA3_TEP37W_ (also OLD_DIGITS).
// Output: results/zeta3_transcendental_exponent_polynomial_p37w_<digits>digits_deg<degree>.txt
void test_pslq_zeta3_transcendental_exponent_polynomial_p37w(int digits, int degree) { tepImpl(digits, degree, 2); }
// C3: f(zeta3 x^(b w)), a=1, b in {1,-1,1/2,-1/2}, x,w over the 126 PRIMARY generators (w also 1); env ZETA3_TEPC3_* (THREADS, COUNT_ONLY, JOBS, FROM, TO, ONLY, NOCHECK, CHECK_ONLY); output results/zeta3_transc_exponent_wide_C3_<digits>digits_deg<degree>.txt
void test_pslq_zeta3_transcendental_exponent_wide_C3(int digits, int degree) { tepImpl(digits, degree, 3); }

// ============================================================================================================
// Multiplicative relations with Gamma at rational points:
//   log T = sum c_i log Gamma(k_i/N_i) + s log pi + t*1 + v log gamma + w log G + sum r_p log p + sum u_j log|2 sin(pi k/N)|
// The Gamma columns are made multiplicatively independent (modulo pi, primes, cyclotomic units, ...) by a numerical greedy procedure.
// ============================================================================================================
namespace
{
	typedef __int128 gi128;
	gi128 gGcd(gi128 a, gi128 b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { gi128 t = a % b; a = b; b = t; } return a; }
	struct GRat
	{
		gi128 n = 0, d = 1;
		GRat() {}
		GRat(gi128 n_, gi128 d_ = 1) { if (d_ < 0) { n_ = -n_; d_ = -d_; } const gi128 g = gGcd(n_, d_); n = g ? n_ / g : n_; d = g ? d_ / g : 1; }
		GRat operator+(const GRat& o) const { return GRat(n * o.d + o.n * d, d * o.d); }
		GRat operator*(const GRat& o) const { return GRat(n * o.n, d * o.d); }
		GRat operator-() const { return GRat(-n, d); }
		bool zero() const { return n == 0; }
		std::string str() const { return d == 1 ? std::to_string((long long)n) : std::to_string((long long)n) + "/" + std::to_string((long long)d); }
		mpreal val() const { return mpreal((long)n) / mpreal((long)d); }
	};
	typedef std::map<int, GRat> GExpr; // column index -> rational coefficient

	struct GCol
	{
		std::string name;
		int level = 0;            // 0: base (1, pi, gamma, G, primes); N: unit / Gamma at denominator N
		std::function<mpreal()> val; // value of the log at the current default precision
		bool kept = false, zero = false;
		GExpr expr;               // dropped column: log(col) = sum expr[j] * log(col j)  (j may itself be dropped; expanded recursively)
		std::string note;
	};

	GExpr gExpand(const std::vector<GCol>& cols, int idx, std::map<int, GExpr>& memo)
	{
		auto it = memo.find(idx);
		if (it != memo.end()) return it->second;
		GExpr r;
		if (cols[idx].kept) r[idx] = GRat(1);
		else if (!cols[idx].zero)
			for (const auto& kv : cols[idx].expr)
				for (const auto& e2 : gExpand(cols, kv.first, memo))
				{
					auto& slot = r[e2.first];
					slot = slot + kv.second * e2.second;
				}
		for (auto it2 = r.begin(); it2 != r.end();) if (it2->second.zero()) it2 = r.erase(it2); else ++it2;
		memo[idx] = r;
		return r;
	}

	struct GTestOut
	{
		int kind = 0; // 0 independent, 1 dependent (expr filled), 2 relation among the basis only (candidate coefficient 0 / unverified)
		GExpr expr;
		std::string text, status;
		double secs = 0;
		std::string normBound;
	};

	// PSLQ on (log basis[0..], log cand). Result expr is over the basis column indices.
	GTestOut gTest(const std::vector<GCol>& cols, const std::vector<int>& basis, int cand, int gd)
	{
		GTestOut o;
		mpreal::set_default_prec(mpfr::digits2bits(gd));
		if (basis.empty()) { o.kind = 0; return o; }
		std::vector<mpreal> v;
		for (int k : basis) v.push_back(cols[k].val());
		v.push_back(cols[cand].val());
		const auto t0 = std::chrono::steady_clock::now();
		const PslqResult r = pslq(v);
		o.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		o.status = toString(r.status);
		o.normBound = r.normBound.toString("%.2Re");
		if (r.status != PslqResult::Status::Found) return o;
		// verify at 2x precision
		mpreal::set_default_prec(mpfr::digits2bits(2 * gd));
		mpreal sum = 0;
		for (size_t i = 0; i < basis.size(); ++i) sum += r.relation[i] * cols[basis[i]].val();
		sum += r.relation.back() * cols[cand].val();
		const bool ok = mpfr::abs(sum) < mpfr::pow(mpreal(10), -1.5 * gd);
		mpreal::set_default_prec(mpfr::digits2bits(gd));
		if (!ok) { o.kind = 2; o.text = "relation found but NOT verified at 2x precision (spurious)"; return o; }
		const long mc = r.relation.back().toLong();
		if (mc == 0) { o.kind = 2; o.text = "verified relation among the BASIS columns (candidate coefficient 0): basis is dependent"; return o; }
		o.kind = 1;
		for (size_t i = 0; i < basis.size(); ++i)
		{
			const long m = r.relation[i].toLong();
			if (m) o.expr[basis[i]] = GRat(-m, mc);
		}
		return o;
	}

	std::string gExprStr(const std::vector<GCol>& cols, const GExpr& e)
	{
		std::string s;
		for (const auto& kv : e)
			s += (s.empty() ? "" : " + ") + kv.second.str() + "*" + cols[kv.first].name;
		return s.empty() ? "0" : s;
	}

	template <class Fn> void gParallel(size_t n, unsigned nThreads, int digits, Fn fn)
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < std::min<size_t>(nThreads, std::max<size_t>(n, 1)); ++t)
			th.emplace_back([&]()
				{
					mpreal::set_default_prec(mpfr::digits2bits(digits));
					for (size_t i; (i = next++) < n;) fn(i);
				});
		for (auto& t : th) t.join();
	}
}

namespace
{
	struct GammaBasisCtx { std::vector<GCol> cols; std::map<std::string, int> byName; std::vector<int> kept; int nBase = 0; };
	void gBuildBasis(GammaBasisCtx& ctx, int maxPrime, int maxN, int gd, unsigned nThreads, std::chrono::steady_clock::time_point tStart)
	{
		std::vector<GCol>& cols = ctx.cols; std::map<std::string, int>& byName = ctx.byName; std::vector<int>& kept = ctx.kept;
		// ---------------- columns ----------------
		auto addCol = [&](const std::string& nm, int level, std::function<mpreal()> v)
		{
			GCol c; c.name = nm; c.level = level; c.val = v;
			byName[nm] = (int)cols.size();
			cols.push_back(c);
			return (int)cols.size() - 1;
		};
		addCol("1(e)", 0, []() { return mpreal(1); });
		addCol("pi", 0, []() { return mpfr::log(mpfr::const_pi()); });
		addCol("gamma", 0, []() { return mpfr::log(mpfr::const_euler()); });
		addCol("G", 0, []() { return mpfr::log(mpfr::const_catalan()); });
		for (int p = 2; p <= maxPrime; ++p)
		{
			bool isPrime = true;
			for (int d = 2; d * d <= p && isPrime; ++d) isPrime = p % d != 0;
			if (isPrime) addCol("p" + std::to_string(p), 0, [p]() { return mpfr::log(mpreal(p)); });
		}
		const int nBase = (int)cols.size();
		// per level N: units 2 sin(pi k/N) (1 <= k < N/2, gcd(k,N) = 1; other k repeat lower levels) then Gamma(k/N) (gcd(k,N) = 1)
		std::vector<std::vector<int>> unitsOf(maxN + 1), gammasOf(maxN + 1);
		for (int N = 2; N <= maxN; ++N)
		{
			for (int k = 1; 2 * k < N; ++k)
				if (std::gcd(k, N) == 1)
					unitsOf[N].push_back(addCol("2sin(pi*" + std::to_string(k) + "/" + std::to_string(N) + ")", N,
						[k, N]() { return mpfr::log(2 * mpfr::abs(mpfr::sin(mpfr::const_pi() * mpreal(k) / N))); }));
			for (int k = 1; k < N; ++k)
				if (std::gcd(k, N) == 1)
					gammasOf[N].push_back(addCol("Gamma(" + std::to_string(k) + "/" + std::to_string(N) + ")", N,
						[k, N]() { return mpfr::lngamma(mpreal(k) / N); }));
		}
		std::cout << "candidate columns: base " << nBase << ", units+Gammas " << cols.size() - nBase << " (gcd(k,N)>1 skipped: they repeat lower levels)" << std::endl;

		// ---------------- greedy independence ----------------
		std::cout << "\n=== greedy independence (m2l PSLQ at " << gd << " digits) ===" << std::endl;
		std::mutex gm;
		auto reportDrop = [&](int c, const GTestOut& o, const char* how)
		{
			std::cout << "DROP " << cols[c].name << " [" << how << ", " << o.secs << " s]: log " << cols[c].name << " = " << gExprStr(cols, o.expr) << std::endl;
		};
		auto processBlock = [&](const std::vector<int>& block, const std::vector<int>& reflOrder)
		{
			// block: candidates in order (units, then Gamma with k < N/2); reflOrder: Gamma(k/N) with k > N/2 (dropped by reflection with a small PSLQ)
			std::vector<GTestOut> out(block.size());
			const std::vector<int> pre = kept; // pre-block kept set
			gParallel(block.size(), nThreads, gd, [&](size_t i) { out[i] = gTest(cols, pre, block[i], gd); });
			std::vector<int> surv;
			for (size_t i = 0; i < block.size(); ++i)
			{
				const int c = block[i];
				// zero column
				mpreal::set_default_prec(mpfr::digits2bits(gd));
				if (mpfr::abs(cols[c].val()) < mpfr::pow(mpreal(10), -0.5 * gd)) { cols[c].zero = true; std::cout << "DROP " << cols[c].name << " [zero column, log 1 = 0]" << std::endl; continue; }
				if (out[i].kind == 1) { cols[c].expr = out[i].expr; reportDrop(c, out[i], "vs earlier blocks"); }
				else if (out[i].kind == 2) { std::cout << "WARNING " << cols[c].name << ": " << out[i].text << std::endl; surv.push_back(c); }
				else surv.push_back(c);
			}
			// rounds: surv[j] is tested against kept U surv[<j] (all assumed kept); the first dependent one is dropped.
			// The first element of the list is known to be independent only before the first drop; after a drop every later test must be redone.
			bool known = true;
			while (!surv.empty())
			{
				size_t off = 0;
				if (known) { kept.push_back(surv[0]); cols[surv[0]].kept = true; off = 1; }
				std::vector<GTestOut> o2(surv.size());
				const std::vector<int> base = kept;
				gParallel(surv.size() - off, nThreads, gd, [&](size_t j0)
					{
						const size_t j = j0 + off;
						std::vector<int> b = base;
						for (size_t q = off; q < j; ++q) b.push_back(surv[q]);
						o2[j] = gTest(cols, b, surv[j], gd);
					});
				size_t jstar = surv.size();
				for (size_t j = off; j < surv.size(); ++j) if (o2[j].kind != 0) { jstar = j; break; }
				for (size_t j = off; j < jstar; ++j) { kept.push_back(surv[j]); cols[surv[j]].kept = true; }
				if (jstar < surv.size())
				{
					if (o2[jstar].kind == 1) { cols[surv[jstar]].expr = o2[jstar].expr; reportDrop(surv[jstar], o2[jstar], "within block"); }
					else { std::cout << "WARNING " << cols[surv[jstar]].name << ": " << o2[jstar].text << " (kept anyway)" << std::endl; kept.push_back(surv[jstar]); cols[surv[jstar]].kept = true; }
					surv.erase(surv.begin(), surv.begin() + jstar + 1);
					known = false;
				}
				else surv.clear();
			}
			(void)reflOrder;
		};
		// base block
		{
			std::vector<int> block;
			for (int i = 0; i < nBase; ++i) block.push_back(i);
			processBlock(block, {});
		}
		for (int N = 2; N <= maxN; ++N)
		{
			std::vector<int> block = unitsOf[N];
			std::vector<int> refl;
			for (int c : gammasOf[N])
			{
				int k = 0, NN = 0;
				std::sscanf(cols[c].name.c_str(), "Gamma(%d/%d)", &k, &NN);
				if (2 * k < N || N == 2) block.push_back(c); else refl.push_back(c);
			}
			// reflection shortcut: Gamma(k/N) Gamma(1-k/N) = pi / sin(pi k/N); verified by a small PSLQ on (Gamma(k/N), Gamma((N-k)/N), pi, 2sin, 2)
			for (int c : refl)
			{
				int k = 0, NN = 0;
				std::sscanf(cols[c].name.c_str(), "Gamma(%d/%d)", &k, &NN);
				const int partner = byName["Gamma(" + std::to_string(N - k) + "/" + std::to_string(N) + ")"];
				const int unit = byName["2sin(pi*" + std::to_string(N - k) + "/" + std::to_string(N) + ")"];
				mpreal::set_default_prec(mpfr::digits2bits(gd));
				const bool unitZero = mpfr::abs(cols[unit].val()) < mpfr::pow(mpreal(10), -0.5 * gd);
				GTestOut o;
				if (!unitZero) o = gTest(cols, { partner, byName["pi"], unit, byName["p2"] }, c, gd);
				if (unitZero || o.kind != 1) o = gTest(cols, { partner, byName["pi"], byName["p2"] }, c, gd); // unit is a power of 2 / 1: not an independent column
				if (o.kind == 1) { cols[c].expr = o.expr; reportDrop(c, o, "reflection (small PSLQ)"); }
				else { std::cout << "WARNING reflection test failed for " << cols[c].name << ", treated as ordinary candidate" << std::endl; block.push_back(c); }
			}
			processBlock(block, refl);
			std::cout << "-- N=" << N << " done: kept so far " << kept.size() << ", elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s" << std::endl;
		}
		ctx.nBase = nBase;
	}
}

void test_pslq_zeta_gamma_rational_multiplicative(int digits, int maxPrime, std::vector<int> maxNs)
{
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::sort(maxNs.begin(), maxNs.end());
	const int maxN = maxNs.back();
	auto envInt = [](const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1, envInt("ZETA_GAMMA_THREADS", 10));
	const int gd = std::min(digits, envInt("ZETA_GAMMA_GREEDY_DIGITS", 800)); // precision of the greedy independence tests
	const int skipJobs = envInt("ZETA_GAMMA_NOJOBS", 0);
	const auto tStart = std::chrono::steady_clock::now();
	mpreal::set_default_prec(mpfr::digits2bits(digits));
	std::cout.precision(30);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_gamma_rational_multiplicative_" << digits << "digits.txt" << std::endl;
	std::cout << "PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
	std::cout << "digits " << digits << ", greedy digits " << gd << ", maxPrime " << maxPrime << ", maxNs:";
	for (int m : maxNs) std::cout << " " << m;
	std::cout << ", threads " << nThreads << std::endl;

	GammaBasisCtx ctx;
	gBuildBasis(ctx, maxPrime, maxN, gd, nThreads, tStart);
	std::vector<GCol>& cols = ctx.cols; std::map<std::string, int>& byName = ctx.byName; std::vector<int>& kept = ctx.kept; const int nBase = ctx.nBase; (void)nBase;
	std::map<int, GExpr> memo;
	for (int N : maxNs)
	{
		std::cout << "\nKEPT columns for maxN=" << N << ":";
		int nG = 0, nU = 0, nB = 0;
		for (int c : kept) if (cols[c].level <= N) { std::cout << " " << cols[c].name; (cols[c].level == 0 ? nB : cols[c].name[0] == 'G' ? nG : nU)++; }
		std::cout << "\n  counts: base " << nB << ", units " << nU << ", Gamma " << nG << "; total " << nB + nU + nG << std::endl;
	}
	std::cout << "\nDROPPED columns, expanded in the kept basis:" << std::endl;
	for (size_t c = 0; c < cols.size(); ++c)
		if (!cols[c].kept && cols[c].level <= maxN)
			std::cout << "  " << cols[c].name << (cols[c].zero ? " = 0 (log 1)" : " = " + gExprStr(cols, gExpand(cols, (int)c, memo))) << std::endl;

	if (skipJobs) { std::cout << "ZETA_GAMMA_NOJOBS set: stop after the greedy stage. elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s" << std::endl; return; }

	// ---------------- jobs ----------------
	struct Target { std::string name; std::function<mpreal()> val; bool synth = false; GExpr expected; int minN = 0; };
	std::vector<Target> targets;
	{
		auto zl = [](int s) { return [s]() { return mpfr::log(mpfr::zeta(mpreal(s))); }; };
		targets.push_back({ "log zeta(3)", zl(3) });
		targets.push_back({ "log zeta(5)", zl(5) });
		targets.push_back({ "log zeta(7)", zl(7) });
		targets.push_back({ "log(zeta(3)zeta(7)/zeta(5)^2)", []() { return mpfr::log(mpfr::zeta(mpreal(3))) + mpfr::log(mpfr::zeta(mpreal(7))) - 2 * mpfr::log(mpfr::zeta(mpreal(5))); } });
	}
	// synthetic validation targets: exponent lists over named columns
	struct Synth { std::string name; std::vector<std::pair<std::string, GRat>> items; int minN; };
	std::vector<Synth> synths = {
		{ "[VALIDATION] lemniscate constant Gamma(1/4)^2/(2 sqrt(2 pi))", { { "Gamma(1/4)", GRat(2) }, { "p2", GRat(-3, 2) }, { "pi", GRat(-1, 2) } }, 4 },
		{ "[VALIDATION] 3^(1/5) pi^(2/3) Gamma(1/5)^(1/2) / Gamma(2/7) e^(1/3) (2 sin(pi/7))^(1/4)",
			{ { "p3", GRat(1, 5) }, { "pi", GRat(2, 3) }, { "Gamma(1/5)", GRat(1, 2) }, { "Gamma(2/7)", GRat(-1) }, { "1(e)", GRat(1, 3) }, { "2sin(pi*1/7)", GRat(1, 4) } }, 7 },
		{ "[VALIDATION] Gamma(1/6)^(1/3) gamma^2 (Gamma(1/6) is dropped by the greedy step)", { { "Gamma(1/6)", GRat(1, 3) }, { "gamma", GRat(2) } }, 6 },
	};
	struct Job { std::string name; int N; bool withE; int targetIdx; int synthIdx; int n; };
	std::vector<Job> jobs;
	std::map<int, int> sizeOfN;
	for (int N : maxNs)
	{
		int cnt = 0; for (int c : kept) if (cols[c].level <= N) ++cnt;
		sizeOfN[N] = cnt;
		for (int t = 0; t < (int)targets.size(); ++t)
			for (int e = 1; e >= 0; --e)
				jobs.push_back({ targets[t].name, N, e == 1, t, -1, cnt + (e ? 0 : -1) + 1 });
		for (int s = 0; s < (int)synths.size(); ++s)
			if (N >= synths[s].minN) jobs.push_back({ synths[s].name, N, true, -1, s, cnt + 1 });
	}
	std::cout << "\n=== jobs: " << jobs.size() << " ===" << std::endl;
	for (const auto& j : jobs)
		std::cout << "  maxN=" << j.N << (j.withE ? " +e " : " -e ") << "n=" << j.n << " power 10^" << 0.8 * digits / j.n << " : " << j.name << std::endl;
	std::vector<int> order(jobs.size());
	for (size_t i = 0; i < order.size(); ++i) order[i] = (int)i;
	std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return jobs[a].n > jobs[b].n; });
	std::atomic<int> nValFail{ 0 }, nValRun{ 0 }, nRel{ 0 };
	std::mutex outMtx;
	std::atomic<size_t> next{ 0 };
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]()
			{
				mpreal::set_default_prec(mpfr::digits2bits(digits));
				for (size_t q; (q = next++) < order.size();)
				{
					const Job& jb = jobs[order[q]];
					std::vector<int> bcols;
					for (int c : kept) if (cols[c].level <= jb.N && (jb.withE || c != 0)) bcols.push_back(c);
					// target value at a given precision
					std::function<mpreal()> tv;
					GExpr expected;
					if (jb.synthIdx < 0) tv = targets[jb.targetIdx].val;
					else
					{
						const Synth& sy = synths[jb.synthIdx];
						std::vector<std::pair<int, GRat>> its;
						std::map<int, GExpr> memo2;
						for (const auto& it : sy.items)
						{
							its.push_back({ byName.at(it.first), it.second });
							for (const auto& kv : gExpand(cols, byName.at(it.first), memo2))
							{ auto& sl = expected[kv.first]; sl = sl + kv.second * it.second; }
						}
						tv = [&cols, its]() { mpreal s = 0; for (const auto& it : its) s += it.second.val() * cols[it.first].val(); return s; };
					}
					const auto t0 = std::chrono::steady_clock::now();
					std::vector<mpreal> v;
					v.push_back(tv());
					for (int c : bcols) v.push_back(cols[c].val());
					const PslqResult r = pslq(v);
					const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
					std::ostringstream os;
					os << "JOB maxN=" << jb.N << (jb.withE ? " +e" : " -e") << " n=" << v.size() << " power10^" << 0.8 * digits / v.size() << " " << jb.name << " : " << toString(r.status) << ", iter " << r.iterations << ", " << secs << " s";
					bool pass = false;
					if (r.status != PslqResult::Status::Found)
						os << "\n    no relation with |m|_2 < " << r.normBound.toString("%.3Re");
					else
					{
						// verify at 2x precision
						mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
						mpreal sum = r.relation[0] * tv();
						for (size_t i = 0; i < bcols.size(); ++i) sum += r.relation[i + 1] * cols[bcols[i]].val();
						const bool ok = mpfr::abs(sum) < mpfr::pow(mpreal(10), -1.5 * digits);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						const long m0 = r.relation[0].toLong();
						os << "\n    " << (ok ? "VERIFIED" : "SPURIOUS (not verified at 2x precision)") << " relation, residual@2D " << sum.toString("%.2Re") << ", target coefficient " << m0 << ":";
						GExpr found;
						for (size_t i = 0; i < bcols.size(); ++i)
						{ const long m = r.relation[i + 1].toLong(); if (m && m0) found[bcols[i]] = GRat(-m, m0); }
						if (m0 != 0) os << "\n    log T = " << gExprStr(cols, found);
						else { os << " relation among BASIS columns only:"; for (size_t i = 0; i < bcols.size(); ++i) if (r.relation[i + 1] != 0) os << " " << r.relation[i + 1].toString("%.0Rf") << "*" << cols[bcols[i]].name; }
						if (jb.synthIdx >= 0)
						{
							// expected coefficients (expressed through the kept basis) must match exactly
							GExpr ex;
							for (const auto& kv : expected) if (!kv.second.zero() && (jb.withE || kv.first != 0)) ex[kv.first] = kv.second;
							bool same = ok && m0 != 0 && found.size() == ex.size();
							if (same) for (const auto& kv : ex) { auto it = found.find(kv.first); if (it == found.end() || it->second.n != kv.second.n || it->second.d != kv.second.d) same = false; }
							pass = same;
							os << "\n    expected: " << gExprStr(cols, ex) << "\n    => " << (same ? "PASS (exact expected coefficients)" : "FAIL");
						}
						else if (ok && m0 != 0) ++nRel;
					}
					if (jb.synthIdx >= 0) { ++nValRun; if (!pass) ++nValFail; }
					std::lock_guard<std::mutex> lk(outMtx);
					std::cout << os.str() << std::endl;
				}
			});
	for (auto& t : th) t.join();
	std::cout << "\n===== SUMMARY: validation " << nValRun - nValFail << "/" << nValRun << " PASS; verified relations with target (real hits): " << nRel << "; total elapsed "
		<< std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s =====" << std::endl;
}

// ============================================================================
// Mixed-exponent multiplicative search for zeta(3):
//   c0 log zeta3 + sum_{w in S} sum_y c_{w,y} w*y + sum_q d_q sqrt(q) = 0,  S = {1} + k-subset of 21 nontrivial w.
// ============================================================================
namespace
{
	typedef std::vector<std::string> MixKey; // sorted atoms, "1" removed

	std::string mixKeyStr(const MixKey& k) { std::string s; for (const auto& a : k) s += (s.empty() ? "" : "*") + a; return s.empty() ? "1" : s; }
	MixKey mixMakeKey(std::vector<std::string> atoms)
	{
		atoms.erase(std::remove(atoms.begin(), atoms.end(), std::string("1")), atoms.end());
		std::sort(atoms.begin(), atoms.end());
		return atoms;
	}

	struct MixAtoms { std::map<std::string, mpreal> v; };
	MixAtoms mixAtomValues(int digits)
	{
		const mpfr_prec_t saved = mpreal::get_default_prec();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		const TepGrid& G = tepWideGrid();
		MixAtoms A;
		A.v["1"] = 1;
		for (size_t i = 0; i < G.W.size(); ++i) A.v[G.WAtom[i]] = G.wv[i]();
		for (int i = 0; i < 6; ++i) A.v[G.XAtom[i]] = mpfr::log(G.xv[i]());
		for (int i = 0; i < 4; ++i) A.v["log" + std::to_string(kTepPrimes[i])] = mpfr::log(mpreal(kTepPrimes[i]));
		A.v["sqrt2"] = mpfr::sqrt(mpreal(2)); A.v["sqrt3"] = mpfr::sqrt(mpreal(3)); A.v["sqrt5"] = mpfr::sqrt(mpreal(5));
		A.v["logzeta3"] = mpfr::log(mpfr::zeta(mpreal(3)));
		mpreal::set_default_prec(saved);
		return A;
	}

	struct MixCol { MixKey key; };
	// columns for S = {1} + wIdx (indices into the wide grid W, W[0]="1"), after dedup; sqrt columns last
	std::vector<MixKey> mixColumns(const std::vector<int>& wIdx)
	{
		const TepGrid& G = tepWideGrid();
		std::vector<int> ws = { 0 };
		for (int w : wIdx) ws.push_back(w);
		std::vector<MixKey> cols;
		std::set<MixKey> seen;
		auto add = [&](const MixKey& k) { if (seen.insert(k).second) cols.push_back(k); };
		for (int w : ws)
		{
			for (int x = 0; x < 6; ++x) add(mixMakeKey({ G.WAtom[w], G.XAtom[x] }));
			for (int p = 0; p < 4; ++p) add(mixMakeKey({ G.WAtom[w], "log" + std::to_string(kTepPrimes[p]) }));
		}
		add(mixMakeKey({ "sqrt2" })); add(mixMakeKey({ "sqrt3" })); add(mixMakeKey({ "sqrt5" }));
		return cols;
	}

	mpreal mixColValue(const MixAtoms& A, const MixKey& k)
	{
		mpreal v = 1;
		for (const auto& a : k) v *= A.v.at(a);
		return v;
	}

	struct MixVTerm { TepQ c; std::vector<std::string> atoms; };
	struct MixValidation { std::string name; std::vector<std::string> W; std::vector<MixVTerm> terms; };

	std::vector<MixValidation> mixValidations(int k)
	{
		std::vector<MixValidation> v;
		if (k == 2)
		{
			v.push_back({ "V1 T=pi^pi*e^e*2^(1/3), S={1,pi,e}", { "pi", "e" },
				{ { TepQ(1), { "pi", "logpi" } }, { TepQ(1), { "e" } }, { TepQ(1, 3), { "log2" } } } });
			v.push_back({ "V2 T=gamma^(G/2)*3^(pi^2/3)*5^(1/7)*G, S={1,G,pi^2}", { "G", "pi^2" },
				{ { TepQ(1, 2), { "G", "loggamma" } }, { TepQ(1, 3), { "pi2", "log3" } }, { TepQ(1, 7), { "log5" } }, { TepQ(1), { "logG" } } } });
			v.push_back({ "V3 T=exp(sqrt3/2)*(log2)^(2log3/5)*pi^(3sqrt3*pi)*7^(-1/2), S={1,log3,sqrt3*pi}", { "log3", "sqrt3*pi" },
				{ { TepQ(1, 2), { "sqrt3" } }, { TepQ(2, 5), { "log3", "loglog2" } }, { TepQ(3), { "sqrt3pi", "logpi" } }, { TepQ(-1, 2), { "log7" } } } });
		}
		else if (k == 3)
		{
			v.push_back({ "V4 T=(log3)^(log37)*2^(gamma/4)*G^(2log(pi))*3^(1/5), S={1,log37,gamma,log(pi)}", { "log37", "gamma", "log(pi)" },
				{ { TepQ(1), { "log37", "loglog3" } }, { TepQ(1, 4), { "gamma", "log2" } }, { TepQ(2), { "logpi", "logG" } }, { TepQ(1, 5), { "log3" } } } });
		}
		return v;
	}

	struct MixJob { std::vector<int> w; int val = -1; };

	void mixRunStages(const std::vector<std::pair<int, int>>& stages)
	{
		const TepGrid& G = tepWideGrid();
		const int NW = (int)G.W.size() - 1; // 21 nontrivial, indices 1..21
		setPslqAlgorithm(PslqAlgo::Multipair2L);
		std::cout << "# mixed-exponent search for zeta(3); PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
		std::cout << "# nontrivial w list (" << NW << "):";
		for (int i = 1; i <= NW; ++i) std::cout << " " << G.W[i];
		std::cout << std::endl;
		const char* e1 = std::getenv("ZETA3_MIX_THREADS"); const char* e2 = std::getenv("ZETA3_MIX_COUNT_ONLY"); const char* e3 = std::getenv("ZETA3_MIX_MAXJOBS");
		const int nThreads = e1 ? std::max(1, std::atoi(e1)) : 10;
		const bool countOnly = e2 && std::atoi(e2) != 0;
		const long maxJobs = e3 ? std::atol(e3) : -1;
		std::cout << "# threads " << nThreads << (countOnly ? " COUNT_ONLY" : "") << " maxjobs " << maxJobs << std::endl;
		const auto tAll = std::chrono::steady_clock::now();
		long totJobs = 0, totReal = 0, totBasis = 0, totSpur = 0, totValFail = 0;
		bool anyNo = false; mpreal gMinNb;

		for (const auto& st : stages)
		{
			const int k = st.first, digits = st.second;
			std::vector<MixJob> jobs;
			{
				std::vector<int> c(k);
				std::function<void(int, int)> rec = [&](int pos, int start)
				{
					if (pos == k) { MixJob j; j.w = c; jobs.push_back(j); return; }
					for (int i = start; i <= NW; ++i) { c[pos] = i; rec(pos + 1, i + 1); }
				};
				rec(0, 1);
			}
			const long nAllJobs = (long)jobs.size();
			if (maxJobs >= 0 && (long)jobs.size() > maxJobs) jobs.resize(maxJobs);
			size_t nmin = 1000000, nmax = 0;
			for (const auto& j : jobs) { const size_t n = mixColumns(j.w).size() + 1; nmin = std::min(nmin, n); nmax = std::max(nmax, n); }
			std::cout << "\n===== STAGE k=" << k << " digits=" << digits << ": " << nAllJobs << " jobs total (running " << jobs.size() << "), n = " << nmin << ".." << nmax << " after dedup =====" << std::endl;
			if (countOnly) continue;

			// validation jobs first
			const auto vals = mixValidations(k);
			std::vector<MixJob> all;
			for (size_t vi = 0; vi < vals.size(); ++vi)
			{
				MixJob j; j.val = (int)vi;
				for (const auto& wn : vals[vi].W) { int idx = -1; for (int i = 1; i <= NW; ++i) if (G.W[i] == wn) idx = i; if (idx < 0) { std::cout << "bad validation W " << wn << std::endl; return; } j.w.push_back(idx); }
				std::sort(j.w.begin(), j.w.end());
				all.push_back(j);
			}
			for (const auto& j : jobs) all.push_back(j);

			const MixAtoms A1 = mixAtomValues(digits), A2 = mixAtomValues(2 * digits);
			std::mutex outMtx;
			std::atomic<size_t> next{ 0 };
			long nReal = 0, nBasis = 0, nSpur = 0, nNone = 0, nValRun = 0, nValFail = 0, done = 0;
			bool anyNoS = false; mpreal minNb;
			const auto tStage = std::chrono::steady_clock::now();
			std::vector<std::thread> th;
			for (int t = 0; t < nThreads; ++t)
				th.emplace_back([&]()
					{
						for (size_t i; (i = next++) < all.size();)
						{
							const MixJob& jb = all[i];
							mpreal::set_default_prec(mpfr::digits2bits(digits));
							const std::vector<MixKey> cols = mixColumns(jb.w);
							std::vector<mpreal> x;
							mpreal target;
							if (jb.val < 0) target = A1.v.at("logzeta3");
							else { target = 0; for (const auto& tm : vals[jb.val].terms) target += tm.c.val() * mixColValue(A1, mixMakeKey(tm.atoms)); }
							x.push_back(target);
							for (const auto& c : cols) x.push_back(mixColValue(A1, c));
							const auto t0 = std::chrono::steady_clock::now();
							const PslqResult r = pslq(x);
							const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
							std::string wn;
							for (int w : jb.w) wn += (wn.empty() ? "" : ",") + G.W[w];
							const char* cls = "none";
							bool pass = false, isReal = false, isBasis = false, isSpur = false;
							std::string detail;
							if (r.status == PslqResult::Status::Found)
							{
								mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
								mpreal t2;
								if (jb.val < 0) t2 = A2.v.at("logzeta3");
								else { t2 = 0; for (const auto& tm : vals[jb.val].terms) t2 += tm.c.val() * mixColValue(A2, mixMakeKey(tm.atoms)); }
								mpreal sum = r.relation[0] * t2;
								for (size_t c = 0; c < cols.size(); ++c) sum += r.relation[c + 1] * mixColValue(A2, cols[c]);
								const bool ok = mpfr::abs(sum) < mpfr::pow(mpreal(10), -1.5 * digits);
								mpreal::set_default_prec(mpfr::digits2bits(digits));
								const bool c0 = r.relation[0] != 0;
								if (ok && c0) { cls = "real"; isReal = true; }
								else if (ok) { cls = "BASIS-ONLY(dedup bug?)"; isBasis = true; }
								else { cls = "spurious"; isSpur = true; }
								std::string rel;
								for (size_t c = 0; c < r.relation.size(); ++c)
									if (r.relation[c] != 0) rel += " " + r.relation[c].toString("%.0Rf") + "*" + (c == 0 ? std::string(jb.val >= 0 ? "logT" : "log zeta3") : mixKeyStr(cols[c - 1]));
								detail = "\n    relation:" + rel + "\n    residual@2D " + mpfr::abs(sum).toString("%.2Re");
								if (jb.val >= 0)
								{
									// expected integer vector
									std::map<std::string, TepQ> ex;
									for (const auto& tm : vals[jb.val].terms) { const std::string ks = mixKeyStr(mixMakeKey(tm.atoms)); auto it = ex.find(ks); ex[ks] = it == ex.end() ? tm.c : it->second + tm.c; }
									long L = 1; for (const auto& kv : ex) L = std::lcm(L, kv.second.d);
									bool same = ok && c0;
									const long m0 = r.relation[0].toLong();
									same = same && (m0 == L || m0 == -L);
									const long sg = m0 < 0 ? -1 : 1;
									for (size_t c = 0; same && c < cols.size(); ++c)
									{
										const std::string ks = mixKeyStr(cols[c]);
										auto it = ex.find(ks);
										const long want = it == ex.end() ? 0 : -(it->second.n * (L / it->second.d));
										if (r.relation[c + 1].toLong() * sg != want) same = false;
									}
									pass = same;
									detail += std::string("\n    expected coefficients (c0=") + std::to_string(L) + "): ";
									for (const auto& kv : ex) detail += kv.first + ":" + std::to_string(-(kv.second.n * (L / kv.second.d))) + " ";
									detail += std::string("\n    => ") + (same ? "PASS" : "FAIL");
								}
							}
							std::ostringstream line;
							if (jb.val >= 0) line << "VALIDATION " << vals[jb.val].name << " n=" << x.size();
							else line << "JOB " << (i - vals.size() + 1) << "/" << jobs.size() << " k=" << k << " digits=" << digits << " W={" << wn << "} n=" << x.size();
							line << " | " << cls << " | " << toString(r.status) << ", normBound " << r.normBound.toString("%.3Re") << " | " << secs << " s" << detail;
							std::lock_guard<std::mutex> lk(outMtx);
							std::cout << line.str() << std::endl;
							if (jb.val >= 0) { ++nValRun; if (!pass) ++nValFail; }
							else
							{
								++done;
								if (isReal) ++nReal; else if (isBasis) ++nBasis; else if (isSpur) ++nSpur; else
								{
									++nNone;
									if (!anyNoS || r.normBound < minNb) minNb = r.normBound;
									anyNoS = true;
								}
							}
						}
					});
			for (auto& t : th) t.join();
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			std::cout << "\n----- STAGE SUMMARY k=" << k << " digits=" << digits << ": jobs " << done << ", validation " << nValRun - nValFail << "/" << nValRun << " PASS, real hits " << nReal
				<< ", basis-only " << nBasis << ", spurious " << nSpur << ", min normBound among no-relation jobs " << (anyNoS ? minNb.toString("%.3Re") : std::string("n/a"))
				<< ", elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStage).count() << " s -----" << std::endl;
			totJobs += done; totReal += nReal; totBasis += nBasis; totSpur += nSpur; totValFail += nValFail;
			if (anyNoS && (!anyNo || minNb < gMinNb)) { gMinNb = minNb; anyNo = true; }
		}
		std::cout << "\n===== SUMMARY: jobs " << totJobs << ", real hits " << totReal << ", basis-only " << totBasis << ", spurious " << totSpur << ", validation failures " << totValFail
			<< ", min normBound among no-relation jobs " << (anyNo ? gMinNb.toString("%.3Re") : std::string("n/a")) << ", total elapsed "
			<< std::chrono::duration<double>(std::chrono::steady_clock::now() - tAll).count() << " s =====" << std::endl;
	}
}

void test_pslq_zeta3_mixed_exponent(std::vector<std::pair<int, int>> stages)
{
	mixRunStages(stages);
}

// ============================================================================
// Lambert series at CM points (Ramanujan): S(d) = sum 1/(n^3 (exp(2 pi sqrt(d) n) - 1)),
// S^-(d) = sum 1/(n^3 ((-1)^n exp(pi sqrt(d) n) - 1))  (tau = (1+i sqrt d)/2, d = 3 mod 4).
// Part 1: log|S|, log|zeta3 + 2 S| against the Gamma-rational multiplicative basis + pi sqrt(d).
// Part 2: linear relations (2a Ramanujan transformation validation, 2b zeta3 vs S(d), pi^3 over Q(sqrt d), 2c all S values together).
// ============================================================================
namespace
{
	mpreal lcmSum(const mpreal& c, bool alt)
	{
		const long bits = (long)mpreal::get_default_prec();
		const long N = (long)((bits + 20) * 0.6931471805599453 / c.toDouble()) + 2;
		mpreal sum = 0;
		for (long n = N; n >= 1; --n)
		{
			mpreal e = mpfr::exp(c * n);
			if (alt && (n & 1)) e = -e;
			sum += 1 / (mpreal(n) * n * n * (e - 1));
		}
		return sum;
	}
	mpreal lcmS(const mpreal& s) { return lcmSum(2 * mpfr::const_pi() * s, false); }             // even point, tau = i s
	mpreal lcmSm(int d) { return lcmSum(mpfr::const_pi() * mpfr::sqrt(mpreal(d)), true); }       // odd point

	GRat gRatio(const GRat& a, const GRat& b) { return GRat(a.n * b.d, a.d * b.n); }

	struct LcmJob
	{
		std::string part, name;
		std::vector<std::string> colNames;
		std::function<std::vector<mpreal>(int&)> gen; // returns the PSLQ vector; int& = sign of the target (0 if n/a)
		std::vector<GRat> expected;                   // validation: expected relation (up to scale), empty if not a validation
		std::vector<GRat> expectedAlt;                // optional equivalent form of the expected relation (e.g. divided by sqrt d)
		int nTarget = 1; // number of leading columns that are zeta3 columns (relation is 'real' if one of them has a nonzero coefficient)
	};
}

void test_pslq_zeta3_lambert_cm(int digits, int maxD, int gammaMaxN)
{
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	auto envInt = [](const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; };
	digits = envInt("ZETA3_LCM_DIGITS", digits);
	const unsigned nThreads = (unsigned)std::max(1, envInt("ZETA3_LCM_THREADS", 10));
	const int gd = std::min(digits, envInt("ZETA_GAMMA_GREEDY_DIGITS", 800));
	const auto tStart = std::chrono::steady_clock::now();
	mpreal::set_default_prec(mpfr::digits2bits(digits));
	std::cout.precision(30);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_lambert_cm_" << digits << "digits.txt" << std::endl;
	std::cout << "PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
	int maxPrime = 23;
	for (int p = 2; p <= maxD; ++p) { bool pr = true; for (int q = 2; q * q <= p && pr; ++q) pr = p % q != 0; if (pr) maxPrime = std::max(maxPrime, p); }
	std::cout << "digits " << digits << ", maxD " << maxD << ", gammaMaxN " << gammaMaxN << ", maxPrime " << maxPrime << ", greedy digits " << gd << ", threads " << nThreads << std::endl;

	GammaBasisCtx ctx;
	gBuildBasis(ctx, maxPrime, gammaMaxN, gd, nThreads, tStart);
	std::vector<GCol>& cols = ctx.cols; std::map<std::string, int>& byName = ctx.byName; std::vector<int> kept;
	for (int c : ctx.kept) if (cols[c].level <= gammaMaxN) kept.push_back(c);
	std::cout << "\nKEPT columns (" << kept.size() << "):";
	for (int c : kept) std::cout << " " << cols[c].name;
	std::cout << std::endl;
	std::map<int, GExpr> memo;

	std::vector<LcmJob> jobs;
	std::vector<std::string> baseNames;
	for (int c : kept) baseNames.push_back(cols[c].name);

	// expected relation (log T - sum e_c col_c = 0) from named items, over [target, kept..., pi sqrt d]
	auto expectedFromItems = [&](const std::vector<std::pair<std::string, GRat>>& items)
	{
		GExpr ex;
		for (const auto& it : items)
			for (const auto& kv : gExpand(cols, byName.at(it.first), memo)) { auto& sl = ex[kv.first]; sl = sl + kv.second * it.second; }
		std::vector<GRat> r(kept.size() + 2);
		r[0] = GRat(1);
		for (size_t i = 0; i < kept.size(); ++i) { auto it = ex.find(kept[i]); if (it != ex.end()) r[i + 1] = -it->second; }
		return r;
	};
	auto part1Names = [&](int d)
	{
		std::vector<std::string> nm = { "logT" };
		nm.insert(nm.end(), baseNames.begin(), baseNames.end());
		nm.push_back("pi*sqrt(" + std::to_string(d) + ")");
		return nm;
	};
	auto part1Gen = [&](int kind, int d, bool odd) // kind 0: T1 = S, 1: T2 = zeta3 + 2S
	{
		return [&cols, kept, kind, d, odd](int& sgn)
		{
			const mpreal S = odd ? lcmSm(d) : lcmS(mpfr::sqrt(mpreal(d)));
			const mpreal T = kind == 0 ? S : mpfr::zeta(mpreal(3)) + 2 * S;
			sgn = T < 0 ? -1 : 1;
			std::vector<mpreal> v;
			v.push_back(mpfr::log(mpfr::abs(T)));
			for (int c : kept) v.push_back(cols[c].val());
			v.push_back(mpfr::const_pi() * mpfr::sqrt(mpreal(d)));
			return v;
		};
	};
	// ---- Part 1 ----
	for (int pass = 0; pass < 2; ++pass)
		for (int d = 1; d <= maxD; ++d)
		{
			const bool odd = pass == 1;
			if (odd && d % 4 != 3) continue;
			for (int kind = 0; kind < 2; ++kind)
			{
				LcmJob j;
				j.part = "P1";
				j.name = std::string(kind == 0 ? "log|S" : "log|zeta3+2S") + (odd ? "^-" : "") + "(" + std::to_string(d) + ")" + (kind == 0 ? "|" : "|");
				j.colNames = part1Names(d);
				j.gen = part1Gen(kind, d, odd);
				if (!odd && d == 1 && kind == 1)
				{
					j.name += " [VALIDATION: = 7 pi^3/180]";
					j.expected = expectedFromItems({ { "pi", GRat(3) }, { "p2", GRat(-2) }, { "p3", GRat(-2) }, { "p5", GRat(-1) }, { "p7", GRat(1) } });
				}
				jobs.push_back(j);
			}
		}
	{
		LcmJob j;
		j.part = "P1";
		j.name = "[VALIDATION] lemniscate constant Gamma(1/4)^2/(2 sqrt(2 pi))";
		j.colNames = part1Names(1);
		const std::vector<std::pair<std::string, GRat>> items = { { "Gamma(1/4)", GRat(2) }, { "p2", GRat(-3, 2) }, { "pi", GRat(-1, 2) } };
		j.expected = expectedFromItems(items);
		j.gen = [&cols, kept, &byName, items](int& sgn)
		{
			sgn = 1;
			mpreal L = 0;
			for (const auto& it : items) L += it.second.val() * cols[byName.at(it.first)].val();
			std::vector<mpreal> v;
			v.push_back(L);
			for (int c : kept) v.push_back(cols[c].val());
			v.push_back(mpfr::const_pi());
			return v;
		};
		jobs.push_back(j);
	}
	// ---- Part 2a: Ramanujan transformation, d = 2, 3 ----
	for (int d : { 2, 3 })
	{
		LcmJob j;
		j.part = "P2a";
		j.name = "[VALIDATION] Ramanujan transformation d=" + std::to_string(d) + " (S(d) <-> S(1/d))";
		j.colNames = { "zeta3", "zeta3*sqrt(d)", "S(d)", "S(d)*sqrt(d)", "S(1/d)", "S(1/d)*sqrt(d)", "pi^3", "pi^3*sqrt(d)" };
		j.gen = [d](int& sgn)
		{
			sgn = 0;
			const mpreal sd = mpfr::sqrt(mpreal(d)), z = mpfr::zeta(mpreal(3)), p3 = mpfr::pow(mpfr::const_pi(), 3);
			const mpreal S1 = lcmS(sd), S2 = lcmS(1 / sd);
			return std::vector<mpreal>{ z, z * sd, S1, S1 * sd, S2, S2 * sd, p3, p3 * sd };
		};
		// (zeta/2 + S(d)) + d (zeta/2 + S(1/d)) = pi^3 sqrt(d) [ (d^2+1)/(180 d) + 1/36 ]
		j.expected = { GRat(1 + d, 2), GRat(0), GRat(1), GRat(0), GRat(d), GRat(0), GRat(0), -(GRat(d * d + 1, 180 * d) + GRat(1, 36)) };
		// same relation divided by sqrt(d): zeta3*sqrt(d) (1+d)/(2d) + S(d)*sqrt(d)/d + S(1/d)*sqrt(d) - pi^3 [ ... ] = 0
		j.expectedAlt = { GRat(0), GRat(1 + d, 2 * d), GRat(0), GRat(1, d), GRat(0), GRat(1), -(GRat(d * d + 1, 180 * d) + GRat(1, 36)), GRat(0) };
		jobs.push_back(j);
	}
	// ---- Part 2b: zeta3 vs S(d), pi^3 over Q(sqrt d) ----
	for (int pass = 0; pass < 2; ++pass)
		for (int d = 1; d <= maxD; ++d)
		{
			const bool odd = pass == 1;
			if (odd && d % 4 != 3) continue;
			int r = 0; while ((r + 1) * (r + 1) <= d) ++r;
			const bool sq = r * r == d;
			LcmJob j;
			j.part = "P2b";
			j.name = std::string("zeta3 vs S") + (odd ? "^-" : "") + "(" + std::to_string(d) + "), pi^3 over Q" + (sq ? "" : "(sqrt d)");
			if (sq) j.colNames = { "zeta3", "S", "pi^3" };
			else j.colNames = { "zeta3", "zeta3*sqrt(d)", "S", "S*sqrt(d)", "pi^3", "pi^3*sqrt(d)" };
			j.nTarget = sq ? 1 : 2;
			j.gen = [d, odd, sq](int& sgn)
			{
				sgn = 0;
				const mpreal sd = mpfr::sqrt(mpreal(d)), z = mpfr::zeta(mpreal(3)), p3 = mpfr::pow(mpfr::const_pi(), 3);
				const mpreal S = odd ? lcmSm(d) : lcmS(sd);
				if (sq) return std::vector<mpreal>{ z, S, p3 };
				return std::vector<mpreal>{ z, z * sd, S, S * sd, p3, p3 * sd };
			};
			if (!odd && d == 1)
			{
				j.name += " [VALIDATION: zeta3 + 2 S(1) = 7 pi^3/180]";
				j.expected = { GRat(1), GRat(2), GRat(-7, 180) };
			}
			jobs.push_back(j);
		}
	// ---- Part 2c: all S values together ----
	// variant 0: [zeta3, pi^3, S(1..), S^-] (validation: finds zeta3 + 2 S(1) = 7 pi^3/180); 1: same without S(1); 2: without zeta3 (relations among S values and pi^3)
	for (int variant = 0; variant < 3; ++variant)
	{
		const bool withZeta = variant != 2, withS1 = variant != 1;
		LcmJob j;
		j.part = "P2c";
		j.name = std::string(withZeta ? "[zeta3, pi^3" : "[pi^3") + (withS1 ? ", S(1..maxD)" : ", S(2..maxD)") + ", S^-(odd)]" + (withZeta ? "" : " (no zeta3)");
		j.nTarget = withZeta ? 1 : 0;
		if (withZeta) j.colNames.push_back("zeta3");
		j.colNames.push_back("pi^3");
		for (int d = withS1 ? 1 : 2; d <= maxD; ++d) j.colNames.push_back("S(" + std::to_string(d) + ")");
		for (int d = 3; d <= maxD; d += 4) j.colNames.push_back("S^-(" + std::to_string(d) + ")");
		j.gen = [withZeta, withS1, maxD](int& sgn)
		{
			sgn = 0;
			std::vector<mpreal> v;
			if (withZeta) v.push_back(mpfr::zeta(mpreal(3)));
			v.push_back(mpfr::pow(mpfr::const_pi(), 3));
			for (int d = withS1 ? 1 : 2; d <= maxD; ++d) v.push_back(lcmS(mpfr::sqrt(mpreal(d))));
			for (int d = 3; d <= maxD; d += 4) v.push_back(lcmSm(d));
			return v;
		};
		if (variant == 0)
		{
			j.name += " [VALIDATION: zeta3 + 2 S(1) = 7 pi^3/180]";
			j.expected.assign(j.colNames.size(), GRat(0));
			j.expected[0] = GRat(1); j.expected[1] = GRat(-7, 180); j.expected[2] = GRat(2);
		}
		jobs.push_back(j);
	}

	std::cout << "\n=== jobs: " << jobs.size() << " ===" << std::endl;
	std::map<std::string, int> cntPart, maxNPart;
	for (const auto& j : jobs) { ++cntPart[j.part]; maxNPart[j.part] = std::max<int>(maxNPart[j.part], (int)j.colNames.size()); }
	for (const auto& kv : cntPart) std::cout << "  " << kv.first << ": " << kv.second << " jobs, n up to " << maxNPart[kv.first] << std::endl;
	std::vector<size_t> order(jobs.size());
	for (size_t i = 0; i < order.size(); ++i) order[i] = i;
	std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return jobs[a].colNames.size() > jobs[b].colNames.size(); });

	std::atomic<int> nValRun{ 0 }, nValFail{ 0 }, nReal{ 0 }, nBasis{ 0 }, nSpur{ 0 }, nNone{ 0 };
	std::map<std::string, mpreal> minNb;
	std::mutex outMtx;
	gParallel(order.size(), nThreads, digits, [&](size_t q)
		{
			const LcmJob& jb = jobs[order[q]];
			const auto t0 = std::chrono::steady_clock::now();
			int sgn = 0;
			std::vector<mpreal> v = jb.gen(sgn);
			const PslqResult r = pslq(v);
			const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			std::ostringstream os;
			os << "JOB " << jb.part << " n=" << v.size() << " power10^" << 0.8 * digits / v.size() << " " << jb.name;
			if (sgn) os << " (sign of T: " << (sgn > 0 ? "+" : "-") << ")";
			os << " : " << toString(r.status) << ", iter " << r.iterations << ", " << secs << " s";
			bool pass = false, found = false;
			const bool isVal = !jb.expected.empty();
			if (isVal)
			{
				mpreal res = 0;
				for (size_t i = 0; i < v.size(); ++i) res += jb.expected[i].val() * v[i];
				os << "\n    residual of the expected relation at " << digits << " digits: " << mpfr::abs(res).toString("%.2Re");
			}
			if (r.status != PslqResult::Status::Found)
			{
				os << "\n    no relation with |m|_2 < " << r.normBound.toString("%.3Re");
				std::lock_guard<std::mutex> lk(outMtx);
				auto it = minNb.find(jb.part);
				if (it == minNb.end() || r.normBound < it->second) minNb[jb.part] = r.normBound;
			}
			else
			{
				found = true;
				std::vector<mpreal> v2;
				{
					mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
					int s2;
					v2 = jb.gen(s2);
				}
				mpreal sum = 0;
				for (size_t i = 0; i < v2.size(); ++i) sum += r.relation[i] * v2[i];
				const bool ok = mpfr::abs(sum) < mpfr::pow(mpreal(10), -1.5 * digits);
				mpreal::set_default_prec(mpfr::digits2bits(digits));
				const long m0 = r.relation[0].toLong();
				os << "\n    " << (ok ? "VERIFIED" : "SPURIOUS (not verified at 2x precision)") << " relation, residual@2D " << sum.toString("%.2Re") << ", coefficient of first column " << m0 << ":\n    ";
				for (size_t i = 0; i < v.size(); ++i) if (r.relation[i] != 0) os << " " << r.relation[i].toString("%.0Rf") << "*" << jb.colNames[i];
				if (isVal)
				{
					bool same = false;
					for (const std::vector<GRat>* ex : { &jb.expected, &jb.expectedAlt })
					{
						if (ex->empty() || !ok) continue;
						size_t ref = 0; while (ref < ex->size() && (*ex)[ref].zero()) ++ref;
						const long mr = r.relation[ref].toLong();
						if (ref == ex->size() || mr == 0) continue;
						bool m = true;
						for (size_t i = 0; i < v.size() && m; ++i)
						{
							const GRat a = gRatio((*ex)[i], (*ex)[ref]), b = GRat((gi128)r.relation[i].toLong(), (gi128)mr);
							if (a.n != b.n || a.d != b.d) m = false;
						}
						if (m) same = true;
					}
					pass = same;
					os << "\n    => " << (same ? "PASS (exact expected coefficients)" : "FAIL");
				}
				else if (!ok) ++nSpur;
				else
				{
					bool tgt = jb.nTarget == 0;
					for (int i = 0; i < jb.nTarget; ++i) if (r.relation[i] != 0) tgt = true;
					if (tgt) { ++nReal; os << "\n    *** REAL RELATION " << (jb.nTarget ? "(zeta3 coefficient nonzero)" : "(among S values / pi^3, no zeta3)") << " ***"; }
					else { ++nBasis; os << "\n    (relation among basis columns only, zeta3 coefficient 0)"; }
				}
			}
			if (isVal) { ++nValRun; if (!pass) ++nValFail; }
			else if (!found) ++nNone;
			std::lock_guard<std::mutex> lk(outMtx);
			std::cout << os.str() << std::endl;
		});
	std::cout << "\n===== SUMMARY: validation " << nValRun - nValFail << "/" << nValRun << " PASS; real hits " << nReal << ", basis-only " << nBasis << ", spurious " << nSpur
		<< ", no-relation jobs " << nNone << "; min normBound per part:";
	for (const auto& kv : minNb) std::cout << " " << kv.first << "=" << kv.second.toString("%.3Re");
	std::cout << "; total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s =====" << std::endl;
}


// ============================================================================================================
// Three-level compositions with constants between the levels:
//   u1 = h(zeta3 * a),  u2 = g(u1 * b),  u3 = f(u2 * c),  y = u3 * k   (k not enumerated; absorbed by the tests)
//   T1: polynomial PSLQ on u3 (degree `degree`, max degree only) -> k algebraic
//   T2: PSLQ on (log|u3|, 1, log pi, log gamma, log G, log2, log3, log5, log7) -> k = pi^r e^s gamma^t G^v 2^.. 3^.. 5^.. 7^..
// Env prefix ZETA3_ML3C_: THREADS, COUNT_ONLY, MAXJOBS, SKIP_DONE, DIGITS, PROGRESS, IDENT (1: do not exclude adjacent identical functions), NOVAL
// ============================================================================================================
namespace
{
	const int ML_NF = 12, ML_NA = 5, ML_NC = 19;
	const char* const kMlName[ML_NF] = { "exp", "log", "sin", "cos", "tan", "sinh", "cosh", "tanh", "arctan", "arcsinh", "arcsin", "arccos" };
	const int kMlInv[ML_NF] = { 1, 0, 10, 11, 8, 9, -1, -1, 4, 5, 2, 3 }; // inverse partner within the set (or -1)
	const char* const kMlA[ML_NA] = { "1", "pi", "1/pi", "1/pi^2", "1/pi^3" };
	const char* const kMlC[ML_NC] = { "1", "pi", "1/pi", "pi^2", "1/pi^2", "e", "1/e", "gamma", "G", "log2", "log3", "sqrt2", "sqrt3", "2", "3", "1/2", "1/3", "2/3", "3/2" };
	bool mlCRational(int c) { return c == 0 || c >= 13; }
	bool mlRedundantF(int f) { return f == 0 || (f >= 2 && f <= 7); } // exp, sin, cos, tan, sinh, cosh, tanh

	struct MlSpec { int h, a, g, b, f, c; };
	MlSpec mlDecode(uint32_t id)
	{
		MlSpec s;
		s.c = id % ML_NC; id /= ML_NC;
		s.f = id % ML_NF; id /= ML_NF;
		s.b = id % ML_NC; id /= ML_NC;
		s.g = id % ML_NF; id /= ML_NF;
		s.a = id % ML_NA; id /= ML_NA;
		s.h = id;
		return s;
	}
	uint32_t mlEncode(const MlSpec& s) { return ((((uint32_t)s.h * ML_NA + s.a) * ML_NF + s.g) * ML_NC + s.b) * ML_NF * ML_NC + s.f * ML_NC + s.c; }
	std::string mlName(const MlSpec& s)
	{
		std::string r = std::string(kMlName[s.f]) + "(" + kMlName[s.g] + "(" + kMlName[s.h] + "(zeta3*" + kMlA[s.a] + ")*" + kMlC[s.b] + ")*" + kMlC[s.c] + ")";
		return r;
	}
	// exclusion by the adjacency rules; ident = also exclude adjacent identical functions
	bool mlRuleExcluded(int outer, int inner, int constBetween, bool ident)
	{
		if (ident && outer == inner) return true;
		if (constBetween == 0 && kMlInv[outer] == inner) return true;
		return false;
	}

	struct MlConsts
	{
		mpreal pi, e, gam, G, l2, l3, l5, l7, z3, lpi, lgam, lG;
		mpreal cv[ML_NC], av[ML_NA];
	};
	std::map<int, std::shared_ptr<MlConsts>>& mlConstsMap() { static std::map<int, std::shared_ptr<MlConsts>> m; return m; }
	void mlPrepare(int dg)
	{
		auto& m = mlConstsMap();
		if (m.count(dg)) return;
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(mpfr::digits2bits(dg));
		auto K = std::make_shared<MlConsts>();
		K->pi = mpfr::const_pi();
		K->e = mpfr::exp(mpreal(1));
		K->gam = mpfr::const_euler();
		K->G = mpfr::const_catalan();
		K->l2 = mpfr::log(mpreal(2)); K->l3 = mpfr::log(mpreal(3)); K->l5 = mpfr::log(mpreal(5)); K->l7 = mpfr::log(mpreal(7));
		K->z3 = mpfr::zeta(mpreal(3));
		K->lpi = mpfr::log(K->pi); K->lgam = mpfr::log(K->gam); K->lG = mpfr::log(K->G);
		const mpreal s2 = mpfr::sqrt(mpreal(2)), s3 = mpfr::sqrt(mpreal(3));
		const mpreal one = 1;
		mpreal cv[ML_NC] = { one, K->pi, one / K->pi, K->pi * K->pi, one / (K->pi * K->pi), K->e, one / K->e, K->gam, K->G, K->l2, K->l3, s2, s3,
			mpreal(2), mpreal(3), one / 2, one / 3, mpreal(2) / 3, mpreal(3) / 2 };
		for (int i = 0; i < ML_NC; ++i) K->cv[i] = cv[i];
		K->av[0] = one; K->av[1] = K->pi; K->av[2] = one / K->pi; K->av[3] = one / (K->pi * K->pi); K->av[4] = one / (K->pi * K->pi * K->pi);
		m[dg] = K;
		mpreal::set_default_prec(saved);
	}
	const MlConsts& mlK(int dg) { return *mlConstsMap().at(dg); }

	enum { MLR_OK = 0, MLR_DOM = 1, MLR_RNG = 2, MLR_HUGE = 3 };
	// applies function i at the current default precision
	int mlApply(int i, const mpreal& x, mpreal& out)
	{
		static const double hugeArg = 1e6;
		if (i == 1 && !(x > 0)) return MLR_DOM;                                   // log
		if ((i == 10 || i == 11) && mpfr::abs(x) > 1) return MLR_DOM;             // arcsin, arccos
		if (i == 4 && mpfr::abs(mpfr::cos(x)) < mpreal("1e-10")) return MLR_DOM; // tan pole
		if ((i == 0 || (i >= 2 && i <= 6)) && mpfr::abs(x) > hugeArg) return MLR_HUGE;
		switch (i)
		{
		case 0: out = mpfr::exp(x); break;
		case 1: out = mpfr::log(x); break;
		case 2: out = mpfr::sin(x); break;
		case 3: out = mpfr::cos(x); break;
		case 4: out = mpfr::tan(x); break;
		case 5: out = mpfr::sinh(x); break;
		case 6: out = mpfr::cosh(x); break;
		case 7: out = mpfr::tanh(x); break;
		case 8: out = mpfr::atan(x); break;
		case 9: out = mpfr::asinh(x); break;
		case 10: out = mpfr::asin(x); break;
		default: out = mpfr::acos(x); break;
		}
		if (!mpfr::isfinite(out)) return MLR_DOM;
		const mpreal a = mpfr::abs(out);
		if (a > mpreal("1e30") || a < mpreal("1e-30")) return MLR_RNG;
		return MLR_OK;
	}
	typedef std::function<mpreal(const MlConsts&)> MlZ0;
	// y = u3 at precision dg (default precision is set to it). st = MLR_*
	mpreal mlEval(const MlSpec& s, const MlZ0& z0, int dg, int& st)
	{
		mpreal::set_default_prec(mpfr::digits2bits(dg));
		const MlConsts& K = mlK(dg);
		mpreal u1, u2, u3;
		st = mlApply(s.h, z0(K) * K.av[s.a], u1);
		if (st) return mpreal(0);
		st = mlApply(s.g, u1 * K.cv[s.b], u2);
		if (st) return mpreal(0);
		st = mlApply(s.f, u2 * K.cv[s.c], u3);
		if (st) return mpreal(0);
		return u3;
	}

	struct MlJob
	{
		bool evalFail = false;
		PslqResult r1, r2;
		bool ver1 = false, ver2 = false, basisOnly = false;
		int trueDeg = 0;
		std::string rel1, rel2;
		std::vector<long long> rel2ints;
		double secs1 = 0, secs2 = 0;
	};
	std::vector<mpreal> mlT2Basis(const mpreal& ly, const MlConsts& K)
	{
		return { ly, mpreal(1), K.lpi, K.lgam, K.lG, K.l2, K.l3, K.l5, K.l7 };
	}
	MlJob mlRunG(const std::function<mpreal(int, int&)>& ev, int digits, int degree)
	{
		MlJob jb;
		const auto saved = mpreal::get_default_prec();
		int st;
		const int dg = digits + 60;
		mpreal yw = ev(dg, st);
		if (st) { jb.evalFail = true; mpreal::set_default_prec(saved); return jb; }
		const mpreal y = tepRound(yw, mpfr::digits2bits(digits));
		mpreal ly = mpfr::log(mpfr::abs(yw));
		const mpreal lyr = tepRound(ly, mpfr::digits2bits(digits));
		std::vector<mpreal> x2;
		{
			const MlConsts& K = mlK(dg);
			auto b = mlT2Basis(lyr, K);
			for (auto& v : b) x2.push_back(tepRound(v, mpfr::digits2bits(digits)));
		}
		// T1
		auto yAt = [&](int d) { int s2; mpreal r = ev(d + 60, s2); return tepRound(r, mpfr::digits2bits(d)); };
		const TepJobRes jr = tepRunJob(y, yAt, digits, degree);
		jb.r1 = jr.r; jb.ver1 = jr.verified; jb.trueDeg = jr.trueDeg; jb.rel1 = jr.poly; jb.secs1 = jr.secs;
		// T2
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		const auto t0 = std::chrono::steady_clock::now();
		jb.r2 = pslq(x2);
		jb.secs2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		if (jb.r2.status == PslqResult::Status::Found)
		{
			const auto& rel = jb.r2.relation;
			std::string out;
			const char* nm[9] = { "log|u3|", "1", "log(pi)", "log(gamma)", "log(G)", "log2", "log3", "log5", "log7" };
			for (size_t i = 0; i < rel.size(); ++i)
			{
				const std::string c = rel[i].toString("%.0Rf");
				if (c != "0" && c != "-0") out += (out.empty() ? "" : " + ") + c + "*" + nm[i];
				try { jb.rel2ints.push_back(rel[i].toLong()); } catch (...) { jb.rel2ints.push_back(0); }
			}
			jb.rel2 = out;
			jb.basisOnly = rel[0] == 0;
			// verify at 2*digits
			const int d2 = 2 * digits + 60;
			int s3;
			mpreal y2 = ev(d2, s3);
			if (!s3)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d2));
				const auto b = mlT2Basis(mpfr::log(mpfr::abs(y2)), mlK(d2));
				mpreal v = 0;
				for (size_t i = 0; i < b.size(); ++i) v += rel[i] * b[i];
				jb.ver2 = mpfr::abs(v) < mpfr::pow(mpreal(10), -1.5 * digits);
			}
		}
		mpreal::set_default_prec(saved);
		return jb;
	}
	MlJob mlRun(const MlSpec& s, const MlZ0& z0, int digits, int degree)
	{
		return mlRunG([&](int dg, int& st) { return mlEval(s, z0, dg, st); }, digits, degree);
	}
	// integer polynomial division check: monic p divides r exactly
	bool mlDivisible(const std::vector<mpreal>& relation, const std::vector<long>& p)
	{
		std::vector<long long> r;
		for (const auto& v : relation) r.push_back(v.toLong());
		const int dp = (int)p.size() - 1;
		for (int k = (int)r.size() - 1; k >= dp; --k)
		{
			const long long q = r[k];
			for (int j = 0; j <= dp; ++j) r[k - dp + j] -= q * p[j];
		}
		for (int k = 0; k < dp; ++k) if (r[k] != 0) return false;
		return true;
	}
}

void test_pslq_zeta3_multilevel_const_L3(int digits, int degree)
{
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA3_ML3C_THREADS", 10));
	digits = (int)envInt("ZETA3_ML3C_DIGITS", digits);
	const bool countOnly = envInt("ZETA3_ML3C_COUNT_ONLY", 0) != 0, ident = envInt("ZETA3_ML3C_IDENT", 0) != 0, noVal = envInt("ZETA3_ML3C_NOVAL", 0) != 0;
	const long maxJobs = envInt("ZETA3_ML3C_MAXJOBS", -1), skipDone = envInt("ZETA3_ML3C_SKIP_DONE", 0), progEvery = envInt("ZETA3_ML3C_PROGRESS", 50000);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_multilevel_const_L3_" << digits << "digits.txt" << std::endl;
	std::cout << "u1 = h(zeta3*a), u2 = g(u1*b), u3 = f(u2*c); T1: polynomial PSLQ degree " << degree << " (n=" << degree + 1 << "), T2: log-basis n=9; digits " << digits
		<< ", threads " << nThreads << ", identical-adjacent " << (ident ? "kept" : "excluded") << " (ZETA3_ML3C_IDENT)" << std::endl;
	std::cout << "PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
	const int P1 = 80;
	for (int dg : { P1, digits + 60, digits + 120, 2 * digits + 60 }) mlPrepare(dg);
	mpreal::set_default_prec(savedPrec);

	// ---------------- enumeration + phase 1 (80 digits): rules, domain, range ----------------
	enum { C_RAW, C_BC1, C_RULE, C_REDUND, C_DOM, C_HUGE, C_RNG, C_DUP, C_UNSTABLE, C_NEAR, C_ILL, C_N };
	std::atomic<long long> cnt[C_N];
	for (auto& c : cnt) c = 0;
	std::atomic<long long> invHG{ 0 }, invGF{ 0 };
	const size_t nTasks = (size_t)ML_NF * ML_NA * ML_NF * ML_NC;
	struct TaskRes { std::vector<uint32_t> ids; std::vector<mpreal> fold; };
	std::vector<TaskRes> tres(nTasks);
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t task; (task = next++) < nTasks;)
					{
						size_t q = task;
						MlSpec s;
						s.b = q % ML_NC; q /= ML_NC;
						s.g = q % ML_NF; q /= ML_NF;
						s.a = q % ML_NA; q /= ML_NA;
						s.h = (int)q;
						mpreal::set_default_prec(mpfr::digits2bits(P1));
						const MlConsts& K = mlK(P1);
						mpreal u1, u2;
						int st1 = mlApply(s.h, K.z3 * K.av[s.a], u1), st2 = 0;
						if (!st1) st2 = mlApply(s.g, u1 * K.cv[s.b], u2);
						const bool hgRule = mlRuleExcluded(s.g, s.h, s.b, !ident);
						if (!hgRule && s.b != 0 && kMlInv[s.g] == s.h) ++invHG;
						TaskRes& tr = tres[task];
						for (int f = 0; f < ML_NF; ++f)
							for (int c = 0; c < ML_NC; ++c)
							{
								++cnt[C_RAW];
								if (s.b == 0 && c == 0) { ++cnt[C_BC1]; continue; }
								if (hgRule || mlRuleExcluded(f, s.g, c, !ident)) { ++cnt[C_RULE]; continue; }
								if (mlRedundantF(f) && mlCRational(c) && c != 0) { ++cnt[C_REDUND]; continue; }
								if (c != 0 && kMlInv[f] == s.g) ++invGF;
								int st = st1 ? st1 : st2;
								mpreal u3;
								if (!st) st = mlApply(f, u2 * K.cv[c], u3);
								if (st) { ++cnt[st == MLR_DOM ? C_DOM : st == MLR_HUGE ? C_HUGE : C_RNG]; continue; }
								mpreal a = mpfr::abs(u3);
								tr.ids.push_back(mlEncode({ s.h, s.a, s.g, s.b, f, c }));
								tr.fold.push_back(a > 1 ? 1 / a : a);
							}
					}
				});
		for (auto& t : th) t.join();
	}
	std::vector<uint32_t> ids;
	std::vector<mpreal> fold;
	for (auto& tr : tres) { ids.insert(ids.end(), tr.ids.begin(), tr.ids.end()); fold.insert(fold.end(), tr.fold.begin(), tr.fold.end()); }
	{ std::vector<TaskRes>().swap(tres); }
	const size_t nPhase1 = ids.size();
	// ---------------- numerical dedup (|u3| or 1/|u3| equal to 60 digits; keeps the lowest index) ----------------
	std::vector<char> alive(ids.size(), 1);
	{
		mpreal::set_default_prec(mpfr::digits2bits(P1));
		std::vector<size_t> ord(ids.size());
		std::iota(ord.begin(), ord.end(), 0);
		std::sort(ord.begin(), ord.end(), [&](size_t p, size_t q) { return fold[p] < fold[q] || (fold[p] == fold[q] && p < q); });
		const mpreal tol = mpfr::pow(mpreal(10), -60);
		size_t g = 0;
		while (g < ord.size())
		{
			size_t e = g + 1;
			while (e < ord.size() && mpfr::abs(fold[ord[e]] - fold[ord[e - 1]]) < tol * fold[ord[e]]) ++e;
			if (e - g > 1)
			{
				size_t keep = ord[g];
				for (size_t k = g; k < e; ++k) keep = std::min(keep, ord[k]);
				for (size_t k = g; k < e; ++k) if (ord[k] != keep) { alive[ord[k]] = 0; ++cnt[C_DUP]; }
			}
			g = e;
		}
		std::vector<mpreal>().swap(fold);
	}
	std::vector<uint32_t> cand;
	for (size_t i = 0; i < ids.size(); ++i) if (alive[i]) cand.push_back(ids[i]);
	std::sort(cand.begin(), cand.end());
	// ---------------- phase 2: stability at digits+60 / digits+120, near-integer / ill-conditioned ----------------
	std::vector<char> keep(cand.size(), 0);
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		const MlZ0 zz = [](const MlConsts& K) { return K.z3; };
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t i; (i = next++) < cand.size();)
					{
						const MlSpec s = mlDecode(cand[i]);
						int sa, sb;
						mpreal ya = mlEval(s, zz, digits + 60, sa);
						mpreal yb = mlEval(s, zz, digits + 120, sb);
						if (sa || sb) { ++cnt[C_UNSTABLE]; continue; }
						mpreal::set_default_prec(mpfr::digits2bits(digits + 120));
						if (!(mpfr::abs(ya - yb) < mpfr::abs(yb) * mpfr::pow(mpreal(10), -digits))) { ++cnt[C_UNSTABLE]; continue; }
						mpreal y = tepRound(yb, mpfr::digits2bits(digits));
						const double ld = tepLogDistInt(y);
						if (ld < -0.5 * digits) { ++cnt[C_NEAR]; continue; }
						if (ld < -0.4 * digits / degree) { ++cnt[C_ILL]; continue; }
						keep[i] = 1;
					}
				});
		for (auto& t : th) t.join();
	}
	std::vector<uint32_t> finalIds;
	for (size_t i = 0; i < cand.size(); ++i) if (keep[i]) finalIds.push_back(cand[i]);
	{ std::vector<uint32_t>().swap(ids); }
	std::cout << "FILTER COUNTS (raw = 12*5*12*19*12*19): raw " << cnt[C_RAW] << "; b=c=1 skipped " << cnt[C_BC1] << "; adjacency rule (identical, or inverse with const 1) " << cnt[C_RULE]
		<< "; redundant rational c for exp/trig/hyp f " << cnt[C_REDUND] << "; domain/nan " << cnt[C_DOM] << "; huge argument (|arg|>1e6 for exp/sin/cos/tan/sinh/cosh) " << cnt[C_HUGE]
		<< "; range (|stage value| >1e30 or <1e-30) " << cnt[C_RNG] << "; numeric duplicates (60 digits, +-u3, 1/u3) " << cnt[C_DUP]
		<< "; unstable (digits+60 vs digits+120 disagree) " << cnt[C_UNSTABLE] << "; near-integer " << cnt[C_NEAR] << "; ill-conditioned (dist to integer < 10^(-0.4 digits/degree)) " << cnt[C_ILL]
		<< "; after phase 1 " << nPhase1 << std::endl;
	std::cout << "ENUMERATION CHECK: inverse-adjacent pairs enumerated with constant != 1: (h,g,b) triples " << invHG << " (each x 12*19 leaves), (f,g) " << invGF
		<< "; rule check: f=sin,g=arcsin,c=pi excluded? " << (mlRuleExcluded(2, 10, 1, !ident) ? "YES (BUG)" : "no (enumerated)") << ", f=sin,g=arcsin,c=1 excluded? " << (mlRuleExcluded(2, 10, 0, !ident) ? "yes" : "NO (BUG)") << std::endl;
	std::cout << "TOTAL TARGET COUNT = " << finalIds.size() << "  (elapsed " << elapsed() << " s)" << std::endl;

	// ---------------- validation ----------------
	if (!countOnly && !noVal)
	{
		struct Val { std::string name; MlSpec s; MlZ0 z0; bool t1; std::vector<long> poly; std::vector<long long> expect2; bool pass = false; std::string msg; };
		std::vector<Val> vals;
		auto fidx = [](const char* n) { for (int i = 0; i < ML_NF; ++i) if (std::string(n) == kMlName[i]) return i; return -1; };
		auto cidx = [](const char* n) { for (int i = 0; i < ML_NC; ++i) if (std::string(n) == kMlC[i]) return i; return -1; };
		auto aidx = [](const char* n) { for (int i = 0; i < ML_NA; ++i) if (std::string(n) == kMlA[i]) return i; return -1; };
		auto mk = [&](const char* h, const char* a, const char* g, const char* b, const char* f, const char* c) { return MlSpec{ fidx(h), aidx(a), fidx(g), cidx(b), fidx(f), cidx(c) }; };
		// V1: sin / log / arctan, alpha = 2^(1/5)-1 (root of (t+1)^5-2)
		{
			Val v; v.name = "V1 (T1) f=sin c=gamma, g=log b=pi^2, h=arctan a=1/pi, u3 = 2^(1/5)-1 (deg 5)"; v.t1 = true;
			v.s = mk("arctan", "1/pi", "log", "pi^2", "sin", "gamma");
			v.poly = { -1, 5, 10, 10, 5, 1 };
			const MlSpec s = v.s;
			v.z0 = [s](const MlConsts& K) { mpreal al = tepPolyRoot({ -1, 5, 10, 10, 5, 1 }, mpreal("0.15"));
				mpreal u1 = mpfr::exp(mpfr::asin(al) / K.cv[s.c]) / K.cv[s.b]; return mpfr::tan(u1) / K.av[s.a]; };
			vals.push_back(v);
		}
		// V2: inverse-adjacent pair with c != 1: f=arcsinh c=2/3 after g=sinh; alpha = 2^(1/7) (t^7-2)
		{
			Val v; v.name = "V2 (T1) f=arcsinh c=2/3, g=sinh b=e (inverse-adjacent, c!=1), h=tanh a=1/pi, u3 = 2^(1/7) (deg 7)"; v.t1 = true;
			v.s = mk("tanh", "1/pi", "sinh", "e", "arcsinh", "2/3");
			v.poly = { -2, 0, 0, 0, 0, 0, 0, 1 };
			const MlSpec s = v.s;
			v.z0 = [s](const MlConsts& K) { mpreal al = tepPolyRoot({ -2, 0, 0, 0, 0, 0, 0, 1 }, mpreal("1.1"));
				mpreal u2 = mpfr::sinh(al) / K.cv[s.c]; mpreal w = mpfr::asinh(u2); return mpfr::atanh(w / K.cv[s.b]) / K.av[s.a]; };
			vals.push_back(v);
		}
		// V3: T2, u3 = sqrt5 pi^-1 e^(2/3) gamma ; f=arctan c=pi, g=sinh b=G, h=cos a=1
		{
			Val v; v.name = "V3 (T2) f=arctan c=pi, g=sinh b=G, h=cos a=1, u3 = 5^(1/2) pi^-1 e^(2/3) gamma"; v.t1 = false;
			v.s = mk("cos", "1", "sinh", "G", "arctan", "pi");
			v.expect2 = { 6, -4, 6, -6, 0, 0, 0, -3, 0 };
			const MlSpec s = v.s;
			v.z0 = [s](const MlConsts& K) { mpreal u3 = mpfr::sqrt(mpreal(5)) / K.pi * mpfr::exp(mpreal(2) / 3) * K.gam;
				mpreal u2 = mpfr::tan(u3) / K.cv[s.c]; mpreal u1 = mpfr::asinh(u2) / K.cv[s.b]; return mpfr::acos(u1) / K.av[s.a]; };
			vals.push_back(v);
		}
		// V4: T2, u3 = 7 G^2/pi ; f=cosh c=log3, g=sinh b=G, h=exp a=1/pi
		{
			Val v; v.name = "V4 (T2) f=cosh c=log3, g=sinh b=G, h=exp a=1/pi, u3 = 7 G^2 / pi"; v.t1 = false;
			v.s = mk("exp", "1/pi", "sinh", "G", "cosh", "log3");
			v.expect2 = { 1, 0, 1, 0, -2, 0, 0, 0, -1 };
			const MlSpec s = v.s;
			v.z0 = [s](const MlConsts& K) { mpreal u3 = 7 * K.G * K.G / K.pi;
				mpreal u2 = mpfr::acosh(u3) / K.cv[s.c]; mpreal u1 = mpfr::asinh(u2) / K.cv[s.b]; return mpfr::log(u1) / K.av[s.a]; };
			vals.push_back(v);
		}
		std::cout << "--- validation (planted z0 replaces zeta3; same pipeline at " << digits << " digits) ---" << std::endl;
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < std::min<unsigned>(nThreads, (unsigned)vals.size()); ++t)
			th.emplace_back([&]()
				{
					for (size_t i; (i = next++) < vals.size();)
					{
						Val& v = vals[i];
						const MlJob jb = mlRun(v.s, v.z0, digits, degree);
						bool ok = false;
						std::ostringstream os;
						if (jb.evalFail) os << "evaluation failed (domain/range)";
						else if (v.t1)
						{
							ok = jb.r1.status == PslqResult::Status::Found && jb.ver1 && mlDivisible(jb.r1.relation, v.poly);
							os << toString(jb.r1.status) << ", verified " << jb.ver1 << ", true degree " << jb.trueDeg << ", " << jb.secs1 << " s; relation: " << jb.rel1;
						}
						else
						{
							bool match = jb.r2.status == PslqResult::Status::Found && jb.rel2ints.size() == v.expect2.size();
							if (match)
							{
								long long sgn = 0;
								for (size_t k = 0; k < v.expect2.size() && match; ++k)
								{
									if (v.expect2[k] == 0) { match = jb.rel2ints[k] == 0; continue; }
									const long long q = jb.rel2ints[k] * (v.expect2[k] > 0 ? 1 : -1);
									const long long sg = (jb.rel2ints[k] > 0) == (v.expect2[k] > 0) ? 1 : -1;
									(void)q;
									if (jb.rel2ints[k] != sg * v.expect2[k] || (sgn != 0 && sgn != sg)) match = false;
									sgn = sg;
								}
							}
							ok = match && jb.ver2;
							os << toString(jb.r2.status) << ", verified " << jb.ver2 << ", " << jb.secs2 << " s; relation: " << jb.rel2;
						}
						v.pass = ok;
						v.msg = std::string(ok ? "PASS " : "FAIL ") + v.name + " : " + os.str();
					}
				});
		for (auto& t : th) t.join();
		int nfail = 0;
		for (auto& v : vals) { std::cout << v.msg << std::endl; nfail += !v.pass; }
		std::cout << "validation: " << (nfail == 0 ? "all PASS" : "SOME FAIL") << std::endl;
		if (nfail) { std::cout << "ABORT: validation failed" << std::endl; mpreal::set_default_prec(savedPrec); return; }
	}
	if (countOnly) { std::cout << "COUNT_ONLY: done, elapsed " << elapsed() << " s" << std::endl; mpreal::set_default_prec(savedPrec); return; }

	// ---------------- main run ----------------
	size_t lo = (size_t)std::min<long>(skipDone, (long)finalIds.size());
	size_t hi = finalIds.size();
	if (maxJobs >= 0) hi = std::min(hi, lo + (size_t)maxJobs);
	std::cout << "RUN: targets " << lo << ".." << hi << " of " << finalIds.size() << " (SKIP_DONE=" << skipDone << ", MAXJOBS=" << maxJobs << ")" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nHit = 0, nFail = 0, nFound1 = 0, nFound2 = 0;
	mpreal minNb1, minNb2;
	bool have1 = false, have2 = false;
	std::atomic<long long> done{ 0 };
	const MlZ0 zz = [](const MlConsts& K) { return K.z3; };
	{
		std::atomic<size_t> next{ lo };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t i; (i = next++) < hi;)
					{
						const MlSpec s = mlDecode(finalIds[i]);
						const MlJob jb = mlRun(s, zz, digits, degree);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						if (jb.evalFail) { ++nFail; }
						else
						{
							if (jb.r1.status == PslqResult::Status::Found)
							{
								++nFound1; ++nHit;
								(jb.ver1 ? nReal : nSpur) += 1;
								std::cout << "HIT T1 [" << (jb.ver1 ? "REAL" : "SPURIOUS") << "] target #" << i << " " << mlName(s) << " (f=" << kMlName[s.f] << ", g=" << kMlName[s.g] << ", h=" << kMlName[s.h]
									<< ", a=" << kMlA[s.a] << ", b=" << kMlC[s.b] << ", c=" << kMlC[s.c] << "): polynomial in u3 (true degree " << jb.trueDeg << "): " << jb.rel1 << std::endl;
							}
							else if (!have1 || jb.r1.normBound < minNb1) { minNb1 = jb.r1.normBound; have1 = true; }
							if (jb.r2.status == PslqResult::Status::Found)
							{
								++nFound2; ++nHit;
								if (jb.basisOnly) ++nBasis; else (jb.ver2 ? nReal : nSpur) += 1;
								std::cout << "HIT T2 [" << (jb.basisOnly ? "BASIS-ONLY" : jb.ver2 ? "REAL" : "SPURIOUS") << (jb.ver2 ? ", verified" : ", not verified") << "] target #" << i << " " << mlName(s)
									<< " (f=" << kMlName[s.f] << ", g=" << kMlName[s.g] << ", h=" << kMlName[s.h] << ", a=" << kMlA[s.a] << ", b=" << kMlC[s.b] << ", c=" << kMlC[s.c] << "): " << jb.rel2 << " = 0" << std::endl;
							}
							else if (!have2 || jb.r2.normBound < minNb2) { minNb2 = jb.r2.normBound; have2 = true; }
						}
						const long long d = ++done;
						if (progEvery > 0 && d % progEvery == 0)
							std::cout << "PROGRESS " << d << "/" << (hi - lo) << " done, hits " << nHit << ", min normBound T1 " << (have1 ? minNb1.toString("%.3Re") : "-") << " T2 " << (have2 ? minNb2.toString("%.3Re") : "-")
								<< ", elapsed " << elapsed() << " s" << std::endl;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== SUMMARY: targets run " << done << " of " << finalIds.size() << ", T1 found " << nFound1 << ", T2 found " << nFound2 << ", REAL hits " << nReal << ", spurious " << nSpur << ", basis-only " << nBasis
		<< ", eval failures " << nFail << "; min normBound T1 " << (have1 ? minNb1.toString("%.3Re") : "-") << " T2 " << (have2 ? minNb2.toString("%.3Re") : "-")
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// Lambert series at CM points for odd weights s (3, 5, 7):
//   S_s(d) = sum 1/(n^s (exp(2 pi sqrt d n) - 1)),  S_s^-(d) = sum 1/(n^s ((-1)^n exp(pi sqrt d n) - 1))  (odd points; d = 1 and d = 3 mod 4).
// With F(x) = sum_n n^-s x^n/(1-x^n):  S_s(d) = F(e^{-2 pi sqrt d}),  S_s^-(d) = F(-e^{-pi sqrt d}),
//   F(-x) = -F(x) + (2 + 2^(1-s)) F(x^2) - 2^(1-s) F(x^4)   (derived from 1/(1+y) = 1/(1-y) - 2y/(1-y^2)),
// i.e. S_s^-(d) = -S_s(d/4) + (2 + 2^(1-s)) S_s(d) - 2^(1-s) S_s(4d).
// Part 1: multiplicative (Gamma basis + pi sqrt d); Part 2b: zeta(s) vs S_s(d), pi^s over Q(sqrt d);
// Part 2c: linear PSLQ on [zeta(s), pi^s, S_s(1..maxD), S_s^-] with PEELING (found relation -> remove a pivot S column -> repeat).
// ============================================================================
namespace
{
	mpreal lcmSumW(const mpreal& c, bool alt, int s)
	{
		const long bits = (long)mpreal::get_default_prec();
		const long N = (long)((bits + 20) * 0.6931471805599453 / c.toDouble()) + 2;
		mpreal sum = 0;
		for (long n = N; n >= 1; --n)
		{
			mpreal e = mpfr::exp(c * n);
			if (alt && (n & 1)) e = -e;
			mpreal ns = 1;
			for (int i = 0; i < s; ++i) ns *= n;
			sum += 1 / (ns * (e - 1));
		}
		return sum;
	}
	mpreal lcmSW(const mpreal& r, int s) { return lcmSumW(2 * mpfr::const_pi() * r, false, s); }
	mpreal lcmSmW(int d, int s) { return lcmSumW(mpfr::const_pi() * mpfr::sqrt(mpreal(d)), true, s); }

	// rank over F_p (p = 2^61 - 1) of rational row vectors (generic rank = rank over Q with overwhelming probability)
	int lcmRankModP(const std::vector<std::vector<GRat>>& rows)
	{
		typedef unsigned long long u64;
		const u64 P = 2305843009213693951ULL;
		auto mulm = [&](u64 a, u64 b) { return (u64)((unsigned __int128)a * b % P); };
		auto powm = [&](u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; };
		auto red = [&](gi128 x) { x %= (gi128)P; if (x < 0) x += (gi128)P; return (u64)x; };
		std::vector<std::vector<u64>> m;
		for (const auto& row : rows)
		{
			std::vector<u64> r;
			for (const auto& g : row) r.push_back(mulm(red(g.n), powm(red(g.d), P - 2)));
			m.push_back(r);
		}
		int rank = 0;
		const size_t nc = rows.empty() ? 0 : rows[0].size();
		for (size_t c = 0; c < nc && rank < (int)m.size(); ++c)
		{
			int piv = -1;
			for (int i = rank; i < (int)m.size(); ++i) if (m[i][c]) { piv = i; break; }
			if (piv < 0) continue;
			std::swap(m[piv], m[rank]);
			const u64 inv = powm(m[rank][c], P - 2);
			for (int i = rank + 1; i < (int)m.size(); ++i)
				if (m[i][c])
				{
					const u64 f = mulm(m[i][c], inv);
					for (size_t k = c; k < nc; ++k) m[i][k] = (m[i][k] + P - mulm(f, m[rank][k])) % P;
				}
			++rank;
		}
		return rank;
	}

	struct LcmWJob
	{
		int s = 3;
		std::string part, name;
		std::vector<std::string> colNames;
		std::function<std::vector<mpreal>(int&)> gen;
		std::vector<GRat> expected;
		std::string known; // non-empty: a verified relation with nonzero zeta coefficient is a KNOWN relation, with this description
		int nTarget = 1;
	};
	struct LcmWStat
	{
		int valRun = 0, valFail = 0, known = 0, fresh = 0, basis = 0, spur = 0, none = 0;
		std::map<std::string, mpreal> minNb;
		std::map<std::string, int> relCount;
	};
}

void test_pslq_zeta_lambert_cm_weights(int digits, int maxD, int gammaMaxN, std::vector<int> weights)
{
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	auto envInt = [](const char* n, int d) { const char* e = std::getenv(n); return e ? std::atoi(e) : d; };
	digits = envInt("ZETA3_LCM_DIGITS", digits);
	const unsigned nThreads = (unsigned)std::max(1, envInt("ZETA3_LCM_THREADS", 10));
	const int gd = std::min(digits, envInt("ZETA_GAMMA_GREEDY_DIGITS", 800));
	const int maxPeel = envInt("ZETA3_LCM_MAXPEEL", 15);
	const auto tStart = std::chrono::steady_clock::now();
	mpreal::set_default_prec(mpfr::digits2bits(digits));
	std::cout.precision(30);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_lambert_cm_weights_" << digits << "digits.txt" << std::endl;
	std::cout << "PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
	int maxPrime = 23;
	for (int p = 2; p <= maxD; ++p) { bool pr = true; for (int q = 2; q * q <= p && pr; ++q) pr = p % q != 0; if (pr) maxPrime = std::max(maxPrime, p); }
	std::cout << "digits " << digits << ", maxD " << maxD << ", gammaMaxN " << gammaMaxN << ", maxPrime " << maxPrime << ", greedy digits " << gd << ", threads " << nThreads << ", weights:";
	for (int w : weights) std::cout << " " << w;
	std::cout << ", max peeled relations per chain " << maxPeel << std::endl;

	GammaBasisCtx ctx;
	gBuildBasis(ctx, maxPrime, gammaMaxN, gd, nThreads, tStart);
	std::vector<GCol>& cols = ctx.cols; std::map<std::string, int>& byName = ctx.byName; std::vector<int> kept;
	for (int c : ctx.kept) if (cols[c].level <= gammaMaxN) kept.push_back(c);
	std::cout << "\nKEPT columns (" << kept.size() << "):";
	for (int c : kept) std::cout << " " << cols[c].name;
	std::cout << std::endl;
	std::map<int, GExpr> memo;
	std::vector<std::string> baseNames;
	for (int c : kept) baseNames.push_back(cols[c].name);
	std::vector<int> oddDs; // odd points: d = 1 (tau = (1+i)/2) and d = 3 mod 4
	for (int d = 1; d <= maxD; ++d) if (d == 1 || d % 4 == 3) oddDs.push_back(d);

	auto expectedFromItems = [&](const std::vector<std::pair<std::string, GRat>>& items)
	{
		GExpr ex;
		for (const auto& it : items)
			for (const auto& kv : gExpand(cols, byName.at(it.first), memo)) { auto& sl = ex[kv.first]; sl = sl + kv.second * it.second; }
		std::vector<GRat> r(kept.size() + 2);
		r[0] = GRat(1);
		for (size_t i = 0; i < kept.size(); ++i) { auto it = ex.find(kept[i]); if (it != ex.end()) r[i + 1] = -it->second; }
		return r;
	};
	auto part1Names = [&](int d)
	{
		std::vector<std::string> nm = { "logT" };
		nm.insert(nm.end(), baseNames.begin(), baseNames.end());
		nm.push_back("pi*sqrt(" + std::to_string(d) + ")");
		return nm;
	};
	// Ramanujan d=1 constant c_s in zeta(s) + 2 S_s(1) = c_s pi^s (s = 3 mod 4)
	auto ramCoef = [](int s) { return s == 3 ? GRat(7, 180) : s == 7 ? GRat(19, 56700) : GRat(0); };

	std::vector<LcmWJob> jobs;
	for (int s : weights)
	{
		const std::string ps = "s" + std::to_string(s) + ":";
		const std::string zs = "zeta" + std::to_string(s), pis = "pi^" + std::to_string(s);
		// ---- Part 1 ----
		for (int pass = 0; pass < 2; ++pass)
			for (int d = 1; d <= maxD; ++d)
			{
				const bool odd = pass == 1;
				if (odd && !(d == 1 || d % 4 == 3)) continue;
				for (int kind = 0; kind < 2; ++kind)
				{
					LcmWJob j;
					j.s = s; j.part = ps + "P1";
					j.name = std::string(kind == 0 ? "log|S" : "log|" + zs + "+2S") + std::to_string(s) + (odd ? "^-" : "") + "(" + std::to_string(d) + ")|";
					if (kind == 0) j.name = "log|S_" + std::to_string(s) + (odd ? "^-" : "") + "(" + std::to_string(d) + ")|";
					else j.name = "log|" + zs + "+2S_" + std::to_string(s) + (odd ? "^-" : "") + "(" + std::to_string(d) + ")|";
					j.colNames = part1Names(d);
					j.gen = [&cols, kept, kind, d, odd, s](int& sgn)
					{
						const mpreal S = odd ? lcmSmW(d, s) : lcmSW(mpfr::sqrt(mpreal(d)), s);
						const mpreal T = kind == 0 ? S : mpfr::zeta(mpreal(s)) + 2 * S;
						sgn = T < 0 ? -1 : 1;
						std::vector<mpreal> v;
						v.push_back(mpfr::log(mpfr::abs(T)));
						for (int c : kept) v.push_back(cols[c].val());
						v.push_back(mpfr::const_pi() * mpfr::sqrt(mpreal(d)));
						return v;
					};
					if (!odd && d == 1 && kind == 1 && s == 3)
					{
						j.name += " [VALIDATION: = 7 pi^3/180]";
						j.expected = expectedFromItems({ { "pi", GRat(3) }, { "p2", GRat(-2) }, { "p3", GRat(-2) }, { "p5", GRat(-1) }, { "p7", GRat(1) } });
					}
					if (!odd && d == 1 && kind == 1 && s == 7)
					{
						j.name += " [VALIDATION: = 19 pi^7/56700]";
						j.expected = expectedFromItems({ { "pi", GRat(7) }, { "p19", GRat(1) }, { "p2", GRat(-2) }, { "p3", GRat(-4) }, { "p5", GRat(-2) }, { "p7", GRat(-1) } });
					}
					if (odd && d == 3 && kind == 1 && s == 3) j.known = "known (rho point): zeta3 + 2S^-(3) = pi^3/(15 sqrt3)";
					jobs.push_back(j);
				}
			}
		{
			LcmWJob j;
			j.s = s; j.part = ps + "P1";
			j.name = "[VALIDATION] lemniscate constant Gamma(1/4)^2/(2 sqrt(2 pi))";
			j.colNames = part1Names(1);
			const std::vector<std::pair<std::string, GRat>> items = { { "Gamma(1/4)", GRat(2) }, { "p2", GRat(-3, 2) }, { "pi", GRat(-1, 2) } };
			j.expected = expectedFromItems(items);
			j.gen = [&cols, kept, &byName, items](int& sgn)
			{
				sgn = 1;
				mpreal L = 0;
				for (const auto& it : items) L += it.second.val() * cols[byName.at(it.first)].val();
				std::vector<mpreal> v;
				v.push_back(L);
				for (int c : kept) v.push_back(cols[c].val());
				v.push_back(mpfr::const_pi());
				return v;
			};
			jobs.push_back(j);
		}
		// ---- Part 2b ----
		for (int pass = 0; pass < 2; ++pass)
			for (int d = 1; d <= maxD; ++d)
			{
				const bool odd = pass == 1;
				if (odd && !(d == 1 || d % 4 == 3)) continue;
				int r = 0; while ((r + 1) * (r + 1) <= d) ++r;
				const bool sq = r * r == d;
				LcmWJob j;
				j.s = s; j.part = ps + "P2b";
				j.name = zs + " vs S_" + std::to_string(s) + (odd ? "^-" : "") + "(" + std::to_string(d) + "), " + pis + " over Q" + (sq ? "" : "(sqrt d)");
				if (sq) j.colNames = { zs, "S", pis };
				else j.colNames = { zs, zs + "*sqrt(d)", "S", "S*sqrt(d)", pis, pis + "*sqrt(d)" };
				j.nTarget = sq ? 1 : 2;
				j.gen = [d, odd, sq, s](int& sgn)
				{
					sgn = 0;
					const mpreal sd = mpfr::sqrt(mpreal(d)), z = mpfr::zeta(mpreal(s)), p3 = mpfr::pow(mpfr::const_pi(), mpreal(s));
					const mpreal S = odd ? lcmSmW(d, s) : lcmSW(sd, s);
					if (sq) return std::vector<mpreal>{ z, S, p3 };
					return std::vector<mpreal>{ z, z * sd, S, S * sd, p3, p3 * sd };
				};
				if (!odd && d == 1 && s % 4 == 3)
				{
					j.name += " [VALIDATION: " + zs + " + 2 S(1) = c pi^s]";
					j.expected = { GRat(1), GRat(2), -ramCoef(s) };
				}
				if (odd && d == 3 && s == 3) j.known = "known (rho point)";
				jobs.push_back(j);
			}
	}

	// ---- Part 2c peeling chains ----
	std::mutex outMtx;
	std::map<int, LcmWStat> stats;
	for (int s : weights) stats[s];
	struct ChainTask { int s; bool withZeta; };
	std::vector<ChainTask> chains;
	for (int s : weights) { chains.push_back({ s, true }); chains.push_back({ s, false }); }

	auto runChain = [&](const ChainTask& ct)
	{
		const int s = ct.s;
		const std::string ps = "s" + std::to_string(s) + ":P2c";
		struct CI { std::string name; int type; int d; }; // type 0 zeta, 1 pi^s, 2 S, 3 S^-
		std::vector<CI> ci;
		if (ct.withZeta) ci.push_back({ "zeta" + std::to_string(s), 0, 0 });
		ci.push_back({ "pi^" + std::to_string(s), 1, 0 });
		for (int d = 1; d <= maxD; ++d) ci.push_back({ "S(" + std::to_string(d) + ")", 2, d });
		for (int d : oddDs) ci.push_back({ "S^-(" + std::to_string(d) + ")", 3, d });
		const std::string tag = "JOB " + ps + (ct.withZeta ? " [zeta, pi^s, S, S^-] " : " [pi^s, S, S^-] (no zeta) ");
		auto genAll = [&]()
		{
			std::vector<mpreal> v;
			for (const auto& c : ci)
				v.push_back(c.type == 0 ? mpfr::zeta(mpreal(s)) : c.type == 1 ? mpfr::pow(mpfr::const_pi(), mpreal(s)) : c.type == 2 ? lcmSW(mpfr::sqrt(mpreal(c.d)), s) : lcmSmW(c.d, s));
			return v;
		};
		auto idxOf = [&](int type, int d) { for (size_t i = 0; i < ci.size(); ++i) if (ci[i].type == type && ci[i].d == d) return (int)i; return -1; };
		// known relations (full column space)
		std::vector<std::vector<GRat>> knownRels;
		std::vector<std::string> knownNames;
		if (ct.withZeta)
		{
			if (s % 4 == 3)
			{
				std::vector<GRat> k(ci.size());
				k[idxOf(0, 0)] = GRat(1); k[idxOf(1, 0)] = -ramCoef(s); k[idxOf(2, 1)] = GRat(2);
				knownRels.push_back(k); knownNames.push_back("Ramanujan d=1: zeta + 2 S(1) = c pi^s");
			}
			if (s == 5)
			{
				std::vector<GRat> k(ci.size());
				k[idxOf(0, 0)] = GRat(1); k[idxOf(1, 0)] = GRat(-1, 294); k[idxOf(2, 1)] = GRat(74, 35); k[idxOf(2, 4)] = GRat(-4, 35);
				knownRels.push_back(k); knownNames.push_back("Plouffe: zeta5 = pi^5/294 - (74/35) S(1) + (4/35) S(4)");
			}
		}
		std::vector<mpreal> v1 = genAll(), v2;
		{
			std::ostringstream os;
			for (size_t k = 0; k < knownRels.size(); ++k)
			{
				mpreal res = 0;
				for (size_t i = 0; i < ci.size(); ++i) res += knownRels[k][i].val() * v1[i];
				os << tag << "known relation '" << knownNames[k] << "' residual at " << digits << " digits: " << mpfr::abs(res).toString("%.2Re") << "\n";
			}
			std::lock_guard<std::mutex> lk(outMtx);
			std::cout << os.str() << std::flush;
		}
		std::vector<int> active;
		for (size_t i = 0; i < ci.size(); ++i) active.push_back((int)i);
		std::vector<std::vector<GRat>> found;
		mpreal lastNb = 0; std::string endMsg;
		bool bad = false;
		while ((int)found.size() < maxPeel)
		{
			const auto t0 = std::chrono::steady_clock::now();
			std::vector<mpreal> v;
			for (int i : active) v.push_back(v1[i]);
			const PslqResult r = pslq(v);
			const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			std::ostringstream os;
			os << tag << "step " << found.size() + 1 << " n=" << v.size() << " power10^" << 0.8 * digits / v.size() << " : " << toString(r.status) << ", iter " << r.iterations << ", " << secs << " s";
			if (r.status != PslqResult::Status::Found)
			{
				lastNb = r.normBound;
				os << "\n    no further relation with |m|_2 < " << r.normBound.toString("%.3Re");
				endMsg = "ended: no relation";
				std::lock_guard<std::mutex> lk(outMtx);
				std::cout << os.str() << std::endl;
				break;
			}
			if (v2.empty())
			{
				mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
				v2 = genAll();
				mpreal::set_default_prec(mpfr::digits2bits(digits));
			}
			mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
			mpreal sum = 0;
			for (size_t k = 0; k < active.size(); ++k) sum += r.relation[k] * v2[active[k]];
			const bool ok = mpfr::abs(sum) < mpfr::pow(mpreal(10), -1.5 * digits);
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			os << "\n    " << (ok ? "VERIFIED" : "SPURIOUS (not verified at 2x precision)") << " relation, residual@2D " << sum.toString("%.2Re") << ":\n    ";
			std::vector<GRat> full(ci.size());
			bool big = false;
			for (size_t k = 0; k < active.size(); ++k)
				if (r.relation[k] != 0)
				{
					os << " " << r.relation[k].toString("%.0Rf") << "*" << ci[active[k]].name;
					if (mpfr::abs(r.relation[k]) > mpreal(4e18)) big = true; else full[active[k]] = GRat((gi128)r.relation[k].toLong());
				}
			if (!ok) { endMsg = "ended: spurious relation"; std::lock_guard<std::mutex> lk(outMtx); std::cout << os.str() << std::endl; bad = true; break; }
			if (big) { endMsg = "ended: coefficients too large for the rank bookkeeping"; std::lock_guard<std::mutex> lk(outMtx); std::cout << os.str() << std::endl; break; }
			found.push_back(full);
			// pivot: an S^- column with nonzero coefficient (largest d), else the S column with largest d
			int pivot = -1;
			for (int type : { 3, 2 })
			{
				for (size_t k = 0; k < active.size(); ++k)
					if (ci[active[k]].type == type && r.relation[k] != 0 && (pivot < 0 || ci[active[k]].d >= ci[pivot].d)) pivot = active[k];
				if (pivot >= 0) break;
			}
			if (pivot < 0) { os << "\n    (no S column involved; stop)"; endMsg = "ended: relation without S columns"; std::lock_guard<std::mutex> lk(outMtx); std::cout << os.str() << std::endl; break; }
			os << "\n    peeling column " << ci[pivot].name;
			active.erase(std::find(active.begin(), active.end(), pivot));
			std::lock_guard<std::mutex> lk(outMtx);
			std::cout << os.str() << std::endl;
		}
		if (endMsg.empty()) endMsg = "ended: reached the max number of peeled relations";
		// known relations: are they in the span of the found ones?
		std::ostringstream os;
		os << tag << "CHAIN DONE: " << found.size() << " relation(s) found, " << endMsg << "; rank of found relations " << lcmRankModP(found);
		bool allKnownIn = true;
		for (size_t k = 0; k < knownRels.size(); ++k)
		{
			std::vector<std::vector<GRat>> aug = found; aug.push_back(knownRels[k]);
			const bool in = !found.empty() && lcmRankModP(aug) == lcmRankModP(found);
			if (!in) allKnownIn = false;
			os << "\n    known relation '" << knownNames[k] << "' in span of found relations: " << (in ? "YES" : "NO");
		}
		// relations not accounted for by the known ones
		int nUnknown = (int)found.size();
		if (!knownRels.empty())
		{
			std::vector<std::vector<GRat>> kr = knownRels;
			nUnknown = lcmRankModP(found) - lcmRankModP(kr);
			if (!allKnownIn) nUnknown = lcmRankModP(found);
		}
		os << "\n    independent relations beyond the known ones: " << std::max(0, nUnknown);
		std::lock_guard<std::mutex> lk(outMtx);
		std::cout << os.str() << std::endl;
		LcmWStat& st = stats[s];
		st.relCount[ct.withZeta ? "with zeta" : "no zeta"] = (int)found.size();
		if (!knownRels.empty()) { ++st.valRun; if (!allKnownIn || bad) ++st.valFail; }
		if (nUnknown > 0) st.fresh += nUnknown;
		if (!found.empty() && lastNb != 0) {}
		if (lastNb != 0) { auto it = st.minNb.find(ps); if (it == st.minNb.end() || lastNb < it->second) st.minNb[ps] = lastNb; }
		if (bad) ++st.spur;
	};

	// ---- run ----
	std::cout << "\n=== jobs: " << jobs.size() << " standard + " << chains.size() << " peeling chains ===" << std::endl;
	{
		std::map<std::string, int> cnt, mx;
		for (const auto& j : jobs) { ++cnt[j.part]; mx[j.part] = std::max<int>(mx[j.part], (int)j.colNames.size()); }
		for (const auto& kv : cnt) std::cout << "  " << kv.first << ": " << kv.second << " jobs, n up to " << mx[kv.first] << std::endl;
	}
	auto runStd = [&](const LcmWJob& jb)
	{
		const auto t0 = std::chrono::steady_clock::now();
		int sgn = 0;
		std::vector<mpreal> v = jb.gen(sgn);
		const PslqResult r = pslq(v);
		const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		std::ostringstream os;
		os << "JOB " << jb.part << " n=" << v.size() << " power10^" << 0.8 * digits / v.size() << " " << jb.name;
		if (sgn) os << " (sign of T: " << (sgn > 0 ? "+" : "-") << ")";
		os << " : " << toString(r.status) << ", iter " << r.iterations << ", " << secs << " s";
		bool pass = false, found = false, isReal = false, isBasis = false, isSpur = false;
		const bool isVal = !jb.expected.empty();
		if (isVal)
		{
			mpreal res = 0;
			for (size_t i = 0; i < v.size(); ++i) res += jb.expected[i].val() * v[i];
			os << "\n    residual of the expected relation at " << digits << " digits: " << mpfr::abs(res).toString("%.2Re");
		}
		if (r.status != PslqResult::Status::Found) os << "\n    no relation with |m|_2 < " << r.normBound.toString("%.3Re");
		else
		{
			found = true;
			mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
			int s2;
			std::vector<mpreal> v2 = jb.gen(s2);
			mpreal sum = 0;
			for (size_t i = 0; i < v2.size(); ++i) sum += r.relation[i] * v2[i];
			const bool ok = mpfr::abs(sum) < mpfr::pow(mpreal(10), -1.5 * digits);
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			os << "\n    " << (ok ? "VERIFIED" : "SPURIOUS (not verified at 2x precision)") << " relation, residual@2D " << sum.toString("%.2Re") << ":\n    ";
			for (size_t i = 0; i < v.size(); ++i) if (r.relation[i] != 0) os << " " << r.relation[i].toString("%.0Rf") << "*" << jb.colNames[i];
			if (isVal)
			{
				bool same = false;
				if (ok)
				{
					const auto& ex = jb.expected;
					size_t ref = 0; while (ref < ex.size() && ex[ref].zero()) ++ref;
					const long mr = r.relation[ref].toLong();
					if (ref < ex.size() && mr != 0)
					{
						same = true;
						for (size_t i = 0; i < v.size() && same; ++i)
						{
							const GRat a = gRatio(ex[i], ex[ref]), b = GRat((gi128)r.relation[i].toLong(), (gi128)mr);
							if (a.n != b.n || a.d != b.d) same = false;
						}
					}
				}
				pass = same;
				os << "\n    => " << (same ? "PASS (exact expected coefficients)" : "FAIL");
			}
			else if (!ok) isSpur = true;
			else
			{
				bool tgt = jb.nTarget == 0;
				for (int i = 0; i < jb.nTarget; ++i) if (r.relation[i] != 0) tgt = true;
				if (tgt) { isReal = true; os << "\n    *** RELATION WITH ZETA: " << (jb.known.empty() ? "NEW - needs check" : jb.known) << " ***"; }
				else { isBasis = true; os << "\n    (relation among basis columns only, zeta coefficient 0)"; }
			}
		}
		std::lock_guard<std::mutex> lk(outMtx);
		LcmWStat& st = stats[jb.s];
		if (isVal) { ++st.valRun; if (!pass) ++st.valFail; }
		else if (isReal) { if (jb.known.empty()) ++st.fresh; else ++st.known; }
		else if (isBasis) ++st.basis;
		else if (isSpur) ++st.spur;
		else if (!found)
		{
			++st.none;
			auto it = st.minNb.find(jb.part);
			if (it == st.minNb.end() || r.normBound < it->second) st.minNb[jb.part] = r.normBound;
		}
		std::cout << os.str() << std::endl;
	};
	// task list: chains first (longest), then standard jobs by n descending
	std::vector<std::function<void()>> tasks;
	for (const auto& c : chains) tasks.push_back([&, c]() { runChain(c); });
	std::vector<size_t> order(jobs.size());
	for (size_t i = 0; i < order.size(); ++i) order[i] = i;
	std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return jobs[a].colNames.size() > jobs[b].colNames.size(); });
	for (size_t i : order) tasks.push_back([&, i]() { runStd(jobs[i]); });
	gParallel(tasks.size(), nThreads, digits, [&](size_t q) { tasks[q](); });

	int tv = 0, tf = 0, tk = 0, tn = 0, tb = 0, ts = 0;
	for (int s : weights)
	{
		const LcmWStat& st = stats[s];
		std::cout << "\n----- SUMMARY weight " << s << ": validation " << st.valRun - st.valFail << "/" << st.valRun << " PASS; known relations " << st.known << ", NEW (needs check) " << st.fresh
			<< ", basis-only " << st.basis << ", spurious " << st.spur << ", no-relation jobs " << st.none << "; peeled relations:";
		for (const auto& kv : st.relCount) std::cout << " [" << kv.first << ": " << kv.second << "]";
		std::cout << "; min normBound per part:";
		for (const auto& kv : st.minNb) std::cout << " " << kv.first << "=" << kv.second.toString("%.3Re");
		std::cout << " -----" << std::endl;
		tv += st.valRun - st.valFail; tf += st.valRun; tk += st.known; tn += st.fresh; tb += st.basis; ts += st.spur;
	}
	std::cout << "\n===== SUMMARY (all weights): validation " << tv << "/" << tf << " PASS; known " << tk << ", NEW " << tn << ", basis-only " << tb << ", spurious " << ts
		<< "; total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s =====" << std::endl;
}


// ============================================================================================================
// Four-level compositions with constants between the levels:
//   u1 = j(zeta3*a), u2 = h(u1*b), u3 = g(u2*c), u4 = f(u3*d), y = u4*k   (k absorbed by T1: algebraic, T2: log basis)
// 8 functions, a in {1, 1/pi}, b,c,d in 10 constants (rational d only for inverse-type f).  Reuses the L3 helpers (ml*).
// Env prefix ZETA3_ML4C_: THREADS, COUNT_ONLY, MAXJOBS, SKIP_DONE, DIGITS, PROGRESS, NOVAL
// ============================================================================================================
namespace
{
	const int L4_NF = 8, L4_NA = 2, L4_NC = 10;
	const int kL4Fn[L4_NF] = { 0, 1, 2, 3, 8, 5, 9, 10 };      // index into the L3 function table: exp log sin cos arctan sinh arcsinh arcsin
	const int kL4Cc[L4_NC] = { 0, 1, 2, 5, 7, 8, 9, 11, 13, 15 }; // index into the L3 constant table: 1 pi 1/pi e gamma G log2 sqrt2 2 1/2
	const int kL4Aa[L4_NA] = { 0, 2 };                          // L3 av index: 1, 1/pi
	bool l4InvType(int f) { return f == 1 || f == 4 || f == 6 || f == 7; } // log, arctan, arcsinh, arcsin (positions in kL4Fn)
	bool l4Rule(int outer, int inner, int constBetween) // both are positions in kL4Fn; identical or inverse with constant 1 is excluded
	{
		if (constBetween != 0) return false;
		return outer == inner || kMlInv[kL4Fn[outer]] == kL4Fn[inner];
	}
	struct L4Spec { int j, a, h, b, g, c, f, d; };
	uint32_t l4Encode(const L4Spec& s) { return (uint32_t)((((((s.j * L4_NA + s.a) * L4_NF + s.h) * L4_NC + s.b) * L4_NF + s.g) * L4_NC + s.c) * L4_NF + s.f) * L4_NC + s.d; }
	L4Spec l4Decode(uint32_t id)
	{
		L4Spec s;
		s.d = id % L4_NC; id /= L4_NC;
		s.f = id % L4_NF; id /= L4_NF;
		s.c = id % L4_NC; id /= L4_NC;
		s.g = id % L4_NF; id /= L4_NF;
		s.b = id % L4_NC; id /= L4_NC;
		s.h = id % L4_NF; id /= L4_NF;
		s.a = id % L4_NA; id /= L4_NA;
		s.j = (int)id;
		return s;
	}
	std::string l4Name(const L4Spec& s)
	{
		return std::string(kMlName[kL4Fn[s.f]]) + "(" + kMlName[kL4Fn[s.g]] + "(" + kMlName[kL4Fn[s.h]] + "(" + kMlName[kL4Fn[s.j]] + "(zeta3*" + kMlA[kL4Aa[s.a]] + ")*" + kMlC[kL4Cc[s.b]] + ")*"
			+ kMlC[kL4Cc[s.c]] + ")*" + kMlC[kL4Cc[s.d]] + ")";
	}
	const int MLR_SAT = 4;
	// L3 apply plus saturation: arcsin argument within eps of +-1, arctan argument beyond 1/eps
	int l4Apply(int fi, const mpreal& x, mpreal& out, const mpreal& eps)
	{
		if (fi == 10 && mpfr::abs(x) <= 1 && 1 - mpfr::abs(x) < eps) return MLR_SAT;
		if (fi == 8 && mpfr::abs(x) > 1 / eps) return MLR_SAT;
		return mlApply(fi, x, out);
	}
	mpreal l4Eps(int digits) { return mpfr::pow(mpreal(10), -std::min(digits / 4, 70)); }
	// y = u4 at precision dg
	mpreal l4Eval(const L4Spec& s, const MlZ0& z0, int dg, int digits, int& st)
	{
		mpreal::set_default_prec(mpfr::digits2bits(dg));
		const MlConsts& K = mlK(dg);
		const mpreal eps = l4Eps(digits);
		mpreal u1, u2, u3, u4;
		st = l4Apply(kL4Fn[s.j], z0(K) * K.av[kL4Aa[s.a]], u1, eps);
		if (st) return mpreal(0);
		st = l4Apply(kL4Fn[s.h], u1 * K.cv[kL4Cc[s.b]], u2, eps);
		if (st) return mpreal(0);
		st = l4Apply(kL4Fn[s.g], u2 * K.cv[kL4Cc[s.c]], u3, eps);
		if (st) return mpreal(0);
		st = l4Apply(kL4Fn[s.f], u3 * K.cv[kL4Cc[s.d]], u4, eps);
		if (st) return mpreal(0);
		return u4;
	}
	struct L4Key
	{
		long exp; uint64_t m[3]; uint32_t id;
		bool operator<(const L4Key& o) const
		{
			if (exp != o.exp) return exp < o.exp;
			for (int i = 0; i < 3; ++i) if (m[i] != o.m[i]) return m[i] < o.m[i];
			return id < o.id;
		}
	};
	L4Key l4MakeKey(const mpreal& v, uint32_t id)
	{
		static_assert(GMP_NUMB_BITS == 64, "64-bit limbs expected");
		mpfr_t t;
		mpfr_init2(t, 192);
		mpfr_set(t, v.mpfr_srcptr(), MPFR_RNDN);
		L4Key k;
		k.exp = (long)mpfr_get_exp(t);
		for (int i = 0; i < 3; ++i) k.m[i] = (uint64_t)t->_mpfr_d[2 - i];
		k.id = id;
		mpfr_clear(t);
		return k;
	}
	bool l4KeyNear(const L4Key& a, const L4Key& b) // ~1e-45 relative
	{
		if (a.exp != b.exp || a.m[0] != b.m[0] || a.m[1] != b.m[1]) return false;
		const uint64_t d = a.m[2] > b.m[2] ? a.m[2] - b.m[2] : b.m[2] - a.m[2];
		return d < (1ULL << 40);
	}
}

void test_pslq_zeta3_multilevel_const_L4(int digits, int degree)
{
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA3_ML4C_THREADS", 10));
	digits = (int)envInt("ZETA3_ML4C_DIGITS", digits);
	const bool countOnly = envInt("ZETA3_ML4C_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA3_ML4C_NOVAL", 0) != 0;
	const long maxJobs = envInt("ZETA3_ML4C_MAXJOBS", -1), skipDone = envInt("ZETA3_ML4C_SKIP_DONE", 0), progEvery = envInt("ZETA3_ML4C_PROGRESS", 50000);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_multilevel_const_L4_" << digits << "digits.txt" << std::endl;
	std::cout << "u1 = j(zeta3*a), u2 = h(u1*b), u3 = g(u2*c), u4 = f(u3*d); 8 functions {exp,log,sin,cos,arctan,sinh,arcsinh,arcsin}; T1: polynomial PSLQ degree " << degree << " (n=" << degree + 1
		<< "), T2: log-basis n=9; digits " << digits << ", threads " << nThreads << ", identical/inverse-adjacent kept only when the constant between them != 1" << std::endl;
	std::cout << "PSLQ algorithm: " << (getPslqAlgorithm() == PslqAlgo::Multipair2L ? "Multipair2L (m2l)" : "Standard") << std::endl;
	const int P1 = 80;
	for (int dg : { P1, digits + 60, digits + 120, 2 * digits + 60 }) mlPrepare(dg);
	mpreal::set_default_prec(savedPrec);

	enum { C_RAW, C_BCD1, C_RULE, C_REDUND, C_DOM, C_HUGE, C_RNG, C_SAT, C_DUP, C_UNSTABLE, C_NEAR, C_ILL, C_N };
	std::atomic<long long> cnt[C_N];
	for (auto& c : cnt) c = 0;
	std::atomic<long long> invAdj{ 0 }, identAdj{ 0 };
	const size_t nTasks = (size_t)L4_NF * L4_NA * L4_NF * L4_NC * L4_NF * L4_NC;
	std::vector<std::vector<L4Key>> tres(nTasks);
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t task; (task = next++) < nTasks;)
					{
						size_t q = task;
						L4Spec s{};
						s.c = q % L4_NC; q /= L4_NC;
						s.g = q % L4_NF; q /= L4_NF;
						s.b = q % L4_NC; q /= L4_NC;
						s.h = q % L4_NF; q /= L4_NF;
						s.a = q % L4_NA; q /= L4_NA;
						s.j = (int)q;
						mpreal::set_default_prec(mpfr::digits2bits(P1));
						const MlConsts& K = mlK(P1);
						const mpreal eps = l4Eps(digits);
						const bool pre = l4Rule(s.h, s.j, s.b) || l4Rule(s.g, s.h, s.c);
						mpreal u1, u2, u3;
						int st = MLR_OK;
						if (!pre)
						{
							st = l4Apply(kL4Fn[s.j], K.z3 * K.av[kL4Aa[s.a]], u1, eps);
							if (!st) st = l4Apply(kL4Fn[s.h], u1 * K.cv[kL4Cc[s.b]], u2, eps);
							if (!st) st = l4Apply(kL4Fn[s.g], u2 * K.cv[kL4Cc[s.c]], u3, eps);
						}
						auto& out = tres[task];
						for (int f = 0; f < L4_NF; ++f)
							for (int d = 0; d < L4_NC; ++d)
							{
								++cnt[C_RAW];
								if (s.b == 0 && s.c == 0 && d == 0) { ++cnt[C_BCD1]; continue; }
								if (pre || l4Rule(f, s.g, d)) { ++cnt[C_RULE]; continue; }
								if (!l4InvType(f) && d >= 8) { ++cnt[C_REDUND]; continue; }
								// bookkeeping of non-trivially enumerated adjacent pairs (once per leaf)
								if (d != 0 && (f == s.g)) ++identAdj;
								if (d != 0 && kMlInv[kL4Fn[f]] == kL4Fn[s.g]) ++invAdj;
								int st2 = st;
								mpreal u4;
								if (!st2) st2 = l4Apply(kL4Fn[f], u3 * K.cv[kL4Cc[d]], u4, eps);
								if (st2) { ++cnt[st2 == MLR_DOM ? C_DOM : st2 == MLR_HUGE ? C_HUGE : st2 == MLR_SAT ? C_SAT : C_RNG]; continue; }
								mpreal a = mpfr::abs(u4);
								out.push_back(l4MakeKey(a > 1 ? mpreal(1 / a) : a, l4Encode({ s.j, s.a, s.h, s.b, s.g, s.c, f, d })));
							}
					}
				});
		for (auto& t : th) t.join();
	}
	std::vector<L4Key> keys;
	{
		size_t tot = 0;
		for (auto& v : tres) tot += v.size();
		keys.reserve(tot);
		for (auto& v : tres) { keys.insert(keys.end(), v.begin(), v.end()); std::vector<L4Key>().swap(v); }
		std::vector<std::vector<L4Key>>().swap(tres);
	}
	const size_t nPhase1 = keys.size();
	std::sort(keys.begin(), keys.end());
	std::vector<uint32_t> cand;
	{
		size_t g = 0;
		while (g < keys.size())
		{
			size_t e = g + 1;
			while (e < keys.size() && l4KeyNear(keys[e - 1], keys[e])) ++e;
			uint32_t keep = keys[g].id;
			for (size_t k = g; k < e; ++k) keep = std::min(keep, keys[k].id);
			cnt[C_DUP] += (long long)(e - g - 1);
			cand.push_back(keep);
			g = e;
		}
		std::vector<L4Key>().swap(keys);
		std::sort(cand.begin(), cand.end());
	}
	std::vector<char> keep(cand.size(), 0);
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		const MlZ0 zz = [](const MlConsts& K) { return K.z3; };
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t i; (i = next++) < cand.size();)
					{
						const L4Spec s = l4Decode(cand[i]);
						int sa, sb;
						mpreal ya = l4Eval(s, zz, digits + 60, digits, sa);
						mpreal yb = l4Eval(s, zz, digits + 120, digits, sb);
						if (sa || sb) { ++cnt[C_UNSTABLE]; continue; }
						mpreal::set_default_prec(mpfr::digits2bits(digits + 120));
						if (!(mpfr::abs(ya - yb) < mpfr::abs(yb) * mpfr::pow(mpreal(10), -digits))) { ++cnt[C_UNSTABLE]; continue; }
						mpreal y = tepRound(yb, mpfr::digits2bits(digits));
						const double ld = tepLogDistInt(y);
						if (ld < -0.5 * digits) { ++cnt[C_NEAR]; continue; }
						if (ld < -0.4 * digits / degree) { ++cnt[C_ILL]; continue; }
						keep[i] = 1;
					}
				});
		for (auto& t : th) t.join();
	}
	std::vector<uint32_t> finalIds;
	for (size_t i = 0; i < cand.size(); ++i) if (keep[i]) finalIds.push_back(cand[i]);
	std::vector<uint32_t>().swap(cand);
	std::cout << "FILTER COUNTS (raw = 8*2*8*10*8*10*8*10 = " << cnt[C_RAW] << "): b=c=d=1 skipped " << cnt[C_BCD1] << "; adjacency rule (identical/inverse with const 1) " << cnt[C_RULE]
		<< "; redundant rational d for exp/sin/cos/sinh f " << cnt[C_REDUND] << "; domain/nan " << cnt[C_DOM] << "; huge argument " << cnt[C_HUGE] << "; range (stage value >1e30 or <1e-30) " << cnt[C_RNG]
		<< "; saturation (arcsin arg within 1e-" << std::min(digits / 4, 70) << " of +-1, arctan arg beyond 1e" << std::min(digits / 4, 70) << ") " << cnt[C_SAT]
		<< "; numeric duplicates (~45 digits, +-u4, 1/u4) " << cnt[C_DUP] << "; unstable " << cnt[C_UNSTABLE] << "; near-integer " << cnt[C_NEAR] << "; ill-conditioned " << cnt[C_ILL]
		<< "; after phase 1 " << nPhase1 << std::endl;
	std::cout << "ENUMERATION CHECK (outer-pair leaves g,f enumerated with d != 1 before numeric filters): identical-adjacent " << identAdj << ", inverse-adjacent " << invAdj
		<< "; rule(f=sin,g=arcsin,d=1) excluded? " << (l4Rule(2, 7, 0) ? "yes" : "NO (BUG)") << ", d!=1 excluded? " << (l4Rule(2, 7, 1) ? "YES (BUG)" : "no (enumerated)") << std::endl;
	std::cout << "TOTAL TARGET COUNT = " << finalIds.size() << "  (elapsed " << elapsed() << " s)" << std::endl;

	if (!countOnly && !noVal)
	{
		struct Val { std::string name; L4Spec s; MlZ0 z0; bool t1; std::vector<long> poly; std::vector<long long> expect2; bool pass = false; std::string msg; };
		std::vector<Val> vals;
		auto fi = [](const char* n) { for (int i = 0; i < L4_NF; ++i) if (std::string(n) == kMlName[kL4Fn[i]]) return i; return -1; };
		auto ci = [](const char* n) { for (int i = 0; i < L4_NC; ++i) if (std::string(n) == kMlC[kL4Cc[i]]) return i; return -1; };
		auto ai = [](const char* n) { for (int i = 0; i < L4_NA; ++i) if (std::string(n) == kMlA[kL4Aa[i]]) return i; return -1; };
		auto mk = [&](const char* j, const char* a, const char* h, const char* b, const char* g, const char* c, const char* f, const char* d)
		{ return L4Spec{ fi(j), ai(a), fi(h), ci(b), fi(g), ci(c), fi(f), ci(d) }; };
		auto CV = [](const MlConsts& K, int i) -> const mpreal& { return K.cv[kL4Cc[i]]; };
		{
			Val v; v.name = "V1 (T1) f=sin d=pi, g=arcsinh c=gamma, h=sinh b=e (inverse-adjacent, c!=1), j=arctan a=1/pi, u4 = 2^(1/5)-1 (deg 5)"; v.t1 = true;
			v.s = mk("arctan", "1/pi", "sinh", "e", "arcsinh", "gamma", "sin", "pi");
			v.poly = { -1, 5, 10, 10, 5, 1 };
			const L4Spec s = v.s;
			v.z0 = [s, CV](const MlConsts& K) { mpreal al = tepPolyRoot({ -1, 5, 10, 10, 5, 1 }, mpreal("0.15"));
				mpreal u3 = mpfr::asin(al) / CV(K, s.d); mpreal u2 = mpfr::sinh(u3) / CV(K, s.c); mpreal u1 = mpfr::asinh(u2) / CV(K, s.b);
				return mpfr::tan(u1) / K.av[kL4Aa[s.a]]; };
			vals.push_back(v);
		}
		{
			Val v; v.name = "V2 (T1) f=exp d=gamma, g=exp c=e (identical-adjacent, c!=1), h=cos b=log2, j=log a=1, u4 = 2^(1/7) (deg 7)"; v.t1 = true;
			v.s = mk("log", "1", "cos", "log2", "exp", "e", "exp", "gamma");
			v.poly = { -2, 0, 0, 0, 0, 0, 0, 1 };
			const L4Spec s = v.s;
			v.z0 = [s, CV](const MlConsts& K) { mpreal al = tepPolyRoot({ -2, 0, 0, 0, 0, 0, 0, 1 }, mpreal("1.1"));
				mpreal u3 = mpfr::log(al) / CV(K, s.d); mpreal u2 = mpfr::log(u3) / CV(K, s.c); mpreal u1 = mpfr::acos(u2) / CV(K, s.b);
				return mpfr::exp(u1) / K.av[kL4Aa[s.a]]; };
			vals.push_back(v);
		}
		{
			Val v; v.name = "V3 (T2) f=arctan d=pi, g=sinh c=G, h=cos b=sqrt2, j=arcsin a=1/pi, u4 = 5^(1/2) pi^-1 e^(2/3) gamma"; v.t1 = false;
			v.s = mk("arcsin", "1/pi", "cos", "sqrt2", "sinh", "G", "arctan", "pi");
			v.expect2 = { 6, -4, 6, -6, 0, 0, 0, -3, 0 };
			const L4Spec s = v.s;
			v.z0 = [s, CV](const MlConsts& K) { mpreal u4 = mpfr::sqrt(mpreal(5)) / K.pi * mpfr::exp(mpreal(2) / 3) * K.gam;
				mpreal u3 = mpfr::tan(u4) / CV(K, s.d); mpreal u2 = mpfr::asinh(u3) / CV(K, s.c); mpreal u1 = mpfr::acos(u2) / CV(K, s.b);
				return mpfr::sin(u1) / K.av[kL4Aa[s.a]]; };
			vals.push_back(v);
		}
		{
			Val v; v.name = "V4 (T2) f=exp d=log2, g=arcsinh c=pi, h=sinh b=e (inverse-adjacent, c!=1), j=arcsin a=1/pi, u4 = 7 G^2 / pi"; v.t1 = false;
			v.s = mk("arcsin", "1/pi", "sinh", "e", "arcsinh", "pi", "exp", "log2");
			v.expect2 = { 1, 0, 1, 0, -2, 0, 0, 0, -1 };
			const L4Spec s = v.s;
			v.z0 = [s, CV](const MlConsts& K) { mpreal u4 = 7 * K.G * K.G / K.pi;
				mpreal u3 = mpfr::log(u4) / CV(K, s.d); mpreal u2 = mpfr::sinh(u3) / CV(K, s.c); mpreal u1 = mpfr::asinh(u2) / CV(K, s.b);
				return mpfr::sin(u1) / K.av[kL4Aa[s.a]]; };
			vals.push_back(v);
		}
		std::cout << "--- validation (planted z0 replaces zeta3; same pipeline at " << digits << " digits) ---" << std::endl;
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < std::min<unsigned>(nThreads, (unsigned)vals.size()); ++t)
			th.emplace_back([&]()
				{
					for (size_t i; (i = next++) < vals.size();)
					{
						Val& v = vals[i];
						const L4Spec s = v.s;
						const MlZ0 z0 = v.z0;
						const MlJob jb = mlRunG([&](int dg, int& st) { return l4Eval(s, z0, dg, digits, st); }, digits, degree);
						bool ok = false;
						std::ostringstream os;
						if (jb.evalFail) os << "evaluation failed (domain/range/saturation)";
						else if (v.t1)
						{
							ok = jb.r1.status == PslqResult::Status::Found && jb.ver1 && mlDivisible(jb.r1.relation, v.poly);
							os << toString(jb.r1.status) << ", verified " << jb.ver1 << ", true degree " << jb.trueDeg << ", " << jb.secs1 << " s; relation: " << jb.rel1;
						}
						else
						{
							bool match = jb.r2.status == PslqResult::Status::Found && jb.rel2ints.size() == v.expect2.size();
							long long sgn = 0;
							for (size_t k = 0; match && k < v.expect2.size(); ++k)
							{
								if (v.expect2[k] == 0) { match = jb.rel2ints[k] == 0; continue; }
								const long long sg = (jb.rel2ints[k] > 0) == (v.expect2[k] > 0) ? 1 : -1;
								if (jb.rel2ints[k] != sg * v.expect2[k] || (sgn != 0 && sgn != sg)) match = false;
								sgn = sg;
							}
							ok = match && jb.ver2;
							os << toString(jb.r2.status) << ", verified " << jb.ver2 << ", " << jb.secs2 << " s; relation: " << jb.rel2;
						}
						v.pass = ok;
						v.msg = std::string(ok ? "PASS " : "FAIL ") + v.name + " : " + os.str();
					}
				});
		for (auto& t : th) t.join();
		int nfail = 0;
		for (auto& v : vals) { std::cout << v.msg << std::endl; nfail += !v.pass; }
		std::cout << "validation: " << (nfail == 0 ? "all PASS" : "SOME FAIL") << std::endl;
		if (nfail) { std::cout << "ABORT: validation failed" << std::endl; mpreal::set_default_prec(savedPrec); return; }
	}
	if (countOnly) { std::cout << "COUNT_ONLY: done, elapsed " << elapsed() << " s" << std::endl; mpreal::set_default_prec(savedPrec); return; }

	size_t lo = (size_t)std::min<long>(skipDone, (long)finalIds.size());
	size_t hi = finalIds.size();
	if (maxJobs >= 0) hi = std::min(hi, lo + (size_t)maxJobs);
	std::cout << "RUN: targets " << lo << ".." << hi << " of " << finalIds.size() << " (SKIP_DONE=" << skipDone << ", MAXJOBS=" << maxJobs << ")" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nHit = 0, nFail = 0, nFound1 = 0, nFound2 = 0;
	mpreal minNb1, minNb2;
	bool have1 = false, have2 = false;
	std::atomic<long long> done{ 0 };
	const MlZ0 zz = [](const MlConsts& K) { return K.z3; };
	{
		std::atomic<size_t> next{ lo };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t i; (i = next++) < hi;)
					{
						const L4Spec s = l4Decode(finalIds[i]);
						const MlJob jb = mlRunG([&](int dg, int& st) { return l4Eval(s, zz, dg, digits, st); }, digits, degree);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						const std::string desc = std::string(" (f=") + kMlName[kL4Fn[s.f]] + ", g=" + kMlName[kL4Fn[s.g]] + ", h=" + kMlName[kL4Fn[s.h]] + ", j=" + kMlName[kL4Fn[s.j]] + ", a=" + kMlA[kL4Aa[s.a]]
							+ ", b=" + kMlC[kL4Cc[s.b]] + ", c=" + kMlC[kL4Cc[s.c]] + ", d=" + kMlC[kL4Cc[s.d]] + ")";
						if (jb.evalFail) { ++nFail; }
						else
						{
							if (jb.r1.status == PslqResult::Status::Found)
							{
								++nFound1; ++nHit;
								(jb.ver1 ? nReal : nSpur) += 1;
								std::cout << "HIT T1 [" << (jb.ver1 ? "REAL" : "SPURIOUS") << "] target #" << i << " " << l4Name(s) << desc << ": polynomial in u4 (true degree " << jb.trueDeg << "): " << jb.rel1 << std::endl;
							}
							else if (!have1 || jb.r1.normBound < minNb1) { minNb1 = jb.r1.normBound; have1 = true; }
							if (jb.r2.status == PslqResult::Status::Found)
							{
								++nFound2; ++nHit;
								if (jb.basisOnly) ++nBasis; else (jb.ver2 ? nReal : nSpur) += 1;
								std::cout << "HIT T2 [" << (jb.basisOnly ? "BASIS-ONLY" : jb.ver2 ? "REAL" : "SPURIOUS") << (jb.ver2 ? ", verified" : ", not verified") << "] target #" << i << " " << l4Name(s) << desc << ": " << jb.rel2 << " = 0" << std::endl;
							}
							else if (!have2 || jb.r2.normBound < minNb2) { minNb2 = jb.r2.normBound; have2 = true; }
						}
						const long long dn = ++done;
						if (progEvery > 0 && dn % progEvery == 0)
							std::cout << "PROGRESS " << dn << "/" << (hi - lo) << " done, hits " << nHit << ", min normBound T1 " << (have1 ? minNb1.toString("%.3Re") : "-") << " T2 " << (have2 ? minNb2.toString("%.3Re") : "-")
								<< ", elapsed " << elapsed() << " s" << std::endl;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== SUMMARY: targets run " << done << " of " << finalIds.size() << ", T1 found " << nFound1 << ", T2 found " << nFound2 << ", REAL hits " << nReal << ", spurious " << nSpur << ", basis-only " << nBasis
		<< ", eval failures " << nFail << "; min normBound T1 " << (have1 ? minNb1.toString("%.3Re") : "-") << " T2 " << (have2 ? minNb2.toString("%.3Re") : "-")
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// Apery-like factorial-ratio hypergeometric series vs zeta(w) and weight-w elementary constants.
//   t_n = z^n K(n) / D(n),  K(n) = (n!)^e1 ((2n)!)^e2 ((3n)!)^e3 ((4n)!)^e4 (balanced),  D = product of linear factors.
//   Columns: [target, constants..., S_0..S_m], S_k = sum_{n>=n0} t_n n^k, m = deg D - w.
// ============================================================================
namespace hyp
{
	struct Lin { int p, q; };
	const Lin kFac[11] = { {1,0}, {2,-1}, {2,1}, {3,-1}, {3,-2}, {3,1}, {3,2}, {4,-1}, {4,-3}, {4,1}, {4,3} };
	struct Fam
	{
		int e[4];
		int sign, a, b;           // z = sign * 2^a * 3^b
		std::vector<int> D;       // sorted factor indices (with multiplicity)
		int e5 = 0, e6 = 0;       // exponents of (5n)!, (6n)!
		long zn = 0, zd = 1;      // if zn != 0: z = sign * zn / zd (overrides a, b)
		bool harm = false;        // add T_k = sum t_n n^(k+2) H_{n-1}^(2) columns (requires n0=1)
		int w, mode;              // mode 0: target zeta(w); 1: pi^4 (w=4, consts {1}); 2: planted target 3*S0+S1 (w=5)
	};
	std::string DLabel(const std::vector<int>& D)
	{
		std::string s;
		size_t i = 0;
		while (i < D.size())
		{
			size_t j = i;
			while (j < D.size() && D[j] == D[i]) ++j;
			const Lin f = kFac[D[i]];
			std::string t = (f.p == 1 ? "" : std::to_string(f.p)) + "n";
			if (f.q > 0) t += "+" + std::to_string(f.q); else if (f.q < 0) t += std::to_string(f.q);
			if (!s.empty()) s += "*";
			s += (D[i] == 0 ? t : "(" + t + ")");
			if (j - i > 1) s += "^" + std::to_string(j - i);
			i = j;
		}
		return s;
	}
	std::string KLabel(const int* e)
	{
		std::string num, den;
		for (int i = 0; i < 4; ++i)
		{
			if (!e[i]) continue;
			std::string f = (i == 0 ? "n!" : std::to_string(i + 1) + "n!");
			std::string& tgt = e[i] > 0 ? num : den;
			const int ae = std::abs(e[i]);
			tgt += (tgt.empty() ? "" : "*") + f + (ae > 1 ? "^" + std::to_string(ae) : "");
		}
		if (num.empty()) num = "1";
		return den.empty() ? num : num + "/(" + den + ")";
	}
	std::string FamLabel(const Fam& f)
	{
		std::string z = std::string(f.sign < 0 ? "-" : "+") + "2^" + std::to_string(f.a) + "*3^" + std::to_string(f.b);
		if (f.zn != 0) z = std::string(f.sign < 0 ? "-" : "+") + std::to_string(f.zn) + "/" + std::to_string(f.zd);
		std::string k = KLabel(f.e);
		if (f.e5 || f.e6)
		{
			k += std::string(" * ") + (f.e5 ? "5n!^" + std::to_string(f.e5) : "") + (f.e5 && f.e6 ? "*" : "") + (f.e6 ? "6n!^" + std::to_string(f.e6) : "");
		}
		return std::string(f.harm ? "H2 " : "") + "w=" + std::to_string(f.w) + " K=" + k + " z=" + z + " D=" + DLabel(f.D);
	}
	int degD(const Fam& f) { return (int)f.D.size(); }
	int n0Of(const Fam& f) { for (int d : f.D) if (d == 0) return 1; return 0; }

	// Constants of weight w (computed at `bits` precision), cached by (w, bits).
	struct Consts { std::vector<mpreal> v; std::vector<std::string> lab; };
	mpreal clausenPiOver3(mp_prec_t bits)
	{
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(bits + 64);
		const mpreal pi = mpfr::const_pi();
		const mpreal th = pi / 3, x2 = mpreal(1) / 36;
		const long K = (long)(((double)bits + 64) * 0.693147 / std::log(36.0)) + 8;
		// tangent numbers T_1..T_K (Brent-Harvey), |B_2k| = 2k T_k / (2^2k (2^2k - 1))
		std::vector<mpz_class> T(K + 2);
		T[1] = 1;
		for (long k = 2; k <= K; ++k) T[k] = (k - 1) * T[k - 1];
		for (long k = 2; k <= K; ++k)
			for (long j = k; j <= K; ++j) T[j] = (j - k) * T[j - 1] + (j - k + 2) * T[j];
		mpreal sum = 0, xp = 1, c = 1; // c = (2pi)^(2k)/(2k)!
		const mpreal tp2 = 4 * pi * pi;
		for (long k = 1; k <= K; ++k)
		{
			xp *= x2;
			c *= tp2 / (mpreal)((2 * k - 1) * (2 * k));
			mpreal Tk; mpfr_set_z(Tk.mpfr_ptr(), T[k].get_mpz_t(), MPFR_RNDN);
			const mpreal p4 = mpfr::pow(mpreal(2), (long)(2 * k));
			const mpreal B = 2 * k * Tk / (p4 * (p4 - 1));
			const mpreal zeta2k = B * c / 2;
			sum += zeta2k * xp / (mpreal)(k * (2 * k + 1));
		}
		mpreal r = th - th * mpfr::log(th) + th * sum;
		mpreal::set_default_prec(saved);
		mpreal o; o.set_prec(bits); o = r; return o;
	}
	const Consts& constsFor(int w, int digits)
	{
		static std::mutex m;
		static std::map<std::pair<int, int>, std::shared_ptr<Consts>> cache;
		{
			std::lock_guard<std::mutex> lk(m);
			auto it = cache.find({ w, digits });
			if (it != cache.end()) return *it->second;
		}
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 64);
		auto c = std::make_shared<Consts>();
		const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2)), s3 = mpfr::sqrt(mpreal(3));
		std::vector<mpreal> v;
		const bool oldCols = std::getenv("ZETA_HYP_OLDCOLS") && std::atoi(std::getenv("ZETA_HYP_OLDCOLS")) != 0; // P1: corrected columns are the default
		if (!oldCols && (w == 3 || w == 5))
		{
			for (auto& x : newWeightCols(w, true)) { c->lab.push_back(x.lab); v.push_back(x.v); }
		}
		else if (w == 3)
		{
			const mpreal cl = clausenPiOver3(bits + 64);
			c->lab = { "1", "pi^3", "pi^2*log2", "log2^3", "sqrt3*pi^3", "sqrt3*pi*Cl2(pi/3)" };
			v = { mpreal(1), pi * pi * pi, pi * pi * l2, l2 * l2 * l2, s3 * pi * pi * pi, s3 * pi * cl };
		}
		else if (w == 5)
		{
			const mpreal z3 = mpfr::zeta(mpreal(3)), pi2 = pi * pi;
			c->lab = { "1", "pi^2*zeta3", "zeta3*log2^2", "pi^4*log2", "pi^2*log2^3", "log2^5", "pi^5", "sqrt3*pi^5" };
			v = { mpreal(1), pi2 * z3, z3 * l2 * l2, pi2 * pi2 * l2, pi2 * l2 * l2 * l2, l2 * l2 * l2 * l2 * l2, pi2 * pi2 * pi, s3 * pi2 * pi2 * pi };
		}
		else
		{
			c->lab = { "1" };
			v = { mpreal(1) };
		}
		for (auto& x : v) { mpreal o; o.set_prec(bits); o = x; c->v.push_back(o); }
		mpreal::set_default_prec(saved);
		std::lock_guard<std::mutex> lk(m);
		auto& slot = cache[{ w, digits }];
		if (!slot) slot = c;
		return *slot;
	}

	// u_n = z^n K(n), n = 0..N (term-ratio recurrence), cached per thread. Returns false on failure (too many terms / huge terms).
	struct UCache { std::string key; std::vector<mpreal> u; };
	bool uTerms(const Fam& f, int digits, const std::vector<mpreal>*& out)
	{
		thread_local UCache cache;
		const std::string key = std::to_string(f.e[0]) + "," + std::to_string(f.e[1]) + "," + std::to_string(f.e[2]) + "," + std::to_string(f.e[3]) + "," + std::to_string(f.sign) + "," + std::to_string(f.a) + "," + std::to_string(f.b) + "," + std::to_string(digits) + "," + std::to_string(f.e5) + "," + std::to_string(f.e6) + "," + std::to_string(f.zn) + "/" + std::to_string(f.zd);
		if (cache.key == key) { out = &cache.u; return !cache.u.empty(); }
		cache.key = key; cache.u.clear();
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t P = mpfr::digits2bits(digits) + 256;
		mpreal::set_default_prec(P);
		const mpreal eps = mpfr::pow(mpreal(2), -(long)mpfr::digits2bits(digits) - 150);
		mpreal zv = mpfr::pow(mpreal(2), (long)f.a) * mpfr::pow(mpreal(3), (long)f.b);
		if (f.zn != 0) zv = mpreal(f.zn) / mpreal(f.zd);
		if (f.sign < 0) zv = -zv;
		mpreal u = 1;
		const long NMAX = 40000;
		bool ok = false;
		int small = 0;
		for (long n = 0; n < NMAX; ++n)
		{
			cache.u.push_back(u);
			const mpreal au = mpfr::abs(u);
			if (au > mpfr::pow(mpreal(2), (long)200)) break; // huge terms: cancellation risk
			if (n > 30 && au * mpreal(n) * mpreal(n) * mpreal(n) < eps) { if (++small >= 3) { ok = true; break; } } else small = 0;
			u *= zv;
			for (int i = 1; i <= 6; ++i)
			{
				const int ei = i <= 4 ? f.e[i - 1] : (i == 5 ? f.e5 : f.e6);
				for (int j = 1; j <= i; ++j)
				{
					const long fac = (long)i * n + j;
					for (int r = 0; r < std::abs(ei); ++r) { if (ei > 0) u *= fac; else u /= fac; }
				}
			}
		}
		mpreal::set_default_prec(saved);
		if (!ok) { cache.u.clear(); }
		out = &cache.u;
		return ok;
	}

	// Full column vector at `digits` precision: [target, consts..., S_0..S_m]. Returns false on evaluation failure.
	bool buildVector(const Fam& f, int digits, std::vector<mpreal>& vec, int& nbase, std::vector<std::string>* labels = nullptr)
	{
		const std::vector<mpreal>* U;
		if (!uTerms(f, digits, U)) return false;
		const int m = degD(f) - f.w + (f.mode == 1 ? 0 : 0);
		const int ncol = m + 1;
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 256);
		std::vector<mpreal> S(ncol, mpreal(0)), Tt(f.harm ? ncol : 0, mpreal(0));
		const int n0 = n0Of(f);
		if (f.harm && n0 != 1) { mpreal::set_default_prec(saved); return false; }
		mpreal H = 0; // H_{n-1}^(2)
		for (size_t n = 0; n < U->size(); ++n)
		{
			if ((int)n >= n0)
			{
				mpreal t = (*U)[n];
				for (int d : f.D) t /= (long)(kFac[d].p * (long)n + kFac[d].q);
				S[0] += t;
				mpreal tk = t;
				for (int k = 1; k < ncol; ++k) { tk *= (long)n; S[k] += tk; }
				if (f.harm)
				{
					mpreal th = t * (long)n * (long)n * H;
					Tt[0] += th;
					for (int k = 1; k < ncol; ++k) { th *= (long)n; Tt[k] += th; }
				}
			}
			if (n >= 1) H += mpreal(1) / (mpreal)((long)n * (long)n);
		}
		vec.clear();
		const Consts& C = constsFor(f.mode == 1 ? 4 : f.w, digits);
		mpreal target;
		if (f.mode == 0) target = mpfr::zeta(mpreal(f.w));
		else if (f.mode == 1) target = mpfr::pow(mpfr::const_pi(), mpreal(4));
		else target = 3 * S[0] + S[1];
		auto rnd = [&](const mpreal& x) { mpreal o; o.set_prec(bits); o = x; return o; };
		vec.push_back(rnd(target));
		for (auto& c : C.v) vec.push_back(rnd(c));
		nbase = (int)vec.size();
		for (auto& s : S) vec.push_back(rnd(s));
		for (auto& s : Tt) vec.push_back(rnd(s));
		if (labels)
		{
			labels->clear();
			labels->push_back(f.mode == 0 ? "zeta(" + std::to_string(f.w) + ")" : f.mode == 1 ? "pi^4" : "planted(3*S0+S1)");
			for (auto& l : C.lab) labels->push_back(l);
			for (int k = 0; k < ncol; ++k) labels->push_back("S" + std::to_string(k));
			if (f.harm) for (int k = 0; k < ncol; ++k) labels->push_back("T" + std::to_string(k));
		}
		mpreal::set_default_prec(saved);
		return true;
	}

	struct Res
	{
		bool evalFail = false;
		int peels = 0;
		bool zetaRel = false, verified = false, constOnly = false;
		std::string rel, basisRel;
		mpreal normBound; bool haveNb = false;
		std::vector<long long> relInts; // ints of zeta relation (if small)
		std::vector<std::string> labels;
		double secs = 0;
	};
	std::string relString(const std::vector<mpreal>& rel, const std::vector<std::string>& lab)
	{
		std::string s;
		for (size_t i = 0; i < rel.size(); ++i)
		{
			const std::string c = rel[i].toString("%.0Rf");
			if (c == "0" || c == "-0") continue;
			s += (s.empty() ? "" : " + ") + c + "*" + lab[i];
		}
		return s.empty() ? "0" : s;
	}
	Res runFam(const Fam& f, int digits)
	{
		Res R;
		const auto t0 = std::chrono::steady_clock::now();
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		std::vector<mpreal> vec; int nbase = 0; std::vector<std::string> lab;
		if (!buildVector(f, digits, vec, nbase, &lab)) { R.evalFail = true; mpreal::set_default_prec(saved); return R; }
		R.labels = lab;
		std::vector<int> active; // column indices
		for (int i = 0; i < (int)vec.size(); ++i) active.push_back(i);
		while (true)
		{
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			std::vector<mpreal> x;
			std::vector<std::string> xl;
			for (int c : active) { x.push_back(vec[c]); xl.push_back(lab[c]); }
			const PslqResult r = pslq(x);
			if (r.status != PslqResult::Status::Found) { R.normBound = r.normBound; R.haveNb = true; break; }
			R.rel = relString(r.relation, xl);
			if (r.relation[0] != 0)
			{
				R.zetaRel = true;
				for (auto& c : r.relation) { try { R.relInts.push_back(c.toLong()); } catch (...) { R.relInts.push_back(0); } }
				// verify at 2*digits
				std::vector<mpreal> v2; int nb2;
				mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
				if (buildVector(f, 2 * digits, v2, nb2))
				{
					mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
					mpreal s = 0;
					for (size_t i = 0; i < active.size(); ++i) s += r.relation[i] * v2[active[i]];
					R.verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -1.6 * digits);
				}
				break;
			}
			// basis-only: drop the highest S column involved
			int drop = -1;
			for (int i = (int)active.size() - 1; i >= 0; --i)
				if (active[i] >= nbase && r.relation[i] != 0) { drop = i; break; }
			if (R.peels == 0) R.basisRel = R.rel;
			if (drop < 0) { R.constOnly = true; break; }
			active.erase(active.begin() + drop);
			++R.peels;
		}
		mpreal::set_default_prec(saved);
		R.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		return R;
	}

	void addDs(int deg, int maxTypes, std::vector<std::vector<int>>& out)
	{
		for (int i = 0; i < 11; ++i) out.push_back(std::vector<int>(deg, i));
		if (maxTypes >= 2)
			for (int i = 0; i < 11; ++i)
				for (int j = i + 1; j < 11; ++j)
					for (int c = 1; c < deg; ++c)
					{
						std::vector<int> d(c, i);
						d.insert(d.end(), deg - c, j);
						out.push_back(d);
					}
	}
}

void test_pslq_zeta_hypergeometric_series(int digits, std::vector<int> weights)
{
	using namespace hyp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_HYP_THREADS", 10));
	digits = (int)envInt("ZETA_HYP_DIGITS", digits);
	const bool countOnly = envInt("ZETA_HYP_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_HYP_NOVAL", 0) != 0;
	const long maxJobs = envInt("ZETA_HYP_MAXJOBS", -1), skipDone = envInt("ZETA_HYP_SKIP_DONE", 0), progEvery = envInt("ZETA_HYP_PROGRESS", 2000), stride = std::max(1L, envInt("ZETA_HYP_STRIDE", 1));
	const int amax = (int)envInt("ZETA_HYP_AMAX", 1), bmax = (int)envInt("ZETA_HYP_BMAX", 0), cap = (int)envInt("ZETA_HYP_CAP", 20), maxTypes = (int)envInt("ZETA_HYP_MAXTYPES", 2), degExtra = (int)envInt("ZETA_HYP_DEGEXTRA", 1);
	const long e1max = envInt("ZETA_HYP_E1MAX", 10), e2max = envInt("ZETA_HYP_E2MAX", 5), e3max = envInt("ZETA_HYP_E3MAX", 3), e4max = envInt("ZETA_HYP_E4MAX", 2);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_hypergeometric_series_" << digits << "digits.txt" << std::endl;
	std::cout << "t_n = z^n K(n)/D(n), K = n!^e1 (2n)!^e2 (3n)!^e3 (4n)!^e4 balanced; columns [zeta(w), consts, S_0..S_m], m = deg D - w; PSLQ m2l, " << digits << " digits; "
		"params amax=" << amax << " bmax=" << bmax << " cap=" << cap << " maxTypes=" << maxTypes << " degExtra=" << degExtra << " e-ranges " << e1max << "," << e2max << "," << e3max << "," << e4max << std::endl;

	// ---- enumeration
	std::vector<std::array<int, 4>> kernels;
	for (int e1 = -(int)e1max; e1 <= e1max; ++e1)
		for (int e2 = -(int)e2max; e2 <= e2max; ++e2)
			for (int e3 = -(int)e3max; e3 <= e3max; ++e3)
				for (int e4 = -(int)e4max; e4 <= e4max; ++e4)
				{
					if (e1 + 2 * e2 + 3 * e3 + 4 * e4 != 0) continue;
					if (!e1 && !e2 && !e3 && !e4) continue;
					if (std::abs(e1) + 2 * std::abs(e2) + 3 * std::abs(e3) + 4 * std::abs(e4) > cap) continue;
					kernels.push_back({ e1, e2, e3, e4 });
				}
	std::vector<Fam> jobs;
	std::map<int, long long> perW;
	long long nGroups = 0;
	std::map<int, std::vector<std::vector<int>>> Dsets;
	for (int w : weights)
	{
		auto& ds = Dsets[w];
		for (int dg = w; dg <= w + degExtra; ++dg) addDs(dg, maxTypes, ds);
		if (envInt("ZETA_HYP_RESTRICTED", 1)) // degree w+degExtra+1: only single-type D, or n^c * (one other linear factor)^(d-c)
		{
			const int dg = w + degExtra + 1;
			for (int i = 0; i < 11; ++i) ds.push_back(std::vector<int>(dg, i));
			for (int j = 1; j < 11; ++j)
				for (int c = 1; c < dg; ++c)
				{
					std::vector<int> d(c, 0);
					d.insert(d.end(), dg - c, j);
					ds.push_back(d);
				}
		}
	}
	for (int w : weights)
		for (const auto& k : kernels)
		{
			double lnL = 0;
			for (int i = 1; i <= 4; ++i) lnL += k[i - 1] * i * std::log((double)i);
			for (int sgn : { 1, -1 })
				for (int a = -amax; a <= amax; ++a)
					for (int b = -bmax; b <= bmax; ++b)
					{
						const double lz = lnL + a * std::log(2.0) + b * std::log(3.0);
						if (lz < std::log(1e-6) || lz > std::log(0.5) + 1e-9) continue;
						++nGroups;
						for (const auto& D : Dsets[w])
						{
							Fam f; f.e[0] = k[0]; f.e[1] = k[1]; f.e[2] = k[2]; f.e[3] = k[3];
							f.sign = sgn; f.a = a; f.b = b; f.D = D; f.w = w; f.mode = 0;
							jobs.push_back(f); ++perW[w];
						}
					}
		}
	std::cout << "KERNELS = " << kernels.size() << " (complexity cap " << cap << ")" << std::endl;
	for (int w : weights) std::cout << "FAMILIES w=" << w << ": " << perW[w] << " (D sets " << Dsets[w].size() << ")" << std::endl;
	std::cout << "TOTAL FAMILIES = " << jobs.size() << ", (w,kernel,z) groups = " << nGroups << "  (elapsed " << elapsed() << " s)" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done, elapsed " << elapsed() << " s" << std::endl; return; }

	// ---- validations
	auto mkFam = [](std::array<int, 4> e, int sign, int a, int b, std::vector<int> D, int w, int mode)
	{
		Fam f; for (int i = 0; i < 4; ++i) f.e[i] = e[i];
		f.sign = sign; f.a = a; f.b = b; std::sort(D.begin(), D.end()); f.D = D; f.w = w; f.mode = mode; return f;
	};
	auto inEnum = [&](const Fam& f)
	{
		for (const auto& j : jobs)
			if (j.w == f.w && j.mode == 0 && std::equal(f.e, f.e + 4, j.e) && j.sign == f.sign && j.a == f.a && j.b == f.b && j.D == f.D) return true;
		return false;
	};
	struct Val { std::string name; Fam f; int expect; };
	std::vector<Val> vals;
	vals.push_back({ "V1 Apery (2/5 zeta3)", mkFam({ 2,-1,0,0 }, -1, 0, 0, { 0,0,0 }, 3, 0), 0 });
	vals.push_back({ "V2 Amdeberhan zeta3", mkFam({ 3,0,-1,0 }, -1, 0, 0, { 0,0,0,1,1 }, 3, 0), 0 });
	vals.push_back({ "V3 Amdeberhan-Zeilberger zeta3", mkFam({ 10,-5,0,0 }, -1, 0, 0, { 2,2,2,2,2 }, 3, 0), 0 });
	vals.push_back({ "V4 Comtet weight 4: sum 1/(n^4 C(2n,n)) = 17 pi^4/3240", mkFam({ 2,-1,0,0 }, 1, 0, 0, { 0,0,0,0 }, 4, 1), 1 });
	vals.push_back({ "V5 planted w=5: target := 3*S0+S1 of K=n!^2/(2n)!, z=1, D=n^6", mkFam({ 2,-1,0,0 }, 1, 0, 0, { 0,0,0,0,0,0 }, 5, 2), 2 });
	vals.push_back({ "V6 peeling test (w=0 hack, target pi^4): telescoping sum u_n (3n+1)/(2(2n+1)) = 1 gives basis-only relation 3*S1+S0-2*1 = 0", mkFam({ 2,-1,0,0 }, 1, 0, 0, { 2 }, 0, 1), 3 });
	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS =====" << std::endl;
		{
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			const Consts& C3 = constsFor(3, digits);
			const bool oldC = std::getenv("ZETA_HYP_OLDCOLS") && std::atoi(std::getenv("ZETA_HYP_OLDCOLS")) != 0;
			const mpreal cl = oldC ? C3.v[5] / (mpfr::sqrt(mpreal(3)) * mpfr::const_pi()) : C3.v[5] / mpfr::const_pi(); // new basis: index 5 = pi*Cl2(pi/3)
			std::cout << "Cl2(pi/3) = " << cl.toString(25) << "  (expect 1.014941606409653625021...)" << std::endl;
		}
		for (const auto& v : vals)
		{
			if (std::find(weights.begin(), weights.end(), v.f.w) == weights.end() && v.f.mode == 0) continue;
			if (v.expect == 2 && std::find(weights.begin(), weights.end(), 5) == weights.end()) continue;
			++vTotal;
			const Res r = runFam(v.f, digits);
			bool pass = !r.evalFail && r.zetaRel && r.verified;
			if (v.expect == 3) pass = !r.evalFail && !r.zetaRel && r.peels == 1 && !r.constOnly && r.haveNb;
			if (v.expect == 1) { // 17 pi^4 and 3240 S0
				pass = pass && r.relInts.size() == 3 && r.relInts[1] == 0 && ((std::llabs(r.relInts[0]) == 17 && std::llabs(r.relInts[2]) == 3240));
			}
			std::cout << (pass ? "PASS " : "FAIL ") << v.name << " [" << FamLabel(v.f) << "]" << (v.expect == 0 ? (inEnum(v.f) ? " (in enumeration)" : " (NOT in enumeration!)") : "") << std::endl;
			std::cout << "   zetaRel=" << r.zetaRel << " verified=" << r.verified << " peels=" << r.peels << " relation: " << r.rel << "  [" << r.secs << " s]" << std::endl;
			if (!r.basisRel.empty()) std::cout << "   first basis-only relation: " << r.basisRel << std::endl;
			if (pass) ++vPass;
		}
		std::cout << "VALIDATION: " << vPass << "/" << vTotal << " PASS" << std::endl;
	}

	// ---- main run
	size_t lo = (size_t)std::min<long>(skipDone, (long)jobs.size());
	std::vector<size_t> ids;
	for (size_t i = lo; i < jobs.size(); i += (size_t)stride) { ids.push_back(i); if (maxJobs >= 0 && (long)ids.size() >= maxJobs) break; }
	std::cout << "\nRUN: " << ids.size() << " families (SKIP_DONE=" << skipDone << ", STRIDE=" << stride << ", MAXJOBS=" << maxJobs << ")" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nFail = 0, nConstOnly = 0, nPeeled = 0;
	mpreal minNb; bool haveNb = false; std::string minNbFam;
	std::atomic<long long> done{ 0 };
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t k; (k = next++) < ids.size();)
					{
						const Fam& f = jobs[ids[k]];
						const Res r = runFam(f, digits);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						if (r.evalFail) ++nFail;
						else
						{
							if (r.peels > 0) { ++nBasis; nPeeled += r.peels; std::cout << "BASIS-ONLY (peels " << r.peels << ") [" << FamLabel(f) << "]: " << r.basisRel << std::endl; }
							if (r.constOnly) { ++nConstOnly; std::cout << "CONST-ONLY relation [" << FamLabel(f) << "]: " << r.rel << std::endl; }
							if (r.zetaRel)
							{
								(r.verified ? nReal : nSpur) += 1;
								std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] job #" << ids[k] << " [" << FamLabel(f) << "]: " << r.rel << " = 0" << std::endl;
							}
							else if (r.haveNb && (!haveNb || r.normBound < minNb)) { minNb = r.normBound; haveNb = true; minNbFam = FamLabel(f); }
						}
						const long long dn = ++done;
						if (progEvery > 0 && dn % progEvery == 0)
							std::cout << "PROGRESS " << dn << "/" << ids.size() << " done, REAL " << nReal << ", spurious " << nSpur << ", basis-only " << nBasis << ", min normBound " << (haveNb ? minNb.toString("%.3Re") : "-")
								<< ", elapsed " << elapsed() << " s" << std::endl;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== SUMMARY: families run " << done << " of " << jobs.size() << ", validation " << vPass << "/" << vTotal << " PASS, REAL hits " << nReal << ", spurious " << nSpur
		<< ", basis-only " << nBasis << " (peeled columns " << nPeeled << "), const-only " << nConstOnly << ", eval failures " << nFail
		<< "; min normBound " << (haveNb ? minNb.toString("%.3Re") : "-") << (haveNb ? " at [" + minNbFam + "]" : std::string())
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// Extension: A1 = new z values (|a|<=4,|b|<=3 minus the already-done z in {+-1,+-2,+-1/2}); A2 = harmonic-weighted columns for zeta(5).
void test_pslq_zeta_hypergeometric_series_ext(int digits)
{
	using namespace hyp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_HYP_THREADS", 10));
	digits = (int)envInt("ZETA_HYP_DIGITS", digits);
	const bool countOnly = envInt("ZETA_HYP_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_HYP_NOVAL", 0) != 0;
	const long maxJobs = envInt("ZETA_HYP_MAXJOBS", -1), skipDone = envInt("ZETA_HYP_SKIP_DONE", 0), progEvery = envInt("ZETA_HYP_PROGRESS", 2000), stride = std::max(1L, envInt("ZETA_HYP_STRIDE", 1));
	const int amax = (int)envInt("ZETA_HYP_AMAX", 1), bmax = (int)envInt("ZETA_HYP_BMAX", 1), cap = (int)envInt("ZETA_HYP_CAP", 20);
	const int partMask = (int)envInt("ZETA_HYP_PARTS", 3); // bit0: A1, bit1: A2
	const int a2ExtraZ = (int)envInt("ZETA_HYP_A2_EXTRAZ", 0), a2Restr7 = (int)envInt("ZETA_HYP_A2_RESTR7", 1), a1Restr5 = (int)envInt("ZETA_HYP_A1_RESTR_W5", 0), a1FullW1 = (int)envInt("ZETA_HYP_A1_FULLW1", 0), a1Restr2 = (int)envInt("ZETA_HYP_A1_RESTR2", 0);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_hypergeometric_series_ext_" << digits << "digits.txt" << std::endl;
	std::cout << "EXT: A1 = new z (|a|<=" << amax << ", |b|<=" << bmax << ", excluding |a|<=1,b=0), w=3,5, D deg w,w+1 (<=2 types) + restricted w+2 (w=3" << (a1Restr5 ? ",5" : "") << "); "
		"A2 = w=5 harmonic columns T_k=sum t_n n^(k+2) H_{n-1}^(2), D contains n, deg 5,6 (+restricted 7=" << a2Restr7 << "), z in {+-1,+-2,+-1/2}" << (a2ExtraZ ? " plus A1 z" : "") << "; PSLQ m2l, " << digits << " digits" << std::endl;

	std::vector<std::array<int, 4>> kernels;
	for (int e1 = -10; e1 <= 10; ++e1) for (int e2 = -5; e2 <= 5; ++e2) for (int e3 = -3; e3 <= 3; ++e3) for (int e4 = -2; e4 <= 2; ++e4)
	{
		if (e1 + 2 * e2 + 3 * e3 + 4 * e4 != 0 || (!e1 && !e2 && !e3 && !e4)) continue;
		if (std::abs(e1) + 2 * std::abs(e2) + 3 * std::abs(e3) + 4 * std::abs(e4) > cap) continue;
		kernels.push_back({ e1, e2, e3, e4 });
	}
	auto restrictedDs = [](int dg, std::vector<std::vector<int>>& ds, bool needN)
	{
		for (int i = (needN ? 0 : 0); i < 11; ++i) if (!needN || i == 0) ds.push_back(std::vector<int>(dg, i));
		for (int j = 1; j < 11; ++j) for (int c = 1; c < dg; ++c) { std::vector<int> d(c, 0); d.insert(d.end(), dg - c, j); ds.push_back(d); }
	};
	std::map<int, std::vector<std::vector<int>>> A1D;
	for (int w : { 3, 5 })
	{
		auto& ds = A1D[w];
		addDs(w, 2, ds);
		if (a1FullW1) addDs(w + 1, 2, ds); else restrictedDs(w + 1, ds, false);
		if ((w == 3 && a1Restr2) || a1Restr5) restrictedDs(w + 2, ds, false);
	}
	std::vector<std::vector<int>> A2D; // contain n
	{
		std::vector<std::vector<int>> tmp;
		addDs(5, 2, tmp); addDs(6, 2, tmp);
		if (a2Restr7) restrictedDs(7, tmp, false);
		for (auto& d : tmp) if (std::find(d.begin(), d.end(), 0) != d.end()) A2D.push_back(d);
	}
	std::vector<Fam> jobs;
	std::vector<char> partOf;
	long long cntPart[3] = { 0, 0, 0 }, groups[3] = { 0, 0, 0 };
	for (int part = 1; part <= 2; ++part)
	{
		if (!(partMask & part)) continue;
		for (int w : { 3, 5 })
		{
			if (part == 2 && w == 3) continue;
			for (const auto& k : kernels)
			{
				double lnL = 0;
				for (int i = 1; i <= 4; ++i) lnL += k[i - 1] * i * std::log((double)i);
				for (int sgn : { 1, -1 })
					for (int a = -amax; a <= amax; ++a)
						for (int b = -bmax; b <= bmax; ++b)
						{
							const bool done = std::abs(a) <= 1 && b == 0;
							if (part == 1 && done) continue;
							if (part == 2 && !done && !a2ExtraZ) continue;
							const double lz = lnL + a * std::log(2.0) + b * std::log(3.0);
							if (lz < std::log(1e-6) || lz > std::log(0.5) + 1e-9) continue;
							++groups[part];
							const auto& Ds = part == 1 ? A1D[w] : A2D;
							for (const auto& D : Ds)
							{
								Fam f; f.e[0] = k[0]; f.e[1] = k[1]; f.e[2] = k[2]; f.e[3] = k[3];
								f.sign = sgn; f.a = a; f.b = b; f.D = D; f.w = w; f.mode = 0; f.harm = (part == 2);
								jobs.push_back(f); partOf.push_back((char)part); ++cntPart[part];
							}
						}
			}
		}
	}
	std::cout << "KERNELS = " << kernels.size() << "; A1 D sets w=3: " << A1D[3].size() << ", w=5: " << A1D[5].size() << "; A2 D sets: " << A2D.size() << std::endl;
	std::cout << "FAMILIES A1 = " << cntPart[1] << " (groups " << groups[1] << "), A2 = " << cntPart[2] << " (groups " << groups[2] << "), TOTAL = " << jobs.size() << "  (elapsed " << elapsed() << " s)" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done, elapsed " << elapsed() << " s" << std::endl; return; }

	auto mkFam = [](std::array<int, 4> e, int sign, int a, int b, std::vector<int> D, int w, int mode, bool harm = false)
	{
		Fam f; for (int i = 0; i < 4; ++i) f.e[i] = e[i];
		f.sign = sign; f.a = a; f.b = b; std::sort(D.begin(), D.end()); f.D = D; f.w = w; f.mode = mode; f.harm = harm; return f;
	};
	auto inEnum = [&](const Fam& f)
	{
		for (size_t i = 0; i < jobs.size(); ++i)
		{
			const Fam& j = jobs[i];
			if (j.w == f.w && j.mode == 0 && j.harm == f.harm && std::equal(f.e, f.e + 4, j.e) && j.sign == f.sign && j.a == f.a && j.b == f.b && j.D == f.D) return true;
		}
		return false;
	};
	struct Val { std::string name; Fam f; int expect; };
	std::vector<Val> vals;
	vals.push_back({ "V1 Apery (standalone, z=-1 outside A1)", mkFam({ 2,-1,0,0 }, -1, 0, 0, { 0,0,0 }, 3, 0), 0 });
	vals.push_back({ "V2 Amdeberhan zeta3 (standalone)", mkFam({ 3,0,-1,0 }, -1, 0, 0, { 0,0,0,1,1 }, 3, 0), 0 });
	vals.push_back({ "V3 Amdeberhan-Zeilberger zeta3 (standalone)", mkFam({ 10,-5,0,0 }, -1, 0, 0, { 2,2,2,2,2 }, 3, 0), 0 });
	vals.push_back({ "V6 peeling test (w=0 hack, target pi^4)", mkFam({ 2,-1,0,0 }, 1, 0, 0, { 2 }, 0, 1), 3 });
	vals.push_back({ "V7 Koecher zeta5 = 2*sum(-1)^(n+1)/(n^5 C) - 5/2 sum (-1)^(n+1) H^(2)_(n-1)/(n^3 C): expect 2*zeta5 + 4*S0 - 5*T0", mkFam({ 2,-1,0,0 }, -1, 0, 0, { 0,0,0,0,0 }, 5, 0, true), 4 });
	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS =====" << std::endl;
		for (const auto& v : vals)
		{
			++vTotal;
			const Res r = runFam(v.f, digits);
			bool pass = !r.evalFail && r.zetaRel && r.verified;
			if (v.expect == 3) pass = !r.evalFail && !r.zetaRel && r.peels == 1 && !r.constOnly && r.haveNb;
			std::cout << (pass ? "PASS " : "FAIL ") << v.name << " [" << FamLabel(v.f) << "]" << ((v.expect == 4) ? (inEnum(v.f) ? " (in A2 enumeration)" : " (NOT in enumeration!)") : "") << std::endl;
			std::cout << "   zetaRel=" << r.zetaRel << " verified=" << r.verified << " peels=" << r.peels << " relation: " << r.rel << "  [" << r.secs << " s]" << std::endl;
			if (pass) ++vPass;
		}
		std::cout << "VALIDATION: " << vPass << "/" << vTotal << " PASS" << std::endl;
	}

	size_t lo = (size_t)std::min<long>(skipDone, (long)jobs.size());
	std::vector<size_t> ids;
	for (size_t i = lo; i < jobs.size(); i += (size_t)stride) { ids.push_back(i); if (maxJobs >= 0 && (long)ids.size() >= maxJobs) break; }
	std::cout << "\nRUN: " << ids.size() << " families (SKIP_DONE=" << skipDone << ", STRIDE=" << stride << ", MAXJOBS=" << maxJobs << ")" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nFail = 0, nConstOnly = 0, nPeeled = 0;
	long long realPart[3] = { 0, 0, 0 };
	std::set<std::string> hitGroups;
	mpreal minNb[3]; bool haveNb[3] = { false, false, false };
	std::atomic<long long> done{ 0 };
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t k; (k = next++) < ids.size();)
					{
						const Fam& f = jobs[ids[k]];
						const int pt = partOf[ids[k]];
						const Res r = runFam(f, digits);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						if (r.evalFail) ++nFail;
						else
						{
							if (r.peels > 0) { ++nBasis; nPeeled += r.peels; std::cout << "BASIS-ONLY (peels " << r.peels << ") [" << FamLabel(f) << "]: " << r.basisRel << std::endl; }
							if (r.constOnly) { ++nConstOnly; std::cout << "CONST-ONLY relation [" << FamLabel(f) << "]: " << r.rel << std::endl; }
							if (r.zetaRel)
							{
								(r.verified ? nReal : nSpur) += 1;
								if (r.verified) ++realPart[pt];
								std::string g = "A" + std::to_string(pt) + " w=" + std::to_string(f.w) + " K=" + KLabel(f.e) + " z=" + (f.sign < 0 ? "-" : "+") + "2^" + std::to_string(f.a) + "*3^" + std::to_string(f.b);
								hitGroups.insert(g);
								std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] part A" << pt << " job #" << ids[k] << " [" << FamLabel(f) << "]: " << r.rel << " = 0" << std::endl;
							}
							else if (r.haveNb && (!haveNb[pt] || r.normBound < minNb[pt])) { minNb[pt] = r.normBound; haveNb[pt] = true; }
						}
						const long long dn = ++done;
						if (progEvery > 0 && dn % progEvery == 0)
							std::cout << "PROGRESS " << dn << "/" << ids.size() << " done, REAL " << nReal << ", spurious " << nSpur << ", basis-only " << nBasis << ", elapsed " << elapsed() << " s" << std::endl;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\nHIT GROUPS (K,z) with a REAL or spurious hit: " << hitGroups.size() << std::endl;
	for (auto& g : hitGroups) std::cout << "  " << g << std::endl;
	std::cout << "\n===== SUMMARY: families run " << done << " of " << jobs.size() << ", validation " << vPass << "/" << vTotal << " PASS, REAL hits " << nReal << " (A1 " << realPart[1] << ", A2 " << realPart[2] << "), spurious " << nSpur
		<< ", basis-only " << nBasis << " (peeled columns " << nPeeled << "), const-only " << nConstOnly << ", eval failures " << nFail
		<< "; min normBound A1 " << (haveNb[1] ? minNb[1].toString("%.3Re") : "-") << " A2 " << (haveNb[2] ? minNb[2].toString("%.3Re") : "-")
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===================== BBP-type formulas: zeta(s) vs sum_k b^-k/(mk+j)^s =====================
namespace bbp
{
	struct Job { long long b; int p; int m; int s; int mode; int pure = 0; }; // mode 0: zeta(s); 1: pi (s=1, no consts); 2: pi^2 (s=2, no consts); 3: planted 3*S1-S5 (consts kept)
	struct Res
	{
		bool evalFail = false, zetaRel = false, verified = false, constOnly = false;
		int peels = 0, n = 0;
		std::string rel, basisRel;
		mpreal normBound; bool haveNb = false;
		double secs = 0;
	};
	// zeta(s) from data/zeta (10000 digits) when possible: mpfr::zeta is very slow for integer s at thousands of digits
	mpreal zetaVal(int s)
	{
		static std::map<int, std::string> cache;
		static std::mutex mu;
		std::string str;
		{
			std::lock_guard<std::mutex> lk(mu);
			auto it = cache.find(s);
			if (it == cache.end())
			{
				std::string txt;
				std::ifstream f("data/zeta/zeta" + std::to_string(s) + ".txt");
				std::string line;
				while (f && std::getline(f, line)) for (char c : line) if (std::isdigit((unsigned char)c) || c == '.') txt += c;
				it = cache.emplace(s, txt).first;
			}
			str = it->second;
		}
		const mp_prec_t bits = mpreal::get_default_prec();
		if (!str.empty() && (double)str.size() * 3.3219 > (double)bits + 64) return mpreal(str, bits, 10);
		return mpfr::zeta(mpreal(s));
	}
	bool isPow3(long long b) { b = b < 0 ? -b : b; while (b % 3 == 0) b /= 3; return b == 1; }
	int nCols(int s, bool withL3, int m) // 1 + #constants + m
	{
		int c = 0;
		for (int e = 0; 5 * e <= s; ++e)
			for (int d = 0; 3 * d + 5 * e <= s; ++d)
			{
				const int r = s - 3 * d - 5 * e;
				if (r == 0 && ((d == 1 && e == 0 && s == 3) || (d == 0 && e == 1 && s == 5))) continue;
				c += withL3 ? (r + 1) * (r + 2) / 2 : r + 1;
			}
		return 1 + c + m;
	}
	std::string JobLabel(const Job& j)
	{
		return "b=" + std::to_string(j.b) + " m=" + std::to_string(j.m) + " s=" + std::to_string(j.s) + (j.mode ? " mode=" + std::to_string(j.mode) : std::string());
	}
	// weight-s monomials in pi, log2, [log3], zeta3, zeta5 (target zeta(s) itself is never generated: generators are only zeta3, zeta5 and
	// zeta(s) would need to be a bare generator; it is skipped explicitly)
	void constantsFor(int s, bool withL3, std::vector<mpreal>& v, std::vector<std::string>& lab)
	{
		const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2)), l3 = mpfr::log(mpreal(3)), z3 = zetaVal(3), z5 = zetaVal(5);
		for (int e = 0; 5 * e <= s; ++e)
			for (int d = 0; 3 * d + 5 * e <= s; ++d)
			{
				const int r = s - 3 * d - 5 * e;
				if (r == 0 && ((d == 1 && e == 0 && s == 3) || (d == 0 && e == 1 && s == 5))) continue; // the target itself
				for (int c = 0; c <= (withL3 ? r : 0); ++c)
					for (int b = 0; b + c <= r; ++b)
					{
						const int a = r - b - c;
						mpreal x = mpfr::pow(pi, mpreal(a)) * mpfr::pow(l2, mpreal(b)) * mpfr::pow(l3, mpreal(c)) * mpfr::pow(z3, mpreal(d)) * mpfr::pow(z5, mpreal(e));
						std::string l;
						auto add = [&](const std::string& nm, int k) { if (!k) return; l += (l.empty() ? "" : "*") + nm + (k > 1 ? "^" + std::to_string(k) : std::string()); };
						add("pi", a); add("L2", b); add("L3", c); add("z3", d); add("z5", e);
						v.push_back(x); lab.push_back(l);
					}
			}
	}
	// pure pi^a*log2^b monomials with a+b=s (evenOnly: only even a)
	void constantsPure(int s, bool evenOnly, std::vector<mpreal>& v, std::vector<std::string>& lab)
	{
		const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2));
		for (int a = s; a >= 0; --a)
		{
			if (evenOnly && (a & 1)) continue;
			const int b = s - a;
			v.push_back(mpfr::pow(pi, mpreal(a)) * mpfr::pow(l2, mpreal(b)));
			lab.push_back((a ? "pi^" + std::to_string(a) : std::string("")) + (a && b ? "*" : "") + (b ? "L2^" + std::to_string(b) : std::string()) + (!a && !b ? "1" : ""));
		}
	}
	// extension (pure==3): add zeta(k)*pi^a*log2^b, k odd, 3<=k<s, a+b=s-k
	void constantsExt(int s, std::vector<mpreal>& v, std::vector<std::string>& lab)
	{
		const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2));
		for (int k = 3; k < s; k += 2)
		{
			const mpreal z = zetaVal(k);
			for (int a = s - k; a >= 0; --a)
			{
				const int b = s - k - a;
				v.push_back(z * mpfr::pow(pi, mpreal(a)) * mpfr::pow(l2, mpreal(b)));
				lab.push_back("z" + std::to_string(k) + "*pi^" + std::to_string(a) + "*L2^" + std::to_string(b));
			}
		}
	}
	bool buildVec(const Job& J, int digits, std::vector<mpreal>& vec, std::vector<std::string>& lab, int& nbase)
	{
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 192);
		const double lb = std::log((double)std::llabs(J.b));
		const long K = (long)std::ceil((digits + 8) * std::log(10.0) / lb) + 2;
		std::vector<mpreal> S(J.m, mpreal(0));
		mpreal pw = 1;
		const mpreal ib = mpreal(1) / mpreal(J.b);
		for (long k = 0; k <= K; ++k)
		{
			for (int j = 1; j <= J.m; ++j)
			{
				mpreal d = mpreal(1) / mpreal((long)J.m * k + j), t = d;
				for (int i = 1; i < J.s; ++i) t *= d;
				S[j - 1] += pw * t;
			}
			pw *= ib;
		}
		auto rnd = [&](const mpreal& x) { mpreal o; o.set_prec(bits); o = x; return o; };
		vec.clear(); lab.clear();
		std::vector<mpreal> cv; std::vector<std::string> cl;
		if (J.mode == 0 || J.mode == 3) { if (J.pure) { constantsPure(J.s, J.pure == 2, cv, cl); if (J.pure == 3) constantsExt(J.s, cv, cl); } else constantsFor(J.s, isPow3(J.b), cv, cl); }
		mpreal target; std::string tl;
		if (J.mode == 0) { target = zetaVal(J.s); tl = "zeta(" + std::to_string(J.s) + ")"; }
		else if (J.mode == 1) { target = mpfr::const_pi(); tl = "pi"; }
		else if (J.mode == 2) { target = mpfr::pow(mpfr::const_pi(), mpreal(2)); tl = "pi^2"; }
		else { target = 3 * S[0] - S[4]; tl = "planted(3*S1-S5)"; }
		vec.push_back(rnd(target)); lab.push_back(tl);
		for (size_t i = 0; i < cv.size(); ++i) { vec.push_back(rnd(cv[i])); lab.push_back(cl[i]); }
		nbase = (int)vec.size();
		for (int j = 0; j < J.m; ++j) { vec.push_back(rnd(S[j])); lab.push_back("S" + std::to_string(j + 1)); }
		mpreal::set_default_prec(saved);
		return true;
	}
	Res runJob(const Job& J, int digits, int maxPeels)
	{
		Res R;
		const auto t0 = std::chrono::steady_clock::now();
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		std::vector<mpreal> vec; std::vector<std::string> lab; int nbase = 0;
		buildVec(J, digits, vec, lab, nbase);
		R.n = (int)vec.size();
		std::vector<int> active;
		for (int i = 0; i < (int)vec.size(); ++i) active.push_back(i);
		while (true)
		{
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			std::vector<mpreal> x; std::vector<std::string> xl;
			for (int c : active) { x.push_back(vec[c]); xl.push_back(lab[c]); }
			const PslqResult r = pslq(x);
			if (r.status != PslqResult::Status::Found) { R.normBound = r.normBound; R.haveNb = true; break; }
			R.rel = hyp::relString(r.relation, xl);
			if (r.relation[0] != 0)
			{
				R.zetaRel = true;
				std::vector<mpreal> v2; std::vector<std::string> l2; int nb2;
				mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
				buildVec(J, 2 * digits, v2, l2, nb2);
				mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
				mpreal s = 0;
				for (size_t i = 0; i < active.size(); ++i) s += r.relation[i] * v2[active[i]];
				R.verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -1.6 * digits);
				break;
			}
			if (R.peels == 0) R.basisRel = R.rel;
			// peel: drop the highest-index S column involved; else the highest-index constant involved (never the target, which has coefficient 0 here)
			int drop = -1;
			for (int i = (int)active.size() - 1; i >= 1; --i) if (r.relation[i] != 0) { drop = i; break; }
			if (drop < 0 || R.peels >= maxPeels) { R.constOnly = (drop < 0); if (R.peels >= maxPeels) R.constOnly = false; break; }
			active.erase(active.begin() + drop);
			++R.peels;
		}
		mpreal::set_default_prec(saved);
		R.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		return R;
	}
}

void test_pslq_zeta_bbp(int digits, std::vector<int> weights)
{
	using namespace bbp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_BBP_THREADS", 10));
	digits = (int)envInt("ZETA_BBP_DIGITS", digits);
	const bool countOnly = envInt("ZETA_BBP_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_BBP_NOVAL", 0) != 0, noMain = envInt("ZETA_BBP_NOMAIN", 0) != 0;
	const long maxJobs = envInt("ZETA_BBP_MAXJOBS", -1), skipDone = envInt("ZETA_BBP_SKIP_DONE", 0), stride = std::max(1L, envInt("ZETA_BBP_STRIDE", 1));
	const int maxPeels = (int)envInt("ZETA_BBP_MAXPEELS", 20), maxM = (int)envInt("ZETA_BBP_MAXM", 48), max2 = (int)envInt("ZETA_BBP_MAXP2", 24), max3 = (int)envInt("ZETA_BBP_MAXP3", 12), maxN = (int)envInt("ZETA_BBP_MAXN", 0), skipT4 = (int)envInt("ZETA_BBP_SKIP_T4", 0);
	const char* onlyEnv = std::getenv("ZETA_BBP_ONLY"); // comma separated "b:m:s"
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_bbp_" << digits << "digits.txt" << std::endl;
	std::cout << "BBP-type: S_j = sum_k b^-k/(mk+j)^s, j=1..m; columns [zeta(s), weight-s monomials in pi,log2,(log3 if b=+-3^p),zeta3,zeta5 (minus zeta(s)), S_1..S_m]; "
		"b=+-2^p (p<=" << max2 << "), +-3^p (p<=" << max3 << "), m in {p,2p,3p,4p}, m<=" << maxM << "; PSLQ m2l, " << digits << " digits, peeling (max " << maxPeels << "), MAXN=" << maxN << " SKIP_T4=" << skipT4 << std::endl;
	{
		std::vector<mpreal> v; std::vector<std::string> l;
		mpreal::set_default_prec(mpfr::digits2bits(60));
		for (int s : weights)
		{
			for (bool w3 : { false, true })
			{
				v.clear(); l.clear(); constantsFor(s, w3, v, l);
				std::cout << "CONSTANTS s=" << s << (w3 ? " (with log3)" : "") << ": " << l.size() << " :";
				for (auto& x : l) std::cout << " " << x;
				std::cout << std::endl;
			}
		}
		mpreal::set_default_prec(savedPrec);
	}

	std::vector<Job> jobs;
	std::set<std::string> only;
	if (onlyEnv) { std::stringstream ss(onlyEnv); std::string t; while (std::getline(ss, t, ',')) only.insert(t); }
	for (int base : { 2, 3 })
		for (int p = 1; p <= (base == 2 ? max2 : max3); ++p)
		{
			long long bp = 1; for (int i = 0; i < p; ++i) bp *= base;
			for (int t = 1; t <= 4; ++t)
			{
				const int m = t * p;
				if (m > maxM || (skipT4 && t == 4)) continue;
				for (int sg : { 1, -1 })
					for (int s : weights)
					{
						Job j{ sg * bp, p, m, s, 0 };
						if (maxN > 0 && nCols(s, isPow3(j.b), m) > maxN) continue;
						if (!only.empty() && !only.count(std::to_string(j.b) + ":" + std::to_string(m) + ":" + std::to_string(s))) continue;
						jobs.push_back(j);
					}
			}
		}
	std::map<int, int> perS; for (auto& j : jobs) ++perS[j.s];
	std::cout << "TOTAL JOBS = " << jobs.size(); for (auto& kv : perS) std::cout << ", s=" << kv.first << ": " << kv.second;
	std::cout << "  (elapsed " << elapsed() << " s)" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS =====" << std::endl;
		struct Val { std::string name; Job j; bool count; };
		std::vector<Val> vals = {
			{ "V1 BBP pi (b=16,m=8,s=1, no consts)", Job{ 16, 4, 8, 1, 1 }, true },
			{ "V2 BBP pi^2 (b=64,m=6,s=2, no consts)", Job{ 64, 6, 6, 2, 2 }, true },
			{ "V3 Broadhurst zeta(3) (b=2^12,m=24,s=3)", Job{ 4096, 12, 24, 3, 0 }, true },
			{ "V3b Broadhurst-type zeta(5) (b=2^12,m=24,s=5) [informational]", Job{ 4096, 12, 24, 5, 0 }, false },
			{ "V4 planted 3*S1-S5 as target (b=64,m=12,s=3, with consts)", Job{ 64, 6, 12, 3, 3 }, true },
			{ "V4b planted 3*S1-S5 as target (b=-8,m=6,s=5, with consts)", Job{ -8, 3, 6, 5, 3 }, true },
		};
		for (auto& v : vals)
		{
			const Res r = runJob(v.j, digits, maxPeels);
			const bool pass = r.zetaRel && r.verified;
			std::cout << (v.count ? (pass ? "PASS " : "FAIL ") : (pass ? "INFO-FOUND " : "INFO-NOTFOUND ")) << v.name << "  n=" << r.n << " peels=" << r.peels << " verified=" << r.verified << " [" << r.secs << " s]" << std::endl;
			std::cout << "   relation: " << r.rel << std::endl;
			if (!r.zetaRel && r.haveNb) std::cout << "   normBound " << r.normBound.toString("%.3Re") << std::endl;
			if (!r.basisRel.empty() && r.zetaRel) std::cout << "   first basis-only relation: " << r.basisRel << std::endl;
			if (v.count) { ++vTotal; if (pass) ++vPass; }
		}
		std::cout << "VALIDATION: " << vPass << "/" << vTotal << " PASS" << std::endl;
	}
	if (noMain) return;

	std::vector<size_t> ids;
	for (size_t i = (size_t)std::min<long>(skipDone, (long)jobs.size()); i < jobs.size(); i += (size_t)stride) { ids.push_back(i); if (maxJobs >= 0 && (long)ids.size() >= maxJobs) break; }
	if (envInt("ZETA_BBP_SORT", 1)) // heavy jobs first
		std::stable_sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return jobs[a].m + jobs[a].s * 3 + (isPow3(jobs[a].b) ? 20 : 0) > jobs[b].m + jobs[b].s * 3 + (isPow3(jobs[b].b) ? 20 : 0); });
	std::cout << "\nRUN: " << ids.size() << " jobs" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nPeeled = 0, nConstOnly = 0;
	mpreal minNb; bool haveNb = false; std::string minNbJob;
	std::atomic<long long> done{ 0 };
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t k; (k = next++) < ids.size();)
					{
						const Job& J = jobs[ids[k]];
						const Res r = runJob(J, digits, maxPeels);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						if (r.peels > 0) { ++nBasis; nPeeled += r.peels; std::cout << "BASIS-ONLY (peels " << r.peels << ") [" << JobLabel(J) << "]: " << r.basisRel << std::endl; }
						if (r.constOnly) { ++nConstOnly; std::cout << "CONST-ONLY (peeling stopped) [" << JobLabel(J) << "]: " << r.rel << std::endl; }
						if (r.zetaRel)
						{
							(r.verified ? nReal : nSpur) += 1;
							std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] [" << JobLabel(J) << "] n=" << r.n << " peels=" << r.peels << " [" << r.secs << " s]: " << r.rel << " = 0" << std::endl;
						}
						else if (r.haveNb)
						{
							if (!haveNb || r.normBound < minNb) { minNb = r.normBound; haveNb = true; minNbJob = JobLabel(J); }
							std::cout << "NONE [" << JobLabel(J) << "] n=" << r.n << " peels=" << r.peels << " normBound=" << r.normBound.toString("%.3Re") << " [" << r.secs << " s]" << std::endl;
						}
						++done;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== SUMMARY: jobs run " << done << " of " << jobs.size() << ", validation " << vPass << "/" << vTotal << " PASS, REAL hits " << nReal << ", spurious " << nSpur
		<< ", basis-only jobs " << nBasis << " (peeled columns " << nPeeled << "), const-only/stopped " << nConstOnly
		<< "; min normBound " << (haveNb ? minNb.toString("%.3Re") : "-") << (haveNb ? " at [" + minNbJob + "]" : std::string())
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// zeta(5) only: pure factorial-ratio series with kernels including (5n)!, (6n)! and "natural" z = +-1/(L r) (L = limit of the kernel ratio) plus simple z for the new kernels.
void test_pslq_zeta5_hypergeometric_wide(int digits)
{
	using namespace hyp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_HYP_THREADS", 10));
	digits = (int)envInt("ZETA_HYP_DIGITS", digits);
	const bool countOnly = envInt("ZETA_HYP_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_HYP_NOVAL", 0) != 0;
	const long maxJobs = envInt("ZETA_HYP_MAXJOBS", -1), skipDone = envInt("ZETA_HYP_SKIP_DONE", 0), progEvery = envInt("ZETA_HYP_PROGRESS", 2000), stride = std::max(1L, envInt("ZETA_HYP_STRIDE", 1));
	const int cap = (int)envInt("ZETA_HYP_CAP", 20), e56max = (int)envInt("ZETA_HYP_E56MAX", 2), dMode = (int)envInt("ZETA_HYP_DMODE", 2), simpleZ = (int)envInt("ZETA_HYP_SIMPLEZ", 1);
	std::vector<long> rList;
	{
		std::string rs = std::getenv("ZETA_HYP_RLIST") ? std::getenv("ZETA_HYP_RLIST") : "2,4,8";
		std::stringstream ss(rs); std::string tok;
		while (std::getline(ss, tok, ',')) rList.push_back(std::atol(tok.c_str()));
	}
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta5_hypergeometric_wide_" << digits << "digits.txt" << std::endl;
	std::cout << "zeta(5), K = prod_{i<=6} ((i n)!)^e_i balanced, cap " << cap << ", |e5|,|e6|<=" << e56max << ", z = +-1/(L r), r in list (" << rList.size() << "), simple z {+-1,2,1/2,3,1/3} for new kernels: " << simpleZ
		<< ", D mode " << dMode << "; PSLQ m2l, " << digits << " digits" << std::endl;

	// D sets: mode 0: deg5,6 (<=2 types) + restricted 7; mode 1: deg5 (<=2 types) + restricted 6 + restricted 7; mode 2: restricted 5 + restricted 6
	auto restricted = [](int dg, std::vector<std::vector<int>>& ds)
	{
		for (int i = 0; i < 11; ++i) ds.push_back(std::vector<int>(dg, i));
		for (int j = 1; j < 11; ++j) for (int c = 1; c < dg; ++c) { std::vector<int> d(c, 0); d.insert(d.end(), dg - c, j); ds.push_back(d); }
	};
	std::vector<std::vector<int>> Ds;
	if (dMode == 0) { addDs(5, 2, Ds); addDs(6, 2, Ds); restricted(7, Ds); }
	else if (dMode == 1) { addDs(5, 2, Ds); restricted(6, Ds); restricted(7, Ds); }
	else { restricted(5, Ds); restricted(6, Ds); }

	struct Ker { std::array<int, 6> e; bool old; };
	std::vector<Ker> kernels;
	for (int e1 = -10; e1 <= 10; ++e1) for (int e2 = -5; e2 <= 5; ++e2) for (int e3 = -3; e3 <= 3; ++e3) for (int e4 = -2; e4 <= 2; ++e4)
		for (int e5 = -e56max; e5 <= e56max; ++e5) for (int e6 = -e56max; e6 <= e56max; ++e6)
		{
			if (e1 + 2 * e2 + 3 * e3 + 4 * e4 + 5 * e5 + 6 * e6 != 0) continue;
			if (!e1 && !e2 && !e3 && !e4 && !e5 && !e6) continue;
			const int cx = std::abs(e1) + 2 * std::abs(e2) + 3 * std::abs(e3) + 4 * std::abs(e4) + 5 * std::abs(e5) + 6 * std::abs(e6);
			if (cx > cap) continue;
			const int cOld = std::abs(e1) + 2 * std::abs(e2) + 3 * std::abs(e3) + 4 * std::abs(e4);
			kernels.push_back({ { e1, e2, e3, e4, e5, e6 }, (!e5 && !e6 && cOld <= 20) });
		}
	// already-done z set for old kernels: +-2^a 3^b, |a|<=1, |b|<=1
	std::set<std::string> doneZ;
	for (int a = -1; a <= 1; ++a) for (int b = -1; b <= 1; ++b) { mpq_class q = 1; for (int i = 0; i < std::abs(a); ++i) q *= (a > 0 ? 2 : mpq_class(1, 2)); for (int i = 0; i < std::abs(b); ++i) q *= (b > 0 ? 3 : mpq_class(1, 3)); q.canonicalize(); doneZ.insert(q.get_str()); }
	std::vector<Fam> jobs;
	long long nKerNew = 0, nKerOld = 0, nZ = 0, skipOld = 0;
	for (const auto& k : kernels)
	{
		(k.old ? nKerOld : nKerNew)++;
		mpq_class L = 1;
		double lnL = 0;
		for (int i = 1; i <= 6; ++i)
		{
			mpz_class pw; mpz_ui_pow_ui(pw.get_mpz_t(), (unsigned long)i, (unsigned long)(i * std::abs(k.e[i - 1])));
			if (k.e[i - 1] > 0) L *= pw; else if (k.e[i - 1] < 0) L /= pw;
			lnL += k.e[i - 1] * i * std::log((double)i);
		}
		L.canonicalize();
		std::set<std::string> seen;
		std::vector<mpq_class> zs;
		for (long r : rList) { mpq_class z = 1 / (L * r); z.canonicalize(); if (seen.insert(z.get_str()).second) zs.push_back(z); }
		if (simpleZ && !k.old)
			for (mpq_class z : { mpq_class(1), mpq_class(2), mpq_class(1, 2), mpq_class(3), mpq_class(1, 3) }) if (seen.insert(z.get_str()).second) zs.push_back(z);
		for (const auto& z : zs)
		{
			if (!z.get_num().fits_slong_p() || !z.get_den().fits_slong_p()) continue;
			const long zn = z.get_num().get_si(), zd = z.get_den().get_si();
			if (zn > 1000000000000L || zd > 1000000000000L) continue;
			const double lz = lnL + std::log((double)zn) - std::log((double)zd);
			if (lz < std::log(1e-6) || lz > std::log(0.5) + 1e-9) continue;
			if (k.old && doneZ.count(z.get_str())) { ++skipOld; continue; }
			for (int sgn : { 1, -1 })
			{
				if (k.old && false) continue;
				++nZ;
				for (const auto& D : Ds)
				{
					Fam f; for (int i = 0; i < 4; ++i) f.e[i] = k.e[i];
					f.e5 = k.e[4]; f.e6 = k.e[5]; f.sign = sgn; f.a = 0; f.b = 0; f.zn = zn; f.zd = zd; f.D = D; f.w = 5; f.mode = 0;
					jobs.push_back(f);
				}
			}
		}
	}
	std::cout << "KERNELS = " << kernels.size() << " (new with e5/e6: " << nKerNew << ", old-type: " << nKerOld << "); D sets " << Ds.size() << "; (K,z,sign) groups " << nZ << " (skipped old-kernel done-z: " << skipOld << ")" << std::endl;
	std::cout << "TOTAL FAMILIES = " << jobs.size() << "  (elapsed " << elapsed() << " s)" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done, elapsed " << elapsed() << " s" << std::endl; return; }

	auto mkFam = [](std::array<int, 4> e, int sign, int a, int b, std::vector<int> D, int w, int mode, int e5 = 0, long zn = 0, long zd = 1)
	{
		Fam f; for (int i = 0; i < 4; ++i) f.e[i] = e[i];
		f.sign = sign; f.a = a; f.b = b; std::sort(D.begin(), D.end()); f.D = D; f.w = w; f.mode = mode; f.e5 = e5; f.zn = zn; f.zd = zd; return f;
	};
	auto inEnum = [&](const Fam& f)
	{
		for (const auto& j : jobs)
			if (j.w == f.w && j.mode == 0 && std::equal(f.e, f.e + 4, j.e) && j.e5 == f.e5 && j.e6 == f.e6 && j.sign == f.sign && j.zn == f.zn && j.zd == f.zd && j.D == f.D) return true;
		return false;
	};
	struct Val { std::string name; Fam f; int expect; };
	std::vector<Val> vals;
	vals.push_back({ "V1 Apery (standalone)", mkFam({ 2,-1,0,0 }, -1, 0, 0, { 0,0,0 }, 3, 0), 0 });
	vals.push_back({ "V3 Amdeberhan-Zeilberger zeta3 (standalone)", mkFam({ 10,-5,0,0 }, -1, 0, 0, { 2,2,2,2,2 }, 3, 0), 0 });
	vals.push_back({ "V5a planted w=5 with (5n)! kernel: K=n!^5/(5n)!, z=1, target 3*S0+S1, D=n^6", mkFam({ 5,0,0,0 }, 1, 0, 0, { 0,0,0,0,0,0 }, 5, 2, -1, 1, 1), 2 });
	vals.push_back({ "V5b planted w=5 via rational-z path: K=n!^3/(3n)!, z=27/2, D=n^6", mkFam({ 3,0,-1,0 }, 1, 0, 0, { 0,0,0,0,0,0 }, 5, 2, 0, 27, 2), 2 });
	vals.push_back({ "V5c planted w=5 (6n)! kernel with e5=e6 mix: K=n!^2*(2n)!^0*(4n)!^... skipped if invalid", mkFam({ 6,0,0,0 }, 1, 0, 0, { 0,0,0,0,0,0 }, 5, 2, 0, 1, 1), 5 });
	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS =====" << std::endl;
		for (auto& v : vals)
		{
			if (v.expect == 5) { v.f.e[0] = 6; v.f.e6 = -1; v.name = "V5c planted w=5 with (6n)! kernel: K=n!^6/(6n)!, z=1, D=n^6"; v.expect = 2; }
			++vTotal;
			const Res r = runFam(v.f, digits);
			const bool pass = !r.evalFail && r.zetaRel && r.verified;
			std::cout << (pass ? "PASS " : "FAIL ") << v.name << " [" << FamLabel(v.f) << "]" << (v.f.w == 5 ? (inEnum(v.f) ? " (in enumeration)" : " (not in enumeration)") : "") << std::endl;
			std::cout << "   zetaRel=" << r.zetaRel << " verified=" << r.verified << " relation: " << r.rel << "  [" << r.secs << " s]" << std::endl;
			if (pass) ++vPass;
		}
		std::cout << "VALIDATION: " << vPass << "/" << vTotal << " PASS" << std::endl;
	}

	size_t lo = (size_t)std::min<long>(skipDone, (long)jobs.size());
	std::vector<size_t> ids;
	for (size_t i = lo; i < jobs.size(); i += (size_t)stride) { ids.push_back(i); if (maxJobs >= 0 && (long)ids.size() >= maxJobs) break; }
	std::cout << "\nRUN: " << ids.size() << " families (SKIP_DONE=" << skipDone << ", STRIDE=" << stride << ", MAXJOBS=" << maxJobs << ")" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nFail = 0, nConstOnly = 0, nPeeled = 0;
	std::set<std::string> hitGroups;
	mpreal minNb; bool haveNb = false; std::string minNbFam;
	std::atomic<long long> done{ 0 };
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t k; (k = next++) < ids.size();)
					{
						const Fam& f = jobs[ids[k]];
						const Res r = runFam(f, digits);
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						if (r.evalFail) ++nFail;
						else
						{
							if (r.peels > 0) { ++nBasis; nPeeled += r.peels; std::cout << "BASIS-ONLY (peels " << r.peels << ") [" << FamLabel(f) << "]: " << r.basisRel << std::endl; }
							if (r.constOnly) { ++nConstOnly; std::cout << "CONST-ONLY relation [" << FamLabel(f) << "]: " << r.rel << std::endl; }
							if (r.zetaRel)
							{
								(r.verified ? nReal : nSpur) += 1;
								Fam g = f; g.D.clear();
								hitGroups.insert(FamLabel(g));
								std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] job #" << ids[k] << " [" << FamLabel(f) << "]: " << r.rel << " = 0" << std::endl;
							}
							else if (r.haveNb && (!haveNb || r.normBound < minNb)) { minNb = r.normBound; haveNb = true; minNbFam = FamLabel(f); }
						}
						const long long dn = ++done;
						if (progEvery > 0 && dn % progEvery == 0)
							std::cout << "PROGRESS " << dn << "/" << ids.size() << " done, REAL " << nReal << ", spurious " << nSpur << ", basis-only " << nBasis << ", elapsed " << elapsed() << " s" << std::endl;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\nHIT GROUPS (K,z): " << hitGroups.size() << std::endl;
	for (auto& g : hitGroups) std::cout << "  " << g << std::endl;
	std::cout << "\n===== SUMMARY: families run " << done << " of " << jobs.size() << ", validation " << vPass << "/" << vTotal << " PASS, REAL hits " << nReal << ", spurious " << nSpur
		<< ", basis-only " << nBasis << " (peeled columns " << nPeeled << "), const-only " << nConstOnly << ", eval failures " << nFail
		<< "; min normBound " << (haveNb ? minNb.toString("%.3Re") : "-") << (haveNb ? " at [" + minNbFam + "]" : std::string())
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// BBP-type search at higher weights s (9..15), pure pi^a*log2^b constants, base +-2^p, m in {p,2p}. digits = minimum; per job D = max(digits, detect*n/0.8) capped (env ZETA_BBP_MAXDIGITS, default 5000).
void test_pslq_zeta_bbp_high(int digits, std::vector<int> weights)
{
	using namespace bbp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_BBP_THREADS", 10));
	digits = (int)envInt("ZETA_BBP_DIGITS", digits);
	const int detect = (int)envInt("ZETA_BBP_DETECT", 50), maxDigits = (int)envInt("ZETA_BBP_MAXDIGITS", 5000), pure = (int)envInt("ZETA_BBP_EXT", 0) ? 3 : ((int)envInt("ZETA_BBP_EVENONLY", 0) ? 2 : 1);
	const bool countOnly = envInt("ZETA_BBP_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_BBP_NOVAL", 0) != 0, noMain = envInt("ZETA_BBP_NOMAIN", 0) != 0;
	const long maxJobs = envInt("ZETA_BBP_MAXJOBS", -1), skipDone = envInt("ZETA_BBP_SKIP_DONE", 0), stride = std::max(1L, envInt("ZETA_BBP_STRIDE", 1));
	const int maxPeels = (int)envInt("ZETA_BBP_MAXPEELS", 20), maxM = (int)envInt("ZETA_BBP_MAXM", 48);
	const char* onlyEnv = std::getenv("ZETA_BBP_ONLY");
	const char* pEnv = std::getenv("ZETA_BBP_PLIST");
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::vector<int> plist = { 4, 6, 8, 10, 12, 16, 18, 20, 24 };
	if (pEnv) { plist.clear(); std::stringstream ss(pEnv); std::string t; while (std::getline(ss, t, ',')) plist.push_back(std::atoi(t.c_str())); }
	auto jobDigits = [&](int n) { return std::min(maxDigits, std::max(digits, (int)std::ceil(detect * n / 0.8))); };
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_bbp_high.txt" << std::endl;
	std::cout << "BBP high weight: columns [zeta(s), pi^a*L2^(s-a) " << (pure == 2 ? "(even a only)" : "(all a=0..s)") << (pure == 3 ? " + zeta(k)*pi^a*L2^b (k odd<s)" : "") << ", S_1..S_m]; b=+-2^p, m in {p,2p}<=" << maxM
		<< "; PSLQ m2l; per-job digits = clamp(detect*n/0.8, " << digits << ", " << maxDigits << ") with detect=" << detect << "; peeling max " << maxPeels << std::endl;
	std::vector<Job> jobs;
	std::set<std::string> only;
	if (onlyEnv) { std::stringstream ss(onlyEnv); std::string t; while (std::getline(ss, t, ',')) only.insert(t); }
	for (int p : plist)
		for (int t = 1; t <= 2; ++t)
		{
			const int m = t * p;
			if (m > maxM) continue;
			for (int sg : { 1, -1 })
				for (int s : weights)
				{
					Job j{ sg * (1LL << p), p, m, s, 0, pure };
					if (!only.empty() && !only.count(std::to_string(j.b) + ":" + std::to_string(m) + ":" + std::to_string(s))) continue;
					jobs.push_back(j);
				}
		}
	auto nOf = [&](const Job& j) { int e = 0; if (pure == 3) for (int k = 3; k < j.s; k += 2) e += j.s - k + 1; return 1 + (pure == 2 ? j.s / 2 + 1 : j.s + 1) + e + j.m; };
	std::map<int, int> perS; for (auto& j : jobs) ++perS[j.s];
	std::cout << "TOTAL JOBS = " << jobs.size(); for (auto& kv : perS) std::cout << ", s=" << kv.first << ": " << kv.second;
	{ int mn = 1 << 30, mx = 0; for (auto& j : jobs) { mn = std::min(mn, nOf(j)); mx = std::max(mx, nOf(j)); } if (!jobs.empty()) std::cout << "; n in [" << mn << ", " << mx << "], digits in [" << jobDigits(mn) << ", " << jobDigits(mx) << "]"; }
	std::cout << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS =====" << std::endl;
		struct Val { std::string name; Job j; bool count; int dig; };
		std::vector<Val> vals = {
			{ "V1 BBP pi (b=16,m=8,s=1, no consts)", Job{ 16, 4, 8, 1, 1, 0 }, true, 1000 },
			{ "V2 BBP pi^2 (b=64,m=6,s=2, no consts)", Job{ 64, 6, 6, 2, 2, 0 }, true, 1000 },
			{ "V4 planted 3*S1-S5 (b=64,m=12,s=9, pure consts)", Job{ 64, 6, 12, 9, 3, pure }, true, 0 },
			{ "V5 zeta(9) (b=2^12,m=24)", Job{ 4096, 12, 24, 9, 0, pure }, false, 0 },
			{ "V6 zeta(11) (b=2^12,m=24)", Job{ 4096, 12, 24, 11, 0, pure }, false, 0 },
			{ "V7 zeta(9) (b=2^20,m=40)", Job{ 1048576, 20, 40, 9, 0, pure }, false, 0 },
			{ "V8 zeta(11) (b=2^20,m=40)", Job{ 1048576, 20, 40, 11, 0, pure }, false, 0 },
		};
		if (envInt("ZETA_BBP_VAL_ZETA7", 1)) vals.push_back({ "V9 zeta(7) known case (b=2^12,m=24)", Job{ 4096, 12, 24, 7, 0, pure }, false, 0 });
		for (auto& v : vals)
		{
			const int D = v.dig ? v.dig : jobDigits(nOf(v.j));
			const Res r = runJob(v.j, D, maxPeels);
			const bool pass = r.zetaRel && r.verified;
			std::cout << (v.count ? (pass ? "PASS " : "FAIL ") : (pass ? "INFO-FOUND " : "INFO-NOTFOUND ")) << v.name << "  n=" << r.n << " digits=" << D << " peels=" << r.peels << " verified=" << r.verified << " [" << r.secs << " s]" << std::endl;
			std::cout << "   relation: " << r.rel << std::endl;
			if (!r.zetaRel && r.haveNb) std::cout << "   normBound " << r.normBound.toString("%.3Re") << std::endl;
			if (!r.basisRel.empty()) std::cout << "   first basis-only relation: " << r.basisRel << std::endl;
			if (v.count) { ++vTotal; if (pass) ++vPass; }
		}
		std::cout << "VALIDATION: " << vPass << "/" << vTotal << " PASS" << std::endl;
	}
	if (noMain) return;

	std::vector<size_t> ids;
	for (size_t i = (size_t)std::min<long>(skipDone, (long)jobs.size()); i < jobs.size(); i += (size_t)stride) { ids.push_back(i); if (maxJobs >= 0 && (long)ids.size() >= maxJobs) break; }
	std::stable_sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return nOf(jobs[a]) > nOf(jobs[b]); });
	std::cout << "\nRUN: " << ids.size() << " jobs" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nPeeled = 0;
	mpreal minNb; bool haveNb = false; std::string minNbJob;
	std::atomic<long long> done{ 0 };
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t k; (k = next++) < ids.size();)
					{
						const Job& J = jobs[ids[k]];
						const int D = jobDigits(nOf(J));
						const Res r = runJob(J, D, maxPeels);
						mpreal::set_default_prec(mpfr::digits2bits(D));
						std::lock_guard<std::mutex> lk(mtx);
						if (r.peels > 0) { ++nBasis; nPeeled += r.peels; std::cout << "BASIS-ONLY (peels " << r.peels << ") [" << JobLabel(J) << "]: " << r.basisRel << std::endl; }
						if (r.zetaRel)
						{
							(r.verified ? nReal : nSpur) += 1;
							std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] [" << JobLabel(J) << "] n=" << r.n << " digits=" << D << " peels=" << r.peels << " [" << r.secs << " s]: " << r.rel << " = 0" << std::endl;
						}
						else if (r.haveNb)
						{
							if (!haveNb || r.normBound < minNb) { minNb = r.normBound; haveNb = true; minNbJob = JobLabel(J); }
							std::cout << "NONE [" << JobLabel(J) << "] n=" << r.n << " digits=" << D << " peels=" << r.peels << " normBound=" << r.normBound.toString("%.3Re") << " [" << r.secs << " s]" << std::endl;
						}
						++done;
					}
				});
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== SUMMARY: jobs run " << done << " of " << jobs.size() << ", validation " << vPass << "/" << vTotal << " PASS, REAL hits " << nReal << ", spurious " << nSpur
		<< ", basis-only jobs " << nBasis << " (peeled columns " << nPeeled << "); min normBound " << (haveNb ? minNb.toString("%.3Re") : "-") << (haveNb ? " at [" + minNbJob + "]" : std::string())
		<< "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== Non-homogeneous polynomial relations among pi, log2, zeta(odd) (linear PSLQ over monomials) =====
void test_pslq_zeta_nonhomogeneous(int digits)
{
	using bbp::zetaVal;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_NH_THREADS", 10));
	digits = (int)envInt("ZETA_NH_DIGITS", digits);
	const int digitsC = (int)envInt("ZETA_NH_DIGITS_C", 9000), digitsV = (int)envInt("ZETA_NH_DIGITS_V", 2000);
	const bool noVal = envInt("ZETA_NH_NOVAL", 0) != 0;
	const char* onlyEnv = std::getenv("ZETA_NH_ONLY"); // comma separated job names
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_nonhomogeneous_" << digits << "digits.txt" << std::endl;
	std::cout << "linear PSLQ (m2l) over non-homogeneous monomials; digits a,b = " << digits << ", c = " << digitsC << ", validations = " << digitsV << " (c: " << std::min(digitsC, 3000) << ")" << std::endl;

	using Vec = std::vector<mpreal>;
	// generators: gen(name list) evaluated at current default precision
	struct Shape
	{
		std::string name;
		std::vector<std::string> gnames;
		std::vector<std::vector<int>> exps;   // exponent vector per column
		std::function<Vec(int)> gens;          // generator values at the current default precision (arg: digits)
		int digits = 0;
		bool isValidation = false;
		std::string expect;
	};
	auto ipow = [](const mpreal& x, int e) { mpreal r = 1; for (int i = 0; i < e; ++i) r *= x; return r; };
	auto labelOf = [](const Shape& S, const std::vector<int>& e)
	{
		std::string s;
		for (size_t g = 0; g < e.size(); ++g) if (e[g]) s += (s.empty() ? "" : "*") + S.gnames[g] + (e[g] > 1 ? "^" + std::to_string(e[g]) : std::string());
		return s.empty() ? std::string("1") : s;
	};
	// enumerate exponent vectors with per-generator caps and an optional total cap
	auto enumerate = [](const std::vector<int>& cap, int total)
	{
		std::vector<std::vector<int>> out;
		std::vector<int> e(cap.size(), 0);
		std::function<void(size_t, int)> rec = [&](size_t i, int used)
		{
			if (i == cap.size()) { out.push_back(e); return; }
			for (int k = 0; k <= cap[i] && (total < 0 || used + k <= total); ++k) { e[i] = k; rec(i + 1, used + k); }
			e[i] = 0;
		};
		rec(0, 0);
		return out;
	};
	auto zv = [&](int k) { return zetaVal(k); };
	auto piV = []() { return mpfr::const_pi(); };
	auto y1 = [&](int) { const mpreal pi = piV(); return (3 * pi * pi * pi - 2 * pi + 5) / (7 * pi * pi + 1); };

	std::vector<Shape> shapes;
	auto addPiZ = [&](const std::string& nm, int imax, int jmax, std::function<mpreal(int)> zlike, const std::string& zname, bool val, const std::string& expect, int dg)
	{
		Shape S; S.name = nm; S.gnames = { "pi", zname };
		S.exps = enumerate({ imax, jmax }, -1);
		S.gens = [=](int) { return Vec{ mpfr::const_pi(), zlike(0) }; };
		S.digits = dg; S.isValidation = val; S.expect = expect;
		shapes.push_back(S);
	};
	auto z3f = [&](int) { return zv(3); };
	// validations
	if (!noVal)
	{
		addPiZ("V1 planted y=(3pi^3-2pi+5)/(7pi^2+1) in a1 shape", 24, 1, y1, "y", true, "(7pi^2+1)y-(3pi^3-2pi+5)", digitsV);
		addPiZ("V2 zeta(4) in a1 shape", 24, 1, [](int) { return mpfr::zeta(mpreal(4)); }, "z4", true, "pi^4-90 z4", digitsV);
		{
			Shape S; S.name = "V3 t=2z3^2-3z5+1/7 replaces z7 in b3 shape"; S.gnames = { "z3", "z5", "t" };
			S.exps = enumerate({ 5, 5, 5 }, 5);
			S.gens = [=](int) { const mpreal a = zetaVal(3), b = zetaVal(5); return Vec{ a, b, 2 * a * a - 3 * b + mpreal(1) / 7 }; };
			S.digits = digitsV; S.isValidation = true; S.expect = "t - 2 z3^2 + 3 z5 - 1/7"; shapes.push_back(S);
		}
		{
			Shape S; S.name = "V4 zeta(99):=zeta(97)+1/3 in c shape"; S.isValidation = true; S.expect = "z99' - z97 - 1/3";
			for (int k = 3; k <= 99; k += 2) S.gnames.push_back("z" + std::to_string(k));
			S.exps.push_back(std::vector<int>(S.gnames.size(), 0));
			for (size_t g = 0; g < S.gnames.size(); ++g) { std::vector<int> e(S.gnames.size(), 0); e[g] = 1; S.exps.push_back(e); }
			S.gens = [](int) { Vec v; for (int k = 3; k <= 97; k += 2) v.push_back(zetaVal(k)); v.push_back(v.back() + mpreal(1) / 3); return v; };
			S.digits = std::min(digitsC, 3000); shapes.push_back(S);
		}
	}
	// production shapes
	addPiZ("a1 pi^i z3^j, i<=24, j<=1", 24, 1, z3f, "z3", false, "", digits);
	addPiZ("a2 pi^i z3^j, i<=12, j<=2", 12, 2, z3f, "z3", false, "", digits);
	addPiZ("a3 pi^i z3^j, i<=8, j<=4", 8, 4, z3f, "z3", false, "", digits);
	addPiZ("a4 pi^i z3^j, i<=6, j<=6", 6, 6, z3f, "z3", false, "", digits);
	{
		Shape S; S.name = "a5 pi^i L2^j z3^k, i+j<=5, k<=1"; S.gnames = { "pi", "L2", "z3" };
		for (auto& e : enumerate({ 5, 5, 1 }, -1)) if (e[0] + e[1] <= 5) S.exps.push_back(e);
		S.gens = [=](int) { return Vec{ mpfr::const_pi(), mpfr::log(mpreal(2)), zetaVal(3) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "b1 z3^i z5^j, i+j<=9"; S.gnames = { "z3", "z5" };
		S.exps = enumerate({ 9, 9 }, 9);
		S.gens = [=](int) { return Vec{ zetaVal(3), zetaVal(5) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "b2 pi^(2a) z3^b z5^c, a+b+c<=5"; S.gnames = { "pi^2", "z3", "z5" };
		S.exps = enumerate({ 5, 5, 5 }, 5);
		S.gens = [=](int) { const mpreal pi = mpfr::const_pi(); return Vec{ pi * pi, zetaVal(3), zetaVal(5) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "b3 z3^a z5^b z7^c, a+b+c<=5"; S.gnames = { "z3", "z5", "z7" };
		S.exps = enumerate({ 5, 5, 5 }, 5);
		S.gens = [=](int) { return Vec{ zetaVal(3), zetaVal(5), zetaVal(7) }; };
		S.digits = digits; shapes.push_back(S);
	}
	// ---- d shapes: e, Euler gamma
	auto boxFilter = [&](const std::vector<int>& cap, std::function<bool(const std::vector<int>&)> ok)
	{
		std::vector<std::vector<int>> out;
		for (auto& e : enumerate(cap, -1)) if (ok(e)) out.push_back(e);
		return out;
	};
	auto expV = []() { return mpfr::exp(mpreal(1)); };
	auto sumRange = [](const std::vector<int>& e, size_t lo, size_t hi) { int s = 0; for (size_t i = lo; i < hi; ++i) s += e[i]; return s; };
	if (!noVal)
	{
		Shape S; S.name = "V5 w=(e^2-3*gamma*pi+1/5)/(2+e) replaces z3 in d3 shape"; S.gnames = { "e", "g", "pi", "L2", "w" };
		S.exps = boxFilter({ 3, 3, 3, 3, 1 }, [&](const std::vector<int>& e) { return sumRange(e, 0, 4) <= 3; });
		S.gens = [=](int) { const mpreal E = mpfr::exp(mpreal(1)), g = mpfr::const_euler(), pi = mpfr::const_pi(); return Vec{ E, g, pi, mpfr::log(mpreal(2)), (E * E - 3 * g * pi + mpreal(1) / 5) / (2 + E) }; };
		S.digits = digitsV; S.isValidation = true; S.expect = "(2+e)w - e^2 + 3 g pi - 1/5"; shapes.push_back(S);
	}
	{
		Shape S; S.name = "d1 e^a pi^b z3^k, a<=4, b<=4, k<=1"; S.gnames = { "e", "pi", "z3" };
		S.exps = enumerate({ 4, 4, 1 }, -1);
		S.gens = [=](int) { return Vec{ mpfr::exp(mpreal(1)), mpfr::const_pi(), zetaVal(3) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "d2 g^a pi^b z3^k, a<=4, b<=4, k<=1"; S.gnames = { "g", "pi", "z3" };
		S.exps = enumerate({ 4, 4, 1 }, -1);
		S.gens = [=](int) { return Vec{ mpfr::const_euler(), mpfr::const_pi(), zetaVal(3) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		const bool withL2 = envInt("ZETA_NH_D3_LOG2", 1) != 0;
		Shape S; S.name = std::string("d3 e^a g^b pi^c ") + (withL2 ? "L2^d " : "") + "z3^k, total<=3, k<=1"; S.gnames = { "e", "g", "pi", "L2", "z3" };
		S.exps = boxFilter({ 3, 3, 3, withL2 ? 3 : 0, 1 }, [&](const std::vector<int>& e) { return sumRange(e, 0, 4) <= 3; });
		S.gens = [=](int) { return Vec{ mpfr::exp(mpreal(1)), mpfr::const_euler(), mpfr::const_pi(), mpfr::log(mpreal(2)), zetaVal(3) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "d4 e^a g^b z3^i z5^j, a+b<=2, i+j<=2"; S.gnames = { "e", "g", "z3", "z5" };
		S.exps = boxFilter({ 2, 2, 2, 2 }, [&](const std::vector<int>& e) { return e[0] + e[1] <= 2 && e[2] + e[3] <= 2; });
		S.gens = [=](int) { return Vec{ mpfr::exp(mpreal(1)), mpfr::const_euler(), zetaVal(3), zetaVal(5) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "d5 e^a pi^b z3^i z5^j z7^l, a<=1, b in {0,2}, i+j+l<=2"; S.gnames = { "e", "pi", "z3", "z5", "z7" };
		S.exps = boxFilter({ 1, 2, 2, 2, 2 }, [&](const std::vector<int>& e) { return e[1] != 1 && e[2] + e[3] + e[4] <= 2; });
		S.gens = [=](int) { return Vec{ mpfr::exp(mpreal(1)), mpfr::const_pi(), zetaVal(3), zetaVal(5), zetaVal(7) }; };
		S.digits = digits; shapes.push_back(S);
	}
	{
		Shape S; S.name = "c {1, z3, z5, ..., z99}"; 
		for (int k = 3; k <= 99; k += 2) S.gnames.push_back("z" + std::to_string(k));
		S.exps.push_back(std::vector<int>(S.gnames.size(), 0));
		for (size_t g = 0; g < S.gnames.size(); ++g) { std::vector<int> e(S.gnames.size(), 0); e[g] = 1; S.exps.push_back(e); }
		S.gens = [](int) { Vec v; for (int k = 3; k <= 99; k += 2) v.push_back(zetaVal(k)); return v; };
		S.digits = digitsC; shapes.push_back(S);
	}
	if (onlyEnv)
	{
		std::set<std::string> only; { std::stringstream ss(onlyEnv); std::string t; while (std::getline(ss, t, ',')) only.insert(t); }
		std::vector<Shape> keep;
		for (auto& S : shapes) { std::string key = S.name.substr(0, S.name.find(' ')); if (only.count(key)) keep.push_back(S); }
		shapes = keep;
	}
	for (auto& S : shapes) std::cout << "JOB " << S.name << ": n=" << S.exps.size() << " digits=" << S.digits << std::endl;

	// run a shape at a given digit count; returns columns
	auto columns = [&](const Shape& S, int dg)
	{
		mpreal::set_default_prec(mpfr::digits2bits(dg));
		const Vec g = S.gens(dg);
		Vec v;
		for (auto& e : S.exps) { mpreal t = 1; for (size_t i = 0; i < e.size(); ++i) if (e[i]) t *= ipow(g[i], e[i]); v.push_back(t); }
		return v;
	};
	std::mutex mtx;
	std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nNone = 0, vFail = 0;
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]()
			{
				for (size_t k; (k = next++) < shapes.size();)
				{
					const Shape& S = shapes[k];
					const auto t0 = std::chrono::steady_clock::now();
					Vec v = columns(S, S.digits);
					mpreal::set_default_prec(mpfr::digits2bits(S.digits));
					const PslqResult r = pslq(v);
					const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
					std::string out;
					if (r.status == PslqResult::Status::Found)
					{
						std::vector<std::string> lab;
						for (auto& e : S.exps) lab.push_back(labelOf(S, e));
						const std::string rel = hyp::relString(r.relation, lab);
						// verify at higher precision
						int d2 = (S.digits >= 4500) ? std::min(2 * S.digits, 9500) : 2 * S.digits;
						if (S.digits > 8000) d2 = 9900;
						bool verified = false; std::string vtxt;
						if (d2 > S.digits)
						{
							Vec w = columns(S, d2);
							mpreal::set_default_prec(mpfr::digits2bits(d2));
							mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
							verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
							vtxt = " (check at " + std::to_string(d2) + " digits)";
						}
						int maxc = 0; for (auto& c : r.relation) { mpreal a = mpfr::abs(c); if (a != 0) maxc = std::max(maxc, (int)std::ceil(mpfr::log10(a).toDouble())); }
						out = std::string(S.isValidation ? "VALIDATION " : "") + (verified ? "FOUND [REAL" : "FOUND [SPURIOUS") + "]" + vtxt + " [" + S.name + "] max|coef|~1e" + std::to_string(maxc) + " [" + std::to_string(secs) + " s]: " + rel + " = 0" + (S.isValidation ? "   (expected: " + S.expect + ")" : std::string());
						std::lock_guard<std::mutex> lk(mtx);
						if (S.isValidation) { if (!verified) ++vFail; } else (verified ? nReal : nSpur) += 1;
						std::cout << out << std::endl;
					}
					else
					{
						out = std::string(S.isValidation ? "VALIDATION FAIL " : "") + "NONE [" + S.name + "] n=" + std::to_string(S.exps.size()) + " digits=" + std::to_string(S.digits) + " status=" + toString(r.status) + " normBound=" + r.normBound.toString("%.3Re") + " [" + std::to_string(secs) + " s]";
						std::lock_guard<std::mutex> lk(mtx);
						if (S.isValidation) ++vFail; else ++nNone;
						std::cout << out << std::endl;
					}
				}
			});
	for (auto& t : th) t.join();
	std::cout << "\n===== SUMMARY: validation failures " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", none " << nNone << ", total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// Pochhammer / cyclotomic-block series (Zhao / Guillera / Au type):
//   a_n = z^n (1)_n^m / prod_{j=1..m} (r_j)_n,  m = 2w-1,  {r_j} = disjoint union of cyclotomic blocks,
//   S_k = sum_{n>=1} a_n n^(k-m), k = 0..w-1.  Columns [zeta(w), pi^2 zeta(w-2)..., 1, S_0..S_{w-1}].
// ============================================================================
namespace hypp
{
	struct Blk { int d; std::vector<std::pair<int, int>> pq; std::string name; };
	const std::vector<Blk>& blocks()
	{
		static const std::vector<Blk> b = {
			{ 1, { {1,1} }, "d1" }, { 2, { {1,2} }, "d2" }, { 3, { {1,3},{2,3} }, "d3" }, { 4, { {1,4},{3,4} }, "d4" },
			{ 5, { {1,5},{2,5},{3,5},{4,5} }, "d5" }, { 6, { {1,6},{5,6} }, "d6" }, { 8, { {1,8},{3,8},{5,8},{7,8} }, "d8" },
			{ 10, { {1,10},{3,10},{7,10},{9,10} }, "d10" }, { 12, { {1,12},{5,12},{7,12},{11,12} }, "d12" } };
		return b;
	}
	struct PFam { int w; int mode; std::vector<int> blk; int sign, a, b, c, d; int A = 0, B = 0; int e = 0, g = 0 /*exponents of 11, 13*/, plant = 0 /*1: replace zeta column by planted combination of S_k (validation)*/; }; // mode 0: zeta(w); 1: pi^4 (w=4)
	std::string KName(const std::vector<int>& blk)
	{
		std::string s; size_t i = 0;
		while (i < blk.size()) { size_t j = i; while (j < blk.size() && blk[j] == blk[i]) ++j; s += (s.empty() ? "" : "*") + blocks()[blk[i]].name + (j - i > 1 ? "^" + std::to_string(j - i) : ""); i = j; }
		return s;
	}
	std::string ZName(const PFam& f)
	{
		return std::string(f.sign < 0 ? "-" : "+") + "2^" + std::to_string(f.a) + "*3^" + std::to_string(f.b) + "*5^" + std::to_string(f.c) + "*7^" + std::to_string(f.d)
			+ (f.e ? "*11^" + std::to_string(f.e) : std::string()) + (f.g ? "*13^" + std::to_string(f.g) : std::string()) + (f.plant ? "[PLANTED]" : "");
	}
	std::string Name(const PFam& f) { return "w=" + std::to_string(f.w) + " K=" + KName(f.blk) + " z=" + ZName(f); }
	void kernelsOfSize(int m, std::vector<std::vector<int>>& out, bool allowD1)
	{
		const auto& B = blocks();
		std::vector<int> cur;
		std::function<void(int, int)> rec = [&](int idx, int left)
		{
			if (left == 0) { out.push_back(cur); return; }
			if (idx >= (int)B.size()) return;
			const int sz = (int)B[idx].pq.size();
			if (idx == 0 && !allowD1) { rec(1, left); return; }
			for (int c = 0; c * sz <= left; ++c)
			{
				for (int i = 0; i < c; ++i) cur.push_back(idx);
				rec(idx + 1, left - c * sz);
				for (int i = 0; i < c; ++i) cur.pop_back();
			}
		};
		rec(0, m);
	}
	struct PC { std::vector<mpreal> v; std::vector<std::string> lab; };
	const PC& constsFor(int w, int mode, int digits)
	{
		static std::mutex m;
		static std::map<std::tuple<int, int, int>, std::shared_ptr<PC>> cache;
		{ std::lock_guard<std::mutex> lk(m); auto it = cache.find({ w, mode, digits }); if (it != cache.end()) return *it->second; }
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 64);
		auto c = std::make_shared<PC>();
		std::vector<mpreal> v; std::vector<std::string> lab;
		const mpreal pi = mpfr::const_pi();
		if (mode == 0)
		{
			v.push_back(mpfr::zeta(mpreal(w))); lab.push_back("zeta(" + std::to_string(w) + ")");
			for (int j = 1; w - 2 * j >= 3; ++j) { v.push_back(mpfr::pow(pi, mpreal(2 * j)) * mpfr::zeta(mpreal(w - 2 * j))); lab.push_back("pi^" + std::to_string(2 * j) + "*zeta(" + std::to_string(w - 2 * j) + ")"); }
		}
		else { v.push_back(mpfr::pow(pi, mpreal(4))); lab.push_back("pi^4"); }
		// P1: ZETA_POCH_NEWCOLS=1 replaces the (zeta-only) constants of weight 3/5 by zeta(w) + the corrected weight-w basis (incl. "1"); default = old set.
		if (mode == 0 && (w == 3 || w == 5) && std::getenv("ZETA_POCH_NEWCOLS") && std::atoi(std::getenv("ZETA_POCH_NEWCOLS")) != 0)
		{
			v.clear(); lab.clear();
			v.push_back(mpfr::zeta(mpreal(w))); lab.push_back("zeta(" + std::to_string(w) + ")");
			for (auto& x : newWeightCols(w, true)) { v.push_back(x.v); lab.push_back(x.lab); }
		}
		else { v.push_back(mpreal(1)); lab.push_back("1"); }
		for (auto& x : v) { mpreal o; o.set_prec(bits); o = x; c->v.push_back(o); }
		c->lab = lab;
		mpreal::set_default_prec(saved);
		std::lock_guard<std::mutex> lk(m);
		auto& slot = cache[{ w, mode, digits }]; if (!slot) slot = c; return *slot;
	}
	// packs integer factors into products < 2^63
	std::vector<unsigned long> packFactors(const std::vector<unsigned long>& f)
	{
		std::vector<unsigned long> out; unsigned long cur = 1;
		for (unsigned long x : f)
		{
			if (cur > (unsigned long)(9223372036854775807ULL / x)) { out.push_back(cur); cur = 1; }
			cur *= x;
		}
		if (cur > 1 || out.empty()) out.push_back(cur);
		return out;
	}
	bool buildVector(const PFam& f, int digits, std::vector<mpreal>& vec, std::vector<std::string>& lab, int& nbase)
	{
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 256);
		const int m = 2 * f.w - 1;
		std::vector<std::pair<int, int>> prm;
		for (int bi : f.blk) for (auto& pq : blocks()[bi].pq) prm.push_back(pq);
		if ((int)prm.size() != m) { mpreal::set_default_prec(saved); return false; }
		mpreal zp = mpfr::pow(mpreal(2), (long)f.a) * mpfr::pow(mpreal(3), (long)f.b) * mpfr::pow(mpreal(5), (long)f.c) * mpfr::pow(mpreal(7), (long)f.d) * mpfr::pow(mpreal(11), (long)f.e) * mpfr::pow(mpreal(13), (long)f.g);
		if (f.sign < 0) zp = -zp;
		for (auto& pq : prm) zp *= (long)pq.second;
		const mpreal eps = mpfr::pow(mpreal(2), -(long)bits - 150);
		std::vector<mpreal> S(f.w, mpreal(0));
		mpreal a = 1;
		bool ok = false; int small = 0;
		const long NMAX = 400000;
		std::vector<unsigned long> den(m), num(m);
		for (long n = 1; n < NMAX; ++n)
		{
			for (int j = 0; j < m; ++j) den[j] = (unsigned long)prm[j].second * (unsigned long)(n - 1) + (unsigned long)prm[j].first;
			mpreal t = a * zp;
			for (unsigned long g : packFactors(den)) t /= g;
			for (int j = 0; j < m; ++j) num[j] = (unsigned long)n;
			a = t;
			for (unsigned long g : packFactors(num)) a *= g;
			S[0] += t;
			mpreal tk = t;
			for (int k = 1; k < f.w; ++k) { tk *= (unsigned long)n; S[k] += tk; }
			if (mpfr::abs(tk) < eps && n > 10) { if (++small >= 3) { ok = true; break; } } else small = 0;
			if (mpfr::abs(a) > mpfr::pow(mpreal(2), (long)200)) break;
		}
		if (!ok) { mpreal::set_default_prec(saved); return false; }
		const PC& C = constsFor(f.w, f.mode, digits);
		auto rnd = [&](const mpreal& x) { mpreal o; o.set_prec(bits); o = x; return o; };
		vec.clear(); lab = C.lab;
		for (auto& c : C.v) vec.push_back(rnd(c));
		nbase = (int)vec.size();
		if (f.plant) // validation: target := (3 S1 - 2 S_{w-3} + S_{w-1} + 5)/7, so 7*target - 3 S1 + 2 S_{w-3} - S_{w-1} - 5*1 = 0
			vec[0] = rnd((3 * S[1] - 2 * S[f.w - 3] + S[f.w - 1] + 5) / 7);
		for (int k = 0; k < f.w; ++k) { vec.push_back(rnd(S[k])); lab.push_back("S" + std::to_string(k)); }
		mpreal::set_default_prec(saved);
		return true;
	}
	struct Res { bool evalFail = false, zetaRel = false, verified = false, constOnly = false, haveNb = false; int peels = 0; std::string rel, basisRel; mpreal normBound; double secs = 0; };
	Res run(const PFam& f, int digits)
	{
		Res R;
		const auto t0 = std::chrono::steady_clock::now();
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		std::vector<mpreal> vec; std::vector<std::string> lab; int nbase = 0;
		if (!buildVector(f, digits, vec, lab, nbase)) { R.evalFail = true; mpreal::set_default_prec(saved); return R; }
		std::vector<int> active; for (int i = 0; i < (int)vec.size(); ++i) active.push_back(i);
		while (true)
		{
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			std::vector<mpreal> x; std::vector<std::string> xl;
			for (int c : active) { x.push_back(vec[c]); xl.push_back(lab[c]); }
			const PslqResult r = pslq(x);
			if (r.status != PslqResult::Status::Found) { R.normBound = r.normBound; R.haveNb = true; break; }
			std::string s;
			for (size_t i = 0; i < r.relation.size(); ++i) { const std::string c = r.relation[i].toString("%.0Rf"); if (c == "0" || c == "-0") continue; s += (s.empty() ? "" : " + ") + c + "*" + xl[i]; }
			R.rel = s;
			if (r.relation[0] != 0)
			{
				R.zetaRel = true;
				std::vector<mpreal> v2; std::vector<std::string> l2; int nb2;
				mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
				if (buildVector(f, 2 * digits, v2, l2, nb2))
				{
					mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
					mpreal sm = 0;
					for (size_t i = 0; i < active.size(); ++i) sm += r.relation[i] * v2[active[i]];
					R.verified = mpfr::abs(sm) < mpfr::pow(mpreal(10), -1.6 * digits);
				}
				break;
			}
			int drop = -1;
			for (int i = (int)active.size() - 1; i >= 0; --i) if (active[i] >= nbase && r.relation[i] != 0) { drop = i; break; }
			if (R.peels == 0) R.basisRel = R.rel;
			if (drop < 0) { R.constOnly = true; break; }
			active.erase(active.begin() + drop); ++R.peels;
		}
		mpreal::set_default_prec(saved);
		R.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		return R;
	}
}

void test_pslq_zeta_pochhammer_cyclotomic(int digits, std::vector<int> weights)
{
	using namespace hypp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_POCH_THREADS", 10));
	digits = (int)envInt("ZETA_POCH_DIGITS", digits);
	const bool countOnly = envInt("ZETA_POCH_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_POCH_NOVAL", 0) != 0;
	const long maxJobs = envInt("ZETA_POCH_MAXJOBS", -1), skipDone = envInt("ZETA_POCH_SKIP_DONE", 0), progEvery = envInt("ZETA_POCH_PROGRESS", 20000), stride = std::max(1L, envInt("ZETA_POCH_STRIDE", 1));
	const int amax = (int)envInt("ZETA_POCH_A", 30), bmax = (int)envInt("ZETA_POCH_B", 5), cmax = (int)envInt("ZETA_POCH_C", 5), dmax = (int)envInt("ZETA_POCH_D", 4);
	const int pmax = (int)envInt("ZETA_POCH_PRIMEBUDGET", 1000); // max |a|+|b|+|c|+|d| weight (see below)
	const int confDigits = (int)envInt("ZETA_POCH_CONFIRM_DIGITS", 600);
	const int emax = (int)envInt("ZETA_POCH_E", 0), gmax = (int)envInt("ZETA_POCH_G", 0); // |exponent| of 11, 13
	const double zmaxEnv = std::getenv("ZETA_POCH_ZMAX") ? std::atof(std::getenv("ZETA_POCH_ZMAX")) : 0.9;
	const bool zNewOnly = envInt("ZETA_POCH_ZNEW", 0) != 0, d1Only = envInt("ZETA_POCH_D1_ONLY", 0) != 0;
	const double zlo = std::log(1e-12), zhi = std::log(zmaxEnv);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_pochhammer_cyclotomic.txt" << std::endl;
	std::cout << "a_n = z^n (1)_n^m / prod (r_j)_n, m=2w-1, r_j from cyclotomic blocks; columns [zeta(w), pi^2 zeta(w-2).., 1, S_0..S_{w-1}]; screening " << digits << " digits, hits re-run at "
		<< std::max(confDigits, digits) << " and verified at 2x; z=+-2^a3^b5^c7^d, |a|<=" << amax << ", |b|<=" << bmax << ", |c|<=" << cmax << ", |d|<=" << dmax << ", 1e-12<=|z|<=0.9, weighted-exponent budget " << pmax << std::endl;
	// z set (kernel independent: the term ratio -> z)
	std::vector<PFam> zs; // blk empty
	for (int a = -amax; a <= amax; ++a) for (int b = -bmax; b <= bmax; ++b) for (int c = -cmax; c <= cmax; ++c) for (int d = -dmax; d <= dmax; ++d)
	for (int e = -emax; e <= emax; ++e) for (int g = -gmax; g <= gmax; ++g)
	{
		const double lz = a * std::log(2.0) + b * std::log(3.0) + c * std::log(5.0) + d * std::log(7.0) + e * std::log(11.0) + g * std::log(13.0);
		if (lz < zlo || lz > zhi) continue;
		if (std::abs(a) + 2 * std::abs(b) + 3 * std::abs(c) + 4 * std::abs(d) + 5 * std::abs(e) + 5 * std::abs(g) > pmax) continue;
		if (zNewOnly) // skip z already covered by the 2026-11-29 run (|a|<=30,|b|,|c|<=5,|d|<=4, no 11/13, |z|<=0.9, budget 1000)
		{
			const bool old = e == 0 && g == 0 && std::abs(a) <= 30 && std::abs(b) <= 5 && std::abs(c) <= 5 && std::abs(d) <= 4 && lz <= std::log(0.9) && std::abs(a) + 2 * std::abs(b) + 3 * std::abs(c) + 4 * std::abs(d) <= 1000;
			if (old) continue;
		}
		for (int sgn : { 1, -1 }) { PFam f; f.w = 0; f.mode = 0; f.sign = sgn; f.a = a; f.b = b; f.c = c; f.d = d; f.e = e; f.g = g; zs.push_back(f); }
	}
	std::map<int, std::vector<std::vector<int>>> ker;
	for (int w : weights)
	{
		kernelsOfSize(2 * w - 1, ker[w], envInt("ZETA_POCH_D1", 0) != 0 || d1Only);
		if (d1Only) { auto& K = ker[w]; K.erase(std::remove_if(K.begin(), K.end(), [](const std::vector<int>& k) { return std::find(k.begin(), k.end(), 0) == k.end(); }), K.end()); }
	}
	std::vector<long long> base; long long total = 0;
	for (int w : weights) { base.push_back(total); total += (long long)ker[w].size() * (long long)zs.size(); }
	std::cout << "Z VALUES = " << zs.size() << std::endl;
	for (int w : weights) std::cout << "KERNELS w=" << w << ": " << ker[w].size() << " (m=" << 2 * w - 1 << "), families " << (long long)ker[w].size() * (long long)zs.size() << std::endl;
	std::cout << "TOTAL FAMILIES = " << total << "  (elapsed " << elapsed() << " s)" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done, elapsed " << elapsed() << " s" << std::endl; return; }
	auto decode = [&](long long i)
	{
		size_t wi = 0; while (wi + 1 < weights.size() && i >= base[wi + 1]) ++wi;
		const long long r = i - base[wi]; const int w = weights[wi];
		PFam f = zs[(size_t)(r % (long long)zs.size())];
		f.w = w; f.blk = ker[w][(size_t)(r / (long long)zs.size())];
		return f;
	};
	auto mk = [](int w, int mode, std::vector<std::pair<int, int>> bl, int sign, int a, int b, int c, int d)
	{
		PFam f; f.w = w; f.mode = mode; f.sign = sign; f.a = a; f.b = b; f.c = c; f.d = d;
		for (auto& p : bl) for (int i = 0; i < p.second; ++i) f.blk.push_back(p.first);
		std::sort(f.blk.begin(), f.blk.end()); return f;
	};
	// block indices: 0:d1 1:d2 2:d3 3:d4 4:d5 5:d6 6:d8 7:d10 8:d12
	struct Val { std::string name; PFam f; bool checkEnum; };
	auto plantOf = [](PFam f) { f.plant = 1; return f; };
	std::vector<Val> vals = {
		{ "V-Zhao w=5: zeta(5) = -1/380928 * sum (-2^10/5^5)^n (1)_n^9/((1/2)_n^5 (1/5)_n..(4/5)_n) (5532n^4-5600n^3+2275n^2-425n+30)/n^9", mk(5, 0, { {1,5},{4,1} }, -1, 10, 0, -5, 0), true },
		{ "V-AZ w=3: Amdeberhan-Zeilberger, kernel d2^5, z=-2^-10", mk(3, 0, { {1,5} }, -1, -10, 0, 0, 0), true },
		{ "V-Guillera w=3: sum (-256)^n (10n^2-6n+1)/(n^5 C(2n,n)^5) = -28 zeta3, kernel d2^5, z=-1/4", mk(3, 0, { {1,5} }, -1, -2, 0, 0, 0), true },
		{ "V-Sun w=3: sum (-64)^k (28k^2-18k+3)/(k^5 C(2k,k)^4 C(3k,k)) = -14 zeta3, kernel d2^3*d3, z=-1/27", mk(3, 0, { {1,3},{2,1} }, -1, 0, -3, 0, 0), true },
		{ "V-Au w=3: sum (-2^8/5^5)^n (1)_n^5/((1/2)_n (1/5)_n..(4/5)_n) (-483n^2+245n-30)/n^5 = 896 zeta3", mk(3, 0, { {1,1},{4,1} }, -1, 8, 0, -5, 0), true },
		{ "V-planted w=7: zeta(7) column := (3 S1 - 2 S4 + S6 + 5)/7 (kernel d2^13, z=-1/4)", plantOf(mk(7, 0, { {1,13} }, -1, -2, 0, 0, 0)), false },
		{ "V-planted w=5: zeta(5) column := (3 S1 - 2 S2 + S4 + 5)/7 (kernel d2^9, z=+1/8)", plantOf(mk(5, 0, { {1,9} }, 1, -3, 0, 0, 0)), false },
		{ "V-w4 sanity: sum 2^-6n (1)_n^7/(1/2)_n^7 (21n^3-22n^2+8n-1)/n^7 = pi^4/8 (columns [pi^4, 1, S0..S3])", mk(4, 1, { {1,7} }, 1, -6, 0, 0, 0), false } };
	auto inEnum = [&](const PFam& f)
	{
		auto it = ker.find(f.w); if (it == ker.end()) return false;
		bool kf = std::find(it->second.begin(), it->second.end(), f.blk) != it->second.end();
		bool zf = false; for (auto& z : zs) if (z.sign == f.sign && z.a == f.a && z.b == f.b && z.c == f.c && z.d == f.d && z.e == f.e && z.g == f.g) { zf = true; break; }
		return kf && zf;
	};
	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS =====" << std::endl;
		for (const auto& v : vals)
		{
			if (v.checkEnum && std::find(weights.begin(), weights.end(), v.f.w) == weights.end()) continue;
			++vTotal;
			const Res r = run(v.f, digits);
			const bool pass = !r.evalFail && r.zetaRel && r.verified;
			std::cout << (pass ? "PASS " : "FAIL ") << v.name << " [" << Name(v.f) << "]" << (v.checkEnum ? (inEnum(v.f) ? " (in enumeration)" : " (NOT in enumeration!)") : "") << std::endl;
			std::cout << "   zetaRel=" << r.zetaRel << " verified=" << r.verified << " peels=" << r.peels << " relation: " << r.rel << "  [" << r.secs << " s]" << std::endl;
			if (pass) ++vPass;
		}
		std::cout << "VALIDATION: " << vPass << "/" << vTotal << " PASS" << std::endl;
	}
	std::vector<long long> ids;
	for (long long i = std::min<long long>(skipDone, total); i < total; i += stride) { ids.push_back(i); if (maxJobs >= 0 && (long)ids.size() >= maxJobs) break; }
	std::cout << "\nRUN: " << ids.size() << " families (SKIP_DONE=" << skipDone << ", STRIDE=" << stride << ", MAXJOBS=" << maxJobs << ")" << std::endl;
	std::mutex mtx;
	long long nReal = 0, nSpur = 0, nBasis = 0, nFail = 0, nConstOnly = 0, nUnconf = 0;
	std::map<int, mpreal> minNb; std::map<int, bool> haveNb;
	std::atomic<long long> done{ 0 };
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]()
				{
					for (size_t k; (k = next++) < ids.size();)
					{
						const PFam f = decode(ids[k]);
						Res r = run(f, digits);
						std::string conf;
						if (r.zetaRel && !r.evalFail)
						{
							const int cd = std::max(confDigits, digits);
							const Res r2 = run(f, cd);
							conf = std::string(" | rerun at ") + std::to_string(cd) + " digits: " + (r2.zetaRel && r2.verified ? "CONFIRMED (verified at 2x)" : "NOT confirmed") + ", relation: " + r2.rel;
							if (!(r2.zetaRel && r2.verified)) r.verified = false; else r.verified = true;
						}
						mpreal::set_default_prec(mpfr::digits2bits(digits));
						std::lock_guard<std::mutex> lk(mtx);
						if (r.evalFail) { ++nFail; if (nFail <= 20) std::cout << "EVALFAIL [" << Name(f) << "]" << std::endl; }
						else
						{
							if (r.peels > 0) { ++nBasis; std::cout << "BASIS-ONLY (peels " << r.peels << ") [" << Name(f) << "]: " << r.basisRel << std::endl; }
							if (r.constOnly) { ++nConstOnly; std::cout << "CONST-ONLY relation [" << Name(f) << "]: " << r.rel << std::endl; }
							if (r.zetaRel)
							{
								(r.verified ? nReal : nSpur) += 1;
								std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] job #" << ids[k] << " [" << Name(f) << "]: " << r.rel << " = 0" << conf << std::endl;
							}
							else if (r.haveNb && (!haveNb[f.w] || r.normBound < minNb[f.w])) { minNb[f.w] = r.normBound; haveNb[f.w] = true; }
						}
						const long long dn = ++done;
						if (progEvery > 0 && dn % progEvery == 0)
							std::cout << "PROGRESS " << dn << "/" << ids.size() << " done, REAL " << nReal << ", spurious " << nSpur << ", basis-only " << nBasis << ", elapsed " << elapsed() << " s" << std::endl;
					}
				});
		for (auto& t : th) t.join();
	}
	(void)nUnconf;
	std::cout << "\n===== SUMMARY: families run " << done << " of " << total << ", validation " << vPass << "/" << vTotal << " PASS, REAL hits " << nReal << ", spurious " << nSpur
		<< ", basis-only " << nBasis << ", const-only " << nConstOnly << ", eval failures " << nFail << "; min normBound";
	for (int w : weights) std::cout << " w" << w << " " << (haveNb[w] ? minNb[w].toString("%.3Re") : "-");
	std::cout << "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== Chowla-Milnor numerical check: Hurwitz zeta values zeta(k, a/q) =====
namespace cm
{
	// c_j = B_{2j}/(2j)! for j=1..J at the current default precision; cached per precision.
	const std::vector<mpreal>& bernoulliOverFactorial(int J)
	{
		static std::mutex mu;
		static std::map<mp_prec_t, std::vector<mpreal>> cache;
		static std::vector<mpz_class> T; // tangent numbers T[1..]
		std::lock_guard<std::mutex> lk(mu);
		const mp_prec_t prec = mpreal::get_default_prec();
		auto& v = cache[prec];
		if ((int)v.size() >= J) return v;
		const int Jn = std::max(J, 2 * (int)v.size()) + 8;
		if ((int)T.size() <= Jn)
		{
			T.assign(Jn + 1, mpz_class(0));
			T[1] = 1;
			for (int k = 2; k <= Jn; ++k) T[k] = (k - 1) * T[k - 1];
			for (int k = 2; k <= Jn; ++k) for (int j = k; j <= Jn; ++j) T[j] = (j - k) * T[j - 1] + (j - k + 2) * T[j];
		}
		v.clear();
		mpz_class fact = 1; // (2j)!
		for (int j = 1; j <= Jn; ++j)
		{
			fact *= (2 * j - 1) * (2 * j);
			mpz_class p4; mpz_ui_pow_ui(p4.get_mpz_t(), 4, j);
			mpz_class num = 2 * j * T[j], den = p4 * (p4 - 1) * fact;
			mpreal c = mpreal(num.get_mpz_t(), prec) / mpreal(den.get_mpz_t(), prec);
			if ((j - 1) % 2) c = -c;
			v.push_back(c);
		}
		return v;
	}
	// Hurwitz zeta(s, x), integer s>=2, 0<x<=1, Euler-Maclaurin, at the current default precision.
	mpreal hurwitz(int s, const mpreal& x)
	{
		const int D = (int)std::floor(mpreal::get_default_prec() / 3.3219280948873623);
		const long N = 2L * D + 20;
		mpreal sum = 0;
		for (long n = 0; n < N; ++n)
		{
			mpreal inv = mpreal(1) / (x + n), t = inv;
			for (int i = 1; i < s; ++i) t *= inv;
			sum += t;
		}
		const mpreal y = x + N, iy = mpreal(1) / y;
		mpreal ys = iy; for (int i = 1; i < s; ++i) ys *= iy;     // y^-s
		sum += ys * y / (s - 1) + ys / 2;
		const int Jmax = (int)(0.4 * D) + 100;
		const auto& c = bernoulliOverFactorial(Jmax);
		const mpreal eps = mpfr::pow(mpreal(10), -(D + 5));
		mpreal rising = s, pw = ys * iy; // j=1: s * y^{-s-1}
		const mpreal iy2 = iy * iy;
		for (int j = 1; j <= Jmax; ++j)
		{
			const mpreal term = c[j - 1] * rising * pw;
			sum += term;
			if (mpfr::abs(term) < eps) return sum;
			rising *= mpreal(s + 2 * j - 1) * (s + 2 * j);
			pw *= iy2;
		}
		throw std::runtime_error("hurwitz: Euler-Maclaurin did not converge");
	}
	int jacobi(long a, long n) // n odd positive
	{
		a %= n; if (a < 0) a += n;
		int r = 1;
		while (a)
		{
			while (a % 2 == 0) { a /= 2; if (n % 8 == 3 || n % 8 == 5) r = -r; }
			std::swap(a, n);
			if (a % 4 == 3 && n % 4 == 3) r = -r;
			a %= n;
		}
		return n == 1 ? r : 0;
	}
	int kronecker(long D, long n) // n >= 1
	{
		int r = 1;
		while (n % 2 == 0) { n /= 2; if (D % 2 == 0) return 0; const long m = ((D % 8) + 8) % 8; if (m == 3 || m == 5) r = -r; }
		return r * jacobi(D, n);
	}
	bool isFundamental(int D)
	{
		if (D % 4 == 1) { for (int p = 2; p * p <= D; ++p) if (D % (p * p) == 0) return false; return D > 1; }
		if (D % 4 == 0) { const int m = D / 4; if (m % 4 != 2 && m % 4 != 3) return false; for (int p = 2; p * p <= m; ++p) if (m % (p * p) == 0) return false; return true; }
		return false;
	}
}

void test_pslq_chowla_milnor(int digits, int qMax, std::vector<int> weights)
{
	using Vec = std::vector<mpreal>;
	using bbp::zetaVal;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_CM_THREADS", 10));
	digits = (int)envInt("ZETA_CM_DIGITS", digits);
	qMax = (int)envInt("ZETA_CM_QMAX", qMax);
	const int maxPhiA = (int)envInt("ZETA_CM_MAXPHI_A", 1000), maxQB = (int)envInt("ZETA_CM_MAXQ_B", qMax), maxD = (int)envInt("ZETA_CM_MAXD", 60), minQ = (int)envInt("ZETA_CM_MINQ", 3);
	const bool both = envInt("ZETA_CM_BOTH", 0) != 0, noVal = envInt("ZETA_CM_NOVAL", 0) != 0, countOnly = envInt("ZETA_CM_COUNT_ONLY", 0) != 0;
	const int digitsV = (int)envInt("ZETA_CM_DIGITS_V", 1500);
	const char* onlyEnv = std::getenv("ZETA_CM_ONLY"); // e.g. "A1:5:3,B:7:3,D:5:3"
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/chowla_milnor_" << digits << "digits.txt" << std::endl;
	std::cout << "Chowla-Milnor check, Hurwitz zeta(k,a/q) via Euler-Maclaurin; q in [" << minQ << "," << qMax << "], weights";
	for (int k : weights) std::cout << " " << k;
	std::cout << "; digits " << digits << "; A1 = {zeta(k,a/q), gcd=1} + {1} (covers A; set ZETA_CM_BOTH=1 to also run A), maxPhiA=" << maxPhiA << "; B = even parts + {1, pi^k}, q<=" << maxQB
		<< "; D = {L(k,chi_D), zeta(k), pi^k, sqrt(D) pi^k, 1} for fundamental D<=" << maxD << std::endl;

	struct Job { std::string kind; int q, k; bool val = false; std::string name, expect; int dg = 0; std::function<Vec(int)> cols; std::vector<std::string> labels; double est = 0; };
	std::vector<Job> jobs;
	auto coprimeList = [](int q) { std::vector<int> r; for (int a = 1; a < q; ++a) if (std::gcd(a, q) == 1) r.push_back(a); return r; };
	auto model = [&](int n, int dg) { return 80.0 * std::pow(n / 50.0, 3.0) * std::pow(dg / 2500.0, 2.5); };
	auto hz = [](int k, int a, int q) { return cm::hurwitz(k, mpreal(a) / q); };
	auto mkA = [&](const std::string& kind, int q, int k, bool withOne, bool val, const std::string& nm, const std::string& expect, int dg, bool addZ)
	{
		Job J; J.kind = kind; J.q = q; J.k = k; J.val = val; J.name = nm; J.expect = expect; J.dg = dg;
		const auto as = coprimeList(q);
		if (addZ) J.labels.push_back("zeta(" + std::to_string(k) + ")");
		for (int a : as) J.labels.push_back("H(" + std::to_string(k) + "," + std::to_string(a) + "/" + std::to_string(q) + ")");
		if (withOne) J.labels.push_back("1");
		J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); Vec v; if (addZ) v.push_back(zetaVal(k)); for (int a : as) v.push_back(hz(k, a, q)); if (withOne) v.push_back(1); return v; };
		J.est = model((int)J.labels.size(), dg);
		return J;
	};
	// validations
	if (!noVal)
	{
		jobs.push_back(mkA("V1", 5, 3, false, true, "V1 q=5 k=3: {zeta(3), H(3,a/5), a=1..4}", "sum_a H(3,a/5) = 124 zeta(3)", digitsV, true));
		{
			Job J; J.kind = "V2"; J.q = 4; J.k = 3; J.val = true; J.name = "V2 q=4 k=3: {H(3,1/4), H(3,3/4), pi^3}"; J.expect = "H(3,1/4)-H(3,3/4) = 2 pi^3"; J.dg = digitsV;
			J.labels = { "H(3,1/4)", "H(3,3/4)", "pi^3" };
			J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); const mpreal pi = mpfr::const_pi(); return Vec{ cm::hurwitz(3, mpreal(1) / 4), cm::hurwitz(3, mpreal(3) / 4), pi * pi * pi }; };
			jobs.push_back(J);
		}
		{
			Job J; J.kind = "V3"; J.q = 3; J.k = 3; J.val = true; J.name = "V3 q=3 k=3: {H(3,1/3), H(3,2/3), pi^3/sqrt3}"; J.expect = "H(3,1/3)-H(3,2/3) = 4 pi^3/(3 sqrt3)"; J.dg = digitsV;
			J.labels = { "H(3,1/3)", "H(3,2/3)", "pi^3/sqrt3" };
			J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); const mpreal pi = mpfr::const_pi(); return Vec{ cm::hurwitz(3, mpreal(1) / 3), cm::hurwitz(3, mpreal(2) / 3), pi * pi * pi / mpfr::sqrt(mpreal(3)) }; };
			jobs.push_back(J);
		}
		{
			Job J; J.kind = "V4"; J.q = 4; J.k = 2; J.val = true; J.name = "V4 weight 2: {H(2,1/4), pi^2, G}"; J.expect = "H(2,1/4) = pi^2 + 8G"; J.dg = digitsV;
			J.labels = { "H(2,1/4)", "pi^2", "G" };
			J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); const mpreal pi = mpfr::const_pi(); return Vec{ cm::hurwitz(2, mpreal(1) / 4), pi * pi, mpfr::const_catalan() }; };
			jobs.push_back(J);
		}
	}
	for (int k : weights)
	{
		for (int q = minQ; q <= qMax; ++q)
		{
			const int phi = (int)coprimeList(q).size();
			if (phi + 1 <= maxPhiA)
			{
				jobs.push_back(mkA("A1", q, k, true, false, "A1 q=" + std::to_string(q) + " k=" + std::to_string(k), "", digits, false));
				if (both) jobs.push_back(mkA("A", q, k, false, false, "A q=" + std::to_string(q) + " k=" + std::to_string(k), "", digits, false));
			}
			if (q <= maxQB)
			{
				Job J; J.kind = "B"; J.q = q; J.k = k; J.name = "B q=" + std::to_string(q) + " k=" + std::to_string(k); J.dg = digits;
				std::vector<int> half; for (int a : coprimeList(q)) if (2 * a < q) half.push_back(a);
				for (int a : half) J.labels.push_back("E(" + std::to_string(a) + "/" + std::to_string(q) + ")");
				J.labels.push_back("1"); J.labels.push_back("pi^" + std::to_string(k));
				J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); Vec v; for (int a : half) v.push_back(hz(k, a, q) + hz(k, q - a, q)); v.push_back(1); v.push_back(mpfr::pow(mpfr::const_pi(), mpreal(k))); return v; };
				J.est = model((int)J.labels.size(), digits);
				jobs.push_back(J);
			}
		}
		for (int D = 5; D <= maxD; ++D)
		{
			if (!cm::isFundamental(D)) continue;
			Job J; J.kind = "D"; J.q = D; J.k = k; J.name = "D D=" + std::to_string(D) + " k=" + std::to_string(k); J.dg = digits;
			J.labels = { "L(" + std::to_string(k) + ",chi_" + std::to_string(D) + ")", "zeta(" + std::to_string(k) + ")", "pi^" + std::to_string(k), "sqrt" + std::to_string(D) + "*pi^" + std::to_string(k), "1" };
			J.cols = [=](int d)
			{
				mpreal::set_default_prec(mpfr::digits2bits(d));
				mpreal L = 0;
				for (int a = 1; a < D; ++a) { const int ch = cm::kronecker(D, a); if (ch) L += ch * cm::hurwitz(k, mpreal(a) / D); }
				L /= mpfr::pow(mpreal(D), mpreal(k));
				const mpreal pk = mpfr::pow(mpfr::const_pi(), mpreal(k));
				return Vec{ L, zetaVal(k), pk, mpfr::sqrt(mpreal(D)) * pk, mpreal(1) };
			};
			J.est = model(5, digits) + 5; // dominated by Hurwitz evaluation
			jobs.push_back(J);
		}
	}
	if (onlyEnv)
	{
		std::set<std::string> only; { std::stringstream ss(onlyEnv); std::string t; while (std::getline(ss, t, ',')) only.insert(t); }
		std::vector<Job> keep;
		for (auto& J : jobs) if (J.val || only.count(J.kind + ":" + std::to_string(J.q) + ":" + std::to_string(J.k))) keep.push_back(J);
		jobs = keep;
	}
	std::map<std::string, int> perKind; double totalEst = 0, maxEst = 0;
	for (auto& J : jobs) if (!J.val) { ++perKind[J.kind]; totalEst += J.est; maxEst = std::max(maxEst, J.est); }
	std::cout << "JOBS:"; for (auto& kv : perKind) std::cout << " " << kv.first << "=" << kv.second;
	std::cout << "; model CPU estimate " << totalEst / 3600 << " h (wall on " << nThreads << " threads ~ " << std::max(totalEst / nThreads, maxEst) / 3600 << " h, longest job " << maxEst / 60 << " min)" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	// Hurwitz sanity checks
	if (!noVal)
	{
		mpreal::set_default_prec(mpfr::digits2bits(digitsV));
		const mpreal pi = mpfr::const_pi(), z3 = zetaVal(3);
		auto lg = [](const mpreal& x) { return x == 0 ? std::string("exact 0") : "1e" + std::to_string((int)std::floor(mpfr::log10(mpfr::abs(x)).toDouble())); };
		std::cout << "Hurwitz checks at " << digitsV << " digits (residuals): z(3,1/2)-7z3 " << lg(cm::hurwitz(3, mpreal(1) / 2) - 7 * z3)
			<< "; z(3,1/4)+z(3,3/4)-56z3 " << lg(cm::hurwitz(3, mpreal(1) / 4) + cm::hurwitz(3, mpreal(3) / 4) - 56 * z3)
			<< "; z(3,1/4)-z(3,3/4)-2pi^3 " << lg(cm::hurwitz(3, mpreal(1) / 4) - cm::hurwitz(3, mpreal(3) / 4) - 2 * pi * pi * pi)
			<< "; z(3,1/3)-z(3,2/3)-4pi^3/(3sqrt3) " << lg(cm::hurwitz(3, mpreal(1) / 3) - cm::hurwitz(3, mpreal(2) / 3) - 4 * pi * pi * pi / (3 * mpfr::sqrt(mpreal(3)))) << std::endl;
	}
	std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.val != b.val ? a.val : a.est > b.est; });
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nNone = 0, vFail = 0;
	mpreal minNb; bool haveNb = false; std::string minNbJob;
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]()
			{
				for (size_t kk; (kk = next++) < jobs.size();)
				{
					const Job& J = jobs[kk];
					const auto t0 = std::chrono::steady_clock::now();
					std::string out; bool ok = true;
					try
					{
						Vec v = J.cols(J.dg);
						mpreal::set_default_prec(mpfr::digits2bits(J.dg));
						const PslqResult r = pslq(v);
						const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
						if (r.status == PslqResult::Status::Found)
						{
							const int d2 = 2 * J.dg;
							Vec w = J.cols(d2);
							mpreal::set_default_prec(mpfr::digits2bits(d2));
							mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
							const bool verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
							out = std::string(J.val ? "VALIDATION " : "") + (verified ? "FOUND [REAL" : "FOUND [SPURIOUS") + "] (check at " + std::to_string(d2) + " digits) [" + J.name + "] n=" + std::to_string(v.size()) + " [" + std::to_string(secs) + " s]: " + hyp::relString(r.relation, J.labels) + " = 0" + (J.val ? "   (expected: " + J.expect + ")" : std::string());
							std::lock_guard<std::mutex> lk(mtx);
							if (J.val) { if (!verified) ++vFail; } else (verified ? nReal : nSpur) += 1;
							std::cout << out << std::endl;
						}
						else
						{
							out = std::string(J.val ? "VALIDATION FAIL " : "") + "NONE [" + J.name + "] n=" + std::to_string(v.size()) + " digits=" + std::to_string(J.dg) + " normBound=" + r.normBound.toString("%.3Re") + " [" + std::to_string(secs) + " s]";
							std::lock_guard<std::mutex> lk(mtx);
							if (J.val) ++vFail; else { ++nNone; if (!haveNb || r.normBound < minNb) { minNb = r.normBound; haveNb = true; minNbJob = J.name; } }
							std::cout << out << std::endl;
						}
					}
					catch (const std::exception& e) { std::lock_guard<std::mutex> lk(mtx); std::cout << "ERROR [" << J.name << "]: " << e.what() << std::endl; ++vFail; }
					(void)ok;
				}
			});
	for (auto& t : th) t.join();
	std::cout << "\n===== SUMMARY: validation failures/errors " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", none " << nNone << "; min normBound " << (haveNb ? minNb.toString("%.3Re") + " at [" + minNbJob + "]" : std::string("-")) << "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== log p extension of the non-homogeneous exclusions (weight 3 / weight 5 with log p, p prime) =====
void test_pslq_zeta3_logprimes(int digits)
{
	using Vec = std::vector<mpreal>;
	using bbp::zetaVal;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_LP_THREADS", 10));
	digits = (int)envInt("ZETA_LP_DIGITS", digits);
	const int digitsV = (int)envInt("ZETA_LP_DIGITS_V", 1500);
	const bool noVal = envInt("ZETA_LP_NOVAL", 0) != 0, countOnly = envInt("ZETA_LP_COUNT_ONLY", 0) != 0, noL2b = envInt("ZETA_LP_NO_L2B", 0) != 0;
	const char* onlyEnv = std::getenv("ZETA_LP_ONLY"); // comma separated substrings of job names
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_logprimes_" << digits << "digits.txt" << std::endl;
	std::cout << "log-p extension: L1 {z3,pi^3,pi^2 log p,log^3 p, p<100}; L2a {z3,pi^3,pi^2 log p, logp logq logr, p<=13}; L2b = L2a + pi logp logq; L3 per prime p in 3..97 {pi^i log^j p z3^k, i+j<=5,k<=1}; "
		"L4 w=5 {z5, pi^2 z3, z3 log^2 p, pi^4 log p, pi^2 log^3 p, log^5 p, p<=31}; m2l, digits " << digits << " (validations " << digitsV << ")" << std::endl;

	struct Job { std::string name, expect; bool val = false; int dg = 0; std::function<Vec(int)> cols; std::vector<std::string> labels; double est = 0; };
	std::vector<Job> jobs;
	auto primesBelow = [](int n) { std::vector<int> p; for (int i = 2; i < n; ++i) { bool ok = true; for (int d = 2; d * d <= i; ++d) if (i % d == 0) { ok = false; break; } if (ok) p.push_back(i); } return p; };
	auto model = [&](int n, int dg) { return 220.0 * std::pow(n / 62.0, 2.9) * std::pow(dg / 3000.0, 2.5); };
	auto li3half = [](int d) { mpreal s = 0, p = 1; const long K = (long)(d * 3.33) + 20; for (long k = 1; k <= K; ++k) { p /= 2; s += p / mpreal(k * k * k); } return s; };
	auto ipow = [](const mpreal& x, int e) { mpreal r = 1; for (int i = 0; i < e; ++i) r *= x; return r; };

	// A "column spec" = label + evaluator from (pi, z3, logs map). Build a Job from spec list.
	struct Spec { std::string label; std::function<mpreal(const mpreal& pi, const mpreal& z3, const std::function<mpreal(int)>& lg)> f; };
	auto mkJob = [&](const std::string& name, std::vector<Spec> specs, int dg, bool val, const std::string& expect,
		std::function<mpreal(const mpreal&, const mpreal&, const std::function<mpreal(int)>&)> plant = nullptr)
	{
		Job J; J.name = name; J.val = val; J.expect = expect; J.dg = dg;
		for (auto& s : specs) J.labels.push_back(s.label);
		J.cols = [=](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal pi = mpfr::const_pi();
			std::map<int, mpreal> cache;
			std::function<mpreal(int)> lg = [&](int p) { auto it = cache.find(p); if (it == cache.end()) it = cache.emplace(p, mpfr::log(mpreal(p))).first; return it->second; };
			const mpreal z3 = plant ? plant(pi, mpreal(0), lg) : zetaVal(3); // plant: replacement value for zeta(3) in every column
			Vec v;
			for (size_t i = 0; i < specs.size(); ++i) v.push_back(specs[i].f(pi, z3, lg));
			return v;
		};
		J.est = model((int)specs.size(), dg);
		return J;
	};
	using LG = std::function<mpreal(int)>;
	auto z3Spec = Spec{ "zeta(3)", [](const mpreal&, const mpreal& z3, const LG&) { return z3; } };
	auto pi3Spec = Spec{ "pi^3", [](const mpreal& pi, const mpreal&, const LG&) { return pi * pi * pi; } };
	auto L1specs = [&]()
	{
		std::vector<Spec> s = { z3Spec, pi3Spec };
		for (int p : primesBelow(100))
		{
			s.push_back({ "pi^2*log" + std::to_string(p), [=](const mpreal& pi, const mpreal&, const LG& lg) { return pi * pi * lg(p); } });
			s.push_back({ "log" + std::to_string(p) + "^3", [=](const mpreal&, const mpreal&, const LG& lg) { mpreal l = lg(p); return l * l * l; } });
		}
		return s;
	};
	auto L2specs = [&](bool withPi)
	{
		std::vector<Spec> s = { z3Spec, pi3Spec };
		const auto ps = primesBelow(14);
		for (int p : ps) s.push_back({ "pi^2*log" + std::to_string(p), [=](const mpreal& pi, const mpreal&, const LG& lg) { return pi * pi * lg(p); } });
		for (size_t i = 0; i < ps.size(); ++i) for (size_t j = i; j < ps.size(); ++j) for (size_t k = j; k < ps.size(); ++k)
		{
			const int a = ps[i], b = ps[j], c = ps[k];
			s.push_back({ "log" + std::to_string(a) + "*log" + std::to_string(b) + "*log" + std::to_string(c), [=](const mpreal&, const mpreal&, const LG& lg) { return lg(a) * lg(b) * lg(c); } });
		}
		if (withPi)
			for (size_t i = 0; i < ps.size(); ++i) for (size_t j = i; j < ps.size(); ++j)
			{
				const int a = ps[i], b = ps[j];
				s.push_back({ "pi*log" + std::to_string(a) + "*log" + std::to_string(b), [=](const mpreal& pi, const mpreal&, const LG& lg) { return pi * lg(a) * lg(b); } });
			}
		return s;
	};
	auto L3specs = [&](int p)
	{
		std::vector<Spec> s;
		for (int k = 0; k <= 1; ++k) for (int i = 0; i <= 5; ++i) for (int j = 0; i + j <= 5; ++j)
		{
			std::string lab = (i ? "pi^" + std::to_string(i) : std::string()) + (j ? std::string(i ? "*" : "") + "L" + std::to_string(p) + "^" + std::to_string(j) : std::string()) + (k ? std::string(i || j ? "*" : "") + "z3" : std::string());
			if (lab.empty()) lab = "1";
			s.push_back({ lab, [=](const mpreal& pi, const mpreal& z3, const LG& lg) { mpreal t = ipow(pi, i) * ipow(lg(p), j); if (k) t *= z3; return t; } });
		}
		// put a z3-containing column first so a planted replacement can use index 0
		std::stable_sort(s.begin(), s.end(), [](const Spec& a, const Spec& b) { return (a.label.find("z3") != std::string::npos) > (b.label.find("z3") != std::string::npos); });
		return s;
	};
	// validations
	if (!noVal)
	{
		{
			auto s = L1specs(); s.push_back({ "Li3(1/2)", [=](const mpreal&, const mpreal&, const LG&) { return li3half(mpreal::get_default_prec() / 3.32); } });
			jobs.push_back(mkJob("V1 L1 + Li3(1/2) column", s, digitsV, true, "24 Li3(1/2) = 21 z3 - 2 pi^2 log2 + 4 log2^3"));
		}
		jobs.push_back(mkJob("V2 L1 with z3 := w = 3pi^2 log7 - 5 log^3 11 + pi^3/7", L1specs(), digitsV, true, "7w - 21 pi^2 log7 + 35 log11^3 - pi^3",
			[](const mpreal& pi, const mpreal&, const LG& lg) { return 3 * pi * pi * lg(7) - 5 * lg(11) * lg(11) * lg(11) + pi * pi * pi / 7; }));
		jobs.push_back(mkJob("V3 L2b with z3 := w = pi^2 log3 + 2 log3 log5 log13 - pi log2 log7/3", L2specs(true), digitsV, true, "3w - 3pi^2 log3 - 6 log3 log5 log13 + pi log2 log7",
			[](const mpreal& pi, const mpreal&, const LG& lg) { return pi * pi * lg(3) + 2 * lg(3) * lg(5) * lg(13) - pi * lg(2) * lg(7) / 3; }));
		jobs.push_back(mkJob("V4 L3 p=97 with z3 := w = (pi^2 log97 - 3 log^4 97)/(pi+1)", L3specs(97), digitsV, true, "(pi+1) w - pi^2 log97 + 3 log97^4",
			[](const mpreal& pi, const mpreal&, const LG& lg) { const mpreal l = lg(97); return (pi * pi * l - 3 * l * l * l * l) / (pi + 1); }));
	}
	jobs.push_back(mkJob("L1 weight-3 linear, p<100", L1specs(), digits, false, ""));
	jobs.push_back(mkJob("L2a weight-3 products p<=13", L2specs(false), digits, false, ""));
	if (!noL2b) jobs.push_back(mkJob("L2b = L2a + pi*log*log", L2specs(true), digits, false, ""));
	for (int p : primesBelow(100)) if (p != 2) jobs.push_back(mkJob("L3 p=" + std::to_string(p), L3specs(p), digits, false, ""));
	{
		std::vector<Spec> s = { { "zeta(5)", [](const mpreal&, const mpreal&, const LG&) { return zetaVal(5); } },
			{ "pi^2*z3", [](const mpreal& pi, const mpreal& z3, const LG&) { return pi * pi * z3; } } };
		for (int p : primesBelow(32))
		{
			const std::string P = std::to_string(p);
			s.push_back({ "z3*log" + P + "^2", [=](const mpreal&, const mpreal& z3, const LG& lg) { return z3 * lg(p) * lg(p); } });
			s.push_back({ "pi^4*log" + P, [=](const mpreal& pi, const mpreal&, const LG& lg) { return ipow(pi, 4) * lg(p); } });
			s.push_back({ "pi^2*log" + P + "^3", [=](const mpreal& pi, const mpreal&, const LG& lg) { return pi * pi * ipow(lg(p), 3); } });
			s.push_back({ "log" + P + "^5", [=](const mpreal&, const mpreal&, const LG& lg) { return ipow(lg(p), 5); } });
		}
		jobs.push_back(mkJob("L4 weight-5 restricted, p<=31", s, digits, false, ""));
	}
	if (onlyEnv)
	{
		std::vector<std::string> only; { std::stringstream ss(onlyEnv); std::string t; while (std::getline(ss, t, ',')) only.push_back(t); }
		std::vector<Job> keep;
		for (auto& J : jobs) { bool k = J.val; for (auto& o : only) if (J.name.find(o) != std::string::npos) k = true; if (k) keep.push_back(J); }
		jobs = keep;
	}
	double tot = 0, mx = 0; int nprod = 0;
	for (auto& J : jobs) if (!J.val) { tot += J.est; mx = std::max(mx, J.est); ++nprod; }
	std::cout << "JOBS: " << nprod << " production (+" << (jobs.size() - nprod) << " validations); model CPU " << tot / 3600 << " h, wall on " << nThreads << " threads ~ " << std::max(tot / nThreads, mx) / 3600 << " h (longest " << mx / 60 << " min)" << std::endl;
	for (auto& J : jobs) if (!J.val) std::cout << "  " << J.name << ": n=" << J.labels.size() << " est " << J.est / 60 << " min" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.val != b.val ? a.val : a.est > b.est; });
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nNone = 0, vFail = 0;
	mpreal minNb; bool haveNb = false; std::string minNbJob;
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]()
			{
				for (size_t kk; (kk = next++) < jobs.size();)
				{
					const Job& J = jobs[kk];
					const auto t0 = std::chrono::steady_clock::now();
					Vec v = J.cols(J.dg);
					mpreal::set_default_prec(mpfr::digits2bits(J.dg));
					const PslqResult r = pslq(v);
					const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
					if (r.status == PslqResult::Status::Found)
					{
						const int d2 = std::min(2 * J.dg, 9500);
						bool verified = false;
						if (d2 > J.dg)
						{
							Vec w = J.cols(d2);
							mpreal::set_default_prec(mpfr::digits2bits(d2));
							mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
							verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
						}
						std::string out = std::string(J.val ? "VALIDATION " : "") + (verified ? "FOUND [REAL" : "FOUND [SPURIOUS") + "] (check at " + std::to_string(d2) + " digits) [" + J.name + "] n=" + std::to_string(v.size()) + " [" + std::to_string(secs) + " s]: " + hyp::relString(r.relation, J.labels) + " = 0" + (J.val ? "   (expected: " + J.expect + ")" : std::string());
						std::lock_guard<std::mutex> lk(mtx);
						if (J.val) { if (!verified) ++vFail; } else (verified ? nReal : nSpur) += 1;
						std::cout << out << std::endl;
					}
					else
					{
						std::lock_guard<std::mutex> lk(mtx);
						if (J.val) ++vFail; else { ++nNone; if (!haveNb || r.normBound < minNb) { minNb = r.normBound; haveNb = true; minNbJob = J.name; } }
						std::cout << (J.val ? "VALIDATION FAIL " : "") << "NONE [" << J.name << "] n=" << v.size() << " digits=" << J.dg << " normBound=" << r.normBound.toString("%.3Re") << " [" << secs << " s]" << std::endl;
					}
				}
			});
	for (auto& t : th) t.join();
	std::cout << "\n===== SUMMARY: validation failures " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", none " << nNone << "; min normBound " << (haveNb ? minNb.toString("%.3Re") + " at [" + minNbJob + "]" : std::string("-")) << "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// Sun-type series with higher-order poles:  S_j = sum_{n>=1} z^n (1)_n^m / prod (r_i)_n * n^j / (n^A (2n-1)^B), j = 0..A+B-w.
// Columns [weight-w constants, 1, S_0..S_{A+B-w}]. Stage 1b: harmonic columns for the m=5 kernels (w=5).
// ============================================================================
namespace hypp
{
	// terms t_n (n = 1..N), t_n = z^n (1)_n^m / prod (r_i)_n, computed at digits2bits(digits)+256 bits; cached per thread.
	struct TCache { std::string key; std::vector<mpreal> t; };
	const std::vector<mpreal>* genTerms(const PFam& f, int digits)
	{
		thread_local TCache cache;
		const std::string key = KName(f.blk) + "|" + ZName(f) + "|" + std::to_string(digits);
		if (cache.key == key) return cache.t.empty() ? nullptr : &cache.t;
		cache.key = key; cache.t.clear();
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 256);
		std::vector<std::pair<int, int>> prm;
		for (int bi : f.blk) for (auto& pq : blocks()[bi].pq) prm.push_back(pq);
		const int m = (int)prm.size();
		mpreal zp = mpfr::pow(mpreal(2), (long)f.a) * mpfr::pow(mpreal(3), (long)f.b) * mpfr::pow(mpreal(5), (long)f.c) * mpfr::pow(mpreal(7), (long)f.d);
		if (f.sign < 0) zp = -zp;
		for (auto& pq : prm) zp *= (long)pq.second;
		const mpreal eps = mpfr::pow(mpreal(2), -(long)bits - 150);
		mpreal a = 1;
		bool ok = false; int small = 0;
		std::vector<unsigned long> den(m), num(m);
		for (long n = 1; n < 400000; ++n)
		{
			for (int j = 0; j < m; ++j) den[j] = (unsigned long)prm[j].second * (unsigned long)(n - 1) + (unsigned long)prm[j].first;
			mpreal t = a * zp;
			for (unsigned long g : packFactors(den)) t /= g;
			for (int j = 0; j < m; ++j) num[j] = (unsigned long)n;
			a = t;
			for (unsigned long g : packFactors(num)) a *= g;
			cache.t.push_back(a);
			const mpreal tn = mpfr::abs(a) * mpreal(n) * mpreal(n) * mpreal(n) * mpreal(n);
			if (tn < eps && n > 10) { if (++small >= 3) { ok = true; break; } } else small = 0;
			if (mpfr::abs(a) > mpfr::pow(mpreal(2), (long)200)) break;
		}
		mpreal::set_default_prec(saved);
		if (!ok) { cache.t.clear(); return nullptr; }
		return &cache.t;
	}
	// weight-w constants (target constants first); then "1" is appended by the caller
	const PC& sunConsts(int w, int digits)
	{
		static std::mutex m;
		static std::map<std::pair<int, int>, std::shared_ptr<PC>> cache;
		{ std::lock_guard<std::mutex> lk(m); auto it = cache.find({ w, digits }); if (it != cache.end()) return *it->second; }
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 64);
		auto c = std::make_shared<PC>();
		const mpreal pi = mpfr::const_pi();
		auto Z = [](int k) { return mpfr::zeta(mpreal(k)); };
		std::vector<mpreal> v; std::vector<std::string> lab;
		auto add = [&](const mpreal& x, const std::string& l) { v.push_back(x); lab.push_back(l); };
		if (w == 3) add(Z(3), "zeta3");
		else if (w == 4) add(mpfr::pow(pi, mpreal(4)), "pi^4");
		else if (w == 5) { add(Z(5), "zeta5"); add(pi * pi * Z(3), "pi^2*zeta3"); }
		else if (w == 6) { add(mpfr::pow(pi, mpreal(6)), "pi^6"); add(Z(3) * Z(3), "zeta3^2"); }
		else if (w == 7) { add(Z(7), "zeta7"); add(pi * pi * Z(5), "pi^2*zeta5"); add(mpfr::pow(pi, mpreal(4)) * Z(3), "pi^4*zeta3"); }
		for (auto& x : v) { mpreal o; o.set_prec(bits); o = x; c->v.push_back(o); }
		c->lab = lab;
		mpreal::set_default_prec(saved);
		std::lock_guard<std::mutex> lk(m);
		auto& slot = cache[{ w, digits }]; if (!slot) slot = c; return *slot;
	}
	// Generic vector builder: returns the full column vector, labels, nconst (number of weight constants, before the "1" column), nbase (index of first S/T column)
	struct SunBuild { std::vector<mpreal> vec; std::vector<std::string> lab; int nconst = 0, nbase = 0; };
	bool buildSun(const PFam& f, int w, int digits, SunBuild& out, bool harmonic = false, const std::vector<long>* Q = nullptr)
	{
		const std::vector<mpreal>* T = genTerms(f, digits);
		if (!T) return false;
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 256);
		const int ncol = harmonic ? 3 : f.A + f.B - w + 1;
		std::vector<mpreal> S(ncol, mpreal(0)), Hs;
		if (harmonic) Hs.assign(4, mpreal(0));
		mpreal H[5] = { mpreal(0), mpreal(0), mpreal(0), mpreal(0), mpreal(0) };
		for (size_t n = 1; n <= T->size(); ++n)
		{
			mpreal base = (*T)[n - 1];
			if (!harmonic)
			{
				for (int i = 0; i < f.A; ++i) base /= (unsigned long)n;
				for (int i = 0; i < f.B; ++i) base /= (unsigned long)(2 * n - 1);
				S[0] += base; mpreal tk = base;
				for (int k = 1; k < ncol; ++k) { tk *= (unsigned long)n; S[k] += tk; }
			}
			else
			{
				mpreal b7 = (*T)[n - 1];
				for (int i = 0; i < 7; ++i) b7 /= (unsigned long)n;
				S[0] += b7; mpreal tk = b7;
				for (int k = 1; k < 3; ++k) { tk *= (unsigned long)n; S[k] += tk; }
				long q = 0, pw = 1; for (long c : *Q) { q += c * pw; pw *= (long)n; }
				mpreal b5 = (*T)[n - 1];
				for (int i = 0; i < 5; ++i) b5 /= (unsigned long)n;
				b5 *= q;
				for (int r = 1; r <= 4; ++r)
				{
					for (long k = (long)r * ((long)n - 1) + 1; k <= (long)r * (long)n; ++k) H[r] += mpreal(1) / mpreal((unsigned long)(k * k));
					Hs[r - 1] += b5 * H[r];
				}
			}
		}
		const PC& C = sunConsts(w, digits);
		auto rnd = [&](const mpreal& x) { mpreal o; o.set_prec(bits); o = x; return o; };
		out.vec.clear(); out.lab = C.lab;
		for (auto& c : C.v) out.vec.push_back(rnd(c));
		out.nconst = (int)out.vec.size();
		out.vec.push_back(rnd(mpreal(1))); out.lab.push_back("1");
		out.nbase = (int)out.vec.size();
		for (int k = 0; k < ncol; ++k) { out.vec.push_back(rnd(S[k])); out.lab.push_back("S" + std::to_string(k)); }
		for (size_t r = 0; r < Hs.size(); ++r) { out.vec.push_back(rnd(Hs[r])); out.lab.push_back("T" + std::to_string(r + 1)); }
		mpreal::set_default_prec(saved);
		return true;
	}
	struct SunRes { bool evalFail = false, hit = false, verified = false, constOnly = false, haveNb = false; int peels = 0; std::string rel, basisRel; mpreal normBound; std::vector<mpreal> relation; };
	SunRes runSun(const std::function<bool(int, SunBuild&)>& builder, int digits, const std::set<std::string>* trivialSet = nullptr)
	{
		SunRes R;
		const auto saved = mpreal::get_default_prec();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		SunBuild B;
		if (!builder(digits, B)) { R.evalFail = true; mpreal::set_default_prec(saved); return R; }
		std::vector<int> active; for (int i = 0; i < (int)B.vec.size(); ++i) active.push_back(i);
		while (true)
		{
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			std::vector<mpreal> x; std::vector<std::string> xl;
			for (int c : active) { x.push_back(B.vec[c]); xl.push_back(B.lab[c]); }
			const PslqResult r = pslq(x);
			if (r.status != PslqResult::Status::Found) { R.normBound = r.normBound; R.haveNb = true; break; }
			std::string s;
			for (size_t i = 0; i < r.relation.size(); ++i) { const std::string c = r.relation[i].toString("%.0Rf"); if (c == "0" || c == "-0") continue; s += (s.empty() ? "" : " + ") + c + "*" + xl[i]; }
			R.rel = s;
			bool involvesConst = false;
			for (size_t i = 0; i < active.size(); ++i) if (active[i] < B.nconst && r.relation[i] != 0) involvesConst = true;
			if (involvesConst && trivialSet) // relation made only of "trivial" columns (e.g. the w=3 formula re-expressed): treat as basis-only
			{
				bool allTriv = true;
				for (size_t i = 0; i < active.size(); ++i) if (r.relation[i] != 0 && !trivialSet->count(xl[i])) allTriv = false;
				if (allTriv) involvesConst = false;
			}
			if (involvesConst)
			{
				R.hit = true; R.relation = r.relation;
				SunBuild B2;
				mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
				if (builder(2 * digits, B2))
				{
					mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
					mpreal sm = 0;
					for (size_t i = 0; i < active.size(); ++i) sm += r.relation[i] * B2.vec[active[i]];
					R.verified = mpfr::abs(sm) < mpfr::pow(mpreal(10), -1.6 * digits);
				}
				break;
			}
			int drop = -1;
			for (int i = (int)active.size() - 1; i >= 0; --i) if (active[i] >= B.nbase && r.relation[i] != 0) { drop = i; break; }
			if (R.peels == 0) R.basisRel = R.rel;
			if (drop < 0) { R.constOnly = true; break; }
			active.erase(active.begin() + drop); ++R.peels;
		}
		mpreal::set_default_prec(saved);
		return R;
	}
}

void test_pslq_zeta_sun_type(int digits)
{
	using namespace hypp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_SUN_THREADS", 10));
	digits = (int)envInt("ZETA_SUN_DIGITS", digits);
	const bool noVal = envInt("ZETA_SUN_NOVAL", 0) != 0, countOnly = envInt("ZETA_SUN_COUNT_ONLY", 0) != 0;
	const int amax = (int)envInt("ZETA_SUN_AMAX", 9), bmax = (int)envInt("ZETA_SUN_BMAX", 6), wmin = (int)envInt("ZETA_SUN_WMIN", 3), wmax = (int)envInt("ZETA_SUN_WMAX", 7);
	const int stage = (int)envInt("ZETA_SUN_STAGE", 3); // bit0: stage 1, bit1: stage 1b
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_sun_type_" << digits << "digits.txt" << std::endl;
	std::cout << "Sun-type: S_j = sum z^n (1)_n^m/prod(r)_n n^j/(n^A (2n-1)^B), j=0..A+B-w, A<=" << amax << ", B<=" << bmax << ", w=" << wmin << ".." << wmax << ", PSLQ m2l " << digits << " digits, hits verified at 2x" << std::endl;
	// block indices: 0:d1 1:d2 2:d3 3:d4 4:d5
	struct Pt { std::string name; PFam f; bool cg; };
	auto mk = [](std::vector<int> blk, int sign, int a, int b, int c) { PFam f; f.w = 0; f.mode = 0; f.blk = blk; f.sign = sign; f.a = a; f.b = b; f.c = c; f.d = 0; return f; };
	std::vector<Pt> pts;
	auto add = [&](std::vector<int> blk, int sign, int a, int b, int c, bool cg = false) { PFam f = mk(blk, sign, a, b, c); std::sort(f.blk.begin(), f.blk.end()); pts.push_back({ Name(f), f, cg }); };
	add({ 1 }, -1, -2, 0, 0); add({ 1 }, 1, -2, 0, 0); add({ 1 }, -1, -3, 0, 0);
	add({ 1,1 }, 1, -4, 0, 0); add({ 2 }, -1, 0, -3, 0);
	add({ 1,1,1 }, 1, -6, 0, 0); add({ 1,1,1 }, 1, -2, 0, 0); add({ 1,1,1 }, -1, -3, 0, 0);
	add({ 1,2 }, 1, 1, -3, 0); add({ 1,2 }, 1, 4, -3, 0); add({ 1,2 }, -1, -2, 0, 0);
	add({ 1,3 }, -1, -4, 2, 0); add({ 1,3 }, 1, -8, 4, 0);
	add({ 2,2 }, 1, 0, -6, 0);
	add({ 1,1,1,1,1 }, -1, -2, 0, 0, true); add({ 1,1,1,1,1 }, -1, -10, 0, 0, true); add({ 1,1,1,2 }, -1, 0, -3, 0, true);
	add({ 1,4 }, -1, 8, 0, -5, true); add({ 1,2,3 }, -1, 4, -3, 0, true);
	add({ 1,1,1,1,1,2 }, 1, 2, -3, 0); // m=7 d2^5*d3, z=4/27 (w=4 validation, Cohen-Guillera #20)
	struct Val { std::string name; int ptIdx; int w, A, B; };
	std::vector<Val> vals;
	auto findPt = [&](std::vector<int> blk, int sign, int a, int b, int c) { PFam f = mk(blk, sign, a, b, c); std::sort(f.blk.begin(), f.blk.end()); for (size_t i = 0; i < pts.size(); ++i) { const PFam& g = pts[i].f; if (g.blk == f.blk && g.sign == f.sign && g.a == f.a && g.b == f.b && g.c == f.c) return (int)i; } return -1; };
	vals.push_back({ "V-Amdeberhan w=3: sum (-1)^(n-1)(56n^2-32n+5)/(n^3(2n-1)^2 C(2n,n)C(3n,n)) = 4 zeta3 [d3, z=-1/27, A=3,B=2]", findPt({ 2 }, -1, 0, -3, 0), 3, 3, 2 });
	vals.push_back({ "V-Amdeberhan w=4: (28n^2-18n+3)/(n^4(2n-1)^3) -> zeta(4) multiple [d3, z=-1/27, A=4,B=3]", findPt({ 2 }, -1, 0, -3, 0), 4, 4, 3 });
	vals.push_back({ "V-Sun/Au w=5: (560n^4-640n^3+408n^2-136n+17)/(n^5(2n-1)^4) -> 180 zeta5 - 56/3 pi^2 zeta3 [d3, z=-1/27, A=5,B=4]", findPt({ 2 }, -1, 0, -3, 0), 5, 5, 4 });
	vals.push_back({ "V-Apery w=3: sum (-1)^(n-1)/(n^3 C(2n,n)) = 2/5 zeta3 [d2, z=-1/4, A=3,B=0]", findPt({ 1 }, -1, -2, 0, 0), 3, 3, 0 });
	vals.push_back({ "V-Gosper w=3: (30n-11)/(n^3(2n-1)) over C(2n,n)^2 [d2^2, z=1/16, A=3,B=1]", findPt({ 1,1 }, 1, -4, 0, 0), 3, 3, 1 });
	vals.push_back({ "V-ChuZhang118 w=3: (364n^2-227n+36)/(n^4(2n-1)) [d3^2, z=1/729, A=4,B=1]", findPt({ 2,2 }, 1, 0, -6, 0), 3, 4, 1 });
	vals.push_back({ "V-CG#20 w=4: d2^5 d3, z=4/27, (92n^3-84n^2+27n-3)/n^7 = 720 zeta4 [A=7,B=0]", findPt({ 1,1,1,1,1,2 }, 1, 2, -3, 0), 4, 7, 0 });
	// jobs: (point, w)
	struct Job { int pt, w; };
	std::vector<Job> jobs;
	if (stage & 1) for (size_t i = 0; i < pts.size(); ++i) for (int w = wmin; w <= wmax; ++w) jobs.push_back({ (int)i, w });
	long long nPairs = 0;
	for (int A = 0; A <= amax; ++A) for (int B = 0; B <= bmax; ++B) for (int w = wmin; w <= wmax; ++w) if (A + B >= w) ++nPairs;
	std::cout << "STAGE 1: " << pts.size() << " special points, " << jobs.size() << " (point,w) groups, (A,B,w) triples per point " << nPairs << ", total PSLQ runs <= " << nPairs * (long long)pts.size() << std::endl;
	std::cout << "STAGE 1b: 5 m=5 kernels, harmonic columns w=5" << std::endl;
	if (countOnly) return;

	auto runOne = [&](const PFam& base, int w, int A, int B) {
		PFam f = base; f.A = A; f.B = B;
		return runSun([&](int d, SunBuild& out) { return buildSun(f, w, d, out); }, digits);
	};
	int vPass = 0, vTotal = 0;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS (stage 1, direct) =====" << std::endl;
		for (const auto& v : vals)
		{
			if (v.ptIdx < 0) { std::cout << "FAIL " << v.name << " (point missing)" << std::endl; ++vTotal; continue; }
			++vTotal;
			const SunRes r = runOne(pts[v.ptIdx].f, v.w, v.A, v.B);
			const bool pass = !r.evalFail && r.hit && r.verified;
			std::cout << (pass ? "PASS " : "FAIL ") << v.name << std::endl << "   relation: " << r.rel << " (peels " << r.peels << ")" << std::endl;
			if (pass) ++vPass;
		}
	}
	std::mutex mtx;
	long long nHitReal = 0, nHitSpur = 0, nHitNew = 0, nFail = 0, nRuns = 0;
	std::map<std::string, int> firstHit; // group key -> first hit A+B (for dominance info)
	// ---------- stage 1
	std::atomic<size_t> next{ 0 };
	auto stage1worker = [&]()
	{
		for (size_t k; (k = next++) < jobs.size();)
		{
			const Pt& P = pts[jobs[k].pt]; const int w = jobs[k].w;
			std::vector<std::pair<int, int>> hitPairs;
			std::vector<std::pair<int, int>> order;
			for (int A = 0; A <= amax; ++A) for (int B = 0; B <= bmax; ++B) if (A + B >= w) order.push_back({ A, B });
			std::sort(order.begin(), order.end(), [](auto& x, auto& y) { return x.first + x.second != y.first + y.second ? x.first + x.second < y.first + y.second : x.first < y.first; });
			double minNbLog = 1e300; std::string out;
			long long runs = 0, fails = 0;
			for (auto pr : order)
			{
				bool dom = false;
				for (auto h : hitPairs) if (h.first <= pr.first && h.second <= pr.second) { dom = true; break; }
				if (dom) continue;
				const SunRes r = runOne(P.f, w, pr.first, pr.second);
				++runs;
				if (r.evalFail) { ++fails; continue; }
				if (r.haveNb) minNbLog = std::min(minNbLog, (double)mpfr::log10(r.normBound).toDouble());
				if (r.hit)
				{
					hitPairs.push_back(pr);
					bool known = P.cg && w == 3;
					for (const auto& v : vals) if (v.ptIdx == jobs[k].pt && v.w == w && v.A == pr.first && v.B == pr.second) known = true;
					const bool isNew = r.verified && !known;
					std::lock_guard<std::mutex> lk(mtx);
					(r.verified ? nHitReal : nHitSpur) += 1; if (isNew) ++nHitNew;
					std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << (known ? ", known" : ", NOT in validation list") << "] " << P.name << " w=" << w << " A=" << pr.first << " B=" << pr.second << ": " << r.rel << " = 0" << std::endl;
				}
			}
			std::lock_guard<std::mutex> lk(mtx);
			nRuns += runs; nFail += fails;
			std::cout << "GROUP done " << P.name << " w=" << w << ": runs " << runs << ", hits " << hitPairs.size() << ", min log10 normBound " << (minNbLog < 1e299 ? std::to_string(minNbLog) : "-") << ", elapsed " << elapsed() << " s" << std::endl;
		}
	};
	if (stage & 1)
	{
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(stage1worker);
		for (auto& t : th) t.join();
	}
	// ---------- stage 1b
	if (stage & 2)
	{
		std::cout << "\n===== STAGE 1b (harmonic, w=5) =====" << std::endl;
		std::vector<int> cgIdx; for (size_t i = 0; i < pts.size(); ++i) if (pts[i].cg) cgIdx.push_back((int)i);
		std::atomic<size_t> nx{ 0 };
		int hpPass = -1;
		auto w1b = [&]()
		{
			for (size_t k; (k = nx++) < cgIdx.size();)
			{
				const Pt& P = pts[cgIdx[k]];
				// numerator Q(n) from the w=3 relation of this kernel
				PFam f3 = P.f; f3.w = 3;
				std::vector<long> Q;
				{
					const auto sv = mpreal::get_default_prec();
					mpreal::set_default_prec(mpfr::digits2bits(300));
					std::vector<mpreal> v; std::vector<std::string> lb; int nb;
					if (buildVector(f3, 300, v, lb, nb))
					{
						const PslqResult r = pslq(v);
						if (r.status == PslqResult::Status::Found && r.relation[0] != 0)
							for (int i = 2; i < (int)r.relation.size(); ++i) Q.push_back(r.relation[i].toLong());
					}
					mpreal::set_default_prec(sv);
				}
				std::lock_guard<std::mutex> lk0(mtx);
				if (Q.empty()) { std::cout << "STAGE1b " << P.name << ": could not determine Q" << std::endl; continue; }
				std::string qs; for (size_t i = 0; i < Q.size(); ++i) qs += (i ? "," : "") + std::to_string(Q[i]);
				// run (outside lock would be nicer; keep simple)
				const SunRes r = runSun([&](int d, SunBuild& out) { return buildSun(P.f, 5, d, out, true, &Q); }, digits);
				const bool hp = (P.f.blk == std::vector<int>({ 1,1,1,1,1 }) && P.f.a == -10);
				std::cout << "STAGE1b " << P.name << " (Q coeffs " << qs << ", columns zeta5, pi^2 zeta3, 1, S0..S2, T1..T4): " << (r.evalFail ? "EVALFAIL" : r.hit ? std::string("HIT [") + (r.verified ? "REAL" : "SPURIOUS") + "] " + r.rel + " = 0" : std::string("no relation, log10 normBound ") + (r.haveNb ? std::to_string(mpfr::log10(r.normBound).toDouble()) : "-")) << (r.peels ? " (peels " + std::to_string(r.peels) + ", first basis-only: " + r.basisRel + ")" : "") << (hp ? "   <- Hessami Pilehrood 2008 validation" : "") << std::endl;
				if (hp) hpPass = (r.hit && r.verified) ? 1 : 0;
				if (r.hit && r.verified) { ++nHitReal; if (!hp) ++nHitNew; }
			}
		};
		std::vector<std::thread> th;
		for (unsigned t = 0; t < std::min<unsigned>(nThreads, 5); ++t) th.emplace_back(w1b);
		for (auto& t : th) t.join();
		std::cout << "STAGE1b validation (Hessami Pilehrood): " << (hpPass == 1 ? "PASS" : "FAIL") << std::endl;
		++vTotal; if (hpPass == 1) ++vPass;
	}
	std::cout << "\n===== SUMMARY: validation " << vPass << "/" << vTotal << " PASS, PSLQ runs " << nRuns << ", REAL hits " << nHitReal << " (not in validation/known list: " << nHitNew << "), spurious " << nHitSpur << ", eval failures " << nFail << "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== P2: headline exclusions at high precision (polynomial PSLQ, only the top degree) =====
void test_pslq_headline_exclusions_highprec(int digits, int degree)
{
	using bbp::zetaVal;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	digits = (int)envInt("ZETA_HL_DIGITS", digits);
	degree = (int)envInt("ZETA_HL_DEGREE", degree);
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_HL_THREADS", 10));
	const int digitsV = (int)envInt("ZETA_HL_DIGITS_V", 2000);
	const bool noVal = envInt("ZETA_HL_NOVAL", 0) != 0;
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/headline_exclusions_" << digits << "digits_deg" << degree << ".txt" << std::endl;
	std::cout << "polynomial PSLQ (m2l), degree exactly " << degree << " only (contains all lower degrees), " << digits << " digits; detection ~ 10^(0.8*D/(deg+1)) = 10^" << 0.8 * digits / (degree + 1)
		<< "; zeta values from data files when digits+guard <= 10000 digits, else mpfr::zeta" << std::endl;
	if (!noVal)
	{
		std::cout << "\n===== VALIDATIONS (" << digitsV << " digits) =====" << std::endl;
		auto cosT = PolySearchTarget{ "V1 cos(2pi/101) (degree 50)", [](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return mpfr::cos(2 * mpfr::const_pi() / 101); } };
		auto plT = PolySearchTarget{ "V2 2^(1/5)+3^(1/6) (degree 30)", [](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return mpfr::pow(mpreal(2), mpreal(1) / 5) + mpfr::pow(mpreal(3), mpreal(1) / 6); } };
		const auto s1 = reportPolynomialSearchParallel({ cosT }, digitsV, 50, true, std::min(2u, nThreads));
		const auto s2 = reportPolynomialSearchParallel({ plT }, digitsV, 30, true, std::min(2u, nThreads));
		std::cout << (s1.verified[0] >= 1 ? "PASS " : "FAIL ") << "V1 cos(2pi/101)" << std::endl;
		std::cout << (s2.verified[0] >= 1 ? "PASS " : "FAIL ") << "V2 2^(1/5)+3^(1/6)" << std::endl;
	}
	auto Z = [](int k, int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return zetaVal(k); };
	auto P = [](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); return mpfr::const_pi(); };
	std::vector<PolySearchTarget> targets = {
		{ "zeta3/pi^3", [=](int d) { return Z(3, d) / mpfr::pow(P(d), mpreal(3)); } },
		{ "zeta5/pi^5", [=](int d) { return Z(5, d) / mpfr::pow(P(d), mpreal(5)); } },
		{ "zeta7/pi^7", [=](int d) { return Z(7, d) / mpfr::pow(P(d), mpreal(7)); } },
		{ "zeta3", [=](int d) { return Z(3, d); } },
		{ "zeta5", [=](int d) { return Z(5, d); } },
		{ "zeta3*zeta7/zeta5^2", [=](int d) { return Z(3, d) * Z(7, d) / (Z(5, d) * Z(5, d)); } },
		{ "zeta3^5/zeta5^3", [=](int d) { return mpfr::pow(Z(3, d), mpreal(5)) / mpfr::pow(Z(5, d), mpreal(3)); } },
		{ "zeta3*zeta5/(pi*zeta7)", [=](int d) { return Z(3, d) * Z(5, d) / (P(d) * Z(7, d)); } },
		{ "zeta3^2/(pi*zeta5)", [=](int d) { return Z(3, d) * Z(3, d) / (P(d) * Z(5, d)); } },
		{ "zeta3*zeta5/pi^8", [=](int d) { return Z(3, d) * Z(5, d) / mpfr::pow(P(d), mpreal(8)); } },
	};
	std::cout << "\n===== PRODUCTION: " << targets.size() << " targets, degree " << degree << ", " << digits << " digits, " << nThreads << " threads =====" << std::endl;
	reportPolynomialSearchParallel(targets, digits, degree, true, nThreads);
	std::cout << "total elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count() << " s" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== P3: independence bundle =====
void test_pslq_independence_bundle(int digits)
{
	using Vec = std::vector<mpreal>;
	using bbp::zetaVal;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_IB_THREADS", 10));
	digits = (int)envInt("ZETA_IB_DIGITS", digits); // used for (b), (c)
	const int digitsA = (int)envInt("ZETA_IB_DIGITS_A", 9000), digitsA2 = (int)envInt("ZETA_IB_DIGITS_A2", 5000), digitsV = (int)envInt("ZETA_IB_DIGITS_V", 800);
	const bool noVal = envInt("ZETA_IB_NOVAL", 0) != 0, countOnly = envInt("ZETA_IB_COUNT_ONLY", 0) != 0;
	const char* onlyEnv = std::getenv("ZETA_IB_ONLY");
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/independence_bundle.txt" << std::endl;
	std::cout << "independence bundle: (a) {1, z(2k+1)/pi^(2k+1), k=1..49} " << digitsA << " digits; (a') (1,sqrt d) x {1, z(2k+1)/pi^(2k+1), k<=12}, d=2,3,5, " << digitsA2
		<< " digits; (b) {z(k), pi^k, 1, L(k,chi_D), sqrt(D) L(k,chi_D)}, k=3,5, 18 real quad D<=60, " << digits << " digits; (c) zeta3 with {pi L(2,chi_-d), sqrt(d) pi L(2,chi_-d)} d<=60 + {pi^3, pi^2 log2, pi^2 log3}, " << digits << " digits" << std::endl;

	struct Job { std::string name, expect; bool val = false; int dg = 0; std::function<Vec(int)> cols; std::vector<std::string> labels; double est = 0; };
	std::vector<Job> jobs;
	auto isFund = [](int D)
	{
		auto sqfree = [](long m) { m = std::labs(m); for (long p = 2; p * p <= m; ++p) if (m % (p * p) == 0) return false; return true; };
		if (D == 1 || D == 0) return false;
		const long mod4 = ((D % 4) + 4) % 4;
		if (mod4 == 1) return sqfree(D);
		if (mod4 == 0) { const long m = D / 4; const long m4 = ((m % 4) + 4) % 4; return (m4 == 2 || m4 == 3) && sqfree(m); }
		return false;
	};
	std::vector<int> realD, imagD;
	for (int D = 5; D <= 60; ++D) if (isFund(D)) realD.push_back(D);
	for (int d = 3; d <= 60; ++d) if (isFund(-d)) imagD.push_back(d);
	auto model = [&](int n, int dg) { return 120.0 * std::pow(n / 50.0, 2.9) * std::pow(dg / 4000.0, 2.5); };
	// L(k, chi_D) at the current default precision
	auto Lval = [](int k, int D)
	{
		const int aD = std::abs(D);
		mpreal L = 0;
		for (int a = 1; a < aD; ++a) { const int ch = cm::kronecker(D, a); if (ch) L += ch * cm::hurwitz(k, mpreal(a) / aD); }
		return L / mpfr::pow(mpreal(aD), mpreal(k));
	};
	auto pw = [](const mpreal& x, int e) { mpreal r = 1; for (int i = 0; i < e; ++i) r *= x; return r; };
	// (a): columns {1, z(2k+1)/pi^(2k+1)}; optional replacement of the last column by `lastRep`
	auto makeA = [&](const std::string& name, int dg, bool val, const std::string& expect, bool plant)
	{
		Job J; J.name = name; J.val = val; J.expect = expect; J.dg = dg;
		J.labels.push_back("1");
		for (int k = 1; k <= 49; ++k) J.labels.push_back("z" + std::to_string(2 * k + 1) + "/pi^" + std::to_string(2 * k + 1));
		J.cols = [=](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal pi = mpfr::const_pi();
			Vec v = { mpreal(1) };
			mpreal pk = pi * pi * pi;
			for (int k = 1; k <= 49; ++k) { v.push_back(zetaVal(2 * k + 1) / pk); pk *= pi * pi; }
			if (plant) v.back() = 3 * v[48] + mpreal(1) / 5;   // z99/pi^99 := 3 z97/pi^97 + 1/5
			return v;
		};
		J.est = model(50, dg);
		return J;
	};
	auto makeA2 = [&](int d0, int dg, bool val, const std::string& expect, bool plant)
	{
		Job J; J.name = std::string(val ? "V" : "") + "a' d=" + std::to_string(d0) + (plant ? " planted" : ""); J.val = val; J.expect = expect; J.dg = dg;
		for (int k = 0; k <= 12; ++k) J.labels.push_back(k ? "z" + std::to_string(2 * k + 1) + "/pi^" + std::to_string(2 * k + 1) : std::string("1"));
		for (int k = 0; k <= 12; ++k) J.labels.push_back("sqrt" + std::to_string(d0) + "*" + (k ? "z" + std::to_string(2 * k + 1) + "/pi^" + std::to_string(2 * k + 1) : std::string("1")));
		J.cols = [=](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal pi = mpfr::const_pi();
			Vec x = { mpreal(1) };
			mpreal pk = pi * pi * pi;
			for (int k = 1; k <= 12; ++k) { x.push_back(zetaVal(2 * k + 1) / pk); pk *= pi * pi; }
			if (plant) x.back() = (1 + mpfr::sqrt(mpreal(d0))) * x[1] + 3;   // z25/pi^25 := (1+sqrt d) z3/pi^3 + 3
			Vec v = x; const mpreal sd = mpfr::sqrt(mpreal(d0));
			for (auto& t : x) v.push_back(sd * t);
			return v;
		};
		J.est = model(26, dg);
		return J;
	};
	auto makeB = [&](int k, int dg, bool val, bool plant, const std::string& expect)
	{
		Job J; J.name = std::string(val ? "Vb planted " : "b ") + "k=" + std::to_string(k); J.val = val; J.expect = expect; J.dg = dg;
		J.labels = { "zeta(" + std::to_string(k) + ")", "pi^" + std::to_string(k), "1" };
		for (int D : realD) { J.labels.push_back("L(" + std::to_string(k) + ",chi_" + std::to_string(D) + ")"); J.labels.push_back("sqrt" + std::to_string(D) + "*L" + std::to_string(D)); }
		J.cols = [=](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal pi = mpfr::const_pi();
			Vec v = { zetaVal(k), pw(pi, k), mpreal(1) };
			for (int D : realD) { const mpreal L = Lval(k, D); v.push_back(L); v.push_back(mpfr::sqrt(mpreal(D)) * L); }
			if (plant) v[0] = 2 * v[3 + 2 * 0] + 3 * v[4 + 2 * 0] - v[1] / 7; // zeta := 2 L_5 + 3 sqrt5 L_5 - pi^k/7  (D=5 is realD[0])
			return v;
		};
		J.est = model((int)J.labels.size(), dg) + 0.8 * 18 * 35 * std::pow(dg / 3000.0, 2.5);
		return J;
	};
	auto makeC = [&](int dg, bool val, bool plant, const std::string& expect)
	{
		Job J; J.name = std::string(val ? "Vc planted " : "c ") + "zeta3 vs pi L(2,chi_-d)"; J.val = val; J.expect = expect; J.dg = dg;
		J.labels = { "zeta(3)" };
		for (int d : imagD) { J.labels.push_back("pi*L(2,chi_-" + std::to_string(d) + ")"); if (d != 4) J.labels.push_back("sqrt" + std::to_string(d) + "*pi*L(2,chi_-" + std::to_string(d) + ")"); } // d=4: sqrt(4) rational, column would be dependent
		J.labels.push_back("pi^3"); J.labels.push_back("pi^2*log2"); J.labels.push_back("pi^2*log3");
		J.cols = [=](int d)
		{
			mpreal::set_default_prec(mpfr::digits2bits(d));
			const mpreal pi = mpfr::const_pi();
			Vec v = { zetaVal(3) };
			std::vector<mpreal> Ls;
			for (int dd : imagD) { const mpreal L = pi * Lval(2, -dd); Ls.push_back(L); v.push_back(L); if (dd != 4) v.push_back(mpfr::sqrt(mpreal(dd)) * L); }
			v.push_back(pi * pi * pi); v.push_back(pi * pi * mpfr::log(mpreal(2))); v.push_back(pi * pi * mpfr::log(mpreal(3)));
			if (plant)
			{
				// zeta3 := 2 pi L(2,chi_-7) - 5 sqrt19 pi L(2,chi_-19) + pi^2 log3/3
				size_t i7 = 0, i19 = 0; for (size_t i = 0; i < imagD.size(); ++i) { if (imagD[i] == 7) i7 = i; if (imagD[i] == 19) i19 = i; }
				v[0] = 2 * Ls[i7] - 5 * mpfr::sqrt(mpreal(19)) * Ls[i19] + pi * pi * mpfr::log(mpreal(3)) / 3;
			}
			return v;
		};
		J.est = model((int)J.labels.size(), dg) + 0.8 * 21 * 35 * std::pow(dg / 3000.0, 2.5);
		return J;
	};
	std::cout << "real quadratic D (" << realD.size() << "):"; for (int D : realD) std::cout << " " << D;
	std::cout << "\nimaginary quadratic -d (" << imagD.size() << "):"; for (int d : imagD) std::cout << " " << d; std::cout << std::endl;
	if (!noVal)
	{
		{
			Job J; J.name = "V-L L(3,chi_-4)=pi^3/32: {L(3,chi_-4), pi^3}"; J.val = true; J.expect = "32 L - pi^3"; J.dg = digitsV; J.labels = { "L(3,chi_-4)", "pi^3" };
			J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); const mpreal pi = mpfr::const_pi(); return Vec{ Lval(3, -4), pi * pi * pi }; };
			jobs.push_back(J);
		}
		{
			Job J; J.name = "V-G zeta(2,1/4)=pi^2+8G"; J.val = true; J.expect = "H - pi^2 - 8G"; J.dg = digitsV; J.labels = { "H(2,1/4)", "pi^2", "G" };
			J.cols = [=](int d) { mpreal::set_default_prec(mpfr::digits2bits(d)); const mpreal pi = mpfr::const_pi(); return Vec{ cm::hurwitz(2, mpreal(1) / 4), pi * pi, mpfr::const_catalan() }; };
			jobs.push_back(J);
		}
		jobs.push_back(makeA("Va planted (a): z99/pi^99 := 3 z97/pi^97 + 1/5", std::min(digitsV, 2000), true, "x99 - 3 x97 - 1/5", true));
		jobs.push_back(makeA2(2, digitsV, true, "x25 - (1+sqrt2) x3 - 3", true));
		jobs.push_back(makeB(3, digitsV, true, true, "zeta3 - 2 L5 - 3 sqrt5 L5 + pi^3/7"));
		jobs.push_back(makeC(digitsV, true, true, "zeta3 - 2 piL(2,-7) + 5 sqrt19 pi L(2,-19) - pi^2 log3/3"));
	}
	jobs.push_back(makeA("a {1, z(2k+1)/pi^(2k+1), k=1..49}", digitsA, false, "", false));
	for (int d0 : { 2, 3, 5 }) jobs.push_back(makeA2(d0, digitsA2, false, "", false));
	jobs.push_back(makeB(3, digits, false, false, ""));
	jobs.push_back(makeB(5, digits, false, false, ""));
	jobs.push_back(makeC(digits, false, false, ""));
	if (onlyEnv)
	{
		std::vector<std::string> only; { std::stringstream ss(onlyEnv); std::string t; while (std::getline(ss, t, ',')) only.push_back(t); }
		std::vector<Job> keep;
		for (auto& J : jobs) { bool k = J.val && std::getenv("ZETA_IB_KEEPVAL"); for (auto& o : only) if (J.name.find(o) != std::string::npos) k = true; if (k) keep.push_back(J); }
		jobs = keep;
	}
	double tot = 0, mx = 0; int nprod = 0;
	for (auto& J : jobs) if (!J.val) { tot += J.est; mx = std::max(mx, J.est); ++nprod; }
	std::cout << "JOBS: " << nprod << " production (+" << (jobs.size() - nprod) << " validations); model CPU " << tot / 3600 << " h, wall ~ " << std::max(tot / nThreads, mx) / 3600 << " h" << std::endl;
	for (auto& J : jobs) if (!J.val) std::cout << "  " << J.name << ": n=" << J.labels.size() << " digits=" << J.dg << " est " << J.est / 60 << " min" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.val != b.val ? a.val : a.est > b.est; });
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nNone = 0, vFail = 0;
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]()
			{
				for (size_t kk; (kk = next++) < jobs.size();)
				{
					const Job& J = jobs[kk];
					const auto t0 = std::chrono::steady_clock::now();
					try
					{
						Vec v = J.cols(J.dg);
						mpreal::set_default_prec(mpfr::digits2bits(J.dg));
						const PslqResult r = pslq(v);
						const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
						if (r.status == PslqResult::Status::Found)
						{
							const int d2 = std::min(2 * J.dg, 9500);
							bool verified = false;
							if (d2 > J.dg)
							{
								Vec w = J.cols(d2);
								mpreal::set_default_prec(mpfr::digits2bits(d2));
								mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
								verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
							}
							std::string out = std::string(J.val ? "VALIDATION " : "") + (verified ? "FOUND [REAL" : "FOUND [SPURIOUS") + "] (check at " + std::to_string(d2) + " digits) [" + J.name + "] n=" + std::to_string(v.size()) + " [" + std::to_string(secs) + " s]: " + hyp::relString(r.relation, J.labels) + " = 0" + (J.val ? "   (expected: " + J.expect + ")" : std::string());
							std::lock_guard<std::mutex> lk(mtx);
							if (J.val) { if (!verified) ++vFail; } else (verified ? nReal : nSpur) += 1;
							std::cout << out << std::endl;
						}
						else
						{
							std::lock_guard<std::mutex> lk(mtx);
							if (J.val) ++vFail; else ++nNone;
							std::cout << (J.val ? "VALIDATION FAIL " : "") << "NONE [" << J.name << "] n=" << v.size() << " digits=" << J.dg << " normBound=" << r.normBound.toString("%.3Re") << " [" << secs << " s]" << std::endl;
						}
					}
					catch (const std::exception& e) { std::lock_guard<std::mutex> lk(mtx); ++vFail; std::cout << "ERROR [" << J.name << "]: " << e.what() << std::endl; }
				}
			});
	for (auto& t : th) t.join();
	std::cout << "\n===== SUMMARY: validation failures/errors " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", none " << nNone << "; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// Stage 1c: harmonic "twist tower" for the m=5 Pochhammer kernels.
//   (a) symmetric kernels, orders m=1..4: columns [consts(order), 1, S_j = sum a_n n^j/n^(5+m) (j=0..2), T_r = sum a_n Q(n) H^(m)_{rn}/n^5 (r=1,2)]
//   (b) asymmetric kernels, order 1: columns [pi^4, zeta3, 1, T_r = sum a_n Q(n) H_{rn}/n^5, R_s = sum a_n/n^s (s=1..6), U_i = sum a_n/(n-1+r_i)]
// ============================================================================
namespace hypp
{
	// kind 0: (a) with order `order`; kind 1: (b)
	bool buildTower(const PFam& f, int kind, int order, const std::vector<int>& rs, const std::vector<long>& Q, int digits, SunBuild& out)
	{
		const std::vector<mpreal>* T = genTerms(f, digits);
		if (!T) return false;
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 256);
		std::vector<std::pair<int, int>> prm;
		for (int bi : f.blk) for (auto& pq : blocks()[bi].pq) prm.push_back(pq);
		std::vector<std::pair<int, int>> dist; // distinct parameters
		for (auto& p : prm) if (std::find(dist.begin(), dist.end(), p) == dist.end()) dist.push_back(p);
		std::vector<mpreal> S, R, U, Tr(rs.size(), mpreal(0)), H(rs.size(), mpreal(0));
		if (kind == 0) S.assign(3, mpreal(0));
		if (kind == 1) { R.assign(6, mpreal(0)); U.assign(dist.size(), mpreal(0)); }
		const int hord = kind == 0 ? order : 1;
		for (long n = 1; n <= (long)T->size(); ++n)
		{
			const mpreal& a = (*T)[n - 1];
			if (kind == 0)
			{
				mpreal b = a;
				for (int i = 0; i < 5 + order; ++i) b /= (unsigned long)n;
				S[0] += b; mpreal tk = b;
				for (int k = 1; k < 3; ++k) { tk *= (unsigned long)n; S[k] += tk; }
			}
			else
			{
				mpreal b = a;
				for (int s = 1; s <= 6; ++s) { b /= (unsigned long)n; R[s - 1] += b; }
				for (size_t i = 0; i < dist.size(); ++i) U[i] += a * (long)dist[i].second / (unsigned long)((unsigned long)dist[i].second * (unsigned long)(n - 1) + (unsigned long)dist[i].first);
			}
			long q = 0, pw = 1; for (long c : Q) { q += c * pw; pw *= n; }
			mpreal b5 = a;
			for (int i = 0; i < 5; ++i) b5 /= (unsigned long)n;
			b5 *= q;
			for (size_t ri = 0; ri < rs.size(); ++ri)
			{
				const long r = rs[ri];
				for (long k = r * (n - 1) + 1; k <= r * n; ++k)
				{
					unsigned long kp = 1; for (int i = 0; i < hord; ++i) kp *= (unsigned long)k;
					H[ri] += mpreal(1) / mpreal(kp);
				}
				Tr[ri] += b5 * H[ri];
			}
		}
		auto rnd = [&](const mpreal& x) { mpreal o; o.set_prec(bits); o = x; return o; };
		out.vec.clear(); out.lab.clear();
		if (kind == 0)
		{
			const PC& C = sunConsts(order + 3, digits);
			for (size_t i = 0; i < C.v.size(); ++i) { out.vec.push_back(rnd(C.v[i])); out.lab.push_back(C.lab[i]); }
		}
		else
		{
			mpreal::set_default_prec(bits + 64);
			const mpreal p4 = mpfr::pow(mpfr::const_pi(), mpreal(4)), z3 = mpfr::zeta(mpreal(3));
			out.vec.push_back(rnd(p4)); out.lab.push_back("pi^4");
			out.vec.push_back(rnd(z3)); out.lab.push_back("zeta3");
		}
		out.nconst = (int)out.vec.size();
		out.vec.push_back(rnd(mpreal(1))); out.lab.push_back("1");
		out.nbase = (int)out.vec.size();
		for (size_t k = 0; k < S.size(); ++k) { out.vec.push_back(rnd(S[k])); out.lab.push_back("S" + std::to_string(k)); }
		for (size_t k = 0; k < R.size(); ++k) { out.vec.push_back(rnd(R[k])); out.lab.push_back("R" + std::to_string(k + 1)); }
		for (size_t k = 0; k < U.size(); ++k) { out.vec.push_back(rnd(U[k])); out.lab.push_back("U(" + std::to_string(dist[k].first) + "/" + std::to_string(dist[k].second) + ")"); }
		for (size_t k = 0; k < Tr.size(); ++k) { out.vec.push_back(rnd(Tr[k])); out.lab.push_back("T" + std::to_string(rs[k])); }
		mpreal::set_default_prec(saved);
		return true;
	}
}

void test_pslq_zeta_harmonic_tower(int digits)
{
	using namespace hypp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_TOWER_THREADS", 10));
	digits = (int)envInt("ZETA_TOWER_DIGITS", digits);
	const int maxOrder = (int)envInt("ZETA_TOWER_MAXORDER", 4);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_harmonic_tower_" << digits << "digits.txt" << std::endl;
	std::cout << "Stage 1c harmonic tower, a_n = z^n (1)_n^5/prod(r)_n, PSLQ m2l " << digits << " digits, hits verified at 2x" << std::endl;
	auto mk = [](std::vector<int> blk, int sign, int a, int b, int c) { PFam f; f.w = 0; f.mode = 0; f.blk = blk; f.sign = sign; f.a = a; f.b = b; f.c = c; f.d = 0; std::sort(f.blk.begin(), f.blk.end()); return f; };
	struct K { std::string name; PFam f; bool sym; std::vector<int> rs; };
	std::vector<K> ks = {
		{ "AZ d2^5 z=-2^-10", mk({ 1,1,1,1,1 }, -1, -10, 0, 0), true, { 1, 2 } },
		{ "Guillera d2^5 z=-1/4", mk({ 1,1,1,1,1 }, -1, -2, 0, 0), true, { 1, 2 } },
		{ "Sun d2^3 d3 z=-1/27", mk({ 1,1,1,2 }, -1, 0, -3, 0), true, { 1, 2 } },
		{ "d2 d3 d4 z=-16/27", mk({ 1,2,3 }, -1, 4, -3, 0), false, { 1, 2, 3, 4 } },
		{ "d2 d5 z=-2^8/5^5", mk({ 1,4 }, -1, 8, 0, -5), false, { 1, 2, 5, 10 } } };
	// table of known entries: (kernel idx, order) -> expected constant column index in the relation
	struct Exp { int k, order, cidx; const char* what; };
	const std::vector<Exp> known = { { 0,1,0,"pi^4" }, { 0,2,0,"zeta5" }, { 0,3,1,"zeta3^2" }, { 0,4,0,"zeta7" }, { 1,1,0,"pi^4" }, { 2,1,0,"pi^4" }, { 2,3,1,"zeta3^2" } };
	struct Job { int k, order; };
	std::vector<Job> jobs;
	for (int k = 0; k < 3; ++k) for (int o = 1; o <= maxOrder; ++o) jobs.push_back({ k, o });
	jobs.push_back({ 3, 1 }); jobs.push_back({ 4, 1 });
	std::mutex mtx;
	std::atomic<size_t> next{ 0 };
	int nKnownPass = 0, nKnown = 0; long long nNew = 0, nBHits = 0;
	auto worker = [&]()
	{
		for (size_t j; (j = next++) < jobs.size();)
		{
			const K& K0 = ks[jobs[j].k]; const int order = jobs[j].order;
			// Q(n) from the kernel's w=3 relation
			std::vector<long> Q;
			{
				PFam f3 = K0.f; f3.w = 3;
				const auto sv = mpreal::get_default_prec();
				mpreal::set_default_prec(mpfr::digits2bits(300));
				std::vector<mpreal> v; std::vector<std::string> lb; int nb;
				if (buildVector(f3, 300, v, lb, nb))
				{
					const PslqResult r = pslq(v);
					if (r.status == PslqResult::Status::Found && r.relation[0] != 0)
						for (int i = 2; i < (int)r.relation.size(); ++i) Q.push_back(r.relation[i].toLong());
				}
				mpreal::set_default_prec(sv);
			}
			if (Q.empty()) { std::lock_guard<std::mutex> lk(mtx); std::cout << "[" << K0.name << " order " << order << "] could not determine Q" << std::endl; continue; }
			const int kind = K0.sym ? 0 : 1;
			static const std::set<std::string> trivB = { "zeta3", "1", "R1", "R2", "R3", "R4", "R5", "R6" };
			const SunRes r = runSun([&](int d, SunBuild& out) { return buildTower(K0.f, kind, order, K0.rs, Q, d, out); }, digits, kind == 1 ? &trivB : nullptr);
			std::lock_guard<std::mutex> lk(mtx);
			std::string qs; for (size_t i = 0; i < Q.size(); ++i) qs += (i ? "," : "") + std::to_string(Q[i]);
			std::cout << "[" << K0.name << ", order " << order << ", Q=" << qs << "] ";
			if (r.evalFail) { std::cout << "EVALFAIL" << std::endl; continue; }
			if (!r.hit) { std::cout << "no relation, log10 normBound " << (r.haveNb ? std::to_string(mpfr::log10(r.normBound).toDouble()) : "-") << (r.peels ? " (peels " + std::to_string(r.peels) + ")" : "") << std::endl; continue; }
			bool isKnown = false, pass = false; const char* what = "";
			for (const auto& e : known) if (e.k == jobs[j].k && e.order == order && K0.sym) { isKnown = true; what = e.what; pass = r.relation.size() > (size_t)e.cidx && r.relation[e.cidx] != 0 && r.verified; }
			std::cout << "HIT [" << (r.verified ? "REAL" : "SPURIOUS") << (isKnown ? ", expected table entry " + std::string(what) + (pass ? " : VALIDATION PASS" : " : VALIDATION FAIL") : std::string(K0.sym ? ", NOT in validation table" : ", asymmetric kernel order 1")) << "] " << r.rel << " = 0" << (r.peels ? " (peels " + std::to_string(r.peels) + ", first basis-only/trivial relation: " + r.basisRel + ")" : "") << std::endl;
			if (isKnown) { ++nKnown; if (pass) ++nKnownPass; }
			else if (r.verified) { ++nNew; if (!K0.sym) ++nBHits; }
		}
	};
	{
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(worker);
		for (auto& t : th) t.join();
	}
	// expected count of known entries among jobs run
	int expected = 0; for (const auto& e : known) if (e.order <= maxOrder) ++expected;
	std::cout << "\nSTAGE 1c (c): " << (nBHits ? "asymmetric kernel hit(s) found; order-2 extension NOT implemented here (needs the richer column set) -> report to lead" : "skipped (no asymmetric-kernel hit in (b))") << std::endl;
	std::cout << "\n===== SUMMARY: validation (table entries) " << nKnownPass << "/" << expected << " PASS (hits among table entries " << nKnown << "), other REAL hits " << nNew << " (of which asymmetric (b): " << nBHits << "); total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== Broad sweep: odd zeta values linearly related with coefficients that are monomials (rational exponents) in pi, e, gamma, log p =====
namespace tcs
{
	struct Job
	{
		std::string family, name, expect;
		bool val = false;
		std::vector<int> zset;                 // 0 = the column "1", else k for zeta(k)
		std::vector<int> gens;                 // indices into the generator list
		int qd = 1;                            // common denominator of exponents
		std::vector<std::vector<int>> mono;    // numerators per generator
		int dg = 0;
		double est = 0;
		std::function<void(std::map<int, mpreal>&, const std::vector<mpreal>&)> plant;
	};
	const char* kGenName[9] = { "pi", "e", "g", "L2", "L3", "L5", "L7", "L11", "L13" };
	std::vector<mpreal> genValues()
	{
		return { mpfr::const_pi(), mpfr::exp(mpreal(1)), mpfr::const_euler(), mpfr::log(mpreal(2)), mpfr::log(mpreal(3)), mpfr::log(mpreal(5)), mpfr::log(mpreal(7)), mpfr::log(mpreal(11)), mpfr::log(mpreal(13)) };
	}
	std::string monoLabel(const Job& J, const std::vector<int>& m)
	{
		std::string s;
		for (size_t i = 0; i < m.size(); ++i)
		{
			if (!m[i]) continue;
			std::string ex;
			if (J.qd == 1) ex = m[i] == 1 ? "" : "^" + std::to_string(m[i]);
			else { const int g = std::gcd(std::abs(m[i]), J.qd); ex = "^(" + std::to_string(m[i] / g) + (J.qd / g > 1 ? "/" + std::to_string(J.qd / g) : "") + ")"; }
			s += (s.empty() ? "" : "*") + std::string(kGenName[J.gens[i]]) + ex;
		}
		return s;
	}
	std::vector<std::string> labels(const Job& J)
	{
		std::vector<std::string> l;
		for (int z : J.zset) for (auto& m : J.mono)
		{
			const std::string ml = monoLabel(J, m), zl = z ? "z" + std::to_string(z) : std::string();
			l.push_back(zl.empty() ? (ml.empty() ? "1" : ml) : (ml.empty() ? zl : zl + "*" + ml));
		}
		return l;
	}
	std::vector<mpreal> columns(const Job& J, int d)
	{
		mpreal::set_default_prec(mpfr::digits2bits(d));
		const auto G = genValues();
		std::vector<mpreal> mv;
		for (auto& m : J.mono)
		{
			mpreal t = 1;
			for (size_t i = 0; i < m.size(); ++i) if (m[i]) t *= (J.qd == 1 ? mpfr::pow(G[J.gens[i]], mpreal(m[i])) : mpfr::pow(G[J.gens[i]], mpreal(m[i]) / J.qd));
			mv.push_back(t);
		}
		std::map<int, mpreal> Z;
		for (int z : J.zset) if (z) Z[z] = bbp::zetaVal(z);
		if (J.plant) J.plant(Z, G);
		std::vector<mpreal> v;
		for (int z : J.zset) for (auto& t : mv) v.push_back(z ? Z[z] * t : t);
		return v;
	}
	double model(int n, int dg) { return 440.0 * std::pow(n / 62.0, 2.9) * std::pow(dg / 3000.0, 2.5); }
}

void test_pslq_zeta_transcendental_coeff_sweep(int digits)
{
	using namespace tcs;
	using Vec = std::vector<mpreal>;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_TC_THREADS", 10));
	digits = (int)envInt("ZETA_TC_DIGITS", digits);
	const int digitsV = (int)envInt("ZETA_TC_DIGITS_V", 1200), nCapS = (int)envInt("ZETA_TC_SNMAX", 60), nCapP = (int)envInt("ZETA_TC_PNMAX", 50), nCapPH = (int)envInt("ZETA_TC_PHNMAX", 50);
	const bool t01Big = envInt("ZETA_TC_T01_BIG", 1) != 0; // T01 for Zsets with >= 4 elements
	const double partHours = (double)envInt("ZETA_TC_PART_MINUTES", 130) / 60.0;
	auto rOf = [](size_t zs, int cap) { int r = 1; while ((2 * (r + 1) + 1) * (2 * (r + 1) + 1) * (int)zs <= cap) ++r; return r; };
	const int parts = (int)envInt("ZETA_TC_PARTS", 1), part = (int)envInt("ZETA_TC_PART", 1);
	const long from = envInt("ZETA_TC_FROM", 0), to = envInt("ZETA_TC_TO", -1), stride = std::max(1L, envInt("ZETA_TC_STRIDE", 1));
	const bool countOnly = envInt("ZETA_TC_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_TC_NOVAL", 0) != 0, valAll = envInt("ZETA_TC_VAL", 0) != 0;
	const char* famEnv = std::getenv("ZETA_TC_FAMILIES");
	std::set<std::string> fams;
	{ std::stringstream ss(famEnv ? famEnv : "S1,S2,S3,P,PH,T01"); std::string t; while (std::getline(ss, t, ',')) fams.insert(t); }
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_transcendental_coeff_sweep_" << digits << "digits_part" << part << ".txt" << std::endl;
	std::cout << "sweep: sum_i c_i M_i Z_i = 0, M_i monomials (rational exponents) in {pi,e,gamma,log2,3,5,7,11,13}, Z in {1,z3,z5,z7,z9}; digits " << digits << "; families";
	for (auto& f : fams) std::cout << " " << f;
	std::cout << "; SNMAX " << nCapS << "; part " << part << "/" << parts << " (FROM " << from << " TO " << to << " STRIDE " << stride << ")" << std::endl;

	// all subsets of {1,z3,z5,z7,z9} of size 2..4 containing at least one zeta, plus the full 5-element set
	std::vector<std::vector<int>> zsets;
	{
		const int base[5] = { 0, 3, 5, 7, 9 };
		for (int mask = 1; mask < 32; ++mask)
		{
			std::vector<int> z; for (int i = 0; i < 5; ++i) if (mask >> i & 1) z.push_back(base[i]);
			if (z.size() < 2 || (z.size() == 1)) continue;
			if (z.size() == 2 && z[0] == 0 && false) continue;
			bool anyZ = false; for (int x : z) if (x) anyZ = true;
			if (anyZ) zsets.push_back(z);
		}
		std::stable_sort(zsets.begin(), zsets.end(), [](const std::vector<int>& a, const std::vector<int>& b) { return a.size() < b.size(); });
	}
	auto zname = [](const std::vector<int>& z) { std::string s = "{"; for (size_t i = 0; i < z.size(); ++i) s += (i ? "," : "") + (z[i] ? "z" + std::to_string(z[i]) : std::string("1")); return s + "}"; };
	std::vector<Job> jobs;
	auto add = [&](const std::string& fam, const std::vector<int>& zs, const std::vector<int>& gens, int qd, const std::vector<std::vector<int>>& mono)
	{
		Job J; J.family = fam; J.zset = zs; J.gens = gens; J.qd = qd; J.mono = mono; J.dg = digits;
		J.name = fam + " Z=" + zname(zs) + " g=";
		for (size_t i = 0; i < gens.size(); ++i) J.name += (i ? "," : "") + std::string(kGenName[gens[i]]);
		J.est = model((int)(zs.size() * mono.size()), digits);
		jobs.push_back(J);
	};
	auto grid = [](int ng, const std::vector<int>& vals)
	{
		std::vector<std::vector<int>> out; std::vector<int> cur(ng, 0);
		std::function<void(int)> rec = [&](int i) { if (i == ng) { out.push_back(cur); return; } for (int v : vals) { cur[i] = v; rec(i + 1); } };
		rec(0); return out;
	};
	// S families: q = 1, 2, 3
	for (int q = 1; q <= 3; ++q)
		if (fams.count("S" + std::to_string(q)))
			for (int g = 0; g < 9; ++g) for (auto& zs : zsets)
			{
				int m = nCapS / (int)zs.size(); if (m % 2 == 0) --m;
				const int half = (m - 1) / 2;
				std::vector<int> vals; for (int a = -half; a <= half; ++a) vals.push_back(a);
				add("S" + std::to_string(q), zs, { g }, q, grid(1, vals));
			}
	for (int a = 0; a < 9; ++a) for (int b = a + 1; b < 9; ++b)
	{
		auto rng = [](int r) { std::vector<int> v; for (int x = -r; x <= r; ++x) v.push_back(x); return v; };
		if (fams.count("P")) for (auto& zs : zsets) add("P", zs, { a, b }, 1, grid(2, rng(rOf(zs.size(), nCapP))));
		if (fams.count("PH")) for (auto& zs : zsets) add("PH", zs, { a, b }, 2, grid(2, rng(rOf(zs.size(), nCapPH))));
	}
	for (int a = 0; a < 9; ++a) for (int b = a + 1; b < 9; ++b) for (int c = b + 1; c < 9; ++c)
	{
		if (fams.count("T01")) for (auto& zs : zsets) { if (!t01Big && zs.size() >= 4) continue; add("T01", zs, { a, b, c }, 1, grid(3, { 0, 1 })); }
		if (fams.count("T3")) for (auto& zs : zsets) if (zs.size() == 3) add("T3", zs, { a, b, c }, 1, grid(3, { -1, 0, 1 }));
	}
	std::map<std::string, std::pair<int, double>> famStat;
	double total = 0;
	for (auto& J : jobs) { famStat[J.family].first++; famStat[J.family].second += J.est; total += J.est; }
	std::cout << "ZSETS " << zsets.size() << ":"; for (auto& z : zsets) std::cout << " " << zname(z); std::cout << std::endl;
	std::cout << "PARTS NEEDED for <= " << partHours << " h wall each on " << nThreads << " threads: " << std::ceil(total / nThreads / 3600 / partHours) << " (use ZETA_TC_PARTS=<that>, ZETA_TC_PART=1..)" << std::endl;
	std::cout << "TOTAL JOBS " << jobs.size() << ", model CPU " << total / 3600 << " h (wall on " << nThreads << " threads ~ " << total / nThreads / 3600 << " h)" << std::endl;
	for (auto& kv : famStat) std::cout << "  family " << kv.first << ": " << kv.second.first << " jobs, model CPU " << kv.second.second / 3600 << " h" << std::endl;

	// part selection: contiguous chunks of equal estimated cost; then FROM/TO/STRIDE on indices within the part list
	std::vector<size_t> ids;
	{
		double acc = 0; const double per = total / parts;
		for (size_t i = 0; i < jobs.size(); ++i)
		{
			const int p = std::min(parts, (int)(acc / per) + 1);
			if (p == part) ids.push_back(i);
			acc += jobs[i].est;
		}
	}
	{
		std::vector<size_t> sel;
		for (size_t k = 0; k < ids.size(); ++k) if ((long)k >= from && (to < 0 || (long)k < to) && (long)(k % stride) == 0) sel.push_back(ids[k]);
		ids = sel;
	}
	double partEst = 0, partMax = 0; for (size_t i : ids) { partEst += jobs[i].est; partMax = std::max(partMax, jobs[i].est); }
	std::cout << "THIS RUN: " << ids.size() << " jobs, model CPU " << partEst / 3600 << " h, wall ~ " << std::max(partEst / nThreads, partMax) / 3600 << " h" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	std::vector<Job> run;
	if (!noVal && (part == 1 || valAll))
	{
		{	// V1: planted zeta3 := (pi^(1/2) e/g) z5 + (L3/pi^2) z7 + 1/7, custom monomial set containing both monomials
			Job J; J.family = "V"; J.val = true; J.name = "V1 planted zeta3 = (pi^(1/2) e/g) z5 + (L3/pi^2) z7 + 1/7"; J.zset = { 0, 3, 5, 7 };
			J.gens = { 0, 1, 2, 4 }; J.qd = 2;                       // pi, e, g, L3 ; exponents in halves
			J.mono = { {0,0,0,0}, {1,2,-2,0}, {-4,0,0,2}, {2,0,0,0}, {0,2,0,0}, {0,0,2,0}, {0,0,0,2}, {-2,0,0,0}, {2,2,0,0}, {0,-2,2,0} };
			J.dg = digitsV; J.expect = "z3 - pi^(1/2) e/g z5 - L3/pi^2 z7 - 1/7"; J.est = 0;
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[3] = mpfr::sqrt(G[0]) * G[1] / G[2] * Z[5] + G[4] / (G[0] * G[0]) * Z[7] + mpreal(1) / 7; };
			run.push_back(J);
		}
		{	// V2: S q=3 shape, gamma, planted z3 := g^(2/3) z5 / 3
			Job J; J.family = "V"; J.val = true; J.name = "V2 S q=3 g=gamma planted z3 = g^(2/3) z5/3"; J.zset = { 3, 5, 7 }; J.gens = { 2 }; J.qd = 3;
			J.mono = grid(1, { -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7 }); J.dg = digitsV; J.expect = "3 z3 - g^(2/3) z5";
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[3] = mpfr::pow(G[2], mpreal(2) / 3) * Z[5] / 3; };
			run.push_back(J);
		}
		{	// V3: P shape (e, L5), negative exponents, planted z3 := (2/3) e^2/L5 z7
			Job J; J.family = "V"; J.val = true; J.name = "V3 P shape {e,L5} planted z3 = (2/3) e^2/L5 z7"; J.zset = { 3, 5, 7 }; J.gens = { 1, 5 }; J.qd = 1;
			J.mono = grid(2, { -2, -1, 0, 1, 2 }); J.dg = digitsV; J.expect = "3 z3 - 2 e^2/L5 z7";
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[3] = mpreal(2) / 3 * G[1] * G[1] / G[5] * Z[7]; };
			run.push_back(J);
		}
	}
	for (size_t i : ids) run.push_back(jobs[i]);
	std::stable_sort(run.begin(), run.end(), [](const Job& a, const Job& b) { return a.val != b.val ? a.val : a.est > b.est; });
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nNone = 0, vFail = 0, nAlarm = 0;
	std::map<std::string, std::pair<mpreal, bool>> minNb; std::map<std::string, std::string> minNbJob;
	std::map<std::string, int> famDone;
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]()
			{
				for (size_t kk; (kk = next++) < run.size();)
				{
					const Job& J = run[kk];
					const auto t0 = std::chrono::steady_clock::now();
					try
					{
						Vec v = columns(J, J.dg);
						mpreal::set_default_prec(mpfr::digits2bits(J.dg));
						const PslqResult r = pslq(v);
						const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
						const auto lab = labels(J);
						if (r.status == PslqResult::Status::Found)
						{
							const int d2 = std::min(2 * J.dg, 9500);
							bool verified = false;
							if (d2 > J.dg)
							{
								Vec w = columns(J, d2);
								mpreal::set_default_prec(mpfr::digits2bits(d2));
								mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
								verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
							}
							bool zeroZ = true; // any nonzero coefficient on a column containing a zeta?
							for (size_t i = 0; i < lab.size(); ++i) if (r.relation[i] != 0 && lab[i].find('z') == 0) zeroZ = false;
							std::string out = std::string(J.val ? "VALIDATION " : "") + (verified ? "FOUND [REAL" : "FOUND [SPURIOUS") + "]" + (zeroZ ? " [ALARM: monomials only, no zeta column]" : "") + " (check at " + std::to_string(d2) + " digits) [" + J.name + "] n=" + std::to_string(v.size()) + " [" + std::to_string(secs) + " s]: " + hyp::relString(r.relation, lab) + " = 0" + (J.val ? "   (expected: " + J.expect + ")" : std::string());
							std::lock_guard<std::mutex> lk(mtx);
							if (J.val) { if (!verified) ++vFail; } else { (verified ? nReal : nSpur) += 1; if (zeroZ) ++nAlarm; }
							famDone[J.family]++;
							std::cout << out << std::endl;
						}
						else
						{
							std::lock_guard<std::mutex> lk(mtx);
							if (J.val) ++vFail; else
							{
								++nNone; famDone[J.family]++;
								auto& e = minNb[J.family];
								if (!e.second || r.normBound < e.first) { e.first = r.normBound; e.second = true; minNbJob[J.family] = J.name; }
							}
							std::cout << (J.val ? "VALIDATION FAIL " : "") << "NONE [" << J.name << "] n=" << v.size() << " digits=" << J.dg << " normBound=" << r.normBound.toString("%.3Re") << " [" << secs << " s]" << std::endl;
						}
					}
					catch (const std::exception& e) { std::lock_guard<std::mutex> lk(mtx); ++vFail; std::cout << "ERROR [" << J.name << "]: " << e.what() << std::endl; }
				}
			});
	for (auto& t : th) t.join();
	std::cout << "\n===== per-family minimum normBound (NONE jobs) =====" << std::endl;
	for (auto& kv : minNb) std::cout << "  " << kv.first << ": " << kv.second.first.toString("%.3Re") << " at [" << minNbJob[kv.first] << "]" << std::endl;
	std::cout << "\n===== SUMMARY: validation failures/errors " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", monomial-only alarms " << nAlarm << ", none " << nNone << ", total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== Wide sweep: sum_i c_i M_i Z_i = 0, exactly 3 of {1,z3,z5,z7,z9}; generators pi,e,gamma,G,log p (p<100),Gamma(k/N) (N<=99) =====
namespace tcw
{
	struct Gen { int kind; int a, b; std::string name; }; // kind 0 pi,1 e,2 gamma,3 Catalan,4 log a,5 Gamma(a/b)
	mpreal genValue(const Gen& g)
	{
		switch (g.kind)
		{
		case 0: return mpfr::const_pi();
		case 1: return mpfr::exp(mpreal(1));
		case 2: return mpfr::const_euler();
		case 3: return mpfr::const_catalan();
		case 4: return mpfr::log(mpreal(g.a));
		default: return mpfr::gamma(mpreal(g.a) / g.b);
		}
	}
	struct Job
	{
		std::string family, name, expect;
		bool val = false;
		std::vector<int> zset;               // 0 = "1", else k for zeta(k)
		std::vector<int> gens;               // indices into WIDE
		int qd = 1;
		std::vector<std::vector<int>> mono;
		int dg = 0;
		std::function<void(std::map<int, mpreal>&, const std::vector<mpreal>&)> plant; // gets values of this job's gens
		int w4a = 0, w4b = 0, w4c = 0;       // W4: zeta(a) + zeta(b) g1^e + zeta(c) g2^e + 1 ; gens = {g1, g2}
	};
	std::string monoLabel(const Job& J, const std::vector<Gen>& W, const std::vector<int>& m)
	{
		std::string s;
		for (size_t i = 0; i < m.size(); ++i)
		{
			if (!m[i]) continue;
			const int g = std::gcd(std::abs(m[i]), J.qd);
			std::string ex = (m[i] / g == 1 && J.qd / g == 1) ? "" : "^(" + std::to_string(m[i] / g) + (J.qd / g > 1 ? "/" + std::to_string(J.qd / g) : "") + ")";
			s += (s.empty() ? "" : "*") + W[J.gens[i]].name + ex;
		}
		return s;
	}
	std::vector<std::string> labels(const Job& J, const std::vector<Gen>& W)
	{
		std::vector<std::string> l;
		if (J.w4a)
		{
			l.push_back("z" + std::to_string(J.w4a));
			for (int k = 0; k < 2; ++k) for (int e = -4; e <= 4; ++e)
			{
				std::string ex = e == 0 ? "" : "*" + W[J.gens[k]].name + "^(" + std::to_string(e) + "/2)";
				l.push_back("z" + std::to_string(k ? J.w4c : J.w4b) + ex);
			}
			l.push_back("1");
			return l;
		}
		for (int z : J.zset) for (auto& m : J.mono)
		{
			const std::string ml = monoLabel(J, W, m), zl = z ? "z" + std::to_string(z) : std::string();
			l.push_back(zl.empty() ? (ml.empty() ? "1" : ml) : (ml.empty() ? zl : zl + "*" + ml));
		}
		return l;
	}
	std::vector<mpreal> columns(const Job& J, const std::vector<Gen>& W, int d)
	{
		mpreal::set_default_prec(mpfr::digits2bits(d));
		std::vector<mpreal> G;
		for (int g : J.gens) G.push_back(genValue(W[g]));
		if (J.w4a)
		{
			std::map<int, mpreal> Z4;
			for (int z : { J.w4a, J.w4b, J.w4c }) Z4[z] = bbp::zetaVal(z);
			if (J.plant) J.plant(Z4, G);
			std::vector<mpreal> v;
			v.push_back(Z4[J.w4a]);
			for (int k = 0; k < 2; ++k) for (int e = -4; e <= 4; ++e) v.push_back(Z4[k ? J.w4c : J.w4b] * mpfr::pow(G[k], mpreal(e) / 2));
			v.push_back(mpreal(1));
			return v;
		}
		std::vector<mpreal> mv;
		for (auto& m : J.mono)
		{
			mpreal t = 1;
			for (size_t i = 0; i < m.size(); ++i) if (m[i]) t *= mpfr::pow(G[i], mpreal(m[i]) / J.qd);
			mv.push_back(t);
		}
		std::map<int, mpreal> Z;
		for (int z : J.zset) if (z == 2) Z[2] = mpfr::const_pi() * mpfr::const_pi() / 6; else if (z) Z[z] = bbp::zetaVal(z);
		if (J.plant) J.plant(Z, G);
		std::vector<mpreal> v;
		for (int z : J.zset) for (auto& t : mv) v.push_back(z ? Z[z] * t : t);
		return v;
	}
	std::vector<std::vector<int>> grid(int ng, const std::vector<int>& vals)
	{
		std::vector<std::vector<int>> out; std::vector<int> cur(ng, 0);
		std::function<void(int)> rec = [&](int i) { if (i == ng) { out.push_back(cur); return; } for (int v : vals) { cur[i] = v; rec(i + 1); } };
		rec(0); return out;
	}
}

void test_pslq_zeta_transcendental_coeff_sweep_wide(int digits)
{
	using namespace tcw;
	using Vec = std::vector<mpreal>;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_TCW_THREADS", 10));
	digits = (int)envInt("ZETA_TCW_DIGITS", digits);
	const int parts = (int)envInt("ZETA_TCW_PARTS", 1), part = (int)envInt("ZETA_TCW_PART", 1);
	const long from = envInt("ZETA_TCW_FROM", 0), to = envInt("ZETA_TCW_TO", -1), stride = std::max(1L, envInt("ZETA_TCW_STRIDE", 1));
	const bool countOnly = envInt("ZETA_TCW_COUNT_ONLY", 0) != 0, trivCheck = envInt("ZETA_TCW_TRIVCHECK", 0) != 0, noVal = envInt("ZETA_TCW_NOVAL", 0) != 0;
	std::set<std::string> fams;
	{ const char* fe = std::getenv("ZETA_TCW_FAMS"); std::stringstream ss(fe ? fe : "W1,W2"); std::string t; while (std::getline(ss, t, ',')) fams.insert(t); }
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_tc_wide_" << digits << "digits_part" << part << ".txt" << std::endl;
	std::cout << "wide sweep: sum c_i M_i Z_i = 0, Z = 3 of {1,z3,z5,z7,z9}; W1: single generator g^(e/2), e=-4..4 (WIDE); W2: pairs g1^a g2^b, a,b in {-1,0,1} (PRIMARY, zeta3 always in Z); digits " << digits << "; part " << part << "/" << parts << std::endl;

	std::vector<Gen> W;
	W.push_back({ 0, 0, 0, "pi" }); W.push_back({ 1, 0, 0, "e" }); W.push_back({ 2, 0, 0, "g" }); W.push_back({ 3, 0, 0, "G" });
	for (int p : { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 }) W.push_back({ 4, p, 0, "log" + std::to_string(p) });
	for (int N = 2; N <= 99; ++N) for (int k = 1; 2 * k < N; ++k) if (std::gcd(k, N) == 1) W.push_back({ 5, k, N, "Gam(" + std::to_string(k) + "/" + std::to_string(N) + ")" });
	std::vector<int> primary;
	for (size_t i = 0; i < W.size(); ++i) if (W[i].kind < 5 || (W[i].a == 1 && W[i].b >= 3)) primary.push_back((int)i);
	std::cout << "WIDE generators " << W.size() << ", PRIMARY " << primary.size() << std::endl;
	auto findGen = [&](const std::string& n) { for (size_t i = 0; i < W.size(); ++i) if (W[i].name == n) return (int)i; throw std::runtime_error("no gen " + n); };

	std::vector<std::vector<int>> zsets3;
	{ const int base[5] = { 0, 3, 5, 7, 9 }; for (int mask = 1; mask < 32; ++mask) { std::vector<int> z; for (int i = 0; i < 5; ++i) if (mask >> i & 1) z.push_back(base[i]); if (z.size() == 3) zsets3.push_back(z); } }
	auto zname = [](const std::vector<int>& z) { std::string s = "{"; for (size_t i = 0; i < z.size(); ++i) s += (i ? "," : "") + (z[i] ? "z" + std::to_string(z[i]) : std::string("1")); return s + "}"; };

	std::vector<Job> jobs;
	if (fams.count("W1")) for (size_t g = 0; g < W.size(); ++g) for (auto& zs : zsets3)
	{
		Job J; J.family = "W1"; J.zset = zs; J.gens = { (int)g }; J.qd = 2; J.mono = grid(1, { -4,-3,-2,-1,0,1,2,3,4 }); J.dg = digits;
		J.name = "W1 Z=" + zname(zs) + " g=" + W[g].name; jobs.push_back(J);
	}
	if (fams.count("W2")) for (size_t a = 0; a < primary.size(); ++a) for (size_t b = a + 1; b < primary.size(); ++b) for (auto& zs : zsets3)
	{
		if (std::find(zs.begin(), zs.end(), 3) == zs.end()) continue;
		Job J; J.family = "W2"; J.zset = zs; J.gens = { primary[a], primary[b] }; J.qd = 1; J.mono = grid(2, { -1,0,1 }); J.dg = digits;
		J.name = "W2 Z=" + zname(zs) + " g=" + W[primary[a]].name + "," + W[primary[b]].name; jobs.push_back(J);
	}
	if (fams.count("W1L"))
	{
		std::vector<std::vector<int>> zl;
		{ const int base[5] = { 0, 3, 5, 7, 9 }; for (int mask = 1; mask < 32; ++mask) { std::vector<int> z; for (int i = 0; i < 5; ++i) if (mask >> i & 1) z.push_back(base[i]); if (z.size() >= 4) zl.push_back(z); } }
		for (size_t g = 0; g < W.size(); ++g) for (auto& zs : zl)
		{
			Job J; J.family = "W1L"; J.zset = zs; J.gens = { (int)g }; J.qd = 2; J.mono = grid(1, { -4,-3,-2,-1,0,1,2,3,4 }); J.dg = digits;
			J.name = "W1L Z=" + zname(zs) + " g=" + W[g].name; jobs.push_back(J);
		}
	}
	if (fams.count("W4")) for (int a : { 3,5,7,9 })
	{
		std::vector<int> rest; for (int x : { 3,5,7,9 }) if (x != a) rest.push_back(x);
		for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) for (int g1 : primary) for (int g2 : primary)
		{
			if (g1 == g2) continue;
			Job J; J.family = "W4"; J.w4a = a; J.w4b = rest[i]; J.w4c = rest[j]; J.gens = { g1, g2 }; J.dg = digits;
			J.name = "W4 z" + std::to_string(a) + " = z" + std::to_string(J.w4b) + "*" + W[g1].name + "^e + z" + std::to_string(J.w4c) + "*" + W[g2].name + "^e + r";
			jobs.push_back(J);
		}
	}
	std::cout << "TOTAL JOBS " << jobs.size() << std::endl;

	if (trivCheck)
	{	// pairs: is any g1^a g2^b (a,b in -2..2, not both 0) rational with small denominator? (would make W2 columns trivially dependent)
		mpreal::set_default_prec(mpfr::digits2bits(60));
		int nTriv = 0;
		for (size_t a = 0; a < primary.size(); ++a) for (size_t b = a + 1; b < primary.size(); ++b)
		{
			const mpreal x = genValue(W[primary[a]]), y = genValue(W[primary[b]]);
			for (int i = -2; i <= 2; ++i) for (int j = -2; j <= 2; ++j)
			{
				if (!i && !j) continue;
				mpreal t = mpfr::pow(x, mpreal(i)) * mpfr::pow(y, mpreal(j));
				// continued fraction rationality test, denominators up to 1e8
				mpreal r = t; mpz_class p0 = 1, q0 = 0, p1 = (mpz_class)mpfr::floor(r).toString("%.0Rf"), q1 = 1; bool rat = false;
				for (int it = 0; it < 40; ++it)
				{
					mpreal fr = r - mpfr::floor(r);
					if (fr < mpreal(1e-40)) { rat = q1 < 100000000; break; }
					r = 1 / fr; mpz_class a2 = (mpz_class)mpfr::floor(r).toString("%.0Rf");
					mpz_class p2 = a2 * p1 + p0, q2 = a2 * q1 + q0; p0 = p1; q0 = q1; p1 = p2; q1 = q2;
					if (q1 > 100000000) break;
					mpreal approx = mpreal(p1.get_str()) / mpreal(q1.get_str());
					if (mpfr::abs(approx - t) < mpreal(1e-45)) { rat = true; break; }
				}
				if (rat) { ++nTriv; std::cout << "TRIVIAL-PAIR " << W[primary[a]].name << "^" << i << " * " << W[primary[b]].name << "^" << j << " is rational" << std::endl; }
			}
		}
		std::cout << "TRIVCHECK: " << nTriv << " rational monomial ratios among PRIMARY pairs (exponents -2..2)" << std::endl;
	}

	const double total = (double)jobs.size();
	std::vector<size_t> ids;
	for (size_t i = 0; i < jobs.size(); ++i) { const int p = std::min(parts, (int)((double)i / (total / parts)) + 1); if (p == part) ids.push_back(i); }
	{ std::vector<size_t> sel; for (size_t k = 0; k < ids.size(); ++k) if ((long)k >= from && (to < 0 || (long)k < to) && (long)(k % stride) == 0) sel.push_back(ids[k]); ids = sel; }
	std::cout << "THIS RUN: " << ids.size() << " jobs" << std::endl;
	if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }

	std::vector<Job> run;
	if (!noVal)
	{
		const int digitsV = std::min(digits, 1200);
		{	Job J; J.family = "V"; J.val = true; J.name = "V1 W1-type: z5' = (7 z3 - 2 G^(3/2))/(3 G^(-1/2)), G=Gamma(5/17)"; J.zset = { 0, 3, 5 }; J.gens = { findGen("Gam(5/17)") }; J.qd = 2; J.mono = grid(1, { -4,-3,-2,-1,0,1,2,3,4 }); J.dg = digitsV;
			J.expect = "7 z3 - 3 G^(-1/2) z5' - 2 G^(3/2)";
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[5] = (7 * Z[3] - 2 * mpfr::pow(G[0], mpreal(3) / 2)) / (3 * mpfr::pow(G[0], mpreal(-1) / 2)); }; run.push_back(J); }
		{	Job J; J.family = "V"; J.val = true; J.name = "V2 W2-type: z7' = (7 z3 - 2/Gam(1/13)) log89/(3 Gam(1/13))"; J.zset = { 0, 3, 7 }; J.gens = { findGen("Gam(1/13)"), findGen("log89") }; J.qd = 1; J.mono = grid(2, { -1,0,1 }); J.dg = digitsV;
			J.expect = "7 z3 - 3 Gam(1/13) log89^-1 z7' - 2 Gam(1/13)^-1";
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[7] = (7 * Z[3] - 2 / G[0]) * G[1] / (3 * G[0]); }; run.push_back(J); }
		{	Job J; J.family = "V"; J.val = true; J.name = "V3 W1-type: {1,z2,z3}, g=pi, 6 z2 pi^-2 - 1"; J.zset = { 0, 2, 3 }; J.gens = { findGen("pi") }; J.qd = 2; J.mono = grid(1, { -4,-3,-2,-1,0,1,2,3,4 }); J.dg = digitsV;
			J.expect = "6 z2*pi^(-1)... i.e. 6 z2 pi^-2 - 1"; run.push_back(J); }
	}
	if (!noVal && fams.count("W1L"))
	{
		Job J; J.family = "V"; J.val = true; J.name = "V5 W1L-type: 7 z3 - 2 Gam(3/11)^(1/2) z5 - 5 Gam(3/11)^(-3/2) z7' - 1 = 0, Z={1,z3,z5,z7}"; J.zset = { 0, 3, 5, 7 }; J.gens = { findGen("Gam(3/11)") }; J.qd = 2; J.mono = grid(1, { -4,-3,-2,-1,0,1,2,3,4 }); J.dg = std::min(digits, 1200);
		J.expect = "7 z3 - 2 G^(1/2) z5 - 5 G^(-3/2) z7' - 1";
		J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[7] = (7 * Z[3] - 2 * mpfr::sqrt(G[0]) * Z[5] - 1) * mpfr::pow(G[0], mpreal(3) / 2) / 5; }; run.push_back(J);
	}
	if (!noVal && fams.count("W4"))
	{
		const int digitsV = std::min(digits, 1200);
		{	Job J; J.family = "V"; J.val = true; J.name = "V4a W4-type: 3 z3 - 2 Gam(1/7)^(3/2) z5' - 5 log89^-1 z7 - 1 = 0"; J.w4a = 3; J.w4b = 5; J.w4c = 7; J.gens = { findGen("Gam(1/7)"), findGen("log89") }; J.dg = digitsV;
			J.expect = "3 z3 - 2 G^(3/2) z5' - 5 log89^-1 z7 - 1";
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[5] = (3 * Z[3] - 5 * Z[7] / G[1] - 1) / (2 * mpfr::pow(G[0], mpreal(3) / 2)); }; run.push_back(J); }
		{	Job J; J.family = "V"; J.val = true; J.name = "V4b W4-type: 7 z3 - 7 pi^(1/2) z5 - 7 g^-2 z7' - 1 = 0"; J.w4a = 3; J.w4b = 5; J.w4c = 7; J.gens = { findGen("pi"), findGen("g") }; J.dg = digitsV;
			J.expect = "7 z3 - 7 pi^(1/2) z5 - 7 g^-2 z7' - 1";
			J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[7] = (7 * Z[3] - 7 * mpfr::sqrt(G[0]) * Z[5] - 1) * G[1] * G[1] / 7; }; run.push_back(J); }
	}
	for (size_t i : ids) run.push_back(jobs[i]);
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nNone = 0, vFail = 0, nAlarm = 0, nVal = 0;
	std::map<std::string, std::pair<mpreal, bool>> minNb; std::map<std::string, std::string> minNbJob;
	std::atomic<bool> abortRun{ false };
	// validation first, alone; abort if any fails
	auto runJob = [&](const Job& J)
	{
		const auto t0 = std::chrono::steady_clock::now();
		try
		{
			Vec v = columns(J, W, J.dg);
			mpreal::set_default_prec(mpfr::digits2bits(J.dg));
			const PslqResult r = pslq(v);
			const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			const auto lab = labels(J, W);
			if (r.status == PslqResult::Status::Found)
			{
				const int d2 = std::min(2 * J.dg, 9500);
				bool verified = false;
				if (d2 > J.dg)
				{
					Vec w = columns(J, W, d2);
					mpreal::set_default_prec(mpfr::digits2bits(d2));
					mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
					verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
				}
				bool zeroZ = true;
				for (size_t i = 0; i < lab.size(); ++i) if (r.relation[i] != 0 && lab[i].find('z') == 0) zeroZ = false;
				std::string out = std::string(J.val ? "VALIDATION " : "") + (verified ? "FOUND [REAL" : "FOUND [SPURIOUS") + "]" + (zeroZ ? " [ALARM: monomials only, no zeta column; check for trivial Gamma/pi identity]" : "") + " (check at " + std::to_string(d2) + " digits) [" + J.name + "] n=" + std::to_string(v.size()) + " [" + std::to_string(secs) + " s]: " + hyp::relString(r.relation, lab) + " = 0" + (J.val ? "   (expected: " + J.expect + ")" : std::string());
				std::lock_guard<std::mutex> lk(mtx);
				if (J.val) { if (!verified) ++vFail; else ++nVal; } else { (verified ? nReal : nSpur) += 1; if (zeroZ) ++nAlarm; }
				std::cout << out << std::endl;
			}
			else
			{
				std::lock_guard<std::mutex> lk(mtx);
				if (J.val) ++vFail; else
				{
					++nNone; auto& e = minNb[J.family];
					if (!e.second || r.normBound < e.first) { e.first = r.normBound; e.second = true; minNbJob[J.family] = J.name; }
				}
				std::cout << (J.val ? "VALIDATION FAIL " : "") << "NONE [" << J.name << "] n=" << v.size() << " digits=" << J.dg << " normBound=" << r.normBound.toString("%.3Re") << " [" << secs << " s]" << std::endl;
			}
		}
		catch (const std::exception& e) { std::lock_guard<std::mutex> lk(mtx); ++vFail; std::cout << "ERROR [" << J.name << "]: " << e.what() << std::endl; }
	};
	size_t nv = 0; for (auto& J : run) if (J.val) ++nv;
	{
		std::vector<std::thread> th;
		for (size_t i = 0; i < nv; ++i) th.emplace_back([&, i]() { runJob(run[i]); });
		for (auto& t : th) t.join();
	}
	if (nv && vFail) { std::cout << "VALIDATION FAILED (" << vFail << "); aborting before production" << std::endl; mpreal::set_default_prec(savedPrec); return; }
	if (nv) std::cout << "VALIDATION: all " << nv << " passed" << std::endl;
	next = nv;
	{
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t) th.emplace_back([&]() { for (size_t kk; (kk = next++) < run.size();) runJob(run[kk]); });
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== per-family minimum normBound (NONE jobs) =====" << std::endl;
	for (auto& kv : minNb) std::cout << "  " << kv.first << ": " << kv.second.first.toString("%.3Re") << " at [" << minNbJob[kv.first] << "]" << std::endl;
	std::cout << "\n===== SUMMARY: validation failures/errors " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", monomial-only alarms " << nAlarm << ", none " << nNone << ", total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// Stage 1c (c): weight-5 harmonic tower for the asymmetric m=5 kernels + Sun (5.30)/(5.28) validations (kernel d3^2, z=1/729).
// Generic column builder: S (rational), T (harmonic H^(ord)_{rn}), U (poles at n-1+p/q, powers).
// ============================================================================
namespace hypp
{
	struct Col { std::vector<std::pair<int, long>> comb; int kind = 0; int r = 0, ord = 1; int A = 0, B = 0, j = 0; std::vector<long> poly = { 1 }; int p = 0, q = 1, e = 1; std::string lab; };
	bool buildCols(const PFam& f, const std::vector<std::string>& constNames, const std::vector<Col>& cols, int digits, SunBuild& out)
	{
		const std::vector<mpreal>* T = genTerms(f, digits);
		if (!T) return false;
		const auto saved = mpreal::get_default_prec();
		const mp_prec_t bits = mpfr::digits2bits(digits);
		mpreal::set_default_prec(bits + 256);
		std::vector<std::pair<int, int>> hk; // (ord, r)
		for (auto& c : cols) if (c.kind == 1 && std::find(hk.begin(), hk.end(), std::make_pair(c.ord, c.r)) == hk.end()) hk.push_back({ c.ord, c.r });
		for (auto& c : cols) if (c.kind == 3) for (auto& pr : c.comb) if (std::find(hk.begin(), hk.end(), std::make_pair(c.ord, pr.first)) == hk.end()) hk.push_back({ c.ord, pr.first });
		std::vector<mpreal> H(hk.size(), mpreal(0)), sum(cols.size(), mpreal(0));
		for (long n = 1; n <= (long)T->size(); ++n)
		{
			const mpreal& a = (*T)[n - 1];
			for (size_t h = 0; h < hk.size(); ++h)
				for (long k = (long)hk[h].second * (n - 1) + 1; k <= (long)hk[h].second * n; ++k)
				{ unsigned long kp = 1; for (int i = 0; i < hk[h].first; ++i) kp *= (unsigned long)k; H[h] += mpreal(1) / mpreal(kp); }
			for (size_t ci = 0; ci < cols.size(); ++ci)
			{
				const Col& c = cols[ci];
				mpreal b = a;
				if (c.kind == 2)
				{
					for (int i = 0; i < c.e; ++i) { b *= (long)c.q; b /= (unsigned long)((unsigned long)c.q * (unsigned long)(n - 1) + (unsigned long)c.p); }
				}
				else
				{
					for (int i = 0; i < c.A; ++i) b /= (unsigned long)n;
					for (int i = 0; i < c.B; ++i) b /= (unsigned long)(2 * n - 1);
					long coef = 0, pw = 1; for (long pc : c.poly) { coef += pc * pw; pw *= n; }
					for (int i = 0; i < c.j; ++i) coef *= n;
					b *= coef;
					if (c.kind == 1) { const size_t h = std::find(hk.begin(), hk.end(), std::make_pair(c.ord, c.r)) - hk.begin(); b *= H[h]; }
					if (c.kind == 3) { mpreal hs = 0; for (auto& pr : c.comb) { const size_t h = std::find(hk.begin(), hk.end(), std::make_pair(c.ord, pr.first)) - hk.begin(); hs += H[h] * pr.second; } b *= hs; }
				}
				sum[ci] += b;
			}
		}
		auto rnd = [&](const mpreal& x) { mpreal o; o.set_prec(bits); o = x; return o; };
		out.vec.clear(); out.lab.clear();
		mpreal::set_default_prec(bits + 64);
		const mpreal pi = mpfr::const_pi();
		for (const auto& nm : constNames)
		{
			mpreal v;
			if (nm == "zeta5") v = mpfr::zeta(mpreal(5)); else if (nm == "zeta3") v = mpfr::zeta(mpreal(3));
			else if (nm == "pi2zeta3") v = pi * pi * mpfr::zeta(mpreal(3)); else if (nm == "pi4") v = mpfr::pow(pi, mpreal(4));
			out.vec.push_back(rnd(v)); out.lab.push_back(nm);
		}
		out.nconst = (int)out.vec.size();
		out.vec.push_back(rnd(mpreal(1))); out.lab.push_back("1");
		out.nbase = (int)out.vec.size();
		for (size_t ci = 0; ci < cols.size(); ++ci) { out.vec.push_back(rnd(sum[ci])); out.lab.push_back(cols[ci].lab); }
		mpreal::set_default_prec(saved);
		return true;
	}
}

void test_pslq_zeta_harmonic_tower_w5(int digits)
{
	using namespace hypp;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_TW5_THREADS", 2));
	digits = (int)envInt("ZETA_TW5_DIGITS", digits);
	const int only = (int)envInt("ZETA_TW5_ONLY", -1);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_harmonic_tower_w5_asym_" << digits << "digits.txt" << std::endl;
	std::cout << "Weight-5 harmonic tower for asymmetric kernels + Sun (5.30)/(5.28) checks; PSLQ m2l " << digits << " digits, hits verified at 2x" << std::endl;
	auto mk = [](std::vector<int> blk, int sign, int a, int b, int c) { PFam f; f.w = 0; f.mode = 0; f.blk = blk; f.sign = sign; f.a = a; f.b = b; f.c = c; f.d = 0; std::sort(f.blk.begin(), f.blk.end()); return f; };
	auto S = [](int A, int B, int j, std::vector<long> poly = { 1 }) { Col c; c.kind = 0; c.A = A; c.B = B; c.j = j; c.poly = poly; c.lab = "S(" + std::to_string(A) + "," + std::to_string(B) + ";j" + std::to_string(j) + ")"; return c; };
	auto Tc = [](int ord, int r, int A, int B, std::vector<long> poly) { Col c; c.kind = 1; c.ord = ord; c.r = r; c.A = A; c.B = B; c.poly = poly; c.lab = "T" + std::to_string(ord) + "_" + std::to_string(r); return c; };
	auto Uc = [](int p, int q, int e) { Col c; c.kind = 2; c.p = p; c.q = q; c.e = e; c.lab = std::string(e == 1 ? "U(" : "U2(") + std::to_string(p) + "/" + std::to_string(q) + ")"; return c; };
	struct Job { std::string name; PFam f; std::vector<std::string> consts; std::vector<Col> cols; bool needQ; std::vector<int> rs; int allU; int kind; std::set<std::string> triv; };
	std::vector<Job> jobs;
	{
		Job v; v.name = "V(5.30) Sun, kernel d3^2 z=1/729, D=n^4(2n-1): expect 1316 zeta5 with H^(2)_{3k},H^(2)_k coefficients ratio 99:-757"; v.f = mk({ 2,2 }, 1, 0, -6, 0); v.consts = { "zeta5", "pi2zeta3" }; v.needQ = false; v.kind = 0; v.allU = 0;
		const std::vector<long> P = { 36, -227, 364 };
		v.cols = { Tc(2, 1, 4, 1, P), Tc(2, 3, 4, 1, P), S(6, 1, 0), S(6, 1, 1), S(6, 1, 2), S(4, 3, 0), S(4, 3, 1), S(4, 3, 2) };
		jobs.push_back(v);
		Job w = v; w.name = "V(5.28) Sun weight 4, kernel d3^2 z=1/729: P(3H_{2k-1}-2H_{k-1}) - (1276k^2-844k+139)/(4k-2) -> pi^4/15"; w.consts = { "pi4", "zeta3" };
		w.cols = { Tc(1, 1, 4, 1, P), Tc(1, 2, 4, 1, P), S(5, 1, 0), S(5, 1, 1), S(5, 1, 2), S(4, 2, 0), S(4, 2, 1), S(4, 2, 2) };
		jobs.push_back(w);
	}
	{
		Job v = jobs[0]; v.name = "V(5.30 as recalled): columns with the single harmonic combination P(99H^(2)_{3k}-757H^(2)_k) (H_{rk-1} vs H_{rk} shifts are absorbed by the S columns)";
		const std::vector<long> P = { 36, -227, 364 };
		Col c; c.kind = 3; c.ord = 2; c.A = 4; c.B = 1; c.poly = P; c.comb = { { 3, 99 }, { 1, -757 } }; c.lab = "Tstar";
		v.cols = { c, S(6, 1, 0), S(6, 1, 1), S(6, 1, 2), S(4, 3, 0), S(4, 3, 1), S(4, 3, 2) };
		jobs.push_back(v);
	}
	struct KK { std::string name; PFam f; std::vector<int> rs; std::vector<std::pair<int, int>> dist; };
	std::vector<KK> kk = { { "d2 d3 d4 z=-16/27", mk({ 1,2,3 }, -1, 4, -3, 0), { 1,2,3,4 }, { {1,2},{1,3},{2,3},{1,4},{3,4} } },
		{ "d2 d5 z=-2^8/5^5", mk({ 1,4 }, -1, 8, 0, -5), { 1,2,5 }, { {1,2},{1,5},{2,5},{3,5},{4,5} } } };
	for (int allU = 0; allU <= 1; ++allU)
		for (auto& k : kk)
		{
			Job j; j.name = std::string(allU ? "[B: all U,U2] " : "[A: U(1/2),U2(1/2)] ") + k.name + ", order 2 (weight 5)"; j.f = k.f; j.consts = { "zeta5", "pi2zeta3", "zeta3", "pi4" }; j.needQ = true; j.rs = k.rs; j.allU = allU; j.kind = 1;
			for (int s = 1; s <= 7; ++s) { Col c = S(s, 0, 0); c.lab = "R" + std::to_string(s); j.cols.push_back(c); }
			for (size_t i = 0; i < k.dist.size(); ++i) if (i == 0 || allU) { j.cols.push_back(Uc(k.dist[i].first, k.dist[i].second, 1)); j.cols.push_back(Uc(k.dist[i].first, k.dist[i].second, 2)); }
			// harmonic columns appended after Q is known
			jobs.push_back(j);
		}
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	auto worker = [&]()
	{
		for (size_t ji; (ji = next++) < jobs.size();)
		{
			if (only >= 0 && (int)ji != only) continue;
			Job J = jobs[ji];
			const auto t0 = std::chrono::steady_clock::now();
			std::vector<long> Q;
			if (J.needQ)
			{
				PFam f3 = J.f; f3.w = 3;
				const auto sv = mpreal::get_default_prec();
				mpreal::set_default_prec(mpfr::digits2bits(300));
				std::vector<mpreal> v; std::vector<std::string> lb; int nb;
				if (buildVector(f3, 300, v, lb, nb))
				{ const PslqResult r = pslq(v); if (r.status == PslqResult::Status::Found && r.relation[0] != 0) for (int i = 2; i < (int)r.relation.size(); ++i) Q.push_back(r.relation[i].toLong()); }
				mpreal::set_default_prec(sv);
				for (int r : J.rs) J.cols.push_back(Tc(2, r, 5, 0, Q));
			}
			std::set<std::string> triv; triv.insert("zeta3"); triv.insert("1");
			if (J.kind == 1) for (auto& c : J.cols) if (c.kind != 1) triv.insert(c.lab);
			const int ncols = (int)J.consts.size() + 1 + (int)J.cols.size();
			const SunRes r = runSun([&](int d, SunBuild& out) { return buildCols(J.f, J.consts, J.cols, d, out); }, digits, J.kind == 1 ? &triv : nullptr);
			std::lock_guard<std::mutex> lk(mtx);
			std::cout << "[job " << ji << "] " << J.name << " (" << ncols << " columns, detection ~1e" << (int)(0.8 * digits / ncols) << ")" << std::endl;
			if (J.needQ) { std::cout << "   Q="; for (long q : Q) std::cout << q << " "; std::cout << std::endl; }
			if (r.evalFail) std::cout << "   EVALFAIL" << std::endl;
			else if (r.hit) std::cout << "   HIT [" << (r.verified ? "REAL" : "SPURIOUS") << "] " << r.rel << " = 0" << (r.peels ? " (peels " + std::to_string(r.peels) + ", first trivial/basis-only: " + r.basisRel + ")" : "") << std::endl;
			else std::cout << "   no relation, log10 normBound " << (r.haveNb ? std::to_string(mpfr::log10(r.normBound).toDouble()) : "-") << " (peels " << r.peels << (r.constOnly ? ", const-only" : "") << ")" << std::endl;
			std::cout << "   job elapsed " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s; total " << elapsed() << " s" << std::endl;
		}
	};
	{
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(worker);
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== SUMMARY: done; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===================== Bessel moments and odd zeta values =====================
// IKM(a,b;c) = int_0^inf I0^a K0^b t^c dt.  (A) aberrant sum rules for IKM(2,N-2;odd), (B) IKM(0,N;odd) vs zeta(N/2+1),
// (C) polynomial P_N from (A) integrated against other I0^a K0^(N-a).  Validation: known identities (see below).
namespace bm
{
	using bessel::MomentTable;
	using Build = std::function<std::vector<mpreal>(const MomentTable&)>;
	struct FoundRel { std::string name; std::vector<std::string> lab; std::vector<mpreal> rel; Build build; };
	struct Ctx { int D = 0; std::mutex mu; std::vector<FoundRel> found; };

	std::string joinLab(const std::vector<std::string>& lab) { std::string s; for (auto& l : lab) s += (s.empty() ? "" : ", ") + l; return s; }

	PslqResult run(Ctx& ctx, std::ostream& os, const MomentTable& T, const std::string& name, const std::vector<std::string>& lab, const Build& b, int loss = 0)
	{
		const int dEff = ctx.D - loss;
		const mpfr_prec_t bits = mpfr::digits2bits(dEff);
		mpreal::set_default_prec(bits);
		const std::vector<mpreal> v = b(T);
		std::vector<mpreal> x;
		for (const auto& e : v) { mpreal y(0, bits); mpfr_set(y.mpfr_ptr(), e.mpfr_srcptr(), MPFR_RNDN); x.push_back(y); }
		const auto t0 = std::chrono::steady_clock::now();
		const PslqResult r = pslq(x);
		const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		os << "  " << name << " [n=" << x.size() << ", " << dEff << " digits, " << std::fixed << std::setprecision(1) << secs << " s] : ";
		if (r.status == PslqResult::Status::Found)
		{
			os << "FOUND  " << hyp::relString(r.relation, lab) << "   (= 0, resid " << r.residual.toString(3) << ")\n";
			std::lock_guard<std::mutex> lk(ctx.mu);
			ctx.found.push_back({ name, lab, r.relation, b });
		}
		else os << "none (" << toString(r.status) << "), normBound " << r.normBound.toString(3) << "\n";
		return r;
	}

	bool sameRel(const std::vector<mpreal>& r, const std::vector<long long>& e)
	{
		if (r.size() != e.size()) return false;
		bool p = true, m = true;
		for (size_t i = 0; i < r.size(); ++i)
		{
			if (r[i] != mpreal((double)e[i])) p = false;
			if (r[i] != mpreal((double)-e[i])) m = false;
		}
		return p || m;
	}
	double log10abs(const mpreal& x) { return x == 0 ? -1e9 : (double)mpfr::log10(mpfr::abs(x)); }

	std::vector<std::pair<std::string, Build>> piZetaBasis(int m, std::vector<std::string>& lab, bool withOne)
	{
		// 1, pi^m (m even), pi^{2i} zeta(m-2i) (m-2i odd >= 3)
		std::vector<std::pair<std::string, Build>> out;
		(void)lab; (void)withOne; (void)m;
		return out;
	}
	std::vector<mpreal> weightBasis(int m, std::vector<std::string>* lab, bool withPiM = true)
	{
		std::vector<mpreal> v;
		const mpreal pi = mpfr::const_pi();
		v.push_back(mpreal(1)); if (lab) lab->push_back("1");
		if (m % 2 == 0 && withPiM) { v.push_back(mpfr::pow(pi, m)); if (lab) lab->push_back("pi^" + std::to_string(m)); }
		for (int i = 0; m - 2 * i >= 3; ++i)
		{
			if ((m - 2 * i) % 2 == 0) continue;
			v.push_back(mpfr::pow(pi, 2 * i) * bbp::zetaVal(m - 2 * i));
			if (lab) lab->push_back((i ? "pi^" + std::to_string(2 * i) + "*" : std::string()) + "z" + std::to_string(m - 2 * i));
		}
		return v;
	}
}

void test_pslq_bessel_moments(int digits)
{
	using namespace bm;
	if (const char* e = std::getenv("DIGITS")) digits = std::atoi(e);
	int nmax = 32; if (const char* e = std::getenv("BESSEL_NMAX")) nmax = std::atoi(e);
	double sfac = 0.55; if (const char* e = std::getenv("BESSEL_SFAC")) sfac = std::atof(e);
	int nth = 10; if (const char* e = std::getenv("BESSEL_THREADS")) nth = std::atoi(e);
	if (!std::getenv("PSLQ_ALGO")) setPslqAlgorithm(PslqAlgo::Multipair2L);
	const auto savedPrec = mpreal::get_default_prec();
	const auto T0 = std::chrono::steady_clock::now();
	auto elapsed = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count(); };

	// ---- requests ----
	std::map<std::pair<int, int>, int> reqMap;
	auto addReq = [&](int a, int b, int cmax) { int& c = reqMap[{a, b}]; c = std::max(c, cmax); };
	for (auto ab : std::vector<std::pair<int, int>>{ {0,4},{1,3},{0,5},{1,4},{0,6},{2,4},{1,5} }) addReq(ab.first, ab.second, 5);
	for (int a = 0; a < 4; ++a) addReq(a, 8 - a, 9);
	std::vector<int> Ns;
	for (int N = 8; N <= nmax; N += 2) Ns.push_back(N);
	for (int N : Ns) for (int a = 0; a < N / 2; ++a) addReq(a, N - a, N + 1);
	std::vector<bessel::Request> reqs;
	for (auto& kv : reqMap) reqs.push_back({ kv.first.first, kv.first.second, kv.second });

	auto compute = [&](int dg) {
		double f = sfac;
		for (int tries = 0; tries < 4; ++tries, f *= 1.25)
		{
			MomentTable T = bessel::computeMoments(dg + 20, reqs, nth, f);
			std::cout << "  moments at " << dg + 20 << " digits: " << reqs.size() << " (a,b) pairs, nodes " << T.nodes << ", steps/unit " << T.stepsPerUnit
				<< ", coarse-vs-fine agreement " << std::fixed << std::setprecision(1) << T.agreeDigits << " digits, " << T.secs << " s" << std::endl;
			if (T.agreeDigits >= dg + 20 || tries == 3) { if (T.agreeDigits < dg + 20) std::cout << "  WARNING: agreement below digits+20\n"; return T; }
			std::cout << "  agreement < digits+20; refining step\n";
		}
		return MomentTable();
	};
	std::cout << "===== Bessel moments: digits=" << digits << ", NMAX=" << nmax << ", threads=" << nth << " =====" << std::endl;
	MomentTable T = compute(digits);
	Ctx ctx; ctx.D = digits;
	std::cout << "  moment computation done at " << elapsed() << " s" << std::endl;

	// ---- validation ----
	std::cout << "\n--- validation ---" << std::endl;
	int nPass = 0, nTot = 0;
	{
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		auto I = [](const MomentTable& t, int a, int b, int c) { return t.get(a, b, c); };
		auto check = [&](const std::string& name, const std::vector<std::string>& lab, const Build& b, const std::vector<long long>& expect) {
			std::ostringstream os;
			const PslqResult r = run(ctx, os, T, name, lab, b);
			bool ok = r.status == PslqResult::Status::Found && sameRel(r.relation, expect);
			os << "      expected " ; for (auto e : expect) os << e << " "; os << " -> " << (ok ? "PASS" : "MISMATCH/FAIL") << "\n";
			std::cout << os.str(); ++nTot; if (ok) ++nPass;
		};
		check("V1 IKM(0,4;1) vs 7 zeta3/8", { "I(0,4;1)", "z3" }, [&](const MomentTable& t) { return std::vector<mpreal>{ I(t,0,4,1), bbp::zetaVal(3) }; }, { 8, -7 });
		check("V2 IKM(1,3;1) vs pi^2/16", { "I(1,3;1)", "pi^2" }, [&](const MomentTable& t) { return std::vector<mpreal>{ I(t,1,3,1), mpfr::const_pi() * mpfr::const_pi() }; }, { 16, -1 });
		check("V3 4 I(0,4;1) - 16 I(0,4;3) = 3", { "I(0,4;1)", "I(0,4;3)", "1" }, [&](const MomentTable& t) { return std::vector<mpreal>{ I(t,0,4,1), I(t,0,4,3), mpreal(1) }; }, { 4, -16, -3 });
		check("V4a Zhou K0^5: int t(16-228t^2+45t^4) = 24", { "I(0,5;1)", "I(0,5;3)", "I(0,5;5)", "1" }, [&](const MomentTable& t) { return std::vector<mpreal>{ I(t,0,5,1), I(t,0,5,3), I(t,0,5,5), mpreal(1) }; }, { 16, -228, 45, -24 });
		check("V4b Zhou K0^6: int t(2-85t^2+72t^4) = 15/2 (x2)", { "I(0,6;1)", "I(0,6;3)", "I(0,6;5)", "1" }, [&](const MomentTable& t) { return std::vector<mpreal>{ I(t,0,6,1), I(t,0,6,3), I(t,0,6,5), mpreal(1) }; }, { 4, -170, 144, -15 });
		auto zeroChk = [&](const std::string& name, int a, int b, long long c1, long long c3, long long c5) {
			const mpreal v = c1 * T.get(a, b, 1) + c3 * T.get(a, b, 3) + c5 * T.get(a, b, 5);
			const bool ok = log10abs(v) < -(digits - 5);
			std::cout << "  " << name << ": log10|value| = " << std::fixed << std::setprecision(1) << log10abs(v) << " -> " << (ok ? "PASS" : "FAIL") << "\n";
			++nTot; if (ok) ++nPass;
		};
		zeroChk("V4c P5 on I0 K0^4 (zero)", 1, 4, 16, -228, 45);
		zeroChk("V4d P6 on I0^2 K0^4 (zero)", 2, 4, 2, -85, 72);
		zeroChk("V4e P6 on I0 K0^5 (zero)", 1, 5, 2, -85, 72);
		auto G = [&](int a) { return [a](const MomentTable& t) { return std::vector<mpreal>{ t.get(a, 8 - a, 1), t.get(a, 8 - a, 3) }; }; };
		check("V5a Desbois-Ouvry I(0,8;1) - 72 I(0,8;3) = 77 z5", { "I(0,8;1)", "I(0,8;3)", "z5" }, [&](const MomentTable& t) { auto v = G(0)(t); v.push_back(bbp::zetaVal(5)); return v; }, { 1, -72, -77 });
		check("V5b a=3: I1-72 I3 = -5pi^2/12", { "I(3,5;1)", "I(3,5;3)", "pi^2" }, [&](const MomentTable& t) { auto v = G(3)(t); v.push_back(mpfr::const_pi() * mpfr::const_pi()); return v; }, { 12, -864, 5 });
		check("V5c a=2: I1-72 I3 = 0", { "I(2,6;1)", "I(2,6;3)" }, [&](const MomentTable& t) { return G(2)(t); }, { 1, -72 });
		check("V5d a=1: I1-72 I3 = 7pi^4/48", { "I(1,7;1)", "I(1,7;3)", "pi^4" }, [&](const MomentTable& t) { auto v = G(1)(t); v.push_back(mpfr::pow(mpfr::const_pi(), 4)); return v; }, { 48, -3456, -7 });
	}
	std::cout << "validation: " << nPass << "/" << nTot << " passed (elapsed " << elapsed() << " s)" << std::endl;

	// ---- per-N experiments (A),(B),(C) in parallel over N ----
	std::cout << "\n--- experiments (A) sum rules, (B) zeta(N/2+1), (C) polynomial integrals ---" << std::endl;
	std::vector<std::string> outs(Ns.size());
	std::atomic<size_t> nextN(0);
	auto doN = [&](int N) {
		std::ostringstream os;
		const int w = N / 2 + 1;
		os << "\n=== N=" << N << " (" << (N % 4 == 0 ? "main" : "control") << "), w=N/2+1=" << w << " ===\n";
		// (A)
		std::vector<int> pcC; std::vector<mpreal> pcV; std::string pcSrc;
		for (int variant = 0; variant <= 2; ++variant)
		{
			const int jmax = variant == 0 ? N / 2 - 1 : (variant == 1 ? N / 2 : N / 2 + 1);
			std::vector<std::string> lab; std::vector<int> cs;
			for (int j = 1; j <= jmax; ++j) { cs.push_back(2 * j - 1); lab.push_back("I(2," + std::to_string(N - 2) + ";" + std::to_string(2 * j - 1) + ")"); }
			const PslqResult r = run(ctx, os, T, std::string("A") + std::to_string(variant) + " N=" + std::to_string(N) + (variant == 0 ? " c=1..N-3 (j<=N/2-1)" : (variant == 1 ? " c=1..N-1 (j<=N/2)" : " general c=1..N+1 (j<=N/2+1)")), lab,
				[N, cs](const MomentTable& t) { std::vector<mpreal> v; for (int c : cs) v.push_back(t.get(2, N - 2, c)); return v; });
			if (r.status == PslqResult::Status::Found && pcC.empty()) { pcC = cs; pcV = r.relation; pcSrc = "A" + std::to_string(variant); }
		}
		// (B)
		{
			std::vector<std::string> lab{ "z" + std::to_string(w) }; std::vector<int> cs;
			for (int j = 1; j <= N / 2 - 1; ++j) { cs.push_back(2 * j - 1); lab.push_back("I(0," + std::to_string(N) + ";" + std::to_string(2 * j - 1) + ")"); }
			run(ctx, os, T, "B1 N=" + std::to_string(N) + " zeta(w) with IKM(0,N;odd)", lab,
				[N, w, cs](const MomentTable& t) { std::vector<mpreal> v{ bbp::zetaVal(w) }; for (int c : cs) v.push_back(t.get(0, N, c)); return v; });
			std::vector<std::string> lab2 = lab;
			std::vector<std::string> wl; weightBasis(w, &wl, false);
			// weightBasis lists 1, [pi^w], pi^{2i} z_{w-2i}; skip duplicate z_w (i=0) already present
			std::vector<std::string> extra;
			for (auto& l : wl) if (l != "z" + std::to_string(w)) extra.push_back(l);
			for (auto& l : extra) lab2.push_back(l);
			run(ctx, os, T, "B2 N=" + std::to_string(N) + " adds 1 and pi^2i zeta(w-2i)", lab2,
				[N, w, cs](const MomentTable& t) {
					std::vector<mpreal> v{ bbp::zetaVal(w) }; for (int c : cs) v.push_back(t.get(0, N, c));
					std::vector<std::string> wl; std::vector<mpreal> wv = weightBasis(w, &wl, false);
					for (size_t i = 0; i < wv.size(); ++i) if (wl[i] != "z" + std::to_string(w)) v.push_back(wv[i]);
					return v;
				});
		}
		// (C)
		if (pcC.empty()) { os << "  (C) skipped: no sum rule found in (A)\n"; outs[(N - 8) / 2] = os.str(); return; }
		{
			os << "  (C) polynomial from " << pcSrc << ": P(t) = ";
			mpreal maxc = 0;
			for (size_t i = 0; i < pcC.size(); ++i) { if (pcV[i] != 0) os << (pcV[i] > 0 ? "+" : "") << pcV[i].toString("%.0Rf") << "*t^" << pcC[i] << " "; maxc = std::max(maxc, mpfr::abs(pcV[i])); }
			os << "\n";
			const int loss = (int)std::ceil(log10abs(maxc) + std::log10((double)pcC.size())) + 4;
			for (int a = 0; a < N / 2; ++a)
			{
				const std::string tag = "C a=" + std::to_string(a);
				Build bx = [N, a, pcC, pcV](const MomentTable& t) { mpreal s = 0; for (size_t i = 0; i < pcC.size(); ++i) s += pcV[i] * t.get(a, N - a, pcC[i]); return std::vector<mpreal>{ s }; };
				mpreal::set_default_prec(mpfr::digits2bits(digits));
				const mpreal X = bx(T)[0];
				const double lx = log10abs(X);
				os << "  " << tag << " (IKM(" << a << "," << N - a << "; P)): log10|X| = " << std::fixed << std::setprecision(1) << lx << (lx < -(digits - loss - 10) ? "  => ZERO (a zero of the sum rule)\n" : "\n");
				if (lx < -(digits - loss - 10)) continue;
				const int m = w - a;
				if (a == 0)
					run(ctx, os, T, tag + " small {X,1,zeta(w)}", { "X", "1", "z" + std::to_string(w) },
						[bx, w](const MomentTable& t) { return std::vector<mpreal>{ bx(t)[0], mpreal(1), bbp::zetaVal(w) }; }, loss);
				else if (m % 2 == 0 && m >= 2)
					run(ctx, os, T, tag + " small {X,pi^m}", { "X", "pi^" + std::to_string(m) },
						[bx, m](const MomentTable& t) { return std::vector<mpreal>{ bx(t)[0], mpfr::pow(mpfr::const_pi(), m) }; }, loss);
				std::vector<std::string> gl{ "X" }; weightBasis(m, &gl);
				run(ctx, os, T, tag + " generic {X, 1, pi^.., pi^2i zeta(m-2i)}, m=" + std::to_string(m), gl,
					[bx, m](const MomentTable& t) { std::vector<mpreal> v{ bx(t)[0] }; auto wv = weightBasis(m, nullptr); v.insert(v.end(), wv.begin(), wv.end()); return v; }, loss);
			}
		}
		outs[(N - 8) / 2] = os.str();
	};
	{
		std::vector<std::thread> th;
		const int nw = std::max(1, std::min<int>(nth, (int)Ns.size()));
		for (int i = 0; i < nw; ++i)
			th.emplace_back([&] { for (;;) { size_t k = nextN.fetch_add(1); if (k >= Ns.size()) break; doN(Ns[k]); } });
		for (auto& t : th) t.join();
	}
	for (auto& s : outs) std::cout << s;
	std::cout << "\nPSLQ phase done at " << elapsed() << " s" << std::endl;

	// ---- verification of found relations at digits+300 ----
	if (!ctx.found.empty())
	{
		std::cout << "\n--- verifying " << ctx.found.size() << " found relations at " << digits + 300 << " digits ---" << std::endl;
		MomentTable H = bessel::computeMoments(digits + 300 + 20, reqs, nth, sfac);
		std::cout << "  hi-precision moments: agreement " << std::fixed << std::setprecision(1) << H.agreeDigits << " digits, " << H.secs << " s" << std::endl;
		mpreal::set_default_prec(mpfr::digits2bits(digits + 300));
		for (auto& f : ctx.found)
		{
			const std::vector<mpreal> v = f.build(H);
			mpreal s = 0;
			for (size_t i = 0; i < v.size(); ++i) s += f.rel[i] * v[i];
			const double l = log10abs(s);
			std::cout << "  " << f.name << ": log10|residual| at " << digits + 300 << " digits = " << l << (l < -(digits + 200) ? "  VERIFIED" : "  NOT VERIFIED") << "\n";
		}
	}
	std::cout << "\n===== done; total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== Wide multiplicative relations: zeta3^a3 zeta5^a5 zeta7^a7 zeta9^a9 = q e^r pi^s g1^b1 (g2^b2), all exponents rational =====
// PSLQ vector (logs): [log z3, log z5, log z7, log z9, 1 (log e), log pi, log 2..log 97 (25 primes), log g1 (, log g2)]
// Env: ZETA_MW_DIGITS, ZETA_MW_THREADS (10), ZETA_MW_FAMS (S,P), ZETA_MW_FROM, ZETA_MW_TO (indices into the selected job list), ZETA_MW_COUNT_ONLY, ZETA_MW_NOVAL
void test_pslq_zeta_multiplicative_wide(int digits)
{
	using namespace tcw;
	using Vec = std::vector<mpreal>;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA_MW_THREADS", 10));
	digits = (int)envInt("ZETA_MW_DIGITS", digits);
	const long from = envInt("ZETA_MW_FROM", 0), to = envInt("ZETA_MW_TO", -1);
	const bool countOnly = envInt("ZETA_MW_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA_MW_NOVAL", 0) != 0;
	std::set<std::string> fams;
	{ const char* fe = std::getenv("ZETA_MW_FAMS"); std::stringstream ss(fe ? fe : "S,P"); std::string t; while (std::getline(ss, t, ',')) fams.insert(t); }
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta_multiplicative_wide_<fam>_" << digits << "digits.txt" << std::endl;
	std::cout << "multiplicative wide: log z3,z5,z7,z9, 1, log pi, log p (p<100), log g1 (, log g2); S: g1 over WIDE minus {e,pi}; P: pairs over PRIMARY minus {e,pi}; digits " << digits << std::endl;

	std::vector<Gen> W;
	W.push_back({ 0, 0, 0, "pi" }); W.push_back({ 1, 0, 0, "e" }); W.push_back({ 2, 0, 0, "g" }); W.push_back({ 3, 0, 0, "G" });
	const int primes[25] = { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 };
	for (int p : primes) W.push_back({ 4, p, 0, "log" + std::to_string(p) });
	for (int N = 2; N <= 99; ++N) for (int k = 1; 2 * k < N; ++k) if (std::gcd(k, N) == 1) W.push_back({ 5, k, N, "Gam(" + std::to_string(k) + "/" + std::to_string(N) + ")" });
	std::vector<int> primary;
	for (size_t i = 0; i < W.size(); ++i) if (W[i].kind < 5 || (W[i].a == 1 && W[i].b >= 3)) primary.push_back((int)i);
	auto findGen = [&](const std::string& n) { for (size_t i = 0; i < W.size(); ++i) if (W[i].name == n) return (int)i; throw std::runtime_error("no gen " + n); };

	struct MJob
	{
		std::string family, name, expect; // expect: "" (production), "found", "trivial"
		std::vector<int> gens; int dg = 0;
		std::function<void(std::map<int, mpreal>&, const std::vector<mpreal>&)> plant;
	};
	std::vector<std::string> lab = { "lz3", "lz5", "lz7", "lz9", "1(loge)", "lpi" };
	for (int p : primes) lab.push_back("l" + std::to_string(p));
	auto columns = [&](const MJob& J, int d)
	{
		mpreal::set_default_prec(mpfr::digits2bits(d));
		std::map<int, mpreal> Z; for (int s : { 3, 5, 7, 9 }) Z[s] = bbp::zetaVal(s);
		std::vector<mpreal> G; for (int g : J.gens) G.push_back(genValue(W[g]));
		if (J.plant) J.plant(Z, G);
		Vec v; for (int s : { 3, 5, 7, 9 }) v.push_back(mpfr::log(Z[s]));
		v.push_back(mpreal(1)); v.push_back(mpfr::log(mpfr::const_pi()));
		for (int p : primes) v.push_back(mpfr::log(mpreal(p)));
		for (auto& g : G) v.push_back(mpfr::log(g));
		return v;
	};
	auto labelsOf = [&](const MJob& J) { auto l = lab; for (int g : J.gens) l.push_back("l[" + W[g].name + "]"); return l; };

	std::vector<MJob> jobs;
	if (fams.count("S")) for (size_t g = 0; g < W.size(); ++g)
	{
		if (W[g].kind <= 1) continue;
		MJob J; J.family = "S"; J.gens = { (int)g }; J.dg = digits; J.name = "S g=" + W[g].name; jobs.push_back(J);
	}
	if (fams.count("P")) for (size_t a = 0; a < primary.size(); ++a) for (size_t b = a + 1; b < primary.size(); ++b)
	{
		if (W[primary[a]].kind <= 1 || W[primary[b]].kind <= 1) continue;
		MJob J; J.family = "P"; J.gens = { primary[a], primary[b] }; J.dg = digits; J.name = "P g=" + W[primary[a]].name + "," + W[primary[b]].name; jobs.push_back(J);
	}
	std::cout << "TOTAL JOBS " << jobs.size() << " (n = " << lab.size() + 1 << " for S, " << lab.size() + 2 << " for P; detection ~10^" << 0.8 * digits / (lab.size() + 1) << " (S), 10^" << 0.8 * digits / (lab.size() + 2) << " (P))" << std::endl;
	std::vector<MJob> run;
	{
		std::vector<MJob> sel;
		for (size_t k = 0; k < jobs.size(); ++k) if ((long)k >= from && (to < 0 || (long)k < to)) sel.push_back(jobs[k]);
		std::cout << "THIS RUN: " << sel.size() << " jobs" << std::endl;
		if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }
		if (!noVal)
		{
			const mpreal dummy = 0; (void)dummy;
			{	MJob J; J.family = "V"; J.expect = "found"; J.gens = { findGen("Gam(5/17)") }; J.dg = digits; J.name = "V1 zeta2 in z9 slot: log z2 = 2 log pi - log 2 - log 3 (g=Gam(5/17) unused)";
				J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>&) { Z[9] = mpfr::const_pi() * mpfr::const_pi() / 6; }; run.push_back(J); }
			{	MJob J; J.family = "V"; J.expect = "found"; J.gens = { findGen("Gam(7/19)") }; J.dg = digits; J.name = "V2 single planted z5' = z3^(37/100) 3^(-11/7) pi^(5/3) Gam(7/19)^(-13/97) e^(1/2)";
				J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[5] = mpfr::pow(Z[3], mpreal(37) / 100) * mpfr::pow(mpreal(3), -mpreal(11) / 7) * mpfr::pow(mpfr::const_pi(), mpreal(5) / 3) * mpfr::pow(G[0], -mpreal(13) / 97) * mpfr::exp(mpreal(1) / 2); }; run.push_back(J); }
			{	MJob J; J.family = "V"; J.expect = "found"; J.gens = { findGen("Gam(1/23)"), findGen("log83") }; J.dg = digits; J.name = "V3 pair planted z7' = z3^(37/100) 3^(-11/7) pi^(5/3) e^(1/2) Gam(1/23)^(29/100) log83^(-3/4)";
				J.plant = [](std::map<int, mpreal>& Z, const std::vector<mpreal>& G) { Z[7] = mpfr::pow(Z[3], mpreal(37) / 100) * mpfr::pow(mpreal(3), -mpreal(11) / 7) * mpfr::pow(mpfr::const_pi(), mpreal(5) / 3) * mpfr::exp(mpreal(1) / 2) * mpfr::pow(G[0], mpreal(29) / 100) * mpfr::pow(G[1], -mpreal(3) / 4); }; run.push_back(J); }
			{	MJob J; J.family = "V"; J.expect = "trivial"; J.gens = { findGen("Gam(1/3)"), findGen("Gam(1/6)") }; J.dg = digits; J.name = "V4 trivial pair Gam(1/3), Gam(1/6) (real zetas)"; run.push_back(J); }
		}
		for (auto& J : sel) run.push_back(J);
	}
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nTriv = 0, nNone = 0, vFail = 0;
	std::map<std::string, std::pair<mpreal, bool>> minNb; std::map<std::string, std::string> minNbJob;
	auto runJob = [&](const MJob& J)
	{
		const auto t0 = std::chrono::steady_clock::now();
		const bool isVal = !J.expect.empty();
		try
		{
			Vec v = columns(J, J.dg);
			mpreal::set_default_prec(mpfr::digits2bits(J.dg));
			const PslqResult r = pslq(v);
			const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			const auto L = labelsOf(J);
			if (r.status == PslqResult::Status::Found)
			{
				bool zeroZ = true;
				for (int i = 0; i < 4; ++i) if (r.relation[i] != 0) zeroZ = false;
				const int d2 = std::min(2 * J.dg, 9500);
				Vec w = columns(J, d2);
				mpreal::set_default_prec(mpfr::digits2bits(d2));
				mpreal s = 0; for (size_t i = 0; i < w.size(); ++i) s += r.relation[i] * w[i];
				const bool verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
				std::string rs;
				for (size_t i = 0; i < r.relation.size(); ++i) { const std::string c = r.relation[i].toString("%.0Rf"); if (c == "0" || c == "-0") continue; rs += (rs.empty() ? "" : " + ") + c + "*" + L[i]; }
				const std::string tag = zeroZ ? (verified ? "TRIVIAL (covered-by-singles; generator relation)" : "TRIVIAL-UNVERIFIED") : (verified ? "FOUND [REAL]" : "FOUND [SPURIOUS]");
				std::lock_guard<std::mutex> lk(mtx);
				if (isVal) { if ((J.expect == "found" && !zeroZ && verified) || (J.expect == "trivial" && zeroZ && verified)) ; else ++vFail; }
				else if (zeroZ) ++nTriv; else (verified ? nReal : nSpur) += 1;
				std::cout << (isVal ? "VALIDATION " : "") << tag << " [" << J.name << "] n=" << v.size() << " [" << secs << " s]: " << rs << " = 0" << std::endl;
			}
			else
			{
				std::lock_guard<std::mutex> lk(mtx);
				if (isVal) ++vFail; else
				{
					++nNone; auto& e = minNb[J.family];
					if (!e.second || r.normBound < e.first) { e.first = r.normBound; e.second = true; minNbJob[J.family] = J.name; }
				}
				std::cout << (isVal ? "VALIDATION FAIL " : "") << "NONE [" << J.name << "] n=" << v.size() << " digits=" << J.dg << " normBound=" << r.normBound.toString("%.3Re") << " [" << secs << " s]" << std::endl;
			}
		}
		catch (const std::exception& e) { std::lock_guard<std::mutex> lk(mtx); ++vFail; std::cout << "ERROR [" << J.name << "]: " << e.what() << std::endl; }
	};
	size_t nv = 0; for (auto& J : run) if (!J.expect.empty()) ++nv;
	{
		std::vector<std::thread> th;
		for (size_t i = 0; i < nv; ++i) th.emplace_back([&, i]() { runJob(run[i]); });
		for (auto& t : th) t.join();
	}
	if (nv && vFail) { std::cout << "VALIDATION FAILED (" << vFail << "); aborting before production" << std::endl; mpreal::set_default_prec(savedPrec); return; }
	if (nv) std::cout << "VALIDATION: all " << nv << " passed" << std::endl;
	next = nv;
	{
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t) th.emplace_back([&]() { for (size_t kk; (kk = next++) < run.size();) runJob(run[kk]); });
		for (auto& t : th) t.join();
	}
	std::cout << "\n===== per-family minimum normBound (NONE jobs) =====" << std::endl;
	for (auto& kv : minNb) std::cout << "  " << kv.first << ": " << kv.second.first.toString("%.3Re") << " at [" << minNbJob[kv.first] << "]" << std::endl;
	std::cout << "\n===== SUMMARY: validation failures/errors " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", TRIVIAL " << nTriv << ", none " << nNone << ", total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== C1: zeta3 (a x)^(b w) = q e^r pi^s with rational q (primes <100), a (primes <= 13), b, r, s; one linear PSLQ per (x,w) =====
// Logs: [log z3, 1, log pi, log p (25 primes), w, w log pi, w log p (p<=13), w log x]  (numerically duplicate columns dropped)
// Env (prefix ZETA3_TEPW_C1_): THREADS (10), FROM, TO (indices into x-major job list), COUNT_ONLY, NOVAL
void test_pslq_zeta3_transcendental_exponent_wide_C1(int digits)
{
	using namespace tcw;
	using Vec = std::vector<mpreal>;
	std::cout.precision(30);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("ZETA3_TEPW_C1_THREADS", 10));
	digits = (int)envInt("ZETA3_TEPW_C1_DIGITS", digits);
	const long from = envInt("ZETA3_TEPW_C1_FROM", 0), to = envInt("ZETA3_TEPW_C1_TO", -1);
	const bool countOnly = envInt("ZETA3_TEPW_C1_COUNT_ONLY", 0) != 0, noVal = envInt("ZETA3_TEPW_C1_NOVAL", 0) != 0;
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/zeta3_transc_exponent_wide_C1_" << digits << "digits.txt" << std::endl;

	std::vector<Gen> W;
	W.push_back({ 0, 0, 0, "pi" }); W.push_back({ 1, 0, 0, "e" }); W.push_back({ 2, 0, 0, "g" }); W.push_back({ 3, 0, 0, "G" });
	const int primes[25] = { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 };
	for (int p : primes) W.push_back({ 4, p, 0, "log" + std::to_string(p) });
	for (int N = 3; N <= 99; ++N) W.push_back({ 5, 1, N, "Gam(1/" + std::to_string(N) + ")" });
	const int NG = (int)W.size();
	auto findGen = [&](const std::string& n) { for (int i = 0; i < NG; ++i) if (W[i].name == n) return i; throw std::runtime_error("no gen " + n); };

	struct CJob { std::string name, expect; int x, w; int dg; std::function<void(mpreal& z3, mpreal& w, const mpreal& xv)> plant; };
	std::vector<std::string> baseLab = { "lz3", "1(loge)", "lpi" };
	for (int p : primes) baseLab.push_back("l" + std::to_string(p));
	const int smallP[6] = { 2,3,5,7,11,13 };
	// columns at d digits; mask (optional in/out) records which columns were kept after numeric dedup
	auto build = [&](const CJob& J, int d, std::vector<char>* mask, std::vector<std::string>* labOut)
	{
		mpreal::set_default_prec(mpfr::digits2bits(d));
		mpreal z3 = bbp::zetaVal(3);
		mpreal xv = genValue(W[J.x]), wv = genValue(W[J.w]);
		if (J.plant) J.plant(z3, wv, xv);
		const mpreal pi = mpfr::const_pi(), lpi = mpfr::log(pi);
		Vec v; std::vector<std::string> lab;
		v.push_back(mpfr::log(z3)); lab.push_back("lz3");
		v.push_back(mpreal(1)); lab.push_back("1(loge)");
		v.push_back(lpi); lab.push_back("lpi");
		for (int p : primes) { v.push_back(mpfr::log(mpreal(p))); lab.push_back("l" + std::to_string(p)); }
		v.push_back(wv); lab.push_back("w");
		v.push_back(wv * lpi); lab.push_back("w*lpi");
		for (int p : smallP) { v.push_back(wv * mpfr::log(mpreal(p))); lab.push_back("w*l" + std::to_string(p)); }
		v.push_back(wv * mpfr::log(xv)); lab.push_back("w*lx");
		if (mask && mask->empty())
		{
			const mpreal tol = mpfr::pow(mpreal(10), -0.5 * d);
			mask->assign(v.size(), 1);
			for (size_t i = 0; i < v.size(); ++i)
				for (size_t j = 0; j < i; ++j)
					if ((*mask)[j] && mpfr::abs(v[i] - v[j]) < tol * std::max(mpreal(1), mpfr::abs(v[i]))) { (*mask)[i] = 0; break; }
		}
		Vec o; std::vector<std::string> ol;
		for (size_t i = 0; i < v.size(); ++i) if (!mask || (*mask)[i]) { o.push_back(v[i]); ol.push_back(lab[i]); }
		if (labOut) *labOut = ol;
		return o;
	};
	std::vector<CJob> jobs;
	for (int x = 0; x < NG; ++x) for (int w = 0; w < NG; ++w)
	{ CJob J; J.x = x; J.w = w; J.dg = digits; J.name = "x=" + W[x].name + " w=" + W[w].name; J.expect = ""; jobs.push_back(J); }
	std::cout << "C1: z3 (a x)^(b w) = q e^r pi^s; x,w over PRIMARY minus nothing (" << NG << " gens: pi,e,g,G,log p,Gam(1/N)); jobs " << jobs.size() << "; n <= 37; digits " << digits << "; detection ~10^" << 0.8 * digits / 37 << std::endl;
	std::vector<CJob> run;
	{
		std::vector<CJob> sel;
		for (size_t k = 0; k < jobs.size(); ++k) if ((long)k >= from && (to < 0 || (long)k < to)) sel.push_back(jobs[k]);
		std::cout << "THIS RUN: " << sel.size() << " jobs" << std::endl;
		if (countOnly) { std::cout << "COUNT_ONLY: done" << std::endl; return; }
		if (!noVal)
		{
			{	CJob J; J.expect = "found"; J.x = findGen("Gam(1/17)"); J.w = findGen("log89"); J.dg = digits;
				J.name = "V1 planted z3' = (35/11) e^(1/3) pi^(2/3) (3 Gam(1/17))^(29/97 log89), x=Gam(1/17) w=log89 a=3 b=-29/97";
				J.plant = [](mpreal& z3, mpreal& w, const mpreal& xv) { z3 = mpreal(35) / 11 * mpfr::exp(mpreal(1) / 3) * mpfr::pow(mpfr::const_pi(), mpreal(2) / 3) * mpfr::pow(3 * xv, mpreal(29) / 97 * w); }; run.push_back(J); }
			{	CJob J; J.expect = "found"; J.x = findGen("pi"); J.w = findGen("Gam(1/5)"); J.dg = digits;
				J.name = "V2 planted z3' = (7/10) pi^(-3/2) (2/3 pi)^(-(5/4) Gam(1/5)), x=pi w=Gam(1/5) a=2/3 b=5/4";
				J.plant = [](mpreal& z3, mpreal& w, const mpreal& xv) { z3 = mpreal(7) / 10 * mpfr::pow(mpfr::const_pi(), -mpreal(3) / 2) * mpfr::pow(mpreal(2) / 3 * xv, -mpreal(5) / 4 * w); }; run.push_back(J); }
			{	CJob J; J.expect = "trivial"; J.x = findGen("g"); J.w = findGen("G"); J.dg = digits;
				J.name = "V3 trivial: synthetic w = log6 duplicates log2+log3 (real zeta3)";
				J.plant = [](mpreal&, mpreal& w, const mpreal&) { w = mpfr::log(mpreal(6)); }; run.push_back(J); }
		}
		for (auto& J : sel) run.push_back(J);
	}
	std::mutex mtx; std::atomic<size_t> next{ 0 };
	int nReal = 0, nSpur = 0, nTriv = 0, nNone = 0, vFail = 0;
	mpreal minNb; bool haveMin = false; std::string minJob;
	auto runJob = [&](const CJob& J)
	{
		const auto t0 = std::chrono::steady_clock::now();
		const bool isVal = !J.expect.empty();
		try
		{
			std::vector<char> mask; std::vector<std::string> L;
			Vec v = build(J, J.dg, &mask, &L);
			mpreal::set_default_prec(mpfr::digits2bits(J.dg));
			const PslqResult r = pslq(v);
			const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			if (r.status == PslqResult::Status::Found)
			{
				const bool zeroZ = r.relation[0] == 0;
				const int d2 = std::min(2 * J.dg, 9500);
				Vec w2 = build(J, d2, &mask, nullptr);
				mpreal::set_default_prec(mpfr::digits2bits(d2));
				mpreal s = 0; for (size_t i = 0; i < w2.size(); ++i) s += r.relation[i] * w2[i];
				const bool verified = mpfr::abs(s) < mpfr::pow(mpreal(10), -0.9 * d2);
				std::string rs;
				for (size_t i = 0; i < r.relation.size(); ++i) { const std::string c = r.relation[i].toString("%.0Rf"); if (c == "0" || c == "-0") continue; rs += (rs.empty() ? "" : " + ") + c + "*" + L[i]; }
				const std::string tag = zeroZ ? (verified ? "TRIVIAL" : "TRIVIAL-UNVERIFIED") : (verified ? "FOUND [REAL]" : "FOUND [SPURIOUS]");
				std::lock_guard<std::mutex> lk(mtx);
				if (isVal) { if (!((J.expect == "found" && !zeroZ && verified) || (J.expect == "trivial" && zeroZ && verified))) ++vFail; }
				else if (zeroZ) ++nTriv; else (verified ? nReal : nSpur) += 1;
				std::cout << (isVal ? "VALIDATION " : "") << tag << " [" << J.name << "] n=" << v.size() << " [" << secs << " s]: " << rs << " = 0" << std::endl;
			}
			else
			{
				std::lock_guard<std::mutex> lk(mtx);
				if (isVal) ++vFail; else
				{
					++nNone;
					if (!haveMin || r.normBound < minNb) { minNb = r.normBound; haveMin = true; minJob = J.name; }
				}
				std::cout << (isVal ? "VALIDATION FAIL " : "") << "NONE [" << J.name << "] n=" << v.size() << " digits=" << J.dg << " normBound=" << r.normBound.toString("%.3Re") << " [" << secs << " s]" << std::endl;
			}
		}
		catch (const std::exception& e) { std::lock_guard<std::mutex> lk(mtx); ++vFail; std::cout << "ERROR [" << J.name << "]: " << e.what() << std::endl; }
	};
	size_t nv = 0; for (auto& J : run) if (!J.expect.empty()) ++nv;
	{
		std::vector<std::thread> th;
		for (size_t i = 0; i < nv; ++i) th.emplace_back([&, i]() { runJob(run[i]); });
		for (auto& t : th) t.join();
	}
	if (nv && vFail) { std::cout << "VALIDATION FAILED (" << vFail << "); aborting before production" << std::endl; mpreal::set_default_prec(savedPrec); return; }
	if (nv) std::cout << "VALIDATION: all " << nv << " passed" << std::endl;
	next = nv;
	{
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t) th.emplace_back([&]() { for (size_t kk; (kk = next++) < run.size();) runJob(run[kk]); });
		for (auto& t : th) t.join();
	}
	if (haveMin) std::cout << "\n===== min normBound (NONE jobs): " << minNb.toString("%.3Re") << " at [" << minJob << "] =====" << std::endl;
	std::cout << "===== SUMMARY: validation failures/errors " << vFail << ", REAL " << nReal << ", spurious " << nSpur << ", TRIVIAL " << nTriv << ", none " << nNone << ", total elapsed " << elapsed() << " s =====" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ===== (C-ii) low degree at very high precision =====
// Polynomial PSLQ (m2l) on (1,x,...,x^d), d=2..maxDeg, x in {zeta3/pi^3, zeta3, zeta5/pi^5, zeta3 zeta7/zeta5^2} + validation
// x=(1+sqrt5)/2+2^(1/3) (degree 6, must be Found for d>=6 and not for d<6).  Optional certificates (env LOWDEG_CERT=1): the final
// integer matrix A is written to results/lowdeg_cert/<name>_deg<d>_<digits>digits.A, to be checked with
//   ./pslq_cert verify poly:<name>:<d> <enclosure digits, use ~2.2*digits> <file>
// env: LOWDEG_DIGITS (override), LOWDEG_THREADS (default 8), LOWDEG_CERT, LOWDEG_TARGETS (comma list of z3_pi3,z3,z5_pi5,z3z7_z5sq,phi_cbrt2,exp_z3,cos_z3,tan_z3,log_z3), LOWDEG_DMIN (default 2)
// Output: results/lowdeg_highprec_<digits>digits.txt (redirect stdout).
void test_pslq_lowdeg_highprec(int digits, int maxDeg)
{
	std::cout.precision(20);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	digits = (int)envInt("LOWDEG_DIGITS", digits);
	const unsigned nThreads = (unsigned)std::max(1L, envInt("LOWDEG_THREADS", 8));
	const bool cert = envInt("LOWDEG_CERT", 0) != 0;
	const int dMin = (int)envInt("LOWDEG_DMIN", 2);
	const auto savedPrec = mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	std::cout << "OUTPUT FILE (redirect stdout): results/lowdeg_highprec_" << digits << "digits.txt" << std::endl;
	std::cout << "polynomial PSLQ (m2l) on (1,x,..,x^d), d=" << dMin << ".." << maxDeg << ", " << digits << " digits; detection ~ 10^(0.8*D/(d+1)); certificates " << (cert ? "ON" : "off") << std::endl;
	std::vector<std::string> names = { "z3_pi3", "z3", "z5_pi5", "z3z7_z5sq", "phi_cbrt2" };
	if (const char* e = std::getenv("LOWDEG_TARGETS")) { names.clear(); std::stringstream ss(e); std::string t; while (std::getline(ss, t, ',')) names.push_back(t); }

	// target values at full precision (computed in parallel)
	std::map<std::string, mpreal> val;
	{
		std::vector<std::thread> th;
		std::mutex m;
		for (const auto& nm : names)
			th.emplace_back([&, nm]
				{
					mpreal::set_default_prec(mpfr::digits2bits(digits));
					const auto t0 = std::chrono::steady_clock::now();
					mpreal v;
					auto z = [](int s) { mpreal r; mpfr_zeta_ui(r.mpfr_ptr(), s, MPFR_RNDN); return r; }; // mpfr::zeta(mpreal) is ~2000x slower
					if (nm == "z3_pi3") v = z(3) / mpfr::pow(mpfr::const_pi(), mpreal(3));
					else if (nm == "z3") v = z(3);
					else if (nm == "z5_pi5") v = z(5) / mpfr::pow(mpfr::const_pi(), mpreal(5));
					else if (nm == "z3z7_z5sq") { const mpreal z5 = z(5); v = z(3) * z(7) / (z5 * z5); }
					else if (nm == "exp_z3") v = mpfr::exp(z(3));
					else if (nm == "cos_z3") v = mpfr::cos(z(3));
					else if (nm == "tan_z3") v = mpfr::tan(z(3));
					else if (nm == "log_z3") v = mpfr::log(z(3));
					else if (nm == "phi_cbrt2") v = (1 + mpfr::sqrt(mpreal(5))) / 2 + mpfr::cbrt(mpreal(2));
					else { std::lock_guard<std::mutex> l(m); std::cout << "unknown target " << nm << std::endl; return; }
					std::lock_guard<std::mutex> l(m);
					val[nm] = v;
					std::cout << "target " << nm << " computed in " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s" << std::endl;
				});
		for (auto& t : th) t.join();
	}
	struct Job { std::string name; int deg; };
	std::vector<Job> jobs;
	for (const auto& nm : names)
		if (val.count(nm))
			for (int d = dMin; d <= maxDeg; ++d) jobs.push_back({ nm, d });
	// largest first
	std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.deg > b.deg; });
	if (cert) std::filesystem::create_directories("results/lowdeg_cert");
	struct Res { PslqResult r; double sec = 0; bool done = false; };
	std::vector<Res> res(jobs.size());
	std::atomic<size_t> next(0);
	std::mutex pm;
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t i = next.fetch_add(1);
			if (i >= jobs.size()) return;
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			const Job& j = jobs[i];
			const auto t0 = std::chrono::steady_clock::now();
			const mpreal x = val.at(j.name);
			PslqResult r;
			if (cert)
			{
				std::vector<mpreal> pw(j.deg + 1);
				pw[0] = 1;
				for (int k = 1; k <= j.deg; ++k) pw[k] = pw[k - 1] * x;
				r = pslqCertificate(pw, "results/lowdeg_cert/" + j.name + "_deg" + std::to_string(j.deg) + "_" + std::to_string(digits) + "digits.A");
			}
			else r = findIntegerPolynomial(x, j.deg);
			res[i].r = r;
			res[i].sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			res[i].done = true;
			std::lock_guard<std::mutex> l(pm);
			std::cout << "  done " << j.name << " deg " << j.deg << ": " << toString(r.status) << " iters " << r.iterations << " normBound " << r.normBound.toString(6) << " time " << res[i].sec << " s" << std::endl;
		}
	};
	std::vector<std::thread> th;
	for (unsigned t = 0; t < std::min<size_t>(nThreads, jobs.size()); ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();

	std::cout << "\n===== SUMMARY (" << digits << " digits) =====\n";
	bool valOk = true;
	for (const auto& nm : names)
	{
		for (int d = dMin; d <= maxDeg; ++d)
		{
			for (size_t i = 0; i < jobs.size(); ++i)
			{
				if (jobs[i].name != nm || jobs[i].deg != d) continue;
				const auto& r = res[i].r;
				std::cout << nm << " deg " << d << ": " << toString(r.status) << ", normBound 10^" << (r.normBound > 0 ? mpfr::log10(r.normBound).toDouble() : 0.0)
					<< " (detection limit 10^" << 0.8 * digits / (d + 1) << "), iterations " << r.iterations << ", " << res[i].sec << " s";
				if (r.status == PslqResult::Status::Found)
				{
					mpreal nn = 0; for (auto& c : r.relation) nn += c * c;
					std::cout << ", RELATION norm " << mpfr::sqrt(nn).toString(8) << " coeffs:";
					for (auto& c : r.relation) std::cout << " " << c.toString(0);
				}
				std::cout << "\n";
				if (nm == "phi_cbrt2")
				{
					const bool found = r.status == PslqResult::Status::Found;
					if ((d >= 6) != found) valOk = false;
				}
			}
		}
	}
	if (std::find(names.begin(), names.end(), "phi_cbrt2") != names.end() && maxDeg >= 6)
		std::cout << (valOk ? "PASS" : "FAIL") << " validation: (1+sqrt5)/2+2^(1/3) detected exactly from degree 6 on (and not below)" << std::endl;
	std::cout << "total elapsed " << elapsed() << " s" << std::endl;
	mpreal::set_default_prec(savedPrec);
}

// ======================================================================================================
// E1: exhaustive polylog-ladder search. Single-valued (Zagier) polylogarithm, m odd, x real:
//   L_m(x) = sum_{k=0}^{m-1} (2^k B_k / k!) log^k|x| Li_{m-k}(x),  L_m(1/x) = L_m(x).
// PSLQ on (zeta(m), L_m(x_1), ..., L_m(x_r) [, sqrt5 L(m,chi_5)]) with peeling (count independent relations).
// env: PLL_FAMS (default "abcd"), PLL_THREADS (<=8), PLL_NOVAL, PLL_MS (comma list of m), PLL_TAG
// ======================================================================================================
namespace pll
{
	static const double ZC[11] = { 1, -1, 1.0 / 3, 0, -1.0 / 45, 0, 2.0 / 945, 0, -1.0 / 4725, 0, 2.0 / 93555 };
	mpreal zc(int k)
	{
		static const long num[11] = { 1, -1, 1, 0, -1, 0, 2, 0, -1, 0, 2 };
		static const long den[11] = { 1, 1, 3, 1, 45, 1, 945, 1, 4725, 1, 93555 };
		return mpreal(num[k]) / den[k];
	}
	// Li_1..Li_M of real |x|<1 by the power series (shared loop). Li[j] for j=1..M.
	std::vector<mpreal> liSeries(const mpreal& x, int M)
	{
		std::vector<mpreal> Li(M + 1, mpreal(0));
		const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 30);
		mpreal xk = 1;
		for (long n = 1;; ++n)
		{
			xk *= x;
			mpreal t = xk / n;
			Li[1] += t;
			if (mpfr::abs(t) < eps) break;
			for (int j = 2; j <= M; ++j) { t /= n; Li[j] += t; }
		}
		return Li;
	}
	// Re Li_1..Li_M of complex z=(a+bi), |z|<1
	std::vector<mpreal> liSeriesComplexRe(const mpreal& a, const mpreal& b, int M)
	{
		std::vector<mpreal> Li(M + 1, mpreal(0));
		const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 30);
		mpreal xr = 1, xi = 0;
		for (long n = 1;; ++n)
		{
			const mpreal nr = xr * a - xi * b, ni = xr * b + xi * a;
			xr = nr; xi = ni;
			mpreal t = xr / n;
			Li[1] += t;
			if (mpfr::abs(xr) + mpfr::abs(xi) < eps * n) break;
			for (int j = 2; j <= M; ++j) { t /= n; Li[j] += t; }
		}
		return Li;
	}
	// L_m(x) given Li_1..Li_m of |x| (|x|<1, x != 0).
	mpreal zagier(int m, const mpreal& x, const std::vector<mpreal>& Li)
	{
		const mpreal L = mpfr::log(mpfr::abs(x));
		mpreal sum = 0, Lk = 1;
		for (int k = 0; k < m; ++k)
		{
			if (k > 0) Lk *= L;
			if (k < 11 && (k == 0 || k == 1 || k % 2 == 0)) sum += zc(k) * Lk * Li[m - k];
		}
		return sum;
	}
	// any real x != 0, +-1 (reduces |x|>1 via x -> 1/x)
	mpreal zagierAny(int m, mpreal x)
	{
		if (mpfr::abs(x) > 1) x = 1 / x;
		return zagier(m, x, liSeries(x, m));
	}
	mpreal ratToReal(const mpq_class& q)
	{
		const long prec = mpreal::get_default_prec();
		mpz_class n = q.get_num(), d = q.get_den();
		return mpreal(n.get_mpz_t(), prec) / mpreal(d.get_mpz_t(), prec);
	}
	struct Arg { std::string label; std::function<mpreal()> val; std::function<std::pair<mpreal, mpreal>()> cval; };
	struct Family
	{
		std::string name;
		std::vector<Arg> args;
		bool hasChi = false;
		// data: Lv[m][i], extra[m]
		std::vector<std::vector<mpreal>> Lv;
		std::vector<mpreal> extra, zeta;
	};
	Arg ratArg(long n, long d)
	{
		const mpq_class q(n, d);
		return Arg{ std::to_string(n) + (d == 1 ? "" : "/" + std::to_string(d)), [q]() { return ratToReal(q); } };
	}
	bool isSUnitInt(mpz_class n)
	{
		n = abs(n);
		if (n == 0) return false;
		for (int p : { 2, 3, 5 }) while (mpz_divisible_ui_p(n.get_mpz_t(), p)) n /= p;
		return n == 1;
	}
	std::vector<mpq_class> enumerateSUnits235(int maxExp)
	{
		std::vector<mpq_class> out;
		mpz_class P2 = 1, P3 = 1, P5 = 1;
		for (int a = -maxExp; a <= maxExp; ++a)
			for (int b = -maxExp; b <= maxExp; ++b)
				for (int c = -maxExp; c <= maxExp; ++c)
				{
					mpq_class base(1);
					auto mulpow = [&](long p, int e) { mpz_class t; mpz_ui_pow_ui(t.get_mpz_t(), p, std::abs(e)); mpq_class q(t); if (e >= 0) base *= q; else base /= q; };
					mulpow(2, a); mulpow(3, b); mulpow(5, c);
					for (int sg = 1; sg >= -1; sg -= 2)
					{
						mpq_class x = sg * base;
						if (abs(x) >= 1) continue;
						mpq_class y = 1 - x; y.canonicalize();
						if (isSUnitInt(y.get_num()) && isSUnitInt(y.get_den())) out.push_back(x);
					}
				}
		std::sort(out.begin(), out.end(), [](const mpq_class& p, const mpq_class& q) { return abs(p) < abs(q); });
		return out;
	}
	std::string qstr(const mpq_class& q) { return q.get_den() == 1 ? q.get_num().get_str() : q.get_num().get_str() + "/" + q.get_den().get_str(); }
	int chi5(int a) { a %= 5; return a == 1 || a == 4 ? 1 : (a == 2 || a == 3 ? -1 : 0); }
	mpreal sqrt5L(int m)
	{
		mpreal L = 0;
		for (int a = 1; a < 5; ++a) L += chi5(a) * cm::hurwitz(m, mpreal(a) / 5);
		return L * mpfr::sqrt(mpreal(5)) / mpfr::pow(mpreal(5), m);
	}
	// parallel task runner
	void runTasks(const std::vector<std::function<void()>>& tasks, unsigned nThreads, int digits)
	{
		std::atomic<size_t> next{ 0 };
		std::vector<std::thread> th;
		for (unsigned t = 0; t < nThreads; ++t)
			th.emplace_back([&]() { mpreal::set_default_prec(mpfr::digits2bits(digits)); for (size_t k; (k = next++) < tasks.size();) tasks[k](); });
		for (auto& x : th) x.join();
	}
	void computeFamily(Family& F, int digits, int maxM, unsigned nThreads)
	{
		const size_t r = F.args.size();
		F.Lv.assign(maxM + 1, std::vector<mpreal>(r));
		F.extra.assign(maxM + 1, mpreal(0));
		F.zeta.assign(maxM + 1, mpreal(0));
		std::vector<std::function<void()>> tasks;
		for (size_t i = 0; i < r; ++i)
			tasks.push_back([&F, i, maxM]() {
				if (F.args[i].cval)
				{
					const auto z = F.args[i].cval();
					const auto Li = liSeriesComplexRe(z.first, z.second, maxM);
					const mpreal ax = mpfr::sqrt(z.first * z.first + z.second * z.second);
					for (int m = 3; m <= maxM; m += 2) F.Lv[m][i] = zagier(m, ax, Li);
					return;
				}
				mpreal x = F.args[i].val();
				if (mpfr::abs(x) > 1) x = 1 / x;
				const auto Li = liSeries(x, maxM);
				for (int m = 3; m <= maxM; m += 2) F.Lv[m][i] = zagier(m, x, Li);
			});
		for (int m = 3; m <= maxM; m += 2)
		{
			tasks.push_back([&F, m]() { F.zeta[m] = mpfr::zeta(mpreal(m)); });
			if (F.hasChi) tasks.push_back([&F, m]() { F.extra[m] = sqrt5L(m); });
		}
		// slow ones (largest |x|) first is not tracked; tasks are ordered by argument index
		std::reverse(tasks.begin(), tasks.begin() + r);
		runTasks(tasks, nThreads, digits);
	}
	struct Found { int fam; int m; bool extra; std::vector<int> cols; std::vector<std::string> coef; };
}

void test_pslq_polylog_ladders(int digits, int maxM)
{
	using namespace pll;
	const auto t00 = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t00).count(); };
	const int savedPrec = (int)mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	auto envs = [](const char* k, const std::string& d) { const char* v = std::getenv(k); return v ? std::string(v) : d; };
	const std::string famsStr = envs("PLL_FAMS", "abcd");
	unsigned nThreads = (unsigned)std::stoi(envs("PLL_THREADS", "8")); if (nThreads > 8) nThreads = 8; if (nThreads < 1) nThreads = 1;
	std::vector<int> ms;
	{
		std::string s = envs("PLL_MS", ""); std::stringstream ss(s); std::string tok;
		while (std::getline(ss, tok, ',')) if (!tok.empty()) ms.push_back(std::stoi(tok));
		if (ms.empty()) for (int m = 3; m <= maxM; m += 2) ms.push_back(m);
	}
	const std::string tag = envs("PLL_TAG", famsStr);
	std::filesystem::create_directories("results");
	std::ofstream fout("results/polylog_ladders_" + std::to_string(digits) + "digits_" + tag + ".txt");
	struct Tee { std::ofstream& f; std::mutex mu; } tee{ fout, {} };
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(tee.mu); std::cout << s << std::endl; tee.f << s << std::endl; };
	auto fmt = [](double d) { char b[64]; snprintf(b, sizeof b, "%.1f", d); return std::string(b); };

	mpreal::set_default_prec(mpfr::digits2bits(digits));
	say("=== polylog ladders: digits=" + std::to_string(digits) + " maxM=" + std::to_string(maxM) + " fams=" + famsStr + " threads=" + std::to_string(nThreads) + " (m2l PSLQ)");

	auto relString = [](const std::vector<std::string>& labels, const std::vector<mpreal>& rel) {
		std::string s;
		for (size_t i = 0; i < rel.size(); ++i)
		{
			if (rel[i] == 0) continue;
			const std::string v = rel[i].toString("%.0Rf");
			s += (v[0] == '-' ? " " : " +") + v + "*" + labels[i];
		}
		return s;
	};
	auto pslqRun = [&](const std::vector<mpreal>& v) { return pslq(v); };

	// ---------------- validation ----------------
	if (!std::getenv("PLL_NOVAL"))
	{
		say("--- validation (PSLQ must FIND the expected relation; residuals of the stated identity)");
		const int vd = digits;
		const mpreal z3 = mpfr::zeta(mpreal(3)), z5 = mpfr::zeta(mpreal(5));
		const mpreal rho = (mpfr::sqrt(mpreal(5)) - 1) / 2;
		auto lg = [](const mpreal& r) { return r == 0 ? -9999.0 : mpfr::log10(mpfr::abs(r)).toDouble(); };
		auto Q = [&](long n, long d) { return mpreal(n) / d; };
		auto L3 = [&](const mpreal& x) { return zagierAny(3, x); };
		auto L5 = [&](const mpreal& x) { return zagierAny(5, x); };
		struct V { std::string name; std::vector<std::string> labels; std::vector<mpreal> vec; std::vector<long> expect; };
		std::vector<V> vs;
		vs.push_back({ "V1 L3(1/2)=7/8 z3", { "z3", "L3(1/2)" }, { z3, L3(Q(1, 2)) }, { -7, 8 } });
		vs.push_back({ "V2 2L3(1/3)-L3(-1/3)=13/6 z3", { "z3", "L3(1/3)", "L3(-1/3)" }, { z3, L3(Q(1, 3)), L3(Q(-1, 3)) }, { -13, 12, -6 } });
		vs.push_back({ "V3 L3(rho^2)=4/5 z3", { "z3", "L3(rho^2)" }, { z3, L3(rho * rho) }, { -4, 5 } });
		vs.push_back({ "V4 36L3(1/2)-18L3(1/4)-4L3(1/8)+L3(1/64)=35/2 z3", { "z3", "L3(1/2)", "L3(1/4)", "L3(1/8)", "L3(1/64)" },
			{ z3, L3(Q(1, 2)), L3(Q(1, 4)), L3(Q(1, 8)), L3(Q(1, 64)) }, { -35, 72, -36, -8, 2 } });
		// V4 is V1 (x36) plus this shorter ladder relation; PSLQ on the 5-vector returns the shortest one (V1), so test V4' separately
		vs.push_back({ "V4' L3(1/2)-eliminated: 18L3(1/4)+4L3(1/8)-L3(1/64)=14 z3", { "z3", "L3(1/4)", "L3(1/8)", "L3(1/64)" },
			{ z3, L3(Q(1, 4)), L3(Q(1, 8)), L3(Q(1, 64)) }, { -14, 18, 4, -1 } });
		vs.push_back({ "V5 576L5(1/2)-162L5(1/4)-16L5(1/8)+L5(1/64)=403 z5", { "z5", "L5(1/2)", "L5(1/4)", "L5(1/8)", "L5(1/64)" },
			{ z5, L5(Q(1, 2)), L5(Q(1, 4)), L5(Q(1, 8)), L5(Q(1, 64)) }, { -403, 576, -162, -16, 1 } });
		for (auto xv : { std::make_pair(3L, 10L), std::make_pair(2L, 7L) })
		{
			const mpreal x = Q(xv.first, xv.second);
			vs.push_back({ "V6 L3(x)+L3(1-x)+L3(1-1/x)=z3, x=" + std::to_string(xv.first) + "/" + std::to_string(xv.second),
				{ "z3", "L3(x)", "L3(1-x)", "L3(1-1/x)" }, { z3, L3(x), L3(1 - x), L3(1 - 1 / x) }, { -1, 1, 1, 1 } });
		}
		for (auto& v : vs)
		{
			mpreal res = 0;
			for (size_t i = 0; i < v.vec.size(); ++i) res += mpreal(v.expect[i]) * v.vec[i];
			PslqResult r = pslqRun(v.vec);
			bool ok = r.status == PslqResult::Status::Found && r.relation.size() == v.expect.size();
			bool same = ok, neg = ok;
			if (ok) for (size_t i = 0; i < v.expect.size(); ++i) { if (r.relation[i] != v.expect[i]) same = false; if (r.relation[i] != -v.expect[i]) neg = false; }
			const bool identityOk = lg(res) < -0.9 * digits;
			say(std::string(same || neg ? "PASS " : (identityOk ? "PASS(identity holds; PSLQ returned a different/shorter lattice vector) " : "FAIL ")) + v.name + ": residual(expected) 10^" + fmt(lg(res)) + ", PSLQ " + toString(r.status) + (r.status == PslqResult::Status::Found ? ":" + relString(v.labels, r.relation) : ""));
		}
		(void)vd;
		// extra: V7 report only
		{
			const mpreal s5L3 = sqrt5L(3);
			std::vector<mpreal> vec{ L3(rho), L3(rho * rho), s5L3 };
			PslqResult r = pslqRun(vec);
			mpreal res = 48 * vec[0] - 6 * vec[1] - 25 * vec[2];
			say("V7 (claimed 48L3(rho)-6L3(rho^2)-25 sqrt5 L(3,chi5)=0) residual 10^" + fmt(lg(res)) + "; PSLQ on (L3(rho),L3(rho^2),sqrt5 L(3,chi5)): " + toString(r.status)
				+ (r.status == PslqResult::Status::Found ? ":" + relString({ "L3(rho)", "L3(rho^2)", "sqrt5*L(3,chi5)" }, r.relation) : ""));
			std::vector<mpreal> vec2{ z3, L3(rho), s5L3 };
			PslqResult r2 = pslqRun(vec2);
			say(std::string("V7b PSLQ on (z3, L3(rho), sqrt5 L(3,chi5)): ") + toString(r2.status) + (r2.status == PslqResult::Status::Found ? ":" + relString({ "z3", "L3(rho)", "sqrt5*L(3,chi5)" }, r2.relation) : ""));
		}
		if (famsStr.find('e') != std::string::npos)
		{
			// complex doubling check: L_m(z) + L_m(-z) = 2^(1-m) L_m(z^2), z = e^{i pi/4}/sqrt2 (z^2 = i/2)
			auto Lc = [&](int m, const mpreal& a, const mpreal& b) { return zagier(m, mpfr::sqrt(a * a + b * b), liSeriesComplexRe(a, b, m)); };
			const mpreal h = 1 / mpfr::sqrt(mpreal(2)), c = mpfr::cos(mpfr::const_pi() / 4) * h, sn = mpfr::sin(mpfr::const_pi() / 4) * h;
			for (int m : { 3, 5, 7 })
			{
				const mpreal res = Lc(m, c, sn) + Lc(m, -c, -sn) - mpfr::pow(mpreal(2), 1 - m) * Lc(m, mpreal(0), mpreal(1) / 2);
				say("complex doubling check m=" + std::to_string(m) + " L(z)+L(-z)-2^(1-m)L(z^2): residual 10^" + fmt(lg(res)) + (lg(res) < -0.9 * digits ? "  PASS" : "  FAIL"));
			}
		}
		say("validation done, elapsed " + fmt(elapsed()) + " s");
	}

	// ---------------- families ----------------
	std::vector<Family> fams;
	for (char c : famsStr)
	{
		Family F; F.name = std::string(1, c);
		if (c == 'a') { for (int d : { 2, 4, 8, 64 }) F.args.push_back(ratArg(1, d)); }
		else if (c == 'b')
		{
			const long L[][2] = { {1,2},{1,3},{2,3},{-1,2},{1,4},{3,4},{-1,3},{1,9},{8,9},{-1,8} };
			for (auto& p : L) F.args.push_back(ratArg(p[0], p[1]));
		}
		else if (c == 'c')
		{
			F.hasChi = true;
			for (int k : { 1, 2, 3, 4, 6, 8, 10, 12, 20, 24 })
				F.args.push_back(Arg{ "rho^" + std::to_string(k), [k]() { return mpfr::pow((mpfr::sqrt(mpreal(5)) - 1) / 2, k); } });
		}
		else if (c == 'e')
		{
			// complex Broadhurst arguments z = zeta8^j 2^(-p/2), p in {1,3,5}, j = 0..4
			for (int p : { 1, 3, 5 })
				for (int j = 0; j <= 4; ++j)
					F.args.push_back(Arg{ "z8^" + std::to_string(j) + "*2^(-" + std::to_string(p) + "/2)", nullptr, [p, j]() {
						const mpreal r = mpfr::pow(mpreal(2), -mpreal(p) / 2), ang = mpfr::const_pi() * j / 4;
						return std::make_pair(r * mpfr::cos(ang), r * mpfr::sin(ang)); } });
		}
		else if (c == 'f' || c == 'g' || c == 'h')
		{
			// algebraic real bases: f: omega (x^3+x^2-1), g: psi (x^4+x^3-1), h: 1/sigma (sigma: x^4-x^3-x^2-x+1, root>1)
			const int which = c == 'f' ? 0 : (c == 'g' ? 1 : 2);
			const char* nm[] = { "omega", "psi", "sigma^-1" };
			auto root = [which]() {
				auto P = [which](const mpreal& x) { return which == 0 ? x * x * x + x * x - 1 : (which == 1 ? x * x * x * x + x * x * x - 1 : x * x * x * x - x * x * x - x * x - x + 1); };
				auto dP = [which](const mpreal& x) { return which == 0 ? 3 * x * x + 2 * x : (which == 1 ? 4 * x * x * x + 3 * x * x : 4 * x * x * x - 3 * x * x - 2 * x - 1); };
				mpreal x = which == 0 ? 0.7549 : (which == 1 ? 0.8192 : 1.7221);
				for (int it = 0; it < 200; ++it) { mpreal d = P(x) / dP(x); x -= d; if (it > 8 && mpfr::abs(d) < mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() + 10)) break; }
				return which == 2 ? 1 / x : x;
			};
			const int kmax = std::getenv("PLL_KMAX") ? std::atoi(std::getenv("PLL_KMAX")) : 24; // env PLL_KMAX (default 24): arguments base^k, k=1..kmax
			for (int k = 1; k <= kmax; ++k)
				F.args.push_back(Arg{ std::string(nm[which]) + "^" + std::to_string(k), [root, k]() { return mpfr::pow(root(), k); }, nullptr });
		}
		else if (c == 'd')
		{
			const auto xs = enumerateSUnits235(12);
			std::string lst;
			for (auto& q : xs) { F.args.push_back(Arg{ qstr(q), [q]() { return ratToReal(q); } }); lst += " " + qstr(q); }
			say("family d: " + std::to_string(xs.size()) + " arguments (|x|<1, x and 1-x S-units, S={2,3,5}, exps<=12):" + lst);
		}
		else continue;
		fams.push_back(std::move(F));
	}
	for (auto& F : fams)
	{
		const double t0 = elapsed();
		computeFamily(F, digits, maxM, nThreads);
		say("family " + F.name + ": values computed (" + std::to_string(F.args.size()) + " args, m<=" + std::to_string(maxM) + ") in " + fmt(elapsed() - t0) + " s");
	}

	// jobs: (family, m, withExtra)
	struct Job { size_t fam; int m; bool extra; std::string out; double sec = 0; std::vector<Found> found; bool noZ = false; };
	std::vector<Job> jobs;
	for (size_t f = 0; f < fams.size(); ++f)
		for (int m : ms)
		{
			if (m > maxM) continue;
			jobs.push_back({ f, m, false, "", 0, {} });
			if (fams[f].hasChi) jobs.push_back({ f, m, true, "", 0, {} });
			if (std::getenv("PLL_NOZ"))
			{
				Job j0{ f, m, false, "", 0, {} }; j0.noZ = true; jobs.push_back(j0);
				if (fams[f].hasChi) { Job j1{ f, m, true, "", 0, {} }; j1.noZ = true; jobs.push_back(j1); }
			}
		}
	std::atomic<size_t> next{ 0 };
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]() {
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			setPslqAlgorithm(PslqAlgo::Multipair2L);
			for (size_t k; (k = next++) < jobs.size();)
			{
				Job& J = jobs[k]; Family& F = fams[J.fam];
				const auto t0 = std::chrono::steady_clock::now();
				std::vector<int> cols;  // 0 = zeta, 1..r = args, r+1 = extra
				for (size_t i = J.noZ ? 1 : 0; i <= F.args.size(); ++i) cols.push_back((int)i);
				if (J.extra) cols.push_back((int)F.args.size() + 1);
				auto valueOf = [&](int c) -> mpreal { if (c == 0) return F.zeta[J.m]; if (c <= (int)F.args.size()) return F.Lv[J.m][c - 1]; return F.extra[J.m]; };
				auto labelOf = [&](int c) -> std::string {
					if (c == 0) return "z" + std::to_string(J.m);
					if (c <= (int)F.args.size()) return "L" + std::to_string(J.m) + "(" + F.args[c - 1].label + ")";
					return "sqrt5*L(" + std::to_string(J.m) + ",chi5)"; };
				std::string out = "--- family " + F.name + ", m=" + std::to_string(J.m) + (J.extra ? " +sqrt5*L(m,chi5)" : "") + (J.noZ ? " WITHOUT zeta(m)" : "") + "\n";
				int nrel = 0; PslqResult last;
				for (;;)
				{
					std::vector<mpreal> v; for (int c : cols) v.push_back(valueOf(c));
					last = pslq(v);
					const int n = (int)cols.size();
					if (last.status != PslqResult::Status::Found)
					{
						out += "  final: n=" + std::to_string(n) + " " + toString(last.status) + ", normBound 10^" + fmt(last.normBound > 0 ? mpfr::log10(last.normBound).toDouble() : 0.0)
							+ " (detection limit 10^" + fmt(0.8 * digits / n) + ")\n";
						break;
					}
					++nrel;
					std::string s; Found fd{ (int)J.fam, J.m, J.extra, cols, {} };
					int drop = -1;
					for (int i = 0; i < n; ++i)
					{
						fd.coef.push_back(last.relation[i].toString("%.0Rf"));
						if (last.relation[i] == 0) continue;
						const std::string cv = last.relation[i].toString("%.0Rf");
						s += (cv[0] == '-' ? " " : " +") + cv + "*" + labelOf(cols[i]);
						if (cols[i] >= 1 && cols[i] <= (int)F.args.size()) drop = i;
					}
					out += "  relation #" + std::to_string(nrel) + " (n=" + std::to_string(n) + ", resid 10^" + fmt(last.residual > 0 ? mpfr::log10(last.residual).toDouble() : -9999) + "):" + s + "\n";
					J.found.push_back(fd);
					if (drop < 0) { out += "  (relation has no polylog argument to drop; stop)\n"; break; }
					cols.erase(cols.begin() + drop);
				}
				out += "  relations found: " + std::to_string(nrel) + "\n";
				J.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
				J.out = out + "  time " + fmt(J.sec) + " s";
				say(J.out);
			}
		});
	for (auto& x : th) x.join();

	// verification at 2x precision
	bool anyFound = false; for (auto& J : jobs) if (!J.found.empty()) anyFound = true;
	if (anyFound)
	{
		const int D2 = 2 * digits;
		mpreal::set_default_prec(mpfr::digits2bits(D2));
		say("--- verification of all relations at " + std::to_string(D2) + " digits (log10 |residual|)");
		for (size_t f = 0; f < fams.size(); ++f)
		{
			bool need = false; for (auto& J : jobs) if (J.fam == f && !J.found.empty()) need = true;
			if (!need) continue;
			Family G; G.name = fams[f].name; G.args = fams[f].args; G.hasChi = fams[f].hasChi;
			computeFamily(G, D2, maxM, nThreads);
			for (auto& J : jobs)
			{
				if (J.fam != f) continue;
				int idx = 0;
				for (auto& fd : J.found)
				{
					mpreal res = 0;
					for (size_t i = 0; i < fd.cols.size(); ++i)
					{
						const int c = fd.cols[i];
						const mpreal val = c == 0 ? G.zeta[fd.m] : (c <= (int)G.args.size() ? G.Lv[fd.m][c - 1] : G.extra[fd.m]);
						res += mpreal(fd.coef[i].c_str()) * val;
					}
					say("  family " + G.name + " m=" + std::to_string(fd.m) + (fd.extra ? "+chi" : "") + " relation #" + std::to_string(++idx) + ": 10^" + fmt(res == 0 ? -9999.0 : mpfr::log10(mpfr::abs(res)).toDouble())
						+ (res == 0 || mpfr::log10(mpfr::abs(res)).toDouble() < -D2 * 0.9 ? "  VERIFIED" : "  NOT VERIFIED"));
				}
			}
		}
	}
	// summary
	say("--- summary: relation counts");
	for (auto& J : jobs) say("family " + fams[J.fam].name + " m=" + std::to_string(J.m) + (J.extra ? " +chi5" : "") + (J.noZ ? " noZeta" : "") + ": " + std::to_string(J.found.size()) + " relations, " + fmt(J.sec) + " s");
	if (std::getenv("PLL_NOZ"))
	{
		say("--- relations that need zeta(m) (rank with zeta - rank without zeta; 1 = zeta(m) is in the span of the L_m values)");
		for (auto& J : jobs)
		{
			if (J.noZ) continue;
			size_t r0 = 0; bool have = false;
			for (auto& K : jobs) if (K.noZ && K.fam == J.fam && K.m == J.m && K.extra == J.extra) { r0 = K.found.size(); have = true; }
			if (have) say("family " + fams[J.fam].name + " m=" + std::to_string(J.m) + (J.extra ? " +chi5" : "") + ": rank(with zeta)=" + std::to_string(J.found.size()) + " rank(without)=" + std::to_string(r0) + " => zeta-involving " + std::to_string((long)J.found.size() - (long)r0));
		}
	}
	say("total elapsed " + fmt(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}

// ======================================================================================================
// E1 follow-up: sparsest zeta(5) ladders among the {2,3,5}-unit arguments (family d), by prime set S.
// Relations: peeled PSLQ (m2l) at `digits`; greedy minimal support by exact rational linear algebra on the peeled
// relation basis (no PSLQ in the greedy loop); the final relation is verified at 2*digits. Output:
// results/polylog_ladders_zeta5_sparse_<digits>digits.txt. env: PLL_THREADS (<=8), PLL_RANDORDERS (default 20)
// ======================================================================================================
namespace pll
{
	// rows over columns (0 = zeta, 1..n = args). keep[i] (i=0..n-1) says arg i+1 is allowed. Returns true if a relation with nonzero
	// zeta coefficient exists whose support is inside {zeta} + kept args; fills rel (primitive integer vector) and dim = dimension of the space of such relations.
	bool sparseZetaRelation(const std::vector<std::vector<mpz_class>>& rels, int ncols, const std::vector<char>& keep, std::vector<mpz_class>* rel, int* dim)
	{
		std::vector<std::vector<mpq_class>> M;
		for (auto& r : rels) { std::vector<mpq_class> row(ncols); for (int j = 0; j < ncols; ++j) row[j] = r[j]; M.push_back(row); }
		std::vector<char> used(M.size(), 0);
		for (int j = 1; j < ncols; ++j)
		{
			if (keep[j - 1]) continue;
			int piv = -1;
			for (size_t i = 0; i < M.size(); ++i) if (!used[i] && M[i][j] != 0) { piv = (int)i; break; }
			if (piv < 0) continue;
			used[piv] = 1;
			for (size_t i = 0; i < M.size(); ++i)
				if ((int)i != piv && M[i][j] != 0)
				{
					const mpq_class f = M[i][j] / M[piv][j];
					for (int c = 0; c < ncols; ++c) M[i][c] -= f * M[piv][c];
				}
		}
		int d = 0, best = -1, bestNnz = 1 << 30;
		for (size_t i = 0; i < M.size(); ++i)
		{
			if (used[i]) continue;
			bool zero = true; for (int c = 0; c < ncols; ++c) if (M[i][c] != 0) zero = false;
			if (zero) continue;
			++d;
			if (M[i][0] != 0) { int nnz = 0; for (int c = 0; c < ncols; ++c) if (M[i][c] != 0) ++nnz; if (nnz < bestNnz) { bestNnz = nnz; best = (int)i; } }
		}
		if (dim) *dim = d;
		if (best < 0) return false;
		if (rel)
		{
			mpz_class L = 1; for (int c = 0; c < ncols; ++c) mpz_lcm(L.get_mpz_t(), L.get_mpz_t(), M[best][c].get_den().get_mpz_t());
			std::vector<mpz_class> v(ncols); mpz_class g = 0;
			for (int c = 0; c < ncols; ++c) { mpq_class t = M[best][c] * L; v[c] = t.get_num(); mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), v[c].get_mpz_t()); }
			if (g != 0) for (auto& x : v) x /= g;
			if (v[0] < 0) for (auto& x : v) x = -x;
			*rel = v;
		}
		return true;
	}
	// peel PSLQ relations on (zeta?, vals...). Returns rank; rels are over (zeta + args) columns of length vals.size()+1 (zeta column 0 always present, zero if !withZeta).
	int peelAll(const mpreal& zeta, const std::vector<mpreal>& vals, bool withZeta, std::vector<std::vector<mpz_class>>* rels, PslqResult* last)
	{
		const int r = (int)vals.size();
		std::vector<int> cols; if (withZeta) cols.push_back(0);
		for (int i = 1; i <= r; ++i) cols.push_back(i);
		int nrel = 0;
		for (;;)
		{
			std::vector<mpreal> v; for (int c : cols) v.push_back(c == 0 ? zeta : vals[c - 1]);
			if (v.size() < 2) break;
			PslqResult res = pslq(v);
			if (last) *last = res;
			if (res.status != PslqResult::Status::Found) break;
			++nrel;
			std::vector<mpz_class> row(r + 1, 0);
			int drop = -1;
			for (size_t i = 0; i < cols.size(); ++i)
			{
				if (res.relation[i] == 0) continue;
				mpz_class z(res.relation[i].toString("%.0Rf"));
				row[cols[i]] = z;
				if (cols[i] >= 1) drop = (int)i;
			}
			if (rels) rels->push_back(row);
			if (drop < 0) break;
			cols.erase(cols.begin() + drop);
		}
		return nrel;
	}
	std::string relStr(const std::vector<mpz_class>& rel, const std::vector<std::string>& labels)
	{
		std::string s;
		for (size_t i = 0; i < rel.size(); ++i)
		{
			if (rel[i] == 0) continue;
			const std::string v = rel[i].get_str();
			s += (v[0] == '-' ? " " : " +") + v + "*" + labels[i];
		}
		return s;
	}
}

void test_pslq_polylog_sparse(int digits)
{
	using namespace pll;
	const auto t00 = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t00).count(); };
	const int savedPrec = (int)mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	auto envs = [](const char* k, const std::string& d) { const char* v = std::getenv(k); return v ? std::string(v) : d; };
	unsigned nThreads = (unsigned)std::stoi(envs("PLL_THREADS", "8")); if (nThreads > 8) nThreads = 8; if (nThreads < 1) nThreads = 1;
	const int nRand = std::stoi(envs("PLL_RANDORDERS", "20"));
	std::filesystem::create_directories("results");
	std::ofstream fout("results/polylog_ladders_zeta5_sparse_" + std::to_string(digits) + "digits.txt");
	std::mutex mu;
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(mu); std::cout << s << std::endl; fout << s << std::endl; };
	auto fmt = [](double d) { char b[64]; snprintf(b, sizeof b, "%.1f", d); return std::string(b); };
	mpreal::set_default_prec(mpfr::digits2bits(digits));

	const auto xs = enumerateSUnits235(12);
	Family F; F.name = "d";
	std::vector<int> mask, height;
	for (auto& q : xs)
	{
		F.args.push_back(Arg{ qstr(q), [q]() { return ratToReal(q); }, nullptr });
		int mk = 0;
		mpq_class y = 1 - q; y.canonicalize();
		const mpq_class qc = q; for (const mpz_class* z : { &qc.get_num(), &qc.get_den(), (const mpz_class*)&y.get_num(), (const mpz_class*)&y.get_den() })
		{
			mpz_class t = abs(*z);
			for (int k = 0; k < 3; ++k) { const int p = k == 0 ? 2 : (k == 1 ? 3 : 5); if (mpz_divisible_ui_p(t.get_mpz_t(), p)) mk |= 1 << k; }
		}
		mask.push_back(mk);
		mpz_class h = std::max(abs(q.get_num()), abs(q.get_den()));
		height.push_back((int)h.get_si());
	}
	say("=== zeta(5) sparse ladders: digits=" + std::to_string(digits) + ", " + std::to_string(xs.size()) + " family-d arguments (x and 1-x S-units, |x|<1)");
	computeFamily(F, digits, 5, nThreads);
	say("values computed, elapsed " + fmt(elapsed()) + " s");

	struct SetDef { std::string name; int bits; };
	const std::vector<SetDef> sets = { {"{2}", 1}, {"{2,3}", 3}, {"{2,5}", 5}, {"{3,5}", 6}, {"{2,3,5}", 7} };
	struct Res { std::vector<int> idx; std::vector<std::vector<mpz_class>> rels1; int r0 = 0; PslqResult last1, last0; double sec = 0; };
	std::vector<Res> res(sets.size());
	for (size_t s = 0; s < sets.size(); ++s)
		for (size_t i = 0; i < xs.size(); ++i)
			if ((mask[i] & ~sets[s].bits) == 0) res[s].idx.push_back((int)i);
	// peeling jobs: (set, withZeta) -- biggest sets first
	struct PJ { size_t s; bool withZ; };
	std::vector<PJ> pj;
	for (size_t s = sets.size(); s-- > 0;) { pj.push_back({ s, true }); pj.push_back({ s, false }); }
	std::atomic<size_t> next{ 0 };
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]() {
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			setPslqAlgorithm(PslqAlgo::Multipair2L);
			for (size_t k; (k = next++) < pj.size();)
			{
				Res& R = res[pj[k].s];
				std::vector<mpreal> vals; for (int i : R.idx) vals.push_back(F.Lv[5][i]);
				const auto t0 = std::chrono::steady_clock::now();
				if (vals.empty()) continue;
				if (pj[k].withZ) peelAll(F.zeta[5], vals, true, &R.rels1, &R.last1);
				else R.r0 = peelAll(F.zeta[5], vals, false, nullptr, &R.last0);
				const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
				say("peeling S=" + sets[pj[k].s].name + (pj[k].withZ ? " with zeta5" : " without zeta5") + " done in " + fmt(sec) + " s");
			}
		});
	for (auto& x : th) x.join();
	say("peeling done, elapsed " + fmt(elapsed()) + " s");

	std::mt19937 rng(12345);
	for (size_t s = 0; s < sets.size(); ++s)
	{
		Res& R = res[s];
		const int n = (int)R.idx.size();
		say("");
		say("##### S = " + sets[s].name + ": " + std::to_string(n) + " arguments");
		std::string al; for (int i : R.idx) al += " " + qstr(xs[i]);
		say("arguments:" + al);
		const int r1 = (int)R.rels1.size();
		say("rank(relations among (zeta5, L5's)) = " + std::to_string(r1) + ", rank(relations among L5's only) = " + std::to_string(R.r0) + " => zeta5 in span of L5's: " + (r1 - R.r0 > 0 ? "YES" : "NO"));
		if (R.last1.normBound > 0) say("final normBound (with zeta) 10^" + fmt(mpfr::log10(R.last1.normBound).toDouble()) + ", detection limit 10^" + fmt(0.8 * digits / (n + 1 - r1)) + " at the final n=" + std::to_string(n + 1 - r1));
		std::vector<std::string> labels{ "z5" }; for (int i : R.idx) labels.push_back("L5(" + qstr(xs[i]) + ")");
		for (size_t k = 0; k < R.rels1.size(); ++k)
		{
			int nnz = 0; for (auto& c : R.rels1[k]) if (c != 0) ++nnz;
			say("  peeled relation #" + std::to_string(k + 1) + " (" + std::to_string(nnz) + " terms):" + relStr(R.rels1[k], labels));
		}
		if (r1 - R.r0 <= 0) continue;
		// greedy minimal support (exact linear algebra on the peeled basis)
		const int ncols = n + 1;
		std::vector<std::vector<int>> orders;
		std::vector<int> o(n); for (int i = 0; i < n; ++i) o[i] = i;
		std::vector<std::string> oname;
		auto byAbs = o; std::stable_sort(byAbs.begin(), byAbs.end(), [&](int a, int b) { return abs(xs[R.idx[a]]) > abs(xs[R.idx[b]]); });
		orders.push_back(byAbs); oname.push_back("decreasing |x|");
		auto byH = o; std::stable_sort(byH.begin(), byH.end(), [&](int a, int b) { return height[R.idx[a]] > height[R.idx[b]]; });
		orders.push_back(byH); oname.push_back("decreasing height");
		for (int t = 0; t < nRand; ++t) { auto rr = o; std::shuffle(rr.begin(), rr.end(), rng); orders.push_back(rr); oname.push_back("random #" + std::to_string(t + 1)); }
		size_t bestSize = 1 << 30; std::vector<char> bestKeep; std::vector<mpz_class> bestRel; int bestDim = 0;
		for (size_t t = 0; t < orders.size(); ++t)
		{
			std::vector<char> keep(n, 1);
			for (int a : orders[t])
			{
				keep[a] = 0;
				if (!sparseZetaRelation(R.rels1, ncols, keep, nullptr, nullptr)) keep[a] = 1;
			}
			std::vector<mpz_class> rel; int dim = 0;
			sparseZetaRelation(R.rels1, ncols, keep, &rel, &dim);
			size_t sz = 0; for (char c : keep) sz += c;
			say("  greedy (" + oname[t] + "): minimal support has " + std::to_string(sz) + " arguments (relation space dim " + std::to_string(dim) + ")");
			if (sz < bestSize) { bestSize = sz; bestKeep = keep; bestRel = rel; bestDim = dim; }
		}
		say("  BEST minimal support: " + std::to_string(bestSize) + " arguments (relation space dim " + std::to_string(bestDim) + ")");
		say("  relation:" + relStr(bestRel, labels));
		// verify at 2x precision on the kept arguments only
		Family G; G.name = "v";
		std::vector<int> kidx; std::vector<mpz_class> krel{ bestRel[0] };
		for (int i = 0; i < n; ++i) if (bestKeep[i]) { G.args.push_back(F.args[R.idx[i]]); kidx.push_back(i); krel.push_back(bestRel[i + 1]); }
		mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
		computeFamily(G, 2 * digits, 5, nThreads);
		mpreal sum = mpreal(krel[0].get_str().c_str()) * G.zeta[5];
		for (size_t j = 0; j < kidx.size(); ++j) sum += mpreal(krel[j + 1].get_str().c_str()) * G.Lv[5][j];
		const double lr = sum == 0 ? -9999.0 : mpfr::log10(mpfr::abs(sum)).toDouble();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		say("  verification at " + std::to_string(2 * digits) + " digits: log10|residual| = " + fmt(lr) + (lr < -0.9 * 2 * digits ? "  VERIFIED" : "  NOT VERIFIED"));
	}
	say("total elapsed " + fmt(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}

// ============================================================================
// E3: Baker-type linear forms for zeta(3)*pi^k
//  (a)/(a') exp(Z_k) over S-units (+ units of real quadratic fields): PSLQ (Z, 1, log p, [log eps_d])
//  (b) exp(i Z_k) over imaginary quadratic fields: PSLQ (Z, pi, arg pi_p)
//  (c) algebraic-irrational powers: PSLQ (log zeta3, {1,sqrt d} x {1,pi,log pi,log 2,3,5,7,log gamma,log G})
//  (d) Lambert W(Z_k), super-root y^y=Z_0: polynomial degree<=24, and linear form (log W, 1, log p<30)
// Every shape has a planted job.  Relations are re-verified at 2x precision.
// env: Z3LF_DIGITS (overrides digits arg), Z3LF_PARTS (default "abcd", 'A' = a' only handled by 'a'), Z3LF_THREADS (<=8), Z3LF_TAG,
//      Z3LF_DIGITS_C, Z3LF_DIGITS_D (poly), Z3LF_DIGITS_DL (linear), Z3LF_NOVAL (skip planted)
// output: results/zeta3_linear_forms_<digits>digits[_tag].txt
// ============================================================================
namespace z3lf
{
	mpreal lambertW(const mpreal& x) // x > 0
	{
		const double xd = x.toDouble();
		double w = std::log(1 + xd) * 0.8;
		for (int i = 0; i < 60; ++i) { const double e = std::exp(w); w -= (w * e - xd) / (e * (w + 1)); }
		mpreal W = w;
		const mpreal tol = mpfr::ldexp(mpreal(1), -(int)mpreal::get_default_prec() + 8);
		for (int i = 0; i < 200; ++i)
		{
			const mpreal e = mpfr::exp(W);
			const mpreal dw = (W * e - x) / (e * (W + 1));
			W -= dw;
			if (mpfr::abs(dw) <= tol * mpfr::abs(W)) { const mpreal e2 = mpfr::exp(W); W -= (W * e2 - x) / (e2 * (W + 1)); break; }
		}
		return W;
	}
	struct Job
	{
		std::string part, name;
		std::vector<std::string> labels;
		int D = 0;
		int polyDeg = 0;   // >0: findIntegerPolynomial on make(D)[0]
		int zCol = 0;      // column that makes a relation "about the target"
		bool planted = false;
		std::function<std::vector<mpreal>(int)> make;
	};
	bool repr(int field, int p, int& A, int& B)
	{
		for (int b = 1; b <= p; ++b)
			for (int a = (field == 3 ? 0 : 1); a <= p; ++a)
			{
				long n = 0;
				if (field == 0) { if (!(a > b)) continue; n = (long)a * a + (long)b * b; }
				else if (field == 1) { if (!(a > b)) continue; n = (long)a * a - (long)a * b + (long)b * b; }
				else if (field == 2) n = (long)a * a + 2L * b * b;
				else n = (long)a * a + (long)a * b + 2L * b * b;
				if (n == p) { A = a; B = b; return true; }
			}
		return false;
	}
	mpreal argOf(int field, int a, int b)
	{
		const mpreal A = a, B = b;
		if (field == 0) return mpfr::atan2(B, A);
		if (field == 1) return mpfr::atan2(B * mpfr::sqrt(mpreal(3)) / 2, A - B / 2);
		if (field == 2) return mpfr::atan2(B * mpfr::sqrt(mpreal(2)), A);
		return mpfr::atan2(B * mpfr::sqrt(mpreal(7)) / 2, A + B / 2);
	}
	mpreal Zk(int k) { return mpfr::zeta(mpreal(3)) * mpfr::pow(mpfr::const_pi(), mpreal(k)); }
	mpreal epsLog(int d)
	{
		const mpreal s = mpfr::sqrt(mpreal(d));
		switch (d)
		{
		case 2: return mpfr::log(1 + s);
		case 3: return mpfr::log(2 + s);
		case 5: return mpfr::log((1 + s) / 2);
		case 6: return mpfr::log(5 + 2 * s);
		case 7: return mpfr::log(8 + 3 * s);
		case 10: return mpfr::log(3 + s);
		case 11: return mpfr::log(10 + 3 * s);
		default: return mpfr::log((3 + s) / 2); // 13
		}
	}
}

void test_pslq_zeta3_linear_forms(int digitsArg)
{
	using namespace z3lf;
	const int digits = std::getenv("Z3LF_DIGITS") ? std::stoi(std::getenv("Z3LF_DIGITS")) : digitsArg;
	const auto t00 = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t00).count(); };
	const int savedPrec = (int)mpreal::get_default_prec();
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	auto envs = [](const char* k, const std::string& d) { const char* v = std::getenv(k); return v ? std::string(v) : d; };
	const std::string parts = envs("Z3LF_PARTS", "abcd");
	unsigned nThreads = (unsigned)std::stoi(envs("Z3LF_THREADS", "8")); if (nThreads > 8) nThreads = 8; if (nThreads < 1) nThreads = 1;
	const int digC = std::stoi(envs("Z3LF_DIGITS_C", std::to_string(digits * 3 / 5)));
	const int digD = std::stoi(envs("Z3LF_DIGITS_D", std::to_string(digits * 2 / 5)));
	const int digDL = std::stoi(envs("Z3LF_DIGITS_DL", std::to_string(digits * 3 / 5)));
	const bool noVal = std::getenv("Z3LF_NOVAL") != nullptr;
	const std::string tag = envs("Z3LF_TAG", "");
	std::filesystem::create_directories("results");
	std::ofstream fout("results/zeta3_linear_forms_" + std::to_string(digits) + "digits" + (tag.empty() ? "" : "_" + tag) + ".txt");
	std::mutex mu;
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(mu); std::cout << s << std::endl; fout << s << std::endl; };
	auto fmt = [](double d) { char b[64]; snprintf(b, sizeof b, "%.1f", d); return std::string(b); };
	say("=== zeta3 linear forms (E3): digits(a,b)=" + std::to_string(digits) + " c=" + std::to_string(digC) + " dpoly=" + std::to_string(digD) + " dlin=" + std::to_string(digDL)
		+ " parts=" + parts + " threads=" + std::to_string(nThreads) + " (m2l PSLQ)");
	mpreal::set_default_prec(mpfr::digits2bits(digits));

	const std::vector<int> primes100 = { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 };
	const std::vector<int> primes30 = { 2,3,5,7,11,13,17,19,23,29 };
	std::vector<Job> jobs;
	auto zlabel = [](int k) { return "zeta3*pi^" + std::to_string(k); };

	// ---------------- (a), (a') ----------------
	if (parts.find('a') != std::string::npos)
	{
		for (int unitsOn = 0; unitsOn < 2; ++unitsOn)
		{
			const std::vector<int> ds = { 2,3,5,6,7,10,11,13 };
			std::vector<std::string> labs = { "Z", "1" };
			for (int p : primes100) labs.push_back("log" + std::to_string(p));
			if (unitsOn) for (int d : ds) labs.push_back("log_eps" + std::to_string(d));
			auto mk = [=](std::function<mpreal()> target) {
				return [=](int D) {
					mpreal::set_default_prec(mpfr::digits2bits(D));
					std::vector<mpreal> v = { target(), mpreal(1) };
					for (int p : primes100) v.push_back(mpfr::log(mpreal(p)));
					if (unitsOn) for (int d : ds) v.push_back(epsLog(d));
					return v; }; };
			const std::string sh = unitsOn ? "a'" : "a";
			for (int k : { 0, -1, -2, -3 })
			{
				Job j; j.part = sh; j.name = std::string("(") + sh + ") real: exp(" + zlabel(k) + ") over S-units" + (unitsOn ? "+units" : "");
				j.labels = labs; j.D = digits; j.make = mk([=]() { return Zk(k); }); jobs.push_back(j);
			}
			if (!noVal)
			{
				Job j; j.part = sh; j.planted = true;
				j.name = std::string("(") + sh + ") PLANTED Z=(1/97)log2+(5/101)log3" + (unitsOn ? "+(2/7)log eps5" : "");
				j.labels = labs; j.D = digits;
				j.make = mk([=]() { mpreal t = mpfr::log(mpreal(2)) / 97 + 5 * mpfr::log(mpreal(3)) / 101; if (unitsOn) t += 2 * epsLog(5) / 7; return t; });
				jobs.push_back(j);
			}
		}
	}
	// ---------------- (b) ----------------
	if (parts.find('b') != std::string::npos)
	{
		const char* fname[4] = { "Q(i)", "Q(sqrt-3)", "Q(sqrt-2)", "Q(sqrt-7)" };
		struct Col { int f, p, a, b; };
		std::vector<std::vector<Col>> cols(4);
		for (int f = 0; f < 4; ++f)
			for (int p : primes100) { int a, b; if (f == 1 && p == 3) continue; /* ramified: arg = pi/6 multiple */ if (repr(f, p, a, b)) cols[f].push_back({ f, p, a, b }); }
		// 2 is dropped in Q(i) and Q(sqrt-2) automatically (a>0 / a>b constraints); sanity: report counts
		for (int f = 0; f < 5; ++f)
		{
			std::vector<Col> cs;
			std::string fn;
			if (f < 4) { cs = cols[f]; fn = fname[f]; }
			else { fn = "combined"; for (int g = 0; g < 4; ++g) cs.insert(cs.end(), cols[g].begin(), cols[g].end()); }
			std::vector<std::string> labs = { "Z", "pi" };
			for (auto& c : cs) labs.push_back("arg[" + std::string(fname[c.f]) + " p=" + std::to_string(c.p) + ":" + std::to_string(c.a) + "," + std::to_string(c.b) + "]");
			auto mk = [=](std::function<mpreal()> target) {
				return [=](int D) {
					mpreal::set_default_prec(mpfr::digits2bits(D));
					std::vector<mpreal> v = { target(), mpfr::const_pi() };
					for (auto& c : cs) v.push_back(argOf(c.f, c.a, c.b));
					return v; }; };
			for (int k : { 0, -1, -2, -3 })
			{
				Job j; j.part = "b"; j.name = "(b) exp(i*" + zlabel(k) + ") over " + fn;
				j.labels = labs; j.D = digits; j.make = mk([=]() { return Zk(k); }); jobs.push_back(j);
			}
			if (!noVal)
			{
				Job j; j.part = "b"; j.planted = true; j.name = "(b) PLANTED (3/7)arg1-(2/5)arg3+pi/9 over " + fn;
				j.labels = labs; j.D = digits;
				const Col c0 = (f < 4 ? cs[0] : cols[0][0]), c2 = (f < 4 ? cs[2] : cols[0][2]);
				j.make = mk([=]() { return 3 * argOf(c0.f, c0.a, c0.b) / 7 - 2 * argOf(c2.f, c2.a, c2.b) / 5 + mpfr::const_pi() / 9; });
				jobs.push_back(j);
			}
		}
	}
	// ---------------- (c) ----------------
	if (parts.find('c') != std::string::npos)
	{
		const std::vector<std::string> bl = { "1", "pi", "logpi", "log2", "log3", "log5", "log7", "loggamma", "logG" };
		for (int d : { 2, 3, 5, 6, 7, 10 })
		{
			std::vector<std::string> labs = { "logTarget" };
			for (auto& b : bl) labs.push_back(b);
			for (auto& b : bl) labs.push_back("sqrt" + std::to_string(d) + "*" + b);
			auto mk = [=](std::function<mpreal()> target) {
				return [=](int D) {
					mpreal::set_default_prec(mpfr::digits2bits(D));
					const mpreal pi = mpfr::const_pi(), sd = mpfr::sqrt(mpreal(d));
					std::vector<mpreal> base = { mpreal(1), pi, mpfr::log(pi), mpfr::log(mpreal(2)), mpfr::log(mpreal(3)), mpfr::log(mpreal(5)), mpfr::log(mpreal(7)),
						mpfr::log(mpfr::const_euler()), mpfr::log(mpfr::const_catalan()) };
					std::vector<mpreal> v = { target() };
					for (auto& b : base) v.push_back(b);
					for (auto& b : base) v.push_back(sd * b);
					return v; }; };
			Job j; j.part = "c"; j.name = "(c) log zeta3, d=" + std::to_string(d); j.labels = labs; j.D = digC;
			j.make = mk([]() { return mpfr::log(mpfr::zeta(mpreal(3))); }); jobs.push_back(j);
			if (!noVal)
			{
				Job p; p.part = "c"; p.planted = true; p.name = "(c) PLANTED sqrt(d)log2+(1/3)logpi, d=" + std::to_string(d); p.labels = labs; p.D = digC;
				p.make = mk([=]() { return mpfr::sqrt(mpreal(d)) * mpfr::log(mpreal(2)) + mpfr::log(mpfr::const_pi()) / 3; }); jobs.push_back(p);
			}
		}
	}
	// ---------------- (d) ----------------
	if (parts.find('d') != std::string::npos)
	{
		say("(d) note: no Lambert W / super-root in the existing composite target lists (grep of test.cpp: only Lambert *series*); implemented z3lf::lambertW here.");
		const int deg = 24;
		std::vector<std::string> pl; for (int i = 0; i <= deg; ++i) pl.push_back("x^" + std::to_string(i));
		auto addPoly = [&](const std::string& nm, bool planted, int dg, std::function<mpreal()> f) {
			Job j; j.part = "d"; j.planted = planted; j.name = nm; j.D = digD; j.polyDeg = dg;
			for (int i = 0; i <= dg; ++i) j.labels.push_back("x^" + std::to_string(i));
			j.make = [=](int D) { mpreal::set_default_prec(mpfr::digits2bits(D)); return std::vector<mpreal>{ f() }; };
			jobs.push_back(j); };
		for (int k : { 0, -1, -2, -3 }) addPoly("(d) poly deg<=24: W(" + zlabel(k) + ")", false, deg, [=]() { return lambertW(Zk(k)); });
		{ // super-root of Z_0 > 1 (Z_k, k<0 are < 1: skipped)
			addPoly("(d) poly deg<=24: superroot y^y=zeta3", false, deg, []() { const mpreal L = mpfr::log(Zk(0)); return L / lambertW(L); });
		}
		if (!noVal)
		{
			addPoly("(d) PLANTED W(alpha e^alpha)=alpha=2^(1/3), deg<=24", true, deg, []() { const mpreal a = mpfr::cbrt(mpreal(2)); return lambertW(a * mpfr::exp(a)); });
			addPoly("(d) PLANTED W(2e^2)=2, deg<=24", true, deg, []() { return lambertW(2 * mpfr::exp(mpreal(2))); });
			addPoly("(d) PLANTED superroot y^y=27/256*... y=3/2: y^y=(3/2)^(3/2), deg<=24", true, deg, []() { const mpreal y = mpreal(3) / 2; const mpreal L = y * mpfr::log(y); return L / lambertW(L); });
		}
		std::vector<std::string> labs = { "logW", "1" };
		for (int p : primes30) labs.push_back("log" + std::to_string(p));
		auto mk = [=](std::function<mpreal()> target) {
			return [=](int D) {
				mpreal::set_default_prec(mpfr::digits2bits(D));
				std::vector<mpreal> v = { target(), mpreal(1) };
				for (int p : primes30) v.push_back(mpfr::log(mpreal(p)));
				return v; }; };
		for (int k : { 0, -1, -2, -3 })
		{
			Job j; j.part = "d"; j.name = "(d) linear (log W, 1, log p<30): W(" + zlabel(k) + ")"; j.labels = labs; j.D = digDL;
			j.make = mk([=]() { return mpfr::log(lambertW(Zk(k))); }); jobs.push_back(j);
		}
		{
			Job j; j.part = "d"; j.name = "(d) linear (log y, 1, log p<30): superroot y^y=zeta3"; j.labels = labs; j.D = digDL;
			j.make = mk([=]() { const mpreal L = mpfr::log(Zk(0)); return mpfr::log(L / lambertW(L)); }); jobs.push_back(j);
		}
		if (!noVal)
		{
			Job j; j.part = "d"; j.planted = true; j.name = "(d) linear PLANTED W(x)=2^(1/3)3^(1/5), x=alpha e^alpha"; j.labels = labs; j.D = digDL;
			j.make = mk([=]() { const mpreal a = mpfr::pow(mpreal(2), mpreal(1) / 3) * mpfr::pow(mpreal(3), mpreal(1) / 5); return mpfr::log(lambertW(a * mpfr::exp(a))); });
			jobs.push_back(j);
		}
	}

	say("jobs: " + std::to_string(jobs.size()));
	for (size_t i = 0; i < jobs.size(); ++i)
		say("  job " + std::to_string(i) + " [" + jobs[i].part + "] n=" + std::to_string(jobs[i].polyDeg ? jobs[i].polyDeg + 1 : (int)jobs[i].labels.size()) + " D=" + std::to_string(jobs[i].D) + "  " + jobs[i].name);

	std::atomic<size_t> nextJob{ 0 };
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t ji = nextJob.fetch_add(1);
			if (ji >= jobs.size()) break;
			const Job& j = jobs[ji];
			const auto t0 = std::chrono::steady_clock::now();
			mpreal::set_default_prec(mpfr::digits2bits(j.D));
			const std::vector<mpreal> v = j.make(j.D);
			PslqResult r;
			int n;
			if (j.polyDeg) { r = findIntegerPolynomial(v[0], j.polyDeg); n = j.polyDeg + 1; }
			else { r = pslq(v); n = (int)v.size(); }
			std::ostringstream os;
			const char* st[] = { "Found", "NormBoundReached", "PrecisionExhausted", "MaxIterReached" };
			const double lnb = r.normBound == 0 ? 0 : mpfr::log10(r.normBound).toDouble();
			os << "[" << j.part << (j.planted ? " PLANTED" : "") << "] " << j.name << " | n=" << n << " D=" << j.D << " status=" << st[(int)r.status]
				<< " log10(normBound)=" << fmt(lnb) << " detection limit 10^" << fmt(0.8 * j.D / n);
			if (r.status == PslqResult::Status::Found)
			{
				std::string s;
				for (size_t i = 0; i < r.relation.size(); ++i)
				{
					if (r.relation[i] == 0) continue;
					const std::string vv = r.relation[i].toString("%.0Rf");
					s += (vv[0] == '-' ? " " : " +") + vv + "*" + j.labels[i];
				}
				os << "\n    RELATION:" << s;
				const bool zNonzero = r.relation[j.polyDeg ? 1 : j.zCol] != 0 || j.polyDeg;
				os << "\n    target-coefficient " << (zNonzero ? "NONZERO (relation involves the target)" : "ZERO (dependency among basis columns only)");
				// verify at 2x precision
				mpreal::set_default_prec(mpfr::digits2bits(2 * j.D));
				const std::vector<mpreal> v2 = j.make(2 * j.D);
				mpreal sum = 0;
				if (j.polyDeg) { mpreal pw = 1; for (size_t i = 0; i < r.relation.size(); ++i) { sum += r.relation[i] * pw; pw *= v2[0]; } }
				else for (size_t i = 0; i < r.relation.size(); ++i) sum += r.relation[i] * v2[i];
				const double lr = sum == 0 ? -99999 /* exactly 0 at working precision */ : mpfr::log10(mpfr::abs(sum)).toDouble();
				os << "\n    verification at " << 2 * j.D << " digits: log10|residual| = " << fmt(lr) << (lr < -0.9 * 2 * j.D ? "  VERIFIED" : "  NOT VERIFIED");
			}
			os << "  (" << fmt(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()) << " s)";
			say(os.str());
		}
	};
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();
	say("total elapsed " + fmt(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}

// ---------------------------------------------------------------------------------------------
// Linear relations  c0*y + c1 + c2*e + c3*gamma + c4*pi + c5*G + sum_{p<100} c_p log p = 0  (n = 31, m2l PSLQ)
// for y = f(zeta3*pi^k) (level 1), f(g(.)) (level 2), f(g(h(.))) (level 3), (level 4 optional).
// Level-1 functions: the 12 composable "core" functions + 8 level-1-only functions (arccosh, artanh, arcsin(1/t), arccos(1/t), log(t-1), t^t, Gamma, exp(1/t)).
// Level >=2: core functions only, same rules as test_pslq_zeta3_multilevel_composite (equal/inverse neighbours dropped; domain/range 1e-30..1e30 dropped),
// but WITHOUT the "algebraic outermost pair" pruning (cos(arcsin t)=sqrt(1-t^2) is a genuinely new target for linear forms), and with dedup on |y| (not 1/y).
// Also dropped: saturation (| |y|-1 | < 1e-20) and precision loss (150 vs 300 digit evaluation disagree beyond 60 digits).
// env: ZETA3_FLB_LEVELS (default 1,2,3), ZETA3_FLB_THREADS (10), ZETA3_FLB_STRIDE, ZETA3_FLB_MAXJOBS, ZETA3_FLB_TAG (output file suffix), ZETA3_FLB_NOVAL
// output: results/zeta3_func_linear_basis_<digits>digits[_tag].txt
// ---------------------------------------------------------------------------------------------
void test_pslq_zeta3_func_linear_basis(int digits)
{
	namespace fs = std::filesystem;
	const auto t00 = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t00).count(); };
	auto envs = [](const char* k, const std::string& d) { const char* v = std::getenv(k); return v ? std::string(v) : d; };
	auto fmt = [](double d) { char b[64]; snprintf(b, sizeof b, "%.1f", d); return std::string(b); };
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	const int savedPrec = (int)mpreal::get_default_prec();
	unsigned nThreads = (unsigned)std::stoi(envs("ZETA3_FLB_THREADS", "10"));
	if (nThreads < 1) nThreads = 1;
	const size_t stride = (size_t)std::max(1, std::stoi(envs("ZETA3_FLB_STRIDE", "1")));
	const size_t maxJobs = (size_t)std::stoll(envs("ZETA3_FLB_MAXJOBS", "0"));
	const std::string tag = envs("ZETA3_FLB_TAG", "");
	const bool noVal = std::getenv("ZETA3_FLB_NOVAL") != nullptr;
	std::set<int> levels;
	{
		std::stringstream ss(envs("ZETA3_FLB_LEVELS", "1,2,3"));
		std::string tok;
		while (std::getline(ss, tok, ',')) if (!tok.empty()) levels.insert(std::stoi(tok));
	}
	const int maxLevel = levels.empty() ? 1 : *levels.rbegin();
	fs::create_directories("results");
	std::ofstream fout("results/zeta3_func_linear_basis_" + std::to_string(digits) + "digits" + (tag.empty() ? "" : "_" + tag) + ".txt");
	std::mutex mu;
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(mu); std::cout << s << std::endl; fout << s << std::endl; };
	{
		std::string ls; for (int l : levels) ls += std::to_string(l) + " ";
		say("=== zeta3 func linear basis: digits=" + std::to_string(digits) + " levels=" + ls + "threads=" + std::to_string(nThreads) + " stride=" + std::to_string(stride)
			+ " (m2l PSLQ, n=31: y,1,e,gamma,pi,G,log p (p<100))");
	}

	// ---- functions ----
	struct Fn { std::string pat; std::function<mpreal(const mpreal&)> f; int dom; }; // dom: 0 none, 1 x>0, 2 |x|<=1, 3 tan pole
	const std::vector<Fn> fns = {
		{ "exp(%)", [](const mpreal& t) { return mpfr::exp(t); }, 0 },
		{ "log(%)", [](const mpreal& t) { return mpfr::log(t); }, 1 },
		{ "sin(%)", [](const mpreal& t) { return mpfr::sin(t); }, 0 },
		{ "cos(%)", [](const mpreal& t) { return mpfr::cos(t); }, 0 },
		{ "tan(%)", [](const mpreal& t) { return mpfr::tan(t); }, 3 },
		{ "sinh(%)", [](const mpreal& t) { return mpfr::sinh(t); }, 0 },
		{ "cosh(%)", [](const mpreal& t) { return mpfr::cosh(t); }, 0 },
		{ "tanh(%)", [](const mpreal& t) { return mpfr::tanh(t); }, 0 },
		{ "arctan(%)", [](const mpreal& t) { return mpfr::atan(t); }, 0 },
		{ "arcsinh(%)", [](const mpreal& t) { return mpfr::asinh(t); }, 0 },
		{ "arcsin(%)", [](const mpreal& t) { return mpfr::asin(t); }, 2 },
		{ "arccos(%)", [](const mpreal& t) { return mpfr::acos(t); }, 2 },
		// level-1-only
		{ "arccosh(%)", [](const mpreal& t) { return mpfr::acosh(t); }, 0 },
		{ "artanh(%)", [](const mpreal& t) { return mpfr::atanh(t); }, 0 },
		{ "arcsin(1/%)", [](const mpreal& t) { return mpfr::asin(1 / t); }, 0 },
		{ "arccos(1/%)", [](const mpreal& t) { return mpfr::acos(1 / t); }, 0 },
		{ "log(%-1)", [](const mpreal& t) { return mpfr::log(t - 1); }, 0 },
		{ "(%)^(%)", [](const mpreal& t) { return mpfr::pow(t, t); }, 0 },
		{ "Gamma(%)", [](const mpreal& t) { return mpfr::gamma(t); }, 0 },
		{ "exp(1/%)", [](const mpreal& t) { return mpfr::exp(1 / t); }, 0 },
	};
	const int NCORE = 12, NF = (int)fns.size();
	auto idx = [&](const std::string& p) { for (int i = 0; i < NF; ++i) if (fns[i].pat == p) return i; return -1; };
	std::vector<std::vector<char>> forbidden(NCORE, std::vector<char>(NCORE, 0));
	for (int i = 0; i < NCORE; ++i) forbidden[i][i] = 1;
	{
		const char* invs[][2] = { { "exp(%)", "log(%)" }, { "sin(%)", "arcsin(%)" }, { "cos(%)", "arccos(%)" }, { "tan(%)", "arctan(%)" }, { "sinh(%)", "arcsinh(%)" } };
		for (auto& p : invs) { forbidden[idx(p[0])][idx(p[1])] = 1; forbidden[idx(p[1])][idx(p[0])] = 1; }
	}
	const mpreal big("1e30"), small("1e-30"), poleEps("1e-10"), satEps("1e-20");
	// returns 0 ok, 1 domain, 2 range
	auto apply = [&](int i, const mpreal& x, mpreal& out) -> int
	{
		const Fn& fn = fns[i];
		if (fn.dom == 1 && !(x > 0)) return 1;
		if (fn.dom == 2 && mpfr::abs(x) > 1) return 1;
		if (fn.dom == 3 && mpfr::abs(mpfr::cos(x)) < poleEps) return 1;
		out = fn.f(x);
		if (mpfr::isnan(out) || mpfr::isinf(out)) return 1;
		const mpreal a = mpfr::abs(out);
		if (a > big || a < small) return 2;
		return 0;
	};
	auto tOf = [](int k)
	{
		thread_local mp_prec_t cachedPrec = 0;
		thread_local mpreal z3, piV;
		const mp_prec_t p = mpreal::get_default_prec();
		if (cachedPrec != p) { z3 = mpfr::zeta(mpreal(3)); piV = mpfr::const_pi(); cachedPrec = p; }
		return z3 * mpfr::pow(piV, mpreal(k));
	};
	// evaluate (no guards) at `bits`
	auto evalSeq = [&](const std::vector<int>& app, int k, mpfr_prec_t bits)
	{
		mpreal::set_default_prec(bits);
		mpreal x = tOf(k);
		for (int i : app) x = fns[i].f(x);
		return x;
	};
	auto guardedEval = [&](const std::vector<int>& app, int k, mpfr_prec_t bits, mpreal& out) -> bool
	{
		mpreal::set_default_prec(bits);
		mpreal x = tOf(k);
		for (int i : app) { mpreal y; if (apply(i, x, y)) return false; x = y; }
		out = x;
		return true;
	};
	auto seqName = [&](const std::vector<int>& app, int k)
	{
		std::string s = "zeta3*pi^" + std::to_string(k);
		for (int i : app)
		{
			std::string r, p = fns[i].pat;
			for (char c : p) { if (c == '%') r += s; else r += c; }
			s = r;
		}
		return s;
	};

	// ---- enumerate ----
	struct Entry { std::vector<int> app; int k; int level; mpreal v; int fate; }; // fate 0 keep, 1 saturated, 2 dup, 3 precision loss
	std::vector<Entry> all;
	const std::vector<int> ks = { -3, -2, -1, 0 };
	std::vector<double> dropDomain(maxLevel + 1, 0), dropRange(maxLevel + 1, 0), nSat(maxLevel + 1, 0), nDup(maxLevel + 1, 0), nLoss(maxLevel + 1, 0), nFinal(maxLevel + 1, 0);
	mpreal::set_default_prec(mpfr::digits2bits(60));
	for (int k : ks)
	{
		const mpreal t = tOf(k);
		std::vector<int> app;
		std::function<void(const mpreal&)> dfs = [&](const mpreal& x)
		{
			const int depth = (int)app.size();
			if (depth >= maxLevel) return;
			const int lim = depth == 0 ? NF : NCORE;
			for (int i = 0; i < lim; ++i)
			{
				if (depth > 0 && forbidden[app.back()][i]) continue;
				mpreal y;
				const int r = apply(i, x, y);
				if (r) { (r == 1 ? dropDomain : dropRange)[depth + 1] += 1; continue; } // (counts only the pruned node itself)
				app.push_back(i);
				all.push_back({ app, k, depth + 1, y, 0 });
				if (i < NCORE) dfs(y);
				app.pop_back();
			}
		};
		dfs(t);
	}
	// order: level, outer-first sequence, k
	std::vector<size_t> ord(all.size());
	std::iota(ord.begin(), ord.end(), 0);
	auto outerFirst = [&](const Entry& e) { return std::vector<int>(e.app.rbegin(), e.app.rend()); };
	std::stable_sort(ord.begin(), ord.end(), [&](size_t a, size_t b)
		{
			if (all[a].level != all[b].level) return all[a].level < all[b].level;
			const auto sa = outerFirst(all[a]), sb = outerFirst(all[b]);
			if (sa != sb) return sa < sb;
			return all[a].k < all[b].k;
		});
	std::vector<size_t> rank(all.size());
	for (size_t r = 0; r < ord.size(); ++r) rank[ord[r]] = r;
	// saturation
	for (auto& e : all)
	{
		const mpreal a = mpfr::abs(e.v);
		if (mpfr::abs(a - 1) < satEps) { e.fate = 1; nSat[e.level] += 1; }
	}
	// dedup on |y| (per k; includes reference t itself)
	{
		const mpreal tol("1e-40");
		for (int k : ks)
		{
			std::vector<size_t> ids;
			for (size_t i = 0; i < all.size(); ++i) if (all[i].k == k && all[i].fate == 0) ids.push_back(i);
			std::sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return mpfr::abs(all[a].v) < mpfr::abs(all[b].v); });
			const mpreal tv = mpfr::abs(tOf(k));
			for (size_t s = 0; s < ids.size();)
			{
				size_t e = s + 1;
				while (e < ids.size() && mpfr::abs(all[ids[e]].v) - mpfr::abs(all[ids[e - 1]].v) <= tol * mpfr::abs(all[ids[e]].v)) ++e;
				size_t best = ids[s];
				for (size_t j = s; j < e; ++j) if (rank[ids[j]] < rank[best]) best = ids[j];
				// also a duplicate of t itself (level 0) is dropped
				const bool eqT = mpfr::abs(mpfr::abs(all[best].v) - tv) <= tol * tv;
				for (size_t j = s; j < e; ++j)
					if (ids[j] != best || eqT) { all[ids[j]].fate = 2; nDup[all[ids[j]].level] += 1; }
				s = e;
			}
		}
	}
	// precision-loss guard: 150 vs 300 digit agreement >= 60 digits
	{
		std::vector<size_t> todo;
		for (size_t i = 0; i < all.size(); ++i) if (all[i].fate == 0) todo.push_back(i);
		std::atomic<size_t> nxt{ 0 };
		std::vector<std::thread> pool;
		for (unsigned th = 0; th < nThreads; ++th)
			pool.emplace_back([&]()
				{
					for (size_t q; (q = nxt++) < todo.size();)
					{
						Entry& en = all[todo[q]];
						mpreal a, b;
						bool ok = guardedEval(en.app, en.k, mpfr::digits2bits(150), a) && guardedEval(en.app, en.k, mpfr::digits2bits(300), b);
						if (ok) { mpreal::set_default_prec(mpfr::digits2bits(300)); ok = mpfr::abs(a - b) < mpfr::abs(b) * mpfr::pow(mpreal(10), -60); }
						if (!ok) en.fate = 3;
					}
				});
		for (auto& th : pool) th.join();
		for (size_t i : todo) if (all[i].fate == 3) nLoss[all[i].level] += 1;
	}
	for (auto& e : all) if (e.fate == 0) nFinal[e.level] += 1;
	for (int L = 1; L <= maxLevel; ++L)
		say("LEVEL " + std::to_string(L) + ": domain-dropped nodes " + fmt(dropDomain[L]) + ", range-dropped nodes " + fmt(dropRange[L]) + ", saturated(|y|~1) " + fmt(nSat[L])
			+ ", duplicates(|y|) " + fmt(nDup[L]) + ", precision loss " + fmt(nLoss[L]) + ", FINAL targets " + fmt(nFinal[L]));

	// ---- jobs ----
	const std::vector<int> primes = { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 };
	std::vector<std::string> labels = { "y", "1", "e", "gamma", "pi", "G" };
	for (int p : primes) labels.push_back("log" + std::to_string(p));
	const int n = (int)labels.size(); // 31
	struct Job
	{
		std::string name;
		int level; // -1 validation, 0 basis alone, >=1 level
		std::function<mpreal(mpfr::mpreal)> dummy; // unused
		std::vector<int> app; int k = 0; bool isFn = false;
		std::function<mpreal()> planted; // value of y (evaluated at current default precision)
		std::vector<long> expected;      // expected relation (up to sign) for validation
		bool basisOnly = false;
	};
	std::vector<Job> jobs;
	if (!noVal)
	{
		{ Job j; j.name = "[VALIDATION basis alone, 30 constants]"; j.level = 0; j.basisOnly = true; jobs.push_back(j); }
		{
			Job j; j.name = "[VALIDATION V1 planted y=(3-2e+5gamma-pi+4G+log7-2log97)/11]"; j.level = -1;
			j.planted = []() { return (3 - 2 * mpfr::exp(mpreal(1)) + 5 * mpfr::const_euler() - mpfr::const_pi() + 4 * mpfr::const_catalan() + mpfr::log(mpreal(7)) - 2 * mpfr::log(mpreal(97))) / 11; };
			j.expected.assign(n, 0); j.expected[0] = 11; j.expected[1] = -3; j.expected[2] = 2; j.expected[3] = -5; j.expected[4] = 1; j.expected[5] = -4;
			j.expected[6 + 3] = -1; j.expected[6 + 24] = 2; // log7 is primes[3], log97 is primes[24]
			jobs.push_back(j);
		}
		{
			Job j; j.name = "[VALIDATION V2a y=log6]"; j.level = -1; j.planted = []() { return mpfr::log(mpreal(6)); };
			j.expected.assign(n, 0); j.expected[0] = 1; j.expected[6] = -1; j.expected[7] = -1; jobs.push_back(j);
		}
		{
			Job j; j.name = "[VALIDATION V2b y=1+log30]"; j.level = -1; j.planted = []() { return 1 + mpfr::log(mpreal(30)); };
			j.expected.assign(n, 0); j.expected[0] = 1; j.expected[1] = -1; j.expected[6] = -1; j.expected[7] = -1; j.expected[8] = -1; jobs.push_back(j);
		}
		{
			Job j; j.name = "[VALIDATION V3 negative control y=zeta(3)]"; j.level = -1; j.planted = []() { return mpfr::zeta(mpreal(3)); }; jobs.push_back(j);
		}
	}
	const size_t nVal = jobs.size();
	{
		size_t cnt = 0;
		for (size_t r = 0; r < ord.size(); ++r)
		{
			const Entry& en = all[ord[r]];
			if (en.fate || !levels.count(en.level)) continue;
			if (cnt++ % stride) continue;
			Job j; j.name = seqName(en.app, en.k); j.level = en.level; j.app = en.app; j.k = en.k; j.isFn = true;
			jobs.push_back(j);
			if (maxJobs && jobs.size() - nVal >= maxJobs) break;
		}
	}
	say("jobs: " + std::to_string(jobs.size()) + " (validation " + std::to_string(nVal) + ")");

	// ---- basis ----
	auto basisAt = [&](int D)
	{
		mpreal::set_default_prec(mpfr::digits2bits(D));
		std::vector<mpreal> v = { mpreal(1), mpfr::exp(mpreal(1)), mpfr::const_euler(), mpfr::const_pi(), mpfr::const_catalan() };
		for (int p : primes) v.push_back(mpfr::log(mpreal(p)));
		return v;
	};
	std::map<int, std::vector<mpreal>> basisCache; // digits -> basis (read-only after precompute)
	basisCache[digits] = basisAt(digits);
	auto makeVec = [&](const Job& j, int D, const std::vector<mpreal>& b) // entire vector at D digits (default prec must be D)
	{
		std::vector<mpreal> v;
		if (!j.basisOnly)
		{
			mpreal y;
			if (j.isFn)
			{
				const mpreal w = evalSeq(j.app, j.k, mpfr::digits2bits(D + 200));
				mpreal::set_default_prec(mpfr::digits2bits(D));
				y = mpreal(0, mpfr::digits2bits(D));
				mpfr_set(y.mpfr_ptr(), w.mpfr_srcptr(), MPFR_RNDN);
			}
			else y = j.planted();
			v.push_back(y);
		}
		for (auto& c : b) v.push_back(c);
		return v;
	};
	struct Res { int level; std::string status; double lognb; bool found; bool verified; bool involvesY; double sec; };
	std::vector<Res> results(jobs.size());
	std::atomic<size_t> nextJob{ 0 };
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t ji = nextJob.fetch_add(1);
			if (ji >= jobs.size()) break;
			const Job& j = jobs[ji];
			const auto t0 = std::chrono::steady_clock::now();
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			// copy basis into this thread's precision (same precision; plain copy)
			const std::vector<mpreal> v = makeVec(j, digits, basisCache.at(digits));
			const PslqResult r = pslq(v);
			const char* st[] = { "Found", "NormBoundReached", "PrecisionExhausted", "MaxIterReached" };
			const double lnb = r.normBound == 0 ? 0 : mpfr::log10(r.normBound).toDouble();
			std::ostringstream os;
			Res rs{ j.level, st[(int)r.status], lnb, false, false, false, 0 };
			os << "[L" << j.level << "] " << j.name << " | n=" << v.size() << " status=" << st[(int)r.status] << " log10(normBound)=" << fmt(lnb);
			if (r.status == PslqResult::Status::Found)
			{
				rs.found = true;
				std::string s;
				std::vector<std::string> labs = j.basisOnly ? std::vector<std::string>(labels.begin() + 1, labels.end()) : labels;
				for (size_t i = 0; i < r.relation.size(); ++i)
				{
					if (r.relation[i] == 0) continue;
					const std::string vv = r.relation[i].toString("%.0Rf");
					s += (vv[0] == '-' ? " " : " +") + vv + "*" + labs[i];
				}
				rs.involvesY = !j.basisOnly && r.relation[0] != 0;
				os << "\n    RELATION:" << s << "\n    " << (rs.involvesY ? "involves y" : "does NOT involve y (dependency among basis constants only)");
				// verify at 2D digits
				const int D2 = 2 * digits;
				mpreal::set_default_prec(mpfr::digits2bits(D2));
				const std::vector<mpreal> b2 = basisAt(D2);
				const std::vector<mpreal> v2 = makeVec(j, D2, b2);
				mpreal::set_default_prec(mpfr::digits2bits(D2));
				mpreal sum = 0;
				for (size_t i = 0; i < r.relation.size(); ++i) sum += r.relation[i] * v2[i];
				const double lr = sum == 0 ? -99999 : mpfr::log10(mpfr::abs(sum)).toDouble();
				rs.verified = lr < -0.9 * D2;
				os << "\n    verification at " << D2 << " digits: log10|residual| = " << fmt(lr) << (rs.verified ? "  VERIFIED" : "  SPURIOUS");
				if (!j.expected.empty())
				{
					bool pos = true, neg = true;
					for (int i = 0; i < n; ++i)
					{
						if (r.relation[i] != mpreal((double)j.expected[i])) pos = false;
						if (r.relation[i] != mpreal((double)-j.expected[i])) neg = false;
					}
					os << "\n    expected coefficients " << ((pos || neg) ? "MATCH: PASS" : "DIFFER: FAIL");
				}
			}
			else if (!j.expected.empty()) os << "\n    expected relation NOT found: FAIL";
			rs.sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			os << "  (" << fmt(rs.sec) << " s)";
			results[ji] = rs;
			say(os.str());
		}
	};
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();

	// ---- summary ----
	say("\n===== SUMMARY (" + std::to_string(digits) + " digits, n=" + std::to_string(n) + ", detection limit ~ 10^" + fmt(0.8 * digits / n) + ") =====");
	for (int L = 0; L <= maxLevel; ++L)
	{
		int cnt = 0, nf = 0, nv = 0;
		double mn = 1e300;
		for (size_t i = 0; i < jobs.size(); ++i)
		{
			if (jobs[i].level != L) continue;
			++cnt;
			if (results[i].found) { ++nf; if (results[i].verified) ++nv; }
			else mn = std::min(mn, results[i].lognb);
		}
		if (!cnt) continue;
		say(std::string(L == 0 ? "basis alone (validation)" : "level " + std::to_string(L)) + ": jobs " + std::to_string(cnt) + ", Found " + std::to_string(nf) + " (verified " + std::to_string(nv)
			+ "), min log10(normBound) over non-Found " + (mn > 1e299 ? "n/a" : fmt(mn)));
	}
	for (size_t i = 0; i < jobs.size(); ++i)
		if (jobs[i].level >= 1 && results[i].found)
			say("HIT: " + jobs[i].name + (results[i].verified ? " VERIFIED" : " SPURIOUS") + (results[i].involvesY ? " (involves y)" : " (basis-only)"));
	say("total elapsed " + fmt(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}

// ======================================================================================================
// E4: auxiliary independence checks (level 2 alternating MZV, level 4 Gaussian/Catalan, exponential periods).
// env: E4_PARTS (default "123"), E4_THREADS (10), E4_D1/E4_D2/E4_D3 (digits per part, default = digits arg),
//      E4_WMAX1 (P1 max weight, default 10), E4_WMAX2 (P2 max weight, 6), E4_TAG, E4_MAXJOBS, E4_COUNT_ONLY.
// Output: results/e4_independence_<digits>digits[_tag].txt
// ======================================================================================================
namespace e4
{
	typedef std::map<std::string, mpreal> ConstMap;

	// zeta'(s) for integer s != 1 by Euler-Maclaurin at the current default precision.
	mpreal zetaPrime(int sInt)
	{
		const long P = (long)mpreal::get_default_prec();
		const mpreal eps = mpfr::pow(mpreal(2), -P - 20);
		const mpreal s = sInt;
		const long N = (long)(0.25 * P) + 20; // large N => few Bernoulli terms
		mpreal sum = 0;
		for (long n = 2; n < N; ++n) sum -= mpfr::log(mpreal(n)) * mpfr::pow(mpreal(n), -s);
		const mpreal Nr = N, lN = mpfr::log(Nr);
		const mpreal NpS = mpfr::pow(Nr, -s); // N^{-s}
		// d/ds [ N^{1-s}/(s-1) + N^{-s}/2 ]
		sum += -lN * Nr * NpS / (s - 1) - Nr * NpS / ((s - 1) * (s - 1));
		sum += -lN * NpS / 2;
		const mpreal twoPi = 2 * mpfr::const_pi();
		mpreal Pj = s, dPj = 1; // P_1 = s
		mpreal Npow = NpS / Nr;  // N^{-s-2j+1}, j=1: N^{-s-1}
		const mpreal invN2 = 1 / (Nr * Nr);
		std::vector<mpreal> bk = { mpreal(1) }, iv = { mpreal(1), mpreal(1) }; // bk[k]=B_k/k!, iv[i]=1/i!
		for (long j = 1; j < 100000; ++j)
		{
			if (j > 1)
			{
				const mpreal a = s + 2 * j - 3;
				const mpreal q = a * (a + 1), dq = 2 * a + 1;
				dPj = dPj * q + Pj * dq; Pj = Pj * q;
				Npow *= invN2;
			}
			// B_{2j}/(2j)! from the recurrence sum_{k=0}^{m} b_k/(m+1-k)! = 0 (b_1 = -1/2), extended on demand
			while ((long)bk.size() <= 2 * j)
			{
				const long m = (long)bk.size();
				while ((long)iv.size() <= m + 1) iv.push_back(iv.back() / (long)iv.size());
				mpreal acc = 0;
				for (long k = 0; k < m; ++k) acc += bk[k] * iv[m + 1 - k];
				bk.push_back(-acc);
			}
			const mpreal bOver = bk[2 * j];
			const double lg2term = (std::lgamma(2.0 * j + std::abs((double)sInt) + 1) - (2.0 * j + sInt - 1) * std::log((double)N) - 2.0 * j * std::log(6.283185307179586)) / std::log(2.0);
			const mpreal term = bOver * Npow * (dPj - lN * Pj);
			sum += term;
			if (lg2term < -P - 30 && j > 3) break;
		}
		return sum;
	}

	// Cohen-Villegas-Zagier: sum_{k>=0} (-1)^k a_k, a_k = 1/(2k+1)^p
	mpreal cvzAltOdd(int p)
	{
		const long P = (long)mpreal::get_default_prec();
		const long n = (long)(P * 0.3935) + 10;
		mpreal d = mpfr::exp(mpreal(n) * mpfr::log(3 + mpfr::sqrt(mpreal(8))));
		d = (d + 1 / d) / 2;
		mpreal b = -1, c = -d, sum = 0;
		for (long k = 0; k < n; ++k)
		{
			c = b - c;
			sum += c * mpfr::pow(mpreal(2 * k + 1), -p);
			b = (mpreal(k + n) * mpreal(k - n)) * b / ((mpreal(k) + mpreal(1) / 2) * mpreal(k + 1));
		}
		return sum / d;
	}

	ConstMap computeAll(int digits)
	{
		mpreal::set_default_prec(mpfr::digits2bits(digits + 20));
		ConstMap c;
		auto tp = std::chrono::steady_clock::now();
		auto prof = [&](const char* w) { if (std::getenv("E4_PROF")) std::cerr << "  prof " << w << " " << std::chrono::duration<double>(std::chrono::steady_clock::now() - tp).count() << " s" << std::endl; tp = std::chrono::steady_clock::now(); };
		const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2)), gam = mpfr::const_euler();
		c["one"] = 1; c["pi"] = pi; c["pi2"] = pi * pi; c["l2"] = l2; c["gam"] = gam; c["e"] = mpfr::exp(mpreal(1));
		c["lpi"] = mpfr::log(pi);
		c["z3"] = mpfr::zeta(mpreal(3)); c["z5"] = mpfr::zeta(mpreal(5)); c["z7"] = mpfr::zeta(mpreal(7));
		c["G"] = cvzAltOdd(2); c["b4"] = cvzAltOdd(4);
		{
			auto Li = pll::liSeries(mpreal(1) / 2, 7);
			c["Li3h"] = Li[3]; c["Li4"] = Li[4]; c["Li5"] = Li[5]; c["Li6"] = Li[6]; c["Li7"] = Li[7];
		}
		{ // z = (1+i)/2
			const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 30);
			mpreal xr = 1, xi = 0; mpreal R[5] = {}, I[5] = {};
			const mpreal h = mpreal(1) / 2;
			for (long n = 1;; ++n)
			{
				const mpreal nr = (xr - xi) * h, ni = (xr + xi) * h; xr = nr; xi = ni;
				mpreal tr = xr / n, ti = xi / n;
				for (int j = 2; j <= 4; ++j) { tr /= n; ti /= n; R[j] += tr; I[j] += ti; }
				if (mpfr::abs(xr) + mpfr::abs(xi) < eps) break;
			}
			c["ReLi2q"] = R[2]; c["ImLi2q"] = I[2]; c["ReLi3q"] = R[3]; c["ImLi3q"] = I[3]; c["ReLi4q"] = R[4]; c["ImLi4q"] = I[4];
		}
		prof("cvz+li+complex");
		{ // Euler-Maclaurin zeta'
			const mpreal zm1 = zetaPrime(-1);
			c["zp2"] = zetaPrime(2); c["zp3"] = zetaPrime(3);
			c["logA"] = mpreal(1) / 12 - zm1;
		}
		prof("zetaPrime x3");
		{ // Bessel / Ei series at x=1
			const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 30);
			mpreal ei = 0, i0 = 0, i1 = 0, k0s = 0, k1s = 0;
			mpreal fact = 1, fact1 = 1, q4 = 1, H = 0; // k!, (k+1)!, 4^-k, H_k
			for (long k = 0;; ++k)
			{
				if (k > 0) { fact *= k; q4 /= 4; H += mpreal(1) / k; ei += mpreal(1) / (mpreal(k) * fact); }
				fact1 = fact * (k + 1);
				const mpreal t0 = q4 / (fact * fact), t1 = q4 / (fact * fact1);
				i0 += t0; i1 += t1 / 2; k0s += H * t0;
				k1s += ((H - gam) + (H + mpreal(1) / (k + 1) - gam)) * t1;
				if (t0 < eps && k > 3) break;
			}
			c["Ei1"] = gam + ei; c["I0"] = i0; c["I1"] = i1;
			c["K0"] = -(-l2 + gam) * i0 + k0s;
			c["K1"] = 1 + i1 * (-l2) - k1s / 4;
		}
		prof("bessel");
		c["lg14"] = mpfr::lngamma(mpreal(1) / 4);
		return c;
	}

	struct Mono { std::vector<std::pair<std::string, int>> f; std::string label; };
	struct Job { std::string part, name; std::vector<Mono> m; int digits; bool expect; };

	std::string monoLabel(const std::vector<std::pair<std::string, int>>& f)
	{
		if (f.empty()) return "1";
		std::string s;
		for (auto& p : f) { if (!s.empty()) s += "*"; s += p.first; if (p.second != 1) s += "^" + std::to_string(p.second); }
		return s;
	}
	Mono mk(std::vector<std::pair<std::string, int>> f) { Mono m; m.f = f; m.label = monoLabel(f); return m; }

	// all monomials in gens of total weight exactly w (weights wt)
	void enumMonos(const std::vector<std::string>& g, const std::vector<int>& wt, size_t i, int rem,
		std::vector<std::pair<std::string, int>>& cur, std::vector<Mono>& out)
	{
		if (i == g.size()) { if (rem == 0) out.push_back(mk(cur)); return; }
		for (int e = 0; e * wt[i] <= rem; ++e)
		{
			if (e > 0) cur.push_back({ g[i], e });
			enumMonos(g, wt, i + 1, rem - e * wt[i], cur, out);
			if (e > 0) cur.pop_back();
		}
	}
	std::vector<Mono> monosOfWeight(const std::vector<std::string>& g, const std::vector<int>& wt, int w)
	{
		std::vector<Mono> out; std::vector<std::pair<std::string, int>> cur;
		enumMonos(g, wt, 0, w, cur, out);
		return out;
	}
	mpreal evalMono(const ConstMap& c, const Mono& m)
	{
		mpreal v = 1;
		for (auto& p : m.f)
		{
			const mpreal& b = c.at(p.first);
			for (int k = 0; k < p.second; ++k) v *= b;
		}
		return v;
	}
}

void test_pslq_e4_independence(int digits)
{
	using namespace e4;
	const auto t00 = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t00).count(); };
	auto envs = [](const char* k, const std::string& d) { const char* v = std::getenv(k); return v ? std::string(v) : d; };
	auto fmt = [](double d) { char b[64]; snprintf(b, sizeof b, "%.1f", d); return std::string(b); };
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	const std::string parts = envs("E4_PARTS", "123");
	unsigned nThreads = (unsigned)std::stoi(envs("E4_THREADS", "10")); if (nThreads < 1) nThreads = 1;
	const int d1 = std::stoi(envs("E4_D1", std::to_string(digits))), d2 = std::stoi(envs("E4_D2", std::to_string(digits))), d3 = std::stoi(envs("E4_D3", std::to_string(digits)));
	const int wmax1 = std::stoi(envs("E4_WMAX1", "10")), wmax2 = std::stoi(envs("E4_WMAX2", "6"));
	const std::string tag = envs("E4_TAG", "");
	const size_t maxJobs = (size_t)std::stoll(envs("E4_MAXJOBS", "0"));
	const bool countOnly = std::getenv("E4_COUNT_ONLY") != nullptr;
	std::filesystem::create_directories("results");
	std::ofstream fout("results/e4_independence_" + std::to_string(digits) + "digits" + (tag.empty() ? "" : "_" + tag) + ".txt");
	std::mutex mu;
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(mu); std::cout << s << std::endl; fout << s << std::endl; };
	say("=== E4 independence checks: digits=" + std::to_string(digits) + " parts=" + parts + " D1/D2/D3=" + std::to_string(d1) + "/" + std::to_string(d2) + "/" + std::to_string(d3)
		+ " threads=" + std::to_string(nThreads) + " (m2l PSLQ)");

	std::vector<Job> jobs;
	auto addJob = [&](const std::string& part, const std::string& name, std::vector<Mono> m, int dg, bool expect) { jobs.push_back({ part, name, std::move(m), dg, expect }); };
	auto one = [&]() { return mk({}); };

	// ---------------- P1: level 2 ----------------
	if (parts.find('1') != std::string::npos)
	{
		const std::vector<std::string> g = { "pi2", "l2", "z3", "Li4", "z5", "Li5", "Li6", "z7", "Li7" };
		const std::vector<int> wt = { 2, 1, 3, 4, 5, 5, 6, 7, 7 };
		for (int w = 1; w <= wmax1; ++w)
			addJob("P1", "L2 homogeneous w=" + std::to_string(w), monosOfWeight(g, wt, w), d1, false);
		std::vector<Mono> nh = { one() };
		for (int w = 1; w <= 6; ++w) { auto v = monosOfWeight(g, wt, w); nh.insert(nh.end(), v.begin(), v.end()); }
		addJob("P1", "L2 nonhomogeneous w<=6", nh, d1, false);
		// validation: Li3(1/2) = 7/8 z3 - pi^2/12 l2 + l2^3/6 (generator Li3h added at w=3)
		{
			auto v = monosOfWeight(g, wt, 3); v.push_back(mk({ { "Li3h", 1 } }));
			addJob("P1", "VALIDATION L2 w=3 + Li3(1/2)", v, d1, true);
		}
		// validation at w=4: Li4(1/2) is independent, but l2*Li3(1/2) = l2*(known): planted dependence
		{
			auto v = monosOfWeight(g, wt, 4); v.push_back(mk({ { "Li3h", 1 }, { "l2", 1 } }));
			addJob("P1", "VALIDATION L2 w=4 + l2*Li3(1/2)", v, d1, true);
		}
	}
	// ---------------- P2: level 4 ----------------
	if (parts.find('2') != std::string::npos)
	{
		const std::vector<std::string> g = { "pi", "l2", "G", "z3", "ImLi3q", "b4", "Li4", "ImLi4q", "z5" };
		const std::vector<int> wt = { 1, 1, 2, 3, 3, 4, 4, 4, 5 };
		const std::set<std::string> odd = { "pi", "G", "ImLi3q", "b4", "ImLi4q" };
		for (int w = 1; w <= wmax2; ++w)
		{
			auto all = monosOfWeight(g, wt, w);
			std::vector<Mono> ev, od;
			for (auto& m : all) { int c = 0; for (auto& p : m.f) if (odd.count(p.first)) c += p.second; (c % 2 ? od : ev).push_back(m); }
			if (all.size() <= 40) addJob("P2", "L4 homogeneous w=" + std::to_string(w) + " (all)", all, d2, false);
			else
			{
				if (!ev.empty()) addJob("P2", "L4 homogeneous w=" + std::to_string(w) + " (even #odd-gens)", ev, d2, false);
				if (!od.empty()) addJob("P2", "L4 homogeneous w=" + std::to_string(w) + " (odd #odd-gens)", od, d2, false);
			}
		}
		{ // w=2: Im Li2((1+i)/2) = G - pi l2/8
			auto v = monosOfWeight(g, wt, 2); v.push_back(mk({ { "ImLi2q", 1 } }));
			addJob("P2", "VALIDATION L4 w=2 + Im Li2((1+i)/2)", v, d2, true);
		}
		{ // w=3: Re Li3((1+i)/2) = 35/64 z3 - 5/192 pi^2 l2 + l2^3/48
			auto v = monosOfWeight(g, wt, 3); v.push_back(mk({ { "ReLi3q", 1 } }));
			addJob("P2", "VALIDATION L4 w=3 + Re Li3((1+i)/2)", v, d2, true);
		}
		{ // w=2: Re Li2((1+i)/2) = 5 pi^2/96 - l2^2/8
			auto v = monosOfWeight(g, wt, 2); v.push_back(mk({ { "ReLi2q", 1 } }));
			addJob("P2", "VALIDATION L4 w=2 + Re Li2((1+i)/2)", v, d2, true);
		}
	}
	// ---------------- P3: exponential periods ----------------
	if (parts.find('3') != std::string::npos)
	{
		const std::vector<std::string> lin = { "one", "e", "gam", "pi", "l2", "lpi", "logA", "zp2", "zp3", "z3", "Ei1", "I0", "K0", "I1", "lg14", "G" };
		{ std::vector<Mono> v; for (auto& s : lin) v.push_back(s == "one" ? one() : mk({ { s, 1 } })); addJob("P3", "(a) linear, 16 constants", v, d3, false); }
		{ // (b) quadratic on a sensible subset
			const std::vector<std::string> sub = { "e", "gam", "pi", "l2", "lpi", "logA", "z3", "Ei1" };
			std::vector<Mono> v = { one() };
			for (size_t i = 0; i < sub.size(); ++i) v.push_back(mk({ { sub[i], 1 } }));
			for (size_t i = 0; i < sub.size(); ++i) for (size_t j = i; j < sub.size(); ++j)
				v.push_back(i == j ? mk({ { sub[i], 2 } }) : mk({ { sub[i], 1 }, { sub[j], 1 } }));
			addJob("P3", "(b1) quadratic in {1,e,gam,pi,l2,lpi,logA,z3,Ei1}", v, d3, false);
		}
		{ // (b2) quadratic in the Bessel constants {I0,K0,I1,Ei1,gam,e}
			const std::vector<std::string> sub = { "I0", "K0", "I1", "Ei1", "gam", "e" };
			std::vector<Mono> v = { one() };
			for (size_t i = 0; i < sub.size(); ++i) v.push_back(mk({ { sub[i], 1 } }));
			for (size_t i = 0; i < sub.size(); ++i) for (size_t j = i; j < sub.size(); ++j)
				v.push_back(i == j ? mk({ { sub[i], 2 } }) : mk({ { sub[i], 1 }, { sub[j], 1 } }));
			addJob("P3", "(b2) quadratic in {1,I0,K0,I1,Ei1,gam,e}", v, d3, false);
		}
		{ // (b3) quadratic in {1, pi, l2, lpi, logA, lg14, G, zp2, zp3, z3}: pi/log-type constants
			const std::vector<std::string> sub = { "pi", "l2", "lpi", "logA", "lg14", "G", "zp3" };
			std::vector<Mono> v = { one() };
			for (size_t i = 0; i < sub.size(); ++i) v.push_back(mk({ { sub[i], 1 } }));
			for (size_t i = 0; i < sub.size(); ++i) for (size_t j = i; j < sub.size(); ++j)
				v.push_back(i == j ? mk({ { sub[i], 2 } }) : mk({ { sub[i], 1 }, { sub[j], 1 } }));
			addJob("P3", "(b3) quadratic in {1,pi,l2,lpi,logA,lg14,G,zp3}", v, d3, false);
		}
		{ // validation: Bessel Wronskian I0 K1 + I1 K0 = 1
			const std::vector<std::string> sub = { "I0", "I1", "K0", "K1" };
			std::vector<Mono> v = { one() };
			for (size_t i = 0; i < sub.size(); ++i) v.push_back(mk({ { sub[i], 1 } }));
			for (size_t i = 0; i < sub.size(); ++i) for (size_t j = i; j < sub.size(); ++j)
				v.push_back(i == j ? mk({ { sub[i], 2 } }) : mk({ { sub[i], 1 }, { sub[j], 1 } }));
			addJob("P3", "VALIDATION quadratic Bessel Wronskian I0K1+I1K0=1", v, d3, true);
		}
		{ // (c) weight-like with zeta'(2)
			std::vector<Mono> v = { mk({ { "zp2", 1 } }) };
			for (auto s : { "one", "gam", "l2", "lpi", "logA" }) v.push_back(s == std::string("one") ? mk({ { "pi2", 1 } }) : mk({ { "pi2", 1 }, { s, 1 } }));
			addJob("P3", "VALIDATION (c1) zeta'(2) vs pi^2*{1,gam,l2,lpi,logA}", v, d3, true);
			for (auto s : { "one", "gam", "l2", "lpi", "logA" }) v.push_back(s == std::string("one") ? mk({ { "z3", 1 } }) : mk({ { "z3", 1 }, { s, 1 } }));
			v.push_back(mk({ { "gam", 2 } })); v.push_back(mk({ { "zp3", 1 } })); v.push_back(mk({ { "G", 1 }, { "pi", 1 } }));
			addJob("P3", "VALIDATION (c2) zeta'(2) vs pi^2*{..}, z3*{..}, gam^2, zeta'(3), G*pi", v, d3, true);
		}
		{ // negative control: no relation among these (includes a perturbed constant)
			std::vector<Mono> v = { one(), mk({ { "e", 1 } }), mk({ { "pi", 1 } }), mk({ { "gam", 1 } }), mk({ { "l2", 1 } }), mk({ { "zp2", 1 } }), mk({ { "pi2", 1 }, { "gam", 1 } }), mk({ { "pi2", 1 }, { "l2", 1 } }), mk({ { "pi2", 1 }, { "lpi", 1 } }) };
			addJob("P3", "CONTROL (no relation expected) {1,e,pi,gam,l2,zp2,pi2*gam,pi2*l2,pi2*lpi}", v, d3, false);
		}
	}

	// sort big first (by n*digits cost), keep validations present
	std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return (double)a.m.size() * a.digits > (double)b.m.size() * b.digits; });
	jobs.erase(std::remove_if(jobs.begin(), jobs.end(), [](const Job& j) { return j.m.size() < 2; }), jobs.end());
	if (maxJobs && jobs.size() > maxJobs) jobs.resize(maxJobs);
	say("jobs: " + std::to_string(jobs.size()));
	for (auto& j : jobs)
	{
		const double lim = 0.8 * j.digits / (double)j.m.size();
		say("  [" + j.part + "] n=" + std::to_string(j.m.size()) + " D=" + std::to_string(j.digits) + " limit=10^" + fmt(lim) + (lim < 30 ? " (<1e30)" : "") + "  " + j.name);
	}
	if (countOnly) return;

	// constant cache
	std::map<int, ConstMap> cache; std::mutex cmu;
	auto getC = [&](int dg) -> const ConstMap&
	{
		std::lock_guard<std::mutex> lk(cmu);
		auto it = cache.find(dg);
		if (it == cache.end())
		{
			const auto t0 = std::chrono::steady_clock::now();
			ConstMap c = computeAll(dg);
			say("(constants at " + std::to_string(dg) + " digits computed in " + fmt(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()) + " s)");
			it = cache.emplace(dg, std::move(c)).first;
		}
		return it->second;
	};
	// constant sanity checks
	{
		std::set<int> ds; for (auto& j : jobs) ds.insert(j.digits);
		for (int dg : ds)
		{
			const ConstMap& c = getC(dg);
			mpreal::set_default_prec(mpfr::digits2bits(dg + 20));
			auto lg = [&](const mpreal& r) { return r == 0 ? -1e9 : mpfr::log10(mpfr::abs(r)).toDouble(); };
			say("constant checks D=" + std::to_string(dg) + ": zeta'(2)=" + c.at("zp2").toString(20) + " (known -0.93754825431584375370), logA=" + c.at("logA").toString(20) + " (known 0.24875447703...),"
				" Wronskian I0K1+I1K0-1 residual 10^" + fmt(lg(c.at("I0") * c.at("K1") + c.at("I1") * c.at("K0") - 1))
				+ ", beta(4)=" + c.at("b4").toString(15) + " (known 0.98894455174), Ei(1)=" + c.at("Ei1").toString(15) + " (known 1.89511781635594)");
		}
	}

	std::atomic<size_t> next(0);
	std::atomic<int> nExpectOk(0), nExpectFail(0);
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t ji = next.fetch_add(1);
			if (ji >= jobs.size()) break;
			const Job& job = jobs[ji];
			const auto t0 = std::chrono::steady_clock::now();
			const ConstMap& c = getC(job.digits);
			mpreal::set_default_prec(mpfr::digits2bits(job.digits + 20));
			std::vector<mpreal> x;
			for (auto& m : job.m) x.push_back(evalMono(c, m));
			// pslq precision: the default precision is digits+20 bits-worth; PSLQ trusts 80% of it
			PslqResult r;
			try { r = pslq(x); }
			catch (const std::exception& ex) { say("[" + job.part + "] " + job.name + ": ERROR " + ex.what() + " (n=" + std::to_string(x.size()) + ")"); if (job.expect) ++nExpectFail; continue; }
			std::string out = "[" + job.part + "] " + job.name + ": n=" + std::to_string(job.m.size()) + " D=" + std::to_string(job.digits)
				+ " status=" + toString(r.status) + " normBound=" + r.normBound.toString(4) + " limit=10^" + fmt(0.8 * job.digits / job.m.size())
				+ " iters=" + std::to_string(r.iterations) + " time=" + fmt(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()) + "s";
			bool found = (r.status == PslqResult::Status::Found);
			if (found)
			{
				std::string rs; int nz = 0; mpreal mx = 0;
				for (size_t i = 0; i < r.relation.size(); ++i)
				{
					if (r.relation[i] == 0) continue;
					++nz; if (mpfr::abs(r.relation[i]) > mx) mx = mpfr::abs(r.relation[i]);
					rs += (r.relation[i] > 0 ? " +" : " ") + r.relation[i].toString("%.0Rf") + "*" + job.m[i].label;
				}
				out += "\n   RELATION (" + std::to_string(nz) + " terms, max|coef|=" + mx.toString("%.0Rf") + "):" + rs;
				// re-verify at 2x digits
				const ConstMap& c2 = getC(2 * job.digits);
				mpreal::set_default_prec(mpfr::digits2bits(2 * job.digits + 20));
				mpreal s = 0;
				for (size_t i = 0; i < job.m.size(); ++i) if (r.relation[i] != 0) s += r.relation[i] * evalMono(c2, job.m[i]);
				const double lr = (s == 0) ? -1e9 : mpfr::log10(mpfr::abs(s)).toDouble();
				const bool ok = lr < -1.5 * job.digits;
				out += "\n   verify at " + std::to_string(2 * job.digits) + " digits: residual 10^" + fmt(lr) + (ok ? "  VERIFIED" : "  NOT VERIFIED (spurious)");
				if (!ok) found = false;
			}
			if (job.expect) { if (found) ++nExpectOk; else ++nExpectFail; out += found ? "\n   VALIDATION PASS" : "\n   VALIDATION FAIL"; }
			say(out);
		}
	};
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();
	say("=== validation: pass=" + std::to_string(nExpectOk.load()) + " fail=" + std::to_string(nExpectFail.load()) + "  elapsed " + fmt(elapsed()) + " s");
}

// ---------------------------------------------------------------------------------------------
// Form A: y = f(b*g(zeta3*alpha) + beta), f,g in the 12 core functions; same linear basis (n=31) as test_pslq_zeta3_func_linear_basis.
// alpha in {1, pi, 1/pi, pi^-2, pi^-3, e, gamma, 2, 1/2}; b in {1,-1,2,1/2,pi,1/pi}; beta in {0,+-1,+-2,+-1/2,pi,pi/2,-pi,e,gamma,log2,G} (14 values).
// Skipped as already covered by the earlier run: b=1, beta=0, alpha in {pi^k, k=-3..0}. Inverse/equal-neighbour (f,g) are dropped only when b=1 and beta=0
// (equal pairs are kept otherwise... equal pairs are NOT dropped: only inverse pairs). Guards/dedup as before; dedup on |y| (40 digits) over the whole set
// and against the level-1/2 targets f(zeta3 pi^k), f(g(zeta3 pi^k)) of the earlier run.
// env: ZETA3_FLBC_THREADS (10), STRIDE, MAXJOBS, TAG, NOVAL, COUNTONLY. output: results/zeta3_func_linear_basis_coef_<digits>digits[_tag].txt
// Validation (machinery with zeta3 replaced by log 3): f=log,g=exp,alpha=1,b=2,beta=0 -> log 6; alpha=2,b=1/2 -> 2log3-log2; plus planted V1, negative control zeta3.
// ---------------------------------------------------------------------------------------------
void test_pslq_zeta3_func_linear_basis_coef(int digits)
{
	namespace fs = std::filesystem;
	const auto t00 = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t00).count(); };
	auto envs = [](const char* k, const std::string& d) { const char* v = std::getenv(k); return v ? std::string(v) : d; };
	auto fmt = [](double d) { char b[64]; snprintf(b, sizeof b, "%.1f", d); return std::string(b); };
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	const int savedPrec = (int)mpreal::get_default_prec();
	unsigned nThreads = (unsigned)std::max(1, std::stoi(envs("ZETA3_FLBC_THREADS", "10")));
	const size_t stride = (size_t)std::max(1, std::stoi(envs("ZETA3_FLBC_STRIDE", "1")));
	const size_t maxJobs = (size_t)std::stoll(envs("ZETA3_FLBC_MAXJOBS", "0"));
	const std::string tag = envs("ZETA3_FLBC_TAG", "");
	const bool noVal = std::getenv("ZETA3_FLBC_NOVAL") != nullptr, countOnly = std::getenv("ZETA3_FLBC_COUNTONLY") != nullptr;
	fs::create_directories("results");
	std::ofstream fout("results/zeta3_func_linear_basis_coef_" + std::to_string(digits) + "digits" + (tag.empty() ? "" : "_" + tag) + ".txt");
	std::mutex mu;
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(mu); std::cout << s << std::endl; fout << s << std::endl; };
	say("=== zeta3 func linear basis, form A y=f(b*g(zeta3*alpha)+beta): digits=" + std::to_string(digits) + " threads=" + std::to_string(nThreads) + " stride=" + std::to_string(stride) + " (m2l PSLQ, n=31)");

	struct Fn { std::string pat; std::function<mpreal(const mpreal&)> f; int dom; };
	const std::vector<Fn> fns = {
		{ "exp(%)", [](const mpreal& t) { return mpfr::exp(t); }, 0 }, { "log(%)", [](const mpreal& t) { return mpfr::log(t); }, 1 },
		{ "sin(%)", [](const mpreal& t) { return mpfr::sin(t); }, 0 }, { "cos(%)", [](const mpreal& t) { return mpfr::cos(t); }, 0 },
		{ "tan(%)", [](const mpreal& t) { return mpfr::tan(t); }, 3 }, { "sinh(%)", [](const mpreal& t) { return mpfr::sinh(t); }, 0 },
		{ "cosh(%)", [](const mpreal& t) { return mpfr::cosh(t); }, 0 }, { "tanh(%)", [](const mpreal& t) { return mpfr::tanh(t); }, 0 },
		{ "arctan(%)", [](const mpreal& t) { return mpfr::atan(t); }, 0 }, { "arcsinh(%)", [](const mpreal& t) { return mpfr::asinh(t); }, 0 },
		{ "arcsin(%)", [](const mpreal& t) { return mpfr::asin(t); }, 2 }, { "arccos(%)", [](const mpreal& t) { return mpfr::acos(t); }, 2 },
	};
	const int NF = (int)fns.size();
	auto inverse = [&](int a, int b)
	{
		static const int p[5][2] = { { 0, 1 }, { 2, 10 }, { 3, 11 }, { 4, 8 }, { 5, 9 } };
		for (auto& q : p) if ((a == q[0] && b == q[1]) || (a == q[1] && b == q[0])) return true;
		return false;
	};
	const mpreal big("1e30"), small("1e-30"), poleEps("1e-10"), satEps("1e-20");
	auto apply = [&](int i, const mpreal& x, mpreal& out) -> int
	{
		const Fn& fn = fns[i];
		if (fn.dom == 1 && !(x > 0)) return 1;
		if (fn.dom == 2 && mpfr::abs(x) > 1) return 1;
		if (fn.dom == 3 && mpfr::abs(mpfr::cos(x)) < poleEps) return 1;
		out = fn.f(x);
		if (mpfr::isnan(out) || mpfr::isinf(out)) return 1;
		const mpreal a = mpfr::abs(out);
		if (a > big || a < small) return 2;
		return 0;
	};
	const std::vector<std::string> aN = { "1", "pi", "1/pi", "pi^-2", "pi^-3", "e", "gamma", "2", "1/2" };
	const std::vector<std::string> bN = { "1", "-1", "2", "1/2", "pi", "1/pi" };
	const std::vector<std::string> cN = { "0", "1", "-1", "2", "-2", "1/2", "-1/2", "pi", "pi/2", "-pi", "e", "gamma", "log2", "G" };
	// thread-local constant cache keyed by working precision (Catalan/zeta are slow)
	struct Consts { mp_prec_t prec = 0; mpreal pi, e, g, l2, G, z3, l3; };
	auto C = []() -> Consts&
	{
		thread_local std::map<mp_prec_t, Consts> cm;
		const mp_prec_t p = mpreal::get_default_prec();
		Consts& c = cm[p];
		if (c.prec != p) { c.pi = mpfr::const_pi(); c.e = mpfr::exp(mpreal(1)); c.g = mpfr::const_euler(); c.l2 = mpfr::log(mpreal(2)); c.G = mpfr::const_catalan(); c.z3 = mpfr::zeta(mpreal(3)); c.l3 = mpfr::log(mpreal(3)); c.prec = p; }
		return c;
	};
	auto alphaV = [&](int i) -> mpreal { const Consts& k = C(); const mpreal& pi = k.pi; switch (i) { case 0: return mpreal(1); case 1: return pi; case 2: return 1 / pi; case 3: return 1 / (pi * pi); case 4: return 1 / (pi * pi * pi);
		case 5: return k.e; case 6: return k.g; case 7: return mpreal(2); default: return mpreal(1) / 2; } };
	auto bV = [&](int i) -> mpreal { const mpreal& pi = C().pi; switch (i) { case 0: return mpreal(1); case 1: return mpreal(-1); case 2: return mpreal(2); case 3: return mpreal(1) / 2; case 4: return pi; default: return 1 / pi; } };
	auto cV = [&](int i) -> mpreal { const Consts& k = C(); const mpreal& pi = k.pi; switch (i) { case 0: return mpreal(0); case 1: return mpreal(1); case 2: return mpreal(-1); case 3: return mpreal(2); case 4: return mpreal(-2);
		case 5: return mpreal(1) / 2; case 6: return mpreal(-1) / 2; case 7: return pi; case 8: return pi / 2; case 9: return -pi; case 10: return k.e; case 11: return k.g;
		case 12: return k.l2; default: return k.G; } };
	auto baseV = [&](int kind) -> mpreal { return kind == 0 ? C().z3 : C().l3; };
	auto nameOf = [&](int f, int g, int a, int b, int c, int kind)
	{
		std::string inner = (kind == 0 ? "zeta3" : "log3") + std::string("*") + aN[a];
		std::string gi; for (char ch : fns[g].pat) { if (ch == '%') gi += inner; else gi += ch; }
		std::string z = (bN[b] == "1" ? gi : bN[b] + "*" + gi);
		if (cN[c] != "0") z += (cN[c][0] == '-' ? cN[c] : "+" + cN[c]);
		std::string r; for (char ch : fns[f].pat) { if (ch == '%') r += z; else r += ch; }
		return r;
	};
	// guarded evaluation (returns false if any guard fires)
	auto evalForm = [&](int f, int g, int a, int b, int c, int kind, mpfr_prec_t bits, mpreal& out) -> bool
	{
		mpreal::set_default_prec(bits);
		mpreal x = baseV(kind) * alphaV(a), gx, z;
		if (apply(g, x, gx)) return false;
		z = bV(b) * gx + cV(c);
		return apply(f, z, out) == 0;
	};

	struct Entry { int f, g, a, b, c; mpreal v; int fate; bool ref; };
	std::vector<Entry> all;
	double nRaw = 0, nCovered = 0, nInvSkip = 0, nDomain = 0, nRange = 0, nSat = 0, nDup = 0, nLoss = 0;
	mpreal::set_default_prec(mpfr::digits2bits(60));
	{
		// references: level 1 and 2 of the earlier run (core functions only)
		const mpreal z3 = mpfr::zeta(mpreal(3)), pi = mpfr::const_pi();
		for (int k = -3; k <= 0; ++k)
		{
			const mpreal t = z3 * mpfr::pow(pi, mpreal(k));
			all.push_back({ -1, -1, -1, -1, -1, t, 0, true });
			for (int g = 0; g < NF; ++g)
			{
				mpreal gx; if (apply(g, t, gx)) continue;
				all.push_back({ -1, -1, -1, -1, -1, gx, 0, true });
				for (int f = 0; f < NF; ++f) { mpreal y; if (apply(f, gx, y) == 0) all.push_back({ -1, -1, -1, -1, -1, y, 0, true }); }
			}
		}
		const size_t nref = all.size();
		(void)nref;
		for (int a = 0; a < 9; ++a)
		{
			const mpreal t = z3 * alphaV(a);
			for (int g = 0; g < NF; ++g)
			{
				mpreal gx;
				const int rg = apply(g, t, gx);
				for (int b = 0; b < 6; ++b)
					for (int c = 0; c < 14; ++c)
						for (int f = 0; f < NF; ++f)
						{
							nRaw += 1;
							if (b == 0 && c == 0 && a <= 4 && a != 1) { nCovered += 1; continue; }
							if (b == 0 && c == 0 && inverse(f, g)) { nInvSkip += 1; continue; }
							if (rg) { (rg == 1 ? nDomain : nRange) += 1; continue; }
							const mpreal z = bV(b) * gx + cV(c);
							mpreal y;
							const int r = apply(f, z, y);
							if (r) { (r == 1 ? nDomain : nRange) += 1; continue; }
							all.push_back({ f, g, a, b, c, y, 0, false });
						}
			}
		}
	}
	say("raw forms " + fmt(nRaw) + "; covered by earlier run (b=1,beta=0,alpha=pi^k k<=0) " + fmt(nCovered) + "; inverse pairs with b=1,beta=0 " + fmt(nInvSkip) + "; domain " + fmt(nDomain) + "; range " + fmt(nRange) + "; kept for guards " + std::to_string(all.size()));
	for (auto& e : all) if (!e.ref && mpfr::abs(mpfr::abs(e.v) - 1) < satEps) { e.fate = 1; nSat += 1; }
	{
		const mpreal tol("1e-40");
		std::vector<size_t> ids;
		for (size_t i = 0; i < all.size(); ++i) if (all[i].fate == 0) ids.push_back(i);
		std::sort(ids.begin(), ids.end(), [&](size_t x, size_t y) { return mpfr::abs(all[x].v) < mpfr::abs(all[y].v); });
		for (size_t s = 0; s < ids.size();)
		{
			size_t e = s + 1;
			while (e < ids.size() && mpfr::abs(all[ids[e]].v) - mpfr::abs(all[ids[e - 1]].v) <= tol * mpfr::abs(all[ids[e]].v)) ++e;
			bool hasRef = false; size_t best = ids[s]; bool bs = false;
			for (size_t j = s; j < e; ++j) { if (all[ids[j]].ref) hasRef = true; else if (!bs) { best = ids[j]; bs = true; } }
			for (size_t j = s; j < e; ++j)
				if (!all[ids[j]].ref && (hasRef || ids[j] != best)) { all[ids[j]].fate = 2; nDup += 1; }
			s = e;
		}
	}
	{
		std::vector<size_t> todo;
		for (size_t i = 0; i < all.size(); ++i) if (all[i].fate == 0 && !all[i].ref) todo.push_back(i);
		std::atomic<size_t> nxt{ 0 };
		std::vector<std::thread> pool;
		for (unsigned th = 0; th < nThreads; ++th)
			pool.emplace_back([&]()
				{
					for (size_t q; (q = nxt++) < todo.size();)
					{
						Entry& en = all[todo[q]];
						mpreal a, b;
						bool ok = evalForm(en.f, en.g, en.a, en.b, en.c, 0, mpfr::digits2bits(150), a) && evalForm(en.f, en.g, en.a, en.b, en.c, 0, mpfr::digits2bits(300), b);
						if (ok) { mpreal::set_default_prec(mpfr::digits2bits(300)); ok = mpfr::abs(a - b) < mpfr::abs(b) * mpfr::pow(mpreal(10), -60); }
						if (!ok) en.fate = 3;
					}
				});
		for (auto& th : pool) th.join();
		for (size_t i : todo) if (all[i].fate == 3) nLoss += 1;
	}
	double nFinal = 0;
	for (auto& e : all) if (!e.ref && e.fate == 0) nFinal += 1;
	say("saturated " + fmt(nSat) + "; duplicates(|y|, incl. vs level 1/2 refs) " + fmt(nDup) + "; precision loss " + fmt(nLoss) + "; FINAL targets " + fmt(nFinal));
	if (countOnly) { say("total elapsed " + fmt(elapsed()) + " s"); mpreal::set_default_prec(savedPrec); return; }

	const std::vector<int> primes = { 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97 };
	std::vector<std::string> labels = { "y", "1", "e", "gamma", "pi", "G" };
	for (int p : primes) labels.push_back("log" + std::to_string(p));
	const int n = (int)labels.size();
	struct Job { std::string name; int cls; /* -1 validation, 0 basis, 1 target */ int f = 0, g = 0, a = 0, b = 0, c = 0, kind = 0; bool isForm = false; std::function<mpreal()> planted; std::vector<long> expected; bool basisOnly = false; };
	std::vector<Job> jobs;
	if (!noVal)
	{
		{ Job j; j.name = "[VALIDATION basis alone, 30 constants]"; j.cls = 0; j.basisOnly = true; jobs.push_back(j); }
		{ Job j; j.name = "[VALIDATION V1 planted y=(3-2e+5gamma-pi+4G+log7-2log97)/11]"; j.cls = -1;
		  j.planted = []() { return (3 - 2 * mpfr::exp(mpreal(1)) + 5 * mpfr::const_euler() - mpfr::const_pi() + 4 * mpfr::const_catalan() + mpfr::log(mpreal(7)) - 2 * mpfr::log(mpreal(97))) / 11; };
		  j.expected.assign(n, 0); j.expected[0] = 11; j.expected[1] = -3; j.expected[2] = 2; j.expected[3] = -5; j.expected[4] = 1; j.expected[5] = -4; j.expected[9] = -1; j.expected[30] = 2; jobs.push_back(j); }
		{ Job j; j.cls = -1; j.isForm = true; j.f = 1; j.g = 0; j.a = 0; j.b = 2; j.c = 0; j.kind = 1; j.name = "[VALIDATION V2a form A, base log3] " + nameOf(j.f, j.g, j.a, j.b, j.c, 1) + " = log6";
		  j.expected.assign(n, 0); j.expected[0] = 1; j.expected[6] = -1; j.expected[7] = -1; jobs.push_back(j); }
		{ Job j; j.cls = -1; j.isForm = true; j.f = 1; j.g = 0; j.a = 7; j.b = 3; j.c = 0; j.kind = 1; j.name = "[VALIDATION V2b form A, base log3] " + nameOf(j.f, j.g, j.a, j.b, j.c, 1) + " = 2log3-log2";
		  j.expected.assign(n, 0); j.expected[0] = 1; j.expected[6] = 1; j.expected[7] = -2; jobs.push_back(j); }
		{ Job j; j.cls = -1; j.isForm = true; j.f = 1; j.g = 0; j.a = 0; j.b = 2; j.c = 0; j.kind = 0; j.name = "[VALIDATION V3 negative control] " + nameOf(j.f, j.g, j.a, j.b, j.c, 0) + " [not in span]"; jobs.push_back(j); }
		{ Job j; j.name = "[VALIDATION V3b negative control y=zeta(3)]"; j.cls = -1; j.planted = []() { return mpfr::zeta(mpreal(3)); }; jobs.push_back(j); }
	}
	const size_t nVal = jobs.size();
	{
		size_t cnt = 0;
		for (auto& e : all)
		{
			if (e.ref || e.fate) continue;
			if (cnt++ % stride) continue;
			Job j; j.cls = 1; j.isForm = true; j.f = e.f; j.g = e.g; j.a = e.a; j.b = e.b; j.c = e.c; j.kind = 0; j.name = nameOf(e.f, e.g, e.a, e.b, e.c, 0);
			jobs.push_back(j);
			if (maxJobs && jobs.size() - nVal >= maxJobs) break;
		}
	}
	say("jobs: " + std::to_string(jobs.size()) + " (validation " + std::to_string(nVal) + ")");
	auto basisAt = [&](int D)
	{
		mpreal::set_default_prec(mpfr::digits2bits(D));
		std::vector<mpreal> v = { mpreal(1), mpfr::exp(mpreal(1)), mpfr::const_euler(), mpfr::const_pi(), mpfr::const_catalan() };
		for (int p : primes) v.push_back(mpfr::log(mpreal(p)));
		return v;
	};
	const std::vector<mpreal> basis0 = basisAt(digits);
	auto makeVec = [&](const Job& j, int D, const std::vector<mpreal>& b)
	{
		std::vector<mpreal> v;
		if (!j.basisOnly)
		{
			mpreal y;
			if (j.isForm)
			{
				mpreal w;
				evalForm(j.f, j.g, j.a, j.b, j.c, j.kind, mpfr::digits2bits(D + 200), w);
				mpreal::set_default_prec(mpfr::digits2bits(D));
				y = mpreal(0, mpfr::digits2bits(D));
				mpfr_set(y.mpfr_ptr(), w.mpfr_srcptr(), MPFR_RNDN);
			}
			else y = j.planted();
			v.push_back(y);
		}
		for (auto& c : b) v.push_back(c);
		return v;
	};
	struct Res { int cls; bool found, verified; double lognb; };
	std::vector<Res> results(jobs.size());
	std::atomic<size_t> nextJob{ 0 };
	auto worker = [&]()
	{
		for (;;)
		{
			const size_t ji = nextJob.fetch_add(1);
			if (ji >= jobs.size()) break;
			const Job& j = jobs[ji];
			const auto t0 = std::chrono::steady_clock::now();
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			const std::vector<mpreal> v = makeVec(j, digits, basis0);
			const PslqResult r = pslq(v);
			const char* st[] = { "Found", "NormBoundReached", "PrecisionExhausted", "MaxIterReached" };
			const double lnb = r.normBound == 0 ? 0 : mpfr::log10(r.normBound).toDouble();
			std::ostringstream os;
			Res rs{ j.cls, false, false, lnb };
			os << "[A" << j.cls << "] " << j.name << " | n=" << v.size() << " status=" << st[(int)r.status] << " log10(normBound)=" << fmt(lnb);
			if (r.status == PslqResult::Status::Found)
			{
				rs.found = true;
				std::string s;
				for (size_t i = 0; i < r.relation.size(); ++i)
				{
					if (r.relation[i] == 0) continue;
					const std::string vv = r.relation[i].toString("%.0Rf");
					s += (vv[0] == '-' ? " " : " +") + vv + "*" + (j.basisOnly ? labels[i + 1] : labels[i]);
				}
				os << "\n    RELATION:" << s << "\n    " << ((!j.basisOnly && r.relation[0] != 0) ? "involves y" : "does NOT involve y");
				const int D2 = 2 * digits;
				mpreal::set_default_prec(mpfr::digits2bits(D2));
				const std::vector<mpreal> b2 = basisAt(D2);
				const std::vector<mpreal> v2 = makeVec(j, D2, b2);
				mpreal::set_default_prec(mpfr::digits2bits(D2));
				mpreal sum = 0;
				for (size_t i = 0; i < r.relation.size(); ++i) sum += r.relation[i] * v2[i];
				const double lr = sum == 0 ? -99999 : mpfr::log10(mpfr::abs(sum)).toDouble();
				rs.verified = lr < -0.9 * D2;
				os << "\n    verification at " << D2 << " digits: log10|residual| = " << fmt(lr) << (rs.verified ? "  VERIFIED" : "  SPURIOUS");
				if (!j.expected.empty())
				{
					bool pos = true, neg = true;
					for (int i = 0; i < n; ++i) { if (r.relation[i] != mpreal((double)j.expected[i])) pos = false; if (r.relation[i] != mpreal((double)-j.expected[i])) neg = false; }
					os << "\n    expected coefficients " << ((pos || neg) ? "MATCH: PASS" : "DIFFER: FAIL");
				}
			}
			else if (!j.expected.empty()) os << "\n    expected relation NOT found: FAIL";
			os << "  (" << fmt(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()) << " s)";
			results[ji] = rs;
			say(os.str());
		}
	};
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t) th.emplace_back(worker);
	for (auto& t : th) t.join();
	say("\n===== SUMMARY (" + std::to_string(digits) + " digits, n=31, detection limit ~ 10^" + fmt(0.8 * digits / n) + ") =====");
	int cnt = 0, nf = 0, nv = 0; double mn = 1e300;
	for (size_t i = 0; i < jobs.size(); ++i)
	{
		if (jobs[i].cls != 1) continue;
		++cnt;
		if (results[i].found) { ++nf; if (results[i].verified) ++nv; } else mn = std::min(mn, results[i].lognb);
	}
	say("form A targets: jobs " + std::to_string(cnt) + ", Found " + std::to_string(nf) + " (verified " + std::to_string(nv) + "), min log10(normBound) over non-Found " + (mn > 1e299 ? "n/a" : fmt(mn)));
	for (size_t i = 0; i < jobs.size(); ++i)
		if (jobs[i].cls == 1 && results[i].found) say("HIT: " + jobs[i].name + (results[i].verified ? " VERIFIED" : " SPURIOUS"));
	say("total elapsed " + fmt(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}


// ======================================================================================================
// P1: corrected weight-w constant columns (see declaration near centralBinomialSeries). Current default precision.
// ======================================================================================================
std::vector<NewCol> newWeightCols(int w, bool withOne)
{
	const mpreal pi = mpfr::const_pi(), l2 = mpfr::log(mpreal(2)), l3 = mpfr::log(mpreal(3)), s3 = mpfr::sqrt(mpreal(3)), G = mpfr::const_catalan();
	std::vector<NewCol> c;
	if (withOne) c.push_back({ "1", mpreal(1) });
	// L(s, chi_{-3}) = 3^-s (zeta(s,1/3) - zeta(s,2/3));  Cl_s(2pi/3) = (sqrt3/2) L(s),  Cl_s(pi/3) = (1 + 2^(1-s)) Cl_s(2pi/3)
	auto Lchi3 = [&](int s) { return (cm::hurwitz(s, mpreal(1) / 3) - cm::hurwitz(s, mpreal(2) / 3)) / mpfr::pow(mpreal(3), (long)s); };
	if (w == 3)
	{
		const mpreal cl2 = mpreal(3) / 2 * (s3 / 2) * Lchi3(2);
		mpreal imLi3q = 0; // Im Li3((1+i)/2)
		{
			const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 30);
			mpreal xr = 1, xi = 0; const mpreal h = mpreal(1) / 2;
			for (long n = 1;; ++n)
			{
				const mpreal nr = (xr - xi) * h, ni = (xr + xi) * h; xr = nr; xi = ni;
				imLi3q += xi / (mpreal(n) * n * n);
				if (mpfr::abs(xr) + mpfr::abs(xi) < eps) break;
			}
		}
		const auto L3 = pll::liSeries(mpreal(1) / 3, 3), L4 = pll::liSeries(mpreal(1) / 4, 3);
		c.push_back({ "pi^3", pi * pi * pi });
		c.push_back({ "pi^2*log2", pi * pi * l2 });
		c.push_back({ "log2^3", l2 * l2 * l2 });
		c.push_back({ "sqrt3*pi^3", s3 * pi * pi * pi });
		c.push_back({ "pi*Cl2(pi/3)", pi * cl2 });
		c.push_back({ "pi*G", pi * G });
		c.push_back({ "G*log2", G * l2 });
		c.push_back({ "pi*log2^2", pi * l2 * l2 });
		c.push_back({ "ImLi3((1+i)/2)", imLi3q });
		c.push_back({ "pi^2*log3", pi * pi * l3 });
		c.push_back({ "log3^3", l3 * l3 * l3 });
		c.push_back({ "Li3(1/3)", L3[3] });
		c.push_back({ "Li3(1/4)", L4[3] });
	}
	else if (w == 5)
	{
		const mpreal z3 = mpfr::zeta(mpreal(3)), pi2 = pi * pi;
		const mpreal cl4 = mpreal(9) / 8 * (s3 / 2) * Lchi3(4);
		const mpreal beta4 = e4::cvzAltOdd(4);
		const auto Lh = pll::liSeries(mpreal(1) / 2, 5);
		c.push_back({ "pi^2*zeta3", pi2 * z3 });
		c.push_back({ "zeta3*log2^2", z3 * l2 * l2 });
		c.push_back({ "pi^4*log2", pi2 * pi2 * l2 });
		c.push_back({ "pi^2*log2^3", pi2 * l2 * l2 * l2 });
		c.push_back({ "log2^5", l2 * l2 * l2 * l2 * l2 });
		c.push_back({ "pi^5", pi2 * pi2 * pi });
		c.push_back({ "sqrt3*pi^5", s3 * pi2 * pi2 * pi });
		c.push_back({ "pi*Cl4(pi/3)", pi * cl4 });
		c.push_back({ "pi^3*G", pi2 * pi * G });
		c.push_back({ "pi*beta4", pi * beta4 });
		c.push_back({ "Li5(1/2)", Lh[5] });
		c.push_back({ "Li4(1/2)*log2", Lh[4] * l2 });
	}
	return c;
}

// ======================================================================================================
// P2: zeta(3) as a zero of an exponential polynomial.
//   u = zeta(3) pi^k (k=0,-1,-2,-3). Linear PSLQ on {u^i F^j}, F = e^u or log u; trig basis {u^i cos(ju), u^i sin(ju)};
//   3-variable basis pi^a zeta3^b F^c (a+b+c<=4, F = e^zeta3). Validations: Dottie number, Omega (Omega e^Omega = 1),
//   planted roots of 3u^2 - 2u e^u + 5 = 0 and 3e^{2u} - 2u e^u - 5 = 0 (and log analogues), u = pi in the trig basis.
// env: P2_THREADS (default 10), P2_TAG (output suffix), P2_NOVAL, P2_NOMAIN, P2_PARTS (subset of "EL T3", default "ELT3").
// Output: results/zeta3_exp_polynomial_<digits>digits[_tag].txt (also echoed to stdout).
// ======================================================================================================
namespace p2
{
	typedef std::function<mpreal()> UFn; // returns u at the current default precision
	struct Job
	{
		std::string group, name;
		int n = 0;
		std::vector<std::string> labels;
		std::function<std::vector<mpreal>()> vec; // at current default precision
		bool validation = false;
		std::string expectNote;
	};
	struct Out { PslqResult::Status status = PslqResult::Status::MaxIterReached; double log10nb = 0; bool found = false, verified = false; std::string rel; double secs = 0; };

	mpreal newton(const std::function<mpreal(const mpreal&)>& f, const std::function<mpreal(const mpreal&)>& df, mpreal x)
	{
		const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() + 20);
		for (int it = 0; it < 200; ++it)
		{
			const mpreal dx = f(x) / df(x);
			x -= dx;
			if (mpfr::abs(dx) < eps) { x -= f(x) / df(x); break; }
		}
		return x;
	}
	mpreal fval(int kind, const mpreal& u) { return kind == 0 ? mpfr::exp(u) : mpfr::log(u); }

	void expPoly(Job& j, const UFn& uf, int I, int J, int kind)
	{
		j.n = (I + 1) * (J + 1);
		for (int i = 0; i <= I; ++i)
			for (int jj = 0; jj <= J; ++jj)
				j.labels.push_back("u^" + std::to_string(i) + "*" + (kind == 0 ? "e^u" : "log(u)") + "^" + std::to_string(jj));
		j.vec = [=]() {
			const mpreal u = uf(), F = fval(kind, u);
			std::vector<mpreal> v;
			mpreal ui = 1;
			for (int i = 0; i <= I; ++i)
			{
				mpreal Fj = 1;
				for (int jj = 0; jj <= J; ++jj) { v.push_back(ui * Fj); Fj *= F; }
				ui *= u;
			}
			return v;
		};
	}
	void trigPoly(Job& j, const UFn& uf, int I, int J, bool cosOnly = false)
	{
		j.n = (I + 1) * (cosOnly ? J + 1 : 2 * J + 1);
		for (int i = 0; i <= I; ++i)
		{
			j.labels.push_back("u^" + std::to_string(i) + "*1");
			for (int jj = 1; jj <= J; ++jj) { j.labels.push_back("u^" + std::to_string(i) + "*cos(" + std::to_string(jj) + "u)"); if (!cosOnly) j.labels.push_back("u^" + std::to_string(i) + "*sin(" + std::to_string(jj) + "u)"); }
		}
		j.vec = [=]() {
			const mpreal u = uf();
			std::vector<mpreal> v;
			mpreal ui = 1;
			for (int i = 0; i <= I; ++i)
			{
				v.push_back(ui);
				for (int jj = 1; jj <= J; ++jj) { v.push_back(ui * mpfr::cos(mpreal(jj) * u)); if (!cosOnly) v.push_back(ui * mpfr::sin(mpreal(jj) * u)); }
				ui *= u;
			}
			return v;
		};
	}
	Out runJob(const Job& j, int digits)
	{
		Out o;
		const auto t0 = std::chrono::steady_clock::now();
		mpreal::set_default_prec(mpfr::digits2bits(digits));
		const std::vector<mpreal> x = j.vec();
		const PslqResult r = pslq(x);
		o.status = r.status;
		o.log10nb = (double)mpfr::log10(r.normBound);
		if (r.status == PslqResult::Status::Found)
		{
			o.found = true;
			std::string s;
			int shown = 0;
			for (size_t i = 0; i < r.relation.size(); ++i)
			{
				if (r.relation[i] == 0) continue;
				if (++shown > 12) { s += " ..."; break; }
				const std::string v = r.relation[i].toString("%.0Rf");
				s += (v[0] == '-' ? " " : " +") + v + "*" + j.labels[i];
			}
			o.rel = s;
			mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
			const std::vector<mpreal> c2 = j.vec();
			mpreal v = 0;
			for (size_t i = 0; i < c2.size(); ++i) v += r.relation[i] * c2[i];
			o.verified = mpfr::abs(v) < mpfr::pow(mpreal(10), -1.6 * digits);
		}
		o.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		return o;
	}
}

void test_pslq_zeta3_exp_polynomial(int digits)
{
	using namespace p2;
	std::cout.precision(30);
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	auto envInt = [](const char* n, long d) { const char* e = std::getenv(n); return e ? std::atol(e) : d; };
	const unsigned nThreads = (unsigned)std::max(1L, envInt("P2_THREADS", 10));
	const bool noVal = envInt("P2_NOVAL", 0) != 0, noMain = envInt("P2_NOMAIN", 0) != 0;
	const std::string tag = std::getenv("P2_TAG") ? std::string("_") + std::getenv("P2_TAG") : std::string();
	const std::string parts = std::getenv("P2_PARTS") ? std::getenv("P2_PARTS") : "ELT3";
	const auto savedPrec = mpreal::get_default_prec();
	std::ofstream fout("results/zeta3_exp_polynomial_" + std::to_string(digits) + "digits" + tag + ".txt");
	std::mutex mtx;
	auto say = [&](const std::string& s) { std::lock_guard<std::mutex> lk(mtx); std::cout << s << std::endl; fout << s << std::endl; };
	say("=== zeta(3) as a zero of an exponential polynomial: digits=" + std::to_string(digits) + " threads=" + std::to_string(nThreads) + " (m2l PSLQ) parts=" + parts);

	const std::vector<std::pair<int, int>> shapesEL = { {20, 1}, {6, 4}, {4, 6}, {1, 20} };
	const std::vector<std::pair<int, int>> shapesT = { {11, 1}, {6, 2}, {3, 4}, {2, 6}, {1, 10} };
	std::vector<Job> jobs;
	auto zuf = [](int k) -> UFn { return [k]() { mpreal u = mpfr::zeta(mpreal(3)); if (k) u *= mpfr::pow(mpfr::const_pi(), mpreal(k)); return u; }; };
	if (!noMain)
	{
		for (int k = 0; k >= -3; --k)
		{
			const std::string ut = "zeta3*pi^" + std::to_string(k);
			if (parts.find('E') != std::string::npos)
				for (auto sh : shapesEL) { Job j; j.group = "EXP"; j.name = "EXP  u=" + ut + " I=" + std::to_string(sh.first) + " J=" + std::to_string(sh.second); expPoly(j, zuf(k), sh.first, sh.second, 0); jobs.push_back(j); }
			if (parts.find('L') != std::string::npos)
				for (auto sh : shapesEL) { Job j; j.group = "LOG"; j.name = "LOG  u=" + ut + " I=" + std::to_string(sh.first) + " J=" + std::to_string(sh.second); expPoly(j, zuf(k), sh.first, sh.second, 1); jobs.push_back(j); }
			if (parts.find('T') != std::string::npos)
				for (auto sh : shapesT) { Job j; j.group = "TRIG"; j.name = "TRIG u=" + ut + " I=" + std::to_string(sh.first) + " J=" + std::to_string(sh.second); trigPoly(j, zuf(k), sh.first, sh.second); jobs.push_back(j); }
		}
		if (parts.find('3') != std::string::npos)
		{
			Job j; j.group = "3VAR"; j.name = "3VAR pi^a zeta3^b (e^zeta3)^c, a+b+c<=4";
			for (int a = 0; a <= 4; ++a) for (int b = 0; a + b <= 4; ++b) for (int c = 0; a + b + c <= 4; ++c) j.labels.push_back("pi^" + std::to_string(a) + "*z3^" + std::to_string(b) + "*F^" + std::to_string(c));
			j.n = (int)j.labels.size();
			j.vec = []() {
				const mpreal pi = mpfr::const_pi(), z = mpfr::zeta(mpreal(3)), F = mpfr::exp(z);
				std::vector<mpreal> v;
				for (int a = 0; a <= 4; ++a) for (int b = 0; a + b <= 4; ++b) for (int c = 0; a + b + c <= 4; ++c) v.push_back(mpfr::pow(pi, mpreal(a)) * mpfr::pow(z, mpreal(b)) * mpfr::pow(F, mpreal(c)));
				return v;
			};
			jobs.push_back(j);
		}
	}
	// ---- validations
	if (!noVal)
	{
		auto dottie = []() { return p2::newton([](const mpreal& x) { return mpfr::cos(x) - x; }, [](const mpreal& x) { return -mpfr::sin(x) - 1; }, mpreal("0.739")); };
		auto omega = []() { return p2::newton([](const mpreal& x) { return x * mpfr::exp(x) - 1; }, [](const mpreal& x) { return mpfr::exp(x) * (x + 1); }, mpreal("0.567")); };
		auto plantA = []() { return p2::newton([](const mpreal& x) { return 3 * x * x - 2 * x * mpfr::exp(x) + 5; }, [](const mpreal& x) { return 6 * x - 2 * mpfr::exp(x) * (1 + x); }, mpreal("1.15")); };
		auto plantB = []() { return p2::newton([](const mpreal& x) { return 3 * mpfr::exp(2 * x) - 2 * x * mpfr::exp(x) - 5; }, [](const mpreal& x) { return 6 * mpfr::exp(2 * x) - 2 * mpfr::exp(x) * (1 + x); }, mpreal("0.45")); };
		auto plantLA = []() { return p2::newton([](const mpreal& x) { return 3 * x * x - 2 * x * mpfr::log(x) - 5; }, [](const mpreal& x) { return 6 * x - 2 * mpfr::log(x) - 2; }, mpreal("1.4")); };
		auto plantLB = []() { return p2::newton([](const mpreal& x) { const mpreal L = mpfr::log(x); return 3 * L * L - 2 * x * L - 5; }, [](const mpreal& x) { const mpreal L = mpfr::log(x); return 6 * L / x - 2 * L - 2; }, mpreal("0.3")); };
		for (auto sh : shapesEL)
		{
			const std::string s = " I=" + std::to_string(sh.first) + " J=" + std::to_string(sh.second);
			{ Job j; j.group = "VAL"; j.validation = true; j.name = "VAL Omega (u e^u = 1)" + s; j.expectNote = "u*e^u - 1"; expPoly(j, omega, sh.first, sh.second, 0); jobs.push_back(j); }
			if (sh.first >= 2) { Job j; j.group = "VAL"; j.validation = true; j.name = "VAL planted 3u^2-2u e^u+5=0" + s; j.expectNote = "3u^2-2u*e^u+5"; expPoly(j, plantA, sh.first, sh.second, 0); jobs.push_back(j); }
			if (sh.second >= 2) { Job j; j.group = "VAL"; j.validation = true; j.name = "VAL planted 3e^{2u}-2u e^u-5=0" + s; j.expectNote = "3F^2-2uF-5"; expPoly(j, plantB, sh.first, sh.second, 0); jobs.push_back(j); }
			if (sh.first >= 2) { Job j; j.group = "VAL"; j.validation = true; j.name = "VAL planted 3u^2-2u log u-5=0" + s; j.expectNote = "3u^2-2u*log(u)-5"; expPoly(j, plantLA, sh.first, sh.second, 1); jobs.push_back(j); }
			if (sh.second >= 2) { Job j; j.group = "VAL"; j.validation = true; j.name = "VAL planted 3log^2 u-2u log u-5=0" + s; j.expectNote = "3L^2-2uL-5"; expPoly(j, plantLB, sh.first, sh.second, 1); jobs.push_back(j); }
		}
		for (auto sh : shapesT)
		{
			const std::string s = " I=" + std::to_string(sh.first) + " J=" + std::to_string(sh.second);
			{ Job j; j.group = "VAL"; j.validation = true; j.name = "VAL Dottie (cos d = d)" + s; j.expectNote = "cos(u)-u"; trigPoly(j, dottie, sh.first, sh.second); jobs.push_back(j); }
			{ Job j; j.group = "VAL"; j.validation = true; j.name = "VAL u=pi (sin pi=0, cos pi=-1)" + s; j.expectNote = "sin(u)=0 / cos(u)+1=0"; trigPoly(j, []() { return mpfr::const_pi(); }, sh.first, sh.second); jobs.push_back(j); }
			{ Job j; j.group = "VAL"; j.validation = true; j.name = "VAL u=pi cos-only basis (cos pi=-1)" + s; j.expectNote = "cos(u)+1=0"; trigPoly(j, []() { return mpfr::const_pi(); }, sh.first, sh.second, true); jobs.push_back(j); }
		}
	}
	// largest jobs first
	std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.n > b.n; });
	say("jobs: " + std::to_string(jobs.size()) + " (n up to " + std::to_string(jobs.empty() ? 0 : jobs[0].n) + ")");
	std::vector<Out> outs(jobs.size());
	std::atomic<size_t> next{ 0 };
	std::vector<std::thread> th;
	for (unsigned t = 0; t < nThreads; ++t)
		th.emplace_back([&]() {
			for (size_t k; (k = next++) < jobs.size();)
			{
				const Job& j = jobs[k];
				const Out o = runJob(j, digits);
				outs[k] = o;
				std::ostringstream os;
				os << "[" << j.name << "] n=" << j.n << " status=" << toString(o.status) << " log10(normBound)=" << o.log10nb
					<< (o.found ? std::string(" relation:") + o.rel + (o.verified ? "  VERIFIED" : "  FAILED-VERIFICATION") : std::string()) << " [" << o.secs << " s]";
				say(os.str());
			}
		});
	for (auto& t : th) t.join();
	// ---- summary
	say("\n===== SUMMARY =====");
	int vTot = 0, vPass = 0, nHit = 0, nSpur = 0;
	std::map<std::string, double> minNb; std::map<std::string, int> cnt;
	for (size_t k = 0; k < jobs.size(); ++k)
	{
		const Job& j = jobs[k]; const Out& o = outs[k];
		if (j.validation)
		{
			++vTot;
			const bool pass = o.found && o.verified;
			if (pass) ++vPass;
			say(std::string(pass ? "PASS " : "FAIL ") + j.name + "  (expect " + j.expectNote + ")  status=" + toString(o.status) + (o.found ? " relation:" + o.rel : std::string()));
		}
		else
		{
			if (o.found) { (o.verified ? nHit : nSpur) += 1; say(std::string("HIT [") + (o.verified ? "VERIFIED" : "SPURIOUS") + "] " + j.name + " relation:" + o.rel); }
			else { if (!cnt[j.group]++ || o.log10nb < minNb[j.group]) minNb[j.group] = o.log10nb; }
		}
	}
	for (auto& kv : cnt) say("group " + kv.first + ": " + std::to_string(kv.second) + " jobs without relation, min log10(normBound) = " + std::to_string(minNb[kv.first]));
	say("VALIDATION: " + std::to_string(vPass) + "/" + std::to_string(vTot) + " PASS; real hits " + std::to_string(nHit) + ", spurious " + std::to_string(nSpur) + "; total elapsed " + std::to_string(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}

// ======================================================================================================
// P3: E-value / D-value test in the Fischler-Rivoal framework.
//   Basis {1, g, g^2, g^3, pi^2, g pi^2, zeta3, e, 1/e, E_s^+- = sum_{n>=0} (+-1)^n/(n!(n+1)^s) (s=1..4), T_j = int_1^inf e^-t log^j t dt (j=1..3)}  (g = Euler gamma).
//   T_j is computed by tanh-sinh quadrature of int_0^inf e^{-e^x} e^x x^j dx (primary, independent of the Gamma-derivative identities)
//   and cross-checked against T_j = Gamma^{(j)}(1) - (-1)^j j! E_{j+1}^- (the 2x-digit verification of found relations uses that route for T_j, to save time)  (Gamma' = -g, Gamma'' = g^2+pi^2/6, Gamma''' = -g^3 - g pi^2/2 - 2 zeta3).
//   Linear PSLQ with peeling (remove the highest-index nonzero variable of each found relation), then again without T_3.
// env: P3_NOCROSS (skip 2x-precision cross-check cost). Output: results/evalue_gamma_<digits>digits[_tag].txt (also echoed to stdout; env P3_TAG).
// ======================================================================================================
namespace p3
{
	// int_0^inf e^{-e^x} e^x x^j dx = T_j (t = e^x) by tanh-sinh on [0, X], current default precision. Returns T_1..T_3.
	std::vector<mpreal> tQuad(int digits)
	{
		const double D = digits + 20;
		const mpreal X = mpfr::log(mpreal(2.4 * D + 60));       // e^X = 2.4D + 60: tail e^{-e^X} < 10^{-D}
		const double hfac = std::getenv("P3_HFAC") ? std::atof(std::getenv("P3_HFAC")) : 0.16; // measured: the pi^2/(D ln10) step gives only ~19% of the digits (e^{-e^x} is not bounded in the full strip)
		const double hd = 9.8696044 / (D * 2.302585093) * hfac; // h = hfac * pi^2 / (D ln 10)
		const mpreal h = hd;
		const mpreal pi2 = mpfr::const_pi() / 2;
		std::vector<mpreal> T(4, mpreal(0));
		const mpreal eps = mpfr::pow(mpreal(10), -(long)D - 5);
		const mpreal half = X / 2;
		for (long k = 0;; ++k)
		{
			bool any = false;
			for (int sgn = 1; sgn >= -1; sgn -= 2)
			{
				if (k == 0 && sgn < 0) continue;
				const mpreal t = h * (long)k * sgn;
				const mpreal sh = mpfr::sinh(t), ch = mpfr::cosh(t);
				const mpreal th = pi2 * sh;
				// x = half*(1 + tanh(th)); 1/(1+e^{-2 th}) computed stably
				const mpreal ex = mpfr::exp(-2 * th);
				const mpreal x = X / (1 + ex);     // x = X (1+tanh)/2
				const mpreal chth = mpfr::cosh(th);
				const mpreal w = half * pi2 * ch / (chth * chth);
				if (w * mpfr::exp(x) < eps * 1e-3 && mpfr::abs(th) > 20) continue;
				any = true;
				const mpreal ee = mpfr::exp(x);
				const mpreal f = mpfr::exp(x - ee) * w;
				mpreal xp = x;
				for (int j = 1; j <= 3; ++j) { T[j] += f * xp; xp *= x; }
			}
			if (!any && k > 10) break;
			if (k > 4000000) break;
		}
		for (int j = 1; j <= 3; ++j) T[j] *= h;
		return T;
	}
	// Euler-gamma-derivative route: T_j = Gamma^{(j)}(1) - (-1)^j j! E^-_{j+1}
	struct Cols { std::vector<mpreal> v; std::vector<std::string> lab; mpreal Tq[4], Ta[4]; };
	Cols build(int digits, bool cross)
	{
		Cols c;
		const mpreal pi = mpfr::const_pi(), g = mpfr::const_euler(), z3 = mpfr::zeta(mpreal(3)), e = mpfr::exp(mpreal(1));
		mpreal Ep[5], Em[5];
		{
			const mpreal eps = mpfr::pow(mpreal(2), -(long)mpreal::get_default_prec() - 40);
			mpreal fact = 1;
			for (long n = 0;; ++n)
			{
				if (n > 0) fact *= n;
				const mpreal base = mpreal(1) / fact;
				mpreal p = base / (n + 1);
				for (int s = 1; s <= 4; ++s)
				{
					Ep[s] += p; Em[s] += (n % 2 ? -p : p);
					p /= (n + 1);
				}
				if (n > 10 && base < eps) break;
			}
		}
		std::vector<mpreal> Tq;
		if (cross) Tq = tQuad(digits);
		const mpreal G1 = -g, G2 = g * g + pi * pi / 6, G3 = -g * g * g - g * pi * pi / 2 - 2 * z3;
		const mpreal Gd[4] = { 0, G1, G2, G3 };
		mpreal fj = 1;
		for (int j = 1; j <= 3; ++j) { fj *= j; c.Ta[j] = Gd[j] - ((j % 2) ? -1 : 1) * fj * Em[j + 1]; }
		// cross==false (verification at 2x digits): the quadrature would be ~10x more expensive, so T_j is taken from the Gamma^{(j)}(1) route there
		for (int j = 1; j <= 3; ++j) c.Tq[j] = cross ? Tq[j] : c.Ta[j];
		c.v = { mpreal(1), g, g * g, g * g * g, pi * pi, g * pi * pi, z3, e, 1 / e };
		c.lab = { "1", "g", "g^2", "g^3", "pi^2", "g*pi^2", "zeta3", "e", "1/e" };
		for (int s = 1; s <= 4; ++s) { c.v.push_back(Ep[s]); c.lab.push_back("E+_" + std::to_string(s)); }
		for (int s = 1; s <= 4; ++s) { c.v.push_back(Em[s]); c.lab.push_back("E-_" + std::to_string(s)); }
		for (int j = 1; j <= 3; ++j) { c.v.push_back(c.Tq[j]); c.lab.push_back("T_" + std::to_string(j)); }
		return c;
	}
}

void test_pslq_evalue_gamma(int digits)
{
	using namespace p3;
	std::cout.precision(30);
	setPslqAlgorithm(PslqAlgo::Multipair2L);
	const auto tStart = std::chrono::steady_clock::now();
	auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count(); };
	const std::string tag = std::getenv("P3_TAG") ? std::string("_") + std::getenv("P3_TAG") : std::string();
	const auto savedPrec = mpreal::get_default_prec();
	std::ofstream fout("results/evalue_gamma_" + std::to_string(digits) + "digits" + tag + ".txt");
	auto say = [&](const std::string& s) { std::cout << s << std::endl; fout << s << std::endl; };
	say("=== E-value / D-value test: digits=" + std::to_string(digits) + " (m2l PSLQ)");
	auto lg = [](const mpreal& x) { return x == 0 ? std::string("-inf") : mpfr::log10(mpfr::abs(x)).toString("%.1Rf"); };

	mpreal::set_default_prec(mpfr::digits2bits(digits));
	const Cols C = build(digits, true);
	say("elapsed after columns: " + std::to_string(elapsed()) + " s; n = " + std::to_string(C.v.size()));
	say("T_j cross-check, tanh-sinh quadrature vs Gamma^{(j)}(1) - (-1)^j j! E^-_{j+1}:");
	for (int j = 1; j <= 3; ++j) say("  T_" + std::to_string(j) + " = " + C.Tq[j].toString(30) + "   log10|quad - gamma-route| = " + lg(C.Tq[j] - C.Ta[j]));
	{
		const mpreal g = mpfr::const_euler();
		say("sign convention: gamma - (E-_2 - T_1) -> log10 residual " + lg(g - (C.v[14] - C.Tq[1])) + "   [gamma = sum (-1)^n/(n!(n+1)^2) - E_1(1)]");
		say("E_1(1) = T_1 check: T_1 vs 0.21938393439552027367716377546012164903104729...: " + C.Tq[1].toString(30));
		say("trivial: E+_1 - (e-1): " + lg(C.v[9] - (C.v[7] - 1)) + "; E-_1 - (1-1/e): " + lg(C.v[13] - (1 - C.v[8])));
	}
	// index map: 0:1 1:g 2:g2 3:g3 4:pi2 5:gpi2 6:z3 7:e 8:1/e 9..12:E+_1..4 13..16:E-_1..4 17..19:T1..3
	Cols C2; bool haveC2 = false; // columns at 2x digits, computed lazily once
	auto runPeel = [&](const std::string& title, std::vector<int> idx) {
		say("\n--- " + title + " (" + std::to_string(idx.size()) + " columns) ---");
		int found = 0;
		for (;;)
		{
			std::vector<mpreal> x; std::vector<std::string> lab;
			for (int i : idx) { x.push_back(C.v[i]); lab.push_back(C.lab[i]); }
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			const auto t0 = std::chrono::steady_clock::now();
			const PslqResult r = pslq(x);
			const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
			std::ostringstream os;
			os << "n=" << x.size() << " status=" << toString(r.status) << " log10(normBound)=" << (double)mpfr::log10(r.normBound) << " [" << secs << " s]";
			if (r.status != PslqResult::Status::Found) { say(os.str() + "  -> no further relation"); break; }
			std::string s; int last = -1;
			for (size_t i = 0; i < r.relation.size(); ++i)
			{
				if (r.relation[i] == 0) continue;
				const std::string v = r.relation[i].toString("%.0Rf");
				s += (v[0] == '-' ? " " : " +") + v + "*" + lab[i]; last = (int)i;
			}
			mpreal res = 0;
			for (size_t i = 0; i < x.size(); ++i) res += r.relation[i] * x[i];
			// verification at 2*digits (columns recomputed)
			mpreal::set_default_prec(mpfr::digits2bits(2 * digits));
			if (!haveC2) { C2 = build(2 * digits, false); haveC2 = true; }
			mpreal v2 = 0;
			for (size_t i = 0; i < idx.size(); ++i) v2 += r.relation[i] * C2.v[idx[i]];
			const bool ok = mpfr::abs(v2) < mpfr::pow(mpreal(10), -1.6 * digits);
			mpreal::set_default_prec(mpfr::digits2bits(digits));
			say(os.str() + "\n  relation:" + s + (ok ? "  VERIFIED (2x digits)" : "  FAILED verification") + "; peel column " + lab[last]);
			if (!ok) break;
			++found;
			idx.erase(idx.begin() + last);
		}
		say("peeled relations: " + std::to_string(found));
		return found;
	};
	std::vector<int> all; for (int i = 0; i < 20; ++i) all.push_back(i);
	std::vector<int> noT3; for (int i = 0; i < 19; ++i) noT3.push_back(i);
	const int f1 = runPeel("full basis with peeling", all);
	const int f2 = runPeel("without T_3", noT3);
	say("\nSUMMARY: relations found: full basis " + std::to_string(f1) + " (expected >= 5: E+_1, E-_1 trivial, Gamma', Gamma'', Gamma'''), without T_3 " + std::to_string(f2) + " (expected >= 4); total elapsed " + std::to_string(elapsed()) + " s");
	mpreal::set_default_prec(savedPrec);
}
