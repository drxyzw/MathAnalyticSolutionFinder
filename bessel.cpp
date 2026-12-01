#include "bessel.h"
#include <cmath>
#include <thread>
#include <atomic>
#include <chrono>
#include <algorithm>
#include <stdexcept>

namespace bessel
{
	namespace
	{
		struct Mp
		{
			mpfr_t x;
			Mp(mpfr_prec_t p) { mpfr_init2(x, p); mpfr_set_ui(x, 0, MPFR_RNDN); }
			~Mp() { mpfr_clear(x); }
			Mp(const Mp&) = delete;
			Mp& operator=(const Mp&) = delete;
		};

		mpfr_prec_t bitsOf(int digits) { return (mpfr_prec_t)std::ceil(digits * 3.3219280948873623) + 8; }

		// out precision = precision of I0/K0 (already init'ed). gam: Euler gamma at precision >= wp.
		void i0k0Raw(mpfr_t I0, mpfr_t K0, mpfr_srcptr t, int digits, mpfr_srcptr gam)
		{
			const double td = std::fabs(mpfr_get_d(t, MPFR_RNDN));
			const mpfr_prec_t wp = bitsOf(digits + 30) + (mpfr_prec_t)(2.8854 * td) + 64;
			mpfr_t q, term, H, I, Ks, tmp, hk;
			mpfr_inits2(wp, q, term, H, I, Ks, tmp, hk, (mpfr_ptr)0);
			mpfr_set(q, t, MPFR_RNDN);
			mpfr_mul(q, q, q, MPFR_RNDN);
			mpfr_div_2ui(q, q, 2, MPFR_RNDN);
			mpfr_set_ui(term, 1, MPFR_RNDN);
			mpfr_set_ui(I, 1, MPFR_RNDN);
			mpfr_set_ui(H, 0, MPFR_RNDN);
			mpfr_set_ui(Ks, 0, MPFR_RNDN);
			for (unsigned long k = 1;; ++k)
			{
				mpfr_mul(term, term, q, MPFR_RNDN);
				mpfr_div_ui(term, term, k, MPFR_RNDN);
				mpfr_div_ui(term, term, k, MPFR_RNDN);
				mpfr_set_ui(hk, 1, MPFR_RNDN);
				mpfr_div_ui(hk, hk, k, MPFR_RNDN);
				mpfr_add(H, H, hk, MPFR_RNDN);
				mpfr_add(I, I, term, MPFR_RNDN);
				mpfr_mul(tmp, term, H, MPFR_RNDN);
				mpfr_add(Ks, Ks, tmp, MPFR_RNDN);
				if (mpfr_zero_p(tmp) || mpfr_get_exp(tmp) < -(mpfr_exp_t)wp) break;
			}
			// K0 = -(ln(t/2)+gamma) I + Ks
			mpfr_set(tmp, t, MPFR_RNDN);
			mpfr_div_2ui(tmp, tmp, 1, MPFR_RNDN);
			mpfr_log(tmp, tmp, MPFR_RNDN);
			mpfr_add(tmp, tmp, gam, MPFR_RNDN);
			mpfr_mul(tmp, tmp, I, MPFR_RNDN);
			mpfr_sub(tmp, Ks, tmp, MPFR_RNDN);
			mpfr_set(I0, I, MPFR_RNDN);
			mpfr_set(K0, tmp, MPFR_RNDN);
			mpfr_clears(q, term, H, I, Ks, tmp, hk, (mpfr_ptr)0);
		}
	}

	void I0K0(mpreal& i0, mpreal& k0, const mpreal& t, int digits)
	{
		const double td = std::fabs(mpfr_get_d(t.mpfr_srcptr(), MPFR_RNDN));
		const mpfr_prec_t wp = bitsOf(digits + 30) + (mpfr_prec_t)(2.8854 * td) + 64;
		Mp g(wp);
		mpfr_const_euler(g.x, MPFR_RNDN);
		const mpfr_prec_t ob = bitsOf(digits);
		Mp a(ob), b(ob);
		i0k0Raw(a.x, b.x, t.mpfr_srcptr(), digits, g.x);
		i0 = mpreal(0, ob); mpfr_set(i0.mpfr_ptr(), a.x, MPFR_RNDN);
		k0 = mpreal(0, ob); mpfr_set(k0.mpfr_ptr(), b.x, MPFR_RNDN);
	}

	MomentTable computeMoments(int digits, const std::vector<Request>& reqs, int threads, double stepFactor)
	{
		const auto t0 = std::chrono::steady_clock::now();
		MomentTable T;
		T.digits = digits;
		int S = (int)std::ceil(stepFactor * (digits + 20));
		if (S % 2) ++S;
		T.stepsPerUnit = S;
		const int accDigits = digits + 30;
		const mpfr_prec_t accBits = bitsOf(accDigits);
		const mpfr_prec_t nodeBits = accBits + 32;

		int amax = 0, bmax = 0, cmaxAll = 1;
		std::vector<int> off(reqs.size() + 1, 0);
		for (size_t r = 0; r < reqs.size(); ++r)
		{
			amax = std::max(amax, reqs[r].a); bmax = std::max(bmax, reqs[r].b); cmaxAll = std::max(cmaxAll, reqs[r].cmax);
			off[r + 1] = off[r] + (reqs[r].cmax + 1) / 2;
		}
		const int nAcc = off[reqs.size()];
		const int jmax = (cmaxAll + 1) / 2; // number of odd powers
		const double LN10 = 2.302585092994046;

		// node range via log-domain bounds
		const double target = -(digits + 25) * LN10;
		auto bound = [&](double x) {
			const double lt = x - std::exp(-x);
			const double t = std::exp(std::min(lt, 700.0));
			double e = std::log1p(std::exp(-x));
			if (lt < 0) return 2 * lt + e + bmax * std::log(std::fabs(lt) + 5.0);
			return -2 * t + (cmaxAll + 1) * lt + e;
		};
		int kLo = 0, kHi = 0;
		while (bound((double)(kLo - 1) / S) > target) --kLo;
		while (bound((double)(kHi + 1) / S) > target) ++kHi;
		kLo -= 2; kHi += 2;
		const long nNodes = (long)kHi - kLo + 1;
		T.nodes = nNodes;

		// max wp for gamma: largest t
		const double xmax = (double)kHi / S;
		const double tmaxd = std::exp(xmax - std::exp(-xmax));
		const mpfr_prec_t gamBits = bitsOf(accDigits) + (mpfr_prec_t)(2.8854 * tmaxd) + 128;
		Mp gam(gamBits);
		mpfr_const_euler(gam.x, MPFR_RNDN);

		struct Local { std::vector<Mp*> acc[2]; ~Local() { for (int p = 0; p < 2; ++p) for (auto m : acc[p]) delete m; } };
		std::vector<Local*> locals;
		std::atomic<long> next(0);
		const long chunk = 2;
		auto worker = [&](Local* L) {
			for (int p = 0; p < 2; ++p) for (int i = 0; i < nAcc; ++i) L->acc[p].push_back(new Mp(accBits));
			mpfr_t x, y, ex, t, t2, w, i0, k0, tmp, P;
			mpfr_inits2(nodeBits, x, y, ex, t, t2, w, (mpfr_ptr)0);
			mpfr_inits2(accBits, i0, k0, tmp, P, (mpfr_ptr)0);
			std::vector<Mp*> cw, Ip, Kp;
			for (int j = 0; j < jmax; ++j) cw.push_back(new Mp(accBits));
			for (int a = 0; a <= amax; ++a) Ip.push_back(new Mp(accBits));
			for (int b = 0; b <= bmax; ++b) Kp.push_back(new Mp(accBits));
			while (true)
			{
				long idx = next.fetch_add(chunk);
				if (idx >= nNodes) break;
				for (long ii = idx; ii < std::min(nNodes, idx + chunk); ++ii)
				{
					const long k = (long)kHi - ii; // descending: expensive (large t) first
					const int par = (int)(((k % 2) + 2) % 2);
					mpfr_set_si(x, (long)k, MPFR_RNDN);
					mpfr_div_ui(x, x, (unsigned long)S, MPFR_RNDN);
					mpfr_neg(ex, x, MPFR_RNDN);
					mpfr_exp(ex, ex, MPFR_RNDN);       // e^{-x}
					mpfr_sub(y, x, ex, MPFR_RNDN);
					mpfr_exp(t, y, MPFR_RNDN);          // t
					mpfr_add_ui(w, ex, 1, MPFR_RNDN);
					mpfr_mul(w, w, t, MPFR_RNDN);       // dt/dx = t(1+e^{-x})
					mpfr_mul(t2, t, t, MPFR_RNDN);
					i0k0Raw(i0, k0, t, accDigits, gam.x);
					// weights w * t^(2j+1)
					mpfr_mul(cw[0]->x, w, t, MPFR_RNDN);
					for (int j = 1; j < jmax; ++j) mpfr_mul(cw[j]->x, cw[j - 1]->x, t2, MPFR_RNDN);
					mpfr_set_ui(Ip[0]->x, 1, MPFR_RNDN);
					for (int a = 1; a <= amax; ++a) mpfr_mul(Ip[a]->x, Ip[a - 1]->x, i0, MPFR_RNDN);
					mpfr_set_ui(Kp[0]->x, 1, MPFR_RNDN);
					for (int b = 1; b <= bmax; ++b) mpfr_mul(Kp[b]->x, Kp[b - 1]->x, k0, MPFR_RNDN);
					for (size_t r = 0; r < reqs.size(); ++r)
					{
						mpfr_mul(P, Ip[reqs[r].a]->x, Kp[reqs[r].b]->x, MPFR_RNDN);
						const int nj = (reqs[r].cmax + 1) / 2;
						for (int j = 0; j < nj; ++j)
						{
							mpfr_mul(tmp, P, cw[j]->x, MPFR_RNDN);
							mpfr_add(L->acc[par][off[r] + j]->x, L->acc[par][off[r] + j]->x, tmp, MPFR_RNDN);
						}
					}
				}
			}
			for (auto p : cw) delete p;
			for (auto p : Ip) delete p;
			for (auto p : Kp) delete p;
			mpfr_clears(x, y, ex, t, t2, w, i0, k0, tmp, P, (mpfr_ptr)0);
		};
		const int nth = std::max(1, std::min(threads, 10));
		std::vector<std::thread> th;
		for (int i = 0; i < nth; ++i) locals.push_back(new Local());
		for (int i = 0; i < nth; ++i) th.emplace_back(worker, locals[i]);
		for (auto& x : th) x.join();

		T.agreeDigits = 1e9;
		const mpfr_prec_t outBits = bitsOf(digits);
		mpfr_t se, so, fine, coarse, d;
		mpfr_inits2(accBits, se, so, fine, coarse, d, (mpfr_ptr)0);
		for (size_t r = 0; r < reqs.size(); ++r)
			for (int j = 0; j < (reqs[r].cmax + 1) / 2; ++j)
			{
				mpfr_set_ui(se, 0, MPFR_RNDN); mpfr_set_ui(so, 0, MPFR_RNDN);
				for (auto* L : locals) { mpfr_add(se, se, L->acc[0][off[r] + j]->x, MPFR_RNDN); mpfr_add(so, so, L->acc[1][off[r] + j]->x, MPFR_RNDN); }
				mpfr_add(fine, se, so, MPFR_RNDN);
				mpfr_div_ui(fine, fine, (unsigned long)S, MPFR_RNDN);
				mpfr_mul_2ui(coarse, se, 1, MPFR_RNDN);
				mpfr_div_ui(coarse, coarse, (unsigned long)S, MPFR_RNDN);
				mpfr_sub(d, fine, coarse, MPFR_RNDN);
				double ag = 1e9;
				if (!mpfr_zero_p(d))
				{
					mpfr_div(d, d, fine, MPFR_RNDN);
					ag = -(double)mpfr_get_exp(d) * 0.30103;
				}
				T.agreeDigits = std::min(T.agreeDigits, ag);
				mpreal val(0, outBits);
				mpfr_set(val.mpfr_ptr(), fine, MPFR_RNDN);
				T.v[{reqs[r].a, reqs[r].b, 2 * j + 1}] = val;
			}
		mpfr_clears(se, so, fine, coarse, d, (mpfr_ptr)0);
		for (auto* L : locals) delete L;
		T.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		return T;
	}
}
