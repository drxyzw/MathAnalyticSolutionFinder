// ladder_symbol.cpp : zeta(m) in the Q-span of single-valued polylogs L_m(x) at S-unit arguments?
// Exact Lie-symbol criterion (mod primes + CRT + rational reconstruction), then a numerical step (PSLQ on 2-vectors).
// Build:
//   g++ -O2 -std=c++17 ladder_symbol.cpp pslq.cpp -o ladder_symbol -lmpfr -lgmpxx -lgmp -pthread
// Usage:
//   ./ladder_symbol <Smax prime> <m list comma> <digits> <threads> [chain=0|1] [bound=1e15] [xsub=2,3] [S=2,3,5,11]
//   xsub: only x with numerator/denominator in <those primes>; S=: explicit prime list (overrides Smax)
//   chain=1 : run for every prefix S={2,3,5}, {2,3,5,7}, ... up to Smax.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <vector>
#include <gmpxx.h>
#include <mpreal.h>
#include "pslq.h"

using namespace std;
using mpfr::mpreal;
typedef unsigned long long u64;
typedef unsigned __int128 u128;
typedef __int128 i128;

static double nowSec() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
static double T0 = nowSec();
static int gThreads = 8;

static void parallelFor(size_t n, int nth, const function<void(size_t, int)>& f)
{
	atomic<size_t> next{ 0 };
	vector<thread> th;
	for (int t = 0; t < nth; ++t)
		th.emplace_back([&, t]() { for (size_t k; (k = next++) < n;) f(k, t); });
	for (auto& x : th) x.join();
}

// ------------------------------------------------------------------ S-unit equation
struct Sol { u64 a, b, c; };

static vector<Sol> enumSUnit(const vector<int>& pr, u64 B, int nth, u64& maxc)
{
	const int s = (int)pr.size();
	const u64 lim = 2 * B;
	vector<pair<u64, int>> sm = { { 1, 0 } };
	for (int i = 0; i < s; ++i)
	{
		const size_t n0 = sm.size();
		for (size_t k = 0; k < n0; ++k)
		{
			u64 v = sm[k].first;
			const int mk = sm[k].second | (1 << i);
			while (v <= lim / pr[i]) { v *= pr[i]; sm.push_back({ v, mk }); }
		}
	}
	const int NM = 1 << s;
	vector<vector<u64>> L(NM);
	for (auto& pv : sm) L[pv.second].push_back(pv.first);
	for (auto& v : L) sort(v.begin(), v.end());
	size_t cap = 1; while (cap < sm.size() * 4) cap <<= 1;
	vector<u64> tab(cap, 0);
	const int sh = 64 - __builtin_ctzll(cap);
	auto hf = [&](u64 v) { return (size_t)((v * 0x9E3779B97F4A7C15ULL) >> sh); };
	for (auto& pv : sm) { size_t h = hf(pv.first); while (tab[h]) h = (h + 1) & (cap - 1); tab[h] = pv.first; }
	auto has = [&](u64 v) { size_t h = hf(v); while (tab[h]) { if (tab[h] == v) return true; h = (h + 1) & (cap - 1); } return false; };
	vector<pair<int, int>> tasks;
	for (int A = 0; A < NM; ++A) for (int Bm = 0; Bm < NM; ++Bm) if ((A & Bm) == 0) tasks.push_back({ A, Bm });
	vector<vector<Sol>> loc(tasks.size());
	parallelFor(tasks.size(), nth, [&](size_t ti, int) {
		const auto& LA = L[tasks[ti].first]; const auto& LB = L[tasks[ti].second];
		for (u64 a : LA)
		{
			if (a > B) break;
			for (auto it = lower_bound(LB.begin(), LB.end(), a); it != LB.end(); ++it)
			{
				const u64 b = *it;
				if (b > B) break;
				if (has(a + b)) loc[ti].push_back({ a, b, a + b });
			}
		}
	});
	vector<Sol> out;
	for (auto& v : loc) out.insert(out.end(), v.begin(), v.end());
	sort(out.begin(), out.end(), [](const Sol& x, const Sol& y) { return x.c < y.c || (x.c == y.c && x.a < y.a); });
	maxc = out.empty() ? 0 : out.back().c;
	return out;
}

// ------------------------------------------------------------------ arguments
struct Arg
{
	int sign; u64 num, den;
	vector<int> xe, ye; // prime-exponent vectors of x and 1-x
	u64 key;
	string label;
};

static vector<int> expv(u64 n, const vector<int>& pr)
{
	vector<int> e(pr.size(), 0);
	for (size_t i = 0; i < pr.size(); ++i) while (n % pr[i] == 0) { n /= pr[i]; ++e[i]; }
	if (n != 1) { fprintf(stderr, "not smooth!\n"); exit(1); }
	return e;
}
static vector<int> esub(const vector<int>& a, const vector<int>& b) { vector<int> r(a.size()); for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] - b[i]; return r; }

static vector<Arg> makeArgs(const vector<Sol>& sols, const vector<int>& pr)
{
	map<tuple<int, u64, u64>, Arg> mp;
	auto add = [&](int sign, u64 num, u64 den, vector<int> xe, vector<int> ye, u64 key) {
		if (num == den) return;
		auto k = make_tuple(sign, num, den);
		if (mp.count(k)) return;
		Arg g; g.sign = sign; g.num = num; g.den = den; g.xe = xe; g.ye = ye; g.key = key;
		g.label = (sign < 0 ? "-" : "") + to_string(num) + "/" + to_string(den);
		mp[k] = g;
	};
	for (auto& s : sols)
	{
		auto ea = expv(s.a, pr), eb = expv(s.b, pr), ec = expv(s.c, pr);
		add(+1, s.a, s.c, esub(ea, ec), esub(eb, ec), s.c);
		add(+1, s.b, s.c, esub(eb, ec), esub(ea, ec), s.c);
		add(-1, s.a, s.b, esub(ea, eb), esub(ec, eb), s.c);
	}
	vector<Arg> v;
	for (auto& kv : mp) v.push_back(kv.second);
	sort(v.begin(), v.end(), [](const Arg& x, const Arg& y) {
		if (x.key != y.key) return x.key < y.key;
		if (x.den != y.den) return x.den < y.den;
		if (x.num != y.num) return x.num < y.num;
		return x.sign > y.sign; });
	return v;
}

// ------------------------------------------------------------------ Montgomery arithmetic (p < 2^62 odd)
struct Mont
{
	u64 p, ninv, r2, one;
	explicit Mont(u64 p_) : p(p_)
	{
		u64 inv = 1; for (int i = 0; i < 7; ++i) inv *= 2 - p * inv;
		ninv = (u64)0 - inv;
		u128 r = ((u128)1 << 64) % p; r2 = (u64)((r * r) % p);
		one = toM(1);
	}
	inline u64 redc(u128 t) const { u64 m = (u64)t * ninv; u64 u = (u64)((t + (u128)m * p) >> 64); return u >= p ? u - p : u; }
	inline u64 mul(u64 a, u64 b) const { return redc((u128)a * b); }
	inline u64 toM(u64 a) const { return redc((u128)a * r2); }
	inline u64 fromM(u64 a) const { return redc(a); }
	inline u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + p - b; }
	u64 pw(u64 a, u64 e) const { u64 r = one; while (e) { if (e & 1) r = mul(r, a); a = mul(a, a); e >>= 1; } return r; }
	u64 inv(u64 a) const { return pw(a, p - 2); }
};

static u64 mulmodP(u64 a, u64 b, u64 p) { return (u64)((u128)a * b % p); }
static u64 powmodP(u64 a, u64 e, u64 p) { u64 r = 1; a %= p; while (e) { if (e & 1) r = mulmodP(r, a, p); a = mulmodP(a, a, p); e >>= 1; } return r; }
static u64 invmodP(u64 a, u64 p) { return powmodP(a, p - 2, p); }

static vector<u64> genPrimes(int cnt, u64 start)
{
	vector<u64> v; u64 c = start | 1;
	while ((int)v.size() < cnt)
	{
		mpz_class z((unsigned long)c);
		if (mpz_probab_prime_p(z.get_mpz_t(), 30)) v.push_back(c);
		c -= 2;
	}
	return v;
}

static u64 splitmix(u64& s) { u64 z = (s += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }

// ------------------------------------------------------------------ symbol matrix (random-projected rows)
struct SymMat
{
	int N, s, m, C2;
	vector<int> w;  // N x C2
	vector<int> xv; // N x s
	SymMat(const vector<Arg>& A, int m_) : N((int)A.size()), s((int)A[0].xe.size()), m(m_)
	{
		C2 = s * (s - 1) / 2;
		w.assign((size_t)N * C2, 0); xv.assign((size_t)N * s, 0);
		for (int k = 0; k < N; ++k)
		{
			for (int i = 0; i < s; ++i) xv[(size_t)k * s + i] = A[k].xe[i];
			int c = 0;
			for (int i = 0; i < s; ++i) for (int j = i + 1; j < s; ++j) w[(size_t)k * C2 + c++] = A[k].ye[i] * A[k].xe[j] - A[k].ye[j] * A[k].xe[i];
		}
	}
	// dimension of the ambient space  wedge^2 V (x) Sym^{m-2} V
	double ambient() const
	{
		double c = 1; for (int i = 1; i <= s - 1; ++i) c = c * (m - 2 + i) / i; // C(m-2+s-1, s-1)
		return c * C2;
	}
	// extra constraint blocks: rows  gam_i * prod_{r=1..k} (l_r . x_i)   (random l), i.e. sum_i n_i gam_i x_i^alpha = 0 for all |alpha|=k
	struct Block { int k; vector<mpq_class> gam; };
	vector<Block> blocks;
	static double monCount(int k, int s) { double c = 1; for (int i = 1; i <= s - 1; ++i) c = c * (k + i) / i; return c; }
	int rowsSym(int fac) const { return (int)min<double>(N, ambient()) + 64 * fac; }
	int rowsBlock(int b, int fac) const { return (int)min<double>(N, monCount(blocks[b].k, s)) + 32 * fac; }
	vector<vector<u64>> gammaMod(u64 p) const
	{
		vector<vector<u64>> g(blocks.size(), vector<u64>(N, 0));
		for (size_t b = 0; b < blocks.size(); ++b)
			for (int i = 0; i < N; ++i)
			{
				const mpq_class& q = blocks[b].gam[i];
				if (q == 0) continue;
				u64 n = (u64)mpz_fdiv_ui(q.get_num().get_mpz_t(), p), d = (u64)mpz_fdiv_ui(q.get_den().get_mpz_t(), p);
				g[b][i] = mulmodP(n, invmodP(d, p), p);
			}
		return g;
	}
	// one random row in Montgomery form. fam = -1: symbol row (g . w_k) * prod_r (l_r . x_k); fam = b >= 0: block row
	void fillRow(const Mont& M, int fam, const vector<vector<u64>>& gp, u64 seed, u64* out) const
	{
		u64 sd = seed;
		if (fam < 0)
		{
			vector<u64> g(C2), l((size_t)(m - 2) * s);
			for (auto& v : g) v = splitmix(sd) % M.p;
			for (auto& v : l) v = splitmix(sd) % M.p;
			for (int k = 0; k < N; ++k)
			{
				i128 d = 0;
				for (int i = 0; i < C2; ++i) d += (i128)g[i] * w[(size_t)k * C2 + i];
				i128 r = d % (i128)M.p; if (r < 0) r += M.p;
				u64 prod = M.toM((u64)r);
				for (int q = 0; q < m - 2 && prod; ++q)
				{
					i128 e = 0;
					for (int i = 0; i < s; ++i) e += (i128)l[(size_t)q * s + i] * xv[(size_t)k * s + i];
					i128 rr = e % (i128)M.p; if (rr < 0) rr += M.p;
					prod = M.mul(prod, M.toM((u64)rr));
				}
				out[k] = prod;
			}
		}
		else
		{
			const int kk = blocks[fam].k;
			vector<u64> l((size_t)kk * s);
			for (auto& v : l) v = splitmix(sd) % M.p;
			for (int k = 0; k < N; ++k)
			{
				const u64 gm = gp[fam][k];
				if (!gm) { out[k] = 0; continue; }
				u64 prod = M.toM(gm);
				for (int q = 0; q < kk && prod; ++q)
				{
					i128 e = 0;
					for (int i = 0; i < s; ++i) e += (i128)l[(size_t)q * s + i] * xv[(size_t)k * s + i];
					i128 rr = e % (i128)M.p; if (rr < 0) rr += M.p;
					prod = M.mul(prod, M.toM((u64)rr));
				}
				out[k] = prod;
			}
		}
	}
	// check that sum_k q_k * column_k vanishes under nfresh fresh random rows of each family (q mod p, plain residues)
	bool kills(u64 p, const vector<u64>& q, int nfresh, bool useBlocks = true) const
	{
		Mont M(p);
		vector<u64> row(N);
		auto gp = gammaMod(p);
		for (int fam = -1; fam < (useBlocks ? (int)blocks.size() : 0); ++fam)
			for (int t = 0; t < nfresh; ++t)
			{
				fillRow(M, fam, gp, 0xABCDEF12345ULL + 7919ULL * t + 1000003ULL * (fam + 2), row.data());
				u64 acc = 0;
				for (int k = 0; k < N; ++k) if (q[k]) acc = (u64)(((u128)acc + (u128)M.fromM(row[k]) * q[k]) % p);
				if (acc) return false;
			}
		return true;
	}
};

// ------------------------------------------------------------------ RREF mod p
struct KerMod
{
	bool ok = false;
	int rank = 0;
	vector<int> piv, fre;
	vector<u64> B; // r*d, plain residues, B[i*d+j] = coefficient of pivot i in the kernel vector of free column j
};

static KerMod kernelModP(const SymMat& S, u64 p, int fac)
{
	const int N = S.N;
	Mont M(p);
	auto gp = S.gammaMod(p);
	int R = S.rowsSym(fac); for (size_t b = 0; b < S.blocks.size(); ++b) R += S.rowsBlock((int)b, fac);
	vector<u64> A((size_t)R * N);
	{
		int t0 = 0;
		for (int t = 0; t < S.rowsSym(fac); ++t, ++t0) S.fillRow(M, -1, gp, (p << 1) ^ (0x1234567ULL * (t0 + 1)), &A[(size_t)t0 * N]);
		for (size_t b = 0; b < S.blocks.size(); ++b)
			for (int t = 0; t < S.rowsBlock((int)b, fac); ++t, ++t0) S.fillRow(M, (int)b, gp, (p << 1) ^ (0x7654321ULL * (t0 + 1)), &A[(size_t)t0 * N]);
	}
	KerMod K;
	int rk = 0;
	vector<char> isPiv(N, 0);
	for (int c = 0; c < N && rk < R; ++c)
	{
		int pr = -1;
		for (int i = rk; i < R; ++i) if (A[(size_t)i * N + c]) { pr = i; break; }
		if (pr < 0) continue;
		if (pr != rk) swap_ranges(&A[(size_t)pr * N], &A[(size_t)pr * N] + N, &A[(size_t)rk * N]);
		u64* P = &A[(size_t)rk * N];
		const u64 iv = M.inv(P[c]);
		for (int j = c; j < N; ++j) P[j] = M.mul(P[j], iv);
		for (int i = 0; i < R; ++i)
		{
			if (i == rk) continue;
			u64* Q = &A[(size_t)i * N];
			const u64 f = Q[c];
			if (!f) continue;
			for (int j = c + 1; j < N; ++j) Q[j] = M.sub(Q[j], M.mul(f, P[j]));
			Q[c] = 0;
		}
		K.piv.push_back(c); isPiv[c] = 1; ++rk;
	}
	K.rank = rk;
	for (int c = 0; c < N; ++c) if (!isPiv[c]) K.fre.push_back(c);
	const int d = (int)K.fre.size();
	K.B.assign((size_t)rk * d, 0);
	for (int i = 0; i < rk; ++i)
		for (int j = 0; j < d; ++j)
		{
			u64 v = M.fromM(A[(size_t)i * N + K.fre[j]]);
			K.B[(size_t)i * d + j] = v ? p - v : 0;
		}
	K.ok = true;
	return K;
}

// rational reconstruction of a mod M
static bool ratrec(const mpz_class& a, const mpz_class& M, const mpz_class& bound, mpz_class& n, mpz_class& d)
{
	mpz_class r0 = M, r1 = a, t0 = 0, t1 = 1;
	while (r1 > bound) { mpz_class q = r0 / r1, r2 = r0 - q * r1, t2 = t0 - q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
	if (t1 == 0) return false;
	if (abs(t1) > bound) return false;
	n = r1; d = t1;
	if (d < 0) { d = -d; n = -n; }
	mpz_class g; mpz_gcd(g.get_mpz_t(), n.get_mpz_t(), d.get_mpz_t());
	return g == 1;
}

struct ExactKernel
{
	bool ok = false;
	int rank = 0, dim = 0, primesUsed = 0;
	vector<int> piv, fre;
	vector<mpq_class> B; // r*d
	string msg;
};

// kernel basis exactly (RREF in the given column order), via several primes + CRT + rational reconstruction
static ExactKernel kernelExact(const SymMat& S, int threads, int fac)
{
	const int N = S.N;
	int R = 1 << 30;
	vector<u64> primes = genPrimes(64, (1ULL << 62) - 1);
	vector<KerMod> kers;
	ExactKernel E;
	int nextPrime = 0;
	for (int attempt = 0; attempt < 8; ++attempt)
	{
		int batch = attempt == 0 ? min(max(threads, 3), 6) : max(threads, 3);
		if (nextPrime + batch > (int)primes.size()) break;
		vector<KerMod> nk(batch);
		parallelFor(batch, min(threads, batch), [&](size_t i, int) { nk[i] = kernelModP(S, primes[nextPrime + i], fac); });
		nextPrime += batch;
		for (auto& k : nk) kers.push_back(move(k));
		// consistency of pivot structure; row-insufficiency check
		const KerMod& ref = kers[0];
		vector<int> good;
		for (size_t i = 0; i < kers.size(); ++i) if (kers[i].piv == ref.piv) good.push_back((int)i);
		if (good.size() < 2) continue;
		const int r = ref.rank, d = (int)ref.fre.size();
		E.rank = r; E.dim = d; E.piv = ref.piv; E.fre = ref.fre;
		if (d == 0 || r == 0) { E.ok = true; return E; }
		const size_t cnt = (size_t)r * d;
		for (size_t kk = 1; kk + 1 <= good.size(); ++kk)
		{
			// try kk primes, verify with prime kk+1
			vector<u64> pp(kk);
			mpz_class Mod = 1;
			for (size_t i = 0; i < kk; ++i) pp[i] = primes[good[i]];
			Mod = 1; for (size_t i = 0; i < kk; ++i) Mod *= (unsigned long)pp[i];
			vector<mpz_class> coef(kk);
			for (size_t i = 0; i < kk; ++i)
			{
				mpz_class Mi = Mod / (unsigned long)pp[i];
				mpz_class mi = Mi % (unsigned long)pp[i];
				u64 inv = invmodP(mi.get_ui(), pp[i]);
				coef[i] = Mi * (unsigned long)inv;
			}
			mpz_class bound; mpz_class half = Mod / 2; mpz_sqrt(bound.get_mpz_t(), half.get_mpz_t());
			const u64 pv = primes[good[kk]];
			E.B.assign(cnt, mpq_class(0));
			atomic<bool> fail{ false };
			parallelFor(threads * 8, threads, [&](size_t chunk, int) {
				size_t lo = cnt * chunk / (threads * 8), hi = cnt * (chunk + 1) / (threads * 8);
				mpz_class x, n, dd;
				for (size_t idx = lo; idx < hi && !fail; ++idx)
				{
					bool allzero = true; x = 0;
					for (size_t i = 0; i < kk; ++i) { u64 v = kers[good[i]].B[idx]; if (v) { allzero = false; x += coef[i] * (unsigned long)v; } }
					const u64 vv = kers[good[kk]].B[idx];
					if (allzero) { if (vv) fail = true; continue; }
					x %= Mod;
					if (!ratrec(x, Mod, bound, n, dd)) { fail = true; break; }
					// verify against prime kk
					u64 nm = (u64)mpz_fdiv_ui(n.get_mpz_t(), pv), dm = (u64)mpz_fdiv_ui(dd.get_mpz_t(), pv);
					if (mulmodP(nm, invmodP(dm, pv), pv) != vv) { fail = true; break; }
					E.B[idx] = mpq_class(n, dd);
				}
			});
			if (!fail) { E.ok = true; E.primesUsed = (int)kk; return E; }
		}
	}
	E.msg = "rational reconstruction failed (heights too large?)";
	return E;
}

// ------------------------------------------------------------------ numerics: Li_n, Zagier L_m
struct NumCtx
{
	int digits, prec, M;
	vector<mpreal> zeta; // zeta[n], n=2..M+1 (index n)
	vector<mpreal> u;    // u[j] = (-1)^j 2 zeta(2j) / (2pi)^(2j), j=1..J
	vector<mpreal> zc;   // Zagier coefficients 2^k B_k / k!
	mpreal log2;
	int J;
};

static void initCtx(NumCtx& C, int digits, int M)
{
	C.digits = digits; C.M = M;
	C.prec = (int)mpfr::digits2bits(digits + 30);
	mpreal::set_default_prec(C.prec);
	C.zeta.assign(M + 3, mpreal(0));
	for (int n = 2; n <= M + 2; ++n) mpfr_zeta_ui(C.zeta[n].mpfr_ptr(), n, MPFR_RNDN);
	C.J = (int)(0.8 * digits + 80);
	C.u.assign(C.J + 1, mpreal(0));
	mpreal twopi = 2 * mpfr::const_pi();
	mpreal p2 = twopi * twopi, pw = 1;
	for (int j = 1; j <= C.J; ++j)
	{
		pw /= p2;
		mpreal z; mpfr_zeta_ui(z.mpfr_ptr(), 2 * j, MPFR_RNDN);
		C.u[j] = (j % 2 ? -2 : 2) * z * pw;
	}
	C.log2 = mpfr::log(mpreal(2));
	// Bernoulli numbers
	vector<mpq_class> Bn(M + 1);
	for (int n = 0; n <= M; ++n)
	{
		if (n == 0) { Bn[0] = 1; continue; }
		mpq_class s = 0; mpz_class bin = 1; // C(n+1,k)
		for (int k = 0; k < n; ++k)
		{
			if (k > 0) { bin = bin * (n + 2 - k) / k; }
			else bin = 1;
			s += mpq_class(bin) * Bn[k];
		}
		Bn[n] = -s / (n + 1);
	}
	C.zc.assign(M + 1, mpreal(0));
	mpz_class fac = 1;
	for (int k = 0; k <= M; ++k)
	{
		if (k > 0) fac *= k;
		mpq_class c = mpq_class(mpz_class(1) << k) * Bn[k] / fac;
		mpfr_set_z(C.zc[k].mpfr_ptr(), c.get_num().get_mpz_t(), MPFR_RNDN);
		mpfr_div_z(C.zc[k].mpfr_ptr(), C.zc[k].mpfr_ptr(), c.get_den().get_mpz_t(), MPFR_RNDN);
	}
}

// direct power series, signed real |x|<1; Li[1..M]
static void liDirect(const NumCtx& C, const mpreal& x, int M, vector<mpreal>& Li)
{
	Li.assign(M + 1, mpreal(0));
	const mpreal eps = mpfr::pow(mpreal(2), -(long)C.prec - 20);
	mpreal xk = 1;
	for (long n = 1;; ++n)
	{
		xk *= x;
		mpreal t = xk / n;
		Li[1] += t;
		if (mpfr::abs(t) < eps) break;
		for (int j = 2; j <= M; ++j) { t /= n; Li[j] += t; }
	}
}

// Li_n(sign * e^{-t}), n=1..M, t small (t < ~0.7)
static void liNearOne(const NumCtx& C, const mpreal& t, int sign, int M, vector<mpreal>& Li)
{
	Li.assign(M + 1, mpreal(0));
	const mpreal eps = mpfr::pow(mpreal(2), -(long)C.prec - 20);
	const mpreal mt = -t;
	// a[k] = (-t)^k / k!, k=0..M+2
	vector<mpreal> a(M + 3);
	a[0] = 1; for (int k = 1; k < M + 3; ++k) a[k] = a[k - 1] * mt / k;
	const mpreal logt = mpfr::log(t);
	vector<mpreal> H(M + 1, mpreal(0)); // harmonic
	for (int n = 1; n <= M; ++n) H[n] = H[n - 1] + mpreal(1) / n;
	for (int n = 1; n <= M; ++n)
	{
		mpreal S = 0;
		if (sign > 0)
		{
			for (int k = 0; k <= n - 2; ++k) S += C.zeta[n - k] * a[k];
			S += a[n - 1] * (H[n - 1] - logt);
			S += mpreal(-1) / 2 * a[n];
		}
		else
		{
			// -sum eta(n-k) a[k]
			for (int k = 0; k <= n - 1; ++k)
			{
				const int e = n - k;
				mpreal eta = (e == 1) ? C.log2 : (1 - mpfr::pow(mpreal(2), 1 - e)) * C.zeta[e];
				S += eta * a[k];
			}
			S += a[n] / 2;
		}
		Li[n] = S;
	}
	// k = n + s, s = 2j-1 odd: term_n = u_j * s!/(n+s)! * (-t)^{n+s}  [ * (1-2^{1+s}) and overall -1 for negative ]
	vector<mpreal> ratio(M + 1); // s!/(n+s)! (-t)^{n+s} for n=1..M, built from n=0: (-t)^s
	mpreal tpow = mt; // (-t)^s, s=1
	for (int j = 1; j <= C.J; ++j)
	{
		const int s = 2 * j - 1;
		// f_n = s!/(n+s)! * (-t)^{n+s}
		mpreal f = tpow; // n=0: (-t)^s
		mpreal maxterm = 0;
		for (int n = 1; n <= M; ++n)
		{
			f = f * mt / (s + n);
			mpreal term = C.u[j] * f;
			if (sign < 0) term *= (1 - mpfr::pow(mpreal(2), s + 1));
			Li[n] += term;
			if (n == 1) maxterm = mpfr::abs(term);
		}
		if (maxterm < eps && j > 3) break;
		if (j == C.J) { fprintf(stderr, "liNearOne: J exhausted\n"); }
		tpow *= t * t; // (-t)^{s+2}
	}
	if (sign < 0) for (int n = 1; n <= M; ++n) Li[n] = -Li[n];
}

static mpreal zagier(const NumCtx& C, int m, const mpreal& logabs, const vector<mpreal>& Li)
{
	mpreal sum = 0, Lk = 1;
	for (int k = 0; k < m; ++k)
	{
		if (k > 0) Lk *= logabs;
		if (k == 0 || k == 1 || k % 2 == 0) sum += C.zc[k] * Lk * Li[m - k];
	}
	return sum;
}

// L_m(x), x = sign*num/den, all m in list (odd), method auto
static void evalL(const NumCtx& C, int sign, u64 num, u64 den, const vector<int>& ms, vector<mpreal>& out, bool forceDirect = false)
{
	mpz_class zn((unsigned long)num), zd((unsigned long)den);
	mpreal x; { mpreal a, b; mpfr_set_z(a.mpfr_ptr(), zn.get_mpz_t(), MPFR_RNDN); mpfr_set_z(b.mpfr_ptr(), zd.get_mpz_t(), MPFR_RNDN); x = a / b; }
	mpreal logabs;
	vector<mpreal> Li;
	int M = *max_element(ms.begin(), ms.end());
	if (!forceDirect && 2 * num > den)
	{
		mpreal dl; { mpz_class dz = zd - zn; mpreal a, b; mpfr_set_z(a.mpfr_ptr(), dz.get_mpz_t(), MPFR_RNDN); mpfr_set_z(b.mpfr_ptr(), zd.get_mpz_t(), MPFR_RNDN); dl = a / b; }
		mpreal t = -mpfr::log1p(-dl);
		logabs = -t;
		liNearOne(C, t, sign, M, Li);
	}
	else
	{
		mpreal sx = sign > 0 ? x : -x;
		logabs = mpfr::log(x);
		liDirect(C, sx, M, Li);
	}
	out.clear();
	for (int m : ms) out.push_back(zagier(C, m, logabs, Li));
}

static string fmt(const mpreal& x, int d = 8) { char buf[128]; mpfr_snprintf(buf, sizeof buf, "%.*Re", d, x.mpfr_srcptr()); return buf; }

static mpz_class toZ(const mpreal& x) { mpz_class z; mpfr_get_z(z.get_mpz_t(), x.mpfr_srcptr(), MPFR_RNDN); return z; }

// ------------------------------------------------------------------ helpers for output
static string rstr(const mpq_class& q) { return q.get_den() == 1 ? q.get_num().get_str() : q.get_num().get_str() + "/" + q.get_den().get_str(); }

static string primesStr(const vector<int>& pr) { string s = "{"; for (size_t i = 0; i < pr.size(); ++i) s += (i ? "," : "") + to_string(pr[i]); return s + "}"; }

// ------------------------------------------------------------------ selftest of the evaluator
static bool selfTest()
{
	NumCtx C; initCtx(C, 120, 15);
	vector<int> ms = { 3, 5, 7, 9, 11, 13, 15 };
	struct P { int sg; u64 n, d; };
	vector<P> pts = { { 1, 3, 5 }, { 1, 9, 10 }, { 1, 97, 100 }, { -1, 3, 5 }, { -1, 9, 10 }, { -1, 99, 100 }, { 1, 1, 2 }, { -1, 1, 2 }, { 1, 501, 1000 }, { -1, 501, 1000 } };
	bool ok = true; double worst = -1e9;
	for (auto& p : pts)
	{
		vector<mpreal> a, b;
		evalL(C, p.sg, p.n, p.d, ms, a, false);
		evalL(C, p.sg, p.n, p.d, ms, b, true);
		for (size_t i = 0; i < ms.size(); ++i)
		{
			mpreal diff = mpfr::abs(a[i] - b[i]);
			double e = diff == 0 ? -999 : (double)mpfr::log10(diff);
			worst = max(worst, e);
			if (e > -100) ok = false;
		}
	}
	mpreal lz;
	{ vector<mpreal> v; evalL(C, 1, 1, 2, { 3 }, v); lz = v[0] - mpreal(7) / 8 * C.zeta[3]; }
	printf("selftest: near-1 expansion vs direct series: worst log10|diff| = %.1f (need < -100) => %s\n", worst, ok ? "PASS" : "FAIL");
	double e2 = lz == 0 ? -999 : (double)mpfr::log10(mpfr::abs(lz));
	printf("selftest: L_3(1/2) - 7/8 zeta(3): log10|.| = %.1f => %s\n", e2, e2 < -110 ? "PASS" : "FAIL");
	return ok && e2 < -110;
}

// ------------------------------------------------------------------ main experiment for one S
struct Cfg { int digits; int threads; };

static vector<int> gXsub; // primes allowed in x (empty = all of S)
static void runS(const vector<int>& pr, const vector<int>& ms, const Cfg& cfg, u64 Bound)
{
	const double tS = nowSec();
	printf("\n################################################################\n");
	printf("S = %s\n", primesStr(pr).c_str());
	u64 maxc;
	auto sols = enumSUnit(pr, Bound, cfg.threads, maxc);
	printf("S-unit solutions a+b=c (a<=b, coprime, a,b<=%.2e): %zu ; largest c = %llu (bound 2*%.1e) ; elapsed %.1f s\n", (double)Bound, sols.size(), maxc, (double)Bound, nowSec() - tS);
	auto args = makeArgs(sols, pr);
	if (!gXsub.empty())
	{
		vector<Arg> kept;
		for (auto& a : args)
		{
			bool ok = true;
			for (size_t i = 0; i < pr.size(); ++i) if (a.xe[i] != 0 && find(gXsub.begin(), gXsub.end(), pr[i]) == gXsub.end()) ok = false;
			if (ok) kept.push_back(a);
		}
		printf("xsub restriction %s: %zu of %zu arguments kept\n", primesStr(gXsub).c_str(), kept.size(), args.size());
		args = kept;
	}
	const int N = (int)args.size();
	printf("arguments |x|<1 (x in {a/c,b/c,-a/b}, |x|=1 dropped, duplicates removed): %d\n", N);
	if (N == 0) return;
	{
		// largest few
		printf("most complex arguments:");
		for (int i = max(0, N - 6); i < N; ++i) printf(" %s", args[i].label.c_str());
		printf("\n");
	}
	const int digits = cfg.digits;
	const int maxM = *max_element(ms.begin(), ms.end());
	NumCtx C; initCtx(C, digits, maxM);
	// numerics: L_m(x_i)
	vector<int> ws; for (int w = 3; w <= maxM; w += 2) ws.push_back(w);
	vector<vector<mpq_class>> gammaStore(ws.size());
	vector<vector<mpreal>> Lv(ws.size(), vector<mpreal>(N));
	{
		double t1 = nowSec();
		parallelFor(N, cfg.threads, [&](size_t i, int) {
			static thread_local bool init = false;
			if (!init) { mpreal::set_default_prec(C.prec); init = true; }
			vector<mpreal> o; evalL(C, args[i].sign, args[i].num, args[i].den, ws, o);
			for (size_t k = 0; k < ws.size(); ++k) Lv[k][i] = o[k];
		});
		printf("L_m values computed (%d digits), elapsed %.1f s\n", digits, nowSec() - t1);
	}
	mpreal::set_default_prec(C.prec);
	for (size_t mi = 0; mi < ws.size(); ++mi)
	{
		const int m = ws[mi];
		const bool report = find(ms.begin(), ms.end(), m) != ms.end();
		const double tm = nowSec();
		printf("\n##### S=%s, m=%d%s\n", primesStr(pr).c_str(), m, report ? "" : " (auxiliary: needed for the lower-weight zeta(w) constraints of higher m)");
		SymMat SM(args, m);
		for (size_t j = 0; j < mi; ++j) { SymMat::Block bl; bl.k = m - ws[j]; bl.gam = gammaStore[j]; SM.blocks.push_back(bl); }
		printf("symbol space dim = %.0f, columns = %d, zeta(w)-constraint blocks = %zu\n", SM.ambient(), N, SM.blocks.size());
		ExactKernel E;
		{
			const u64 PV = (1ULL << 61) - 1;
			for (int fac = 1; fac <= 4; fac *= 2)
			{
				E = kernelExact(SM, cfg.threads, fac);
				if (!E.ok) break;
				// verify basis vectors with fresh rows
				bool good = true;
				const int dd = E.dim, rr0 = E.rank;
				for (int t = 0; t < min(dd, 10) && good; ++t)
				{
					int f = dd <= 10 ? t : (int)((long long)t * (dd - 1) / 9);
					vector<u64> q(N, 0);
					auto red = [&](const mpq_class& x) -> u64 { u64 n = (u64)mpz_fdiv_ui(x.get_num().get_mpz_t(), PV), dn = (u64)mpz_fdiv_ui(x.get_den().get_mpz_t(), PV); return mulmodP(n, invmodP(dn, PV), PV); };
					q[E.fre[f]] = 1;
					for (int i = 0; i < rr0; ++i) if (E.B[(size_t)i * dd + f] != 0) q[E.piv[i]] = red(E.B[(size_t)i * dd + f]);
					if (!SM.kills(PV, q, 12)) good = false;
				}
				if (good) break;
				printf("  (kernel verification with fresh rows failed at row factor %d; retrying with more rows)\n", fac);
				E.ok = false; E.msg = "verification failed";
			}
		}
		if (!E.ok) { printf("kernel computation FAILED: %s\n", E.msg.c_str()); continue; }
		const int r = E.rank, d = E.dim;
		printf("rank = %d, dim K_m = %d (primes used for CRT: %d), kernel elapsed %.1f s\n", r, d, E.primesUsed, nowSec() - tm);
		// doubling relations in kernel
		{
			map<tuple<int, u64, u64>, int> idx;
			for (int i = 0; i < N; ++i) idx[make_tuple(args[i].sign, args[i].num, args[i].den)] = i;
			int nd = 0, nin = 0;
			const u64 P0 = (1ULL << 61) - 1;
			for (int i = 0; i < N; ++i)
			{
				if (args[i].sign < 0) continue;
				auto j = idx.find(make_tuple(-1, args[i].num, args[i].den));
				auto k = idx.find(make_tuple(1, args[i].num * args[i].num, args[i].den * args[i].den));
				if (j == idx.end() || k == idx.end()) continue;
				++nd;
				vector<u64> q(N, 0);
				u64 c = powmodP(2, m - 1, P0);
				q[i] = c; q[j->second] = c; q[k->second] = P0 - 1;
				if (SM.kills(P0, q, 6)) ++nin;
			}
			printf("doubling relations L(x)+L(-x)=2^(1-m)L(x^2) available: %d, in symbol kernel: %d  => dim K minus doublings = %d (N=%d)\n", nd, nin, d - nin, N);
		}
		if (d == 0) { printf("kernel is trivial: zeta(%d) in span: NO\n", m); gammaStore[mi].assign(N, mpq_class(0)); continue; }
		// numerics: v_f and c_f
		vector<int> piv = E.piv, fre = E.fre;
		const mpreal zm = C.zeta[m];
		vector<mpq_class> cf(d);
		vector<char> cstat(d, 0); // 0 = c rational found (maybe 0), 1 = exceptional
		vector<mpreal> vf(d);
		atomic<int> nexc{ 0 };
		const mpreal zeroTol = mpfr::pow(mpreal(10), -(long)(0.85 * digits));
		parallelFor(d, cfg.threads, [&](size_t f, int) {
			static thread_local bool init = false;
			if (!init) { mpreal::set_default_prec(C.prec); init = true; }
			mpreal v = Lv[mi][fre[f]];
			for (int i = 0; i < r; ++i)
			{
				const mpq_class& b = E.B[(size_t)i * d + f];
				if (b == 0) continue;
				mpreal t = Lv[mi][piv[i]];
				mpfr_mul_z(t.mpfr_ptr(), t.mpfr_ptr(), b.get_num().get_mpz_t(), MPFR_RNDN);
				mpfr_div_z(t.mpfr_ptr(), t.mpfr_ptr(), b.get_den().get_mpz_t(), MPFR_RNDN);
				v += t;
			}
			vf[f] = v;
			if (mpfr::abs(v) < zeroTol) { cf[f] = 0; return; }
			// ratio v/zeta rational?  continued fraction first, PSLQ (v, zeta) as fallback
			bool done = false;
			{
				mpreal rho = v / zm, x = rho;
				mpz_class p0 = 0, q0 = 1, p1 = 1, q1 = 0;
				const mpreal tol = mpfr::pow(mpreal(10), -(long)(0.8 * digits));
				mpz_class qmax; mpz_ui_pow_ui(qmax.get_mpz_t(), 10, (unsigned long)(0.3 * digits));
				for (int it = 0; it < 4000 && !done; ++it)
				{
					mpreal fl = mpfr::floor(x); mpz_class a = toZ(fl);
					mpz_class p2 = a * p1 + p0, q2 = a * q1 + q0;
					p0 = p1; q0 = q1; p1 = p2; q1 = q2;
					if (q1 > qmax) break;
					mpreal pq; mpfr_set_z(pq.mpfr_ptr(), p1.get_mpz_t(), MPFR_RNDN); { mpreal qq; mpfr_set_z(qq.mpfr_ptr(), q1.get_mpz_t(), MPFR_RNDN); pq /= qq; }
					if (mpfr::abs(rho - pq) < tol) { cf[f] = mpq_class(p1, q1); cf[f].canonicalize(); done = true; break; }
					mpreal fr = x - fl; if (fr == 0) break; x = 1 / fr;
				}
			}
			if (!done)
			{
				PslqResult R = pslq(vector<mpreal>{ v, zm }, mpreal(0), 100000);
				if (R.status == PslqResult::Status::Found && R.relation[0] != 0)
				{
					mpz_class a0 = toZ(R.relation[0]), a1 = toZ(R.relation[1]);
					cf[f] = mpq_class(-a1, a0); cf[f].canonicalize(); done = true;
				}
			}
			if (!done) { cstat[f] = 1; ++nexc; }
		});
		int nzeta = 0, nzero = 0;
		for (int f = 0; f < d; ++f) { if (cstat[f]) continue; if (cf[f] != 0) ++nzeta; else ++nzero; }
		printf("numerics (%d digits): kernel vectors with value = c*zeta(%d), c != 0: %d ; value 0: %d ; NOT in Q*zeta(%d) (exceptions): %d\n", digits, m, nzeta, nzero, m, (int)nexc);
		gammaStore[mi].assign(N, mpq_class(0));
		for (int f = 0; f < d; ++f) if (!cstat[f]) gammaStore[mi][fre[f]] = cf[f];
		if (!report) { printf("auxiliary weight done, elapsed %.1f s\n", nowSec() - tm); continue; }
		if (nexc > 0)
		{
			int shown = 0;
			for (int f = 0; f < d && shown < 3; ++f) if (cstat[f])
			{
				++shown;
				printf("  exception: kernel vector for free column %s, v = %s\n", args[fre[f]].label.c_str(), fmt(vf[f], 12).c_str());
				// diagnostics: (v, zeta(m), zeta(k)*log-monomials)
				vector<mpreal> basis = { vf[f], zm };
				vector<string> names = { "v", "zeta" + to_string(m) };
				const int s = (int)pr.size();
				vector<mpreal> lg(s); for (int i = 0; i < s; ++i) lg[i] = mpfr::log(mpreal(pr[i]));
				for (int k = 3; k <= m - 2; k += 2)
				{
					int dg = m - k;
					vector<int> cur;
					function<void(int, int)> rec = [&](int start, int left) {
						if (left == 0) {
							mpreal pr_ = C.zeta[k]; string nm = "z" + to_string(k);
							for (int q : cur) { pr_ *= lg[q]; nm += "*log" + to_string(pr[q]); }
							basis.push_back(pr_); names.push_back(nm); return; }
						for (int q = start; q < s; ++q) { cur.push_back(q); rec(q, left - 1); cur.pop_back(); }
					};
					if (basis.size() < 60) rec(0, dg);
				}
				PslqResult R = pslq(basis, mpreal(0), 200000);
				printf("  diagnostic PSLQ over (v, zeta, zeta(k)*log monomials) [%zu elements]: %s, normBound ~ %s\n", basis.size(), toString(R.status), fmt(R.normBound, 3).c_str());
				if (R.status == PslqResult::Status::Found)
				{
					printf("   relation:");
					for (size_t q = 0; q < basis.size(); ++q) if (R.relation[q] != 0) printf(" %+s*%s", toZ(R.relation[q]).get_str().c_str(), names[q].c_str());
					printf("\n");
				}
			}
		}
		if (nzeta == 0)
		{
			printf("RESULT S=%s m=%d: dim K=%d, zeta-directions = 0 => zeta(%d) in Q-span of L_%d(S-unit args): NO (within symbol-kernel; %d exceptions)\n", primesStr(pr).c_str(), m, d, m, m, (int)nexc);
			continue;
		}
		// ---- simplest formula
		const u64 P0 = (1ULL << 61) - 1;
		auto reduceMod = [&](const mpq_class& q) -> u64 {
			u64 n = (u64)mpz_fdiv_ui(q.get_num().get_mpz_t(), P0), dd = (u64)mpz_fdiv_ui(q.get_den().get_mpz_t(), P0);
			return mulmodP(n, invmodP(dd, P0), P0);
		};
		vector<u64> Bm((size_t)r * d);
		for (size_t i = 0; i < Bm.size(); ++i) Bm[i] = E.B[i] == 0 ? 0 : reduceMod(E.B[i]);
		vector<u64> cm(d, 0);
		for (int f = 0; f < d; ++f) if (!cstat[f] && cf[f] != 0) cm[f] = reduceMod(cf[f]);
		vector<int> freIdx(N, -1), pivIdx(N, -1);
		for (int f = 0; f < d; ++f) freIdx[fre[f]] = f;
		for (int i = 0; i < r; ++i) pivIdx[piv[i]] = i;
		auto zetaPossible = [&](const vector<char>& inT) -> bool {
			vector<int> Fp; for (int f = 0; f < d; ++f) if (inT[fre[f]]) Fp.push_back(f);
			const int nc = (int)Fp.size();
			vector<vector<u64>> ech; vector<int> epc;
			auto reduceRow = [&](vector<u64>& row) -> int {
				for (size_t e = 0; e < ech.size(); ++e)
				{
					u64 f = row[epc[e]]; if (!f) continue;
					for (int j = 0; j < nc; ++j) row[j] = (u64)((row[j] + (u128)(P0 - f) * ech[e][j]) % P0);
				}
				for (int j = 0; j < nc; ++j) if (row[j]) return j;
				return -1;
			};
			for (int i = 0; i < r; ++i)
			{
				if (inT[piv[i]]) continue;
				vector<u64> row(nc);
				bool nz = false;
				for (int j = 0; j < nc; ++j) { row[j] = Bm[(size_t)i * d + Fp[j]]; nz |= row[j] != 0; }
				if (!nz) continue;
				int pc = reduceRow(row);
				if (pc < 0) continue;
				u64 iv = invmodP(row[pc], P0);
				for (int j = 0; j < nc; ++j) row[j] = mulmodP(row[j], iv, P0);
				ech.push_back(row); epc.push_back(pc);
			}
			vector<u64> crow(nc);
			for (int j = 0; j < nc; ++j) crow[j] = cm[Fp[j]];
			return reduceRow(crow) >= 0;
		};
		// candidates: free columns with c != 0, smallest support
		vector<pair<int, int>> cand;
		for (int f = 0; f < d; ++f) if (!cstat[f] && cf[f] != 0)
		{
			int sup = 1; for (int i = 0; i < r; ++i) if (E.B[(size_t)i * d + f] != 0) ++sup;
			cand.push_back({ sup, f });
		}
		sort(cand.begin(), cand.end());
		vector<char> bestT; int bestSize = 1 << 30;
		auto greedy = [&](vector<char> inT, const vector<int>& order) {
			bool changed = true;
			while (changed)
			{
				changed = false;
				for (int j : order) if (inT[j])
				{
					inT[j] = 0;
					if (zetaPossible(inT)) changed = true; else inT[j] = 1;
				}
			}
			int sz = 0; for (int j = 0; j < N; ++j) sz += inT[j];
			if (sz < bestSize) { bestSize = sz; bestT = inT; }
		};
		vector<int> ordDec(N), ordInc(N);
		for (int j = 0; j < N; ++j) { ordDec[j] = N - 1 - j; ordInc[j] = j; }
		for (size_t ci = 0; ci < cand.size() && ci < 6; ++ci)
		{
			const int f = cand[ci].second;
			vector<char> inT(N, 0); inT[fre[f]] = 1;
			for (int i = 0; i < r; ++i) if (E.B[(size_t)i * d + f] != 0) inT[piv[i]] = 1;
			greedy(inT, ordDec);
		}
		// starts from the full argument set (different removal orders), if affordable
		if ((double)r * d * d * N < 4e9)
		{
			vector<char> full(N, 1);
			greedy(full, ordDec); greedy(full, ordInc);
			mt19937 rng(12345);
			for (int rep_ = 0; rep_ < 4; ++rep_) { vector<int> o = ordInc; shuffle(o.begin(), o.end(), rng); greedy(full, o); }
		}
		// exact solve on bestT
		vector<int> Fp; for (int f = 0; f < d; ++f) if (bestT[fre[f]]) Fp.push_back(f);
		const int nc = (int)Fp.size();
		vector<vector<mpq_class>> rows;
		for (int i = 0; i < r; ++i)
		{
			if (bestT[piv[i]]) continue;
			vector<mpq_class> row(nc + 1, mpq_class(0)); bool nz = false;
			for (int j = 0; j < nc; ++j) { row[j] = E.B[(size_t)i * d + Fp[j]]; if (row[j] != 0) nz = true; }
			if (nz) rows.push_back(row);
		}
		{ vector<mpq_class> row(nc + 1); for (int j = 0; j < nc; ++j) row[j] = cf[Fp[j]]; row[nc] = 1; rows.push_back(row); }
		// Gaussian elimination (exact)
		vector<int> pcol; int rr = 0;
		for (int c = 0; c < nc && rr < (int)rows.size(); ++c)
		{
			int pr_ = -1; for (int i = rr; i < (int)rows.size(); ++i) if (rows[i][c] != 0) { pr_ = i; break; }
			if (pr_ < 0) continue;
			swap(rows[pr_], rows[rr]);
			mpq_class iv = 1 / rows[rr][c];
			for (int j = c; j <= nc; ++j) rows[rr][j] *= iv;
			for (int i = 0; i < (int)rows.size(); ++i) if (i != rr && rows[i][c] != 0)
			{
				mpq_class f = rows[i][c];
				for (int j = c; j <= nc; ++j) rows[i][j] -= f * rows[rr][j];
			}
			pcol.push_back(c); ++rr;
		}
		bool consistent = true;
		for (int i = rr; i < (int)rows.size(); ++i) if (rows[i][nc] != 0) consistent = false;
		if (!consistent) { printf("internal error: exact solve inconsistent\n"); continue; }
		vector<mpq_class> a(nc, mpq_class(0));
		for (int i = 0; i < rr; ++i) a[pcol[i]] = rows[i][nc];
		vector<mpq_class> q(N, mpq_class(0));
		for (int j = 0; j < nc; ++j) q[fre[Fp[j]]] = a[j];
		for (int i = 0; i < r; ++i)
		{
			mpq_class s = 0;
			for (int j = 0; j < nc; ++j) if (a[j] != 0) s += E.B[(size_t)i * d + Fp[j]] * a[j];
			q[piv[i]] = s;
		}
		// integer form
		mpz_class lcmD = 1;
		for (auto& x : q) { mpz_class dd = x.get_den(); mpz_lcm(lcmD.get_mpz_t(), lcmD.get_mpz_t(), dd.get_mpz_t()); }
		vector<mpz_class> nq(N); int nterms = 0;
		for (int i = 0; i < N; ++i) { mpq_class t = q[i] * lcmD; nq[i] = t.get_num(); if (nq[i] != 0) ++nterms; }
		mpz_class g = lcmD; for (auto& x : nq) if (x != 0) mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), x.get_mpz_t());
		// relation: lcmD*zeta - sum nq_i L(x_i) = 0 ; divide by gcd
		mpz_class zc_ = lcmD / g;
		for (auto& x : nq) x /= g;
		printf("zeta-direction exists. simplest formula found has %d L-terms (support of minimal-support search: %d args)\n", nterms, bestSize);
		string line = "  " + string(zc_ >= 0 ? "+" : "") + zc_.get_str() + "*z" + to_string(m);
		for (int i = 0; i < N; ++i) if (nq[i] != 0) line += " " + string(nq[i] > 0 ? "-" : "+") + mpz_class(abs(nq[i])).get_str() + "*L" + to_string(m) + "(" + args[i].label + ")";
		printf("%s = 0\n", line.c_str());
		// verify at high precision
		{
			const int vd = 2000;
			static NumCtx CV; static bool cvInit = false;
			if (!cvInit) { initCtx(CV, vd, 15); cvInit = true; }
			mpreal::set_default_prec(CV.prec);
			mpreal acc = zc_.get_ui() == 0 && zc_ != 0 ? mpreal(0) : mpreal(0);
			{ mpreal zz; mpfr_set_z(zz.mpfr_ptr(), zc_.get_mpz_t(), MPFR_RNDN); acc = zz * CV.zeta[m]; }
			for (int i = 0; i < N; ++i) if (nq[i] != 0)
			{
				vector<mpreal> o; evalL(CV, args[i].sign, args[i].num, args[i].den, { m }, o);
				mpreal t; mpfr_set_z(t.mpfr_ptr(), nq[i].get_mpz_t(), MPFR_RNDN);
				acc -= t * o[0];
			}
			double lr = acc == 0 ? -9999 : (double)mpfr::log10(mpfr::abs(acc));
			// symbol-level check
			vector<u64> qm(N, 0);
			for (int i = 0; i < N; ++i) if (nq[i] != 0) { u64 v = (u64)mpz_fdiv_ui(nq[i].get_mpz_t(), P0); qm[i] = v; }
			bool symok = SM.kills(P0, qm, 8);
			printf("  verification at %d digits: log10|residual| = %.1f => %s ; symbol of the L-part vanishes: %s\n", vd, lr, lr < -1900 ? "PASS" : "FAIL", symok ? "yes" : "NO");
			mpreal::set_default_prec(C.prec);
		}
		printf("RESULT S=%s m=%d: dim K=%d, zeta-directions = 1 (c != 0 on %d of %d basis vectors) => zeta(%d) in Q-span of L_%d(S-unit args): YES, %d exceptions\n", primesStr(pr).c_str(), m, d, nzeta, d, m, m, (int)nexc);
		printf("elapsed m=%d: %.1f s\n", m, nowSec() - tm);
	}
	printf("\nelapsed S=%s total: %.1f s (since start %.1f s)\n", primesStr(pr).c_str(), nowSec() - tS, nowSec() - T0);
}

int main(int argc, char** argv)
{
	setvbuf(stdout, nullptr, _IOLBF, 0);
	if (argc < 5) { fprintf(stderr, "usage: %s <Smax prime> <m list> <digits> <threads> [chain] [bound]\n", argv[0]); return 1; }
	const int Smax = atoi(argv[1]);
	vector<int> ms;
	{ string s = argv[2]; size_t p = 0; while (p < s.size()) { size_t q = s.find(',', p); if (q == string::npos) q = s.size(); ms.push_back(atoi(s.substr(p, q - p).c_str())); p = q + 1; } }
	Cfg cfg; cfg.digits = atoi(argv[3]); cfg.threads = min(atoi(argv[4]), 8);
	int chain = 0; u64 Bound = 1000000000000000ULL; vector<int> Slist;
	auto parseList = [](const string& t) { vector<int> v; size_t p = 0; while (p < t.size()) { size_t q = t.find(',', p); if (q == string::npos) q = t.size(); v.push_back(atoi(t.substr(p, q - p).c_str())); p = q + 1; } return v; };
	{
		int pos = 0;
		for (int i = 5; i < argc; ++i)
		{
			string a = argv[i];
			if (a.rfind("xsub=", 0) == 0) gXsub = parseList(a.substr(5));
			else if (a.rfind("S=", 0) == 0) Slist = parseList(a.substr(2));
			else { if (pos == 0) chain = atoi(a.c_str()); else if (pos == 1) Bound = (u64)atof(a.c_str()); ++pos; }
		}
	}
	for (int m : ms) if (m < 3 || m % 2 == 0 || m > 15) { fprintf(stderr, "m must be odd in 3..15\n"); return 1; }
	mpreal::set_default_prec(mpfr::digits2bits(cfg.digits + 30));
	printf("ladder_symbol: Smax=%d digits=%d threads=%d chain=%d bound=%.1e\n", Smax, cfg.digits, cfg.threads, chain, (double)Bound);
	if (!selfTest()) { printf("SELFTEST FAILED\n"); return 2; }
	vector<int> allp; for (int p = 2; p <= Smax; ++p) { bool pr = true; for (int q = 2; q * q <= p; ++q) if (p % q == 0) pr = false; if (pr) allp.push_back(p); }
	if (!Slist.empty()) runS(Slist, ms, cfg, Bound);
	else if (chain)
	{
		for (size_t k = 3; k <= allp.size(); ++k) runS(vector<int>(allp.begin(), allp.begin() + k), ms, cfg, Bound);
	}
	else runS(allp, ms, cfg, Bound);
	printf("\nTOTAL elapsed %.1f s\n", nowSec() - T0);
	return 0;
}
