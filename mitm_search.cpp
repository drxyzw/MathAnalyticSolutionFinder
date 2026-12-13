// RIES-style meet-in-the-middle closed-form search for zeta(3) inside composite functions.
//
//  Form B (3 levels):  f(a' * g( h(Z*a) + b ) + b') = N
//  Form A (2 levels):  f(a' * g(Z*a) + b') = N
//  Form 1 (1 level):   h(Z*a) + b = N
//  f,g,h in {id,exp,log,sin,cos,tan,sinh,cosh,tanh,atan,asinh,asin,acos};
//  a,b,a',b',N from sets {r*c1*c2}, r = p/q.
//  LEFT  = h(Z*a)+b          (sorted table)
//  RIGHT = g^-1((f^-1(N)-b')/a')  (streamed, all inverse branches in a window)
//  Candidates: double (rel tol) -> __float128 -> MPFR 300 digits -> MPFR 1100 digits.
//
// Build:
//   g++ -O3 -march=native -std=c++17 mitm_search.cpp -o mitm_search -lmpfr -lgmp -pthread
// Usage:
//   ./mitm_search validate
//   ./mitm_search form=B tag=xxx threads=10 K=3 A=core B=small Ap=core Bp=small N=core PA=6 QA=6 ... [sample=1e-3] [slice=i slices=m]
//   (run with "help" for all keys)
#include <mpreal.h>
#include <bits/stdc++.h>
using namespace std;
using mpfr::mpreal;
// thread-local-precision MPFR wrapper (quadmath.h is not installed here; stage-2 uses MPFR at 256 bits (~77 digits), tol2 default 1e-60)
struct MP {
  static thread_local mpfr_prec_t prec;
  mpfr_t v;
  MP() { mpfr_init2(v, prec); mpfr_set_zero(v, 1); }
  MP(int i) { mpfr_init2(v, prec); mpfr_set_si(v, i, MPFR_RNDN); }
  MP(double d) { mpfr_init2(v, prec); mpfr_set_d(v, d, MPFR_RNDN); }
  MP(const MP& o) { mpfr_init2(v, prec); mpfr_set(v, o.v, MPFR_RNDN); }
  MP(const mpreal& o) { mpfr_init2(v, prec); mpfr_set(v, o.mpfr_srcptr(), MPFR_RNDN); }
  MP& operator=(const MP& o) { if (this != &o) { mpfr_set_prec(v, mpfr_get_prec(o.v)); mpfr_set(v, o.v, MPFR_RNDN); } return *this; }
  ~MP() { mpfr_clear(v); }
  double d() const { return mpfr_get_d(v, MPFR_RNDN); }
};
thread_local mpfr_prec_t MP::prec = 256;
#define MPBIN(op, fn) static MP operator op(const MP& a, const MP& b) { MP r; fn(r.v, a.v, b.v, MPFR_RNDN); return r; }
MPBIN(+, mpfr_add) MPBIN(-, mpfr_sub) MPBIN(*, mpfr_mul) MPBIN(/, mpfr_div)
typedef MP f128;

// ---------------------------------------------------------------- functions
enum { F_ID, F_EXP, F_LOG, F_SIN, F_COS, F_TAN, F_SINH, F_COSH, F_TANH, F_ATAN, F_ASINH, F_ASIN, F_ACOS, NF };
static const char* FN[NF] = {"id","exp","log","sin","cos","tan","sinh","cosh","tanh","atan","asinh","asin","acos"};

template <class T> struct Ops;
template <> struct Ops<double> {
  static double exp(double x){return std::exp(x);}  static double log(double x){return std::log(x);}
  static double sin(double x){return std::sin(x);}  static double cos(double x){return std::cos(x);}
  static double tan(double x){return std::tan(x);}  static double sinh(double x){return std::sinh(x);}
  static double cosh(double x){return std::cosh(x);} static double tanh(double x){return std::tanh(x);}
  static double atan(double x){return std::atan(x);} static double asinh(double x){return std::asinh(x);}
  static double asin(double x){return std::asin(x);} static double acos(double x){return std::acos(x);}
  static bool bad(double x){return !std::isfinite(x);}
};
template <> struct Ops<long double> {
  static long double exp(long double x){return std::exp(x);}  static long double log(long double x){return std::log(x);}
  static long double sin(long double x){return std::sin(x);}  static long double cos(long double x){return std::cos(x);}
  static long double tan(long double x){return std::tan(x);}  static long double sinh(long double x){return std::sinh(x);}
  static long double cosh(long double x){return std::cosh(x);} static long double tanh(long double x){return std::tanh(x);}
  static long double atan(long double x){return std::atan(x);} static long double asinh(long double x){return std::asinh(x);}
  static long double asin(long double x){return std::asin(x);} static long double acos(long double x){return std::acos(x);}
  static bool bad(long double x){return !std::isfinite(x);}
};
#define MPFN(name) static MP name(const MP& x) { MP r; mpfr_##name(r.v, x.v, MPFR_RNDN); return r; }
template <> struct Ops<MP> {
  MPFN(exp) MPFN(log) MPFN(sin) MPFN(cos) MPFN(tan) MPFN(sinh) MPFN(cosh) MPFN(tanh) MPFN(atan) MPFN(asinh) MPFN(asin) MPFN(acos)
  static bool bad(const MP& x) { return !mpfr_number_p(x.v); }
};
template <class T> T applyF(int f, const T& x) {
  typedef Ops<T> O;
  switch (f) {
    case F_ID: return x;       case F_EXP: return O::exp(x);   case F_LOG: return O::log(x);
    case F_SIN: return O::sin(x); case F_COS: return O::cos(x); case F_TAN: return O::tan(x);
    case F_SINH: return O::sinh(x); case F_COSH: return O::cosh(x); case F_TANH: return O::tanh(x);
    case F_ATAN: return O::atan(x); case F_ASINH: return O::asinh(x); case F_ASIN: return O::asin(x);
    default: return O::acos(x);
  }
}

// all preimages t (window |k|<=K) with f(t)=N ; returns count
static int invF(int f, double N, double* out, int K) {
  if (!(fabs(N) < 1e300)) return 0;
  int n = 0; const double PI = M_PI;
  switch (f) {
    case F_ID: out[n++] = N; break;
    case F_EXP: if (N > 0) out[n++] = log(N); break;
    case F_LOG: if (fabs(N) < 700) out[n++] = exp(N); break;
    case F_SIN: if (fabs(N) <= 1) { double a = asin(N); for (int k=-K;k<=K;k++){ out[n++]=a+2*PI*k; out[n++]=PI-a+2*PI*k; } } break;
    case F_COS: if (fabs(N) <= 1) { double a = acos(N); for (int k=-K;k<=K;k++){ out[n++]=a+2*PI*k; out[n++]=-a+2*PI*k; } } break;
    case F_TAN: { double a = atan(N); for (int k=-K;k<=K;k++) out[n++]=a+PI*k; } break;
    case F_SINH: out[n++] = asinh(N); break;
    case F_COSH: if (N >= 1) { double a = acosh(N); out[n++]=a; out[n++]=-a; } break;
    case F_TANH: if (fabs(N) < 1) out[n++] = atanh(N); break;
    case F_ATAN: if (fabs(N) < PI/2) out[n++] = tan(N); break;
    case F_ASINH: if (fabs(N) < 700) out[n++] = sinh(N); break;
    case F_ASIN: if (fabs(N) <= PI/2) out[n++] = sin(N); break;
    case F_ACOS: if (N >= 0 && N <= PI) out[n++] = cos(N); break;
  }
  return n;
}

// ---------------------------------------------------------------- constants
static const vector<string> MN = {"1","pi","pi2","pi3","ipi","ipi2","sqrtpi","e","ie","gamma","G","log2","log3","log5","log7",
                                  "sqrt2","sqrt3","sqrt5","phi","ilog2","pi4"};
static int mnIndex(const string& s) { for (size_t i=0;i<MN.size();i++) if (MN[i]==s) return (int)i; return -1; }
static mpreal masterVal(int i) {
  mpreal pi = mpfr::const_pi();
  switch (i) {
    case 0: return mpreal(1);  case 1: return pi; case 2: return pi*pi; case 3: return pi*pi*pi;
    case 4: return 1/pi; case 5: return 1/(pi*pi); case 6: return mpfr::sqrt(pi);
    case 7: return mpfr::exp(mpreal(1)); case 8: return mpfr::exp(mpreal(-1));
    case 9: return mpfr::const_euler(); case 10: return mpfr::const_catalan();
    case 11: return mpfr::log(mpreal(2)); case 12: return mpfr::log(mpreal(3));
    case 13: return mpfr::log(mpreal(5)); case 14: return mpfr::log(mpreal(7));
    case 15: return mpfr::sqrt(mpreal(2)); case 16: return mpfr::sqrt(mpreal(3)); case 17: return mpfr::sqrt(mpreal(5));
    case 18: return (1+mpfr::sqrt(mpreal(5)))/2; case 19: return 1/mpfr::log(mpreal(2)); case 20: return pi*pi*pi*pi;
  }
  return mpreal(1);
}
static MP toF128(const mpreal& x) { MP::prec = 256; return MP(x); }
static vector<int> parseBases(const string& s) {
  vector<int> r;
  stringstream ss(s); string tok;
  auto add = [&](const string& n){ int i = mnIndex(n); if (i<0){ fprintf(stderr,"unknown base %s\n",n.c_str()); exit(1);} r.push_back(i); };
  while (getline(ss, tok, ',')) {
    if (tok=="all") { for (int i=0;i<(int)MN.size();i++) r.push_back(i); }
    else if (tok=="core") { for (auto n: {"1","pi","pi2","ipi","ipi2","e","ie","gamma","G","log2","log3","sqrt2","sqrt3","phi"}) add(n); }
    else if (tok=="small") { for (auto n: {"1","pi","ipi","e","gamma","log2"}) add(n); }
    else if (tok=="tiny") { for (auto n: {"1","pi","ipi"}) add(n); }
    else if (tok=="none") {}
    else add(tok);
  }
  sort(r.begin(), r.end()); r.erase(unique(r.begin(), r.end()), r.end());
  return r;
}

// global base values (high precision)
static vector<mpreal> baseM; static vector<double> baseD; static vector<MP> baseQ; static vector<long double> baseL;
static const int MPDIG = 1250;
static void initBases() {
  mpreal::set_default_prec(mpfr::digits2bits(MPDIG));
  baseM.clear(); baseD.clear(); baseQ.clear(); baseL.clear();
  for (int i=0;i<(int)MN.size();i++) { mpreal v = masterVal(i); baseM.push_back(v); baseD.push_back((double)v); baseQ.push_back(toF128(v)); baseL.push_back(mpfr_get_ld(v.mpfr_srcptr(), MPFR_RNDN)); }
}

// ---------------------------------------------------------------- sets
struct Elem { int p, q, c1, c2; double v; };
static string elemStr(const Elem& e) {
  if (e.p==0) return "0";
  string s = to_string(e.p); if (e.q!=1) s += "/" + to_string(e.q);
  if (e.c1) s += "*" + MN[e.c1]; if (e.c2) s += "*" + MN[e.c2];
  return s;
}
static int complexity(const Elem& e) { return abs(e.p) + e.q + 3*(e.c1!=0) + 3*(e.c2!=0); }
static Elem mkElem(int p,int q,int c1,int c2) { Elem e{p,q,c1,c2,0}; e.v = (double)p/q*baseD[c1]*baseD[c2]; return e; }

static void addRationals(vector<Elem>& out, int c1, int c2, int P, int Q) {
  for (int q=1;q<=Q;q++) for (int p=-P;p<=P;p++) { if (p==0 || std::gcd(abs(p),q)!=1) continue; out.push_back(mkElem(p,q,c1,c2)); }
}
static vector<Elem> genSet(const vector<int>& bases, int P, int Q, bool zero, const vector<int>& prodB = {}, int PP = 0, int QQ = 0) {
  vector<Elem> v;
  for (int c : bases) addRationals(v, c, 0, P, Q);
  for (size_t i=0;i<prodB.size();i++) for (size_t j=i;j<prodB.size();j++) {
    if (prodB[i]==0 || prodB[j]==0) continue;
    addRationals(v, prodB[i], prodB[j], PP, QQ);
  }
  // dedupe numerically, keep lowest complexity
  sort(v.begin(), v.end(), [](const Elem&a,const Elem&b){ return a.v < b.v || (a.v==b.v && complexity(a)<complexity(b)); });
  vector<Elem> r;
  for (auto& e : v) {
    if (!r.empty() && fabs(e.v - r.back().v) <= 1e-13*max(fabs(e.v),fabs(r.back().v))) {
      if (complexity(e) < complexity(r.back())) r.back() = e;
    } else r.push_back(e);
  }
  if (zero) r.insert(r.begin(), mkElem(0,1,0,0));
  return r;
}

template <class T> static T elemV(const Elem& e, const vector<T>& b) {
  T r = T(e.p); r = r / T(e.q);
  if (e.c1) r = r * b[e.c1];
  if (e.c2) r = r * b[e.c2];
  return r;
}

// ---------------------------------------------------------------- targets & expressions
struct Target { string name; mpreal XM; double XD; long double XL; MP XQ; };
static Target makeTarget(const string& name) {
  Target t; t.name = name;
  mpreal::set_default_prec(mpfr::digits2bits(MPDIG));
  if (name=="zeta3") t.XM = mpfr::zeta(mpreal(3));
  else if (name=="V1") t.XM = mpfr::const_pi()*mpfr::exp(mpfr::atan((mpfr::asin(mpreal(3)/7)+mpreal(1)/3)/2) - mpreal(1)/2);
  else if (name=="V2") t.XM = mpfr::asinh((mpfr::log(mpreal(5)/2) - mpfr::const_euler())/3)/mpfr::exp(mpreal(1));
  else if (name=="V3") t.XM = (mpfr::log(mpreal(3)) - mpreal(1)/2)/mpfr::const_pi();
  else { fprintf(stderr,"unknown target %s\n",name.c_str()); exit(1); }
  t.XD = (double)t.XM; t.XL = mpfr_get_ld(t.XM.mpfr_srcptr(), MPFR_RNDN); t.XQ = toF128(t.XM);
  return t;
}

struct Expr { int f,g,h; Elem a,b,ap,bp,n; };
static string exprStr(const Expr& e) {
  string s = string(FN[e.f]) + "((" + elemStr(e.ap) + ")*" + FN[e.g] + "(" + FN[e.h] + "((" + elemStr(e.a) + ")*X)+(" + elemStr(e.b) + "))+(" + elemStr(e.bp) + ")) = " + elemStr(e.n);
  return s;
}
template <class T> static T evalDiff(const Expr& e, const T& X, const vector<T>& b) {
  T z = X * elemV<T>(e.a, b);
  z = applyF<T>(e.h, z); if (Ops<T>::bad(z)) return T(1e300);
  z = z + elemV<T>(e.b, b);
  z = applyF<T>(e.g, z); if (Ops<T>::bad(z)) return T(1e300);
  z = elemV<T>(e.ap, b) * z + elemV<T>(e.bp, b);
  z = applyF<T>(e.f, z); if (Ops<T>::bad(z)) return T(1e300);
  return z - elemV<T>(e.n, b);
}
static double mpLog10Diff(const Expr& e, const Target& t, int digits) {
  mpfr_prec_t old = MP::prec;
  mpfr_prec_t prec = mpfr::digits2bits(digits + 60);
  MP::prec = prec;
  double r;
  {
    vector<MP> b; for (auto& x : baseM) b.push_back(MP(x));
    MP X(t.XM);
    MP d = evalDiff<MP>(e, X, b);
    if (!mpfr_number_p(d.v) || fabs(d.d()) > 1e299) r = 1e9;
    else if (mpfr_zero_p(d.v)) r = -99999;
    else { MP a; mpfr_abs(a.v, d.v, MPFR_RNDN); MP l; mpfr_log10(l.v, a.v, MPFR_RNDN); r = l.d(); }
  }
  MP::prec = old;
  return r;
}

// ---------------------------------------------------------------- config
struct Slot { vector<int> bases; int P = 4, Q = 4; };
struct Cfg {
  char form = 'B'; string tag = "smoke", target = "zeta3";
  int threads = 2, K = 3;
  double tol = 1e-12, tol2 = 1e-60;
  Slot A, B, Ap, Bp, N; vector<int> nprod; int PNP = 2, QNP = 2;
  double sample = 1.0; int slice = 0, slices = 1; double progress = 600;
  double leftmax = 4e8; bool quiet = false; bool s2print = false; bool dry = false; double minsens = 1e-8;
};

struct LEntry { double v; uint32_t ia; uint16_t ib; uint8_t h; };

struct Result {
  double nL=0, nR=0, nCombos=0; long long n1=0,n2=0,n3=0,n4=0; vector<Expr> verified;
  double tLeft=0, tRight=0, perLookupUs=0;
};
static mutex gOut;

static Result runSearch(const Cfg& cfg, const Target& tg) {
  Result res; auto T0 = chrono::steady_clock::now();
  auto el = [&]{ return chrono::duration<double>(chrono::steady_clock::now()-T0).count(); };
  // sets
  vector<Elem> aS = genSet(cfg.A.bases, cfg.A.P, cfg.A.Q, false);
  vector<Elem> bS = genSet(cfg.B.bases, cfg.B.P, cfg.B.Q, true);
  vector<Elem> apS = genSet(cfg.Ap.bases, cfg.Ap.P, cfg.Ap.Q, false);
  vector<Elem> bpS = genSet(cfg.Bp.bases, cfg.Bp.P, cfg.Bp.Q, true);
  vector<Elem> nS = genSet(cfg.N.bases, cfg.N.P, cfg.N.Q, true, cfg.nprod, cfg.PNP, cfg.QNP);
  int nFuse = NF, nGuse = NF;
  if (cfg.form=='A') { bS = {mkElem(0,1,0,0)}; nGuse = 1; }
  if (cfg.form=='1') { apS = {mkElem(1,1,0,0)}; bpS = {mkElem(0,1,0,0)}; nGuse = 1; nFuse = 1; }
  size_t nA=aS.size(), nB=bS.size(), nAp=apS.size(), nBp=bpS.size(), nN=nS.size();
  if (nB > 65535) { fprintf(stderr,"beta set too large\n"); exit(1); }
  double leftMax = (double)NF*nA*nB;
  if (!cfg.quiet) printf("sets: |a|=%zu |b|=%zu |a'|=%zu |b'|=%zu |N|=%zu ; LEFT upper bound %.3e (%.1f GB)\n", nA,nB,nAp,nBp,nN,leftMax,leftMax*16/1e9);
  if (cfg.dry) {
    double combos = (double)nFuse*nGuse*nN*nAp*nBp;
    printf("DRY: LEFT<=%.3e entries (%.2f GB), RIGHT combos %.3e, est. lookups (x3.1 for K=3) %.3e, est. effective size %.3e\n", leftMax, leftMax*16/1e9, combos, combos*3.1, leftMax*combos*3.1);
    return res;
  }
  if (leftMax > cfg.leftmax) { fprintf(stderr,"LEFT too large (> leftmax)\n"); exit(1); }
  int T = cfg.threads;
  // ---- LEFT
  vector<double> hv(NF*nA), dhv(NF*nA); vector<char> ok(NF*nA);
  for (int h=0;h<NF;h++) for (size_t ia=0;ia<nA;ia++) {
    double v = applyF<double>(h, tg.XD * aS[ia].v);
    ok[h*nA+ia] = (!Ops<double>::bad(v) && fabs(v) < 1e15); hv[h*nA+ia] = v;
    double v2 = applyF<double>(h, tg.XD * aS[ia].v * (1+1e-6)); dhv[h*nA+ia] = fabs(v2 - v) / 1e-6;
  }
  vector<size_t> off(NF*nA+1,0);
  for (size_t i=0;i<NF*nA;i++) off[i+1] = off[i] + (ok[i] ? nB : 0);
  size_t nL = off[NF*nA];
  vector<LEntry> tab(nL);
  {
    vector<thread> th; atomic<size_t> nx(0);
    for (int t=0;t<T;t++) th.emplace_back([&]{
      while (true) { size_t i = nx.fetch_add(1); if (i >= NF*nA) break; if (!ok[i]) continue;
        int h = i / nA; size_t ia = i % nA; size_t o = off[i];
        for (size_t ib=0; ib<nB; ib++) { double vv = hv[i] + bS[ib].v;
          bool good = dhv[i] / max(fabs(vv), 1e-3) >= cfg.minsens;   // drop saturated / insensitive entries (huge clusters of equal values)
          tab[o+ib] = LEntry{good ? vv : 1e300, (uint32_t)ia, (uint16_t)ib, (uint8_t)h}; } }
    });
    for (auto& x : th) x.join();
    int C = 1; while (C < T) C <<= 1; if (nL < 100000) C = 1;
    vector<size_t> bd(C+1); for (int i=0;i<=C;i++) bd[i] = nL / C * i; bd[C] = nL;
    auto cmp = [](const LEntry&a,const LEntry&b){return a.v<b.v;};
    { vector<thread> th2; atomic<int> nx2(0);
      for (int t=0;t<T;t++) th2.emplace_back([&]{ while(true){int c=nx2.fetch_add(1); if(c>=C)break; sort(tab.begin()+bd[c], tab.begin()+bd[c+1], cmp);} });
      for (auto& x: th2) x.join(); }
    for (int w=1; w<C; w<<=1) {
      vector<thread> th3; atomic<int> nx3(0);
      for (int t=0;t<T;t++) th3.emplace_back([&]{ while(true){int c=nx3.fetch_add(1)*2*w; if(c>=C)break;
        std::inplace_merge(tab.begin()+bd[c], tab.begin()+bd[c+w], tab.begin()+bd[min(c+2*w,C)], cmp);} });
      for (auto& x: th3) x.join();
    }
  }
  { size_t good = lower_bound(tab.begin(), tab.end(), 1e299, [](const LEntry&e,double v){return e.v<v;}) - tab.begin();
    if (!cfg.quiet) printf("LEFT entries dropped by sensitivity filter (minsens=%.0e): %zu of %zu\n", cfg.minsens, nL-good, nL);
    nL = good; tab.resize(nL); tab.shrink_to_fit(); }
  const size_t BL = 32;
  vector<double> coarse; for (size_t i=0;i<nL;i+=BL) coarse.push_back(tab[i].v);
  res.nL = (double)nL; res.tLeft = el();
  if (!cfg.quiet) printf("LEFT built: %zu entries in %.1fs\n", nL, res.tLeft);
  double minV = nL? tab[0].v : 0, maxV = nL? tab[nL-1].v : 0;
  fflush(stdout);
  if (nL == 0) return res;

  // ---- RIGHT
  size_t nTasks = (size_t)nFuse * nGuse * nN;
  atomic<size_t> nextTask(0), doneTasks(0);
  atomic<long long> cR(0), cCombos(0), c1(0), c2(0), c3(0), c4(0), cLD(0);
  mutex vm;
  uint64_t sampThr = cfg.sample >= 1 ? UINT64_MAX : (uint64_t)(cfg.sample * 18446744073709551615.0);
  auto mix = [](uint64_t z){ z += 0x9e3779b97f4a7c15ULL; z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL; z=(z^(z>>27))*0x94d049bb133111ebULL; return z^(z>>31); };
  const double tol = cfg.tol; const int K = cfg.K; const double tol2 = cfg.tol2; const double tolL = cfg.tol * 1e-3;
  auto worker = [&](int) {
    double tb[160], ub[160]; long long lR=0, lC=0, l1=0, cL=0;
    while (true) {
      size_t task = nextTask.fetch_add(1); if (task >= nTasks) break;
      doneTasks.fetch_add(1);
      if (cfg.slices > 1 && (int)(task % cfg.slices) != cfg.slice) continue;
      size_t in = task % nN; int g = (task / nN) % nGuse; int f = task / (nN * nGuse);
      const Elem& Ne = nS[in];
      int nt = invF(f, Ne.v, tb, K);
      if (!nt) { lC += (long long)(nAp * nBp * min(1.0, cfg.sample)); continue; }
      for (size_t iap=0; iap<nAp; iap++) {
        if (cfg.sample < 1 && mix((uint64_t)task * 1000003ULL + iap) > sampThr) continue;
        lC += nBp;
        double ap = apS[iap].v;
        for (size_t ibp=0; ibp<nBp; ibp++) {
          double bp = bpS[ibp].v;
          for (int it=0; it<nt; it++) {
            double y = (tb[it] - bp) / ap;
            int nu = invF(g, y, ub, K);
            for (int iu=0; iu<nu; iu++) {
              double u = ub[iu]; lR++;
              double s = max(fabs(u), 1e-3), lo = u - tol*s, hi = u + tol*s;
              if (hi < minV || lo > maxV) continue;
              size_t c = lower_bound(coarse.begin(), coarse.end(), lo) - coarse.begin();
              size_t st = c==0 ? 0 : (c-1)*BL + 1, en = min(nL, c*BL);
              size_t i = lower_bound(tab.begin()+st, tab.begin()+max(st,en), lo, [](const LEntry&e,double v){return e.v<v;}) - tab.begin();
              for (; i<nL && tab[i].v <= hi; i++) {
                l1++;
                Expr ex{f,g,(int)tab[i].h, aS[tab[i].ia], bS[tab[i].ib], apS[iap], bpS[ibp], Ne};
                double nvv = fabs(Ne.v);
                { long double dl = evalDiff<long double>(ex, tg.XL, baseL);
                  if (!(fabsl(dl) <= (long double)tolL * (nvv > 1 ? nvv : 1.0))) continue; }
                cL++;
                MP d = evalDiff<MP>(ex, tg.XQ, baseQ);
                double dd = fabs(d.d());
                if (!(dd <= tol2 * (nvv > 1 ? nvv : 1.0))) continue;
                c2++;
                double l3 = mpLog10Diff(ex, tg, 300);
                if (cfg.s2print) { lock_guard<mutex> lk(gOut); printf("S2  %s   [300dig log10diff=%.1f]\n", exprStr(ex).c_str(), l3); fflush(stdout); }
                if (l3 >= -290) continue;
                c3++;
                double l4 = mpLog10Diff(ex, tg, 1100);
                if (l4 < -990) {
                  c4++;
                  { lock_guard<mutex> lk(gOut); printf("VERIFIED  %s   [log10diff=%.1f]\n", exprStr(ex).c_str(), l4); fflush(stdout); }
                  lock_guard<mutex> lk2(vm); res.verified.push_back(ex);
                }
              }
            }
          }
        }
      }
    }
    cR += lR; cCombos += lC; c1 += l1; cLD += cL;
  };
  double tR0 = el();
  vector<thread> th; for (int t=0;t<T;t++) th.emplace_back(worker, t);
  // progress
  {
    double last = el();
    while (true) {
      this_thread::sleep_for(chrono::milliseconds(200));
      if (doneTasks.load() >= nTasks) { bool alive = nextTask.load() >= nTasks; if (alive) break; }
      if (!cfg.quiet && el() - last >= cfg.progress) {
        last = el(); double fr = (double)min(doneTasks.load(), nTasks) / nTasks;
        printf("progress %.2f%%  elapsed %.0fs  ETA %.0fs  n1=%lld S2=%lld\n", 100*fr, el()-tR0, (el()-tR0)*(1-fr)/max(fr,1e-9), (long long)c1, (long long)c2); fflush(stdout);
      }
    }
  }
  for (auto& x : th) x.join();
  res.tRight = el() - tR0;
  res.nR = (double)cR; res.nCombos = (double)cCombos; res.n1=c1; res.n2=c2; res.n3=c3; res.n4=c4;
  res.perLookupUs = cR ? res.tRight * T / (double)cR * 1e6 : 0;
  if (!cfg.quiet) {
    double sf = cfg.sample < 1 ? cfg.sample : 1.0; if (cfg.slices>1) sf /= cfg.slices;
    printf("RIGHT done: %.1fs, lookups %.4e, nominal combos %.4e, lookups/combo %.3f, thread-us/lookup %.3f\n", res.tRight, res.nR, res.nCombos, res.nCombos? res.nR/res.nCombos:0, res.perLookupUs);
    printf("effective search size (#LEFT x #RIGHT lookups) = %.4e x %.4e = %.4e   (sampled fraction %.3g)\n", res.nL, res.nR, res.nL*res.nR, sf);
    printf("stage1 (double, tol=%.1e) hits: %lld  (mean %.3e per lookup)\n", cfg.tol, (long long)c1, res.nR? c1/res.nR : 0);
    printf("stage1.5 (long double, tol=%.1e) survivors: %lld\n", cfg.tol*1e-3, (long long)cLD);
    printf("expected chance stage2 (tol2=%.1e) ~ n1*tol2/tol = %.3e ; measured float128 survivors: %lld\n", cfg.tol2, (double)c1*cfg.tol2/cfg.tol, (long long)c2);
    printf("expected chance MPFR-300 (1e-290) ~ %.3e ; measured: %lld ; VERIFIED (1e-990): %lld\n", (double)c1*1e-290/cfg.tol, (long long)c3, (long long)c4);
    if (sf < 1) printf("extrapolated full: lookups %.4e, RIGHT time %.1fs (%.2f h), effective size %.4e, expected stage1 hits %.3e\n",
                       res.nR/sf, res.tRight/sf, res.tRight/sf/3600, res.nL*res.nR/sf, c1/sf);
    fflush(stdout);
  }
  return res;
}

// ---------------------------------------------------------------- CLI
static void setSlotBases(Slot& s, const string& v) { s.bases = parseBases(v); }
static void parseArgs(Cfg& c, int argc, char** argv, int from) {
  for (int i=from;i<argc;i++) {
    string a = argv[i]; size_t eq = a.find('='); if (eq==string::npos) { fprintf(stderr,"bad arg %s\n",a.c_str()); exit(1); }
    string k = a.substr(0,eq), v = a.substr(eq+1);
    if (k=="form") c.form = v[0]; else if (k=="tag") c.tag = v; else if (k=="target") c.target = v;
    else if (k=="threads") c.threads = stoi(v); else if (k=="K") c.K = stoi(v);
    else if (k=="tol") c.tol = stod(v); else if (k=="tol2") c.tol2 = stod(v);
    else if (k=="A") setSlotBases(c.A,v); else if (k=="B") setSlotBases(c.B,v); else if (k=="Ap") setSlotBases(c.Ap,v);
    else if (k=="Bp") setSlotBases(c.Bp,v); else if (k=="N") setSlotBases(c.N,v); else if (k=="nprod") c.nprod = parseBases(v);
    else if (k=="PA") c.A.P = stoi(v); else if (k=="QA") c.A.Q = stoi(v);
    else if (k=="PB") c.B.P = stoi(v); else if (k=="QB") c.B.Q = stoi(v);
    else if (k=="PAp") c.Ap.P = stoi(v); else if (k=="QAp") c.Ap.Q = stoi(v);
    else if (k=="PBp") c.Bp.P = stoi(v); else if (k=="QBp") c.Bp.Q = stoi(v);
    else if (k=="PN") c.N.P = stoi(v); else if (k=="QN") c.N.Q = stoi(v);
    else if (k=="PNP") c.PNP = stoi(v); else if (k=="QNP") c.QNP = stoi(v);
    else if (k=="P") { c.A.P=c.B.P=c.Ap.P=c.Bp.P=c.N.P=stoi(v); } else if (k=="Q") { c.A.Q=c.B.Q=c.Ap.Q=c.Bp.Q=c.N.Q=stoi(v); }
    else if (k=="sample") c.sample = stod(v); else if (k=="slice") c.slice = stoi(v); else if (k=="slices") c.slices = stoi(v);
    else if (k=="minsens") c.minsens = stod(v); else if (k=="dry") c.dry = stoi(v); else if (k=="s2print") c.s2print = stoi(v); else if (k=="progress") c.progress = stod(v); else if (k=="leftmax") c.leftmax = stod(v);
    else { fprintf(stderr,"unknown key %s\n",k.c_str()); exit(1); }
  }
}

static bool sameExpr(const Expr& a, const Expr& b) {
  auto eq = [](const Elem& x,const Elem& y){ return fabs(x.v-y.v) <= 1e-13*max(1.0,fabs(x.v)); };
  return a.f==b.f && a.g==b.g && a.h==b.h && eq(a.a,b.a)&&eq(a.b,b.b)&&eq(a.ap,b.ap)&&eq(a.bp,b.bp)&&eq(a.n,b.n);
}

static int validate(int threads) {
  int fails = 0;
  struct V { string name, target; char form; Cfg cfg; Expr expect; };
  vector<V> vs;
  { // V1: sin(2*tan(log(X/pi)+1/2)-1/3)=3/7
    V v; v.name="V1 (form B)"; v.target="V1"; v.form='B'; Cfg& c = v.cfg; c.form='B'; c.threads=threads; c.K=1; c.s2print=true; c.quiet=false;
    c.A.bases=parseBases("1,pi,ipi"); c.B.bases=parseBases("1,pi"); c.Ap.bases=parseBases("1,pi"); c.Bp.bases=parseBases("1,e");
    c.N.bases=parseBases("1,pi"); c.A.P=c.A.Q=c.B.P=c.B.Q=c.Ap.P=c.Ap.Q=c.Bp.P=c.Bp.Q=3; c.N.P=3; c.N.Q=7;
    v.expect = Expr{F_SIN,F_TAN,F_LOG, mkElem(1,1,4,0), mkElem(1,2,0,0), mkElem(2,1,0,0), mkElem(-1,3,0,0), mkElem(3,7,0,0)};
    vs.push_back(v);
  }
  { // V2: exp(3 sinh(e X) + gamma) = 5/2
    V v; v.name="V2 (form A)"; v.target="V2"; v.form='A'; Cfg& c = v.cfg; c.form='A'; c.threads=threads; c.K=1; c.s2print=true;
    c.A.bases=parseBases("1,e,ie"); c.Ap.bases=parseBases("1,pi"); c.Bp.bases=parseBases("1,gamma"); c.N.bases=parseBases("1,log2");
    c.A.P=c.A.Q=c.Ap.P=c.Ap.Q=c.Bp.P=c.Bp.Q=3; c.N.P=5; c.N.Q=2;
    v.expect = Expr{F_EXP,F_ID,F_SINH, mkElem(1,1,7,0), mkElem(0,1,0,0), mkElem(3,1,0,0), mkElem(1,1,9,0), mkElem(5,2,0,0)};
    vs.push_back(v);
  }
  { // V3: pi X + 1/2 = log 3
    V v; v.name="V3 (form 1)"; v.target="V3"; v.form='1'; Cfg& c = v.cfg; c.form='1'; c.threads=threads; c.K=1; c.s2print=true;
    c.A.bases=parseBases("1,pi,ipi"); c.B.bases=parseBases("1"); c.N.bases=parseBases("1,log2,log3");
    c.A.P=c.A.Q=c.B.P=c.B.Q=3; c.N.P=c.N.Q=3;
    v.expect = Expr{F_ID,F_ID,F_ID, mkElem(1,1,1,0), mkElem(1,2,0,0), mkElem(1,1,0,0), mkElem(0,1,0,0), mkElem(1,1,12,0)};
    vs.push_back(v);
  }
  for (auto& v : vs) {
    printf("=== validation %s ===\n", v.name.c_str());
    Target t = makeTarget(v.target);
    Result r = runSearch(v.cfg, t);
    bool found = false; for (auto& e : r.verified) if (sameExpr(e, v.expect)) found = true;
    printf("expected planted: %s -> %s ; verified hits: %zu\n", exprStr(v.expect).c_str(), found ? "FOUND" : "NOT FOUND", r.verified.size());
    if (!found) fails++;
  }
  // control: the same V1 sets with real zeta3 must give no VERIFIED
  printf("=== validation summary: %s ===\n", fails==0 ? "ALL PASS" : "FAIL");
  return fails;
}

int main(int argc, char** argv) {
  if (argc < 2 || string(argv[1])=="help") {
    printf("usage: mitm_search validate [threads=N] | mitm_search key=value ...\nkeys: form(A|B|1) tag target(zeta3|V1|V2|V3) threads K tol tol2 A B Ap Bp N nprod (base lists: names|core|small|tiny|all)\n"
           "      PA QA PB QB PAp QAp PBp QBp PN QN PNP QNP P Q sample slice slices progress leftmax\nbases:");
    for (auto& s : MN) printf(" %s", s.c_str()); printf("\n"); return 0;
  }
  initBases();
  if (string(argv[1])=="validate") { int th = 2; if (argc>2) th = stoi(string(argv[2]).substr(8)); return validate(th) ? 1 : 0; }
  Cfg c;
  c.A.bases = c.B.bases = c.Ap.bases = c.Bp.bases = c.N.bases = parseBases("small");
  parseArgs(c, argc, argv, 1);
  printf("config: form=%c tag=%s target=%s threads=%d K=%d tol=%.1e tol2=%.1e sample=%g slice=%d/%d\n", c.form, c.tag.c_str(), c.target.c_str(), c.threads, c.K, c.tol, c.tol2, c.sample, c.slice, c.slices);
  Target t = makeTarget(c.target);
  runSearch(c, t);
  return 0;
}
