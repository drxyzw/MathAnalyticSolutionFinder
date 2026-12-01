#pragma once

#include <vector>

void test_mpreal();
void test_multithreading_trigonometric_functions();
void test_check_recurring_decimal_performance();
void test_pslq_apery_over_pi_cubed();
void test_pslq_apery_multiplicative();
void test_pslq_apery_algebraic_exp_pi_grid();
void test_pslq_zeta3_zeta5_ratio(int p, int q); // x = zeta(3)^(1/p) / zeta(5)^(1/q)
void test_pslq_zeta3_zeta5_ratio_parallel(int maxDegree); // (p, q) = (3, 5) and (2, 4), degrees 1..maxDegree in parallel
void test_pslq_zeta3_zeta7_over_zeta5_squared(int pslqDigits, int maxDegree);
void test_pslq_zeta3_zeta7_over_zeta5_squared_exp_grid(int pslqDigits, int degree, int maxDen, int maxAbs); // x = alpha * e^r
void test_pslq_zeta3_zeta7_over_zeta5_squared_multiplicative(int pslqDigits, int maxPrime); // log x = r + sum c_i log(base_i)
void test_pslq_zeta357_multiplicative(int pslqDigits, int maxPrime); // zeta(3)^a zeta(5)^b zeta(7)^c = e^r * prod p^(a_p) * units
void test_pslq_zeta_multiplicative(int pslqDigits, int maxPrime, const std::vector<int>& zetaArgs, bool includePi, bool includeEuler = false);
void test_pslq_zeta_weight_homogeneous(int digits, int minWeight, int maxWeight, int maxZetaArg); // homogeneous weight-w monomials in pi^2, zeta(odd)
void test_pslq_zeta3_additive_elementary(int digits, bool includeLog5); // zeta(3) vs weight-3 monomials in pi, log2, log3, (log5), Catalan G
void test_pslq_zeta_central_binomial(int digits, int targetZeta); // zeta(3) or zeta(5) vs sum s^n/(n^w C(2n,n)^k) and weight-w constants
void test_pslq_zeta3_elementary_functions_relations(int digits); // multiplicative/additive relations of f(zeta3*pi^k)
void test_pslq_zeta3_elementary_functions(int digits, int maxDegree); // f(zeta(3))*pi^k algebraic? f in exp, log, trig, hyperbolic, ...
void test_pslq_zeta3_elementary_functions_highdeg(int digits, int degree, std::vector<int> ks); // f(zeta3*pi^k), only degree==`degree` is run
void test_pslq_zeta3_composite_functions_highdeg(int digits, int degree, std::vector<int> ks); // f(g(zeta3*pi^k)), algebraicity only, degree==`degree` only
void test_pslq_zeta3_multilevel_composite(int digits, int degree, std::vector<int> ks, int minLevel, int maxLevel); // y = f1(f2(..fL(zeta3*pi^k))), L=minLevel..maxLevel, algebraicity, degree==`degree` only
void test_pslq_zeta3_composite_functions(int digits, int maxDegree, bool doAlgebraic, bool doRelations); // y = f(g(zeta3*pi^k)): algebraic? and multiplicative/additive relations

// y = f(zeta3 (a x)^(b w)) algebraic; log zeta3 = log g(alpha) - b w (log a + log x).
void test_pslq_zeta3_transcendental_exponent_absorbed(int digits, int maxPrime, int maxPrimeLogLog); // f = identity, log, exp: alpha absorbed into the PSLQ basis (primes <= maxPrime; loglog p for p <= maxPrimeLogLog)
void test_pslq_zeta3_transcendental_exponent_absorbed_ext(int digits, int maxPrime, int maxPrimeLogLog); // extended x set (e, pi, gamma, G, loglog p) and w set (1, pi, e, gamma, G, log p, pi^2, pi^3, sqrt2 pi, sqrt3 pi, log pi); output: results/zeta3_transcendental_exponent_absorbed_ext_<digits>digits_p<maxPrime>.txt
void test_pslq_zeta3_transcendental_exponent_grid(int digits, int maxPrime, int variant = 0); // other f: alpha from a grid; variant 0: no constant column, 1: constant column, 2: both
void test_pslq_zeta3_transcendental_exponent_polynomial(int digits, int degree); // y = f(zeta3 (a x)^(b w)) with GENERAL algebraic y (degree <= degree, only max degree): polynomial PSLQ, no alpha grid; output: results/zeta3_transcendental_exponent_polynomial_<digits>digits_deg<degree>.txt; env ZETA3_TEP_*
void test_pslq_zeta3_transcendental_exponent_polynomial_p37(int digits, int degree); // same on the primes<=37 grid, skipping targets of the previous run; output: results/zeta3_transcendental_exponent_polynomial_p37_<digits>digits_deg<degree>.txt; env ZETA3_TEP37_*
void test_pslq_zeta3_transcendental_exponent_polynomial_p37w(int digits, int degree); // widened p37 run: union of old and p37 grids, b full 14 values, Gamma/t^t on all u>0; skips only targets the old 600-digit run tested; output: results/zeta3_transcendental_exponent_polynomial_p37w_<digits>digits_deg<degree>.txt; env ZETA3_TEP37W_*
void test_pslq_zeta_gamma_rational_multiplicative(int digits, int maxPrime, std::vector<int> maxNs); // log zeta = sum c log Gamma(k/N) + pi, e, gamma, G, primes, cyclotomic units; Gamma set made independent greedily; output: results/zeta_gamma_rational_multiplicative_<digits>digits.txt; env ZETA_GAMMA_THREADS, ZETA_GAMMA_GREEDY_DIGITS, ZETA_GAMMA_NOJOBS

void test_pslq_zeta3_mixed_exponent(std::vector<std::pair<int, int>> stages); // stages: (k = #nontrivial w, digits); log zeta3 vs mixed-w blocks; output: results/zeta3_mixed_exponent_w2_3000digits_w3_1800digits.txt; env ZETA3_MIX_THREADS, ZETA3_MIX_COUNT_ONLY, ZETA3_MIX_MAXJOBS
void test_pslq_zeta3_lambert_cm(int digits, int maxD, int gammaMaxN); // Ramanujan Lambert series S(d) at CM points: multiplicative test against Gamma(k/N) basis + pi sqrt(d), and linear relations with zeta3, pi^3; output: results/zeta3_lambert_cm_<digits>digits.txt; env ZETA3_LCM_THREADS, ZETA3_LCM_DIGITS
void test_pslq_zeta3_multilevel_const_L3(int digits, int degree); // y = k*f(g(h(zeta3*a)*b)*c), constants a (pi^-3..pi), b, c (19 values) between levels; T1 polynomial PSLQ on u3, T2 log-basis PSLQ; output: results/zeta3_multilevel_const_L3_<digits>digits.txt; env ZETA3_ML3C_*
void test_pslq_zeta_lambert_cm_weights(int digits, int maxD, int gammaMaxN, std::vector<int> weights); // Lambert series S_s(d) at CM points for odd weights s: Part 1 multiplicative (Gamma basis + pi sqrt d), 2b zeta(s) vs S_s(d), 2c linear PSLQ with peeling; output: results/zeta_lambert_cm_weights_<digits>digits.txt; env ZETA3_LCM_THREADS, ZETA3_LCM_DIGITS, ZETA3_LCM_MAXPEEL
void test_pslq_zeta3_multilevel_const_L4(int digits, int degree); // 4-level: y = k*f(g(h(j(zeta3*a)*b)*c)*d), 8 functions, a in {1,1/pi}, b,c,d in 10 constants; T1 polynomial PSLQ + T2 log basis; output: results/zeta3_multilevel_const_L4_<digits>digits.txt; env ZETA3_ML4C_*
void test_pslq_zeta_hypergeometric_series(int digits, std::vector<int> weights); // Apery-like factorial-ratio series t_n=z^n K(n)/D(n), K=n!^e1(2n)!^e2(3n)!^e3(4n)!^e4 balanced, columns [zeta(w), weight-w consts, S_0..S_m] with basis-only peeling; output: results/zeta_hypergeometric_series_<digits>digits.txt; env ZETA_HYP_THREADS, ZETA_HYP_COUNT_ONLY, ZETA_HYP_MAXJOBS, ZETA_HYP_STRIDE, ZETA_HYP_PROGRESS, ZETA_HYP_AMAX/BMAX/CAP/MAXTYPES/DEGEXTRA
void test_pslq_zeta_hypergeometric_series_ext(int digits); // extension of the above: A1 new z values (|a|<=4,|b|<=3), A2 w=5 harmonic columns T_k=sum t_n n^(k+2) H_{n-1}^(2); output: results/zeta_hypergeometric_series_ext_<digits>digits.txt; env ZETA_HYP_* (+ ZETA_HYP_PARTS bitmask, A2_EXTRAZ, A2_RESTR7, A1_RESTR_W5)
void test_pslq_zeta_bbp(int digits, std::vector<int> weights); // BBP-type: zeta(s) vs S_j=sum_k b^-k/(mk+j)^s (b=+-2^p,+-3^p, m in {p..4p}<=48) + weight-s constants; peeling; output: results/zeta_bbp_<digits>digits.txt; env ZETA_BBP_* (THREADS, DIGITS, COUNT_ONLY, MAXJOBS, STRIDE, SKIP_DONE, NOVAL, NOMAIN, ONLY="b:m:s,...", MAXPEELS, MAXN=cap on #columns, SKIP_T4)
void test_pslq_zeta5_hypergeometric_wide(int digits); // zeta(5) only, pure factorial-ratio series, kernels with (5n)!,(6n)!, z=+-1/(L r) etc.; output: results/zeta5_hypergeometric_wide_<digits>digits.txt; env ZETA_HYP_* (+ ZETA_HYP_CAP, E56MAX, DMODE, RLIST, SIMPLEZ)
void test_pslq_zeta_bbp_high(int digits, std::vector<int> weights); // BBP high weights s=9..15, pure pi^a*log2^b constants, b=+-2^p, m in {p,2p}; per-job digits=detect*n/0.8; output results/zeta_bbp_high.txt; env ZETA_BBP_* (+DETECT, MAXDIGITS, EVENONLY, PLIST, ONLY)
void test_pslq_zeta_nonhomogeneous(int digits); // linear PSLQ over non-homogeneous monomials in pi, log2, zeta(odd) (shapes a1-a5, b1-b3, c); output results/zeta_nonhomogeneous_<digits>digits.txt; env ZETA_NH_THREADS/DIGITS/DIGITS_C/DIGITS_V/NOVAL/ONLY
void test_pslq_zeta_pochhammer_cyclotomic(int digits, std::vector<int> weights); // a_n=z^n (1)_n^m/prod(r_j)_n (m=2w-1, cyclotomic blocks), columns [zeta(w), pi^2 zeta(w-2).., 1, S_0..S_{w-1}], z=+-2^a3^b5^c7^d; screening digits, hits re-run at 600; output: results/zeta_pochhammer_cyclotomic.txt; env ZETA_POCH_*
void test_pslq_chowla_milnor(int digits, int qMax, std::vector<int> weights); // Chowla-Milnor check: Hurwitz zeta(k,a/q) (A1: +1 column, B: even parts + {1,pi^k}, D: L(k,chi_D) vs zeta,pi^k,sqrt(D)pi^k,1); output results/chowla_milnor_<digits>digits.txt; env ZETA_CM_*
void test_pslq_zeta3_logprimes(int digits); // log p extension: L1 weight-3 linear p<100, L2 products p<=13, L3 per-prime pi^i log^j p z3^k, L4 weight-5 restricted; output results/zeta3_logprimes_<digits>digits.txt; env ZETA_LP_*
void test_pslq_zeta_sun_type(int digits); // Sun-type series sum z^n (1)_n^m/prod(r)_n n^j/(n^A (2n-1)^B) at special points (stage 1) + harmonic H^(2)_{rn} columns for m=5 kernels (stage 1b); output: results/zeta_sun_type_<digits>digits.txt; env ZETA_SUN_*
void test_pslq_headline_exclusions_highprec(int digits, int degree); // polynomial PSLQ (only top degree) on 10 headline targets at high precision; output results/headline_exclusions_<digits>digits_deg<degree>.txt; env ZETA_HL_*
void test_pslq_independence_bundle(int digits); // linear PSLQ bundle: (a) z(2k+1)/pi^(2k+1), (a') (1,sqrt d) tensor, (b) real quadratic L(3|5,chi_D), (c) zeta3 vs pi L(2,chi_-d); output results/independence_bundle.txt; env ZETA_IB_*
void test_pslq_zeta_harmonic_tower(int digits); // Stage 1c: harmonic twist tower H^(m)_{rn} (a: symmetric m=5 kernels, orders 1..4; b: asymmetric kernels order 1 with rational columns); output: results/zeta_harmonic_tower_<digits>digits.txt; env ZETA_TOWER_*
void test_pslq_zeta_transcendental_coeff_sweep(int digits); // sum c_i M_i Z_i = 0, M_i monomials (rational exponents) in pi,e,gamma,log p; families S1-3,P,PH,T01,T3; env ZETA_TC_* (PARTS/PART, FROM/TO/STRIDE, FAMILIES, SNMAX, DIGITS); output results/zeta_transcendental_coeff_sweep_<digits>digits_part<k>.txt
void test_pslq_zeta_transcendental_coeff_sweep_wide(int digits); // sum c_i M_i Z_i, Z = 3 of {1,z3,z5,z7,z9}; W1 (1 generator of 1530, g^(e/2), e=-4..4), W2 (pairs of PRIMARY, exps -1..1); env ZETA_TCW_* (FAMS, PARTS/PART, DIGITS, FROM/TO/STRIDE, COUNT_ONLY, TRIVCHECK, NOVAL); output results/zeta_tc_wide_<digits>digits_part<k>.txt
void test_pslq_zeta_harmonic_tower_w5(int digits); // Stage 1c (c): weight-5 harmonic tower (H^(2)_{rn}, R_s, U poles) for asymmetric m=5 kernels + Sun (5.30)/(5.28) validations; output: results/zeta_harmonic_tower_w5_asym_<digits>digits.txt; env ZETA_TW5_*
void test_pslq_bessel_moments(int digits); // Bessel moments IKM(a,b;c)=int I0^a K0^b t^c: (A) aberrant sum rules, (B) zeta(N/2+1) vs IKM(0,N;odd), (C) polynomial integrals, validation; env DIGITS, BESSEL_NMAX (32), BESSEL_SFAC, BESSEL_THREADS; output results/bessel_moments_zeta_<digits>digits.txt
void test_pslq_zeta_multiplicative_wide(int digits); // multiplicative relations z3^a z5^b z7^c z9^d = q e^r pi^s g1^b1 (g2^b2), rational exponents; families S (singles, WIDE), P (pairs, PRIMARY); env ZETA_MW_* (DIGITS, THREADS, FAMS, FROM, TO, COUNT_ONLY, NOVAL); output results/zeta_multiplicative_wide_<fam>_<digits>digits.txt
void test_pslq_zeta3_transcendental_exponent_wide_C1(int digits); // C1: zeta3 (a x)^(b w) = q e^r pi^s, all rational exponents, one linear PSLQ per (x,w) over 126 generators; env ZETA3_TEPW_C1_* (THREADS, DIGITS, FROM, TO, COUNT_ONLY, NOVAL); output results/zeta3_transc_exponent_wide_C1_<digits>digits.txt
void test_pslq_zeta3_transcendental_exponent_wide_C3(int digits, int degree); // C3: f(zeta3 x^(b w)), b in {1,-1,1/2,-1/2}, x,w over PRIMARY (w also 1), polynomial PSLQ; env ZETA3_TEPC3_* (THREADS, COUNT_ONLY, JOBS, FROM, TO, ONLY, NOCHECK, CHECK_ONLY); output results/zeta3_transc_exponent_wide_C3_<digits>digits_deg<degree>.txt
