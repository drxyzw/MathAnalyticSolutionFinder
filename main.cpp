// HelloGMP.cpp : This file contains the 'main' function. Program execution begins and ends there.
//

#include "test.h"

int main()
{
	//test_check_recurring_decimal_performance();

	//test_pslq_apery_over_pi_cubed();

	//test_pslq_apery_multiplicative();

	//test_pslq_apery_algebraic_exp_pi_grid();

	//test_pslq_zeta3_zeta5_ratio(3, 5);

	//test_pslq_zeta3_zeta5_ratio(2, 4);

	//test_pslq_zeta3_zeta5_ratio_parallel(100);

	//test_pslq_zeta3_zeta7_over_zeta5_squared(700, 50);

	//test_pslq_zeta3_zeta7_over_zeta5_squared_exp_grid(700, 12, 12, 20);

	//test_pslq_zeta3_zeta7_over_zeta5_squared_multiplicative(700, 23);

	//test_pslq_zeta3_zeta7_over_zeta5_squared_multiplicative(2000, 100);

	//test_pslq_zeta357_multiplicative(2000, 100);

	//test_pslq_zeta_multiplicative(2000, 100, { 3, 5, 7, 9, 11 }, true);

	//test_pslq_zeta_multiplicative(2000, 100, { 3, 5, 7, 9, 11 }, true, true);

	//test_pslq_zeta3_additive_elementary(3000, false);

	//test_pslq_zeta3_additive_elementary(3000, true);

	//test_pslq_zeta_weight_homogeneous(2000, 6, 24, 23);

	//test_pslq_zeta_central_binomial(3000, 3);

	//test_pslq_zeta_central_binomial(3000, 5);

	//test_pslq_zeta3_elementary_functions(1000, 12);

	//test_pslq_zeta3_elementary_functions_relations(2000);

	//test_pslq_zeta3_composite_functions(1000, 8, true, true);

	//test_pslq_zeta3_elementary_functions_highdeg(2000, 24, {0, -2, -3});

	//test_pslq_zeta3_composite_functions_highdeg(1500, 16, {0, -2, -3});

	//test_pslq_zeta3_multilevel_composite(1800, 12, {0, -1, -2, -3}, 3, 4);

	//test_pslq_zeta3_transcendental_exponent_absorbed(3000, 31, 13);

	//test_pslq_zeta3_transcendental_exponent_grid(800, 13);

	// test_pslq_zeta3_transcendental_exponent_polynomial(600, 12);
	//test_pslq_zeta3_transcendental_exponent_polynomial_p37(400, 12);
	//test_pslq_zeta3_transcendental_exponent_polynomial_p37w(600, 12); // Task 2 production: ~1.0M jobs, est. 1.7 h on 10 threads; output results/zeta3_transcendental_exponent_polynomial_p37w_600digits_deg12.txt
	//test_pslq_zeta_gamma_rational_multiplicative(3000, 23, { 6, 12, 24 });

	//test_pslq_zeta3_mixed_exponent({ {2, 3000}, {3, 1800} });
	//test_pslq_zeta3_lambert_cm(3000, 30, 12);
	//test_pslq_zeta3_multilevel_const_L3(400, 10);
	//test_pslq_zeta_lambert_cm_weights(3000, 30, 12, {5, 7, 3});
	//test_pslq_zeta3_multilevel_const_L4(400, 10);
	//test_pslq_zeta_hypergeometric_series(600, {3, 5});
	//test_pslq_zeta_hypergeometric_series_ext(600);
	//test_pslq_zeta5_hypergeometric_wide(600);
	//test_pslq_zeta_bbp_high(1500, { 9, 11, 13, 15 }); // production -> results/zeta_bbp_high.txt
	//test_pslq_zeta_nonhomogeneous(5000); // production -> results/zeta_nonhomogeneous_5000digits.txt
	//test_pslq_zeta_pochhammer_cyclotomic(300, {3, 5});
	//test_pslq_chowla_milnor(3000, 100, { 3, 5 });
	//test_pslq_zeta3_logprimes(5000); // production -> results/zeta3_logprimes_5000digits.txt 
	//test_pslq_headline_exclusions_highprec(9800, 50); // P2 -> results/headline_exclusions_9800digits_deg50.txt
	//test_pslq_independence_bundle(3000); // P3 -> results/independence_bundle.txt
	//test_pslq_zeta_transcendental_coeff_sweep(2200); // sweep -> results/zeta_transcendental_coeff_sweep_<digits>digits_part<k>.txt (env ZETA_TC_*; see COUNT_ONLY for PARTS)
	//test_pslq_zeta_transcendental_coeff_sweep_wide(1000); // wide sweep -> results/zeta_tc_wide_<digits>digits_part<k>.txt (env ZETA_TCW_*)
	//test_pslq_zeta_sun_type(1500); // production -> results/zeta_sun_type_1500digits.txt
	//test_pslq_zeta_harmonic_tower(1500); // production -> results/zeta_harmonic_tower_1500digits.txt
	//test_pslq_zeta_harmonic_tower_w5(2000); // -> results/zeta_harmonic_tower_w5_asym_2000digits.txt
	//test_pslq_zeta_bbp(2000, { 3, 5, 7 }); // production -> results/zeta_bbp_2000digits.txt
	//test_pslq_zeta3_transcendental_exponent_absorbed_ext(3000, 31, 31);

	//test_pslq_bessel_moments(1200); // production -> results/bessel_moments_zeta_1200digits.txt

	//test_pslq_zeta_multiplicative_wide(1000); // production -> results/zeta_multiplicative_wide_{S,P}_1000digits.txt

	//test_pslq_lowdeg_highprec(100000, 6); // (C-ii) production 100000 digits -> results/lowdeg_highprec_100000digits.txt (env LOWDEG_*)

	//test_pslq_polylog_ladders(300, 5); // E1 smoke
	//test_pslq_polylog_sparse(3000); // zeta5 sparse ladders (done) -> results/polylog_ladders_zeta5_sparse_3000digits.txt
	// stage B: PLL_FAMS=e PLL_NOZ=1 PLL_TAG=e ./main  and  PLL_FAMS=fgh PLL_NOZ=1 PLL_TAG=f ./main  (digits 3000, maxM 11)
	//test_pslq_polylog_ladders(3000, 11);
	//test_pslq_zeta3_linear_forms(5000); // E3 -> results/zeta3_linear_forms_5000digits.txt (smoke: 500 with Z3LF_DIGITS_C/D/DL=500)
	//test_pslq_lowdeg_highprec(100000, 6); // E2 chunk 2: LOWDEG_TARGETS=exp_z3,cos_z3,tan_z3,log_z3,phi_cbrt2 LOWDEG_CERT=1 -> results/lowdeg_highprec_100000digits_E2.txt

	//test_pslq_zeta3_func_linear_basis(3000); // function-of-zeta3 linear basis (e,gamma,pi,G,log p): smoke ZETA3_FLB_STRIDE=.. ZETA3_FLB_TAG=smoke; production see report
	test_pslq_zeta3_func_linear_basis(1600); // level-4 composites: run with ZETA3_FLB_LEVELS=4

	//test_pslq_zeta_central_binomial(3000, 3); // P1 (corrected columns; CB_OLDCOLS=1 for the old basis; also w=5) -> results/zeta3_central_binomial_3000digits_newcols.txt
	//test_pslq_zeta3_exp_polynomial(5000); // P2 -> results/zeta3_exp_polynomial_5000digits.txt (env P2_THREADS/P2_TAG/P2_PARTS)
	//test_pslq_evalue_gamma(3000); // P3 -> results/evalue_gamma_3000digits.txt

	//test_pslq_e4_independence(4000); // E4 -> results/e4_independence_<digits>digits.txt (env E4_PARTS/E4_THREADS/E4_D1..3)

	//test_pslq_zeta3_func_linear_basis_coef(1000); // form A y=f(b*g(zeta3*alpha)+beta); build to main_flbc; env ZETA3_FLBC_*

	//test_mpreal();

	//test_multithreading_trigonometric_functions();
}
