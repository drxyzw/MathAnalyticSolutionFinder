// Driver for the 2026-12-15 queue: P1/P2/P3 and level-4 FLB, chosen by argv.
// Build: g++ -O2 -std=c++17 scripts/drv_q.cpp test.cpp check_recurring_decimal.cpp pslq.cpp bessel.cpp -I. -o main_q -lmpfr -lgmp -pthread
// Usage: ./main_q p1 <digits> <3|5> | p2 <digits> | p3 <digits> | flb <digits>
#include "test.h"
#include <cstdlib>
#include <string>
int main(int argc, char** argv)
{
	if (argc < 3) return 1;
	const std::string w = argv[1];
	const int d = std::atoi(argv[2]);
	if (w == "p1" && argc >= 4) test_pslq_zeta_central_binomial(d, std::atoi(argv[3]));
	else if (w == "p2") test_pslq_zeta3_exp_polynomial(d);
	else if (w == "p3") test_pslq_evalue_gamma(d);
	else if (w == "flb") test_pslq_zeta3_func_linear_basis(d);
	else return 1;
	return 0;
}
