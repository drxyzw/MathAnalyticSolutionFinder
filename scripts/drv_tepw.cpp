#include "../test.h"
#include <cstdlib>
#include <string>
int main(int argc,char**argv){ std::string f=argv[1]; int d=atoi(argv[2]); if(f=="C1") test_pslq_zeta3_transcendental_exponent_wide_C1(d); else test_pslq_zeta3_transcendental_exponent_wide_C3(d, atoi(argv[3])); }
