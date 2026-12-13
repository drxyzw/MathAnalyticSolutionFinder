#include "../test.h"
#include <cstdlib>
// usage: main_pllk <digits> <maxM>   (env PLL_FAMS, PLL_KMAX, PLL_THREADS, PLL_MS, PLL_TAG, PLL_NOVAL)
int main(int argc, char** argv) { test_pslq_polylog_ladders(atoi(argv[1]), atoi(argv[2])); }
