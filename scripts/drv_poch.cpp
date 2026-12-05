#include "../test.h"
#include <cstdlib>
#include <vector>
// usage: main_poch <digits> <w> [<w> ...]
int main(int argc, char** argv) { int d = atoi(argv[1]); std::vector<int> w; for (int i = 2; i < argc; ++i) w.push_back(atoi(argv[i])); test_pslq_zeta_pochhammer_cyclotomic(d, w); }
