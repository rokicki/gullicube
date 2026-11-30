// scramble N length [seed]: print `length` random layer turns on the N x N x N
// cube in gullicube's notation (`3R2` = third layer from R, half turn), ready
// for `gullicube N -i` and for viewer/cubeview.html.
//
// Each move picks one of the 3N layers uniformly (an axis, then a layer along
// it) and a twist of 1, 2 or 3 quarter turns; a move never turns the same
// layer as the move before it (that would merge).  Layers in the nearer half
// are named from the nearer face (depth 1 .. ceil(N/2)); for odd N the middle
// layer is named from U, L or F.  The seed goes to stderr, so stdout holds
// moves only.
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>

int main(int argc, char **argv) {
  if (argc < 3 || argc > 4) {
    fprintf(stderr, "usage: scramble N length [seed]\n");
    return 1;
  }
  long long N = atoll(argv[1]), len = atoll(argv[2]);
  if (N < 2 || len < 0) {
    fprintf(stderr, "scramble: need N >= 2 and length >= 0\n");
    return 1;
  }
  unsigned long long seed = argc == 4 ? strtoull(argv[3], 0, 10) : std::random_device{}() * 0x9e3779b97f4a7c15ull ^ std::random_device{}();
  fprintf(stderr, "# scramble N=%lld length=%lld seed %llu\n", N, len, seed);
  std::mt19937_64 rng(seed);
  // axis a: faces U/D (a=0), L/R (a=1), F/B (a=2); layer l counted from the
  // first face of the pair
  static const char lo[3] = {'U', 'L', 'F'}, hi[3] = {'D', 'R', 'B'};
  long long lastAxis = -1, lastLayer = -1;
  std::string line;
  for (long long i = 0; i < len; i++) {
    long long a, l;
    do {
      long long k = (long long)(rng() % (unsigned long long)(3 * N));
      a = k / N;
      l = k % N;
    } while (a == lastAxis && l == lastLayer);
    lastAxis = a;
    lastLayer = l;
    int twist = 1 + (int)(rng() % 3);
    char face;
    long long depth;
    if (2 * l < N) { face = lo[a]; depth = l + 1; }  // nearer half (and the middle, odd N)
    else { face = hi[a]; depth = N - l; }
    std::string m;
    if (depth > 1) m += std::to_string(depth);
    m += face;
    if (twist == 2) m += '2';
    if (twist == 3) m += '\'';
    if (!line.empty() && line.size() + 1 + m.size() > 100) {
      puts(line.c_str());
      line.clear();
    }
    if (!line.empty()) line += ' ';
    line += m;
  }
  if (!line.empty()) puts(line.c_str());
  return 0;
}
