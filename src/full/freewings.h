// Frame-free wing pairing (see src/exp/freewings.cpp for the experiments and
// the method).  Every wing orbit is paired relative to a reference frame
// element (odd N: the middle edges; even N: orbit 0, solved first to "paired
// with no OLL / PLL parity"); face turns move the frame freely, so a 3x3 solve
// follows.  Core: a pool of short canonical sequences (faces + one orbit's
// slices), a finish table, a joint beam over groups of orbits that share face
// turns, and complete fallbacks (exhaustive two-part finish, 3-cycle table).
#pragma once
#include "xcube.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace fw {
inline bool g_verbose = false;  // progress messages on stderr
using P = std::array<uint8_t, 24>;  // src form: slot j holds what was at src[j]
static const int PARTNER[24] = {16, 12, 8, 4, 3, 11, 23, 17, 2, 15, 20, 5, 1, 19, 21, 9, 0, 7, 22, 13, 10, 14, 18, 6};
static int edgeOf[24], reps[12];

static P ident() { P r; for (int j = 0; j < 24; j++) r[j] = j; return r; }
static P compose(const P &first, const P &then) { P r; for (int j = 0; j < 24; j++) r[j] = first[then[j]]; return r; }
static P inverse(const P &a) { P r; for (int j = 0; j < 24; j++) r[a[j]] = j; return r; }
static P conj(const P &q, const P &x) { return compose(compose(q, x), inverse(q)); }  // q x q^-1
static int cycleParity(const int *a, int n) {
  int seen = 0, par = 0;
  for (int j = 0; j < n; j++)
    if (!(seen >> j & 1)) {
      int len = 0;
      for (int k = j; !(seen >> k & 1); k = a[k]) seen |= 1 << k, len++;
      par ^= (len + 1) & 1;
    }
  return par;
}
static int parity(const P &a) { int b[24]; for (int j = 0; j < 24; j++) b[j] = a[j]; return cycleParity(b, 24); }
static int par12(const P &a) {  // 12-edge permutation parity of a PARTNER-commuting permutation
  int e[12];
  for (int j = 0; j < 24; j++) e[edgeOf[j]] = edgeOf[a[j]];
  return cycleParity(e, 12);
}
static bool isId(const P &a) { for (int j = 0; j < 24; j++) if (a[j] != j) return false; return true; }
static int fixedCount(const P &a) { int c = 0; for (int j = 0; j < 24; j++) c += a[j] == j; return c; }
static int cycleCount(const P &a) {
  int seen = 0, c = 0;
  for (int j = 0; j < 24; j++)
    if (!(seen >> j & 1)) { c++; for (int k = j; !(seen >> k & 1); k = a[k]) seen |= 1 << k; }
  return c;
}
static int g_score = 0;  // relative-state score: 0 wings in place, 1 cycles, 2 in place + cycles
static uint32_t adj1[24];  // adj1[i] bit k: some slice turn moves the wing at slot k to slot i
static int g_near = 0;     // weight of "one slice turn from home" wings (score units: in place = mul)
static int nearCount(const P &a) {  // unfixed slots i whose wanted wing sits one slice turn away
  P inv; for (int j = 0; j < 24; j++) inv[a[j]] = j;
  int c = 0;
  for (int i = 0; i < 24; i++) c += a[i] != i && (adj1[i] >> inv[i] & 1);
  return c;
}
static int relScore(const P &a) {
  switch (g_score) {
    case 1: return cycleCount(a);
    case 2: return fixedCount(a) + cycleCount(a);
    default: return fixedCount(a);
  }
}
static inline uint64_t mix(uint64_t x) {
  x ^= x >> 31; x *= 0x7fb5d329728ea185ULL; x ^= x >> 27; x *= 0x81dadef4bc2dd44dULL; x ^= x >> 33; return x;
}
static uint64_t hashP(const P &a) {
  uint64_t w[3];
  memcpy(w, a.data(), 24);
  return mix(w[0] ^ mix(w[1] ^ mix(w[2] + 0x9e3779b97f4a7c15ULL)));
}
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// ------------------------------------------------------------------ generators
// move code m = s*18 + f*3 + (t-1): s = 0 face turn, 1 slice at the orbit's depth
static P gen[36];
static void buildGens() {
  for (int s = 0; s < 2; s++)
    for (int f = 0; f < 6; f++)
      for (int t = 1; t <= 3; t++) {
        xcube c(4, 4, 'U');  // N = 10: wing orbits at depths 2..5
        domove({s ? 3 : 1, (short)f, (short)t}, c, true);
        for (int j = 0; j < 24; j++) gen[s * 18 + f * 3 + t - 1][j] = c.wingorbits[1].a[j];
      }
}
static int axisOf(int m) { int f = m % 18 / 3; return std::min(f, oppface[f]); }
static int layerOf(int m) {  // order within an axis: face, slice, opposite slice, opposite face
  int s = m / 18, f = m % 18 / 3;
  return f == axisOf(m) ? s : 3 - s;
}
static bool canonNext(int prev, int m) { return prev < 0 || axisOf(prev) != axisOf(m) || layerOf(m) > layerOf(prev); }

// ------------------------------------------------------------------ hash table
struct Table {  // open addressing: key -> value
  std::vector<uint64_t> k; std::vector<uint64_t> v; uint64_t mask = 0;
  void init(size_t n) { size_t c = 16; while (c < 2 * n) c <<= 1; k.assign(c, 0); v.assign(c, 0); mask = c - 1; }
  bool insert(uint64_t key, uint64_t val) {  // false if present
    key |= 1;
    for (uint64_t i = key & mask;; i = (i + 1) & mask) {
      if (k[i] == key) return false;
      if (!k[i]) { k[i] = key; v[i] = val; return true; }
    }
  }
  int64_t find(uint64_t key) const {
    key |= 1;
    for (uint64_t i = key & mask;; i = (i + 1) & mask) {
      if (k[i] == key) return v[i];
      if (!k[i]) return -1;
    }
  }
};

// ------------------------------------------------------------------ pool
struct Alg { P W, G, Ginv; uint8_t len, qt; uint8_t mv[8]; };  // qt = corner parity of the face turns
static std::vector<Alg> pool;  // sorted by length

static void buildPool(int L) {
  Table seen; seen.init(L >= 6 ? 400000000 : L == 5 ? 14000000 : 600000);
  std::vector<Alg> out;
  std::vector<Alg> stack(L + 1);
  stack[0].W = stack[0].G = ident();
  seen.insert(mix(hashP(stack[0].W) * 3 + hashP(stack[0].G)), 0);
  for (int len = 1; len <= L; len++) {
    std::function<void(int)> rec = [&](int d) {
      if (d == len) {
        Alg &a = stack[d];
        if (seen.insert(mix(hashP(a.W) * 3 + hashP(a.G)), 0)) {
          a.len = len; a.Ginv = inverse(a.G); a.qt = par12(a.G); out.push_back(a);
        }
        return;
      }
      for (int m = 0; m < 36; m++) {
        if (!canonNext(d ? stack[d].mv[d - 1] : -1, m)) continue;
        Alg &n = stack[d + 1];
        n.W = compose(stack[d].W, gen[m]);
        n.G = m < 18 ? compose(stack[d].G, gen[m]) : stack[d].G;
        memcpy(n.mv, stack[d].mv, 8);
        n.mv[d] = m;
        rec(d + 1);
      }
    };
    rec(0);
    if (g_verbose) fprintf(stderr, "  pool length %d: %zu distinct (W,G)\n", len, out.size());
  }
  pool.swap(out);
}


// ------------------------------------------------------------------ finish tables
// A finish entry is a reference r: bit 31 set -> pool[r & 0x7fffffff]; else a
// packed canonical move sequence of length <= 5 (base 36 with a length offset),
// so the finish tables need no pool entries for their long sequences.
static const uint32_t kPoolRef = 0x80000000u;
static const uint32_t kPackOff[7] = {0, 1, 37, 1333, 47989, 1727605, 62193781};  // sum of 36^l, l < len
static uint32_t packMoves(const uint8_t *mv, int len) {
  uint32_t v = 0; for (int i = len - 1; i >= 0; i--) v = v * 36 + mv[i];
  return kPackOff[len] + v;
}
static Alg mkAlg(const uint8_t *mv, int len) {
  Alg a; a.W = a.G = ident(); a.len = len; memset(a.mv, 0, 8);
  for (int i = 0; i < len; i++) { a.mv[i] = mv[i]; a.W = compose(a.W, gen[mv[i]]); if (mv[i] < 18) a.G = compose(a.G, gen[mv[i]]); }
  a.Ginv = inverse(a.G); a.qt = par12(a.G);
  return a;
}
static Alg finAlg(uint32_t r) {
  if (r & kPoolRef) return pool[r & ~kPoolRef];
  int len = 0; while (len < 5 && r >= kPackOff[len + 1]) len++;
  uint32_t v = r - kPackOff[len]; uint8_t mv[8];
  for (int i = 0; i < len; i++) mv[i] = v % 36, v /= 36;
  return mkAlg(mv, len);
}
// 8 bytes a slot: 32-bit fingerprint, 32-bit reference (a hit is always verified)
struct FTable {
  std::vector<uint64_t> s; uint64_t mask = 0;
  void init(size_t n, double load = 0.5) { size_t c = 16; while (c * load < n) c <<= 1; s.assign(c, 0); mask = c - 1; }
  bool insert(uint64_t h, uint32_t r) {  // false if the fingerprint is present
    uint64_t fp = (h >> 32 | 1) << 32;
    for (uint64_t i = h & mask;; i = (i + 1) & mask) {
      if ((s[i] & ~0xFFFFFFFFULL) == fp) return false;
      if (!s[i]) { s[i] = fp | r; return true; }
    }
  }
  // thread-safe insert; on a fingerprint match keeps the better reference (shorter,
  // then smaller code), so the table does not depend on the insertion order
  static bool better(uint32_t a, uint32_t b) { return a < b; }  // packed codes grow with length
  void insertMin(uint64_t h, uint32_t r) {
    uint64_t fp = (h >> 32 | 1) << 32;
    for (uint64_t i = h & mask;; i = (i + 1) & mask) {
      uint64_t cur = __atomic_load_n(&s[i], __ATOMIC_RELAXED);
      for (;;) {
        if (!cur) {
          if (__atomic_compare_exchange_n(&s[i], &cur, fp | r, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) return;
          continue;  // cur reloaded
        }
        if ((cur & ~0xFFFFFFFFULL) != fp) break;  // other key: next slot
        if (!better(r, (uint32_t)cur)) return;
        if (__atomic_compare_exchange_n(&s[i], &cur, fp | r, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) return;
      }
    }
  }
  int64_t find(uint64_t h) const {
    uint64_t fp = (h >> 32 | 1) << 32;
    for (uint64_t i = h & mask;; i = (i + 1) & mask) {
      if ((s[i] & ~0xFFFFFFFFULL) == fp) return (uint32_t)s[i];
      if (!s[i]) return -1;
    }
  }
};
// every canonical sequence of length 1..L, split by first move over threads
static void forEachSeqPar(int L, int threads, const std::function<void(const uint8_t *, int, const P &, const P &, int)> &fn) {
  std::atomic<int> next{0};
  auto work = [&](int t) {
    struct Fr { P W, G; };
    std::vector<Fr> st(L + 1); uint8_t mv[8];
    for (int m0; (m0 = next++) < 36;) {
      st[1].W = gen[m0]; st[1].G = m0 < 18 ? gen[m0] : ident(); mv[0] = m0;
      std::function<void(int)> rec = [&](int d) {
        fn(mv, d, st[d].W, st[d].G, t);
        if (d == L) return;
        for (int m = 0; m < 36; m++) {
          if (!canonNext(mv[d - 1], m)) continue;
          st[d + 1].W = compose(st[d].W, gen[m]);
          st[d + 1].G = m < 18 ? compose(st[d].G, gen[m]) : st[d].G;
          mv[d] = m;
          rec(d + 1);
        }
      };
      rec(1);
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < std::max(1, threads); t++) th.emplace_back(work, t);
  for (auto &x : th) x.join();
}

// ------------------------------------------------------------------ small-support mining
// Sequence A then B acts (relative) on p = id as G_B^-1 X_A W_B, whose support is
// the Hamming distance between X_A = G_A^-1 W_A and Y_B = G_B W_B^-1.  Pairs with
// distance <= S are found by bucketing X on 8 blocks of 3 slots (a distance <= 7
// leaves some block equal).  Kept: total length > the pool length, distinct
// (W,G), shortest first; appended to the pool as [g_xs, g_xe).
static size_t g_xs = 0, g_xe = 0;
[[maybe_unused]] static void mineSmall(int S, int La, int threads) {
  double t0 = now();
  size_t na = 0, nbB = 0;
  int Lpool = 0;
  for (size_t i = 0; i < pool.size(); i++) {
    if (pool[i].len <= La) na = i + 1;
    if (pool[i].len <= La - 1) nbB = i + 1;
    Lpool = std::max<int>(Lpool, pool[i].len);
  }
  std::vector<P> X(na), Y(na);
  for (size_t i = 0; i < na; i++) { X[i] = compose(pool[i].Ginv, pool[i].W); Y[i] = compose(pool[i].G, inverse(pool[i].W)); }
  // D = W G^-1 of every pool algorithm (only D matters for finishing)
  Table known; known.init(pool.size());
  for (auto &a : pool) known.insert(hashP(compose(a.W, a.Ginv)), 0);
  // per thread: hash(D) -> packed (len, a, b), shortest kept
  std::vector<Table> per(threads);
  for (auto &t : per) t.init(1 << 22);
  std::vector<size_t> cnt(threads, 0);
  std::atomic<size_t> next{0};
  std::atomic<bool> full{false};
  std::vector<std::thread> th;
  for (int t = 0; t < threads; t++)
    th.emplace_back([&, t] {
      Table &tb = per[t];
      for (size_t ai; (ai = next++) < na && !full;) {
        const Alg &A = pool[ai];
        if (A.len != La) continue;  // A = the first La moves, B the rest: each sequence once
        const uint8_t *x = X[ai].data();
        for (size_t bi = 0; bi < nbB; bi++) {
          const Alg &B = pool[bi];
          if (A.len + B.len <= Lpool) continue;
          const uint8_t *y = Y[bi].data();
          int d = 0;
          for (int j = 0; j < 24; j++) if (x[j] != y[j] && ++d > S) break;
          if (d == 0 || d > S) continue;
          if (!canonNext(A.mv[A.len - 1], B.mv[0])) continue;
          P D;  // W_A W_B G_B^-1 G_A^-1
          for (int j = 0; j < 24; j++) D[j] = A.W[B.W[B.Ginv[A.Ginv[j]]]];
          uint64_t h = hashP(D);
          if (known.find(h) >= 0) continue;
          uint64_t val = (uint64_t)(A.len + B.len) << 56 | (uint64_t)ai << 24 | bi;
          uint64_t key = h | 1;
          for (uint64_t i = key & tb.mask;; i = (i + 1) & tb.mask) {
            if (tb.k[i] == key) { if (val < tb.v[i]) tb.v[i] = val; break; }
            if (!tb.k[i]) { tb.k[i] = key; tb.v[i] = val; if (++cnt[t] * 2 > tb.k.size()) full = true; break; }
          }
        }
      }
    });
  for (auto &x : th) x.join();
  if (full) { fprintf(stderr, "mining table full: lower -xs\n"); exit(1); }
  // merge, shortest first
  Table merged; size_t tot = 0; for (auto c : cnt) tot += c;
  merged.init(tot + 16);
  for (auto &tb : per)
    for (size_t i = 0; i < tb.k.size(); i++) {
      if (!tb.k[i]) continue;
      uint64_t key = tb.k[i], val = tb.v[i];
      for (uint64_t j = key & merged.mask;; j = (j + 1) & merged.mask) {
        if (merged.k[j] == key) { if (val < merged.v[j]) merged.v[j] = val; break; }
        if (!merged.k[j]) { merged.k[j] = key; merged.v[j] = val; break; }
      }
    }
  std::vector<uint64_t> vals;
  for (size_t i = 0; i < merged.k.size(); i++) if (merged.k[i]) vals.push_back(merged.v[i]);
  std::sort(vals.begin(), vals.end());
  g_xs = pool.size();
  for (uint64_t v : vals) {
    const Alg &A = pool[v >> 24 & 0xFFFFFFFF], &B = pool[v & 0xFFFFFF];
    Alg n;
    n.W = compose(A.W, B.W); n.G = compose(A.G, B.G);
    n.Ginv = inverse(n.G); n.len = A.len + B.len; n.qt = par12(n.G);
    memcpy(n.mv, A.mv, A.len); memcpy(n.mv + A.len, B.mv, B.len);
    pool.push_back(n);
  }
  g_xe = pool.size();
  int hist[25] = {0}, lh[9] = {0};
  for (size_t i = g_xs; i < g_xe; i++) {
    P D = compose(pool[i].W, pool[i].Ginv); int n = 0; for (int j = 0; j < 24; j++) n += D[j] != j;
    hist[n]++; lh[pool[i].len]++;
  }
  fprintf(stderr, "  mined %zu new small-support effects (support <= %d, length <= %d) in %.1fs; by support:",
          g_xe - g_xs, S, 2 * La - 1, now() - t0);
  for (int k = 0; k <= S; k++) if (hist[k]) fprintf(stderr, " %d:%d", k, hist[k]);
  fprintf(stderr, "; by length:");
  for (int k = 0; k <= 8; k++) if (lh[k]) fprintf(stderr, " %d:%d", k, lh[k]);
  fprintf(stderr, "\n");
}

// ------------------------------------------------------------------ reference (orbit 0, even N) helpers
// canonical member c of {h x : h commutes with PARTNER}; hpar = par12(h) where x = h c
static P canon(const P &x, int &hpar) {
  uint8_t lab[24]; memset(lab, 255, 24);
  int e = 0;
  P r;
  for (int j = 0; j < 24; j++) {
    int y = x[j];
    if (lab[y] == 255) { lab[y] = reps[e]; lab[PARTNER[y]] = PARTNER[reps[e]]; e++; }
    r[j] = lab[y];
  }
  P L; for (int j = 0; j < 24; j++) L[j] = lab[j];
  hpar = par12(L);  // h = lab^-1, same parity
  return r;
}
static int pairedCount(const P &s) {
  int c = 0;
  for (int j = 0; j < 24; j++) c += s[PARTNER[j]] == PARTNER[s[j]];
  return c;
}
static bool refDone(const P &s, int cp) { return pairedCount(s) == 24 && !parity(s) && par12(s) == cp; }
static uint64_t cosKey(const P &x, int extra) {  // x = state, extra = cp (query) or qt (table)
  int hp; P c = canon(x, hp);
  return hashP(c) ^ (uint64_t)parity(x) * 0x51ed27f1a3b5c7d9ULL ^ (uint64_t)(hp ^ extra) * 0x2c1b3c6d9e8f7a5bULL;
}

// ------------------------------------------------------------------ options
struct Opts {
  double relLoad = 0.8;
  int width = 64, Lb = 3, Lf = 5, LfCos = 5, Lpool = 4, mul = 8, threads = 8;
  int skel = 0, swidth = 256, tail = 6, Lt = 4, verbose = 0, probe = 8, xS = 0, xLa = 4, xbeam = 0, group = 0, cb = 0, fprobe = -1, stall = 12, f2 = 2;
};

// ------------------------------------------------------------------ sequential solver (one orbit)
struct Solver {
  const Opts &o;
  size_t nb = 0;  // beam pool = pool[0..nb)
  std::vector<uint32_t> beamList;  // extra beam algorithms (mined), relative orbits
  FTable finRel, finCos;  // values: finish references (finAlg)
  std::vector<uint32_t> cycAlgs;  // finish references whose D = W G^-1 is a 3-cycle
  explicit Solver(const Opts &o_) : o(o_) {
    for (size_t i = 0; i < pool.size(); i++) if (pool[i].len <= o.Lb) nb = i + 1;
    const size_t est[7] = {1, 40, 1000, 24000, 560000, 13000000, 300000000};
    finRel.init(est[std::min(o.Lf, 6)] + (g_xe - g_xs), o.relLoad); finCos.init(est[std::min(o.LfCos, 6)], 0.8);
    std::vector<std::vector<uint32_t>> cyc(std::max(1, o.threads));
    forEachSeqPar(std::max(o.Lf, o.LfCos), o.threads, [&](const uint8_t *mv, int len, const P &W, const P &G, int t) {
      P Winv = inverse(W), q;
      uint32_t r = packMoves(mv, len);
      if (len <= o.Lf) { for (int j = 0; j < 24; j++) q[j] = G[Winv[j]]; finRel.insertMin(hashP(q), r); }  // p = G W^-1
      if (len <= o.LfCos) finCos.insertMin(cosKey(Winv, par12(G)), r);  // s with s W paired, parities right
      if (len <= o.Lf) {  // 3-cycles (D = W G^-1) for the fallback table
        int n = 0; for (int j = 0; j < 24 && n <= 3; j++) n += W[j] != G[j];
        if (n == 3) cyc[t].push_back(r);
      }
    });
    for (auto &v : cyc) cycAlgs.insert(cycAlgs.end(), v.begin(), v.end());
    std::sort(cycAlgs.begin(), cycAlgs.end());
    for (size_t i = g_xs; i < g_xe; i++) {  // mined small-support algorithms (relative orbits only)
      const Alg &a = pool[i];
      P Winv = inverse(a.W), q;
      for (int j = 0; j < 24; j++) q[j] = a.G[Winv[j]];
      finRel.insert(hashP(q), kPoolRef | i);
    }
    if (o.xbeam) for (size_t i = g_xs; i < g_xe; i++) beamList.push_back(i);
    buildCycles();
    if (g_verbose) fprintf(stderr, "  beam pool %zu, finish tables %zu + %zu slots\n", nb, finRel.s.size(), finCos.s.size());
  }
  struct St { P x; int cp; };
  static St apply(const St &s, const Alg &a, bool rel) {
    St r;
    if (rel) { for (int j = 0; j < 24; j++) r.x[j] = a.Ginv[s.x[a.W[j]]]; r.cp = 0; }
    else { r.x = compose(s.x, a.W); r.cp = s.cp ^ a.qt; }
    return r;
  }
  static bool done(const St &s, bool rel) { return rel ? isId(s.x) : refDone(s.x, s.cp); }
  static int score(const St &s, bool rel) { return rel ? relScore(s.x) : pairedCount(s.x); }
  int finish(const St &s, bool rel, int64_t &idx) const {
    idx = -1;
    if (done(s, rel)) return 0;
    idx = rel ? finRel.find(hashP(s.x)) : finCos.find(cosKey(s.x, s.cp));
    if (idx >= 0) { Alg F = finAlg(idx); if (done(apply(s, F, rel), rel)) return F.len; }
    return idx = -1, -1;
  }
  // ---------------------------------------------------------------- fallback
  // 3-cycle finisher in relative coordinates: an algorithm acts on the fixed-point
  // structure as D = W G^-1 (then relabels), so face setups need not be undone.
  // cyc[(x*24+z)*24+w]: cheapest X + a with D(x)=z, D(z)=w, D(w)=x, where a is
  // a pool algorithm whose D is a 3-cycle and X is 0..2 face turns.
  struct Cyc { int cost = 1 << 20; std::vector<int> mv; };
  std::vector<Cyc> cyc;
  void buildCycles() {
    cyc.assign(24 * 24 * 24, Cyc());
    std::vector<std::vector<int>> setups = {{}};
    for (int a = 0; a < 18; a++) {
      setups.push_back({a});
      for (int b = 0; b < 18; b++) if (canonNext(a, b)) {
        setups.push_back({a, b});
        for (int c = 0; c < 18; c++) if (canonNext(b, c)) setups.push_back({a, b, c});
      }
    }
    for (uint32_t r : cycAlgs) {
      const Alg A = finAlg(r);
      P D = compose(A.W, A.Ginv);
      int n = 0; for (int j = 0; j < 24; j++) n += D[j] != j;
      if (n != 3) continue;
      for (auto &X : setups) {
        int cost = X.size() + A.len;
        P Xp = ident(); for (int m : X) Xp = compose(Xp, gen[m]);
        P E = conj(Xp, D);
        for (int x = 0; x < 24; x++) {
          if (E[x] == x) continue;
          int z = E[x], w = E[z];
          Cyc &c = cyc[(x * 24 + z) * 24 + w];
          if (cost < c.cost) { c.cost = cost; c.mv = X; c.mv.insert(c.mv.end(), A.mv, A.mv + A.len); }
        }
      }
    }
    // missing 3-cycles: two entries e1 then e2; the pair acts as D1 * G1 D2 G1^-1
    auto effect = [&](const std::vector<int> &mv, P &D, P &G) {
      P W = ident(); G = ident();
      for (int m : mv) { W = compose(W, gen[m]); if (m < 18) G = compose(G, gen[m]); }
      D = compose(W, inverse(G));
    };
    std::vector<int> have;
    for (int k = 0; k < 24 * 24 * 24; k++) if (cyc[k].cost < (1 << 20)) have.push_back(k);
    std::vector<P> D1s(have.size()), G1s(have.size());
    for (size_t i = 0; i < have.size(); i++) effect(cyc[have[i]].mv, D1s[i], G1s[i]);
    std::vector<Cyc> add(24 * 24 * 24);
    int tot = 0, ok = 0;
    for (int x = 0; x < 24; x++) for (int z = 0; z < 24; z++) for (int w = 0; w < 24; w++) {
      if (x == z || z == w || x == w) continue;
      tot++;
      int key = (x * 24 + z) * 24 + w;
      if (cyc[key].cost < (1 << 20)) { ok++; continue; }
      P T = ident(); T[x] = z; T[z] = w; T[w] = x;
      Cyc &b = add[key];
      for (size_t i = 0; i < have.size(); i++) {
        const Cyc &c1 = cyc[have[i]];
        if (c1.cost + 5 >= b.cost) continue;
        P need = conj(inverse(G1s[i]), compose(inverse(D1s[i]), T));  // G1^-1 (D1^-1 T) G1
        int mvd[3], n = 0;
        for (int j = 0; j < 24 && n <= 3; j++) if (need[j] != j) { if (n < 3) mvd[n] = j; n++; }
        if (n != 3) continue;
        const Cyc &c2 = cyc[(mvd[0] * 24 + need[mvd[0]]) * 24 + need[need[mvd[0]]]];
        if (c2.cost >= (1 << 20) || c1.cost + c2.cost >= b.cost) continue;
        b.cost = c1.cost + c2.cost; b.mv = c1.mv; b.mv.insert(b.mv.end(), c2.mv.begin(), c2.mv.end());
      }
      if (b.cost < (1 << 20)) ok++;
    }
    for (int k = 0; k < 24 * 24 * 24; k++) if (add[k].cost < (1 << 20)) cyc[k] = add[k];
    if (ok != tot) { fprintf(stderr, "3-cycle fallback table incomplete: %d of %d\n", ok, tot); exit(1); }
    for (int k = 0; k < 24 * 24 * 24; k++)  // check every entry
      if (cyc[k].cost < (1 << 20)) {
        P D, G; effect(cyc[k].mv, D, G);
        int x = k / 576, z = k / 24 % 24, w = k % 24;
        P T = ident(); T[x] = z; T[z] = w; T[w] = x;
        if (D != T) { fprintf(stderr, "3-cycle table entry wrong\n"); exit(1); }
      }
  }
  static void applyMove(St &s, int m) {  // relative update for one move
    P G = m < 18 ? gen[m] : ident();
    P Gi = inverse(G), r;
    for (int j = 0; j < 24; j++) r[j] = Gi[s.x[gen[m][j]]];
    s.x = r;
  }
  // finish a relative state (always succeeds); appends moves
  void fallback(St s, std::vector<int> &mv) const {
    while (!isId(s.x)) {
      if (parity(s.x)) {
        int bm = -1, bf = -1;
        for (int m = 18; m < 36; m++) { if (m % 3 == 1) continue; St t = s; applyMove(t, m); int f = fixedCount(t.x); if (f > bf) bf = f, bm = m; }
        applyMove(s, bm); mv.push_back(bm);
        if (getenv("FBDBG")) fprintf(stderr, "fallback parity slice %d: fixed %d parity %d\n", bm, fixedCount(s.x), parity(s.x));
        if (parity(s.x)) { fprintf(stderr, "slice did not change parity\n"); exit(1); }
        continue;
      }
      P inv = inverse(s.x);
      double bestR = -1; const Cyc *bc = nullptr;
      for (int x = 0; x < 24; x++) {
        if (s.x[x] == x) continue;
        int z = inv[x];
        for (int w = 0; w < 24; w++) {
          if (w == x || w == z || s.x[w] == w) continue;
          const Cyc &c = cyc[(x * 24 + z) * 24 + w];
          int gain = 1 + (s.x[w] == z) + (s.x[x] == w);
          double r = (double)gain / c.cost;
          if (r > bestR) bestR = r, bc = &c;
        }
      }
      int f0 = fixedCount(s.x);
      for (int m : bc->mv) { applyMove(s, m); mv.push_back(m); }
      if (getenv("FBDBG")) fprintf(stderr, "fallback: fixed %d -> %d (cost %d, parity %d)\n", f0, fixedCount(s.x), bc->cost, parity(s.x));
      if (fixedCount(s.x) <= f0) { fprintf(stderr, "fallback made no progress\n"); exit(1); }
    }
  }
  // exhaustive two-part finish of a relative state: any pool algorithm A of length
  // <= L, then a finish-table entry.  Returns the moves, or an empty vector.
  std::vector<int> finish2(const P &p, int L) const {
    int best = 1 << 30; int64_t bA = -1, bF = -1;
    std::mutex mu;
    for (int len = 1; len <= L && len + 1 < best; len++) {
      size_t lo = 0, hi = 0;
      for (size_t i = 0; i < pool.size(); i++) if (pool[i].len == len) { if (!hi) lo = i; hi = i + 1; }
      if (!hi) break;
      std::atomic<size_t> next{lo};
      auto work = [&] {
        for (;;) {
          size_t i0 = next.fetch_add(4096); if (i0 >= hi) break;
          for (size_t i = i0; i < std::min(hi, i0 + 4096); i++) {
            const Alg &A = pool[i];
            P y; for (int j = 0; j < 24; j++) y[j] = A.Ginv[p[A.W[j]]];
            int64_t idx = finRel.find(hashP(y));
            if (idx < 0) continue;
            Alg F = finAlg(idx); bool ok = true;
            for (int j = 0; j < 24 && ok; j++) ok = F.Ginv[y[F.W[j]]] == j;
            if (!ok) continue;
            std::lock_guard<std::mutex> g(mu);
            int c = A.len + F.len;
            if (c < best || (c == best && (int64_t)i < bA)) best = c, bA = i, bF = idx;
          }
        }
      };
      std::vector<std::thread> th; for (int t = 0; t < o.threads; t++) th.emplace_back(work);
      for (auto &x : th) x.join();
    }
    std::vector<int> mv;
    if (bA < 0) return mv;
    mv.assign(pool[bA].mv, pool[bA].mv + pool[bA].len);
    Alg F = finAlg(bF);
    mv.insert(mv.end(), F.mv, F.mv + F.len);
    return mv;
  }
  // frame element t (PARTNER-commuting, even, par12 = cp) close to s, for the
  // orbit-0 fallback: solving s relative to t pairs it with the right parities
  static P targetFor(const P &s, int cp) {
    P t; int used = 0, done = 0;
    for (int e = 0; e < 12; e++) {  // edges where s holds a wing of an unused edge
      int a = reps[e], y = s[a];
      if (used >> edgeOf[y] & 1) continue;
      used |= 1 << edgeOf[y]; done |= 1 << e;
      t[a] = y; t[PARTNER[a]] = PARTNER[y];
    }
    for (int e = 0, f = 0; e < 12; e++) {
      if (done >> e & 1) continue;
      while (used >> f & 1) f++;
      used |= 1 << f;
      t[reps[e]] = reps[f]; t[PARTNER[reps[e]]] = PARTNER[reps[f]];
    }
    if (parity(t)) std::swap(t[reps[11]], t[PARTNER[reps[11]]]);  // flip one edge
    if (par12(t) != cp) {  // swap two edges
      int a = reps[10], b = reps[11];
      std::swap(t[a], t[b]); std::swap(t[PARTNER[a]], t[PARTNER[b]]);
    }
    return t;
  }

  struct Node { St s; int cost, parent, alg; };
  int fallbacks = 0;
  std::vector<int> solve(const St &start, bool rel, uint64_t seed) {
    std::vector<std::vector<Node>> levels;
    levels.push_back({{start, 0, -1, -1}});
    int best = 1 << 30, bestLevel = -1, bestNode = -1; int64_t bestFin = -1;
    { int64_t idx; int f = finish(start, rel, idx); if (f >= 0) best = f, bestLevel = 0, bestNode = 0, bestFin = idx; }
    int topScore = -(1 << 30), topLevel = 0, topNode = 0;  // best-scoring node, for the fallback
    for (int lv = 0; lv < 60; lv++) {
      auto &cur = levels[lv];
      int minCost = 1 << 30; for (auto &n : cur) minCost = std::min(minCost, n.cost);
      if (cur.empty() || minCost + 1 >= best) break;
      struct Cand { int score; uint32_t node, alg; uint64_t tie; };
      int T = std::max(1, std::min(o.threads, (int)cur.size()));
      std::vector<std::vector<Cand>> per(T);
      std::atomic<int> nextNode{0};
      auto work = [&](int t) {
        auto &out = per[t];
        for (int ni; (ni = nextNode++) < (int)cur.size();) {
          const Node &n = cur[ni];
          const uint8_t *x = n.s.x.data();
          size_t nx = rel ? beamList.size() : 0;
          for (size_t ai = 0; ai < nb + nx; ai++) {
            size_t a = ai < nb ? ai : beamList[ai - nb];
            const Alg &A = pool[a];
            int cost = n.cost + A.len;
            if (cost + 1 > best) continue;
            int sc;
            int extra = 0;
            if (rel) {
              if (g_near) {
                P y; for (int j = 0; j < 24; j++) y[j] = A.Ginv[x[A.W[j]]];
                sc = fixedCount(y); extra = g_near * nearCount(y);
              } else { sc = 0; for (int j = 0; j < 24; j++) sc += x[A.W[j]] == A.G[j]; }
            }
            else { P y; for (int j = 0; j < 24; j++) y[j] = x[A.W[j]]; sc = pairedCount(y); }
            out.push_back({o.mul * sc + extra - 4 * cost, (uint32_t)ni, (uint32_t)a, 0});
          }
        }
      };
      if (T == 1) work(0);
      else { std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(work, t); for (auto &x : th) x.join(); }
      std::vector<Cand> all;
      size_t tot = 0; for (auto &v : per) tot += v.size();
      all.reserve(tot);
      for (auto &v : per) all.insert(all.end(), v.begin(), v.end());
      for (auto &c : all) c.tie = mix(seed ^ ((uint64_t)c.node << 32 | c.alg));
      size_t keep = std::min(all.size(), (size_t)o.width * o.probe);
      std::partial_sort(all.begin(), all.begin() + keep, all.end(), [](const Cand &a, const Cand &b) {
        return a.score != b.score ? a.score > b.score : a.tie < b.tie;
      });
      // materialize the top candidates: finish probe, dedupe, admit
      std::vector<Node> next;
      Table seen; seen.init(keep + 16);
      int finNode = -1; int64_t finIdx = -1;
      for (size_t i = 0; i < keep; i++) {
        const Node &n = cur[all[i].node];
        const Alg &A = pool[all[i].alg];
        St y = apply(n.s, A, rel);
        if (!seen.insert(hashP(y.x) ^ y.cp, 0)) continue;
        int64_t idx; int f = finish(y, rel, idx);
        bool admit = (int)next.size() < o.width;
        if (f >= 0 && n.cost + A.len + f < best) { best = n.cost + A.len + f; admit = true; finNode = next.size(); finIdx = idx; }
        if (admit) next.push_back({y, n.cost + A.len, (int)all[i].node, (int)all[i].alg});
      }
      if (finNode >= 0) bestLevel = lv + 1, bestNode = finNode, bestFin = finIdx;
      for (size_t i = 0; i < next.size(); i++) {
        int sc = o.mul * score(next[i].s, rel) + (rel ? g_near * nearCount(next[i].s.x) : 0) - 4 * next[i].cost;
        if (sc > topScore) topScore = sc, topLevel = lv + 1, topNode = i;
      }
      levels.push_back(std::move(next));
    }
    std::vector<int> mv;
    auto pathTo = [&](int lv, int ni) {
      std::vector<int> r;
      for (; lv > 0; ni = levels[lv][ni].parent, lv--) {
        const Alg &A = pool[levels[lv][ni].alg];
        for (int i = A.len - 1; i >= 0; i--) r.push_back(A.mv[i]);
      }
      std::reverse(r.begin(), r.end());
      return r;
    };
    if (bestLevel >= 0) {
      mv = pathTo(bestLevel, bestNode);
      if (bestFin >= 0) { Alg F = finAlg(bestFin); mv.insert(mv.end(), F.mv, F.mv + F.len); }
      return mv;
    }
    // no solution: finish from the best-scoring node with the 3-cycle fallback
    fallbacks++;
    mv = pathTo(topLevel, topNode);
    St s = levels[topLevel][topNode].s;
    if (!rel) s = {compose(inverse(targetFor(s.x, s.cp)), s.x), 0};
    fallback(s, mv);
    return mv;
  }
};

// ------------------------------------------------------------------ joint beam over a group of orbits
// Face turns relabel every orbit (conjugation) without changing any orbit's
// wings-in-place count; slices act on their own orbit only.  So one beam runs
// over a group of relative orbit states: a step applies a pool algorithm (<= Lb
// moves) to one orbit, its face turns relabelling the others.  Score:
// mul * (sum of wings in place) - 4 * moves.  Every admitted child probes every
// unsolved orbit against the finish table and finishes it on the spot (the
// finish's face turns again only relabel the others).
static long g_probes = 0, g_finds = 0;
struct Joint {
  const Opts &o;
  const Solver &S;
  // per beam algorithm: the slots j where W[j] != G[j] (the rest only relabel),
  // so the wings-in-place count of the child is f0 - |fix & gmask| + sum [x[dW]==dG]
  struct Delta { uint32_t gmask; uint8_t n, dW[16], dG[16]; };
  std::vector<Delta> dl;
  int maxSup = 0;  // largest support of a finish-table entry
  Joint(const Opts &o_, const Solver &s_) : o(o_), S(s_) {
    dl.resize(S.nb);
    for (size_t a = 0; a < S.nb; a++) {
      const Alg &A = pool[a]; Delta &d = dl[a]; d.n = 0; d.gmask = 0;
      for (int j = 0; j < 24; j++) if (A.W[j] != A.G[j]) {
        if (d.n == 16) { fprintf(stderr, "delta too large\n"); exit(1); }
        d.dW[d.n] = A.W[j]; d.dG[d.n] = A.G[j]; d.n++; d.gmask |= 1u << A.G[j];
      }
    }
    maxSup = 24;
    if (o.fprobe >= 0) maxSup = std::min(maxSup, o.fprobe);
  }
  static uint32_t fixMask(const P &x) { uint32_t m = 0; for (int j = 0; j < 24; j++) m |= (uint32_t)(x[j] == j) << j; return m; }
  struct Step { int16_t orbit; uint32_t alg; };  // alg: finish reference (finAlg)
  struct JNode { std::vector<P> p; uint64_t solved; int cost, parent; std::vector<Step> steps; };
  static void applyAlg(std::vector<P> &p, int k, const Alg &A) {
    for (size_t j = 0; j < p.size(); j++) {
      P r;
      if ((int)j == k) for (int i = 0; i < 24; i++) r[i] = A.Ginv[p[j][A.W[i]]];
      else for (int i = 0; i < 24; i++) r[i] = A.Ginv[p[j][A.G[i]]];
      p[j] = r;
    }
  }
  // finish every orbit the table can finish (repeatedly: a finish relabels the others)
  void finishAll(JNode &n) const {
    for (bool any = true; any;) {
      any = false;
      for (size_t k = 0; k < n.p.size(); k++) {
        if (n.solved >> k & 1) continue;
        if (isId(n.p[k])) { n.solved |= 1ULL << k; continue; }
        int64_t idx = S.finRel.find(hashP(n.p[k]));
        if (idx < 0) continue;
        P y; const Alg A = finAlg(idx);
        for (int i = 0; i < 24; i++) y[i] = A.Ginv[n.p[k][A.W[i]]];
        if (!isId(y)) continue;
        applyAlg(n.p, k, A);
        n.solved |= 1ULL << k; n.cost += A.len; n.steps.push_back({(int16_t)k, (uint32_t)idx});
        any = true;
      }
    }
  }
  // returns (orbit, move code) steps; orbits left unsolved are reported in `unsolved`
  std::vector<std::pair<int, int>> solve(const std::vector<P> &start, uint64_t seed, uint64_t &unsolvedMask) const {
    const int g = start.size();
    const uint64_t all = g == 64 ? ~0ULL : (1ULL << g) - 1;
    std::vector<std::vector<JNode>> levels;
    JNode root{start, 0, 0, -1, {}};
    finishAll(root);
    levels.push_back({root});
    int best = 1 << 30, bestL = -1, bestN = -1;
    int topSc = -(1 << 30), topL = 0, topN = 0, lastImprove = 0;
    auto total = [&](const JNode &n) { int t = 0; for (int k = 0; k < g; k++) t += n.solved >> k & 1 ? 24 : fixedCount(n.p[k]); return t; };
    for (int lv = 0; lv < 2000; lv++) {
      auto &cur = levels[lv];
      if (cur.empty()) break;
      int minCost = 1 << 30;
      for (size_t i = 0; i < cur.size(); i++) {
        const JNode &n = cur[i];
        minCost = std::min(minCost, n.cost);
        if (n.solved == all && n.cost < best) best = n.cost, bestL = lv, bestN = i;
        int sc = o.mul * total(n) - 4 * n.cost;
        if (sc > topSc) topSc = sc, topL = lv, topN = i, lastImprove = lv;
      }
      if (minCost + 1 >= best) break;
      if (best == (1 << 30) && lv - lastImprove > o.stall) break;  // stalled: the caller finishes the rest
      struct Cand { int score; uint32_t node; int16_t orbit; int32_t alg; uint64_t tie; };
      auto better = [](const Cand &a, const Cand &b) { return a.score != b.score ? a.score > b.score : a.tie < b.tie; };
      int T = std::max(1, std::min(o.threads, (int)cur.size()));
      const size_t keep0 = (size_t)o.width * o.probe;
      std::vector<std::vector<Cand>> per(T);
      std::atomic<int> nextNode{0};
      std::atomic<long> nprobe{0}, nfin{0};
      auto work = [&](int t) {
        auto &out = per[t];
        int thr = -(1 << 30);  // candidates after (thr, thrTie) cannot reach the global top keep0
        uint64_t thrTie = ~0ULL;
        long np = 0, nf = 0;
        for (int ni; (ni = nextNode++) < (int)cur.size();) {
          const JNode &n = cur[ni];
          int base = total(n);
          for (int k = 0; k < g; k++) {
            if (n.solved >> k & 1) continue;
            const P &xp = n.p[k];
            const uint8_t *x = xp.data();
            int f0 = fixedCount(xp);
            uint32_t fm = fixMask(xp);
            int rest = o.mul * (base - f0);
            for (size_t a = 0; a < S.nb; a++) {
              const Alg &A = pool[a];
              int cost = n.cost + A.len;
              if (cost + 1 >= best) continue;
              const Delta &d = dl[a];
              int sc = f0 - __builtin_popcount(fm & d.gmask);
              for (int i = 0; i < d.n; i++) sc += x[d.dW[i]] == d.dG[i];
              int score = rest + o.mul * sc - 4 * cost;
              if (sc < 24 && 24 - sc <= maxSup && score + o.mul * (24 - sc) - 4 >= thr) {
                // would the finish table complete this orbit?  score it as finished
                np++;
                P y; for (int j = 0; j < 24; j++) y[j] = A.Ginv[x[A.W[j]]];
                int64_t idx = S.finRel.find(hashP(y));
                if (idx >= 0) {
                  const Alg F = finAlg(idx); bool ok = true;
                  for (int j = 0; j < 24 && ok; j++) ok = F.Ginv[y[F.W[j]]] == j;
                  if (ok) { score += o.mul * (24 - sc) - 4 * F.len; nf++; }
                }
              }
              if (score < thr) continue;
              uint64_t tie = mix(seed ^ ((uint64_t)ni << 40 | (uint64_t)k << 32 | (uint32_t)a));
              if (score == thr && tie >= thrTie) continue;
              out.push_back({score, (uint32_t)ni, (int16_t)k, (int32_t)a, tie});
              if (out.size() >= 4 * keep0 + 1024) {  // prune: keep the local top keep0 (strict order)
                std::nth_element(out.begin(), out.begin() + keep0 - 1, out.end(), better);
                thr = out[keep0 - 1].score; thrTie = out[keep0 - 1].tie;
                out.resize(keep0);
              }
            }
          }
        }
        nprobe += np; nfin += nf;
      };
      if (T == 1) work(0);
      else { std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(work, t); for (auto &x : th) x.join(); }
      g_probes += nprobe; g_finds += nfin;
      std::vector<Cand> cands;
      for (auto &v : per) cands.insert(cands.end(), v.begin(), v.end());
      size_t keep = std::min(cands.size(), keep0);
      std::partial_sort(cands.begin(), cands.begin() + keep, cands.end(), better);
      struct Mat { int score; JNode n; };
      std::vector<Mat> mats;
      Table seen; seen.init(keep + 16);
      for (size_t i = 0; i < keep; i++) {
        const JNode &pn = cur[cands[i].node];
        JNode c{pn.p, pn.solved, pn.cost + pool[cands[i].alg].len, (int)cands[i].node, {{cands[i].orbit, kPoolRef | (uint32_t)cands[i].alg}}};
        applyAlg(c.p, cands[i].orbit, pool[cands[i].alg]);
        uint64_t h = c.solved;
        for (int k = 0; k < g; k++) h = mix(h * 31 + hashP(c.p[k]));
        if (!seen.insert(h, 0)) continue;
        finishAll(c);
        mats.push_back({o.mul * total(c) - 4 * c.cost, std::move(c)});
      }
      // admit by score after finishing (finishes can reorder candidates)
      std::stable_sort(mats.begin(), mats.end(), [](const Mat &a, const Mat &b) { return a.score > b.score; });
      std::vector<JNode> next;
      for (auto &m : mats) {
        if (m.n.solved == all) { if (m.n.cost < best) { next.push_back(std::move(m.n)); } continue; }
        if ((int)next.size() < o.width) next.push_back(std::move(m.n));
      }
      levels.push_back(std::move(next));
    }
    int L = bestL >= 0 ? bestL : topL, N = bestL >= 0 ? bestN : topN;
    unsolvedMask = all & ~levels[L][N].solved;
    std::vector<Step> steps;
    for (int lv = L, ni = N; lv > 0; ni = levels[lv][ni].parent, lv--)
      for (int i = (int)levels[lv][ni].steps.size() - 1; i >= 0; i--) steps.push_back(levels[lv][ni].steps[i]);
    std::reverse(steps.begin(), steps.end());
    // root finishes come first
    std::vector<Step> rootSteps = levels[0][0].steps;
    steps.insert(steps.begin(), rootSteps.begin(), rootSteps.end());
    std::vector<std::pair<int, int>> mv;
    for (auto &st : steps) {
      const Alg A = finAlg(st.alg);
      for (int i = 0; i < A.len; i++) mv.push_back({st.orbit, A.mv[i]});
    }
    return mv;
  }
};


// ------------------------------------------------------------------ driver
// Pairs every wing orbit; orbit k is turned by slices at depth k + 2.  States
// are src-form permutations of the 24 wing slots (as xcube::wingorbits).
// Odd N: m = the middle edges (the reference).  Even N: cp = corner permutation
// parity.  Returns (orbit, code) moves, orbit -1 for face turns (code < 18).
struct Driver {
  Opts o;
  std::unique_ptr<Solver> S;
  int stalled = 0, fallbacks = 0;
  void init(int threads, int width, int group, bool odd) {
    o.LfCos = odd ? 0 : 5;  // the coset table is for even N's orbit 0 only
    o.threads = threads; o.width = width; o.group = group; o.fprobe = 8;
    { int e = 0; for (int j = 0; j < 24; j++) if (j < PARTNER[j]) { reps[e] = j; edgeOf[j] = edgeOf[PARTNER[j]] = e; e++; } }
    buildGens();
    for (int m = 18; m < 36; m++) for (int i = 0; i < 24; i++) if (gen[m][i] != i) adj1[i] |= 1u << gen[m][i];
    buildPool(std::max(o.Lb, o.Lpool));
    S.reset(new Solver(o));
  }
  std::vector<std::pair<int, int>> solve(std::vector<P> st, P m, bool odd, int cp, uint64_t seed) {
    const int M = st.size(), K0 = odd ? 0 : 1;
    std::vector<std::pair<int, int>> out;
    auto play = [&](int k, int c) {
      if (c < 18) {
        for (auto &x : st) x = compose(x, gen[c]);
        m = compose(m, gen[c]); cp ^= (c % 3 + 1) & 1;
        out.push_back({-1, c});
      } else { st[k] = compose(st[k], gen[c]); out.push_back({k, c}); }
    };
    auto ref = [&] { return odd ? m : st[0]; };
    if (!odd && M > 0) for (int c : S->solve({st[0], cp}, false, seed)) play(0, c);
    std::vector<int> left;
    if (M > K0) {
      Joint J(o, *S);
      int n = M - K0, ng = (n + std::max(1, o.group) - 1) / std::max(1, o.group), gs = (n + ng - 1) / ng;
      for (int k0 = K0; k0 < M; k0 += gs) {
        int k1 = std::min(M, k0 + gs);
        std::vector<P> g;
        for (int k = k0; k < k1; k++) g.push_back(compose(inverse(ref()), st[k]));
        uint64_t un = 0;
        for (auto &pr : J.solve(g, seed * 1000 + k0, un)) play(k0 + pr.first, pr.second);
        for (int k = k0; k < k1; k++) if (un >> (k - k0) & 1ULL) left.push_back(k);
      }
    }
    stalled += left.size();
    for (int k : left) {
      P x = compose(inverse(ref()), st[k]);
      std::vector<int> mv = S->finish2(x, o.Lpool);
      if (mv.empty()) { mv = S->solve({x, 0}, true, seed * 1000 + 777 + k); fallbacks++; }
      for (int c : mv) play(k, c);
    }
    // check: every orbit equals the reference, a paired even frame with the right parity
    P g = ref();
    bool ok = pairedCount(g) == 24 && !parity(g) && (odd || par12(g) == cp);
    for (auto &x : st) ok &= x == g;
    if (!ok) { fprintf(stderr, "frame-free wings: orbits not paired\n"); out.clear(); out.push_back({-2, 0}); }
    return out;
  }
};
}  // namespace fw
