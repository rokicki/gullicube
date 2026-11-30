// Experimental: wing pairing with the frame free (corners, middle edges and
// centres ignored).  The goal is reduction: every wing orbit paired, i.e. every
// orbit's state equals one common frame element g (a permutation of the 24 wing
// slots commuting with PARTNER), so a 3x3 solve can follow.
//
// Face turns preserve pairing (g -> gF for every orbit).
//   - reference: odd N, the middle edges m (moved by face turns only: middle
//     slices are not used); even N, orbit 0, solved first to "paired": its
//     state commutes with PARTNER, is even (no OLL parity) and its 12-edge
//     permutation parity equals the corner permutation parity (no PLL parity).
//   - every other orbit k: relative state p = g^-1 s_k; a move sequence with
//     wing effect W and face-only effect G maps p -> G^-1 p W; goal p = id.
//
// Modes:
//   sequential (default): orbits one after another, each a beam over a pool of
//     canonical sequences (faces + that orbit's slices, length <= Lb) scored
//     mul * (wings in place) - 4 * moves, with a finish table of every state one
//     pool sequence of length <= Lf solves.
//   skeleton (-skel T): after the reference, all orbits share one face-turn
//     skeleton (orbit 0's face turns, then T random face turns) and each orbit
//     only inserts its own slices.  A slice S inserted after face prefix Q acts
//     as the conjugate Q S Q^-1, so an orbit needs q * prod(Q_i S_i Q_i^-1) = id.
//     Per orbit: a beam over the skeleton slots (0..2 slices per slot), and a
//     table of every way to insert <= Lt slices into the last `tail` slots.
//     Orbits the skeleton does not solve are finished sequentially afterwards.
//
// Every solve is replayed on brobdicube's xcube (wing orbits) and checked.
//
//   freewings [-N n] [-b width] [-lb Lb] [-lf Lf] [-mul m] [-trials t] [-seed s] [-t threads]
//             [-skel T] [-sb width] [-tail t] [-lt Lt] [-v]
#include "freewings.h"
using namespace fw;

// ------------------------------------------------------------------ cost-bucketed joint beam
// Like Joint, but nodes are compared at equal move count: bucket c holds the
// nodes (and the light candidates) that have spent exactly c moves; the best
// `width` of each bucket by total wings in place are expanded into buckets
// c+1..c+Lb.  A finish found when a candidate is materialized moves the node to
// a later bucket.
struct JointB {
  const Opts &o;
  const Solver &S;
  JointB(const Opts &o_, const Solver &s_) : o(o_), S(s_) {}
  struct Step { int16_t orbit; uint32_t alg; };  // finish reference (finAlg)
  struct Node { std::vector<P> p; uint32_t solved; int cost, parent, total; std::vector<Step> steps; };
  struct Light { int score; uint32_t parent; int16_t orbit; int32_t alg; uint64_t tie; };
  static bool lightBetter(const Light &a, const Light &b) { return a.score != b.score ? a.score > b.score : a.tie < b.tie; }
  void finishAll(Node &n) const {
    for (bool any = true; any;) {
      any = false;
      for (size_t k = 0; k < n.p.size(); k++) {
        if (n.solved >> k & 1) continue;
        if (isId(n.p[k])) { n.solved |= 1u << k; continue; }
        int64_t idx = S.finRel.find(hashP(n.p[k]));
        if (idx < 0) continue;
        P y; const Alg A = finAlg(idx);
        for (int i = 0; i < 24; i++) y[i] = A.Ginv[n.p[k][A.W[i]]];
        if (!isId(y)) continue;
        Joint::applyAlg(n.p, k, A);
        n.solved |= 1u << k; n.cost += A.len; n.steps.push_back({(int16_t)k, (uint32_t)idx});
        any = true;
      }
    }
  }
  int totalOf(const Node &n) const {
    int t = 0;
    for (size_t k = 0; k < n.p.size(); k++) t += n.solved >> k & 1 ? 24 : fixedCount(n.p[k]);
    return t;
  }
  std::vector<std::pair<int, int>> solve(const std::vector<P> &start, uint64_t seed, uint32_t &unsolvedMask) const {
    const int g = start.size();
    const uint32_t all = g == 32 ? ~0u : (1u << g) - 1;
    const size_t K = (size_t)o.width * o.probe;
    std::vector<Node> store;
    std::vector<std::vector<Light>> light(1);
    std::vector<std::vector<uint32_t>> ready(1);
    auto grow = [&](size_t c) { if (light.size() <= c) { light.resize(c + 1); ready.resize(c + 1); } };
    {
      Node root{start, 0, 0, -1, 0, {}};
      finishAll(root);
      root.total = totalOf(root);
      store.push_back(root);
      grow(root.cost); ready[root.cost].push_back(0);
    }
    int best = 1 << 30; uint32_t bestId = 0;
    int topTotal = -1; uint32_t topId = 0; int lastImprove = 0;
    for (int c = 0; c < (int)light.size() && c < best; c++) {
      // 1. materialize the best light candidates of this bucket
      std::vector<Light> L;
      L.swap(light[c]);
      size_t take = std::min(L.size(), K);
      std::partial_sort(L.begin(), L.begin() + take, L.end(), lightBetter);
      Table seen; seen.init(take + ready[c].size() + 16);
      std::vector<uint32_t> here;
      auto hashNode = [&](const Node &n) { uint64_t h = n.solved; for (int k = 0; k < g; k++) h = mix(h * 31 + hashP(n.p[k])); return h; };
      for (uint32_t id : ready[c]) if (seen.insert(hashNode(store[id]), 0)) here.push_back(id);
      for (size_t i = 0; i < take; i++) {
        const Light &l = L[i];
        const Node &pn = store[l.parent];
        Node n{pn.p, pn.solved, c, (int)l.parent, 0, {{l.orbit, kPoolRef | (uint32_t)l.alg}}};
        Joint::applyAlg(n.p, l.orbit, pool[l.alg]);
        if (!seen.insert(hashNode(n), 0)) continue;
        finishAll(n);
        n.total = totalOf(n);
        store.push_back(std::move(n));
        uint32_t id = store.size() - 1;
        if (store[id].cost == c) here.push_back(id);
        else if (store[id].cost < best) { grow(store[id].cost); ready[store[id].cost].push_back(id); }
      }
      // 2. select this bucket's beam
      std::stable_sort(here.begin(), here.end(), [&](uint32_t a, uint32_t b) {
        if (store[a].total != store[b].total) return store[a].total > store[b].total;
        return mix(seed ^ a) < mix(seed ^ b);
      });
      if (here.size() > (size_t)o.width) here.resize(o.width);
      for (uint32_t id : here) {
        if (store[id].solved == all && c < best) { best = c; bestId = id; }
        if (store[id].total > topTotal) topTotal = store[id].total, topId = id, lastImprove = c;
      }
      if (c >= best) break;
      if (c - lastImprove > 24) break;  // stalled
      // 3. expand into later buckets (per thread: bounded candidate lists)
      int T = std::max(1, std::min(o.threads, (int)here.size()));
      const int Lb = o.Lb;
      std::vector<std::vector<std::vector<Light>>> per(T, std::vector<std::vector<Light>>(Lb + 1));
      std::atomic<int> nextNode{0};
      auto work = [&](int t) {
        auto &out = per[t];
        std::vector<int> weakest(Lb + 1, -(1 << 30));
        for (int qi; (qi = nextNode++) < (int)here.size();) {
          uint32_t id = here[qi];
          const Node &n = store[id];
          if (n.solved == all) continue;
          for (int k = 0; k < g; k++) {
            if (n.solved >> k & 1) continue;
            const uint8_t *x = n.p[k].data();
            int base = n.total - fixedCount(n.p[k]);
            for (size_t a = 0; a < S.nb; a++) {
              const Alg &A = pool[a];
              if (c + A.len >= best) continue;
              int sc = base;
              for (int j = 0; j < 24; j++) sc += x[A.W[j]] == A.G[j];
              if (sc < weakest[A.len]) continue;
              auto &v = out[A.len];
              v.push_back({sc, id, (int16_t)k, (int32_t)a, mix(seed ^ ((uint64_t)id << 40 | (uint64_t)k << 32 | (uint32_t)a))});
              if (v.size() >= 2 * K) {
                std::nth_element(v.begin(), v.begin() + K, v.end(), lightBetter);
                v.resize(K);
                weakest[A.len] = v.back().score;
                for (auto &l : v) weakest[A.len] = std::min(weakest[A.len], l.score);
              }
            }
          }
        }
      };
      if (T == 1) work(0);
      else { std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(work, t); for (auto &x : th) x.join(); }
      for (int len = 1; len <= Lb; len++) {
        grow(c + len);
        auto &dst = light[c + len];
        for (int t = 0; t < T; t++) dst.insert(dst.end(), per[t][len].begin(), per[t][len].end());
        if (dst.size() > 2 * K) {
          std::nth_element(dst.begin(), dst.begin() + K, dst.end(), lightBetter);
          dst.resize(K);
        }
      }
    }
    uint32_t endId = best < (1 << 30) ? bestId : topId;
    unsolvedMask = all & ~store[endId].solved;
    std::vector<Step> steps;
    for (int64_t id = endId; id >= 0; id = store[id].parent)
      for (int i = (int)store[id].steps.size() - 1; i >= 0; i--) steps.push_back(store[id].steps[i]);
    std::reverse(steps.begin(), steps.end());
    std::vector<std::pair<int, int>> mv;
    for (auto &st : steps) {
      const Alg A = finAlg(st.alg);
      for (int i = 0; i < A.len; i++) mv.push_back({st.orbit, A.mv[i]});
    }
    return mv;
  }
};

// ------------------------------------------------------------------ skeleton
// Extension E: T face turns.  Slots of E: e = 0..T (after e turns).  Everything
// below is in E coordinates; an orbit whose skeleton starts with face prefix F0
// works with q' = F0^-1 q F0 (a global relabel).
struct Skeleton {
  const Opts &o;
  std::vector<int> E;                 // face move codes
  std::vector<P> Q;                   // Q[e] = product of E[0..e)
  std::vector<std::vector<int>> combos;  // 1..2 slice moves, canonical
  std::vector<std::vector<P>> Y;      // Y[e][c] = Q[e] S_c Q[e]^-1
  Table tail;                         // inverse product -> packed insertion list
  int cut = 0;                        // tail slots cut..T
  Skeleton(const Opts &o_, std::mt19937_64 &rng) : o(o_) {
    int prev = -1;
    while ((int)E.size() < o.skel) {
      int m = rng() % 18;
      if (!canonNext(prev, m)) continue;
      E.push_back(m); prev = m;
    }
    Q.push_back(ident());
    for (int m : E) Q.push_back(compose(Q.back(), gen[m]));
    for (int a = 18; a < 36; a++) {
      combos.push_back({a});
      for (int b = 18; b < 36; b++) if (canonNext(a, b)) combos.push_back({a, b});
    }
    Y.resize(E.size() + 1);
    for (size_t e = 0; e <= E.size(); e++)
      for (auto &c : combos) {
        P s = ident();
        for (int m : c) s = compose(s, gen[m]);
        Y[e].push_back(conj(Q[e], s));
      }
    cut = std::max(0, (int)E.size() - o.tail);
    // tail table: <= Lt single slices into slots cut..T, slots non-decreasing,
    // canonical within a slot; key = hash of the inverse product (the q it solves)
    size_t est = 1;
    for (int i = 0; i < o.Lt; i++) est *= 18 * (o.tail + 1);
    tail.init(std::min<size_t>(est, 60000000));
    tail.insert(hashP(ident()), 0);
    for (int L = 1; L <= o.Lt; L++) {
      std::function<void(int, int, int, const P &, uint64_t)> rec = [&](int d, int slot, int prevm, const P &prod, uint64_t pack) {
        if (d == L) { tail.insert(hashP(inverse(prod)), pack | (uint64_t)L << 60); return; }
        for (int e = slot; e <= (int)E.size(); e++)
          for (int m = 18; m < 36; m++) {
            if (e == slot && !canonNext(prevm, m)) continue;
            P x = compose(prod, conj(Q[e], gen[m]));
            rec(d + 1, e, m, x, pack | (uint64_t)((e << 5) | (m - 18)) << (12 * d));
          }
      };
      rec(0, cut, -1, ident(), 0);
    }
    fprintf(stderr, "  skeleton T=%d, tail slots %d..%d, tail table %zu slots\n", (int)E.size(), cut, (int)E.size(), tail.k.size());
  }
  // Insertions found for one orbit: (slot e, slice move code), in order.
  using Ins = std::vector<std::pair<int, int>>;
  bool tailLookup(const P &q, Ins &out) const {
    int64_t v = tail.find(hashP(q));
    if (v < 0) return false;
    int L = v >> 60;
    P x = q;
    Ins r;
    for (int d = 0; d < L; d++) {
      int w = v >> (12 * d) & 0xfff, e = w >> 5, m = 18 + (w & 31);
      r.push_back({e, m});
      x = compose(x, conj(Q[e], gen[m]));
    }
    if (!isId(x)) return false;  // hash collision
    out = r;
    return true;
  }
  // beam over slots 0..cut for one orbit, q in E coordinates
  bool solve(const P &q0, Ins &best, uint64_t seed) const {
    struct Node { P q; int cost, parent, combo; };
    std::vector<std::vector<Node>> levels;  // levels[e] = nodes before inserting at slot e
    levels.push_back({{q0, 0, -1, -1}});
    int bestCost = 1 << 30; int bestE = -1, bestN = -1; Ins bestTail;
    auto check = [&](int e, int ni) {
      Ins t;
      const Node &n = levels[e][ni];
      if (tailLookup(n.q, t) && n.cost + (int)t.size() < bestCost) { bestCost = n.cost + t.size(); bestE = e; bestN = ni; bestTail = t; }
    };
    for (int e = 0; e <= cut; e++) {
      auto &cur = levels[e];
      for (size_t i = 0; i < cur.size(); i++) check(e, i);
      if (e == cut) break;
      struct Cand { int score; uint32_t node; int combo; uint64_t tie; };
      std::vector<Cand> all;
      for (size_t ni = 0; ni < cur.size(); ni++) {
        const Node &n = cur[ni];
        all.push_back({o.mul * relScore(n.q) - 4 * n.cost, (uint32_t)ni, -1, mix(seed ^ hashP(n.q))});
        for (size_t c = 0; c < combos.size(); c++) {
          int cost = n.cost + combos[c].size();
          if (cost >= bestCost) continue;
          P y = compose(n.q, Y[e][c]);
          all.push_back({o.mul * relScore(y) - 4 * cost, (uint32_t)ni, (int)c, mix(seed ^ hashP(y))});
        }
      }
      size_t keep = std::min(all.size(), (size_t)o.swidth * 4);
      std::partial_sort(all.begin(), all.begin() + keep, all.end(), [](const Cand &a, const Cand &b) {
        return a.score != b.score ? a.score > b.score : a.tie < b.tie;
      });
      std::vector<Node> next;
      Table seen; seen.init(keep + 16);
      for (size_t i = 0; i < keep && (int)next.size() < o.swidth; i++) {
        const Node &n = cur[all[i].node];
        int c = all[i].combo;
        P y = c < 0 ? n.q : compose(n.q, Y[e][c]);
        if (!seen.insert(hashP(y), 0)) continue;
        next.push_back({y, n.cost + (c < 0 ? 0 : (int)combos[c].size()), (int)all[i].node, c});
      }
      levels.push_back(std::move(next));
    }
    if (o.verbose > 1) {
      int bf = 0; for (auto &n : levels[cut]) bf = std::max(bf, fixedCount(n.q));
      int mc = 99; for (auto &n : levels[cut]) if (fixedCount(n.q) == bf) mc = std::min(mc, n.cost);
      fprintf(stderr, "    orbit beam: best fixed at cut %d (cost %d), found %d\n", bf, mc, bestE >= 0 ? bestCost : -1);
    }
    bool exact = bestE >= 0;
    if (!exact) {  // best-scoring node at the cut; finished sequentially later
      int bs = -(1 << 30);
      for (size_t i = 0; i < levels[cut].size(); i++) {
        int sc = o.mul * relScore(levels[cut][i].q) - 4 * levels[cut][i].cost;
        if (sc > bs) bs = sc, bestE = cut, bestN = i;
      }
      bestTail.clear();
    }
    Ins r;
    for (int e = bestE, ni = bestN; e > 0; ni = levels[e][ni].parent, e--) {
      int c = levels[e][ni].combo;
      if (c >= 0) for (int i = (int)combos[c].size() - 1; i >= 0; i--) r.push_back({e - 1, combos[c][i]});
    }
    std::reverse(r.begin(), r.end());
    r.insert(r.end(), bestTail.begin(), bestTail.end());
    best = r;
    return exact;
  }
};

// ------------------------------------------------------------------ whole-cube moves
struct GM { int dep, face, tw; };
static int simplifyLen(std::vector<GM> s) {  // merge commuting same-axis runs
  for (bool changed = true; changed;) {
    std::vector<GM> out;
    for (size_t i = 0; i < s.size();) {
      int ax = std::min(s[i].face, oppface[s[i].face]);
      size_t j = i;
      while (j < s.size() && std::min(s[j].face, oppface[s[j].face]) == ax) j++;
      std::vector<GM> run;
      for (size_t k = i; k < j; k++) {
        bool found = false;
        for (auto &r : run) if (r.dep == s[k].dep && r.face == s[k].face) { r.tw = (r.tw + s[k].tw) & 3; found = true; }
        if (!found) run.push_back(s[k]);
      }
      for (auto &r : run) if (r.tw) out.push_back(r);
      i = j;
    }
    changed = out.size() != s.size();
    s.swap(out);
  }
  return s.size();
}

int main(int argc, char **argv) {
  Opts o;
  g_verbose = true;
  int N = 10, trials = 10; uint64_t seed = 1;
  o.threads = std::max(1u, std::thread::hardware_concurrency());
  for (int i = 1; i < argc; i++) {
    std::string a = argv[i];
    auto nxt = [&] { return atoi(argv[++i]); };
    if (a == "-N") N = nxt();
    else if (a == "-b") o.width = nxt();
    else if (a == "-lb") o.Lb = nxt();
    else if (a == "-lf") o.Lf = nxt();
    else if (a == "-lfc") o.LfCos = nxt();
    else if (a == "-lp") o.Lpool = nxt();
    else if (a == "-load") o.relLoad = atof(argv[++i]);
    else if (a == "-mul") o.mul = nxt();
    else if (a == "-trials") trials = nxt();
    else if (a == "-seed") seed = nxt();
    else if (a == "-t") o.threads = nxt();
    else if (a == "-skel") o.skel = nxt();
    else if (a == "-sb") o.swidth = nxt();
    else if (a == "-tail") o.tail = nxt();
    else if (a == "-lt") o.Lt = nxt();
    else if (a == "-v") o.verbose++;
    else if (a == "-probe") o.probe = nxt();
    else if (a == "-near") g_near = nxt();
    else if (a == "-xs") o.xS = nxt();
    else if (a == "-xla") o.xLa = nxt();
    else if (a == "-xbeam") o.xbeam = nxt();
    else if (a == "-group") o.group = nxt();
    else if (a == "-cb") o.cb = nxt();
    else if (a == "-fp") o.fprobe = nxt();
    else if (a == "-stall") o.stall = nxt();
    else if (a == "-f2") o.f2 = nxt();
    else if (a == "-score") g_score = nxt();
    else { fprintf(stderr, "unknown option %s\n", a.c_str()); return 1; }
  }
  if (N < 4) { fprintf(stderr, "N >= 4\n"); return 1; }
  { int e = 0; for (int j = 0; j < 24; j++) if (j < PARTNER[j]) { reps[e] = j; edgeOf[j] = edgeOf[PARTNER[j]] = e; e++; } }
  const bool odd = N & 1;
  const int M = (N - 2) / 2;            // wing orbits
  const int K0 = odd ? 0 : 1;           // orbits solved before the skeleton (the even reference)
  double t0 = now();
  buildGens();
  for (int m = 18; m < 36; m++) for (int i = 0; i < 24; i++) if (gen[m][i] != i) adj1[i] |= 1u << gen[m][i];
  buildPool(std::max(o.Lb, o.Lpool));
  if (o.xS) mineSmall(o.xS, o.xLa, o.threads);
  Solver S(o);
  std::mt19937_64 rng(seed);
  std::unique_ptr<Skeleton> SK;
  if (o.skel) SK.reset(new Skeleton(o, rng));
  if (getenv("COV3")) {
    std::vector<int> best(24 * 24 * 24, 99); int have = 0; int hist[8] = {0};
    for (auto &a : pool) {
      P D = compose(a.W, a.Ginv);  // W G^-1
      int mv[3], n = 0; bool ok = true;
      for (int j = 0; j < 24; j++) if (D[j] != j) { if (n == 3) { ok = false; break; } mv[n++] = j; }
      if (!ok || n != 3) continue;
      int x = mv[0], z = D[x], w = D[z];
      int key = (x * 24 + z) * 24 + w;
      if (best[key] == 99) have++;
      best[key] = std::min<int>(best[key], a.len);
    }
    for (int k = 0; k < 24 * 24 * 24; k++) if (best[k] < 99) hist[best[k]]++;
    fprintf(stderr, "3-cycles covered (of 2024 x 3 rotations = 6072 keys): %d;", have);
    for (int l = 0; l < 8; l++) fprintf(stderr, " len%d:%d", l, hist[l]);
    fprintf(stderr, "\n");
    return 0;
  }
  fprintf(stderr, "  setup %.1fs\n", now() - t0);
  long totFaces = 0, totRaw = 0, totSimp = 0, totRef = 0, totSkelSl = 0, totFall = 0, nFall = 0;
  double tsum = 0;
  for (int tr = 0; tr < trials; tr++) {
    xcube cube(M, M, 'U');  // wing orbits behave the same for odd N (middle edges tracked abstractly)
    for (int k = 0; k < M; k++) {
      std::vector<uint8_t> v(24); for (int j = 0; j < 24; j++) v[j] = j;
      std::shuffle(v.begin(), v.end(), rng);
      for (int j = 0; j < 24; j++) cube.wingorbits[k].a[j] = v[j];
    }
    // odd N: middle edges m, a random frame element (12-edge permutation, even flips)
    P m = ident();
    if (odd) {
      std::vector<int> pe(12); for (int e = 0; e < 12; e++) pe[e] = e;
      std::shuffle(pe.begin(), pe.end(), rng);
      int flips = 0;
      for (int e = 0; e < 12; e++) {
        int f = e < 11 ? rng() & 1 : flips & 1;
        flips += f;
        int a = reps[e], b = PARTNER[a], c = reps[pe[e]], d = PARTNER[c];
        if (f) std::swap(c, d);
        m[a] = c; m[b] = d;
      }
    }
    int cp = rng() & 1;  // corner permutation parity (even N)
    std::vector<GM> all;
    auto play = [&](int dep, int code) {  // code: 0..17 face, 18..35 slice at depth dep
      GM g{code >= 18 ? dep : 1, code % 18 / 3, code % 3 + 1};
      domove({g.dep, (short)g.face, (short)g.tw}, cube, true);
      if (code < 18) { m = compose(m, gen[code]); cp ^= g.tw & 1; }
      all.push_back(g);
    };
    auto orbitState = [&](int k) { P s; for (int j = 0; j < 24; j++) s[j] = cube.wingorbits[k].a[j]; return s; };
    auto ref = [&]() { return odd ? m : orbitState(0); };
    std::vector<int> per(M, 0);
    double ts = now();
    // 1. even reference: orbit 0
    std::vector<int> mv0;
    if (!odd) {
      mv0 = S.solve({orbitState(0), cp}, false, seed * 1000 + tr * 64);
      if (!mv0.empty() && mv0[0] < 0) { fprintf(stderr, "orbit 0: no solution\n"); return 1; }
    }
    std::vector<int> fallback;
    if (o.group) {
      for (int c : mv0) play(2, c);
      per[0] = mv0.size(); totRef += mv0.size();
      Joint J(o, S);
      JointB JB(o, S);
      for (int k0 = K0; k0 < M; k0 += o.group) {
        int k1 = std::min(M, k0 + o.group);
        std::vector<P> st;
        for (int k = k0; k < k1; k++) st.push_back(compose(inverse(ref()), orbitState(k)));
        uint64_t un = 0; uint32_t un32 = 0;
        auto mv = o.cb ? JB.solve(st, seed * 1000 + tr * 64 + k0, un32) : J.solve(st, seed * 1000 + tr * 64 + k0, un);
        if (o.cb) un = un32;
        for (auto &pr : mv) { play(k0 + pr.first + 2, pr.second); per[k0 + pr.first]++; }
        for (int k = k0; k < k1; k++) if (un >> (k - k0) & 1ULL) fallback.push_back(k), nFall++;
      }
    } else if (!SK) {
      for (int c : mv0) play(2, c);
      per[0] = mv0.size(); totRef += mv0.size();
      for (int k = K0; k < M; k++) fallback.push_back(k);
    } else {
      // skeleton = orbit 0's moves (its face turns F0), then E.  For orbit k:
      // q0 = R^-1 g0^-1 s_k with R = W0 F0^-1 (identity for odd N, g0 = m).
      P W0 = ident(), F0 = ident();
      for (int c : mv0) { W0 = compose(W0, gen[c]); if (c < 18) F0 = compose(F0, gen[c]); }
      P R = compose(W0, inverse(F0)), g0 = ref();
      std::vector<Skeleton::Ins> ins(M);
      std::vector<char> ok(M, 0);
      std::atomic<int> nextK{K0};
      std::vector<std::thread> th;
      for (int t = 0; t < std::min(o.threads, M); t++)
        th.emplace_back([&] {
          for (int k; (k = nextK++) < M;) {
            P q0 = compose(inverse(R), compose(inverse(g0), orbitState(k)));
            P qE = compose(compose(inverse(F0), q0), F0);  // E coordinates
            ok[k] = SK->solve(qE, ins[k], seed * 7777 + tr * 64 + k);
          }
        });
      for (auto &x : th) x.join();
      // emit: orbit 0's moves, then E with every orbit's insertions
      for (int c : mv0) play(2, c);
      per[0] = mv0.size(); totRef += mv0.size();
      for (int e = 0; e <= (int)SK->E.size(); e++) {
        for (int k = K0; k < M; k++)
          for (auto &pr : ins[k]) if (pr.first == e) { play(k + 2, pr.second); per[k]++; totSkelSl++; }
        if (e < (int)SK->E.size()) play(1, SK->E[e]);
      }
      for (int k = K0; k < M; k++) if (!ok[k]) fallback.push_back(k);
    }
    // 2. remaining orbits sequentially, relative to the reference
    for (int k : fallback) {
      P x = compose(inverse(ref()), orbitState(k));
      std::vector<int> mv;
      if (o.group && o.f2) {  // near-solved leftovers of the joint beam: exhaustive two-part finish
        mv = S.finish2(x, 4);
        if (mv.empty() && o.f2 > 1) mv = S.finish2(x, 5);
      }
      if (mv.empty()) mv = S.solve({x, 0}, true, seed * 1000 + tr * 64 + k);
      if (getenv("STALLDBG") && o.group) {
        int c[25] = {0}; P v = x; bool seen[24] = {0};
        for (int j = 0; j < 24; j++) if (!seen[j]) { int l = 0; for (int y = j; !seen[y]; y = v[y]) seen[y] = 1, l++; c[l]++; }
        fprintf(stderr, "stalled orbit %d: fixed %d parity %d cycles", k, fixedCount(x), parity(x));
        for (int l = 2; l <= 24; l++) if (c[l]) fprintf(stderr, " %dx%d", c[l], l);
        fprintf(stderr, " -> %zu moves\n", mv.size());
      }
      if (getenv("PROFILE")) {  // wings in place after each move of the solution
        Solver::St st{x, 0};
        int nfc = 0; for (int c : mv) nfc += c < 18;
        fprintf(stderr, "faces %d of %d\n", nfc, (int)mv.size());
        fprintf(stderr, "profile:");
        for (int c : mv) { Solver::applyMove(st, c); fprintf(stderr, " %d", fixedCount(st.x)); }
        fprintf(stderr, "\n");
      }
      if (!mv.empty() && mv[0] < 0) { fprintf(stderr, "orbit %d: no solution\n", k); return 1; }
      for (int c : mv) play(k + 2, c);
      per[k] += mv.size();
      if (SK) totFall += mv.size(), nFall++;
      else if (o.group) totFall += mv.size();
    }
    double dt = now() - ts;
    tsum += dt;
    // check: every orbit equals the reference, which is a paired, even frame (no OLL / PLL parity)
    P g = ref();
    bool ok = pairedCount(g) == 24 && !parity(g) && (odd || par12(g) == cp);
    for (int k = 0; k < M; k++) ok &= orbitState(k) == g;
    int raw = all.size(), simp = simplifyLen(all);
    for (auto &g : all) totFaces += g.dep == 1;
    totRaw += raw; totSimp += simp;
    if (o.verbose || !ok) {
      printf("trial %d: %s  per orbit", tr, ok ? "PAIRED" : "FAILED");
      for (int c : per) printf(" %d", c);
      if (SK) printf(" + skeleton %zu", SK->E.size());
      printf("  total %d (%d simplified)  %.2fs\n", raw, simp, dt);
    }
    if (!ok) return 1;
    fflush(stdout);
  }
  printf("N=%d M=%d b %d Lb %d Lf %d mul %d near %d", N, M, o.width, o.Lb, o.Lf, o.mul, g_near);
  if (SK) printf(" skel %d sb %d tail %d Lt %d", o.skel, o.swidth, o.tail, o.Lt);
  printf(":  %.2f moves/orbit (%.2f faces), total %.1f, %.2fs/solve", (double)totRaw / trials / M,
         (double)totFaces / trials / M, (double)totSimp / trials, tsum / trials);
  if (!odd) printf("  [orbit0 %.2f]", (double)totRef / trials);
  if (o.group) printf("  [group %d: %ld orbits finished by fallback, %.1f moves each]", o.group, nFall, nFall ? (double)totFall / nFall : 0.0);
  if (SK) printf("  [skel slices %.2f/orbit, %ld fallbacks avg %.1f]", (double)totSkelSl / trials / std::max(1, M - K0), nFall,
                 nFall ? (double)totFall / nFall : 0.0);
  if (o.group) printf("  [probes %.1fM finds %.1fk]", g_probes / 1e6 / trials, g_finds / 1e3 / trials);
  printf("  [beam fallbacks %d]\n", S.fallbacks);
}
