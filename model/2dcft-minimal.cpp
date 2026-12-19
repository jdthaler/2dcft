// 2dcft-minimal.cpp — the unitary minimal models (2dcft-minimal.h).

#include "2dcft-minimal.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

#include "2dcft-fdlibm.h"

namespace cft::model::minimal {

namespace fd = ::cft::fdlibm;

namespace {

constexpr double PI = 3.14159265358979323846264338327950288;
constexpr int KEEP = 32;         // levels kept for each label (more are summed when asked)
constexpr int M_MIN = 3, M_MAX = 30;

// The Kac table of M(m + 1, m).
struct Kac {
  int m = 0, p = 0, pp = 0;
  double c = 0, norm = 0;
  std::vector<int> r, s, index; // index[(m + 1)r + s]: the label of (r, s) or its partner
  std::vector<double> h;
  std::vector<std::array<double, KEEP + 1>> d;
  std::vector<double> sinR, sinS;
  double rocha(int a, int N) const {
    const int x = p * r[a] - pp * s[a], y = p * r[a] + pp * s[a], rs = r[a] * s[a];
    double sum = 0;
    const int nmax = 2 + static_cast<int>(std::sqrt((N + 1.0) / (static_cast<double>(p) * pp)));
    for (int n = -nmax; n <= nmax; n++) {
      const long long base = static_cast<long long>(p) * pp * n * n;
      const long long A = base + static_cast<long long>(n) * x, B = base + static_cast<long long>(n) * y + rs;
      if (A <= N) sum += partitions(static_cast<int>(N - A));
      if (B <= N) sum -= partitions(static_cast<int>(N - B));
    }
    return sum;
  }
  void build(int mm) {
    m = mm; p = m + 1; pp = m;
    c = 1 - 6.0 / (static_cast<double>(p) * pp);
    norm = 2 * std::sqrt(2.0 / (static_cast<double>(p) * pp));
    index.assign((m + 1) * (m + 1), -1);
    for (int rr = 1; rr <= m - 1; rr++)
      for (int ss = 1; ss <= m; ss++) {
        if (index[(m + 1) * rr + ss] >= 0) continue;
        const int a = static_cast<int>(r.size());
        r.push_back(rr); s.push_back(ss);
        const double x = static_cast<double>(p) * rr - static_cast<double>(pp) * ss;
        h.push_back((x * x - 1) / (4.0 * p * pp));
        index[(m + 1) * rr + ss] = a;
        index[(m + 1) * (m - rr) + (m + 1 - ss)] = a;
      }
    d.resize(r.size());
    for (std::size_t a = 0; a < r.size(); a++)
      for (int N = 0; N <= KEEP; N++) d[a][N] = rocha(static_cast<int>(a), N);
    sinR.resize((m - 1) * (m - 1));
    sinS.resize(m * m);
    for (int i = 1; i <= m - 1; i++)
      for (int j = 1; j <= m - 1; j++) sinR[(i - 1) * (m - 1) + (j - 1)] = fd::sin(PI * p * i * j / pp);
    for (int i = 1; i <= m; i++)
      for (int j = 1; j <= m; j++) sinS[(i - 1) * m + (j - 1)] = fd::sin(PI * pp * i * j / p);
  }
  int label(int rr, int ss) const { return index[(m + 1) * rr + ss]; }
  double S(int a, int b) const {
    const int sign = ((1 + s[a] * r[b] + r[a] * s[b]) & 1) ? -1 : 1;
    return norm * sign * sinR[(r[a] - 1) * (m - 1) + (r[b] - 1)] * sinS[(s[a] - 1) * m + (s[b] - 1)];
  }
};

// An SU(2) modular invariant of Coxeter number hc (level hc − 2): N[λ][λ′], 1 ≤ λ, λ′ ≤ hc − 1
// (Cappelli, Itzykson and Zuber).
std::vector<int> su2(char kind, int hc) {
  std::vector<int> N(hc * hc, 0);
  auto add = [&](int a, int b, int k) { N[a * hc + b] += k; };
  auto block = [&](std::initializer_list<int> B) { for (int a : B) for (int b : B) add(a, b, 1); };
  if (kind == 'A') {
    for (int l = 1; l < hc; l++) add(l, l, 1);
  } else if (kind == 'D') {
    if (hc % 4 == 2) { // D_{2ρ+2}, level 4ρ
      const int rho = (hc - 2) / 4;
      for (int l = 1; l <= 2 * rho - 1; l += 2) for (int a : {l, hc - l}) for (int b : {l, hc - l}) add(a, b, 1);
      add(2 * rho + 1, 2 * rho + 1, 2);
    } else { // D_{2ρ+1}, level 4ρ − 2
      const int rho = hc / 4;
      for (int l = 1; l < hc; l += 2) add(l, l, 1);
      add(2 * rho, 2 * rho, 1);
      for (int l = 2; l <= 2 * rho - 2; l += 2) { add(l, hc - l, 1); add(hc - l, l, 1); }
    }
  } else if (hc == 12) { // E₆
    block({1, 7}); block({4, 8}); block({5, 11});
  } else if (hc == 18) { // E₇
    block({1, 17}); block({5, 13}); block({7, 11}); block({9});
    for (int a : {3, 15}) { add(a, 9, 1); add(9, a, 1); }
  } else if (hc == 30) { // E₈
    block({1, 11, 19, 29}); block({7, 13, 17, 23});
  }
  return N;
}

// The graph of a D or E invariant, whose nodes name the model's boundary states (Behrend, Pearce, Petkova and
// Zuber): D_n (Coxeter number 2n − 2) a chain of nodes 1 … n − 2 with n − 1 and n both on n − 2; E₆, E₇, E₈ a
// chain 1 … n − 1 with n on n − 3 (node 1, the end of the longest leg, the identity's). Its adjacency matrix's
// eigenvalues are 2cos(πλ/h) over its exponents λ (with D_even's h/2 twice); share[a·h + λ] is node a's share of
// λ's eigenvectors, Σ|ψ_a^λ|² over them (0 where λ is no exponent), whatever basis a repeated one's takes.
struct Graph {
  int hc = 0, nodes = 0;
  std::vector<double> share;
};
Graph graphOf(char series, int hc) {
  Graph G;
  G.hc = hc;
  const int n = series == 'D' ? hc / 2 + 1 : hc == 12 ? 6 : hc == 18 ? 7 : 8;
  G.nodes = n;
  std::vector<double> A(n * n, 0.0), V(n * n, 0.0);
  const auto link = [&](int a, int b) { A[a * n + b] = A[b * n + a] = 1; };
  if (series == 'D') { for (int a = 0; a + 1 < n - 2; a++) link(a, a + 1); link(n - 3, n - 2); link(n - 3, n - 1); }
  else { for (int a = 0; a + 1 < n - 1; a++) link(a, a + 1); link(n - 4, n - 1); }
  // its eigenvectors, by Jacobi's rotations (V's columns)
  for (int a = 0; a < n; a++) V[a * n + a] = 1;
  for (int sweep = 0; sweep < 100; sweep++) {
    double off = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) off += A[a * n + b] * A[a * n + b];
    if (off < 1e-30) break;
    for (int a = 0; a < n; a++)
      for (int b = a + 1; b < n; b++) {
        const double apq = A[a * n + b];
        if (std::abs(apq) < 1e-300) continue;
        const double theta = (A[b * n + b] - A[a * n + a]) / (2 * apq);
        const double t = (theta >= 0 ? 1 : -1) / (std::abs(theta) + std::sqrt(theta * theta + 1));
        const double c = 1 / std::sqrt(t * t + 1), sn = t * c;
        for (int k = 0; k < n; k++) { // A ← Jᵀ A J
          const double x = A[k * n + a], y = A[k * n + b];
          A[k * n + a] = c * x - sn * y; A[k * n + b] = sn * x + c * y;
        }
        for (int k = 0; k < n; k++) {
          const double x = A[a * n + k], y = A[b * n + k];
          A[a * n + k] = c * x - sn * y; A[b * n + k] = sn * x + c * y;
        }
        for (int k = 0; k < n; k++) {
          const double x = V[k * n + a], y = V[k * n + b];
          V[k * n + a] = c * x - sn * y; V[k * n + b] = sn * x + c * y;
        }
      }
  }
  G.share.assign(n * hc, 0.0);
  for (int e = 0; e < n; e++) {
    int best = 1;
    for (int l = 2; l < hc; l++)
      if (std::abs(A[e * n + e] - 2 * fd::cos(PI * l / hc)) < std::abs(A[e * n + e] - 2 * fd::cos(PI * best / hc))) best = l;
    for (int a = 0; a < n; a++) G.share[a * hc + best] += V[a * n + e] * V[a * n + e];
  }
  return G;
}

struct Model {
  const Kac *K = nullptr;
  char series = 'A';
  std::vector<Pair> pairs;
  double gap = 1;
  int lightest = 0, vacuum = 0;
  char side = 0; // a D or E model's: the side its graph is on, 'r' (Coxeter number m) or 's' (m + 1)
  Graph graph;
};

struct Catalog {
  Kac kac[M_MAX + 1];
  Model model[MINIMALS];
  Catalog() {
    for (int m = M_MIN; m <= M_MAX; m++) kac[m].build(m);
    int t = 0;
    for (int m = M_MIN; m <= M_MAX; m++) {
      for (char series : {'A', 'D', 'E'}) {
        const int p = m + 1, pp = m;
        if (series == 'D' && m < 5) continue;
        const bool eS = p == 12 || p == 18 || p == 30, eR = pp == 12 || pp == 18 || pp == 30;
        if (series == 'E' && !eS && !eR) continue;
        Model &M = model[t++];
        M.K = &kac[m]; M.series = series;
        // the invariant on the side whose Coxeter number allows it (D: even; E: 12, 18, 30), A on the other
        const bool onS = series == 'D' ? p % 2 == 0 : eS;
        const std::vector<int> Nr = su2(series == 'A' || onS ? 'A' : series, pp), Ns = su2(series == 'A' || !onS ? 'A' : series, p);
        std::map<std::pair<int, int>, double> z;
        for (int r1 = 1; r1 < pp; r1++) for (int r2 = 1; r2 < pp; r2++) {
          const int nr = Nr[r1 * pp + r2];
          if (!nr) continue;
          for (int s1 = 1; s1 < p; s1++) for (int s2 = 1; s2 < p; s2++) {
            const int ns = Ns[s1 * p + s2];
            if (ns) z[{kac[m].label(r1, s1), kac[m].label(r2, s2)}] += 0.5 * nr * ns;
          }
        }
        double best = 1e300;
        for (const auto &[ab, mult] : z) {
          M.pairs.push_back({ab.first, ab.second, mult});
          const double delta = kac[m].h[ab.first] + kac[m].h[ab.second];
          // the lightest, a scalar where one is as light
          if (delta > 1e-12 && (delta < best - 1e-12 || (std::abs(delta - best) <= 1e-12 && ab.first == ab.second))) { best = delta; M.lightest = ab.first; }
        }
        M.gap = best;
        M.vacuum = kac[m].label(1, 1);
        if (series != 'A') { M.side = onS ? 's' : 'r'; M.graph = graphOf(series, onS ? p : pp); }
      }
    }
  }
};
const Catalog &catalog() { static const Catalog c; return c; }
const Model &model(Theory t) { return catalog().model[t - MINIMAL0]; }

} // namespace

bool is(Theory t) { return t >= MINIMAL0 && t < MINIMAL0 + MINIMALS; }
int mOf(Theory t) { return model(t).K->m; }
char seriesOf(Theory t) { return model(t).series; }
double c(Theory t) { return model(t).K->c; }
int labels(Theory t) { return static_cast<int>(model(t).K->h.size()); }
double h(Theory t, int a) { return model(t).K->h[a]; }
double level(Theory t, int a, int N) {
  const Kac &K = *model(t).K;
  if (N < 0) return 0;
  return N <= KEEP ? K.d[a][N] : K.rocha(a, N);
}
const std::vector<Pair> &pairs(Theory t) { return model(t).pairs; }
double gap(Theory t) { return model(t).gap; }
int lightest(Theory t) { return model(t).lightest; }
double S(Theory t, int a, int b) { return model(t).K->S(a, b); }
int vacuum(Theory t) { return model(t).vacuum; }
int kacR(Theory t, int a) { return model(t).K->r[a]; }
int kacS(Theory t, int a) { return model(t).K->s[a]; }
int label(Theory t, int r, int s) {
  const Kac &K = *model(t).K;
  return K.label(std::clamp(r, 1, K.m - 1), std::clamp(s, 1, K.m));
}
char graphSide(Theory t) { return model(t).side; }
int nodes(Theory t) { return model(t).graph.nodes; }
double graphShare(Theory t, int a, int l) {
  const Graph &G = model(t).graph;
  return a >= 1 && a <= G.nodes && l >= 1 && l < G.hc ? G.share[(a - 1) * G.hc + l] : 0;
}
double boundaryWeight(Theory t, int r, int s, int j) {
  const Model &M = model(t);
  const Kac &K = *M.K;
  if (M.series == 'A') {
    const int a = label(t, r, s), v = M.vacuum;
    const double x = K.S(a, j);
    if (a == v) return x;
    // (an S that vanishes, Ising's S_σσ, comes out of its sines as rounding: none of j's states)
    return std::abs(x) < 1e-12 ? 0 : x * x / K.S(v, j);
  }
  // (x, a) with x on the A side (Coxeter number hA) and a a node of the graph (hG): with S^(h)_λμ = √(2/h) sin(πλμ/h),
  //   W = √2 (S^(hA)_{x r′})²/S^(hA)_{1 r′} · Ψ_a(λ)/S^(hG)_{1λ},
  // r′ and λ the label j's indices on the two sides (the Kac table's sines, whose |sin| are these)
  const bool onS = M.side == 's';
  const int hA = onS ? K.pp : K.p, hG = onS ? K.p : K.pp;
  const int x = std::clamp(onS ? r : s, 1, hA - 1), a = std::clamp(onS ? s : r, 1, M.graph.nodes);
  const int rj = K.r[j], sj = K.s[j];
  const int xa = onS ? rj : sj, lam = onS ? sj : rj;
  const double share = M.graph.share[(a - 1) * M.graph.hc + lam];
  if (!(share > 1e-24)) return 0; // (no exponent, or none of this node's: none of j's states)
  const auto sinA = [&](int u, int v) { return onS ? K.sinR[(u - 1) * (K.m - 1) + (v - 1)] : K.sinS[(u - 1) * K.m + (v - 1)]; };
  const auto sinG = [&](int u, int v) { return onS ? K.sinS[(u - 1) * K.m + (v - 1)] : K.sinR[(u - 1) * (K.m - 1) + (v - 1)]; };
  const double sx = sinA(x, xa);
  if (std::abs(sx) < 1e-12) return 0;
  return std::sqrt(2.0) * std::sqrt(static_cast<double>(hG) / hA) * sx * sx / std::abs(sinA(1, xa)) * share / std::abs(sinG(1, lam));
}

namespace {
// every label directly at β (≥ 2: q ≤ e^(−2), so KEEP levels reach 1e−27 of the first), those over
// hmax left out (0)
void direct(const Kac &K, double beta, Chi *out, double hmax) {
  const double q = fd::exp(-beta);
  for (std::size_t a = 0; a < K.h.size(); a++) {
    const double h = K.h[a];
    if (h > hmax) { out[a] = {0, h, h * h}; continue; }
    double v = 0, x = 0, x2 = 0, w = fd::exp(-beta * h);
    for (int N = 0; N <= KEEP; N++) {
      const double t = K.d[a][N] * w, e = h + N;
      v += t; x += t * e; x2 += t * e * e;
      w *= q;
      if (w * 1e5 < 1e-19 * v) break; // (d ≤ p(32) < 10⁴)
    }
    out[a] = v > 0 ? Chi{v, x / v, x2 / v} : Chi{0, h, h * h};
  }
}
// Rocha-Caridi's numerator, χ_a = q^h Θ_a(q) Π_k (1 − q^k)^(−1) with q = e^(−β):
//   Θ_a = Σ_n e^(−β(pp′n² + n(pr − p′s))) − e^(−β(pp′n² + n(pr + p′s) + rs)),
// its terms out to e^(−46) of the n = 0 one's, and the first two moments of its exponents (each term signed), so
// that a label's character, mean and variance follow from another's at the same β, the product being theirs alike.
struct Numerator { double v, m1, m2; };
Numerator numerator(const Kac &K, int a, double beta) {
  const double P = static_cast<double>(K.p) * K.pp, x = static_cast<double>(K.p) * K.r[a] - static_cast<double>(K.pp) * K.s[a];
  const double y = static_cast<double>(K.p) * K.r[a] + static_cast<double>(K.pp) * K.s[a], rs = static_cast<double>(K.r[a]) * K.s[a];
  const double cut = 46 / beta;
  double v = 0, m1 = 0, m2 = 0;
  const auto add = [&](double E, double sign) {
    if (E > cut) return false;
    const double e = sign * fd::exp(-beta * E);
    v += e; m1 += E * e; m2 += E * E * e;
    return true;
  };
  add(0, 1); add(rs, -1); // n = 0
  for (int n = 1;; n++) { // (every exponent grows with |n| past its least, under pp′n²: |x|, |y| < pp′... + rs)
    const double base = P * n * n;
    bool any = false;
    for (const double k : {static_cast<double>(n), -static_cast<double>(n)}) {
      any |= add(base + k * x, 1);
      any |= add(base + k * y + rs, -1);
    }
    if (!any && base - n * std::max(std::abs(x), std::abs(y)) > cut) break;
  }
  return {v, m1, m2};
}
} // namespace

void characters(Theory t, double beta, Chi *out, double *lnScale) {
  const Kac &K = *model(t).K;
  const int n = static_cast<int>(K.h.size());
  if (lnScale) *lnScale = 0;
  if (beta >= 2) { direct(K, beta, out, 700 / beta); return; }
  // hot: χ_a(β) = e^((β̃ − β)c/24) Σ_k S_ak χ_k(β̃), β̃ = 4π²/β ≥ 2π², where only the lightest labels count
  const double bt = 4 * PI * PI / beta, u = bt / beta, c24 = K.c / 24;
  Chi dual[MAX_LABELS];
  direct(K, bt, dual, 60 / bt);
  // Only the labels light enough to count at β̃, in their order (the hotter the ring, the fewer), each with its
  // Kac (r, s) and its character beside it; S_ak as Kac::S makes it, ±norm · sin · sin, in the same order.
  int lr[MAX_LABELS], ls[MAX_LABELS], lp[MAX_LABELS], nl = 0;
  double lv[MAX_LABELS], lx[MAX_LABELS], lx2[MAX_LABELS];
  for (int k = 0; k < n; k++) {
    if (dual[k].v == 0) continue;
    lr[nl] = K.r[k] - 1; ls[nl] = K.s[k] - 1; lp[nl] = (K.r[k] & 1) | (K.s[k] & 1) << 1;
    lv[nl] = dual[k].v; lx[nl] = dual[k].x; lx2[nl] = dual[k].x2; nl++;
  }
  const double pref = lnScale ? 1 : fd::exp((bt - beta) * c24);
  if (lnScale) *lnScale = (bt - beta) * c24;
  // Each label's sums, Σ_k S_ak χ_k and the moments, four labels abreast (each summed in k's order, as one at a
  // time would: four chains at once keep the processor busy)
  double Fs[MAX_LABELS], F1s[MAX_LABELS], F2s[MAX_LABELS], As[MAX_LABELS];
  const double norm = K.norm;
  // (−1)^(1 + s_a r_k + r_a s_k) from the parities of r_k and s_k (lp), and the label's own
  const auto sign = [&](int i, int sa, int ra) { return (1 ^ (sa & lp[i]) ^ (ra & (lp[i] >> 1))) ? -norm : norm; };
  int a = 0;
  for (; a + 4 <= n; a += 4) {
    const double *r0 = &K.sinR[(K.r[a] - 1) * (K.m - 1)], *s0 = &K.sinS[(K.s[a] - 1) * K.m];
    const double *r1 = &K.sinR[(K.r[a + 1] - 1) * (K.m - 1)], *s1 = &K.sinS[(K.s[a + 1] - 1) * K.m];
    const double *r2 = &K.sinR[(K.r[a + 2] - 1) * (K.m - 1)], *s2 = &K.sinS[(K.s[a + 2] - 1) * K.m];
    const double *r3 = &K.sinR[(K.r[a + 3] - 1) * (K.m - 1)], *s3 = &K.sinS[(K.s[a + 3] - 1) * K.m];
    const int sa0 = K.s[a] & 1, ra0 = K.r[a] & 1, sa1 = K.s[a + 1] & 1, ra1 = K.r[a + 1] & 1;
    const int sa2 = K.s[a + 2] & 1, ra2 = K.r[a + 2] & 1, sa3 = K.s[a + 3] & 1, ra3 = K.r[a + 3] & 1;
    double F0 = 0, G0 = 0, H0 = 0, A0 = 0, F1 = 0, G1 = 0, H1 = 0, A1 = 0;
    double F2 = 0, G2 = 0, H2 = 0, A2 = 0, F3 = 0, G3 = 0, H3 = 0, A3 = 0;
    for (int i = 0; i < nl; i++) {
      const int r = lr[i], s = ls[i];
      const double v = lv[i], x = lx[i], x2 = lx2[i];
      const double w0 = sign(i, sa0, ra0) * r0[r] * s0[s] * v, w1 = sign(i, sa1, ra1) * r1[r] * s1[s] * v;
      const double w2 = sign(i, sa2, ra2) * r2[r] * s2[s] * v, w3 = sign(i, sa3, ra3) * r3[r] * s3[s] * v;
      F0 += w0; G0 += w0 * x; H0 += w0 * x2; A0 += std::abs(w0);
      F1 += w1; G1 += w1 * x; H1 += w1 * x2; A1 += std::abs(w1);
      F2 += w2; G2 += w2 * x; H2 += w2 * x2; A2 += std::abs(w2);
      F3 += w3; G3 += w3 * x; H3 += w3 * x2; A3 += std::abs(w3);
    }
    Fs[a] = F0; F1s[a] = G0; F2s[a] = H0; As[a] = A0;
    Fs[a + 1] = F1; F1s[a + 1] = G1; F2s[a + 1] = H1; As[a + 1] = A1;
    Fs[a + 2] = F2; F1s[a + 2] = G2; F2s[a + 2] = H2; As[a + 2] = A2;
    Fs[a + 3] = F3; F1s[a + 3] = G3; F2s[a + 3] = H3; As[a + 3] = A3;
  }
  for (; a < n; a++) {
    const double *sr = &K.sinR[(K.r[a] - 1) * (K.m - 1)], *ss = &K.sinS[(K.s[a] - 1) * K.m];
    const int sa = K.s[a] & 1, ra = K.r[a] & 1;
    double F = 0, F1 = 0, F2 = 0, A = 0;
    for (int i = 0; i < nl; i++) {
      const double w = sign(i, sa, ra) * sr[lr[i]] * ss[ls[i]] * lv[i];
      F += w; F1 += w * lx[i]; F2 += w * lx2[i]; A += std::abs(w);
    }
    Fs[a] = F; F1s[a] = F1; F2s[a] = F2; As[a] = A;
  }
  // A heavy label's terms cancel to rounding, far under the vacuum's character: it is taken from the vacuum's,
  // the two in Rocha-Caridi's form sharing their product, χ_a = χ₀ e^(−β(h_a − h₀)) Θ_a/Θ₀ (its mean and
  // variance moved by Θ's), or left out where even that is under rounding
  bool heavy[MAX_LABELS] = {};
  for (a = 0; a < n; a++) {
    const double F = Fs[a], F1 = F1s[a], F2 = F2s[a], A = As[a];
    heavy[a] = !(F > 1e-11 * A);
    if (heavy[a]) continue;
    const double m1 = F1 / F, x = (u + 1) * c24 - u * m1;
    const double var = (2 * u / beta) * (c24 - m1) + u * u * (F2 / F - m1 * m1);
    out[a] = {pref * F, x, var + x * x};
  }
  const int v0 = model(t).vacuum;
  if (heavy[v0]) { for (a = 0; a < n; a++) if (heavy[a]) out[a] = {0, K.h[a], K.h[a] * K.h[a]}; return; } // (never: its terms all add)
  const Numerator t0 = numerator(K, v0, beta);
  const Chi &c0 = out[v0];
  const double var0 = c0.x2 - c0.x * c0.x - (t0.m2 / t0.v - (t0.m1 / t0.v) * (t0.m1 / t0.v)), x0 = c0.x - K.h[v0] - t0.m1 / t0.v;
  for (a = 0; a < n; a++) {
    if (!heavy[a]) continue;
    const double h = K.h[a];
    const Numerator ta = numerator(K, a, beta);
    if (!(ta.v > 0) || !(t0.v > 0)) { out[a] = {0, h, h * h}; continue; }
    const double v = c0.v * fd::exp(-beta * (h - K.h[v0])) * (ta.v / t0.v);
    const double x = x0 + h + ta.m1 / ta.v, var = var0 + ta.m2 / ta.v - (ta.m1 / ta.v) * (ta.m1 / ta.v);
    out[a] = v > 0 && std::isfinite(v) ? Chi{v, x, var + x * x} : Chi{0, h, h * h};
  }
}

std::complex<double> character(Theory t, int a, double tau1, double tau2) {
  const Kac &K = *model(t).K;
  // q = e^(2πiτ); q^(h − c/24) Σ_N d(N) q^N, levels while |q|^N matters
  const double aq = fd::exp(-2 * PI * tau2);
  const std::complex<double> q(aq * fd::cos(2 * PI * tau1), aq * fd::sin(2 * PI * tau1));
  const double e = K.h[a] - K.c / 24;
  std::complex<double> sum = 0, qN = 1;
  for (int N = 0; N <= MAX_LEVEL; N++) {
    sum += level(t, a, N) * qN;
    qN *= q;
    if (std::abs(qN) * (1 + level(t, a, N + 1)) < 1e-18 * std::abs(sum)) break;
  }
  const double mag = fd::exp(-2 * PI * tau2 * e), ph = 2 * PI * tau1 * e;
  return sum * std::complex<double>(mag * fd::cos(ph), mag * fd::sin(ph));
}

} // namespace cft::model::minimal
