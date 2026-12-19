// 2dcft-rational.cpp — the rational theories past c = 1's catalog (2dcft-rational.h).

#include "2dcft-rational.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <memory>
#include <numeric>
#include <tuple>
#include <vector>

#include "2dcft-minimal.h"
#include "2dcft-fdlibm.h"

namespace cft::model::rational {

namespace fd = ::cft::fdlibm;
using minimal::Chi;
using minimal::Pair;

namespace {

constexpr double PI = 3.14159265358979323846264338327950288;
constexpr double FOUR_PI2 = 4 * PI * PI;

// ---- The catalog past c = 1 ----

std::array<Entry, BEYONDS> makeEntries() {
  std::array<Entry, BEYONDS> e{};
  int i = 0;
  for (int k = 5; k <= 9; k++) e[i++] = {'Z', k, 0};
  for (int m = 5; m <= 30; m++) e[i++] = {'N', m, 0};
  e[i++] = {'W', 5, 0}; e[i++] = {'W', 6, 0};
  e[i++] = {'C', 3, 3}; e[i++] = {'C', 4, 3};
  e[i++] = {'T', 0, 0};
  return e;
}
const std::array<Entry, BEYONDS> &entries() { static const std::array<Entry, BEYONDS> e = makeEntries(); return e; }

// A theory given by its representations' tables: h_a = hn_a/den, d_a(N) for N ≤ LEVELS, paired
// diagonally (each with itself, mult 1), Cardy's weights S₀ⱼ of the identity's boundary state; and
// what its modular S needs. S acts on classes: the representations, but with a fixed point's two
// halves as one (their sum is the branching function S moves; their difference is constant).
struct Table {
  char kind = 0; // 'Z' parafermions, 'C' a coset, 'W' W₃
  int k = 0, l = 0;
  double c = 0;
  long long den = 1;
  std::vector<double> h;
  std::vector<std::array<double, LEVELS + 1>> d;
  std::vector<double> S0;
  std::vector<std::array<int, 3>> lab; // 'Z': (l, m); 'C': (r, s, t); 'W': Λ₊ + ρ's and Λ₋ + ρ's places
  std::vector<int> fix;                // a fixed point's halves: +1 (from h), −1 (from h + 1); else 0
  std::vector<int> cls;                // each representation's class
  std::vector<int> rep;                // each class's first representation
  std::vector<char> fixedClass;        // a class that is a fixed point
  // S's factors: SU(2)'s S^(k) (and S^(l), S^(k+l)) for 'Z' and 'C', cos(πn/k) for 'Z'; for 'W' SU(3)'s
  // S at levels p and p + 1 over the shifted weights, and their trialities
  int na = 0, nb = 0, nc = 0;
  std::vector<double> sa, sb, sc, cosm;
  std::vector<std::complex<double>> wa, wb;
  std::vector<int> ta, tb;
  std::vector<Pair> pairs;
  int vacuum = 0;
  double gap = 1;
  void add(long long hn, const double *levels, double s0, std::array<int, 3> label, int half = 0) {
    h.push_back(static_cast<double>(hn) / static_cast<double>(den));
    std::array<double, LEVELS + 1> a{};
    std::copy(levels, levels + LEVELS + 1, a.begin());
    d.push_back(a);
    S0.push_back(s0);
    lab.push_back(label);
    fix.push_back(half);
    if (half == -1) { cls.push_back(cls.back()); return; } // the second half: its partner's class
    cls.push_back(static_cast<int>(rep.size()));
    rep.push_back(static_cast<int>(h.size()) - 1);
    fixedClass.push_back(half != 0);
  }
  // S between classes u and v: χ_u(−1/τ) = Σ_v S(u, v) χ_v(τ) (a fixed class's χ the sum of its halves)
  double S(int u, int v) const {
    const std::array<int, 3> &a = lab[rep[u]], &b = lab[rep[v]];
    switch (kind) {
      case 'Z': { // √(2/k) S^(k)_{ll′} cos(πmm′/k), each orbit's two members alike
        const int n = ((a[1] * b[1]) % (2 * k) + 2 * k) % (2 * k);
        return std::sqrt(2.0 / k) * sa[a[0] * na + b[0]] * cosm[n];
      }
      case 'C': // S^(k) S^(l) S^(k+l), twice for an orbit of two
        return (fixedClass[v] ? 1 : 2) * sa[a[0] * na + b[0]] * sb[a[1] * nb + b[1]] * sc[a[2] * nc + b[2]];
      case 'W': { // Re 3 S^(p)_{Λ₊Λ′₊} e^(2πi n n′/3)/√3 conj(S^(p+1)_{Λ₋Λ′₋}), n = t(Λ₋) − t(Λ₊) (mod 3)
        const int n = ((tb[a[1]] - ta[a[0]]) % 3 + 3) % 3, n2 = ((tb[b[1]] - ta[b[0]]) % 3 + 3) % 3;
        const double ph = 2 * PI * ((n * n2) % 3) / 3;
        const std::complex<double> z = 3.0 * wa[a[0] * na + b[0]] * std::complex<double>(fd::cos(ph), fd::sin(ph)) / std::sqrt(3.0) * std::conj(wb[a[1] * nb + b[1]]);
        return z.real();
      }
    }
    return 0;
  }
  void finish() {
    gap = 1e300;
    for (int i = 0; i < static_cast<int>(h.size()); i++) {
      pairs.push_back({i, i, 1});
      if (h[i] == 0) vacuum = i;
      else gap = std::min(gap, 2 * h[i]);
    }
    for (int N = 1; N <= LEVELS; N++) if (d[vacuum][N] != 0) { gap = std::min(gap, static_cast<double>(N)); break; }
  }
};

// ---- SU(2) characters graded by J³ ----
//
// χ^k_r(q, z), the level-k representation of spin r/2, as Σ_N Σ_j c_{N,j} q^N z^j above its ground
// state (z^j: J³ = j/2), from the Weyl–Kac formula χ = A^(k+2)_{r+1}/A^(2)_1,
//   A^(K)_a(q, z) = Σ_n q^(Kn² + an) (z^(a + 2Kn) − z^(−a − 2Kn)),
//   A^(2)_1 = (z − z⁻¹) Π_n (1 − q^n)(1 − q^n z²)(1 − q^n z⁻²) (Jacobi's triple product),
// so χ is A^(k+2)_{r+1} times the three bosons' 1/Π, then divided by z − z⁻¹.

constexpr int G = LEVELS + 16; // levels the graded characters are worked to (a coset field's lowest state can sit up to (k + l)/4
                                // levels above h_r + h_s − h_t, a parafermion's k/4 above h_l − m²/4k)
constexpr int ZW = 2 * G + 48; // and their charges, |j| ≤ ZW (a level-N state has |j| ≤ r + 2N)
constexpr int ZN = 2 * ZW + 1;

struct Graded {
  std::vector<double> a = std::vector<double>(static_cast<std::size_t>(G + 1) * ZN, 0.0);
  double &at(int N, int j) { return a[static_cast<std::size_t>(N) * ZN + (j + ZW)]; }
  double get(int N, int j) const { return j < -ZW || j > ZW ? 0 : a[static_cast<std::size_t>(N) * ZN + (j + ZW)]; }
};

// 1/Π_n (1 − q^n)(1 − q^n z²)(1 − q^n z⁻²), each factor a geometric series
Graded bosons() {
  Graded P;
  P.at(0, 0) = 1;
  for (int n = 1; n <= G; n++)
    for (int dz : {0, 2, -2})
      for (int N = n; N <= G; N++)
        for (int j = -ZW; j <= ZW; j++) {
          const double v = P.get(N - n, j - dz);
          if (v != 0) P.at(N, j) += v;
        }
  return P;
}
const Graded &boson() { static const Graded P = bosons(); return P; }

struct Term { int N, j; double s; };
// A^(K)_a's terms up to level G: q^N z^j with sign s
std::vector<Term> numerator(int K, int a) {
  std::vector<Term> t;
  for (int n = -G; n <= G; n++) {
    const long long e = static_cast<long long>(K) * n * n + static_cast<long long>(a) * n;
    if (e < 0 || e > G) continue;
    const int j = a + 2 * K * n;
    t.push_back({static_cast<int>(e), j, 1});
    t.push_back({static_cast<int>(e), -j, -1});
  }
  return t;
}

Graded su2(int k, int r) {
  const Graded &P = boson();
  Graded X;
  for (const Term &T : numerator(k + 2, r + 1))
    for (int N = T.N; N <= G; N++) // (the bosons' level-n terms have |charge| ≤ 2n: none outside that band)
      for (int j = std::max(-ZW, T.j - 2 * (N - T.N)); j <= std::min(ZW, T.j + 2 * (N - T.N)); j++) {
        const double v = P.get(N - T.N, j - T.j);
        if (v != 0) X.at(N, j) += T.s * v;
      }
  // ÷ (z − z⁻¹): f_j = g_{j−1} − g_{j+1}, so g_{j−1} = f_j + g_{j+1}, from the top down
  std::vector<double> g(ZN + 2);
  for (int N = 0; N <= G; N++) {
    std::fill(g.begin(), g.end(), 0.0);
    for (int j = ZW; j > -ZW; j--) g[j - 1 + ZW] = X.get(N, j) + (j + 1 <= ZW ? g[j + 1 + ZW] : 0);
    for (int j = -ZW; j <= ZW; j++) X.at(N, j) = g[j + ZW];
  }
  return X;
}

double sinS(int k, int a, int b) { return std::sqrt(2.0 / (k + 2)) * fd::sin(PI * (a + 1) * (b + 1) / (k + 2)); } // S^(k)_ab, SU(2)_k
std::vector<double> su2S(int k) {
  std::vector<double> S(static_cast<std::size_t>(k + 1) * (k + 1));
  for (int a = 0; a <= k; a++) for (int b = 0; b <= k; b++) S[a * (k + 1) + b] = sinS(k, a, b);
  return S;
}

// ---- The families ----

// The ℤ_k parafermions, SU(2)_k/U(1): fields (l, m), l ≡ m (mod 2), m mod 2k, (l, m) the same as
// (k − l, m + k); the field's character η q^(−m²/4k) [z^m] χ^k_l, h = l(l + 2)/4(k + 2) − m²/4k + its
// first level; S₀ = 2 S^(k)_{0l}/√(2k).
std::unique_ptr<Table> parafermions(int k) {
  auto T = std::make_unique<Table>();
  T->kind = 'Z'; T->k = k;
  T->c = 2.0 * (k - 1) / (k + 2);
  T->den = 4LL * k * (k + 2);
  T->na = k + 1; T->sa = su2S(k);
  for (int n = 0; n < 2 * k; n++) T->cosm.push_back(fd::cos(PI * n / k));
  std::array<double, G + 1> euler{};
  euler[0] = 1;
  for (int n = 1; n <= G; n++) for (int N = G; N >= n; N--) euler[N] -= euler[N - n];
  std::vector<char> seen((k + 1) * 2 * k, 0);
  auto id = [&](int l, int m) { return l * 2 * k + ((m % (2 * k)) + 2 * k) % (2 * k); };
  for (int l = 0; l <= k; l++) {
    const Graded X = su2(k, l);
    for (int m = -k + 1; m <= k; m++) {
      if ((l - m) & 1) continue;
      if (seen[id(l, m)]) continue;
      seen[id(l, m)] = seen[id(k - l, m + k)] = 1;
      double b[G + 1];
      for (int N = 0; N <= G; N++) {
        double s = 0;
        for (int i = 0; i <= N; i++) s += euler[i] * X.get(N - i, m);
        b[N] = s;
      }
      int n0 = 0;
      while (n0 < G - LEVELS && b[n0] == 0) n0++;
      const long long hn = static_cast<long long>(l) * (l + 2) * k - static_cast<long long>(m) * m * (k + 2) + n0 * T->den;
      T->add(hn, b + n0, 2 * sinS(k, 0, l) / std::sqrt(2.0 * k), {l, m, 0});
    }
  }
  T->finish();
  return T;
}

// The coset SU(2)_k × SU(2)_l / SU(2)_{k+l}: fields (r, s, t), r + s + t even, (r, s, t) the same as
// (k − r, l − s, k + l − t); the branching function b_{rst} = [z^(t+1)] A^(k+2)_{r+1} χ^l_s, h =
// h^k_r + h^l_s − h^{k+l}_t + its first level (h^k_r = r(r + 2)/4(k + 2)); S₀ = 2 S^(k)_{0r} S^(l)_{0s} S^(k+l)_{0t}.
// A field its own partner (k, l even, r = k/2, s = l/2, t = (k + l)/2: the N = 1 models' Ramond ground
// state, h = c/24) is split in two, whose characters differ by its ground state's sign under
// (−1)^F: (b + 1)/2 from h, (b − 1)/2 from h + 1, each with S₀ = S^(k)_{0r} S^(l)_{0s} S^(k+l)_{0t}
// (then Z = Σ |χ|² is modular invariant and its counts whole).
std::unique_ptr<Table> coset(int k, int l) {
  auto T = std::make_unique<Table>();
  T->kind = 'C'; T->k = k; T->l = l;
  T->c = 3.0 * k / (k + 2) + 3.0 * l / (l + 2) - 3.0 * (k + l) / (k + l + 2);
  T->den = 4LL * (k + 2) * (l + 2) * (k + l + 2);
  T->na = k + 1; T->nb = l + 1; T->nc = k + l + 1;
  T->sa = su2S(k); T->sb = su2S(l); T->sc = su2S(k + l);
  std::vector<Graded> X;
  for (int s = 0; s <= l; s++) X.push_back(su2(l, s));
  std::vector<char> seen((k + 1) * (l + 1) * (k + l + 1), 0);
  auto id = [&](int r, int s, int t) { return (r * (l + 1) + s) * (k + l + 1) + t; };
  for (int r = 0; r <= k; r++) {
    const std::vector<Term> A = numerator(k + 2, r + 1);
    for (int s = 0; s <= l; s++)
      for (int t = 0; t <= k + l; t++) {
        if ((r + s + t) & 1) continue;
        if (seen[id(r, s, t)]) continue;
        seen[id(r, s, t)] = seen[id(k - r, l - s, k + l - t)] = 1;
        double b[G + 2] = {};
        for (const Term &a : A)
          for (int N = a.N; N <= G; N++) b[N] += a.s * X[s].get(N - a.N, t + 1 - a.j);
        int n0 = 0;
        while (n0 < G - LEVELS - 1 && b[n0] == 0) n0++;
        const long long hn = static_cast<long long>(r) * (r + 2) * (l + 2) * (k + l + 2) + static_cast<long long>(s) * (s + 2) * (k + 2) * (k + l + 2)
                           - static_cast<long long>(t) * (t + 2) * (k + 2) * (l + 2) + n0 * T->den;
        const double s0 = sinS(k, 0, r) * sinS(l, 0, s) * sinS(k + l, 0, t);
        if (k - r == r && l - s == s && k + l - t == t) {
          double plus[LEVELS + 1], minus[LEVELS + 1];
          for (int N = 0; N <= LEVELS; N++) {
            plus[N] = (b[n0 + N] + (N == 0 ? 1 : 0)) / 2;
            minus[N] = b[n0 + N + 1] / 2;
          }
          T->add(hn, plus, s0, {r, s, t}, +1);
          T->add(hn + T->den, minus, s0, {r, s, t}, -1);
        } else {
          T->add(hn, b + n0, 2 * s0, {r, s, t});
        }
      }
  }
  T->finish();
  return T;
}

// The W₃ minimal model W₃(p, p + 1): fields (Λ₊, Λ₋), Λ₊ + ρ of level ≤ p − 1 and Λ₋ + ρ of level ≤ p
// (Dynkin labels ≥ 1), the same under ℤ₃ acting on both; Fateev and Lukyanov's characters,
//   χ = η⁻² Σ_{w ∈ W(A₂)} ε(w) Σ_{α ∈ Q} q^(|p′(Λ₊ + ρ) − p w(Λ₋ + ρ) + pp′α|²/2pp′),  p′ = p + 1,
// so d(N) = Σ ε P₂(N − shift), P₂ two bosons' partition numbers; S₀ ∝ Π_{α>0} |sin(πp′⟨α, Λ₊ + ρ⟩/p)
// sin(πp⟨α, Λ₋ + ρ⟩/p′)|, normalised (Σ S₀² = 1).
std::unique_ptr<Table> w3(int p) {
  auto T = std::make_unique<Table>();
  const int pp = p + 1;
  T->kind = 'W'; T->k = p;
  T->c = 2 * (1 - 12.0 / (p * pp));
  T->den = 6LL * p * pp;
  // |v|² = (2a² + 2ab + 2b²)/3 in Dynkin labels: 3|v|² = Q(v), and |v|²/2pp′ = Q/den
  auto Q = [](long long a, long long b) { return 2 * a * a + 2 * a * b + 2 * b * b; };
  using V = std::array<int, 2>;
  auto s1 = [](V a) { return V{-a[0], a[0] + a[1]}; };
  auto s2 = [](V a) { return V{a[0] + a[1], -a[1]}; };
  const std::array<std::pair<std::array<int, 3>, int>, 6> W = {{{{0, 0, 0}, 1}, {{1, 0, 0}, -1}, {{2, 0, 0}, -1}, {{2, 1, 0}, 1}, {{1, 2, 0}, 1}, {{1, 2, 1}, -1}}};
  auto act = [&](const std::array<int, 3> &w, V a) { for (int x : w) { if (x == 1) a = s1(a); else if (x == 2) a = s2(a); } return a; }; // (applied left to right: s₁s₂ is s₂ then s₁ in w = {2, 1})
  std::vector<V> plus, minus;
  for (int a = 1; a < p; a++) for (int b = 1; a + b <= p - 1; b++) plus.push_back({a, b});
  for (int a = 1; a < pp; a++) for (int b = 1; a + b <= pp - 1; b++) minus.push_back({a, b});
  auto rot = [](V a, int P) { return V{P - a[0] - a[1], a[0]}; };
  // SU(3)'s S at level P − 3 between shifted weights, −i/(√3 P) Σ_w ε(w) e^(−2πi⟨w(A), B⟩/P), ⟨x, y⟩ =
  // (2x₀y₀ + x₀y₁ + x₁y₀ + 2x₁y₁)/3; and a weight's triality
  auto su3 = [&](const std::vector<V> &L, int P) {
    std::vector<std::complex<double>> S(L.size() * L.size());
    for (std::size_t i = 0; i < L.size(); i++)
      for (std::size_t j = 0; j < L.size(); j++) {
        std::complex<double> z = 0;
        for (const auto &[w, eps] : W) {
          const V a = act(w, L[i]), &b = L[j];
          const double ip = (2.0 * a[0] * b[0] + a[0] * b[1] + a[1] * b[0] + 2.0 * a[1] * b[1]) / 3;
          z += static_cast<double>(eps) * std::complex<double>(fd::cos(2 * PI * ip / P), -fd::sin(2 * PI * ip / P));
        }
        S[i * L.size() + j] = z * std::complex<double>(0, -1 / (std::sqrt(3.0) * P));
      }
    return S;
  };
  T->na = static_cast<int>(plus.size()); T->nb = static_cast<int>(minus.size());
  T->wa = su3(plus, p); T->wb = su3(minus, pp);
  for (const V &A : plus) T->ta.push_back((A[0] + 2 * A[1]) % 3);
  for (const V &B : minus) T->tb.push_back((B[0] + 2 * B[1]) % 3);
  std::map<std::pair<V, V>, char> seen;
  for (int iA = 0; iA < T->na; iA++)
    for (int iB = 0; iB < T->nb; iB++) {
      const V &A = plus[iA], &B = minus[iB];
      if (seen.count({A, B})) continue;
      V a = A, b = B;
      for (int i = 0; i < 3; i++) { seen[{a, b}] = 1; a = rot(a, p); b = rot(b, pp); }
      std::map<long long, int> terms;
      for (const auto &[w, eps] : W) {
        const V wb = act(w, B);
        for (int n1 = -6; n1 <= 6; n1++)
          for (int n2 = -6; n2 <= 6; n2++) {
            const long long al0 = 2 * n1 - n2, al1 = -n1 + 2 * n2;
            const long long v0 = static_cast<long long>(pp) * A[0] - static_cast<long long>(p) * wb[0] + static_cast<long long>(p) * pp * al0;
            const long long v1 = static_cast<long long>(pp) * A[1] - static_cast<long long>(p) * wb[1] + static_cast<long long>(p) * pp * al1;
            terms[Q(v0, v1)] += eps;
          }
      }
      long long qmin = -1;
      for (const auto &[q, e] : terms) if (e != 0) { qmin = q; break; }
      double d[LEVELS + 1] = {};
      for (const auto &[q, e] : terms) {
        if (e == 0) continue;
        const long long shift = (q - qmin) / T->den;
        if ((q - qmin) % T->den != 0 || shift > LEVELS) continue;
        for (int N = static_cast<int>(shift); N <= LEVELS; N++) d[N] += e * partitions2(N - static_cast<int>(shift));
      }
      double s0 = 1;
      for (const auto &[x, y] : {std::pair<int, int>{A[0], B[0]}, {A[1], B[1]}, {A[0] + A[1], B[0] + B[1]}})
        s0 *= fd::sin(PI * pp * x / p) * fd::sin(PI * p * y / pp);
      T->add(qmin - 6, d, std::abs(s0), {iA, iB, 0}); // h = E_min − 1/pp′ = (Q_min − 6)/den
    }
  double norm = 0;
  for (double s : T->S0) norm += s * s;
  norm = std::sqrt(norm);
  for (double &s : T->S0) s /= norm;
  T->finish();
  return T;
}

std::unique_ptr<Table> build(char kind, int a, int b) {
  switch (kind) {
    case 'Z': return a >= 2 ? parafermions(a) : nullptr;
    case 'N': return a >= 3 ? coset(a - 2, 2) : nullptr;
    case 'C': return a >= 1 && b >= 1 ? coset(a, b) : nullptr;
    case 'W': return a >= 4 ? w3(a) : nullptr;
  }
  return nullptr;
}

struct Catalog {
  std::unique_ptr<Table> table[BEYONDS];
  Catalog() {
    for (int i = 0; i < BEYONDS; i++) {
      const Entry &e = entries()[i];
      table[i] = build(e.kind, e.a, e.b);
    }
  }
};
const Catalog &catalog() { static const Catalog c; return c; }

// ---- What kind each theory is ----

enum Kind { MINIMAL, PRODUCT, TABLE };
Kind kindOf(Theory t) {
  if (t < ISING0) return MINIMAL;
  if (t < BEYOND0) return PRODUCT;
  return entries()[t - BEYOND0].kind == 'T' ? PRODUCT : TABLE;
}
const Table &tableOf(Theory t) { return *catalog().table[t - BEYOND0]; }
// a product's factors, both minimal models: Ising (A3) and the minimal model, or A4 and A4
std::pair<Theory, Theory> factors(Theory t) {
  if (t < BEYOND0) return {static_cast<Theory>(MINIMAL0), static_cast<Theory>(MINIMAL0 + (t - ISING0))};
  return {static_cast<Theory>(MINIMAL0 + 1), static_cast<Theory>(MINIMAL0 + 1)};
}

// ---- The minimal models ----

template <class F> void minimalStatesDo(Theory t, double D, F f) {
  for (const Pair &P : minimal::pairs(t)) {
    const double ha = minimal::h(t, P.a), hb = minimal::h(t, P.b);
    for (int N = 0; ha + hb + N <= D * (1 + 1e-12) && N <= MAX_LEVEL; N++) {
      const double da = minimal::level(t, P.a, N);
      if (da == 0) continue;
      for (int M = 0; ha + hb + N + M <= D * (1 + 1e-12) && M <= MAX_LEVEL; M++) {
        const double db = minimal::level(t, P.b, M);
        if (db != 0) f(ha + N, hb + M, P.mult * da * db);
      }
    }
  }
}

// Σ mult χ_a(β_L) χ_b(β_R) over pairs, each side's characters scaled by its own e^(−lnScale) (so that a
// very hot side's do not overflow), into ln Z and the moments
template <class C> Moments pairSum(const std::vector<Pair> &pairs, const C *L, double sl, const C *R, double sr) {
  double Z = 0, H = 0, HB = 0, H2 = 0, HB2 = 0, HHB = 0;
  for (const Pair &P : pairs) {
    const C &a = L[P.a], &b = R[P.b];
    const double w = P.mult * a.v * b.v;
    Z += w; H += w * a.x; HB += w * b.x; H2 += w * a.x2; HB2 += w * b.x2; HHB += w * a.x * b.x;
  }
  const double h = H / Z, hb = HB / Z;
  return {fd::log(Z) + sl + sr, h, hb, H2 / Z - h * h, HB2 / Z - hb * hb, HHB / Z - h * hb};
}

Moments minimalEnsemble(Theory t, double bl, double br) {
  Chi L[minimal::MAX_LABELS], Rt[minimal::MAX_LABELS];
  double sl = 0, sr = 0;
  minimal::characters(t, bl, L, &sl);
  if (br == bl) return pairSum(minimal::pairs(t), L, sl, L, sl);
  minimal::characters(t, br, Rt, &sr);
  return pairSum(minimal::pairs(t), L, sl, Rt, sr);
}

double minimalPartition(Theory t, double tau1, double tau2) {
  // Z = Σ mult χ_a(τ) conj(χ_b(τ)), the characters with their q^(h − c/24)
  std::complex<double> chi[minimal::MAX_LABELS];
  for (int a = 0; a < minimal::labels(t); a++) chi[a] = minimal::character(t, a, tau1, tau2);
  double z = 0;
  for (const Pair &P : minimal::pairs(t)) z += P.mult * (chi[P.a] * std::conj(chi[P.b])).real();
  return z;
}

QuenchEnsemble minimalQuench(Theory t, double beta, int r, int s) {
  // the boundary state (r, s): Z = Σ_j W_j χ_j(2β), its states at Δ = 2(h_j + N) (on the A series W_j = S_aj²/S_0j)
  Chi c[minimal::MAX_LABELS];
  minimal::characters(t, 2 * beta, c);
  double Z = 0, M1 = 0, M2 = 0;
  for (int j = 0; j < minimal::labels(t); j++) {
    const double w = minimal::boundaryWeight(t, r, s, j) * c[j].v;
    Z += w; M1 += w * 2 * c[j].x; M2 += w * 4 * c[j].x2;
  }
  const double mean = M1 / Z;
  return {Z, mean, M2 / Z - mean * mean};
}

// ---- The tables ----

constexpr double DIRECT_BETA = 1; // at or above it a table's character is summed over its levels (to e^(−39)
                                  // of it by the last); below, from its modular transform at 4π²/β > 39

// a representation's character at real β (without q^(−c/24)), the mean of h + N and of its square,
// over its tabled levels; 0 for one whose weight is under e^(−60) of a primary at h = 0
Chi tableChi(const Table &T, int a, double beta, double q) { // q = e^(−β), taken once for every representation
  const double h = T.h[a];
  if (beta * h > 60) return {0, h, h * h};
  double v = 0, x = 0, x2 = 0, w = fd::exp(-beta * h);
  for (int N = 0; N <= LEVELS; N++) {
    const double t = T.d[a][N] * w, e = h + N;
    v += t; x += t * e; x2 += t * e * e;
    w *= q;
    if (N >= 8 && t > 0 && t < 1e-19 * v) break;
  }
  return v > 0 ? Chi{v, x / v, x2 / v} : Chi{0, h, h * h};
}
Chi tableChi(const Table &T, int a, double beta) { return tableChi(T, a, beta, fd::exp(-beta)); }

// Every representation's character at β, scaled by e^(−lnScale): summed directly when β ≥ DIRECT_BETA,
// else from the modular transform. With β̃ = 4π²/β and X the characters with their q^(−c/24),
// X_a(β) = Σ_v S_av X_v(β̃) over the classes; so with Y_a = Σ_v S_av χ_v(β̃) (χ without q^(−c/24)),
// X_a = e^(β̃c/24) Y_a (so χ_a = e^((β̃ − β)c/24) Y_a, the scale taken out), and with u′ = dβ̃/dβ = −β̃/β, u″ = 2β̃/β²,
//   (ln X_a)′ = u′c/24 + Y′/Y,  Y′ = −u′ Σ S χ_v⟨h⟩_v,  Y″ = Σ S χ_v(u′²⟨h²⟩_v − u″⟨h⟩_v),
// and χ_a = e^(−βc/24) X_a: ⟨h⟩_a = c/24 − (ln X_a)′, ⟨h²⟩_a = (c/24)² − 2(c/24)(ln X_a)′ + X_a″/X_a.
// A fixed point's halves are (X_f ± 1)/2. A heavy representation whose terms cancel to rounding
// (it is far under the vacuum's character) is summed directly as far as its table goes.
void tableChars(const Table &T, double beta, Chi *out, double *lnScale) {
  const int n = static_cast<int>(T.h.size());
  *lnScale = 0;
  if (beta >= DIRECT_BETA) { const double q = fd::exp(-beta); for (int a = 0; a < n; a++) out[a] = tableChi(T, a, beta, q); return; }
  const double bt = FOUR_PI2 / beta, c24 = T.c / 24, u1 = -bt / beta, u2 = 2 * bt / (beta * beta), qt = fd::exp(-bt), q = fd::exp(-beta);
  const int nc = static_cast<int>(T.rep.size());
  thread_local std::vector<double> G, G1, G2, Y, L1, XX;
  thread_local std::vector<int> on;
  G.assign(nc, 0); G1.assign(nc, 0); G2.assign(nc, 0); Y.assign(nc, 0); L1.assign(nc, 0); XX.assign(nc, 0);
  on.clear();
  for (int a = 0; a < n; a++) {
    const Chi ch = tableChi(T, a, bt, qt);
    if (ch.v == 0) continue;
    const int u = T.cls[a];
    G[u] += ch.v; G1[u] += ch.v * ch.x; G2[u] += ch.v * ch.x2;
  }
  for (int v = 0; v < nc; v++) if (G[v] > 0) on.push_back(v);
  thread_local std::vector<char> heavy;
  heavy.assign(nc, 0);
  // (a coset's S is its three SU(2) S's, as Table::S has it: their rows for u, read at the classes that are on)
  const bool coset = T.kind == 'C';
  thread_local std::vector<int> b0, b1, b2;
  thread_local std::vector<double> twice;
  if (coset) {
    b0.clear(); b1.clear(); b2.clear(); twice.clear();
    for (int v : on) {
      const std::array<int, 3> &b = T.lab[T.rep[v]];
      b0.push_back(b[0]); b1.push_back(b[1]); b2.push_back(b[2]); twice.push_back(T.fixedClass[v] ? 1 : 2);
    }
  }
  const int no = static_cast<int>(on.size());
  for (int u = 0; u < nc; u++) {
    double y = 0, y1 = 0, y2 = 0, A = 0;
    const auto add = [&](double S, int v) {
      const double w = S * G[v];
      y += w; A += std::abs(w);
      y1 -= u1 * S * G1[v];
      y2 += S * (G2[v] * u1 * u1 - G1[v] * u2);
    };
    if (coset) {
      const std::array<int, 3> &a = T.lab[T.rep[u]];
      const double *ra = &T.sa[static_cast<std::size_t>(a[0]) * T.na], *rb = &T.sb[static_cast<std::size_t>(a[1]) * T.nb], *rc = &T.sc[static_cast<std::size_t>(a[2]) * T.nc];
      for (int j = 0; j < no; j++) add(twice[j] * ra[b0[j]] * rb[b1[j]] * rc[b2[j]], on[j]);
    } else for (int v : on) add(T.S(u, v), v);
    if (!(y > 1e-11 * A)) { heavy[u] = 1; continue; }
    Y[u] = y;
    const double l1 = u1 * c24 + y1 / y, d2 = u2 * c24 + y2 / y - (y1 / y) * (y1 / y);
    L1[u] = l1; XX[u] = l1 * l1 + d2;
  }
  const double scale = (bt - beta) * c24, eps = fd::exp(-bt * c24);
  for (int a = 0; a < n; a++) {
    const int u = T.cls[a];
    if (heavy[u]) {
      const Chi ch = tableChi(T, a, beta, q);
      out[a] = {ch.v * fd::exp(-scale), ch.x, ch.x2};
      continue;
    }
    double v = Y[u], l1 = L1[u], xx = XX[u];
    if (T.fix[a] != 0) {
      const double den = Y[u] + T.fix[a] * eps, r = Y[u] / den;
      v = den / 2; l1 *= r; xx *= r;
    }
    out[a] = {v, c24 - l1, c24 * c24 - 2 * c24 * l1 + xx};
  }
  *lnScale = scale;
}

Moments tableEnsemble(const Table &T, double bl, double br) {
  thread_local std::vector<Chi> L, R;
  const std::size_t n = T.h.size();
  L.resize(n); R.resize(n);
  double sl = 0, sr = 0;
  tableChars(T, bl, L.data(), &sl);
  if (br == bl) return pairSum(T.pairs, L.data(), sl, L.data(), sl);
  tableChars(T, br, R.data(), &sr);
  return pairSum(T.pairs, L.data(), sl, R.data(), sr);
}

double tablePartition(const Table &T, double t1, double t2) {
  // summed as it is where the tables converge (τ2 ≥ 0.2: |q|^LEVELS ≤ e^(−80)), else first moved into the
  // fundamental domain (Z is modular invariant), where |q| ≤ e^(−π√3)
  for (int i = 0; i < 100 && t2 < 0.2; i++) {
    t1 -= std::round(t1);
    const double r2 = t1 * t1 + t2 * t2;
    if (r2 >= 1 - 1e-12) break;
    t1 = -t1 / r2; t2 = t2 / r2;
  }
  const double aq = fd::exp(-2 * PI * t2);
  const std::complex<double> q(aq * fd::cos(2 * PI * t1), aq * fd::sin(2 * PI * t1));
  double z = 0;
  std::vector<std::complex<double>> chi(T.h.size());
  for (std::size_t a = 0; a < T.h.size(); a++) {
    std::complex<double> s = 0, qN = 1;
    for (int N = 0; N <= LEVELS; N++) { s += T.d[a][N] * qN; qN *= q; }
    const double e = T.h[a] - T.c / 24, mag = fd::exp(-2 * PI * t2 * e), ph = 2 * PI * t1 * e;
    chi[a] = s * std::complex<double>(mag * fd::cos(ph), mag * fd::sin(ph));
  }
  for (const Pair &P : T.pairs) z += P.mult * (chi[P.a] * std::conj(chi[P.b])).real();
  return z;
}

// Cardy's state of the identity: Z = Σ_j S₀ⱼ χ_j(2β), from its own states where 2β ≥ 2, else from the
// open channel, Σ_j S₀ⱼ χ_j(2β) = χ₀(β̃) at β̃ = 2π²/β (Cardy's condition): ln Z = (β̃ − 2β)c/24 +
// ln χ̂₀(β̃), so with u = β̃/β, ⟨Δ⟩ = (u + 2)c/24 − u⟨h⟩~ and var = (2u/β)(c/24 − ⟨h⟩~) + u² var~.
QuenchEnsemble tableQuench(const Table &T, double beta) {
  if (beta >= 1) {
    double Z = 0, M1 = 0, M2 = 0;
    const double q = fd::exp(-2 * beta);
    for (std::size_t j = 0; j < T.h.size(); j++) {
      const Chi c = tableChi(T, static_cast<int>(j), 2 * beta, q);
      const double w = T.S0[j] * c.v;
      Z += w; M1 += w * 2 * c.x; M2 += w * 4 * c.x2;
    }
    const double mean = M1 / Z;
    return {Z, mean, M2 / Z - mean * mean};
  }
  const double bt = 2 * PI * PI / beta, u = bt / beta, c24 = T.c / 24;
  const Chi v = tableChi(T, T.vacuum, bt);
  return {v.v * fd::exp((bt - 2 * beta) * c24), (u + 2) * c24 - u * v.x, (2 * u / beta) * (c24 - v.x) + u * u * (v.x2 - v.x * v.x)};
}

// ---- Products ----

// both factors' (h, d) accessors, for the minimal models
double hOf(Theory t, int a) { return minimal::h(t, a); }
double dOf(Theory t, int a, int N) { return minimal::level(t, a, N); }

void productStatesDo(Theory t, double D, const std::function<void(double, double, double)> &f) {
  const auto [A, B] = factors(t);
  const int top = static_cast<int>(std::min(D, static_cast<double>(LEVELS)));
  std::vector<double> dl(top + 1), dr(top + 1);
  auto conv = [&](int a1, int a2, int n, std::vector<double> &out) {
    for (int N = 0; N <= n; N++) {
      double s = 0;
      for (int i = 0; i <= N; i++) s += dOf(A, a1, i) * dOf(B, a2, N - i);
      out[N] = s;
    }
  };
  for (const Pair &PA : minimal::pairs(A))
    for (const Pair &PB : minimal::pairs(B)) {
      const double hl = hOf(A, PA.a) + hOf(B, PB.a), hr = hOf(A, PA.b) + hOf(B, PB.b);
      if (hl + hr > D * (1 + 1e-12)) continue;
      const int n = std::min(top, static_cast<int>(std::floor(D - hl - hr + 1e-9)));
      conv(PA.a, PB.a, n, dl);
      conv(PA.b, PB.b, n, dr);
      const double mult = PA.mult * PB.mult;
      for (int N = 0; N <= n; N++) {
        if (dl[N] == 0) continue;
        for (int M = 0; N + M <= n; M++)
          if (dr[M] != 0) f(hl + N, hr + M, mult * dl[N] * dr[M]);
      }
    }
}

// ---- A boundary state's kinds of state, the vacuum's too: f(key, Δ, weight) ----

// one theory's (a minimal model's or a table's)
template <class F> void quenchOne(Theory t, double D, F f, int r = 1, int s = 1) {
  if (kindOf(t) == MINIMAL) {
    for (int j = 0; j < minimal::labels(t); j++) {
      const double hj = minimal::h(t, j), S0 = minimal::boundaryWeight(t, r, s, j);
      if (S0 == 0) continue; // a state this boundary holds none of (Ising's free one: no σ)
      for (int N = 0; 2 * (hj + N) <= D * (1 + 1e-12) && N < 128; N++) {
        const double d = minimal::level(t, j, N);
        if (d != 0) f(1u + 128u * static_cast<uint32_t>(j) + static_cast<uint32_t>(N), 2 * (hj + N), S0 * d);
      }
    }
    return;
  }
  const Table &T = tableOf(t);
  for (std::size_t j = 0; j < T.h.size(); j++)
    for (int N = 0; 2 * (T.h[j] + N) <= D * (1 + 1e-12) && N <= LEVELS; N++)
      if (T.d[j][N] != 0) f(1u + 128u * static_cast<uint32_t>(j) + static_cast<uint32_t>(N), 2 * (T.h[j] + N), T.S0[j] * T.d[j][N]);
}
// a product's: each pair of its factors' (Cardy's state of a product is the product of theirs)
template <class F> void quenchDo(Theory t, double D, F f, int r, int s) {
  if (kindOf(t) != PRODUCT) { quenchOne(t, D, f, r, s); return; }
  const auto [A, B] = factors(t);
  quenchOne(A, D, [&](uint32_t ka, double da, double wa) {
    quenchOne(B, D - da, [&](uint32_t kb, double db, double wb) { f(ka * 65536u + kb, da + db, wa * wb); });
  });
}

long long lcm(long long a, long long b) { return a / std::gcd(a, b) * b; }

} // namespace

const Entry &entry(Theory t) { return entries()[std::clamp(static_cast<int>(t) - BEYOND0, 0, BEYONDS - 1)]; }

bool is(Theory t) { return t >= MINIMAL0 && t < THEORIES; }

double c(Theory t) {
  switch (kindOf(t)) {
    case MINIMAL: return minimal::c(t);
    case TABLE: return tableOf(t).c;
    case PRODUCT: { const auto [A, B] = factors(t); return minimal::c(A) + minimal::c(B); }
  }
  return 1;
}

long long den(Theory t) {
  switch (kindOf(t)) {
    case MINIMAL: { const long long m = minimal::mOf(t); return 4 * m * (m + 1); }
    case TABLE: return tableOf(t).den;
    case PRODUCT: { const auto [A, B] = factors(t); return lcm(den(A), den(B)); }
  }
  return 1;
}

void statesDo(Theory t, double D, const std::function<void(double, double, double)> &f) {
  switch (kindOf(t)) {
    case MINIMAL: minimalStatesDo(t, D, f); return;
    case PRODUCT: productStatesDo(t, D, f); return;
    case TABLE: {
      const Table &T = tableOf(t);
      for (const Pair &P : T.pairs) {
        const double ha = T.h[P.a], hb = T.h[P.b];
        for (int N = 0; ha + hb + N <= D * (1 + 1e-12) && N <= LEVELS; N++) {
          const double da = T.d[P.a][N];
          if (da == 0) continue;
          for (int M = 0; ha + hb + N + M <= D * (1 + 1e-12) && M <= LEVELS; M++) {
            const double db = T.d[P.b][M];
            if (db != 0) f(ha + N, hb + M, P.mult * da * db);
          }
        }
      }
      return;
    }
  }
}

double gap(Theory t) {
  switch (kindOf(t)) {
    case MINIMAL: return minimal::gap(t);
    case TABLE: return tableOf(t).gap;
    case PRODUCT: { const auto [A, B] = factors(t); return std::min(minimal::gap(A), minimal::gap(B)); }
  }
  return 1;
}

Moments ensemble(Theory t, double bl, double br) {
  switch (kindOf(t)) {
    case MINIMAL: return minimalEnsemble(t, bl, br);
    case TABLE: return tableEnsemble(tableOf(t), bl, br);
    case PRODUCT: {
      // independent halves: Z multiplies, means, variances and covariances add
      const auto [A, B] = factors(t);
      const Moments a = minimalEnsemble(A, bl, br), b = minimalEnsemble(B, bl, br);
      return {a.lnZ + b.lnZ, a.h + b.h, a.hb + b.hb, a.vh + b.vh, a.vhb + b.vhb, a.cov + b.cov};
    }
  }
  return {0, 0, 0, 0, 0, 0};
}

double partition(Theory t, double tau1, double tau2) {
  switch (kindOf(t)) {
    case MINIMAL: return minimalPartition(t, tau1, tau2);
    case TABLE: return tablePartition(tableOf(t), tau1, tau2);
    case PRODUCT: { const auto [A, B] = factors(t); return minimalPartition(A, tau1, tau2) * minimalPartition(B, tau1, tau2); }
  }
  return 0;
}

bool quenchable(Theory t) {
  switch (kindOf(t)) {
    case MINIMAL: return true;
    case TABLE: return true;
    case PRODUCT: { const auto [A, B] = factors(t); return rational::quenchable(A) && rational::quenchable(B); }
  }
  return false;
}

QuenchEnsemble quenchEnsemble(Theory t, double beta, int r, int s) {
  switch (kindOf(t)) {
    case MINIMAL: return minimalQuench(t, beta, r, s);
    case TABLE: return tableQuench(tableOf(t), beta);
    case PRODUCT: {
      const auto [A, B] = factors(t);
      const QuenchEnsemble a = minimalQuench(A, beta, 1, 1), b = minimalQuench(B, beta, 1, 1);
      return {a.Z * b.Z, a.mean + b.mean, a.var + b.var};
    }
  }
  return {1, 0, 0};
}

double cardyWeight(Theory t, int r, int s, int j) { return minimal::boundaryWeight(t, r, s, j); }

std::vector<std::pair<double, double>> fields(Theory t) {
  std::vector<std::pair<double, double>> out;
  const auto one = [](Theory u) {
    std::vector<std::pair<double, double>> o;
    if (kindOf(u) == MINIMAL) for (const minimal::Pair &P : minimal::pairs(u)) o.push_back({minimal::h(u, P.a), minimal::h(u, P.b)});
    else for (double h : tableOf(u).h) o.push_back({h, h});
    return o;
  };
  if (kindOf(t) == PRODUCT) {
    const auto [A, B] = factors(t);
    for (const auto &a : one(A)) for (const auto &b : one(B)) out.push_back({a.first + b.first, a.second + b.second});
  } else out = one(t);
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end(), [](const auto &a, const auto &b) { return std::abs(a.first - b.first) < 1e-12 && std::abs(a.second - b.second) < 1e-12; }), out.end());
  return out;
}

int quenchLines(Theory t, double D, QuenchLine *out, int max, int r, int s) {
  if (!rational::quenchable(t)) return 0;
  int n = 0;
  quenchDo(t, std::min(D, 64.0), [&](uint32_t key, double d, double w) {
    if (d <= 0) return; // the vacuum: no sound
    const bool one = key < 65536u; // one representation's (not a product's): j and N from its key
    if (n < max) out[n] = {key, one ? static_cast<int>((key - 1) >> 7) : 0, one ? static_cast<int>((key - 1) & 127u) : 0, false, d, w};
    n++;
  }, r, s);
  return n;
}

namespace {
const Table *family(char kind, int a, int b) {
  static std::map<std::tuple<char, int, int>, std::unique_ptr<Table>> built;
  auto &T = built[{kind, a, b}];
  if (!T) T = build(kind, a, b);
  return T.get();
}
} // namespace

double familyPartition(char kind, int a, int b, double tau1, double tau2) {
  const Table *T = family(kind, a, b);
  return T ? tablePartition(*T, tau1, tau2) : std::nan("");
}

int familyLabels(char kind, int a, int b) {
  const Table *T = family(kind, a, b);
  return T ? static_cast<int>(T->h.size()) : 0;
}

double familyCharacter(char kind, int a, int b, int label, double beta, bool dual) {
  const Table *T = family(kind, a, b);
  if (!T || label < 0 || label >= static_cast<int>(T->h.size())) return std::nan("");
  if (!dual) return tableChi(*T, label, beta).v;
  // from the modular transform, whatever β (tableChars takes it only below DIRECT_BETA)
  const double bt = FOUR_PI2 / beta, c24 = T->c / 24;
  std::vector<double> g(T->rep.size(), 0.0);
  const double qt = fd::exp(-bt);
  for (std::size_t j = 0; j < T->h.size(); j++) g[T->cls[j]] += tableChi(*T, static_cast<int>(j), bt, qt).v;
  double y = 0, ys = 0;
  for (std::size_t v = 0; v < T->rep.size(); v++) y += T->S(T->cls[label], static_cast<int>(v)) * g[v];
  if (T->fix[label] != 0) y = (y + T->fix[label] * fd::exp(-bt * c24)) / 2;
  ys = y * fd::exp((bt - beta) * c24);
  return ys;
}

} // namespace cft::model::rational
