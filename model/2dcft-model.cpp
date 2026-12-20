// 2dcft-model.cpp — the c = 1 catalog's spectra, and a ring of it in equilibrium (2dcft-model.h).

#include "2dcft-model.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <vector>

#include "2dcft-minimal.h"
#include "2dcft-rational.h"
#include "2dcft-warm.h"

#include "2dcft-fdlibm.h"

namespace cft::model {

namespace fd = ::cft::fdlibm;

namespace {

constexpr double TAU_ = 6.283185307179586476925286766559;

struct Tables {
  double p[MAX_LEVEL + 1], p2[MAX_LEVEL + 1];
  Tables() {
    // Euler's partitions by the coin-change recursion: p(k) ways to write k as a sum of parts
    std::fill(p, p + MAX_LEVEL + 1, 0.0);
    p[0] = 1;
    for (int part = 1; part <= MAX_LEVEL; part++)
      for (int k = part; k <= MAX_LEVEL; k++) p[k] += p[k - part];
    for (int N = 0; N <= MAX_LEVEL; N++) {
      double s = 0;
      for (int k = 0; k <= N; k++) s += p[k] * p[N - k];
      p2[N] = s;
    }
  }
};
const Tables &tables() { static const Tables t; return t; }

// The primaries of the circle at radius r with Δ ≤ D: f(m, n, h, h̄); under a flux a (≠ 0), the twisted
// sector's, momenta m + a.
template <class F> void lattice(double r, double D, F f, double a = 0) {
  const double s = std::sqrt(2 * D);
  const int M = static_cast<int>(std::floor(r * s)) + (a != 0), N = static_cast<int>(std::floor(s / r));
  for (int m = -M; m <= M; m++) {
    for (int n = -N; n <= N; n++) {
      const double x = a != 0 ? (m + a) / r : m / r, b = n * r, h = (x + b) * (x + b) / 4, hb = (x - b) * (x - b) / 4;
      if (h + hb <= D * (1 + 1e-12)) f(m, n, h, hb);
    }
  }
}

bool near(double a, double b) { return std::abs(a - b) <= 1e-9 * (1 + std::abs(a)); }

} // namespace

double dual(double R) { return R >= 1 ? R : 1 / R; }

double fluxOf(double phi) {
  if (!(phi == phi)) return 0;
  double a = phi - std::floor(phi);
  a = a > 0.5 ? 1 - a : a;
  return a < 1e-9 ? 0 : a > 0.5 - 1e-9 ? 0.5 : a; // (where lines meet: merged, not split by a rounding)
}

bool isMinimal(Theory t) { return minimal::is(t); }
bool isRational(Theory t) { return rational::is(t); }
int minimalM(Theory t) { return isMinimal(t) ? minimal::mOf(t) : 0; }
char minimalSeries(Theory t) { return isMinimal(t) ? minimal::seriesOf(t) : 0; }
char minimalSide(Theory t) { return isMinimal(t) ? minimal::graphSide(t) : 0; }
int minimalNodes(Theory t) { return isMinimal(t) ? minimal::nodes(t) : 0; }
double centralCharge(Theory t) { return isRational(t) ? rational::c(t) : 1; }

namespace {
// A rational theory's dimensions are whole numbers over den (h = (x² − 1)/4pp′ on a minimal model):
// keyed so, states of one Δ (and one spin) meet exactly
long long den(Theory t) { return rational::den(t); }
long long keyOf(double x, long long d) { return std::llround(x * d); }
} // namespace

bool probeExists(Probe p, Theory t, const Primary &q) {
  if (p == MODULUS) return !isRational(t);
  if (p == QUENCH) return quenchable(t);
  if (p == PRIMARY) { const Field f = primaryOf(t, 1.0, q); return f.h + f.hb > 0; }
  return true;
}

int parts(Theory t, double R, Part *o) {
  switch (t) {
    case CIRCLE: o[0] = {dual(R), 1}; return 1;
    case ORBIFOLD: o[0] = {dual(R), 0.5}; o[1] = {2, 1}; o[2] = {1, -0.5}; return 3;
    case TETRAHEDRAL: o[0] = {1, -0.5}; o[1] = {2, 0.5}; o[2] = {3, 1}; return 3;
    case OCTAHEDRAL: o[0] = {1, -0.5}; o[1] = {2, 0.5}; o[2] = {3, 0.5}; o[3] = {4, 0.5}; return 4;
    case ICOSAHEDRAL: o[0] = {1, -0.5}; o[1] = {2, 0.5}; o[2] = {3, 0.5}; o[3] = {5, 0.5}; return 4;
  }
  return 0;
}

double partitions(int k) { return k < 0 || k > MAX_LEVEL ? 0 : tables().p[k]; }
double partitions2(int N) { return N < 0 || N > MAX_LEVEL ? 0 : tables().p2[N]; }
const double *partitionTable() { return tables().p; }
const double *partitionTable2() { return tables().p2; }

int spectrum(Theory t, double R, double deltaMax, Line *out, int max) {
  if (isRational(t)) {
    const long long d = den(t);
    std::map<long long, double> by;
    rational::statesDo(t, std::min(deltaMax, static_cast<double>(MAX_LEVEL)), [&](double h, double hb, double c) { by[keyOf(h + hb, d)] += c; });
    int k = 0;
    for (const auto &[key, c] : by) { if (k < max) out[k] = {static_cast<double>(key) / d, c}; k++; }
    return std::min(k, max);
  }
  Part ps[MAX_PARTS];
  const int np = parts(t, R, ps);
  const double D = std::min(deltaMax, static_cast<double>(MAX_LEVEL));
  std::vector<Line> all;
  for (int i = 0; i < np; i++) {
    const Part P = ps[i];
    lattice(P.radius, D, [&](int, int, double h, double hb) {
      const double d = h + hb;
      for (int N = 0; d + N <= D * (1 + 1e-12); N++) all.push_back({d + N, P.weight * partitions2(N)});
    });
  }
  std::stable_sort(all.begin(), all.end(), [](const Line &a, const Line &b) { return a.delta < b.delta; });
  int k = 0;
  for (std::size_t i = 0; i < all.size();) {
    Line l = all[i++];
    while (i < all.size() && near(all[i].delta, l.delta)) l.count += all[i++].count;
    if (std::abs(l.count) < 1e-6) continue; // the ±1/2's of the isolated theories cancel exactly
    if (k < max) out[k] = l;
    k++;
  }
  return std::min(k, max);
}

int states(Theory t, double R, double deltaMax, State *out, int max, double flux) {
  if (isRational(t)) {
    const long long d = den(t);
    std::map<std::pair<long long, long long>, double> by; // (Δ, h) keys: in increasing Δ, then h
    rational::statesDo(t, std::min(deltaMax, static_cast<double>(MAX_LEVEL)), [&](double h, double hb, double c) { by[{keyOf(h + hb, d), keyOf(h, d)}] += c; });
    int k = 0;
    for (const auto &[key, c] : by) {
      const double h = static_cast<double>(key.second) / d, hb = static_cast<double>(key.first - key.second) / d;
      if (k < max) out[k] = {h, hb, c};
      k++;
    }
    return std::min(k, max);
  }
  Part ps[MAX_PARTS];
  const int np = parts(t, R, ps);
  const double D = std::min(deltaMax, static_cast<double>(MAX_LEVEL));
  std::vector<State> all;
  const double phi = t == CIRCLE ? fluxOf(flux) : 0;
  for (int i = 0; i < np; i++) {
    const Part P = ps[i];
    lattice(P.radius, D, [&](int, int, double h, double hb) {
      for (int a = 0; h + hb + a <= D * (1 + 1e-12); a++)
        for (int b = 0; h + hb + a + b <= D * (1 + 1e-12); b++)
          all.push_back({h + a, hb + b, P.weight * partitions(a) * partitions(b)});
    }, phi);
  }
  // sort by Δ, then h; equal pairs merge
  std::stable_sort(all.begin(), all.end(), [](const State &a, const State &b) {
    const double da = a.h + a.hb, db = b.h + b.hb;
    return near(da, db) ? (near(a.h, b.h) ? false : a.h < b.h) : da < db;
  });
  int k = 0;
  for (std::size_t i = 0; i < all.size();) {
    State s = all[i];
    std::size_t j = i + 1;
    // gather every entry with the same (h, h̄) in this run of equal Δ
    std::vector<char> used;
    while (j < all.size() && near(all[j].h + all[j].hb, s.h + s.hb)) j++;
    used.assign(j - i, 0);
    for (std::size_t a = i; a < j; a++) {
      if (used[a - i]) continue;
      State m = all[a];
      used[a - i] = 1;
      for (std::size_t b = a + 1; b < j; b++)
        if (!used[b - i] && near(all[b].h, m.h) && near(all[b].hb, m.hb)) { m.count += all[b].count; used[b - i] = 1; }
      if (std::abs(m.count) < 1e-6) continue;
      if (k < max) out[k] = m;
      k++;
    }
    i = j;
  }
  return std::min(k, max);
}

double gap(Theory t, double R) {
  Line ls[64];
  const int n = spectrum(t, R, 1.01, ls, 64);
  for (int i = 0; i < n; i++)
    if (ls[i].delta > 1e-9) return ls[i].delta;
  return 1;
}

double partition(Theory t, double R, double tau1, double tau2, double flux) {
  if (isRational(t)) return rational::partition(t, tau1, tau2);
  Part ps[MAX_PARTS];
  const int np = parts(t, R, ps);
  // |η|² = |q|^(1/12) Π |1 − q^k|²
  const double aq = fd::exp(-TAU_ * tau2);
  double eta2 = fd::exp(-TAU_ * tau2 / 12), qk = 1;
  for (int k = 1; k < 100000; k++) {
    qk *= aq;
    if (qk < 1e-20) break;
    eta2 *= 1 - 2 * qk * fd::cos(TAU_ * k * tau1) + qk * qk;
  }
  const double D = 48 / (TAU_ * tau2) + 1; // e^(−2πτ2Δ) < e^(−48) past it
  const double a = t == CIRCLE ? fluxOf(flux) : 0;
  double z = 0;
  for (int i = 0; i < np; i++) {
    double s = 0;
    lattice(ps[i].radius, D, [&](int m, int n, double h, double hb) {
      s += fd::cos(a != 0 ? TAU_ * tau1 * ((m + a) * n) : TAU_ * tau1 * m * n) * fd::exp(-TAU_ * tau2 * (h + hb));
    }, a);
    z += ps[i].weight * s;
  }
  return z / eta2;
}

double gapOf(Theory t, double R) {
  if (isRational(t)) return rational::gap(t);
  const double r2 = R * R, lightest = std::min(1 / (2 * r2), r2 / 2); // a unit of momentum or of winding
  switch (t) {
    case CIRCLE: return lightest;
    case ORBIFOLD: return std::min(lightest, 1.0 / 8); // or the twist fields σ, (1/16, 1/16)
    case TETRAHEDRAL: return 1.0 / 18;
    case OCTAHEDRAL: return 1.0 / 32;
    case ICOSAHEDRAL: return 1.0 / 50;
  }
  return 1;
}

// ---- The ring, hot ----

namespace {

constexpr double BETA_MIN = 0.01, BETA_MAX = 1e7; // past these the ring is hotter or colder than anything it plays

// Θ(x) = Σ_m e^(−x m²) and its two moments, Σ m² e^(−x m²) and Σ m⁴ e^(−x m²), over all m.
// e^(−x m²) by recurrence, e^(−x(m+1)²) = e^(−x m²)·e^(−x(2m+1)): one exp each.
struct Theta { double t0, t1, t2; };
Theta theta(double x) {
  const double r = fd::exp(-x), r2 = r * r;
  double term = 1, step = r, t0 = 1, t1 = 0, t2 = 0; // term = e^(−x m²), step = e^(−x(2m+1))
  for (int m = 1; m < 20000; m++) {
    term *= step; step *= r2;
    if (term < 1e-19 * t0) break;
    const double m2 = static_cast<double>(m) * m;
    t0 += 2 * term; t1 += 2 * m2 * term; t2 += 2 * m2 * m2 * term;
  }
  return {t0, t1, t2};
}

// The same over the momenta m + a under a flux (0 < a ≤ ½), from the lowest (m = 0): Σ_m e^(−x((m + a)² − a²)),
// Σ (m + a)² … and Σ (m + a)⁴ …; m ≥ 0 and m < 0 each by recurrence, e^(−x k(k + 2a)) and e^(−x k(k − 2a)), k = |m|
// (each term falling as k grows, a ≤ ½).
Theta thetaShift(double x, double a) {
  const double r2 = fd::exp(-2 * x);
  double t0 = 0, t1 = 0, t2 = 0;
  for (int side = 0; side < 2; side++) {
    const double b = side ? -a : a; // (k + b)²: m = k ≥ 0, or m = −k < 0
    double term = 1, step = fd::exp(-x * (1 + 2 * b));
    if (side == 0) { t0 += 1; t1 += b * b; t2 += b * b * b * b; }
    for (int k = 1; k < 20000; k++) {
      term *= step; step *= r2;
      if (term < 1e-19 * t0) break;
      const double q = (k + b) * (k + b);
      t0 += term; t1 += q * term; t2 += q * q * term;
    }
  }
  return {t0, t1, t2};
}

// One chiral boson's oscillators at inverse temperature b: Π(1 − u_k), ⟨level⟩ = Σ k u/(1 − u) and
// its variance Σ k² u/(1 − u)², u_k = e^(−bk).
struct Chiral { double prod, mean, var; };
Chiral chiral(double b) {
  const double q = fd::exp(-b);
  double u = 1, prod = 1, mean = 0, var = 0;
  for (int k = 1; k < 100000; k++) {
    u *= q;
    if (u < 1e-19) break;
    const double w = u / (1 - u);
    prod *= 1 - u; mean += k * w; var += static_cast<double>(k) * k * w / (1 - u);
  }
  return {prod, mean, var};
}

// A circle's lattice turning: the sums over (m, n) of e^(−β(A m² + B n² − Ω mn)) (A = 1/2r², B = r²/2)
// and of h, h̄ and their products with it, h = (m/r + nr)²/4, h̄ = (m/r − nr)²/4. Each term is at
// most e^(−β(1−|Ω|)(A m² + B n²)) (since |mn| ≤ A m² + B n²), which bounds the ranges. Under a flux a the momenta
// are m + a, and the weights from the ground state's, e^(−β(A((m + a)² − a²) + B n² − Ω(m + a)n)). Turning fast,
// a state with spin can lie under the twisted ground state, (m + a)/r near nr: its A((m + a)² − a²) + B n² − Ω(m + a)n
// is below 0, and its weight e^(β·…) grows without bound as β does (Ω → 1). So the weights are taken from the least
// of these, e0 (≤ 0; 0 without a flux, the vacuum's), every one at most 1: Z the sum's e^(βe0) times.
struct Lattice { double s, h, hb, hh, hhb, hbhb, e0, pl = 0, pr = 0, plpr = 0; };
Lattice turning(double r, double beta, double omega, double a = 0) {
  const double A = 1 / (2 * r * r), B = r * r / 2;
  // each row (one m) peaks at n* = Ωm/2B, at e^(−βAm²(1 − Ω²)), and falls as e^(−βB(n − n*)²) on
  // either side: summed outward from the peak, every step's ratio is under 1. (Under a flux the rows
  // reach e^(βAa²) over the ground state's, so as far as A((m + a)²(1 − Ω²) − a²) is under 46/β.)
  const int M = static_cast<int>(std::sqrt((46 / (beta * A) + a * a) / (1 - omega * omega))) + 1;
  const int N = static_cast<int>(std::sqrt(46 / (beta * B))) + 2;
  const double eB2 = fd::exp(-2 * beta * B);
  const int m0 = a != 0 ? -M - 1 : -M;
  const auto row = [&](int m, int &n0) { // a row's peak, its n0 and its A((m + a)² − a²) + B n0² − Ω(m + a)n0
    const double x = m + a; // (m itself without a flux)
    n0 = static_cast<int>(std::lround(omega * x / (2 * B)));
    return A * x * x + B * n0 * n0 - omega * x * n0 - A * a * a;
  };
  double e0 = 0;
  if (a != 0 && omega != 0) for (int m = m0, n0; m <= M; m++) e0 = std::min(e0, row(m, n0));
  Lattice L{0, 0, 0, 0, 0, 0, e0};
  auto add = [&](double x, int n, double w) {
    const double pl = x / r + n * r, pr = x / r - n * r, h = pl * pl / 4, hb = pr * pr / 4;
    L.s += w; L.h += w * h; L.hb += w * hb; L.hh += w * h * h; L.hhb += w * h * hb; L.hbhb += w * hb * hb;
    L.pl += w * pl; L.pr += w * pr; L.plpr += w * pl * pr;
  };
  for (int m = m0; m <= M; m++) {
    const double x = m + a;
    int n0;
    const double w0 = fd::exp(-beta * (row(m, n0) - e0));
    add(x, n0, w0);
    double w = w0, ratio = fd::exp(-beta * (B * (2 * n0 + 1) - omega * x)); // up: n → n + 1
    for (int n = n0 + 1; n <= n0 + N; n++) { w *= ratio; ratio *= eB2; add(x, n, w); }
    w = w0; ratio = fd::exp(-beta * (B * (1 - 2 * n0) + omega * x));          // down: n → n − 1
    for (int n = n0 - 1; n >= n0 - N; n--) { w *= ratio; ratio *= eB2; add(x, n, w); }
  }
  return L;
}

} // namespace

Ensemble ensemble(Theory t, double R, double beta, double omega, double flux) {
  omega = turnable(omega);
  if (isRational(t)) {
    // Z = Σ mult χ_a(β(1 − Ω)) χ_b(β(1 + Ω)): each pair's h and h̄ from its two characters (2dcft-rational)
    const rational::Moments m = rational::ensemble(t, beta * (1 - omega), beta * (1 + omega));
    return {fd::exp(m.lnZ), m.h + m.hb, (1 - omega) * (m.vh + m.cov) + (1 + omega) * (m.cov + m.vhb), m.h, m.hb, 0, 0, 0, 0, m.vh - m.vhb};
  }
  Part ps[MAX_PARTS];
  const int np = parts(t, R, ps);
  const double a = t == CIRCLE ? fluxOf(flux) : 0;
  if (a != 0) {
    // under a flux (the circle: one part, at r = dual(R)): the momenta m + a, from the ground state's a²A
    const double r = ps[0].radius, A = 1 / (2 * r * r), B = r * r / 2, d0 = A * a * a;
    if (omega == 0) {
      const Chiral c = chiral(beta);
      const Theta ta = thetaShift(A * beta, a), tb = theta(B * beta);
      const double S = ta.t0 * tb.t0, s1 = (A * ta.t1 * tb.t0 + B * ta.t0 * tb.t1) / S; // the lattice's ⟨Δ⟩, as it is
      const double s2 = (A * A * ta.t2 * tb.t0 + 2 * A * B * ta.t1 * tb.t1 + B * B * ta.t0 * tb.t2) / S;
      const double HH = (A * A * ta.t2 * tb.t0 - 2 * A * B * ta.t1 * tb.t1 + B * B * ta.t0 * tb.t2) / 4 / S;
      const double mean = 2 * c.mean + s1; // (⟨(m + a) n⟩ = 0: n's signs alike, so ⟨h⟩ = ⟨h̄⟩ = mean/2)
      return {S / (c.prod * c.prod), mean - d0, 2 * c.var + s2 - s1 * s1, mean / 2, mean / 2, s1 / 2, s1 / 2, HH};
    }
    const double bl = beta * (1 - omega), br = beta * (1 + omega);
    const Chiral cl = chiral(bl), cr = chiral(br);
    const Lattice L = turning(r, beta, omega, a);
    const double h = L.h / L.s, hb = L.hb / L.s;
    const double vh = cl.var + L.hh / L.s - h * h, vhb = cr.var + L.hbhb / L.s - hb * hb, cov = L.hhb / L.s - h * hb;
    return {L.s / (cl.prod * cr.prod), cl.mean + cr.mean + h + hb - d0, (1 - omega) * (vh + cov) + (1 + omega) * (cov + vhb),
            cl.mean + h, cr.mean + hb, h, hb, L.hhb / L.s, L.e0, vh - vhb};
  }
  if (omega == 0) {
    // not turning: both chiral halves alike, and each lattice a product of two theta functions
    const Chiral c = chiral(beta);
    double S = 0, S1 = 0, S2 = 0;
    for (int i = 0; i < np; i++) {
      const double r2 = ps[i].radius * ps[i].radius, A = 1 / (2 * r2), B = r2 / 2;
      const Theta a = theta(A * beta), b = theta(B * beta);
      S += ps[i].weight * a.t0 * b.t0;
      S1 -= ps[i].weight * (A * a.t1 * b.t0 + B * a.t0 * b.t1);
      S2 += ps[i].weight * (A * A * a.t2 * b.t0 + 2 * A * B * a.t1 * b.t1 + B * B * a.t0 * b.t2);
    }
    const double s1 = S1 / S;
    // the lattice's ⟨h h̄⟩: h h̄ = (A m² − B n²)², so its mean is A²⟨m⁴⟩ − 2AB⟨m²n²⟩ + B²⟨n⁴⟩
    double HH = 0;
    for (int i = 0; i < np; i++) {
      const double r2 = ps[i].radius * ps[i].radius, A = 1 / (2 * r2), B = r2 / 2;
      const Theta a = theta(A * beta), b = theta(B * beta);
      HH += ps[i].weight * (A * A * a.t2 * b.t0 - 2 * A * B * a.t1 * b.t1 + B * B * a.t0 * b.t2) / 4;
    }
    const double mean = 2 * c.mean - s1;
    return {S / (c.prod * c.prod), mean, 2 * c.var + S2 / S - s1 * s1, mean / 2, mean / 2, -s1 / 2, -s1 / 2, HH / S};
  }
  // turning: the left movers at β(1 − Ω), the right movers at β(1 + Ω)
  const double bl = beta * (1 - omega), br = beta * (1 + omega);
  const Chiral cl = chiral(bl), cr = chiral(br);
  Lattice L{0, 0, 0, 0, 0, 0, 0};
  for (int i = 0; i < np; i++) {
    const Lattice l = turning(ps[i].radius, beta, omega);
    const double w = ps[i].weight;
    L.s += w * l.s; L.h += w * l.h; L.hb += w * l.hb; L.hh += w * l.hh; L.hhb += w * l.hhb; L.hbhb += w * l.hbhb;
  }
  const double h = L.h / L.s, hb = L.hb / L.s;
  const double vh = cl.var + L.hh / L.s - h * h, vhb = cr.var + L.hbhb / L.s - hb * hb, cov = L.hhb / L.s - h * hb;
  // −∂⟨Δ⟩/∂β = Cov(Δ, (1 − Ω)h + (1 + Ω)h̄)
  return {L.s / (cl.prod * cr.prod), cl.mean + cr.mean + h + hb, (1 - omega) * (vh + cov) + (1 + omega) * (cov + vhb),
          cl.mean + h, cr.mean + hb, h, hb, L.hhb / L.s, 0, vh - vhb};
}

ZeroModes zeroModes(Theory t, double R, double beta, double omega, double flux) {
  if (t != CIRCLE) return {};
  omega = turnable(omega);
  // cold, the ground state (both of them, alike, where a flux of half a quantum makes two): the lattice
  // at a β where every excited state's weight is under e^(−1000)
  const double b = beta > 0 ? beta : 1e3 / std::min(1 / (2 * dual(R) * dual(R)), dual(R) * dual(R) / 2) / (1 - std::abs(omega));
  const double r = dual(R);
  const Lattice L = turning(r, b, omega, fluxOf(flux));
  // (p_L, p_R in their own units, (m/r + nr)/√2, (m/r − nr)/√2: h = p_L²/2, h̄ = p_R²/2)
  const double hl = L.h / L.s, hr = L.hb / L.s;
  return {(beta > 0 ? chiral(b * (1 - omega)).mean : 0) + hl, (beta > 0 ? chiral(b * (1 + omega)).mean : 0) + hr,
          L.pl / L.s / std::sqrt(2.0), L.pr / L.s / std::sqrt(2.0), L.plpr / L.s / 2};
}

double isingEnergy(double bl, double br) {
  if (!(bl > 0 && br > 0 && std::isfinite(bl) && std::isfinite(br))) return 0;
  // Z = (q q̄)^(−1/48) ((a ā + b b̄)/2 + x c c̄), η η̄ = (q q̄)^(1/24) e ē, x = (q q̄)^(1/16), with
  // a, b = Π (1 ± q^(n − ½)), c = Π (1 + q^n), e = Π (1 − q^n): in logarithms, which run past a
  // double's range hot (a ~ e^(π²/12β))
  struct Products { double la = 0, lb = 0, lc = 0, le = 0; };
  const auto products = [](double b) {
    Products p;
    for (int n = 1; n < 1000000; n++) {
      const double qh = fd::exp(-b * (n - 0.5)), q = fd::exp(-b * n);
      if (qh < 1e-18) break;
      p.la += fd::log1p(qh); p.lb += fd::log1p(-qh); p.lc += fd::log1p(q); p.le += fd::log1p(-q);
    }
    return p;
  };
  const Products l = products(bl), r = products(br);
  const double lx = -(bl + br) / 16;
  const auto lse = [](double u, double v) { const double m = std::max(u, v); return m + fd::log(fd::exp(u - m) + fd::exp(v - m)); };
  const double lden = lse(lse(l.la + r.la, l.lb + r.lb) - fd::log(2.0), lx + l.lc + r.lc);
  return 0.5 * fd::exp(lx + l.le + r.le - lden);
}

double solveBeta(Theory t, double R, double mean, double omega, double guess, int iterations, Ensemble *at, double flux, const Ensemble *known, double tol, double knownOmega) {
  if (!(mean > 0)) { if (at) *at = ensemble(t, R, BETA_MAX, omega, flux); return BETA_MAX; }
  // Newton on u = ln β for g(u) = ln⟨Δ⟩ − ln mean, which falls as β grows: g′ = −β·slope/⟨Δ⟩. Kept
  // inside the bracket it has narrowed to (halved when a step would leave it).
  double lo = fd::log(BETA_MIN), hi = fd::log(BETA_MAX);
  const bool from = known && guess >= BETA_MIN && guess <= BETA_MAX;
  double u = fd::log(std::clamp(guess > 0 ? guess : 1 / mean, BETA_MIN, BETA_MAX));
  const double target = fd::log(mean);
  Ensemble e{};
  double b = 0;
  const double dOmega = turnable(omega) - turnable(knownOmega);
  for (int i = 0; i <= iterations; i++) {
    double g;
    const bool estimate = i == 0 && from && dOmega != 0;
    if (i == 0 && from) { // the ensemble there, already known: at another rim speed, its ⟨Δ⟩ moved to first order
      b = guess; e = *known;
      if (estimate) e.mean = std::max(e.mean + b * e.spin * dOmega, 0.5 * e.mean);
      g = fd::log(e.mean) - target;
      if ((!estimate && std::abs(g) < tol) || i == iterations) break; // (an estimate is never the answer)
    } else {
      b = fd::exp(u); e = ensemble(t, R, b, omega, flux);
      g = fd::log(e.mean) - target;
      if (std::abs(g) < tol || i == iterations) break;
    }
    if (!estimate) { if (!(g <= 0)) lo = u; else hi = u; } // too hot (or overflowed): β must grow (an estimate narrows nothing)
    const double slope = -b * e.slope / e.mean;
    double next = slope < 0 ? u - g / slope : 0.5 * (lo + hi);
    next = std::clamp(next, u - 2, u + 2);
    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
    u = next;
  }
  if (at) *at = e;
  return b;
}

// ---- Probes ----

namespace {

constexpr int KO = 96;            // oscillator modes and levels a probe's sums go to (D ≤ 64, and room for the hot ring's emission)
constexpr double TILT = 0.35;      // the most a heavy vertex operator's halves are tilted (vertexHalves)
constexpr int NB = 96;            // a chiral half's levels, −NB … NB
constexpr int RAW = 32768;        // lines before they merge
constexpr int RAW_V = 16384;      // a hot vertex operator's, from its strongest starts (past them, under 0.5 % of its energy, each line under the 512th kept)
constexpr int SLOTS_W = 65536;    // (a power of 2 over twice RAW: ProbeWork::slot)
constexpr double TINY = 1e-300;
constexpr double SMALL = 1e-18;   // a weight under this (of the whole) is no line

bool coldBeta(double beta) { return !(beta > 0) || !(beta < 1e290); }

// n_k = 1/(e^(bk) − 1), the Bose occupation of a chiral boson's k-th mode at inverse temperature b
double bose(double b, int k) { return 1 / fd::expm1(b * k); }

struct Cx { double re, im; };

// Lines at whole w, taken (w > 0) and given (w < 0), and the rest at w = 0.
struct Bins {
  double pa[65] = {}, pe[65] = {}, xa[65][2] = {}, xe[65][2] = {}, dc[2] = {};
  // a transition of weight P to w (taken: w > 0), its spin s, at the second pickup's e^(isθ) = e
  void add(int w, double P, Cx e) {
    if (w > 0) { pa[w] += P; xa[w][0] += P * e.re; xa[w][1] += P * e.im; }
    else if (w < 0) { pe[-w] += P; xe[-w][0] += P * e.re; xe[-w][1] -= P * e.im; } // given: its spin from the ring giving it, −s
    else { dc[0] += P * e.re; dc[1] += P * e.im; }
  }
  int out(int D, ProbeLine *o) const {
    int n = 0;
    for (int k = 1; k <= D; k++) {
      if (!(pa[k] + pe[k] > 0)) continue;
      o[n++] = {static_cast<uint32_t>(k), static_cast<double>(k), pa[k], pe[k], xa[k][0], xa[k][1], xe[k][0], xe[k][1]};
    }
    return n;
  }
};

// A cold ring probed by a scalar primary of weights (h, h): its conformal family, lines at 2h + N
// with weights Σ_{a+b=N} c_a c_b, c_a = (2h)_a/a!, spins a − b.
int coldFamily(double h, double D, double theta, ProbeLine *o) {
  double c[KO + 1];
  c[0] = 1;
  for (int a = 1; a <= KO; a++) c[a] = c[a - 1] * (2 * h + a - 1) / a;
  int n = 0;
  for (int N = 0; N <= KO && 2 * h + N <= D * (1 + 1e-12); N++) {
    double P = 0, xr = 0, xi = 0;
    for (int a = 0; a <= N; a++) {
      const double w = c[a] * c[N - a], s = (2 * a - N) * theta;
      P += w; xr += w * fd::cos(s); xi += w * fd::sin(s);
    }
    o[n++] = {static_cast<uint32_t>(N), 2 * h + N, P, 0, xr, xi, 0, 0};
  }
  return n;
}

// T + T̄: Virasoro modes, from ⟨h⟩ and ⟨h̄⟩ and the movers' temperatures (b ≤ 0: cold), at central charge c:
// ⟨[L_k, L_−k]⟩ = 2k⟨h⟩ + c(k³ − k)/12.
int energyLines(double hL, double hR, double bL, double bR, double D, double theta, ProbeLine *o, double c = 1) {
  int n = 0;
  for (int k = 1; k <= static_cast<int>(D + 1e-9); k++) {
    const double vac = c * (static_cast<double>(k) * k * k - k) / 12;
    const double AL = 2 * k * hL + vac, AR = 2 * k * hR + vac;
    const double qL = bL > 0 ? fd::exp(-bL * k) : 0, qR = bR > 0 ? fd::exp(-bR * k) : 0;
    const double paL = bL > 0 ? AL / -fd::expm1(-bL * k) : AL, paR = bR > 0 ? AR / -fd::expm1(-bR * k) : AR;
    const double peL = paL * qL, peR = paR * qR;
    if (!(paL + paR > 0)) continue;
    const double cs = fd::cos(k * theta), sn = fd::sin(k * theta);
    // the left movers' lines carry spin +k (taken or given: the ring gives back what L_k takes), the right movers' −k
    o[n++] = {static_cast<uint32_t>(k), static_cast<double>(k), paL + paR, peL + peR,
              (paL + paR) * cs, (paL - paR) * sn, (peL + peR) * cs, (peL - peR) * sn};
  }
  return n;
}

// The modulus on a hot circle: ∂X∂̄X = (α_0 + oscillators)(ᾱ_0 + oscillators), α_0² = 2h of the lattice.
// One chiral current's correlator without its zero mode, O(t) = Σ_k k[(1 + n_k) e^(−ikt) + n_k e^(ikt)]:
// a line at a ≠ 0 (taken a > 0, given a < 0) of weight |a|(1 + n_a) or |a| n_|a|, spin ±a.
// (lh, lhb, lhhb: the lattice's ⟨h⟩, ⟨h̄⟩ and ⟨h h̄⟩, as ensemble gives them; bL, bR the movers' β, ∞ cold)
int modulusLines(double lh, double lhb, double lhhb, double bL, double bR, double D, double theta, ProbeLine *o, double *dc) {
  double OL[2 * KO + 1], OR[2 * KO + 1];
  for (int k = 1; k <= KO; k++) {
    const double nL = bose(bL, k), nR = bose(bR, k);
    OL[KO + k] = k * (1 + nL); OL[KO - k] = k * nL;
    OR[KO + k] = k * (1 + nR); OR[KO - k] = k * nR;
  }
  OL[KO] = OR[KO] = 0;
  Cx es[4 * KO + 1];
  for (int s = -2 * KO; s <= 2 * KO; s++) es[s + 2 * KO] = {fd::cos(s * theta), fd::sin(s * theta)};
  auto E = [&](int s) { return es[s + 2 * KO]; };
  Bins B;
  const int Dw = static_cast<int>(D + 1e-9);
  // ⟨α_0² ᾱ_0²⟩, the mean square: no line
  B.add(0, 4 * lhhb, {1, 0});
  for (int a = -KO; a <= KO; a++) {
    if (a == 0) continue;
    // the zero mode of one side with the other's oscillators: 2⟨h̄⟩ O_L(t) + 2⟨h⟩ O_R(t)
    if (std::abs(a) <= Dw) {
      B.add(a, 2 * lhb * OL[KO + a], E(a));   // left: spin a
      B.add(a, 2 * lh * OR[KO + a], E(-a));   // right: spin −a
    }
    // both sides' oscillators: O_L(t) O_R(t)
    const int bmin = std::max(-KO, -Dw - a), bmax = std::min(KO, Dw - a);
    for (int b = bmin; b <= bmax; b++) {
      if (b == 0) continue;
      B.add(a + b, OL[KO + a] * OR[KO + b], E(a - b));
    }
  }
  if (dc) { dc[0] = B.dc[0]; dc[1] = B.dc[1]; }
  return B.out(Dw, o);
}

// The oscillators of cos(X/r)'s two chiral halves (weight H each) in their ensembles at inverse
// temperatures bL and bR (> 0), by their generating functions on FFT_N points t = 2πj/FFT_N: each
// half's, Σ_N P(N) e^(−iNt), is the vacuum's (1 − e^(−it))^(−2H) = Σ_N (2H)_N/N! e^(−iNt) (to N ≤ NB)
// times each mode's thermal factor exp(x_k(e^(−ikt) + e^(ikt) − 2)), x_k = 2H n_k/k (as many quanta
// of k taken as given, each a Poisson count of mean x_k). Into Po[N], Xo[N] (N mod FFT_N): the two
// halves' energies added, Σ_a P_L(a) P_R(N − a), and the same with each pair's spin a − (N − a) at
// the second pickup, e^(i(2a − N)θ). Each half spans −S … NB + S, S its thermal spread, and the
// two −2S … 2NB + 2S: inside FFT_N with room.
constexpr int FFT_N = 512;
// (tilted by e^(−gN), g ≥ 0, when the halves are heavy: their weights then grow as N^(4H − 1) on the side the
// ring takes and fall as e^(−βN) on the side it gives, more than the FFT's rounding can hold at once; tilted, the
// two sides come out alike, and the caller multiplies e^(gN) back)
void vertexHalves(double HL, double HR, double bL, double bR, double theta, double g, ProbeWork &w, double *Po, std::complex<double> *Xo) {
  using C = std::complex<double>;
  C *V = w.a.data(), *L = w.b.data(), *R = w.c.data(), *Lt = w.d.data(), *Rt = w.e.data();
  // each half's vacuum (2H)_N/N!, and its thermal factor exp(E(t)), E = Σ_k x_k(e^(−ikt) + e^(ikt)) − 2Σx_k
  for (int half = 0; half < 2; half++) {
    const double H = half ? HR : HL;
    if (half == 0 || HR != HL) {
      std::fill(V, V + FFT_N, C(0));
      double c = 1;
      for (int N = 0; N <= NB; N++) { V[N] = g > 0 ? c * fd::exp(-g * N) : c; c *= (2 * H + N) / (N + 1); }
      w.fft.forward(V);
    }
    C *E = half ? R : L;
    const double b = half ? bR : bL;
    std::fill(E, E + FFT_N, C(0));
    double sum = 0;
    for (int k = 1; k < FFT_N / 2; k++) {
      const double x = 2 * H * bose(b, k) / k;
      if (!(x > 1e-18)) break; // n_k falls as k grows
      if (g > 0) { E[k] = x * fd::exp(-g * k); E[FFT_N - k] = x * fd::exp(g * k); } else E[k] = E[FFT_N - k] = x;
      sum += x;
    }
    E[0] = -2 * sum;
    w.fft.forward(E);
    // the half's generating function (tilted, E is no longer even: its transform is complex)
    if (g > 0) for (int j = 0; j < FFT_N; j++) { const double m = fd::exp(E[j].real()), a = E[j].imag(); E[j] = V[j] * C(m * fd::cos(a), m * fd::sin(a)); }
    else for (int j = 0; j < FFT_N; j++) E[j] = V[j] * fd::exp(E[j].real());
  }
  // the energies added: the product of the two
  for (int j = 0; j < FFT_N; j++) Lt[j] = L[j] * R[j];
  w.fft.inverse(Lt);
  for (int j = 0; j < FFT_N; j++) Po[j] = Lt[j].real();
  // with the spins: P_L(a) e^(iaθ) and P_R(b) e^(−ibθ), the halves' distributions turned, then together
  w.fft.inverse(L); w.fft.inverse(R);
  for (int j = 0; j < FFT_N; j++) {
    const int n = j < FFT_N / 2 ? j : j - FFT_N;
    const double cs = fd::cos(n * theta), sn = fd::sin(n * theta);
    Lt[j] = L[j].real() * C(cs, sn); Rt[j] = R[j].real() * C(cs, -sn);
  }
  w.fft.forward(Lt); w.fft.forward(Rt);
  for (int j = 0; j < FFT_N; j++) Xo[j] = Lt[j] * Rt[j];
  w.fft.inverse(Xo);
}

// cos(X/r) on a hot circle (r ≥ 1): the zero modes jump m → m ± 1 (w = (2m + 1)/2r², the ring
// taking the winding n's spin n with it), weighed by the lattice's ensemble; the two oscillator
// halves add their energies (the left's spin its energy, the right's minus it).
int lightestLines(double R, double beta, double omega, double D, double theta, ProbeLine *raw, int maxRaw, ProbeWork &work, double *dc) {
  const double r = dual(R), A = 1 / (2 * r * r), B = r * r / 2, H = A / 2, delta = 2 * H;
  const double bL = beta * (1 - omega), bR = beta * (1 + omega);
  // the zero modes: each m's weight and cross-spectrum, summed over n
  const int M = std::min(64, static_cast<int>(std::sqrt(46 / (beta * A * (1 - omega * omega)))) + 1);
  const int Nn = std::min(200, static_cast<int>(std::sqrt(46 / (beta * B))) + 2);
  double P0[129];
  Cx X0[129];
  double S = 0;
  for (int m = -M; m <= M; m++) {
    const int n0 = static_cast<int>(std::lround(omega * m / (2 * B)));
    double p = 0;
    Cx x{0, 0};
    for (int n = n0 - Nn; n <= n0 + Nn; n++) {
      const double ex = -beta * (A * m * m + B * n * n - omega * m * n);
      if (ex < -46) continue;
      const double w = fd::exp(ex);
      p += w; x.re += w * fd::cos(n * theta); x.im += w * fd::sin(n * theta);
    }
    P0[m + 64] = p; X0[m + 64] = x; S += p;
  }
  // the oscillators: the two halves' energies added (N mod FFT_N), and their spins
  double Po[FFT_N];
  std::complex<double> Xo[FFT_N];
  vertexHalves(H, H, bL, bR, theta, 0, work, Po, Xo);
  double most = 0;
  for (int i = 0; i < FFT_N; i++) most = std::max(most, Po[i]);
  // the lines, each zero-mode jump m → m + 1 with each oscillator energy N, the ring taking
  // w = jΔ + N > 0 (j = 2m + 1); and its partner, the ring giving it back: m' = −m − 1, −N
  int n = 0;
  if (dc) dc[0] = dc[1] = 0;
  auto at = [](int N) { return N < 0 ? N + FFT_N : N; };
  for (int m = -M; m <= M; m++) {
    const double p0 = P0[m + 64] / S;
    if (p0 < SMALL) continue;
    const Cx x0{X0[m + 64].re / S, X0[m + 64].im / S};
    const int j = 2 * m + 1, mg = -m - 1;
    const bool partner = mg >= -M;
    const double pg = partner ? P0[mg + 64] / S : 0;
    const Cx xg = partner ? Cx{X0[mg + 64].re / S, X0[mg + 64].im / S} : Cx{0, 0};
    const int lo = std::max(-FFT_N / 2 + 1, static_cast<int>(std::floor(-j * delta))), hi = std::min(FFT_N / 2 - 1, static_cast<int>(std::ceil(D - j * delta)));
    for (int N = lo; N <= hi; N++) {
      const double w = j * delta + N;
      if (w > D * (1 + 1e-12) || w < -1e-9) continue;
      // (the FFT's rounding, ~1e−16 of the most, is no line: a weight under 1e−13 of it is taken as none)
      const double qa = Po[at(N)] > 1e-13 * most ? Po[at(N)] : 0, qe = Po[at(-N)] > 1e-13 * most ? Po[at(-N)] : 0;
      const double pa = p0 * qa, pe = pg * qe;
      if (!(pa > SMALL) && !(pe > SMALL)) continue;
      const Cx xa = qa > 0 ? Cx{x0.re * Xo[at(N)].real() - x0.im * Xo[at(N)].imag(), x0.re * Xo[at(N)].imag() + x0.im * Xo[at(N)].real()} : Cx{0, 0};
      // given: its spin the other way, the conjugate
      const Cx xe = qe > 0 ? Cx{xg.re * Xo[at(-N)].real() - xg.im * Xo[at(-N)].imag(), -(xg.re * Xo[at(-N)].imag() + xg.im * Xo[at(-N)].real())} : Cx{0, 0};
      if (w < 1e-9) { if (dc) { dc[0] += xa.re; dc[1] += xa.im; } continue; } // (its partner is a jump at w = 0 of its own)
      if (n >= maxRaw) continue;
      raw[n++] = {static_cast<uint32_t>((j + 2048) * 4096 + (N + 2048)), w, pa, pe, xa.re, xa.im, xe.re, xe.im};
    }
  }
  return n;
}

// A primary (h, h̄)'s family over the vacuum: lines at h + h̄ + N, N ≤ D (however heavy the primary), weights
// Σ_{a+b=N} (2h)_a (2h̄)_b/(a! b!), spins h − h̄ + a − b.
int primaryFamily(double h, double hb, double D, double theta, ProbeLine *o) {
  double ca[KO + 1], cb[KO + 1];
  ca[0] = cb[0] = 1;
  for (int a = 1; a <= KO; a++) { ca[a] = ca[a - 1] * (2 * h + a - 1) / a; cb[a] = cb[a - 1] * (2 * hb + a - 1) / a; }
  const double s0 = h - hb;
  int n = 0;
  for (int N = 0; N <= KO && N <= D * (1 + 1e-12); N++) {
    double P = 0, xr = 0, xi = 0;
    for (int a = 0; a <= N; a++) {
      const double w = ca[a] * cb[N - a], s = (s0 + 2 * a - N) * theta;
      P += w; xr += w * fd::cos(s); xi += w * fd::sin(s);
    }
    o[n++] = {static_cast<uint32_t>(N), h + hb + N, P, 0, xr, xi, 0, 0};
  }
  return n;
}

// The vertex operator e^(i(mq X/R + nq R X̃)) on a hot circle: the zero modes jump (m, n) → (m + mq, n + nq),
// w₀ = A mq (2m + mq) + B nq (2n + nq) (A = 1/2R², B = R²/2), the spin mn by Δs = mq n + nq m + mq nq, weighed
// by the lattice's ensemble at βL, βR; the oscillator halves at the operator's own (h, h̄), as LIGHTEST's.
// Starts whose w₀ is the same (all n when nq = 0, all m when mq = 0) are summed. The ring gives w back from
// the partner start (−m − mq, −n − nq). Below R = 1 it works in the T-dual frame, (m, n) at R being (n, m)
// at 1/R. key: ((j + 256)·2048 + (k + 1024))·512 + N + 256, j = 2m + mq (0 when mq = 0), k = 2n + nq (0 when
// nq = 0), in that frame: w = A mq j + B nq k + N. Allocates nothing (its starts in work.starts).
// Under a flux a (in that frame, either sign: −a for V₋, probeLines) the momenta are m + a, the weights from
// the ground state's, w₀ = A mq (2(m + a) + mq) + B nq k and Δs = mq n + nq (m + a) + mq nq; there is no partner,
// and each start gives its own lines with w₀ + N < 0 (at |w₀ + N|). cold: the ring in its ground state, m = n = 0
// (and m = −1 or 1 as low, at a = ±½), the halves in their vacua. Each weight times scale, each key with tag.
int vertexLines(double R, int mq, int nq, double beta, double omega, double D, double theta, ProbeLine *raw, int maxRaw, ProbeWork &work, double *dc,
                double a = 0, bool cold = false, double scale = 1, uint32_t tag = 0) {
  if (R < 1) { R = 1 / R; std::swap(mq, nq); }
  const bool own = a != 0 || cold; // each start's own lines, taken and given (no partner)
  if (cold) beta = INFINITY;
  const double A = 1 / (2 * R * R), B = R * R / 2;
  const double hq = (mq / R + nq * R) * (mq / R + nq * R) / 4, hbq = (mq / R - nq * R) * (mq / R - nq * R) / 4;
  const double bL = beta * (1 - omega), bR = beta * (1 + omega);
  const int M = cold ? 0 : std::min(64, static_cast<int>(std::sqrt(46 / (beta * A * (1 - omega * omega)))) + 1);
  const int Nn = cold ? 0 : std::min(200, static_cast<int>(std::sqrt(46 / (beta * B))) + 2);
  // the starts: summed by m (nq = 0) or by n (mq = 0) into G (index + 512), else each its own
  const int mode = nq == 0 ? 0 : mq == 0 ? 1 : 2;
  constexpr int G0 = 512;
  double Gp[2 * G0];
  Cx Gx[2 * G0];
  std::fill(Gp, Gp + 2 * G0, 0.0);
  std::fill(Gx, Gx + 2 * G0, Cx{0, 0});
  ProbeWork::Start *st = work.starts.data();
  const int cap = static_cast<int>(work.starts.size());
  int ns = 0;
  double S = 0;
  // a start's weight w, its spin's turn at the second pickup with it
  auto put = [&](int m, int n, double w) {
    const double ds = (mq * n + nq * (m + a) + mq * nq) * theta;
    const Cx x{w * fd::cos(ds), w * fd::sin(ds)};
    S += w;
    if (mode == 2) { if (ns < cap) st[ns++] = {m, n, w, x.re, x.im}; return; }
    const int g = (mode == 0 ? m : n) + G0;
    if (g < 0 || g >= 2 * G0) return;
    Gp[g] += w; Gx[g].re += x.re; Gx[g].im += x.im;
  };
  if (cold) {
    put(0, 0, 1);
    if (std::abs(std::abs(a) - 0.5) < 1e-12) put(a > 0 ? -1 : 1, 0, 1); // (two ground states: half the ring in each)
  } else {
    for (int m = a != 0 ? -M - 1 : -M; m <= M; m++) {
      const double x = m + a; // (m itself without a flux)
      const int n0 = static_cast<int>(std::lround(omega * x / (2 * B)));
      for (int n = n0 - Nn; n <= n0 + Nn; n++) {
        const double ex = -beta * (A * x * x + B * n * n - omega * x * n - A * a * a);
        if (ex < -46) continue;
        put(m, n, fd::exp(ex));
      }
    }
  }
  if (mode != 2) for (int g = 0; g < 2 * G0; g++) if (Gp[g] > 0) st[ns++] = {mode == 0 ? g - G0 : 0, mode == 1 ? g - G0 : 0, Gp[g], Gx[g].re, Gx[g].im};
  double Po[FFT_N];
  std::complex<double> Xo[FFT_N];
  // (tilted half way to the ring's own KMS, so that what it takes and what it gives come out alike: but no more
  // than TILT, so that a cold ring's lines up to D stay above the FFT's rounding)
  const double g = std::min(0.5 * std::min(bL, bR), TILT);
  // (cos(X/R)'s two halves under a flux have the same oscillators: the second takes the first's)
  const double in[6] = {hq, hbq, bL, bR, theta, g};
  if (std::equal(in, in + 6, work.halvesOf)) { std::copy(work.Po.begin(), work.Po.end(), Po); std::copy(work.Xo.begin(), work.Xo.end(), Xo); }
  else {
    vertexHalves(hq, hbq, bL, bR, theta, g, work, Po, Xo);
    std::copy(in, in + 6, work.halvesOf); std::copy(Po, Po + FFT_N, work.Po.begin()); std::copy(Xo, Xo + FFT_N, work.Xo.begin());
  }
  double untilt[FFT_N]; // e^(gN), at N's place in Po
  for (int i = 0; i < FFT_N; i++) untilt[i] = fd::exp(g * (i < FFT_N / 2 ? i : i - FFT_N));
  double most = 0;
  for (int i = 0; i < FFT_N; i++) most = std::max(most, Po[i]);
  auto at = [](int N) { return N < 0 ? N + FFT_N : N; };
  // the strongest starts first (of those that matter), so that what maxRaw leaves out is the weakest
  int keep = 0;
  for (int i = 0; i < ns; i++) if (st[i].p > SMALL * S) st[keep++] = st[i];
  std::sort(st, st + keep, [](const ProbeWork::Start &a, const ProbeWork::Start &b) { return a.p > b.p; });
  int n = 0;
  for (int i = 0; i < keep; i++) {
    if (n >= maxRaw && !dc) break; // (the weaker starts' lines would be left out: only their w = 0 adds, to dc)
    const ProbeWork::Start &s = st[i];
    const int m = s.m, nn = s.n;
    const double p0 = s.p / S;
    const Cx x0{s.xr / S, s.xi / S};
    const int j = mq ? 2 * m + mq : 0, k = nq ? 2 * nn + nq : 0;
    if (own) {
      // its own lines: taken (w > 0) and given (w < 0, at |w|, its spin the other way)
      const double w0 = A * mq * (j + 2 * a) + B * nq * k;
      const int lo = std::max(-FFT_N / 2 + 1, static_cast<int>(std::floor(-D - w0))), hi = std::min(FFT_N / 2 - 1, static_cast<int>(std::ceil(D - w0)));
      for (int N = lo; N <= hi; N++) {
        const double w = w0 + N;
        if (std::abs(w) > D * (1 + 1e-12)) continue;
        const double u = untilt[at(N)];
        if (!(Po[at(N)] > 1e-13 * most)) continue;
        const double P = scale * p0 * Po[at(N)] * u;
        if (!(P > SMALL)) continue;
        const Cx Xn{Xo[at(N)].real() * u, Xo[at(N)].imag() * u};
        const Cx x{scale * (x0.re * Xn.re - x0.im * Xn.im), scale * (x0.re * Xn.im + x0.im * Xn.re)};
        if (std::abs(w) < 1e-9) { if (dc) { dc[0] += x.re; dc[1] += x.im; } continue; }
        if (n >= maxRaw) continue;
        const uint32_t key = static_cast<uint32_t>(((j + 256) * 2048 + (k + 1024)) * 512 + (N + 256)) | tag;
        raw[n++] = w > 0 ? ProbeLine{key, w, P, 0, x.re, x.im, 0, 0} : ProbeLine{key, -w, 0, P, 0, 0, x.re, -x.im};
      }
      continue;
    }
    // the partner (−m − mq, −n − nq), its w₀ the opposite: by its group, or in closed form
    double pg = 0;
    Cx xg{0, 0};
    if (mode == 2) {
      const int mg = -m - mq, ng = -nn - nq;
      const double ex = -beta * (A * mg * mg + B * ng * ng - omega * mg * ng);
      if (ex >= -46) {
        const double w = fd::exp(ex) / S, ds = (mq * ng + nq * mg + mq * nq) * theta;
        pg = w; xg = {w * fd::cos(ds), w * fd::sin(ds)};
      }
    } else {
      const int g = (mode == 0 ? -m - mq : -nn - nq) + G0;
      if (g >= 0 && g < 2 * G0) { pg = Gp[g] / S; xg = {Gx[g].re / S, Gx[g].im / S}; }
    }
    const double w0 = A * mq * j + B * nq * k;
    const int lo = std::max(-FFT_N / 2 + 1, static_cast<int>(std::floor(-w0))), hi = std::min(FFT_N / 2 - 1, static_cast<int>(std::ceil(D - w0)));
    for (int N = lo; N <= hi; N++) {
      const double w = w0 + N;
      if (w > D * (1 + 1e-12) || w < -1e-9) continue;
      // (untilted: e^(gN) back)
      const double ua = untilt[at(N)], ue = untilt[at(-N)];
      const double qa = Po[at(N)] > 1e-13 * most ? Po[at(N)] * ua : 0, qe = Po[at(-N)] > 1e-13 * most ? Po[at(-N)] * ue : 0;
      const double pa = p0 * qa, pe = pg * qe;
      if (!(pa > SMALL) && !(pe > SMALL)) continue;
      const Cx Xa{Xo[at(N)].real() * ua, Xo[at(N)].imag() * ua}, Xe{Xo[at(-N)].real() * ue, Xo[at(-N)].imag() * ue};
      const Cx xa = qa > 0 ? Cx{x0.re * Xa.re - x0.im * Xa.im, x0.re * Xa.im + x0.im * Xa.re} : Cx{0, 0};
      const Cx xe = qe > 0 ? Cx{xg.re * Xe.re - xg.im * Xe.im, -(xg.re * Xe.im + xg.im * Xe.re)} : Cx{0, 0};
      if (w < 1e-9) { if (dc) { dc[0] += xa.re; dc[1] += xa.im; } continue; }
      if (n >= maxRaw) continue;
      raw[n++] = {static_cast<uint32_t>(((j + 256) * 2048 + (k + 1024)) * 512 + (N + 256)), w, pa, pe, xa.re, xa.im, xe.re, xe.im};
    }
  }
  return n;
}

} // namespace

ProbeWork::ProbeWork() : fft(FFT_N), a(FFT_N), b(FFT_N), c(FFT_N), d(FFT_N), e(FFT_N), raw(RAW), starts(129 * 401 + 1024), slot(SLOTS_W), slotOf(RAW), wt(RAW), wt2(RAW), Po(FFT_N), Xo(FFT_N), fft256(256), fft1024(1024), fft2048(2048), warm(static_cast<size_t>(WARM_SLOTS) * WARM_SLOT) {}

// ---- Primaries ----

std::vector<PrimaryCount> virasoroPrimaries(Theory t, double R, double D) {
  std::vector<State> ss(200000);
  const int n = states(t, R, D, ss.data(), (int)ss.size());
  // (h, h̄) on a fine grid: the states' own, and the descendants' found so far
  const auto key = [](double h, double hb) { return std::pair<long long, long long>{std::llround(h * 1e8), std::llround(hb * 1e8)}; };
  std::map<std::pair<long long, long long>, double> taken;
  // c = 1's states N levels above h: p(N), less p(N − k − 1) at a degenerate h = k²/4
  const auto level = [](double h, int N) {
    const double k = std::round(2 * std::sqrt(h));
    const bool degenerate = std::abs(k * k / 4 - h) < 1e-9;
    return partitions(N) - (degenerate && N - static_cast<int>(k) - 1 >= 0 ? partitions(N - static_cast<int>(k) - 1) : 0);
  };
  std::vector<PrimaryCount> out;
  for (int i = 0; i < std::min(n, (int)ss.size()); i++) {
    const State &s = ss[i];
    const auto it = taken.find(key(s.h, s.hb));
    const double left = s.count - (it == taken.end() ? 0 : it->second);
    if (left < 0.5) continue;
    out.push_back({s.h, s.hb, std::round(left)});
    for (int a = 0; s.h + s.hb + a <= D * (1 + 1e-12); a++)
      for (int b = 0; s.h + s.hb + a + b <= D * (1 + 1e-12); b++) {
        if (a == 0 && b == 0) continue;
        const double d = level(s.h, a) * level(s.hb, b);
        if (d != 0) taken[key(s.h + a, s.hb + b)] += std::round(left) * d;
      }
  }
  return out;
}

// (all the theories' at once, the first time any is asked for: the engine asks when it is made, so
// that the audio thread never builds them)
const std::vector<Field> &primaries(Theory t) {
  static const std::vector<std::vector<Field>> built = [] {
    std::vector<std::vector<Field>> all(THEORIES);
    for (int i = 0; i < THEORIES; i++) {
      const Theory u = static_cast<Theory>(i);
      std::vector<Field> &f = all[i];
      if (u == CIRCLE || u == ORBIFOLD) continue;
      if (isRational(u)) for (const auto &[h, hb] : rational::fields(u)) f.push_back({h, hb});
      else for (const PrimaryCount &p : virasoroPrimaries(u, 1, 12)) f.push_back({p.h, p.hb});
      // the identity out; lightest first, then the smaller spin, then h
      f.erase(std::remove_if(f.begin(), f.end(), [](const Field &x) { return x.h + x.hb < 1e-12; }), f.end());
      std::stable_sort(f.begin(), f.end(), [](const Field &a, const Field &b) {
        const double da = a.h + a.hb, db = b.h + b.hb, sa = std::abs(a.h - a.hb), sb = std::abs(b.h - b.hb);
        if (std::abs(da - db) > 1e-12) return da < db;
        if (std::abs(sa - sb) > 1e-12) return sa < sb;
        return a.h - a.hb > b.h - b.hb + 1e-12;
      });
      f.erase(std::unique(f.begin(), f.end(), [](const Field &a, const Field &b) { return std::abs(a.h - b.h) < 1e-12 && std::abs(a.hb - b.hb) < 1e-12; }), f.end());
      if ((int)f.size() > PRIMARY_MAX) f.resize(PRIMARY_MAX);
    }
    return all;
  }();
  return built[t];
}

Field primaryOf(Theory t, double R, const Primary &q) {
  if (t == CIRCLE || (t == ORBIFOLD && q.sector == 0)) {
    const double a = q.m / R + q.n * R, b = q.m / R - q.n * R;
    return {a * a / 4, b * b / 4};
  }
  if (t == ORBIFOLD) return q.sector == 1 ? Field{1.0 / 16, 1.0 / 16} : Field{9.0 / 16, 9.0 / 16};
  const std::vector<Field> &f = primaries(t);
  if (f.empty() || q.index < 1) return {0, 0};
  return f[std::min(q.index, (int)f.size()) - 1];
}

double probeNote(Probe p, Theory t, double R, const Primary &q) {
  if (p == PRIMARY) { const Field f = primaryOf(t, R, q); return f.h + f.hb > 0 ? f.h + f.hb : gapOf(t, R); }
  return p == ENERGY || p == MODULUS ? 1 : gapOf(t, R);
}

bool probeHot(Probe p, Theory t, const Primary &q, double R) {
  if (p == HEAT || p == ENERGY || t == CIRCLE) return true;
  // the orbifold's (its cosines up to WARM_H, its twist fields σ and τ) and the Ising model's σ and ε (2dcft-warm.h)
  if (t == ORBIFOLD) {
    if (p == MODULUS || p == LIGHTEST) return true;
    if (p != PRIMARY) return false;
    if (q.sector >= 1 || !(R > 0)) return true;
    const Field f = primaryOf(t, R, q);
    return std::max(f.h, f.hb) <= WARM_H;
  }
  if (t == static_cast<Theory>(MINIMAL0)) return p == LIGHTEST || p == PRIMARY;
  return false;
}

namespace {
// Lines and their weight at w = 0 times s (the orbifold's share of the circle's states)
void scaleLines(ProbeLine *l, int n, double s, double *dc) {
  for (int i = 0; i < n; i++) { l[i].pa *= s; l[i].pe *= s; l[i].xar *= s; l[i].xai *= s; l[i].xer *= s; l[i].xei *= s; }
  if (dc) { dc[0] *= s; dc[1] *= s; }
}
// The orbifold's and the Ising model's warm lines (probeHot), unmerged, into raw: the orbifold's cosines and modulus
// as the circle's at R, weighed by the untwisted states' share, and the sectors the circle has not; its twist fields
// σ and τ, and the Ising model's σ and ε, from their torus correlators (2dcft-warm.h). dc as probeLines' (zeroed).
int warmLines(Probe p, Theory t, double R, double beta, double omega, double theta, double D, ProbeLine *raw, ProbeWork &work, double *dc, const Primary &q) {
  const double bL = beta * (1 - omega), bR = beta * (1 + omega), r = dual(R);
  if (t != ORBIFOLD) {
    const Field f = p == LIGHTEST ? Field{1.0 / 16, 1.0 / 16} : primaryOf(t, R, q);
    return f.h < 0.25 ? warm::isingSigmaLines(bL, bR, theta, D, raw, RAW, work) : warm::isingEpsilonLines(bL, bR, theta, D, raw, RAW, work, dc);
  }
  const Ensemble e = ensemble(CIRCLE, R, beta, omega);
  const warm::Sectors s = warm::sectors(e.Z, bL, bR);
  if (p == MODULUS) {
    int n = modulusLines(e.lh, e.lhb, e.lhhb, bL, bR, D, theta, raw, dc);
    scaleLines(raw, n, s.U, dc);
    return n + warm::modulusSectors(bL, bR, theta, D, s, raw + n, RAW - n, work, dc);
  }
  // σ: the lightest up to r = 2 (where cos(X/r) is as light)
  if (p == PRIMARY ? q.sector >= 1 : r <= 2) return warm::twistLines(r, bL, bR, theta, D, e.Z / (2 * s.U), p == PRIMARY && q.sector == 2, raw, RAW, work, dc);
  double d[2] = {0, 0};
  int n;
  if (p == LIGHTEST) {
    // cos(X/r), keyed as the circle's lightest operator's: (j + 2048)·4096 + N + 2048, w = j/2r² + N
    n = lightestLines(R, beta, omega, D, theta, raw, RAW, work, d);
    scaleLines(raw, n, s.U, d);
    const double h = 1 / (4 * r * r);
    n += warm::cosineSectors(h, h, 1, 0, bL, bR, theta, D, s, raw + n, RAW - n, work, d,
                             [](int j, int, int N) { return static_cast<uint32_t>((j + 2048) * 4096 + (N + 2048)); });
  } else {
    // cos of (m, n), keyed as the circle's vertex operator's, in its frame (vertexLines)
    const Field f = primaryOf(t, R, q);
    n = vertexLines(R, q.m, q.n, beta, omega, D, theta, raw, RAW_V, work, d);
    scaleLines(raw, n, s.U, d);
    const int mq = R >= 1 ? q.m : q.n, nq = R >= 1 ? q.n : q.m;
    n += warm::cosineSectors(f.h, f.hb, mq, nq, bL, bR, theta, D, s, raw + n, RAW - n, work, d, [](int j, int k, int N) {
      return static_cast<uint32_t>(((j + 256) * 2048 + (k + 1024)) * 512 + (N + 256));
    });
  }
  if (dc) { dc[0] += d[0]; dc[1] += d[1]; }
  return n;
}
} // namespace

int probeLines(Probe p, Theory t, double R, double beta, double omega, double theta, double D, ProbeLine *out, int max, ProbeWork &work, double *dc, const Primary &q, double reach, double flux) {
  omega = turnable(omega);
  D = std::min(D, 64.0);
  if (dc) dc[0] = dc[1] = 0;
  if (p != HEAT && p != QUENCH && !probeExists(p, t, q)) return 0; // (no modulus on the minimal models: the engine heats instead)
  const bool cold = coldBeta(beta) || !probeHot(p, t, q, R);
  // under a flux (the circle's): the twisted sector, in the frame r = dual(R) (vertexLines' own below R = 1)
  const double a = t == CIRCLE ? fluxOf(flux) : 0, r = dual(R), h0 = a * a / (4 * r * r); // h0: the ground state's h = h̄
  ProbeLine *raw = work.raw.data();
  int n = 0;
  bool vertex = false, warm = false; // lines as a hot vertex operator's (merged by w, then kept by reach); past the circle's
  if (!cold && (t == ORBIFOLD || t == static_cast<Theory>(MINIMAL0)) && (p == LIGHTEST || p == PRIMARY || p == MODULUS)) {
    n = warmLines(p, t, R, beta, omega, theta, D, raw, work, dc, q);
    vertex = warm = true;
  } else switch (p) {
    case HEAT: case QUENCH: return 0;
    case ENERGY: {
      const double c = centralCharge(t);
      if (cold) { n = energyLines(h0, h0, 0, 0, D, theta, raw, c); break; }
      const Ensemble e = ensemble(t, R, beta, omega, a);
      n = energyLines(e.h, e.hb, beta * (1 - omega), beta * (1 + omega), D, theta, raw, c);
      break;
    }
    case MODULUS: {
      if (cold && a == 0) { n = coldFamily(1, D, theta, raw); break; }
      if (cold) { n = modulusLines(h0, h0, h0 * h0, INFINITY, INFINITY, D, theta, raw, dc); break; }
      const Ensemble e = ensemble(CIRCLE, R, beta, omega, a);
      n = modulusLines(e.lh, e.lhb, e.lhhb, beta * (1 - omega), beta * (1 + omega), D, theta, raw, dc);
      break;
    }
    case LIGHTEST:
      if (a != 0) {
        // cos(X/r) = (V₊ + V₋)/2: V₊ = e^(iX/r) at a, and V₋ as V₊ at −a (m → −m), each at half weight
        const int mq = R >= 1 ? 1 : 0, nq = R >= 1 ? 0 : 1;
        n = vertexLines(R, mq, nq, beta, omega, D, theta, raw, RAW_V, work, dc, a, cold, 0.5, 0);
        if (dc) { double d2[2] = {0, 0}; n += vertexLines(R, mq, nq, beta, omega, D, theta, raw + n, RAW_V, work, d2, -a, cold, 0.5, 1u << 31); dc[0] += d2[0]; dc[1] += d2[1]; }
        else n += vertexLines(R, mq, nq, beta, omega, D, theta, raw + n, RAW_V, work, nullptr, -a, cold, 0.5, 1u << 31);
        vertex = true;
        break;
      }
      n = cold ? coldFamily(gapOf(t, R) / 2, D, theta, raw) : lightestLines(R, beta, omega, D, theta, raw, RAW, work, dc);
      break;
    case PRIMARY: {
      const Field f = primaryOf(t, R, q);
      if (cold && a == 0) { n = primaryFamily(f.h, f.hb, D, theta, raw); break; }
      n = vertexLines(R, q.m, q.n, beta, omega, D, theta, raw, RAW_V, work, dc, a, cold);
      vertex = true;
      break;
    }
  }
  // lines of one w are one line; then the strongest max of them, in increasing w. Only the lightest
  // operator's can meet, (j − j')Δ whole for odd j, j' (Δ = 1/2R², rational R² with a small
  // denominator); else the strongest are taken first, and only they are sorted.
  const auto byW = [](const ProbeLine &a, const ProbeLine &b) { return a.w < b.w; };
  const auto byPower = [](const ProbeLine &a, const ProbeLine &b) { return a.w * (a.pa + a.pe) > b.w * (b.pa + b.pe); };
  bool meet = false;
  if (p == LIGHTEST && !cold && !vertex) { // (under a flux its lines are a vertex operator's, keyed so: merged below)
    const double delta = 1 / (2 * dual(R) * dual(R));
    int J = 1;
    for (int i = 0; i < n; i++) J = std::max(J, static_cast<int>(raw[i].key / 4096) - 2048);
    for (int q = 1; q <= J && !meet; q++) { const double x = 2 * q * delta; meet = std::abs(x - std::round(x)) < 1e-9 * std::max(1.0, x); }
  }
  if (vertex) {
    // a vertex operator's lines meet at every rational R², many at each w: all of them that meet are one
    // (by a hash of w, in one pass), and then the strongest the pulse reaches are kept, in increasing w
    ProbeWork::Slot *slot = work.slot.data();
    int *slotOf = work.slotOf.data();
    int m = 0;
    for (int i = 0; i < n; i++) {
      const int k = static_cast<int>(std::lround(raw[i].w * 1048576.0)); // (w ≤ 64: under 2²⁶)
      int h = static_cast<int>((static_cast<uint32_t>(k) * 2654435769u) >> 16);
      while (slot[h].w >= 0 && slot[h].w != k) h = (h + 1) & (SLOTS_W - 1);
      if (slot[h].w < 0) { slot[h] = {k, m}; slotOf[m] = h; if (m != i) raw[m] = raw[i]; m++; continue; }
      ProbeLine &l = raw[slot[h].line];
      const ProbeLine &q2 = raw[i];
      l.pa += q2.pa; l.pe += q2.pe; l.xar += q2.xar; l.xai += q2.xai; l.xer += q2.xer; l.xei += q2.xei;
      l.key = std::min(l.key, q2.key);
    }
    for (int i = 0; i < m; i++) slot[slotOf[i]] = {}; // (the hash emptied again)
    if (warm) { // (the orbifold's reflected sectors' lines are signed, their sums at each w not: a sum under 0 is rounding)
      int k = 0;
      for (int i = 0; i < m; i++) {
        ProbeLine l = raw[i];
        if (!(l.pa > 0)) { l.pa = 0; l.xar = l.xai = 0; }
        if (!(l.pe > 0)) { l.pe = 0; l.xer = l.xei = 0; }
        if (l.pa + l.pe > 0) raw[k++] = l;
      }
      m = k;
    }
    if (m > max) { // the strongest max by what the pulse reaches of them (each weighed once), in their order
      double *wt = work.wt.data(), *w2 = work.wt2.data();
      for (int i = 0; i < m; i++) wt[i] = w2[i] = raw[i].w * (raw[i].pa + raw[i].pe) * (reach > 0 ? fd::exp(-reach * raw[i].w * raw[i].w) : 1);
      std::nth_element(w2, w2 + (max - 1), w2 + m, std::greater<double>());
      const double cut = w2[max - 1];
      int over = 0;
      for (int i = 0; i < m; i++) over += wt[i] > cut;
      int ties = max - over, k = 0;
      for (int i = 0; i < m; i++) if (wt[i] > cut || (wt[i] == cut && ties-- > 0)) raw[k++] = raw[i];
      m = k;
    }
    std::sort(raw, raw + m, byW);
    std::copy(raw, raw + m, out);
    return m;
  }
  if (!meet) {
    if (n > max) { std::nth_element(raw, raw + max, raw + n, byPower); n = max; }
    std::sort(raw, raw + n, byW);
    std::copy(raw, raw + n, out);
    return n;
  }
  std::sort(raw, raw + n, byW);
  int m = 0;
  for (int i = 0; i < n;) {
    ProbeLine l = raw[i++];
    while (i < n && raw[i].w - l.w <= 1e-9 * l.w) {
      const ProbeLine &q = raw[i++];
      l.pa += q.pa; l.pe += q.pe; l.xar += q.xar; l.xai += q.xai; l.xer += q.xer; l.xei += q.xei;
      l.key = std::min(l.key, q.key);
    }
    raw[m++] = l;
  }
  if (m > max) {
    std::nth_element(raw, raw + max, raw + m, byPower);
    m = max;
    std::sort(raw, raw + m, byW);
  }
  std::copy(raw, raw + m, out);
  return m;
}

// ---- Quench ----

bool quenchable(Theory t) { return t == CIRCLE || t == ORBIFOLD || (isRational(t) && rational::quenchable(t)); }

namespace {
// The odd-part partition numbers q(K): ways to write K as a sum of odd parts.
struct OddParts {
  double q[MAX_LEVEL + 1];
  OddParts() {
    std::fill(q, q + MAX_LEVEL + 1, 0.0);
    q[0] = 1;
    for (int part = 1; part <= MAX_LEVEL; part += 2)
      for (int k = part; k <= MAX_LEVEL; k++) q[k] += q[k - part];
  }
};
const OddParts &oddParts() { static const OddParts t; return t; }

// The twisted Ishibashi state's part, e^(−β/8) / Π_k (1 − e^(−β(2k−1))): its sum, mean Δ and variance.
QuenchEnsemble twistedPart(double beta) {
  const double z = fd::exp(-beta), z2 = z * z;
  double u = z, prod = 1, mean = 0.125, var = 0; // u = e^(−β(2k−1))
  for (int k = 1; k < 100000; k++) {
    if (u < 1e-19) break;
    const double o = 2 * k - 1, w = u / (1 - u);
    prod *= 1 - u; mean += o * w; var += o * o * w / (1 - u);
    u *= z2;
  }
  return {fd::exp(-beta / 8) / prod, mean, var};
}
} // namespace

namespace {
// The frame a D-brane is a point in: R ≥ 1 for Dirichlet, 1/R for Neumann.
double frameOf(double R, const Boundary &b) { const double r = dual(R); return b.neumann ? 1 / r : r; }
// A bulk brane's place on the orbifold, strictly inside the segment (else it is a fractional one).
bool bulk(Theory t, const Boundary &b) { return t == ORBIFOLD && b.at > 1e-9 && b.at < 1 - 1e-9; }
// Σ_m cos(mφ) e^(−x m²) with its moments Σ m² …, Σ m⁴ … (cos(mφ) by Chebyshev's recurrence)
Theta thetaCos(double x, double phi) {
  const double r = fd::exp(-x), r2 = r * r, c1 = fd::cos(phi);
  double term = 1, step = r, t0 = 1, t1 = 0, t2 = 0, cPrev = 1, c = c1;
  for (int m = 1; m < 20000; m++) {
    term *= step; step *= r2;
    if (term < 1e-19) break;
    const double m2 = static_cast<double>(m) * m;
    t0 += 2 * c * term; t1 += 2 * c * m2 * term; t2 += 2 * c * m2 * m2 * term;
    const double next = 2 * c1 * c - cPrev; cPrev = c; c = next;
  }
  return {t0, t1, t2};
}
} // namespace

QuenchEnsemble quenchEnsemble(Theory t, double R, double beta, const Boundary &b, double flux) {
  if (isRational(t)) return rational::quenchEnsemble(t, beta, b.r, b.s); // Cardy's state of (r, s)
  const double r = frameOf(R, b), a = 1 / (2 * r * r), g2 = 1 / (1.4142135623730951 * r);
  const double phi = t == CIRCLE && !b.neumann ? fluxOf(flux) : 0; // (a Neumann state keeps its own: quenchEnsemble's note)
  // the Dirichlet state: Θ(aβ) over the momenta, times the paired oscillators at 2β (a bulk brane on the
  // orbifold: 2 cos²(πm·at) = 1 + cos(2πm·at) of each, Θ(aβ) + Σ_m cos(2πm·at) e^(−aβm²), in place of ½);
  // under a flux the momenta m + φ, from the ground state's (a φ²)
  Theta th = phi != 0 ? thetaShift(a * beta, phi) : theta(a * beta);
  double scale = 1;
  if (bulk(t, b)) {
    const Theta tc = thetaCos(a * beta, TAU_ * b.at);
    th = {th.t0 + tc.t0, th.t1 + tc.t1, th.t2 + tc.t2};
  } else if (t == ORBIFOLD) scale = 0.5;
  const Chiral c = chiral(2 * beta);
  const double U = g2 * th.t0 / c.prod;
  const double um = a * th.t1 / th.t0 + 2 * c.mean - a * phi * phi;
  const double uv = a * a * (th.t2 / th.t0 - (th.t1 / th.t0) * (th.t1 / th.t0)) + 4 * c.var;
  if (t != ORBIFOLD || bulk(t, b)) return {U, um, uv};
  const QuenchEnsemble tw = twistedPart(beta);
  const double wu = scale * U, wt = 0.7071067811865476 * tw.Z, Z = wu + wt;
  const double mean = (wu * um + wt * tw.mean) / Z;
  const double m2 = (wu * (uv + um * um) + wt * (tw.var + tw.mean * tw.mean)) / Z;
  return {Z, mean, m2 - mean * mean};
}

double quenchBeta(Theory t, double R, double mean, double guess, int iterations, QuenchEnsemble *at, const Boundary &bd, double flux) {
  if (!(mean > 0)) { if (at) *at = quenchEnsemble(t, R, BETA_MAX, bd, flux); return BETA_MAX; }
  double lo = fd::log(BETA_MIN), hi = fd::log(BETA_MAX);
  double u = fd::log(std::clamp(guess > 0 ? guess : 1 / mean, BETA_MIN, BETA_MAX));
  const double target = fd::log(mean);
  QuenchEnsemble e{};
  for (int i = 0; i <= iterations; i++) {
    const double b = fd::exp(u);
    e = quenchEnsemble(t, R, b, bd, flux);
    const double g = fd::log(e.mean) - target;
    if (std::abs(g) < 1e-12 || i == iterations) break;
    if (!(g <= 0)) lo = u; else hi = u;
    const double slope = -b * e.var / e.mean;
    double next = slope < 0 ? u - g / slope : 0.5 * (lo + hi);
    next = std::clamp(next, u - 2, u + 2);
    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
    u = next;
  }
  if (at) *at = e;
  return fd::exp(u);
}

int quenchLines(Theory t, double R, double D, QuenchLine *out, int max, const Boundary &b, double flux) {
  if (!quenchable(t)) return 0;
  D = std::min(D, 64.0);
  if (isRational(t)) return rational::quenchLines(t, D, out, max, b.r, b.s); // Cardy's state of (r, s)
  const double r = frameOf(R, b), a = 1 / (2 * r * r), g2 = 1 / (1.4142135623730951 * r);
  const double phi = t == CIRCLE && !b.neumann ? fluxOf(flux) : 0;
  if (phi != 0) {
    // under a flux: the momenta m + φ, each sign its own kind, Δ from the ground state's, a(m² + 2mφ) + 2N
    const int M = static_cast<int>(std::floor(std::sqrt(D / a) + 1e-9)) + 1;
    int n = 0;
    for (int side = 0; side < 2; side++) {
      for (int k = side; k <= M; k++) {
        const int m = side ? -k : k;
        const double dm = a * (m * m + 2 * m * phi);
        for (int N = 0; dm + 2 * N <= D * (1 + 1e-12); N++) {
          if (dm + 2 * N < 1e-12) continue; // the ground state (both, at φ = ½): no sound
          if (n < max) out[n] = {(side ? 1u << 23 : 0u) + 1u + 64u * static_cast<uint32_t>(k) + static_cast<uint32_t>(N), m, N, false, dm + 2 * N, g2 * partitions(N)};
          n++;
        }
      }
    }
    return n;
  }
  const bool inside = bulk(t, b), fractional = t == ORBIFOLD && !inside;
  const double half = fractional ? 0.5 : 1;
  // a bulk brane's momentum m by 2 cos²(πm·at), cos(πm·at) by Chebyshev's recurrence
  const double c1 = inside ? fd::cos(0.5 * TAU_ * b.at) : 1;
  double cPrev = c1, c = 1; // cos(π(m − 1)·at) and cos(πm·at), from m = 0 (cPrev: cos(−π·at))
  int n = 0;
  const int M = static_cast<int>(std::floor(std::sqrt(D / a) + 1e-9));
  for (int m = 0; m <= M; m++) {
    const double dm = a * m * m, w = inside ? 2 * c * c : half;
    for (int N = 0; dm + 2 * N <= D * (1 + 1e-12); N++) {
      if (m == 0 && N == 0) continue; // the vacuum: no sound
      if (n < max) out[n] = {1u + 64u * static_cast<uint32_t>(m) + static_cast<uint32_t>(N), m, N, false, dm + 2 * N, w * g2 * (m ? 2 : 1) * partitions(N)};
      n++;
    }
    const double next = 2 * c1 * c - cPrev; cPrev = c; c = next;
  }
  if (fractional) {
    const double s = 0.7071067811865476;
    for (int K = 0; 0.125 + K <= D * (1 + 1e-12); K++) {
      const double q = oddParts().q[K];
      if (q == 0) continue; // never: every K is a sum of ones
      if (n < max) out[n] = {(1u << 24) + static_cast<uint32_t>(K), 0, K, true, 0.125 + K, s * q};
      n++;
    }
  }
  return n;
}

// ---- What a ring plays ----

int fixedLines(Theory t, double D, Family *out, int max, std::vector<Spin> *spins) {
  D = std::min(D, 64.0);
  constexpr int S = 64; // |spin| ≤ Δ ≤ 64
  if (isRational(t)) {
    // every line a fixed one: (Δ, spin) keyed exactly (den), counts summed
    const long long d = den(t);
    // every state as it comes, then in order of (Δ, spin), each bucket's counts summed in the order they came
    struct Got { long long key; int s; double c; };
    std::vector<Got> got;
    rational::statesDo(t, D, [&](double h, double hb, double c) { got.push_back({keyOf(h + hb, d), static_cast<int>(std::lround(h - hb)), c}); });
    std::stable_sort(got.begin(), got.end(), [](const Got &a, const Got &b) { return a.key != b.key ? a.key < b.key : a.s < b.s; });
    int k = 0;
    for (std::size_t i = 0; i < got.size();) {
      const long long key = got[i].key;
      Family F{static_cast<uint32_t>(k), 0, 0, static_cast<double>(key) / d, 0}; // (the vacuum too, at Δ = 0, silent, as on the other theories)
      F.so = spins ? static_cast<int>(spins->size()) : 0;
      while (i < got.size() && got[i].key == key) {
        const int sp = got[i].s;
        double c = 0;
        for (; i < got.size() && got[i].key == key && got[i].s == sp; i++) c += got[i].c;
        if (std::abs(c) < 1e-6) continue;
        F.count += std::round(c);
        if (spins && k < max) { spins->push_back({std::clamp(sp, -S, S), std::round(c)}); F.sn++; }
      }
      if (F.count == 0) { if (spins) spins->resize(F.so); continue; }
      if (k < max) out[k] = F;
      k++;
    }
    return std::min(k, max);
  }
  // the circles that no radius moves, and the oscillator tower over the vacuum of the one that does
  Part fixed[MAX_PARTS];
  int nf = 0;
  double tower = 0;
  switch (t) {
    case CIRCLE: tower = 1; break;
    case ORBIFOLD: tower = 0.5; fixed[nf++] = {2, 1}; fixed[nf++] = {1, -0.5}; break;
    default: nf = parts(t, 1, fixed); break;
  }
  // their primaries by (Δ, spin h − h̄), each summed
  struct Primary { double delta; int s; double count; };
  std::vector<Primary> ps;
  if (tower != 0) ps.push_back({0, 0, tower});
  for (int i = 0; i < nf; i++) {
    const Part P = fixed[i];
    lattice(P.radius, D, [&](int, int, double h, double hb) { ps.push_back({h + hb, static_cast<int>(std::lround(h - hb)), P.weight}); });
  }
  std::sort(ps.begin(), ps.end(), [](const Primary &a, const Primary &b) { return near(a.delta, b.delta) ? a.s < b.s : a.delta < b.delta; });
  std::vector<Primary> merged;
  for (const Primary &p : ps) {
    if (!merged.empty() && near(merged.back().delta, p.delta) && merged.back().s == p.s) merged.back().count += p.count;
    else merged.push_back(p);
  }
  // the dimensions their oscillators reach, Δ0 + N, each once
  std::vector<double> ds;
  for (const Primary &p : merged)
    for (int N = 0; p.delta + N <= D * (1 + 1e-12); N++) ds.push_back(p.delta + N);
  std::sort(ds.begin(), ds.end());
  std::vector<double> lines;
  for (double d : ds) if (lines.empty() || !near(lines.back(), d)) lines.push_back(d);
  // each line's states by spin: a primary of spin s0, N levels up, has p(a)p(b) states of spin
  // s0 + a − b (a + b = N)
  std::vector<double> bySpin(lines.size() * (2 * S + 1), 0.0);
  for (const Primary &p : merged) {
    for (int N = 0; p.delta + N <= D * (1 + 1e-12); N++) {
      const double d = p.delta + N;
      std::size_t li = std::lower_bound(lines.begin(), lines.end(), d - 1e-9 * (1 + d)) - lines.begin();
      double *row = &bySpin[li * (2 * S + 1)];
      for (int a = 0; a <= N; a++) {
        const int s = std::clamp(p.s + a - (N - a), -S, S);
        row[s + S] += p.count * partitions(a) * partitions(N - a);
      }
    }
  }
  int k = 0;
  for (std::size_t li = 0; li < lines.size(); li++) {
    const double *row = &bySpin[li * (2 * S + 1)];
    Family F{static_cast<uint32_t>(k), 0, 0, lines[li], 0};
    F.so = spins ? static_cast<int>(spins->size()) : 0;
    for (int s = -S; s <= S; s++) {
      const double c = row[s + S];
      if (std::abs(c) < 1e-6) continue; // the ±1/2's cancel exactly
      F.count += std::round(c);
      if (spins && k < max) { spins->push_back({s, std::round(c)}); F.sn++; }
    }
    if (F.count == 0) { if (spins) spins->resize(F.so); continue; }
    if (k < max) out[k] = F;
    k++;
  }
  return std::min(k, max);
}

int movingFamilies(Theory t, double R, double D, Family *out, int max, double flux) {
  if (t != CIRCLE && t != ORBIFOLD) return 0;
  const double a = t == CIRCLE ? fluxOf(flux) : 0;
  if (a != 0) {
    // under a flux: the momentum of the frame R ≥ 1 (m; n below R = 1) signed, positive (and 0) first
    const bool byM = R >= 1;
    const double r2 = R * R, sA = byM ? 1 / (2 * r2) : r2 / 2, sB = byM ? r2 / 2 : 1 / (2 * r2); // the momentum's and the other's units
    D = std::min(D, 64.0);
    const int K = static_cast<int>(std::floor(std::sqrt(D / sA) + 1)), L = static_cast<int>(std::floor(std::sqrt(D / sB)));
    int k = 0;
    for (int side = 0; side < 2; side++) {
      for (int x = side; x <= K && x < 256; x++) {
        const int p = side ? -x : x; // the momentum, signed
        for (int y = 0; y <= L && y < 256; y++) {
          if (x == 0 && y == 0) continue;
          const double d = sA * (p * p + 2 * p * a) + sB * y * y;
          const double mult = y > 0 ? 2 : 1; // (±y; each sign of the momentum its own family)
          const int m = byM ? p : y, n = byM ? y : p;
          for (int N = 0; d + N <= D && N < 256; N++) {
            if (k < max) out[k] = {MOVING | (side ? NEGATIVE : 0u) | static_cast<uint32_t>(std::abs(m) << 16) | static_cast<uint32_t>(std::abs(n) << 8) | static_cast<uint32_t>(N), m, n, static_cast<double>(N), mult * partitions2(N)};
            k++;
          }
        }
      }
    }
    return k;
  }
  // ½ Z_R on the orbifold: (m, n) and (−m, −n) make one state (cos and sin of the boson; only the even
  // survive), so a family of 2 or 4 lattice states counts 1 or 2 there
  const double w = t == CIRCLE ? 1 : 0.5, r2 = R * R;
  D = std::min(D, 64.0);
  const int M = static_cast<int>(std::floor(R * std::sqrt(2 * D))), Nw = static_cast<int>(std::floor(std::sqrt(2 * D) / R));
  int k = 0;
  for (int m = 0; m <= M && m < 256; m++) {
    for (int n = 0; n <= Nw && n < 256; n++) {
      if (m == 0 && n == 0) continue;
      const double d = m * m / (2 * r2) + n * n * r2 / 2;
      const double mult = w * (m > 0 ? 2 : 1) * (n > 0 ? 2 : 1);
      for (int N = 0; d + N <= D && N < 256; N++) {
        if (k < max) out[k] = {MOVING | static_cast<uint32_t>(m << 16) | static_cast<uint32_t>(n << 8) | static_cast<uint32_t>(N), m, n, static_cast<double>(N), mult * partitions2(N)};
        k++;
      }
    }
  }
  return k;
}

// ---- The rational lock ----

void RationalLock::set(int N) {
  N = std::clamp(N, 0, LOCK_MAX);
  if (N == n) return;
  n = N; m = 0;
  const double uMax = 2 * fd::log(R_MAX), uMin = 2 * fd::log(R_MIN);
  // every p/q in lowest terms with 2pq ≤ N and R² in reach, in increasing order
  for (int a = 1; 2 * a <= N; a++)
    for (int b = 1; 2 * a * b <= N; b++) {
      int g = a, h = b;
      while (h) { const int t = g % h; g = h; h = t; }
      if (g != 1) continue;
      const double u = fd::log((double)a / b);
      if (u < uMin - 1e-12 || u > uMax + 1e-12 || m == LOCK_POINTS) continue;
      P[m] = a; Q[m] = b; x[m] = u; m++;
    }
  // insertion sort by x (a few hundred at most, once per N)
  for (int i = 1; i < m; i++)
    for (int j = i; j > 0 && x[j] < x[j - 1]; j--) { std::swap(x[j], x[j - 1]); std::swap(P[j], P[j - 1]); std::swap(Q[j], Q[j - 1]); }
  // neighbours share the gap between them in proportion to 1/pq: the edge sits pq_b/(pq_a + pq_b) of it above a
  for (int i = 0; i + 1 < m; i++) {
    const double a = (double)P[i] * Q[i], b = (double)P[i + 1] * Q[i + 1];
    edge[i] = x[i] + (x[i + 1] - x[i]) * b / (a + b);
  }
  if (m) edge[m - 1] = uMax;
}

double RationalLock::lnR(double lnK) const {
  const double uMax = 2 * fd::log(R_MAX), uMin = 2 * fd::log(R_MIN);
  const double u = std::clamp(2 * lnK, uMin, uMax);
  if (m == 0) return u / 2;
  // the first stretch whose upper edge is above u (an edge itself goes to the stretch above it)
  int lo_ = 0, hi_ = m - 1;
  while (lo_ < hi_) { const int mid = (lo_ + hi_) / 2; if (edge[mid] <= u) lo_ = mid + 1; else hi_ = mid; }
  return x[lo_] / 2;
}

} // namespace cft::model
