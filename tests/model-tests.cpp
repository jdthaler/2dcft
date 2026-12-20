// model-tests.cpp — the model against what is known independently of it: modular invariance, T-duality,
// the partition numbers, the central charges, Cardy's formula, the free fermion's Ising model, the Virasoro
// algebra with KMS, the lattice's zero modes against the derivative of ln Z, and the warm probes past the circle against
// the theories they equal (the orbifold at r = 1 is the circle at 2, at √2 two Ising models). Each check names its
// source; the consumers' own suites (Forte's test/2dcft-tests.mjs, PhuzzBox's test/2dcft-tests.mjs) test
// much more of it, through their WebAssembly.

#include <cmath>
#include <complex>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include "2dcft-model.h"

using namespace cft::model;

namespace {

int failures = 0, checks = 0;
void near(double got, double want, double tol, const std::string &what) {
  checks++;
  const double err = std::abs(got - want) / std::max(1.0, std::abs(want));
  if (!(err <= tol)) { failures++; std::printf("FAIL %s: %.15g, want %.15g (error %.3g, tolerance %.3g)\n", what.c_str(), got, want, err, tol); }
}
void ok(bool c, const std::string &what) { checks++; if (!c) { failures++; std::printf("FAIL %s\n", what.c_str()); } }

constexpr double PI = std::numbers::pi;
const Theory ISING = static_cast<Theory>(MINIMAL0); // m = 3, the A series' first (2dcft-model.h)

// Z = Σ q^(h − c/24) q̄^(h̄ − c/24) is invariant under τ → −1/τ and τ → τ + 1 (Cardy 1986); at τ1 = 0, S is τ2 → 1/τ2
void modular() {
  const Theory ts[] = {CIRCLE, ORBIFOLD, TETRAHEDRAL, OCTAHEDRAL, ICOSAHEDRAL, ISING, static_cast<Theory>(MINIMAL0 + 4),
                       static_cast<Theory>(ISING0 + 2), static_cast<Theory>(BEYOND0 + 3)};
  for (Theory t : ts)
    for (double R : {1.0, 1.37, 2.9})
      for (double t2 : {0.31, 0.77}) {
        const std::string at = "theory " + std::to_string(t) + " R " + std::to_string(R) + " τ2 " + std::to_string(t2);
        near(partition(t, R, 0, t2), partition(t, R, 0, 1 / t2), 1e-10, "S: " + at);
        near(partition(t, R, 0.23, t2), partition(t, R, 1.23, t2), 1e-10, "T: " + at);
      }
}

// T-duality: the circle at R and at 1/R is one theory (Ginsparg, Applied CFT, §8), and so is the orbifold
void duality() {
  for (Theory t : {CIRCLE, ORBIFOLD})
    for (double R : {1.3, 2.2, 5.0}) near(partition(t, R, 0.1, 0.4), partition(t, 1 / R, 0.1, 0.4), 1e-12, "R ↔ 1/R on theory " + std::to_string(t));
  // the circle's gap, min(1/(2R²), R²/2): its lightest momentum or winding state
  for (double R : {1.0, 1.5, 3.0}) near(gap(CIRCLE, R), std::min(1 / (2 * R * R), R * R / 2), 1e-12, "circle gap at R " + std::to_string(R));
}

// the partition numbers (OEIS A000041): p(10) = 42, p(50) = 204226, p(100) = 190569292
void partitionNumbers() {
  near(partitions(10), 42, 0, "p(10)");
  near(partitions(50), 204226, 0, "p(50)");
  near(partitions(100), 190569292, 0, "p(100)");
  double p2 = 0;
  for (int k = 0; k <= 7; k++) p2 += partitions(k) * partitions(7 - k);
  near(partitions2(7), p2, 0, "P2(7) = Σ p(k) p(7 − k)");
}

// the unitary minimal models' central charges, c = 1 − 6/(m(m + 1)) (Friedan, Qiu and Shenker 1984), A series m = 3 …
void centralCharges() {
  ok(minimalSeries(ISING) == 'A' && minimalM(ISING) == 3, "MINIMAL0 is Ising, A_3");
  for (int i = 0; i < MINIMALS; i++) {
    const Theory t = static_cast<Theory>(MINIMAL0 + i);
    const int m = minimalM(t);
    near(centralCharge(t), 1 - 6.0 / (m * (m + 1)), 1e-15, "c of minimal model " + std::to_string(i));
  }
  near(centralCharge(CIRCLE), 1, 0, "c of the circle");
}

// Ising is the free Majorana fermion: Z = (|θ2/η| + |θ3/η| + |θ4/η|)/2 (Di Francesco, Mathieu and Sénéchal §10.5),
// at τ = iτ2 with q = e^(−2πτ2): θ3/η = q^(−1/24) Π(1 + q^(n−½))², θ4/η = q^(−1/24) Π(1 − q^(n−½))², θ2/η = 2q^(1/12) Π(1 + qⁿ)²
void ising() {
  for (double t2 : {0.2, 0.5, 1.0, 1.9}) {
    const double q = std::exp(-2 * PI * t2);
    double a = 1, b = 1, c = 1;
    for (int n = 1; n < 200; n++) {
      a *= (1 + std::pow(q, n - 0.5)) * (1 + std::pow(q, n - 0.5));
      b *= (1 - std::pow(q, n - 0.5)) * (1 - std::pow(q, n - 0.5));
      c *= (1 + std::pow(q, n)) * (1 + std::pow(q, n));
    }
    const double z = (std::pow(q, -1.0 / 24) * (a + b) + 2 * std::pow(q, 1.0 / 12) * c) / 2;
    near(partition(ISING, 1, 0, t2), z, 1e-11, "Ising as the free fermion at τ2 " + std::to_string(t2));
  }
  // ⟨ε⟩ = η(q)η(q̄)/2Z on a ring of circumference 2π at β (the free fermion's mass term; q = e^(−β), Z with its c/24's)
  for (double beta : {0.4, 1.3, 4.0}) {
    const double q = std::exp(-beta);
    double eta = std::pow(q, 1.0 / 24);
    for (int n = 1; n < 400; n++) eta *= 1 - std::pow(q, n);
    near(isingEnergy(beta, beta), eta * eta / (2 * partition(ISING, 1, 0, beta / (2 * PI))), 1e-11, "Ising ⟨ε⟩ at β " + std::to_string(beta));
  }
  ok(isingEnergy(0, 1) == 0 && isingEnergy(INFINITY, 1) == 0, "Ising ⟨ε⟩ cold is 0");
}

// Cardy's formula: hot, ln Z → (π²c/3)/β, so ⟨Δ⟩ = π²c/(3β²) + c/12 up to terms e^(−4π² gap/β) (Cardy 1986)
void cardy() {
  for (Theory t : {CIRCLE, ORBIFOLD, ISING, static_cast<Theory>(BEYOND0 + 3)})
    for (double beta : {0.05, 0.1}) {
      const double c = centralCharge(t);
      near(ensemble(t, 1.7, beta).mean, PI * PI * c / (3 * beta * beta) + c / 12, 1e-9, "Cardy on theory " + std::to_string(t) + " at β " + std::to_string(beta));
    }
  // the Ensemble's Z is the torus's without its e^(βc/12)
  near(ensemble(ISING, 1, 1.3).Z * std::exp(1.3 * 0.5 / 12), partition(ISING, 1, 0, 1.3 / (2 * PI)), 1e-12, "Ensemble Z against the torus's");
  // solveBeta inverts ⟨Δ⟩(β)
  for (double mean : {0.3, 2.0, 40.0}) near(ensemble(CIRCLE, 2.3, solveBeta(CIRCLE, 2.3, mean)).mean, mean, 1e-11, "solveBeta at ⟨Δ⟩ " + std::to_string(mean));
}

// T + T̄'s lines from the Virasoro algebra: ⟨L_k L_−k⟩ = 2k⟨h⟩ + c(k³ − k)/12, divided by 1 − e^(−βk) by KMS, each side;
// cold the vacuum's (k³ − k)/6 for both sides at c = 1. KMS also gives the giving-back half, pe = e^(−βw) pa, with
// its cross-spectrum the same phase, xe = e^(−βw) xa (detailed balance; the phase convention a second pickup needs).
void energy() {
  static ProbeWork work;
  ProbeLine L[64];
  int n = probeLines(ENERGY, CIRCLE, 1.7, 0, 0, 0, 6, L, 64, work);
  ok(n == 5, "cold T + T̄: lines at k = 2 … 6");
  for (int i = 0; i < n; i++) { const double k = L[i].w; near(L[i].pa, (k * k * k - k) / 6, 1e-12, "cold T + T̄ at k " + std::to_string(k)); near(L[i].pe, 0, 0, "cold, nothing given back"); }
  for (Theory t : {CIRCLE, ORBIFOLD, ISING}) {
    const double beta = 2, theta = 0.7, c = centralCharge(t);
    const Ensemble e = ensemble(t, 1.7, beta);
    n = probeLines(ENERGY, t, 1.7, beta, 0, theta, 6, L, 64, work);
    ok(n >= 5, "hot T + T̄ has its lines");
    for (int i = 0; i < n; i++) {
      const double k = L[i].w, q = std::exp(-beta * k);
      const std::string at = "theory " + std::to_string(t) + " k " + std::to_string(k);
      const double side = (2 * k * e.h + c * (k * k * k - k) / 12) / (1 - q);
      near(L[i].pa, 2 * side, 1e-10, "hot T + T̄, Virasoro and KMS: " + at);
      near(L[i].pe, q * L[i].pa, 1e-10, "detailed balance: " + at);
      near(L[i].xar, L[i].pa * std::cos(k * theta), 1e-10, "spins ±k round the ring: " + at);
      near(L[i].xer, q * L[i].xar, 1e-10, "xe = e^(−βw) xa (re): " + at);
      near(L[i].xei, q * L[i].xai, 1e-10, "xe = e^(−βw) xa (im): " + at);
    }
  }
}

// the circle's zero modes: Δ = (m²/R² + n²R²)/2 has ∂Δ/∂ln R = −2 p_L p_R, so ⟨p_L p_R⟩ = (1/2β) ∂ ln Z/∂ ln R; the
// oscillators don't depend on R
void zeroModeChecks() {
  for (double R : {1.2, 1.7, 3.1})
    for (double beta : {0.3, 0.8, 2.5}) {
      const double d = 1e-5, t2 = beta / (2 * PI);
      const double slope = (std::log(partition(CIRCLE, R * std::exp(d), 0, t2)) - std::log(partition(CIRCLE, R * std::exp(-d), 0, t2))) / (2 * d);
      near(zeroModes(CIRCLE, R, beta).plpr, slope / (2 * beta), 1e-7, "⟨p_L p_R⟩ at R " + std::to_string(R) + " β " + std::to_string(beta));
      const ZeroModes z = zeroModes(CIRCLE, R, beta);
      near(z.h + z.hb, ensemble(CIRCLE, R, beta).mean, 1e-11, "⟨h⟩ + ⟨h̄⟩ = ⟨Δ⟩");
      near(z.pl, 0, 1e-12, "⟨p_L⟩ = 0 at rest, without a flux");
    }
  ok(zeroModes(ORBIFOLD, 1.5, 1).plpr == 0, "zero modes only on the circle");
}


// ---- Warm probes past the circle ----

using C = std::complex<double>;
struct Spectrum { std::vector<ProbeLine> lines; C dc; };
Spectrum spectrum(Probe p, Theory t, double R, double beta, double omega, double theta, double D, const Primary &q = {}) {
  static ProbeWork work;
  Spectrum s;
  s.lines.resize(512);
  double dc[2];
  s.lines.resize(probeLines(p, t, R, beta, omega, theta, D, s.lines.data(), 512, work, dc, q));
  s.dc = {dc[0], dc[1]};
  return s;
}
long wkey(double w) { return std::lround(w * 1048576.0); }
double total(const Spectrum &s) { double x = 0; for (const ProbeLine &l : s.lines) x += l.pa + l.pe; return x; }
// two spectra line by line (by w), each weight against the first's total power
void same(const Spectrum &a, const Spectrum &b, double tol, const std::string &what, double wmax = INFINITY) {
  const double tot = total(a);
  std::map<long, const ProbeLine *> bw;
  for (const ProbeLine &l : b.lines) if (l.w <= wmax) bw[wkey(l.w)] = &l;
  double worst = 0;
  int missing = 0;
  for (const ProbeLine &l : a.lines) {
    if (l.w > wmax) continue;
    const auto it = bw.find(wkey(l.w));
    if (it == bw.end()) { missing += l.pa + l.pe > tol * tot; continue; }
    const ProbeLine &r = *it->second;
    for (double d : {l.pa - r.pa, l.pe - r.pe, l.xar - r.xar, l.xai - r.xai, l.xer - r.xer, l.xei - r.xei}) worst = std::max(worst, std::abs(d) / tot);
    bw.erase(it);
  }
  for (const auto &x : bw) missing += x.second->pa + x.second->pe > tol * tot;
  worst = std::max(worst, std::abs(a.dc - b.dc) / tot);
  checks++;
  if (!(worst <= tol) || missing || a.lines.empty()) { failures++; std::printf("FAIL %s: worst %.3g (tolerance %.3g), %d lines in one alone, %zu lines\n", what.c_str(), worst, tol, missing, a.lines.size()); }
}
// Σ c_i s_i, line by line (by w)
Spectrum combination(std::initializer_list<std::pair<double, Spectrum>> parts) {
  std::map<long, ProbeLine> out;
  Spectrum c;
  for (const auto &[k, s] : parts) {
    for (const ProbeLine &l : s.lines) {
      ProbeLine &o = out[wkey(l.w)];
      o.w = l.w; o.pa += k * l.pa; o.pe += k * l.pe; o.xar += k * l.xar; o.xai += k * l.xai; o.xer += k * l.xer; o.xei += k * l.xei;
    }
    c.dc += k * s.dc;
  }
  for (const auto &x : out) c.lines.push_back(x.second);
  return c;
}
// the spectrum of a product of two independent theories' operators, A B: each transition of the one with each of the
// other's (their w and spins adding, their weights multiplying), from each one's spectrum at θ and at 0 (its weights at w = 0)
Spectrum product(const Spectrum &a, const Spectrum &a0, const Spectrum &b, const Spectrum &b0, double D) {
  struct T { double w, P; C X; };
  const auto transitions = [](const Spectrum &s, const Spectrum &s0) {
    std::vector<T> t;
    for (const ProbeLine &l : s.lines) {
      if (l.pa > 0) t.push_back({l.w, l.pa, {l.xar, l.xai}});
      if (l.pe > 0) t.push_back({-l.w, l.pe, std::conj(C(l.xer, l.xei))});
    }
    if (s0.dc.real() != 0) t.push_back({0, s0.dc.real(), s.dc});
    return t;
  };
  std::map<long, ProbeLine> out;
  Spectrum p;
  for (const T &x : transitions(a, a0))
    for (const T &y : transitions(b, b0)) {
      const double w = x.w + y.w, P = x.P * y.P;
      const C X = x.X * y.X;
      if (std::abs(w) < 1e-9) { p.dc += X; continue; }
      if (std::abs(w) > D + 1e-9) continue;
      ProbeLine &l = out[wkey(std::abs(w))];
      l.w = std::abs(w);
      if (w > 0) { l.pa += P; l.xar += X.real(); l.xai += X.imag(); }
      else { l.pe += P; l.xer += X.real(); l.xei -= X.imag(); }
    }
  for (const auto &x : out) p.lines.push_back(x.second);
  return p;
}

// The orbifold at r = 1 is the circle at R = 2 (Ginsparg, Nucl. Phys. B 295 (1988) 153; Dijkgraaf, Verlinde and Verlinde,
// Commun. Math. Phys. 115 (1988) 649): its twist field σ (h = h̄ = 1/16) is the circle's e^(iX/2), its excited twist field τ
// (h = h̄ = 9/16) the circle's e^(3iX/2), its cos X the circle's (2, 0). At r = √2 it is two Ising models: σ one's spin field,
// cos(2X/√2) one's energy ε, cos(X/√2) the two spins' product, τ one's energy times the other's spin, and its modulus ∂X∂̄X
// the two energies'. Each warm spectrum against the other's, on rings at rest and turning; then on each new
// probe detailed balance at rest (pe = e^(−βw) pa, xe = e^(−βw) xa), a second pickup at −θ the conjugate with the same
// lines, and the cold limit (β → ∞: the cold spectrum).
void warmProbes() {
  const double S2 = std::sqrt(2.0);
  const Primary sigmaOrb{1, 0, 1, 1}, tauOrb{1, 0, 2, 1}, ising2{1, 0, 0, 2};
  struct Ring { double beta, omega, theta; };
  const Ring rings[] = {{3, 0, 0.3}, {2, 0, 1.1}, {8, 0, 0.4}, {4, -0.6, 2.0}, {20, 0.9, 0.3}, {2.5, 0.2, 2.5}};
  for (const Ring &g : rings)
    for (double D : {12.0, 64.0}) {
      const std::string at = " at β " + std::to_string(g.beta) + " Ω " + std::to_string(g.omega) + " D " + std::to_string(D);
      const double tol = D > 20 ? 1e-8 : 1e-10;
      same(spectrum(LIGHTEST, ORBIFOLD, 1, g.beta, g.omega, g.theta, D), spectrum(LIGHTEST, CIRCLE, 2, g.beta, g.omega, g.theta, D), tol, "orbifold σ at 1 = circle e^(iX/2) at 2" + at);
      same(spectrum(PRIMARY, ORBIFOLD, 1, g.beta, g.omega, g.theta, D, sigmaOrb), spectrum(LIGHTEST, CIRCLE, 2, g.beta, g.omega, g.theta, D), tol, "orbifold Primary σ at 1" + at);
      same(spectrum(PRIMARY, ORBIFOLD, 1, g.beta, g.omega, g.theta, D, tauOrb), spectrum(PRIMARY, CIRCLE, 2, g.beta, g.omega, g.theta, D, {3, 0, 0, 1}), tol, "orbifold τ at 1 = circle e^(3iX/2) at 2" + at);
      same(spectrum(PRIMARY, ORBIFOLD, 1, g.beta, g.omega, g.theta, D, {1, 0, 0, 1}), spectrum(PRIMARY, CIRCLE, 2, g.beta, g.omega, g.theta, D, {2, 0, 0, 1}), tol, "orbifold cos X at 1 = circle (2, 0) at 2" + at);
      same(spectrum(LIGHTEST, ISING, 1, g.beta, g.omega, g.theta, D), spectrum(LIGHTEST, ORBIFOLD, S2, g.beta, g.omega, g.theta, D), tol, "Ising σ = orbifold σ at √2" + at);
      // (ε₁ ± ε₂)/√2: Ising's lines, its static weight ± ⟨ε⟩² (the two copies' one-point functions, at w = 0 alone)
      Spectrum ie = spectrum(PRIMARY, ISING, 1, g.beta, g.omega, g.theta, D, ising2), plus = spectrum(PRIMARY, ORBIFOLD, S2, g.beta, g.omega, g.theta, D, {2, 0, 0, 1}),
               minus = spectrum(PRIMARY, ORBIFOLD, S2, g.beta, g.omega, g.theta, D, {0, 1, 0, 1});
      near(0.5 * (plus.dc.real() + minus.dc.real()), ie.dc.real(), 1e-10, "ε₁ ± ε₂ at w = 0 about Ising's" + at);
      ok(plus.dc.real() > ie.dc.real() && ie.dc.real() > minus.dc.real(), "⟨ε⟩² ≥ 0 at w = 0" + at);
      ie.dc = plus.dc = minus.dc = 0;
      same(ie, plus, tol, "Ising ε = orbifold cos(2X/√2) at √2" + at);
      same(ie, minus, tol, "Ising ε = orbifold (0, 1) at √2" + at);
      if (D > 20) continue;
      // (each factor past D, for a product's lines near D given back by one of them)
      const double F = D + 16;
      const Spectrum e = spectrum(PRIMARY, ISING, 1, g.beta, g.omega, g.theta, F, ising2), e0 = spectrum(PRIMARY, ISING, 1, g.beta, g.omega, 0, F, ising2);
      const Spectrum s = spectrum(LIGHTEST, ISING, 1, g.beta, g.omega, g.theta, F), s0 = spectrum(LIGHTEST, ISING, 1, g.beta, g.omega, 0, F);
      same(spectrum(MODULUS, ORBIFOLD, S2, g.beta, g.omega, g.theta, D), product(e, e0, e, e0, D), 1e-10, "orbifold modulus at √2 = ε ⊗ ε" + at);
      same(spectrum(PRIMARY, ORBIFOLD, S2, g.beta, g.omega, g.theta, D, {1, 0, 0, 1}), product(s, s0, s, s0, D), 1e-10, "orbifold cos(X/√2) at √2 = σ ⊗ σ" + at);
      same(spectrum(PRIMARY, ORBIFOLD, S2, g.beta, g.omega, g.theta, D, tauOrb), product(e, e0, s, s0, D), 1e-10, "orbifold τ at √2 = ε ⊗ σ" + at);
    }
  // the twist fields on hot rings (as hot as Forte's Ring temperature takes τ, β = 2/9 a side; the circle's own lines, from its
  // vacuum series to NB levels, hold to about 1e-8 there, and only to D ≈ 12)
  for (const Ring &g : {Ring{0.4, 0, 0.7}, Ring{0.44, 0.5, 1.3}, Ring{0.25, 0.1, 0.7}, Ring{0.22, 0, 2.1}, Ring{1.1, -0.8, 0.9}}) {
    const std::string at = " at β " + std::to_string(g.beta) + " Ω " + std::to_string(g.omega);
    same(spectrum(PRIMARY, ORBIFOLD, 1, g.beta, g.omega, g.theta, 12, tauOrb), spectrum(PRIMARY, CIRCLE, 2, g.beta, g.omega, g.theta, 12, {3, 0, 0, 1}), 1e-8, "hot orbifold τ at 1 = circle e^(3iX/2) at 2" + at);
    same(spectrum(PRIMARY, ORBIFOLD, 1, g.beta, g.omega, g.theta, 12, sigmaOrb), spectrum(LIGHTEST, CIRCLE, 2, g.beta, g.omega, g.theta, 12), 1e-8, "hot orbifold σ at 1 = circle e^(iX/2) at 2" + at);
  }
  // Δ = 2 at r = 1, where the orbifold is the circle at R = 2 (Ginsparg; Dijkgraaf, Verlinde and Verlinde): the
  // orbifold's ∂X∂̄X is (V(4,0) + V(0,1))/√2 there and its cos 2X is (V(4,0) + V(0,1))/2 + ∂X∂̄X/√2, the circle's
  // three scalars of weights (1, 1), each a two-point function of its own (their charges differ)
  for (const Ring &g : {Ring{3, 0, 0.3}, Ring{2, 0.5, 1.0}, Ring{0.5, 0, 1.1}, Ring{1.2, -0.4, 2.2}})
    for (double D : {12.0, 32.0}) {
      const std::string at = " at β " + std::to_string(g.beta) + " Ω " + std::to_string(g.omega) + " D " + std::to_string(D);
      const Spectrum a = spectrum(PRIMARY, CIRCLE, 2, g.beta, g.omega, g.theta, D, {4, 0, 0, 1}), b = spectrum(PRIMARY, CIRCLE, 2, g.beta, g.omega, g.theta, D, {0, 1, 0, 1}),
                     mod = spectrum(MODULUS, CIRCLE, 2, g.beta, g.omega, g.theta, D);
      same(spectrum(MODULUS, ORBIFOLD, 1, g.beta, g.omega, g.theta, D), combination({{0.5, a}, {0.5, b}}), 1e-11, "orbifold modulus at 1 = circle (V(4,0) + V(0,1))/√2 at 2" + at);
      same(spectrum(PRIMARY, ORBIFOLD, 1, g.beta, g.omega, g.theta, D, {2, 0, 0, 1}), combination({{0.25, a}, {0.25, b}, {0.5, mod}}), 1e-11, "orbifold cos 2X at 1 = circle's at 2" + at);
    }
  // the orbifold's cosines up to h, h̄ ≤ WARM_H: past it, cold
  ok(probeHot(PRIMARY, ORBIFOLD, {2, 0, 0, 1}, 1) && probeHot(PRIMARY, ORBIFOLD, {0, 1, 0, 1}, 2.4) && probeHot(PRIMARY, ORBIFOLD, {1, 0, 1, 1}, 8) && probeHot(PRIMARY, ORBIFOLD, tauOrb, 8),
     "light cosines, σ and τ warm at their radii");
  ok(!probeHot(PRIMARY, ORBIFOLD, {3, 0, 0, 1}, 1) && !probeHot(PRIMARY, ORBIFOLD, {0, 1, 0, 1}, 2.5) && probeHot(PRIMARY, ORBIFOLD, {3, 0, 0, 1}), "heavier cosines cold at theirs");
  same(spectrum(PRIMARY, ORBIFOLD, 2.5, 0.5, 0.3, 0.7, 32, {0, 1, 0, 1}), spectrum(PRIMARY, ORBIFOLD, 2.5, 0, 0, 0.7, 32, {0, 1, 0, 1}), 0, "a heavier cosine on a warm orbifold sounds as on a cold one");
  // cos(X/r), the lightest past r = 2, as its Primary (1, 0)
  for (double r : {2.5, 3.7}) same(spectrum(LIGHTEST, ORBIFOLD, r, 3, 0.3, 0.8, 16), spectrum(PRIMARY, ORBIFOLD, r, 3, 0.3, 0.8, 16, {1, 0, 0, 1}), 1e-10, "orbifold lightest past r = 2 = its cos(X/r) at " + std::to_string(r));
  struct Probed { Probe p; Theory t; double R; Primary q; const char *name; };
  const Probed probes[] = {{LIGHTEST, ORBIFOLD, 1.3, {}, "orbifold σ"}, {PRIMARY, ORBIFOLD, 1.3, tauOrb, "orbifold τ"}, {PRIMARY, ORBIFOLD, 1.3, {1, 1, 0, 1}, "orbifold cos (1, 1)"},
                           {MODULUS, ORBIFOLD, 1.3, {}, "orbifold modulus"}, {LIGHTEST, ORBIFOLD, 2.6, {}, "orbifold cos(X/r)"},
                           {LIGHTEST, ISING, 1, {}, "Ising σ"}, {PRIMARY, ISING, 1, ising2, "Ising ε"}};
  for (const Probed &x : probes) {
    ok(probeHot(x.p, x.t, x.q), std::string(x.name) + " is warm");
    const double beta = 2.5, theta = 0.9;
    const Spectrum a = spectrum(x.p, x.t, x.R, beta, 0, theta, 24), b = spectrum(x.p, x.t, x.R, beta, 0, -theta, 24);
    const double tot = total(a);
    bool kms = !a.lines.empty(), conj = a.lines.size() == b.lines.size(), positive = true;
    for (size_t i = 0; i < a.lines.size(); i++) {
      const ProbeLine &l = a.lines[i];
      const double q = std::exp(-beta * l.w), e = 1e-10 * tot;
      kms = kms && std::abs(l.pe - q * l.pa) <= e && std::abs(l.xer - q * l.xar) <= e && std::abs(l.xei - q * l.xai) <= e;
      positive = positive && l.pa >= 0 && l.pe >= 0;
      if (i < b.lines.size()) {
        const ProbeLine &m = b.lines[i];
        conj = conj && l.key == m.key && l.w == m.w && l.pa == m.pa && std::abs(l.xar - m.xar) <= e && std::abs(l.xai + m.xai) <= e && std::abs(l.xei + m.xei) <= e;
      }
    }
    ok(kms, std::string(x.name) + ": detailed balance at rest");
    ok(positive, std::string(x.name) + ": every line's weights ≥ 0");
    ok(conj, std::string(x.name) + ": at −θ the same lines, X conjugated");
    // (at every θ the same lines, keys and weights: what is kept is chosen without θ)
    const Spectrum c = spectrum(x.p, x.t, x.R, 0.8, 0.5, 0, 64), d = spectrum(x.p, x.t, x.R, 0.8, 0.5, 2.3, 64);
    bool keep = !c.lines.empty() && c.lines.size() == d.lines.size();
    for (size_t i = 0; keep && i < c.lines.size(); i++) keep = c.lines[i].key == d.lines[i].key && c.lines[i].w == d.lines[i].w && c.lines[i].pa == d.lines[i].pa && c.lines[i].pe == d.lines[i].pe;
    ok(keep, std::string(x.name) + ": the same lines at every θ");
    // (a cold family's lines run to D past its own Δ, a warm spectrum's to D)
    same(spectrum(x.p, x.t, x.R, 400, 0, theta, 24), spectrum(x.p, x.t, x.R, 0, 0, theta, 24), 1e-12, std::string(x.name) + ": cold limit", 24);
  }
  ok(!probeHot(PRIMARY, static_cast<Theory>(MINIMAL0 + 1), {}), "the tricritical Ising model stays cold");
}

} // namespace

int main() {
  modular();
  duality();
  partitionNumbers();
  centralCharges();
  ising();
  cardy();
  energy();
  zeroModeChecks();
  warmProbes();
  std::printf("%d of %d checks failed\n", failures, checks);
  return failures ? 1 : 0;
}
