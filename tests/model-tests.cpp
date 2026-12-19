// model-tests.cpp — the model against what is known independently of it: modular invariance, T-duality,
// the partition numbers, the central charges, Cardy's formula, the free fermion's Ising model, the Virasoro
// algebra with KMS, and the lattice's zero modes against the derivative of ln Z. Each check names its
// source; the consumers' own suites (Forte's test/2dcft-tests.mjs, PhuzzBox's test/2dcft-tests.mjs) test
// much more of it, through their WebAssembly.

#include <cmath>
#include <cstdio>
#include <numbers>
#include <string>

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
  std::printf("%d of %d checks failed\n", failures, checks);
  return failures ? 1 : 0;
}
