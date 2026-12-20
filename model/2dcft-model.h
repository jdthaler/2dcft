// 2dcft-model.h — the physics (shared by Forte's 2d CFTs and PhuzzBox's Conformal Ring): the catalog of unitary c = 1 conformal field theories, as spectra, and
// a ring of one of them in thermal equilibrium.
//
// Every unitary c = 1 CFT with a discrete spectrum is a compact boson on a circle of radius R, its
// Z2 orbifold at radius R, or one of three isolated theories, SU(2)_1 orbifolded by the
// tetrahedral, octahedral or icosahedral group (Ginsparg, Applied CFT, §8; proved complete by
// Eberhardt and Levine, arXiv:2609.16111). Radii here put the self-dual point at R = 1, so
// T-duality is R ↔ 1/R (Ginsparg's r is R/√2).
//
// Each theory's torus partition function is a sum of circle partition functions,
//   Z_R = |η|^(−2) Σ_{m,n} q^((m/R + nR)²/4) q̄^((m/R − nR)²/4),
//   Z_orb(R) = (Z_R + 2 Z_2 − Z_1)/2,   Z_T = (−Z_1 + Z_2 + 2 Z_3)/2,
//   Z_O = (−Z_1 + Z_2 + Z_3 + Z_4)/2,   Z_I = (−Z_1 + Z_2 + Z_3 + Z_5)/2,
// so its states are those circles' (with weights ±1/2 and 1 that always add up to whole,
// non-negative counts). A circle's states are a lattice of primaries (momentum m, winding n), with
// h = (m/R + nR)²/4 and h̄ = (m/R − nR)²/4, and each primary's descendants: a + b oscillator levels
// above it, p(a)·p(b) of them, p being the partition numbers (the 1/|η|² of a free boson).
//
// On a ring of circumference L a state of dimension Δ = h + h̄ has energy 2πvΔ/L above the
// vacuum's (Cardy). A player sizes the ring so that a chosen Δ sounds at a chosen note (Forte: a key's
// gap at the key's note, state i at f_key · Δ_i / Δ_gap; PhuzzBox: probeNote at the Ring note).
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

#include "2dcft-fft.h"

namespace cft::model {

enum Theory : int { CIRCLE = 0, ORBIFOLD = 1, TETRAHEDRAL = 2, OCTAHEDRAL = 3, ICOSAHEDRAL = 4 };
// The c < 1 theories follow, the unitary minimal models (2dcft-minimal.h): MINIMAL0 + i in the order
// m = 3 … 30, at each m its A series, then D (m ≥ 5), then E (m = 11, 12, 17, 18, 29, 30). They have
// no radius, as T, O and I have none.
constexpr int MINIMAL0 = 5, MINIMALS = 60;
// Then the known theories with 1 < c < 3/2 (2dcft-rational.h): the Ising model times each minimal model,
// ISING0 + i (from Ising², the orbifold at R = √2, at c = 1), then BEYOND0 + i: the ℤ_k parafermions
// k = 5 … 9, the N = 1 minimal models m = 5 … 30, W₃(5, 6) and W₃(6, 7), the cosets SU(2)_3 × SU(2)_3 /
// SU(2)_6 and SU(2)_4 × SU(2)_3 / SU(2)_7, and the tricritical Ising model squared.
constexpr int ISING0 = MINIMAL0 + MINIMALS, BEYOND0 = ISING0 + MINIMALS, BEYONDS = 36;
constexpr int THEORIES = BEYOND0 + BEYONDS;
bool isMinimal(Theory t);
bool isRational(Theory t);      // a minimal model or any theory after them: no radius, a finite set of representations
int minimalM(Theory t);         // its m
char minimalSeries(Theory t);   // 'A', 'D' or 'E'
char minimalSide(Theory t);     // a D or E model's: the side its graph is on, 'r' or 's' (0 on the A series)
int minimalNodes(Theory t);     // and its nodes (2dcft-minimal.h)
double centralCharge(Theory t); // 1 on the c = 1 catalog

constexpr int MAX_PARTS = 5;     // circle partition functions in a theory's sum, at most
constexpr int MAX_LEVEL = 400;   // descendant levels the partition numbers go up to
constexpr double R_MIN = 0.125, R_MAX = 8; // the radii the model reaches (with their duals)

// One circle partition function in a theory's sum, Z = Σ weight · Z_radius.
struct Part { double radius, weight; };
// The circle partition functions that make the theory at R (R matters on the two lines only; on
// them R and 1/R are the same theory, and the radius used is the one ≥ 1).
int parts(Theory t, double R, Part *out);

// The radius ≥ 1 that stands for R on its line (T-duality): R itself, or exactly 1/R.
double dual(double R);

// ---- Flux through the ring ----
//
// The circle's boson has a U(1) symmetry for each of its charges, momentum and winding. A flux Φ through the
// ring is a background field for the winding's (the shifts of the dual field X̃), with holonomy e^(2πiΦ/Φ₀)
// round it: every field of winding n picks up e^(2πinΦ/Φ₀) going once round the ring, the ring's states are
// the twisted sector's, and their momenta are shifted by a = Φ/Φ₀, m → m + a (Aharonov and Bohm's ring, whose
// rotor states are the momenta: Byers and Yang):
//   h = ((m + a)/R + nR)²/4,  h̄ = ((m + a)/R − nR)²/4,  spin (m + a)n,
// in the frame of R ≥ 1 (below R = 1, on the T-dual circle's: the winding n there, as R and 1/R are one theory).
// Half a quantum makes the fields of odd winding antiperiodic. The spectrum at a, −a and a + 1 is one, so a
// stands for its distance to the nearest whole number, fluxOf(Φ) ∈ [0, ½] (within 1e-9 of 0 or ½ taken as
// it, where lines meet and merge). The ground state is the twisted
// sector's, m = n = 0 at a²/2R² (two of them, m = 0 and −1, at a = ½): with a flux every Δ here is measured
// from it, so the oscillations over it stay at whole numbers and the momenta's lines move,
// (m² + 2ma)/2R²: the ladder 1, 4, 9, 16 … × the note splits as m and −m part, to m(m + 1) × the note at
// a = ½ (2, 6, 12, 20 …, each twice; the −1's at 0, the second ground state). Only the circle has the flux: the orbifold's reflection X → −X flips
// the U(1), the isolated theories and the rational ones have none (their symmetries are finite), and
// their rings ignore it.
double fluxOf(double phi);

// The partition numbers p(k), k ≤ MAX_LEVEL; and the two-boson ones, P2(N) = Σ_k p(k) p(N − k),
// the number of descendant states N levels above a primary, counting both sides.
double partitions(int k);
double partitions2(int N);
// The same as tables, p(0 … MAX_LEVEL) and P2(0 … MAX_LEVEL), for loops that read many.
const double *partitionTable();
const double *partitionTable2();

// The theory's states as distinct scaling dimensions Δ = h + h̄ (every spin together) with their
// degeneracies, from Δ = 0 (the vacuum, 1) up to deltaMax, in increasing order. Returns how many
// it wrote (at most max; the lowest ones first). Allocates: not for the audio thread.
struct Line { double delta, count; };
int spectrum(Theory t, double R, double deltaMax, Line *out, int max);

// The same states with their weights (h, h̄) apart, for the tests: distinct (h, h̄) pairs up to
// h + h̄ ≤ deltaMax with their degeneracies, in increasing Δ. On the circle under a flux (fluxOf) the twisted
// sector's, (h, h̄) as they are (not from its ground state's).
struct State { double h, hb, count; };
int states(Theory t, double R, double deltaMax, State *out, int max, double flux = 0);

// The lightest operator's dimension, the smallest Δ > 0 (the gap), from the spectrum; and the same
// in closed form (min(1/(2R²), R²/2) on the circle, with 1/8 on the orbifold; 1/18, 1/32 and 1/50
// on the isolated three), which the engine uses.
double gap(Theory t, double R);
double gapOf(Theory t, double R);

// The torus partition function Z(τ, τ̄) at τ = τ1 + iτ2, summed from each circle's lattice and
// |η(τ)|², with the c/24's: Σ q^(h − 1/24) q̄^(h̄ − 1/24). Under a flux, the twisted sector's (its spins
// (m + a)n not whole: Σ cos(2πτ1 s) …, real as its spectrum is symmetric under h ↔ h̄).
double partition(Theory t, double R, double tau1, double tau2, double flux = 0);

// ---- The ring, hot ----
//
// The ring in equilibrium at inverse temperature β (in units of the energy per unit Δ, so a state
// of dimension Δ has Boltzmann weight e^(−βΔ)), turning at angular velocity Ω (a fraction of the
// speed of its waves, |Ω| < 1): ρ ∝ e^(−β(H − ΩP)), so a state of spin s = h − h̄ (its momentum
// around the ring) weighs e^(−β(Δ − Ωs)) = e^(−β(1−Ω)h − β(1+Ω)h̄): the left movers at temperature
// T/(1 − Ω), the right movers at T/(1 + Ω). Its partition function on the circle of states,
// Z = Σ_i c_i e^(−β(Δ_i − Ωs_i)) (the torus Z at τ = (βΩ + iβ)/2π without its e^(β/12)), is summed
// exactly: each circle's lattice, Σ_{m,n} e^(−β(m²/2R² + n²R²/2 − Ωmn)) (at Ω = 0 a product of two
// theta functions, Θ(β/2R²) Θ(βR²/2)), and the oscillators, 1/Π_k (1 − e^(−β(1−Ω)k))(1 − e^(−β(1+Ω)k)).
// mean = ⟨Δ⟩, the energy; slope = −∂⟨Δ⟩/∂β at fixed Ω (at Ω = 0 the variance of Δ); h and hb its
// two halves, ⟨h⟩ and ⟨h̄⟩ (h − h̄ the spin: equal when the ring does not turn); and the lattice's
// own share of them (the primaries' p_L²/4 and p_R²/4, without the oscillators: the circle's
// zero modes), with ⟨h h̄⟩ over the lattice, in lh, lhb, lhhb (summed over every part as weighed).
// Under a flux (on the circle), Z and mean from its ground state (Σ e^(−β(Δ − Δ₀ − Ωs)), ⟨Δ⟩ − Δ₀), h, hb,
// lh, lhb and lhhb as they are (⟨L₀⟩, as T + T̄ needs them). Turning fast under a flux, states with spin can lie
// under the ground state (Δ − Δ₀ − Ωs < 0) and their weights grow without bound as Ω → 1: ground is the least
// Δ − Δ₀ − Ωs (≤ 0; 0 but there), and Z is taken from it, Σ e^(−β(Δ − Δ₀ − Ωs − ground)).
// (spin: Cov(Δ, s), s = h − h̄, so that ∂⟨Δ⟩/∂Ω = β·spin at fixed β; 0 on a ring at rest, whose spins are even)
struct Ensemble { double Z, mean, slope, h = 0, hb = 0, lh = 0, lhb = 0, lhhb = 0, ground = 0, spin = 0; };
// A circle's zero modes, for the currents ∂X (its modes a_k, a_0 = p_L) and ∂̄X (ā_k, ā_0 = p_R): their
// means, and p_L p_R's, over the lattice at β (≤ 0: cold, the ground state), with the mean weights ⟨h⟩
// and ⟨h̄⟩ (oscillators too). Zero on every theory but the circle.
struct ZeroModes { double h = 0, hb = 0, pl = 0, pr = 0, plpr = 0; };
// The fastest a ring turns, in v: Rotation's 100 %, a hair short of v, where β would be infinite and the
// lattice's sums would never end (its right movers' share of the energy by then negligible). Every function
// here that takes a rim speed holds it within ±OMEGA_MAX.
constexpr double OMEGA_MAX = 0.9999;
inline double turnable(double omega) { return std::clamp(omega, -OMEGA_MAX, OMEGA_MAX); }
Ensemble ensemble(Theory t, double R, double beta, double omega = 0, double flux = 0);
ZeroModes zeroModes(Theory t, double R, double beta, double omega = 0, double flux = 0);
// The Ising model's energy operator ε on a ring at βL = β(1 − Ω), βR = β(1 + Ω) (the ring's circumference
// 2π, ε normalised on the plane): its one-point function, ⟨ε⟩ = η(q)η(q̄)/2Z (the free fermion's: only
// the σ module has ε in it, C_σεσ = ½), 0 cold (βL or βR ≤ 0 or infinite) and vanishing hot.
double isingEnergy(double bl, double br);
// The β whose mean dimension is `mean` (> 0) at rotation omega, by Newton's method in ln β from
// `guess` (0: none), at most `iterations` steps (the engine takes a few a chunk, from the last
// chunk's), until ln⟨Δ⟩ is within `tol` of ln mean. The ensemble at that β in *at, when given. With
// `known`, the ensemble at `guess` itself and rim speed knownOmega (the last chunk's answer, unchanged
// but for the energy and the rim speed), which the first step takes in place of computing it again: at
// this omega, its ⟨Δ⟩ moved by β·spin·(omega − knownOmega).
double solveBeta(Theory t, double R, double mean, double omega = 0, double guess = 0, int iterations = 60, Ensemble *at = nullptr, double flux = 0,
                 const Ensemble *known = nullptr, double tol = 1e-12, double knownOmega = 0);

// ---- Probes ----
//
// A strike is a probe. HEAT is the heat a mallet leaves: the ring shares it out in equilibrium
// (above). The others are a local operator O acting on a ring at temperature 1/β turning at Ω; what
// it sounds is the ring's spectral function,
//   G(t, x) = Tr ρ O(t, x) O(0, 0) = Σ_{m,n} ρ_m |⟨n|O|m⟩|² e^(−iωt + iΔs·x),  ω = E_n − E_m, Δs = s_n − s_m,
// a line at each |ω|: the ring taking ω from the probe (ω > 0) or giving it (ω < 0). At β = ∞ the
// ring is in its vacuum and G is the operator's own conformal family. Three operators every theory has:
//   ENERGY: the energy density T + T̄ (Δ = 2, spin ±2), its lines the Virasoro modes L_{−k} and L̄_{−k}:
//     ⟨L_k L_{−k}⟩ = (2k⟨h⟩ + (k³ − k)/12)/(1 − e^(−β_L k)) (the algebra, with c = 1, and KMS), exact in
//     every theory from its ⟨h⟩, β_L = β(1 − Ω) (and the right movers' with ⟨h̄⟩, β_R = β(1 + Ω)).
//   MODULUS: the one exactly marginal operator (Δ = 2, spin 0): ∂X∂̄X on the circle and the orbifold,
//     Σ_a J^a J̄^a on T, O and I.
//   LIGHTEST: the lightest operator (Δ = the gap, spin 0): cos(X/R) on the circle (momentum; the
//     winding's below R = 1), the twist field on the orbifold up to R = 2, on T, O and I the first rung
//     of a rotor ladder.
// Cold, each is exact in every theory: a scalar of dimension Δ (h = h̄ = Δ/2) has lines at Δ + N,
// weights Σ_{a+b=N} (2h)_a (2h)_b/(a! b!) = (2Δ)_N/N!, spins a − b. Hot, ENERGY is exact everywhere;
// MODULUS and LIGHTEST are computed on the circle, from the free boson by Wick's theorem (its zero
// modes in the lattice's ensemble, its oscillators each in its own); on the orbifold, its circle's
// states (half of them, those even under X → −X), their trace with the reflection, and the twisted
// sector, the twist fields σ and τ from the double cover's Prym period (2dcft-warm.h); on the Ising model
// (LIGHTEST its spin field σ) from its torus correlator; on the other theories they stay cold
// (their hot spectra need the theory's OPE coefficients and torus blocks).
// QUENCH is the ring let go from a boundary state (below, Quench). On the minimal models T + T̄'s
// vacuum term is c(k³ − k)/12; they have no modulus.
// PRIMARY: any primary O of the theory (below, Primary), of weights (h, h̄): cold, its family, lines at
// h + h̄ + N of spins h − h̄ + a − b, weights Σ_{a+b=N} (2h)_a (2h̄)_b/(a! b!), exact in every theory (its
// two-point function on the cylinder is fixed by conformal symmetry alone); hot on the circle, its
// vertex operators by Wick's theorem as LIGHTEST's; on the orbifold, its cosines as the circle's (in
// the four sectors, as LIGHTEST's; up to h, h̄ ≤ WARM_H) and the twist fields σ and τ; on the Ising model, σ and ε.
enum Probe { HEAT = 0, ENERGY = 1, MODULUS = 2, LIGHTEST = 3, QUENCH = 4, PRIMARY = 5 };
constexpr int PROBES = 6;
// PRIMARY's operator. On the two lines (sector 0) the vertex operator of momentum m and winding n,
// e^(i(mX/R + nRX̃)), h = (m/R + nR)²/4, h̄ = (m/R − nR)²/4, spin mn (on the orbifold its cosine, with
// (−m, −n) one operator); on the orbifold also the twist field σ (sector 1, h = h̄ = 1/16) and the excited
// twist field τ (sector 2, h = h̄ = 9/16), at either fixed point. On every other theory the index-th
// lightest of its primaries (primaries()).
struct Primary {
  int m = 1, n = 0, sector = 0, index = 1;
  bool operator==(const Primary &) const = default;
};
struct Field { double h, hb; };
constexpr int PRIMARY_MAX = 48;
constexpr int PRIMARY_CHARGE = 6; // |m|, |n| at most
// A theory's primaries other than the identity, lightest first (by Δ, then |spin|, then spin), each
// (h, h̄) once, at most PRIMARY_MAX; none on the two lines (m and n name theirs). Of the Virasoro algebra
// on T, O and I (virasoroPrimaries) and the minimal models (their modular invariant's pairs); of the
// chiral algebra on the theories past c = 1 (their representations; on a product every pair of its
// factors'). Built once per theory: allocates the first time.
const std::vector<Field> &primaries(Theory t);
// The operator q names on theory t at radius R; {0, 0} when it names none (the identity).
Field primaryOf(Theory t, double R, const Primary &q);
// The Virasoro primaries of a c = 1 theory's spectrum up to Δ ≤ D, from its states, each character
// taken away in turn, lightest first: p(N) states N levels above a generic h, p(N) − p(N − k − 1) above
// a degenerate one, h = k²/4. Allocates.
struct PrimaryCount { double h, hb, count; };
std::vector<PrimaryCount> virasoroPrimaries(Theory t, double R, double D);
// Whether the theory has the probe: no modulus on the minimal models, no quench where no boundary
// state is built, no primary where q names none (a strike with one it lacks heats the ring).
bool probeExists(Probe p, Theory t, const Primary &q = {});
// A probe's line at w > 0 (in units of the energy per unit Δ): the weight of the ring taking it
// (pa) and giving it (pe), each with its cross-spectrum at a second pickup θ round the ring,
// Σ_s P_s e^(isθ) over the line's spins s (the momentum the ring takes with it, as it takes w).
// key: the line's name, kept as R moves: k for ENERGY and MODULUS (w = k), N for a cold family,
// (j + 2048)·4096 + N + 2048 for LIGHTEST on a hot circle, w = jΔ + N (and for cos(X/r) on a hot
// orbifold, its twisted sector's lines at j = 0); on a hot orbifold σ's and τ's, 1 << 30 with the state it
// leaves (warm::twistLines); on a hot Ising model, 8w for σ and w for ε.
struct ProbeLine { uint32_t key; double w, pa, pe, xar, xai, xer, xei; };
// The Δ that sits on the note (a key's, or a pedal's Ring note): 1 for ENERGY and MODULUS (their lowest lines are 2, 3, 4 …
// times it, a missing fundamental), the gap for LIGHTEST and HEAT.
double probeNote(Probe p, Theory t, double R, const Primary &q = {});
// Whether the probe's hot spectrum is computed for the theory (else a hot ring sounds as a cold one):
// HEAT and ENERGY everywhere; every probe on the circle; MODULUS, LIGHTEST and PRIMARY on the
// orbifold; LIGHTEST and PRIMARY (σ, ε) on the Ising model. Given R (> 0), also whether at R: the
// orbifold's cosines only up to WARM_H a side (h, h̄ ≤ 3/2; past it their twisted sectors' series reach
// past what the FFT holds at a hot ring's temperatures, so they stay cold).
constexpr double WARM_H = 1.5;
bool probeHot(Probe p, Theory t, const Primary &q = {}, double R = 0);
// What probeLines works in, allocated once.
struct ProbeWork {
  FFT fft;                                 // the oscillators' distributions, by their generating functions
  std::vector<std::complex<double>> a, b, c, d, e; // (each the FFT's size)
  std::vector<ProbeLine> raw;                     // lines before they merge
  struct Start { int m, n; double p, xr, xi; };
  std::vector<Start> starts;                      // a vertex operator's zero-mode starts
  struct Slot { int w = -1, line = -1; };        // a line's w on a grid of 2⁻²⁰ (−1: empty), and where it is
  std::vector<Slot> slot;                         // a hash of lines by w, to merge them
  std::vector<int> slotOf;                        // (each merged line's slot, to empty them again)
  std::vector<double> wt, wt2;                    // the lines' weights, to keep the strongest
  double halvesOf[6] = {NAN, NAN, NAN, NAN, NAN, NAN}; // the last oscillator halves made (h, h̄, β_L, β_R, θ, tilt),
  std::vector<double> Po;                         // and what they came to
  std::vector<std::complex<double>> Xo;
  FFT fft256, fft1024, fft2048;                         // the warm probes past the circle's (2dcft-warm.h): their FFTs,
  static constexpr int WARM_SLOT = 2048 + 16, WARM_SLOTS = 36; // and their scratch, in slots
  std::vector<std::complex<double>> warm;
  ProbeWork();
};
// The probe's lines up to w ≤ D (at most 64), in increasing w, lines of one w merged (the lowest
// key), the strongest `max` of them (by w·(pa + pe), times e^(−reach·w²) when reach > 0: the part of
// them a pulse reaches, (2π τ/Δ_note)² for a pulse τ periods of the note long); beta ≤ 0: a cold ring.
// The weight at w = 0 (no sound: the operator's mean square), as Σ P e^(isθ), in dc[0], dc[1] when
// given. Allocates nothing.
// Under a flux (on the circle: fluxOf), the ring is the twisted sector's and w is from its ground state's
// energy as every Δ is. T + T̄ and the modulus take its ⟨h⟩ (cold, the ground state's, a²/4R² each side: T + T̄
// then has a line at 1, L₋₁ on it). The lightest operator, cos(X/R) = (V₊ + V₋)/2, is its two vertex
// operators', V₋'s being V₊'s at −a (m → −m), each at half weight; they and PRIMARY's are summed as a hot
// vertex operator's (above) from the ring's starts (cold, its ground state, both at a = ½), with jumps
// w₀ = A mq (2(m + a) + mq) + B nq (2n + nq) and spins by mq n + nq (m + a) + mq nq. A start no longer has a
// partner whose w₀ is the opposite, so each gives what it gives itself: its lines with w₀ + N < 0, at
// |w₀ + N|. key: the vertex operator's (above, j = 2m + mq: w₀ = A mq (j + 2a) + B nq k), with 1 << 31 on
// V₋'s.
int probeLines(Probe p, Theory t, double R, double beta, double omega, double theta, double D, ProbeLine *out, int max, ProbeWork &work, double *dc = nullptr, const Primary &q = {}, double reach = 0, double flux = 0);

// ---- Quench ----
//
// The ring held in a boundary state |B⟩ (a conformal boundary condition all round it) and let go
// (Calabrese and Cardy's global quench): it starts in e^(−τ₀H)|B⟩, the boundary state smoothed over a
// time τ₀ (as a real initial state is, which never has infinite energy), and it sounds its return
// amplitude, Σ_n |⟨n|B⟩|² e^(−2τ₀ E_n) e^(−iE_n t): a line at each state the boundary state holds,
// weighed by |⟨n|B⟩|² e^(−βΔ_n), β = 2τ₀. A boundary state holds only states of spin 0 (h = h̄: it
// takes no momentum round the ring), a line for each of its Ishibashi states' levels.
//   Circle: the Dirichlet state of the frame r = dual(R) ≥ 1 (the brane at a point of the circle,
//     Neumann's at 1/R: the one that holds the lightest state). Its states are the momenta m, each
//     with its oscillators paired (a_{−k} ā_{−k}): Δ = m²/(2r²) + 2N, p(N) of them, and g² = 1/(√2 r).
//   Orbifold: the fractional brane at a fixed point, half the circle's Dirichlet state and 1/√2 of a
//     twisted Ishibashi state, Δ = 1/8 + K, K a sum of odd parts (the twisted sector's half-integer
//     modes, paired), as many as K has partitions into odd parts.
// The weights are Cardy's: the same amplitude seen the other way round (q̃ = e^(−2π²/β)) is the
// open strings' partition function on the strip, Σ_w q̃^(r²w²)/η(q̃) (the circle's) and half of that
// plus η(q̃)/η(q̃²) (the orbifold's), whole counts with one vacuum. The isolated three's boundary
// states are not built here.
// At high energy the ring looks thermal at β_eff = 2β = 4τ₀ (Calabrese and Cardy): its mean Δ goes to
// π²/(12β²) + 1/12, the torus's at 2β.
bool quenchable(Theory t);
// Which boundary state. On the two lines a D-brane: Dirichlet, a point of the circle (the frame of
// R ≥ 1: its momenta, as above), or Neumann, wrapped round it (Dirichlet in the frame of 1/R: its
// windings, Δ = n²R²/2 + 2N, g² = R/√2). On the orbifold it stands at a place along the segment,
// at ∈ [0, 1] of the way from X = 0 to X = πR (for Neumann, its Wilson line from 0 to π): inside, a
// bulk brane, its image at −X with it, (|D(x₀)⟩ + |D(−x₀)⟩)/√2, which holds momentum m by
// 2g² cos²(πm·at) and no twisted state; at either end the fractional brane above (half the point's
// untwisted state and the twisted one). On a minimal model of the A series, Cardy's state of the Kac
// label (r, s), Σ_j S_aj/√S_0j |j⟩⟩, its states weighed by S_aj²/S_0j (the identity's, (1, 1), is
// the one above; a label past the table's edge is taken at it). On the D and E series, (r, s) with
// the index on the side of the model's graph a node of it (Behrend, Pearce, Petkova and Zuber: the
// states (x, a), 2dcft-minimal.h boundaryWeight; (1, 1) the identity's). The theories past c = 1
// keep the identity's (Ising times a minimal model the two identities' together).
struct Boundary {
  bool neumann = false; double at = 0; int r = 1, s = 1;
  bool operator==(const Boundary &) const = default;
};
// One kind of state the boundary state holds: momentum m (≥ 0) with N pairs of oscillator levels
// above it (Δ = m²/(2r²) + 2N), or a twisted one (Δ = 1/8 + K, in N); d its Δ at R, w its weight
// (the sum of |⟨n|B⟩|² over its states). key: its name, kept as R moves: 1 + 64m + N, or
// (1 << 24) + K twisted.
struct QuenchLine { uint32_t key; int m, N; bool twisted; double d, w; };
// Its partition function Z(β) = Σ_n |⟨n|B⟩|² e^(−βΔ_n) (without the e^(β/12) of the vacuum's
// Casimir energy), the mean Δ and its variance (= −∂⟨Δ⟩/∂β).
struct QuenchEnsemble { double Z, mean, var; };
// Under a flux (the circle: fluxOf), the Dirichlet state is the twisted sector's, its momenta m + a, Δ from the
// ground state's, (m² + 2ma)/2r² + 2N, each sign of m its own kind of state (key with 1 << 23 on m < 0). There
// is no Neumann state under a flux (it holds no momentum, and the twisted sector has none at 0: X̃, fixed on
// the brane, would have to wind by the flux round the ring); a Neumann quench keeps the one it has without
// it, whose lines the flux would leave where they are (its windings' Δ over the ground state is the same).
QuenchEnsemble quenchEnsemble(Theory t, double R, double beta, const Boundary &b = {}, double flux = 0);
// The β whose mean Δ is `mean`, by Newton's method in ln β (as solveBeta).
double quenchBeta(Theory t, double R, double mean, double guess = 0, int iterations = 60, QuenchEnsemble *at = nullptr, const Boundary &b = {}, double flux = 0);
// Its kinds of state with 0 < Δ ≤ D, in key order (untwisted first, then twisted; states of one Δ
// not merged). Returns how many there are, writing at most max. Allocates nothing.
int quenchLines(Theory t, double R, double D, QuenchLine *out, int max, const Boundary &b = {}, double flux = 0);

// ---- What a ring plays ----
//
// A ring's lines, each a family of states whose Δ moves with R the same way:
//   Δ(R) = d0 + m²/(2R²) + n²R²/2,
// either a fixed line (m = n = 0: d0 its Δ, which no radius moves: the oscillator tower over the
// vacuum on the circle; on the orbifold that and its twisted states; every state of the isolated
// theories), or the momentum |m| and winding |n| (not both 0) of one of the circle's primaries,
// N = d0 levels of oscillation above it, on the circle or on the orbifold's untwisted sector.
// count: how many states (whole, and never negative). key: the family's name, which a
// family keeps as R moves (fixed lines first, by index; then by m, n and N), in increasing order.
// A moving family's spins are known in closed form: ±mn from its primary (half each when m and n
// are both nonzero, else 0), plus a − b from its oscillators, p(a)·p(b) of them, a + b = N. A fixed
// line's are listed: sn spins from so in the list fixedLines gives.
// Under a flux a (the circle's: fluxOf) the momentum m (in the frame of R ≥ 1: m, below R = 1 n) has its
// sign, the two signs being families of their own (key with 1 << 24 on the negative one): Δ from the
// ground state, (m² + 2ma)/2R² + n²R²/2 + N, and the primary's spins ±(m + a)n.
struct Family {
  uint32_t key;
  int m, n;
  double d0, count;
  int so = 0, sn = 0;
  double delta(double R, double a = 0) const {
    if (a == 0) return d0 + (m * m / (2 * R * R) + n * n * R * R / 2);
    return R >= 1 ? d0 + ((m * m + 2 * m * a) / (2 * R * R) + n * n * R * R / 2) : d0 + (m * m / (2 * R * R) + (n * n + 2 * n * a) * R * R / 2);
  }
  // its primary's |spin|: |mn|, under a flux |(m + a) n| (or |m (n + a)| below R = 1)
  double spin(double R, double a = 0) const { return a == 0 ? std::abs(m * n) : R >= 1 ? std::abs((m + a) * n) : std::abs(m * (n + a)); }
  bool fixed() const { return m == 0 && n == 0; }
};
constexpr uint32_t NEGATIVE = 1u << 24; // (the key of a family whose momentum is negative, under a flux)
constexpr uint32_t MOVING = 1u << 28; // the keys of the families that move with R start here
struct Spin { int s; double count; };

// The fixed lines of a theory up to Δ ≤ D, in increasing Δ (each a Family with m = n = 0), and the
// states of each by spin in spins (whole, positive counts). Allocates: the engine builds them once.
int fixedLines(Theory t, double D, Family *out, int max, std::vector<Spin> *spins = nullptr);
// The moving families of the circle or the orbifold at radius R with Δ(R) ≤ D, in key order (none
// for the isolated theories). Returns how many there are, writing at most max (the engine asks
// for fewer lines when there are too many). Allocates nothing. Under a flux (the circle's), the momentum's
// signs apart (Family), positive first, Δ ≤ D from the ground state.
int movingFamilies(Theory t, double R, double D, Family *out, int max, double flux = 0);

// ---- The rational lock: a Radius that locks onto the rational theories ----
// On both lines the theory is rational exactly when R² is: at R² = p/q (lowest terms) states of
// h̄ = 0 and h = pq extend the chiral algebra, with 2pq primaries on the circle. The lock maps the
// Radius control K to the radius the ring takes, in u = ln R²: the ring is always on one of the
// rationals with 2pq ≤ N in reach, the one whose stretch of the control's travel K is in. The
// stretches meet between neighbouring rationals, the gap between them shared in proportion to
// 1/pq, so the simpler ones hold more of the travel; the first and the last hold out to the
// travel's ends. The map is a monotone staircase, the identity with N = 0 or no rational in reach,
// and T-dual (K → 1/K gives R → 1/R). Builds its table once per N (no allocation after
// construction).
constexpr int LOCK_MAX = 128, LOCK_POINTS = 512;
class RationalLock {
public:
  void set(int N);                 // the most primaries a rational may have to be held (0: off)
  int primaries() const { return n; }
  double lnR(double lnK) const;    // ln of the radius the control K gives
  // the rationals in reach, for the views: R² = p[i]/q[i], i < count()
  int count() const { return m; }
  int p(int i) const { return P[i]; }
  int q(int i) const { return Q[i]; }
private:
  int n = -1, m = 0;
  int P[LOCK_POINTS], Q[LOCK_POINTS];
  double x[LOCK_POINTS], edge[LOCK_POINTS]; // ln(p/q); where its stretch ends and the next one's starts, in u
};

} // namespace cft::model
