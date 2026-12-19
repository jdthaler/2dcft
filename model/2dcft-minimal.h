// 2dcft-minimal.h — the unitary minimal models, the c < 1 theories (2dcft-model.h), for 2dcft-model.cpp.
//
// Every unitary CFT with c < 1 is a minimal model M(m + 1, m), c = 1 − 6/(m(m + 1)), m ≥ 3
// (Friedan, Qiu and Shenker), its spectrum one of the modular invariants that Cappelli, Itzykson
// and Zuber found: an A series at every m (the diagonal one), a D series at every m ≥ 5 and three
// exceptional ones, E₆ at m = 11 and 12, E₇ at 17 and 18, E₈ at 29 and 30. Its primaries are the
// Kac table's, h_{r,s} = ((pr − p′s)² − (p − p′)²)/(4pp′), p = m + 1, p′ = m, 1 ≤ r ≤ m − 1,
// 1 ≤ s ≤ m, (r, s) and (m − r, m + 1 − s) the same one; each is a Virasoro representation whose
// states by level are Rocha-Caridi's,
//   d_{r,s}(N) = Σ_n [p(N − pp′n² − n(pr − p′s)) − p(N − pp′n² − n(pr + p′s) − rs)],
// and the theory's partition function is Z = ½ Σ N_{rr′} N′_{ss′} χ_{r,s} χ̄_{r′,s′}, N and N′ the
// SU(2) invariants (Dynkin diagrams) of Coxeter numbers m and m + 1, one of them A's.
#pragma once

#include <complex>
#include <vector>

#include "2dcft-model.h"

namespace cft::model::minimal {

constexpr int MAX_LABELS = 435; // the Kac table at m = 30, (m − 1)m/2

// A label's character at real β, Σ_N d(N) e^(−β(h + N)) (without q^(−c/24)): v, and the mean x and
// mean square x2 of h + N over its states.
struct Chi { double v, x, x2; };
// One term of Z: mult × χ_a χ̄_b.
struct Pair { int a, b; double mult; };

bool is(Theory t);
int mOf(Theory t);
char seriesOf(Theory t);
double c(Theory t);
int labels(Theory t);
double h(Theory t, int a);
// d_a(N), the states of label a N levels above its primary (any N ≤ MAX_LEVEL)
double level(Theory t, int a, int N);
const std::vector<Pair> &pairs(Theory t);
// the lightest Δ > 0 and the label of the scalar that has it
double gap(Theory t);
int lightest(Theory t);
// the modular S-matrix, χ_a(−1/τ) = Σ_b S_ab χ_b(τ); the vacuum's label
double S(Theory t, int a, int b);
int vacuum(Theory t);
// the label of the Kac table's (r, s), each taken to the table's edge when past it (1 ≤ r ≤ m − 1,
// 1 ≤ s ≤ m)
int label(Theory t, int r, int s);
// and a label's (r, s), the one of the pair the table keeps
int kacR(Theory t, int a);
int kacS(Theory t, int a);
// A D or E model's graph (Behrend, Pearce, Petkova and Zuber), whose nodes with the other side's Kac index name its
// boundary states: the side it is on, 'r' (its Coxeter number m) or 's' (m + 1), 0 on the A series; its nodes;
// and node a's share (1 ≤ a ≤ nodes) of the eigenvectors of exponent λ, Σ|ψ_a^λ|² (0 where λ is no exponent).
char graphSide(Theory t);
int nodes(Theory t);
double graphShare(Theory t, int a, int l);
// The weight of a boundary state on label j's states (the sum of |⟨n|B⟩|² over each of them, its Ishibashi states'
// coefficients squared): on the A series Cardy's state of the Kac label (r, s), Σ_j S_aj/√S₀ⱼ |j⟩⟩, S_aj²/S₀ⱼ;
// on D and E the state (x, a), x the A side's index and a a node of the graph (r and s in their places, each held
// to its range), Σ √2 S_{x r′} ψ_a^λ/√S_{(1,1) j} |j⟩⟩ over j = (r′, λ) with λ an exponent:
//   √2 (S_{x r′})²/S_{1 r′} · Ψ_a(λ)/S_{1λ}, each S SU(2)'s on its side.
double boundaryWeight(Theory t, int r, int s, int j);
// every label's character at β (out: labels(t) of them), summed directly when β ≥ 2 and through
// the S-transform (β → 4π²/β) when hotter, where the direct sum would cancel away; a label whose
// transformed terms cancel to rounding (far under the vacuum's) is the vacuum's times their two
// Rocha-Caridi numerators' ratio, e^(−β(h − h₀)) Θ(q)/Θ₀(q), the η's alike cancelling. With lnScale,
// each v is e^(−*lnScale) of the character (the transform's common e^((4π²/β − β)c/24) left out, which
// overflows on a very hot side).
void characters(Theory t, double beta, Chi *out, double *lnScale = nullptr);
// a label's character at complex τ, with its q^(h − c/24)
std::complex<double> character(Theory t, int a, double tau1, double tau2);

} // namespace cft::model::minimal
