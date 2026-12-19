// 2dcft-rational.h — the theories after the c = 1 catalog (2dcft-model.h), for 2dcft-model.cpp: the minimal
// models (2dcft-minimal.h), the Ising model times each of them, and the other known theories with
// 1 < c < 3/2. None has a radius: each is a finite set of representations of its chiral algebra,
// paired by a modular invariant, Z = Σ mult χ_a χ̄_b.
//
// Above c = 1 nothing is classified (a desert is conjectured just above it); these are the theories
// known there, each with its diagonal modular invariant:
//   the ℤ_k parafermions, SU(2)_k/U(1), k = 5 … 9 (c = 2(k − 1)/(k + 2): 8/7 … 16/11; Fateev and
//     Zamolodchikov), whose fields (l, m) have the string functions of SU(2)_k for characters,
//     η c^l_m (Gepner and Qiu);
//   the N = 1 superconformal minimal models, m = 5 … 30 (c = 3/2 − 12/m(m + 2): 81/70 …), as the
//     coset SU(2)_{m−2} × SU(2)_2 / SU(2)_m (Goddard, Kent and Olive), with the Ramond ground state's
//     fixed point (m even) split into its two halves;
//   the cosets SU(2)_3 × SU(2)_3 / SU(2)_6 (c = 27/20) and SU(2)_4 × SU(2)_3 / SU(2)_7 (c = 22/15);
//   the W₃ minimal models W₃(p, p + 1), p = 5, 6 (c = 6/5, 10/7; Fateev and Lukyanov's characters);
//   the tricritical Ising model squared (c = 7/5), and the Ising model times each minimal model
//     (ISING0 + i: c = ½ + c_i, from 1, the orbifold at R = √2, to under 3/2).
// The cosets' branching functions come from SU(2) characters graded by J³: b_{rst}(q) is the
// coefficient of z^(t+1) in A^(k+2)_{r+1}(q, z) · χ^l_s(q, z) (the Weyl–Kac numerator of the
// first factor times the second's character), and a parafermion's is η q^(−m²/4k) times the
// coefficient of z^m in χ^k_l. Their states are tabled to LEVELS levels above each primary; a hot
// side's characters (β < 1) are taken from their modular transforms, χ_a(β) = Σ_j S_aj χ_j(4π²/β),
// each family's S from SU(2)'s and SU(3)'s.
#pragma once

#include <functional>

#include "2dcft-model.h"

namespace cft::model::rational {

constexpr int LEVELS = 64; // levels tabled above each primary of the theories past c = 1 (D_MAX's worth)

// The known theories past c = 1 other than Ising × a minimal model, BEYOND0 + i, in this order.
// (kind, a, b): 'Z' ℤ_a parafermions; 'N' the N = 1 minimal model m = a; 'C' SU(2)_a × SU(2)_b /
// SU(2)_{a+b}; 'W' W₃(a, a + 1); 'T' the tricritical Ising model squared.
struct Entry { char kind; int a, b; };
const Entry &entry(Theory t);

bool is(Theory t);        // a minimal model or any theory after them
double c(Theory t);
long long den(Theory t);  // every h and h̄ is a whole number over it
// Every state up to Δ ≤ D: f(h, h̄, count), one call per pair of representations and levels (their
// counts not yet summed). Allocates.
void statesDo(Theory t, double D, const std::function<void(double, double, double)> &f);
double gap(Theory t);     // the lightest Δ > 0 (a scalar's, in every one)

// The ring in equilibrium with its left movers at βL and its right movers at βR: ln Z (Z without the
// q^(−c/24)'s; its logarithm, since a hot side's can pass what a double holds), ⟨h⟩, ⟨h̄⟩, their
// variances and their covariance.
struct Moments { double lnZ, h, hb, vh, vhb, cov; };
Moments ensemble(Theory t, double betaL, double betaR);
// The torus partition function at τ = τ1 + iτ2, with the q^(−c/24)'s.
double partition(Theory t, double tau1, double tau2);

// The quench (2dcft-model.h): Cardy's boundary state of the identity, Σ_j √S₀ⱼ |j⟩⟩, on the tables' theories
// (whose invariants are diagonal) and on products the two factors' identities' together; on a minimal model
// the state (r, s) (2dcft-minimal.h boundaryWeight: on the A series Cardy's of the Kac label, Σ_j S_aj/√S₀ⱼ |j⟩⟩;
// on D and E a node of the graph in one index's place; the identity's at (1, 1)).
bool quenchable(Theory t);
QuenchEnsemble quenchEnsemble(Theory t, double beta, int r = 1, int s = 1);
// Its kinds of state with 0 < Δ ≤ D (key: 1 + 128j + N for representation j, N levels up; a
// product's 65536 × the first factor's key + the second's). Allocates nothing.
int quenchLines(Theory t, double D, QuenchLine *out, int max, int r = 1, int s = 1);
// a minimal model's boundary state (r, s): its weight on representation j's states (on the A series S_aj²/S₀ⱼ)
double cardyWeight(Theory t, int r, int s, int j);
// The (h, h̄) of each primary in the theory's partition function, the vacuum's among them (a minimal model's
// pairs, a table's representations on both sides, a product's every pair of its factors'), each once.
// Allocates.
std::vector<std::pair<double, double>> fields(Theory t);

// For the tests: a family's member outside the catalog too (kind 'Z' ℤ_a parafermions, 'C' the coset
// (a, b) with its fixed points split, 'W' W₃(a, a + 1)): its torus partition function, and one of its
// characters (by its place in the table) at real β, summed over its levels or (dual) from its
// modular transform; NaN for one it cannot build. Allocates.
double familyPartition(char kind, int a, int b, double tau1, double tau2);
int familyLabels(char kind, int a, int b);
double familyCharacter(char kind, int a, int b, int label, double beta, bool dual);

} // namespace cft::model::rational
