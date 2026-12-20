// 2dcft-warm.h — the warm probes past the circle's (2dcft-model.h probeLines): the orbifold's twist field σ, the
// sectors of its cosines and modulus that the circle has not, and the Ising model's σ and ε, each as raw lines
// (unmerged, in no order) that probeLines merges and keeps as it does the circle's. Internal to the model.
//
// Every one is the operator's two-point function on the torus, G(u) = Tr ρ O(u) O(0)/Z, as a sum over the ring's
// transitions (ν_L, ν_R), a line at w = ν_L + ν_R of spin ν_L − ν_R: each a product of a left-moving function of u
// (Σ_ν a(ν) e^(−iνu), on the contour Im u = −ε inside the thermal strip) and a right-moving one, found by FFT on a
// grid of s = Re u over [0, 4π) (ν on the half-integers), and paired.
#pragma once

#include "2dcft-model.h"

namespace cft::model::warm {

// The orbifold's sectors at βL, βR, each Z_X/(2 Z_orb), Z_orb = (Z_U + Z_Ug + Z_T + Z_Tg)/2: the circle's states
// (Z_U, zU: ensemble's Z, without the Casimir term), their trace with the reflection g (Z_Ug: X → −X leaves only
// the lattice's k = 0, its oscillators each counted with (−1)), the twisted sector's (Z_T, both fixed points) and
// its trace with g (Z_Tg). Their sum over the four is 1.
struct Sectors { double U, Ug, T, Tg; };
Sectors sectors(double zU, double bL, double bR);

// The twist field σ (h = h̄ = 1/16) on the orbifold at r = dual(R) ≥ 1, from the double cover's Prym period (Dixon,
// Friedan, Martinec and Shenker; Fay): each untwisted state (m, n) going to the twisted sector, and back by KMS; or
// (tau) the excited twist field τ = 2α_−½ᾱ_−½σ (h = h̄ = 9/16), each of σ's chiral blocks dressed by the twisted
// current's propagator (2dcft-warm.cpp), its lines at σ's.
// zOrb: the orbifold's Z over the circle's at the same r (Z_orb/Z_U, without the Casimir terms), as the blocks are
// normalised by the circle's. key: TWIST | |m| << 22 | n << 14 | (K + 8192), n ≥ 0, w = |1/8 + K − m²/2r² − n²r²/2|.
// The weight at w = 0 into dc (added).
constexpr uint32_t TWIST = 1u << 30;
int twistLines(double r, double bL, double bR, double theta, double D, double zOrb, bool tau, ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc);

// cos(pX) of weights (h, h̄) on the orbifold: the lines of its g-twisted untwisted trace (the lattice's k = 0 to ±p,
// at w = h + h̄ + N, and back) and of the twisted sector (at whole w: there the cosine acts on the fixed points and
// the half-integer modes alone). key: the circle's for the same jump, by keyOf(j, k, N) (j = k = 0 for the twisted
// sector's lines; j = ±jq, k = ±kq for the jump and its partner). The weight at w = 0 into dc (added).
template <class KeyOf> int cosineSectors(double h, double hb, int jq, int kq, double bL, double bR, double theta, double D, const Sectors &s,
                                         ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc, KeyOf keyOf);
// ∂X∂̄X's, at whole w (key w): the currents' half-integer modes in the twisted sector, with g's signs in both.
int modulusSectors(double bL, double bR, double theta, double D, const Sectors &s, ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc);

// The Ising model's spin field σ (h = h̄ = 1/16; Di Francesco, Saleur and Zuber's torus correlator, by its four spin
// structures) and energy field ε (h = h̄ = ½; the Majorana fermion's, ε = iψψ̄, by its three), at βL, βR. key: 8w
// (σ, w ∈ ±1/8 + ℤ) and w (ε). ε's weight at w = 0 into dc (added).
int isingSigmaLines(double bL, double bR, double theta, double D, ProbeLine *raw, int maxRaw, ProbeWork &w);
int isingEpsilonLines(double bL, double bR, double theta, double D, ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc);

// (cosineSectors' body, which needs its caller's key)
int cosineSectorsImpl(double h, double hb, int jq, int kq, double bL, double bR, double theta, double D, const Sectors &s, ProbeLine *raw, int maxRaw,
                      ProbeWork &w, double *dc, uint32_t (*keyOf)(const void *, int, int, int), const void *ctx);
template <class KeyOf> int cosineSectors(double h, double hb, int jq, int kq, double bL, double bR, double theta, double D, const Sectors &s,
                                         ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc, KeyOf keyOf) {
  return cosineSectorsImpl(h, hb, jq, kq, bL, bR, theta, D, s, raw, maxRaw, w, dc,
                           [](const void *c, int j, int k, int N) { return (*static_cast<const KeyOf *>(c))(j, k, N); }, &keyOf);
}

} // namespace cft::model::warm
