// 2dcft-warm.cpp — the warm probes past the circle's (2dcft-warm.h).
//
// Each chiral function is sampled on the contour u = s_j − iε, s_j = 4πj/M (j < M), inside the thermal strip
// −β < Im u < 0, where its Fourier series Σ_ν a(ν) e^(−iνu) converges: an FFT of the samples gives a(ν) e^(−νε) on
// ν = k/2. A function made of theta functions is sampled from its logarithm, which is a Fourier series with known
// coefficients (each θ's product formula, summed over its factors), single-valued along the contour, plus a linear
// term that is the function's offset δ from the half-integer grid (its lines at δ + k/2). The contour's ε is as far
// from the axis as keeps the lines it must resolve (to ν = need) over the FFT's rounding, e^(−ε·need) ≥ e^(−30), and
// what is under that rounding is none. Complex arithmetic is written out (std::complex's division and
// transcendental functions differ between the C++ libraries); the transcendental functions are fdlibm's, so that
// every platform and the WebAssembly agree (but for the FFT's twiddles, as everywhere in the model).

#include "2dcft-warm.h"

#include <algorithm>
#include <cmath>

#include "2dcft-fdlibm.h"

namespace cft::model::warm {

namespace fd = ::cft::fdlibm;
using C = std::complex<double>;

namespace {

constexpr double PI = 3.14159265358979323846264338328, TAU = 2 * PI, LN2 = 0.693147180559945309417232121458;
constexpr double TILT = 0.35;   // the most the contour leaves the real axis
constexpr double CUT = 41.5;    // a state of weight under e^(−CUT) of the ground state's is not a start, nor a line given back
constexpr double GIVE = 160;    // the most a ring gives back in one line (at β under CUT/GIVE ≈ 0.26 its hottest lines are left out)
constexpr double STARTS = 128;  // the heaviest untwisted state the twist field starts from
constexpr double ROUND = 1e-14; // a coefficient on the contour under this of the largest is the FFT's rounding: none
constexpr double SHARE = 1e-13; // a sector with a smaller share of the ring's states adds nothing
constexpr int DMAX = 64;
constexpr int WARM_SLOT = ProbeWork::WARM_SLOT, WARM_SLOTS = ProbeWork::WARM_SLOTS;

C mul(C a, C b) { return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()}; }
C cdiv(C a, C b) {
  const double d = b.real() * b.real() + b.imag() * b.imag();
  return {(a.real() * b.real() + a.imag() * b.imag()) / d, (a.imag() * b.real() - a.real() * b.imag()) / d};
}
C cexp(C z) { const double m = fd::exp(z.real()); return {m * fd::cos(z.imag()), m * fd::sin(z.imag())}; }
C clog(C z) { return {fd::log(fd::hypot(z.real(), z.imag())), fd::atan2(z.imag(), z.real())}; }
double cabs(C z) { return fd::hypot(z.real(), z.imag()); }
C csqrt(C z) { // the principal root
  const double x = z.real(), y = z.imag(), r = fd::hypot(x, y);
  if (r == 0) return {0, 0};
  if (x >= 0) { const double t = std::sqrt((r + x) / 2); return {t, y / (2 * t)}; }
  const double t = std::sqrt((r - x) / 2);
  return {std::abs(y) / (2 * t), y < 0 ? -t : t};
}
C expi(double x) { return {fd::cos(x), fd::sin(x)}; }
double size1(C z) { return std::abs(z.real()) + std::abs(z.imag()); }
double sq(double x) { return x * x; }

// The FFT of M points (512, 1024 or 2048) and the scratch, slot i of WARM_SLOT points
const FFT &fftOf(ProbeWork &w, int M) { return M <= 256 ? w.fft256 : M <= 512 ? w.fft : M <= 1024 ? w.fft1024 : w.fft2048; }
C *slot(ProbeWork &w, int i, int stride = WARM_SLOT) { return w.warm.data() + static_cast<size_t>(i) * stride; }
// The fewest points whose half (in index units, 2ν) holds `reach` (past 1024, folded: lines left out)
int pointsFor(double reach) { return reach < 250 ? 512 : reach < 506 ? 1024 : 2048; }
int kOf(int i, int M) { return i < M / 2 ? i : i - M; } // an FFT index's k (ν = k/2)
int indexOf(int k, int M) { return k < 0 ? k + M : k; }
// The most a side gives back in one line (in ν), at its β
double giveOf(double b) { return std::min(CUT / b, GIVE); }
// The contour's distance ε from the real axis for a side at β whose lines reach ν = need: inside the thermal strip
// (β/2), and near enough the axis that e^(−ε·need) stays well over the FFT's rounding (e^(−25), a thousand times it)
// The contour's tilt for M points and coefficients to `need`: as small as the FFT's folding allows (e^(−c M/4) at its
// last index), its rounding untilted (e^(c·need)) the smaller
double tiltOf(double b, double need, int M) { return std::min({0.5 * b, TILT, 30 / (M / 4.0 + need)}); }

// Σ_n ln(1 − q^n), q = e^(−b)
double lnEuler(double b) {
  double s = 0;
  for (int n = 1; n < 1000000; n++) { const double x = fd::exp(-b * n); if (x < 1e-18) break; s += fd::log1p(-x); }
  return s;
}
// Σ_r ln(1 + σ q^r) over r = n − ½ (half) or r = n (whole), n ≥ 1
double lnProd(double b, double sigma, bool half) {
  double s = 0;
  for (int n = 1; n < 1000000; n++) { const double x = fd::exp(-b * (half ? n - 0.5 : n)); if (x < 1e-18) break; s += fd::log1p(sigma * x); }
  return s;
}

// ln θν(c z | T) = cst + (iπcz for ν = 1, 2) + Σ_k [A_k y^(−k) + B_k y^k], y = e^(2πicz), the nome of T q = e^(−bT) (T
// imaginary): the constant here (θ1's: ln 2 + ln q/8 + ln(1/2i) + Σ ln(1 − q^n)), and the sum along the contour
// (z = u/2π, u = s_j − iε), times coef, added into out. Its terms fall as e^(−kcε) and e^(−k(bT − cε)) (θ1, θ2) or
// e^(−k(bT/2 − cε)) (θ3, θ4): the caller keeps cε under bT, or bT/2.
C lnThetaConst(int nu, double bT) {
  const double e = lnEuler(bT);
  if (nu == 1) return {-bT / 8 + e, -PI / 2};
  if (nu == 2) return {-bT / 8 + e, 0};
  return {e, 0};
}
void addLnTheta(int nu, double c, double bT, double eps, C coef, int M, const FFT &fft, C *tmp, C *out) {
  std::fill(tmp, tmp + M, C(0));
  const int step = c == 1 ? 2 : 1; // y^(−k) is e^(−iνs) at ν = kc: index 2kc
  for (int k = 1; k * step < M / 2; k++) {
    const double om = -fd::expm1(-bT * k), sg = (k & 1) ? 1 : -1; // 1 − q^k, (−1)^(k+1)
    // y^k's and y^(−k)'s: A e^(−kcε) and A e^(k(cε − bT)) (θ1, θ2), or with q^(k/2) both (θ3, θ4), in one exponent each
    // (deep on the strip e^(kcε) alone would overflow)
    const double A = (nu == 1 ? -1 : nu == 4 ? -1 : sg) / (k * om), lift = nu <= 2 ? bT : bT / 2;
    const double a = A * fd::exp(-k * (c * eps + (nu <= 2 ? 0 : lift))), b = A * fd::exp(k * (c * eps - lift));
    if (std::abs(a) < 1e-18 && std::abs(b) < 1e-18) break;
    tmp[k * step] += a; tmp[M - k * step] += b;
  }
  fft.forward(tmp);
  for (int j = 0; j < M; j++) out[j] += mul(coef, tmp[j]);
}
// Its derivative along the contour, ∂u of the sum (y^(∓k)'s terms times ∓ikc, u = 2πz), times coef, added into out
void addDLnTheta(int nu, double c, double bT, double eps, C coef, int M, const FFT &fft, C *tmp, C *out) {
  std::fill(tmp, tmp + M, C(0));
  const int step = c == 1 ? 2 : 1;
  for (int k = 1; k * step < M / 2; k++) {
    const double om = -fd::expm1(-bT * k), sg = (k & 1) ? 1 : -1;
    const double A = (nu == 1 ? -1 : nu == 4 ? -1 : sg) / (k * om), lift = nu <= 2 ? bT : bT / 2, kc = k * c;
    const double a = A * fd::exp(-k * (c * eps + (nu <= 2 ? 0 : lift))), b = A * fd::exp(k * (c * eps - lift));
    if (kc * std::abs(a) < 1e-18 && kc * std::abs(b) < 1e-18) break;
    tmp[k * step] += C(0, -kc * a); tmp[M - k * step] += C(0, kc * b);
  }
  fft.forward(tmp);
  for (int j = 0; j < M; j++) out[j] += mul(coef, tmp[j]);
}
// ln θν(0|T) for ν = 2, 3, 4, and ln θ1'(0|T) = ln 2π + 3 ln η
double lnThetaZero(int nu, double bT) {
  if (nu == 2) return LN2 - bT / 8 + lnEuler(bT) + 2 * lnProd(bT, 1, false);
  if (nu == 3) return lnEuler(bT) + 2 * lnProd(bT, 1, true);
  return lnEuler(bT) + 2 * lnProd(bT, -1, true);
}
double lnTheta1Prime(double bT) { return fd::log(TAU) - bT / 8 + 3 * lnEuler(bT); }

// The FFT's coefficients on the contour at ε to a(ν) = (the FFT's) e^(νε), ν = k/2, in place: those under ROUND of
// the largest are its rounding (or a line further out than the contour resolves), and are none
void untilt(C *g, int M, double eps) {
  double most = 0;
  for (int i = 0; i < M; i++) most = std::max(most, size1(g[i]));
  const double floor = ROUND * most;
  for (int i = 0; i < M; i++) g[i] = size1(g[i]) > floor ? g[i] * fd::exp(0.5 * kOf(i, M) * eps) : C(0);
}
// The samples g_j (on the contour at ε) to coefficients a(ν), in place
void toCoefficients(C *g, int M, const FFT &fft, double eps) {
  fft.inverse(g);
  untilt(g, M, eps);
}
// A coefficient array's nonzero indices (FFT order)
int nonzero(const C *a, int M, int *idx) {
  int n = 0;
  for (int i = 0; i < M; i++) if (a[i].real() != 0 || a[i].imag() != 0) idx[n++] = i;
  return n;
}

// Jacobi's nome series' coefficients (OEIS A005797): q = Σ NOME[j] ε^(4j + 1)
constexpr int NOME_TERMS = 25;
constexpr double NOME[NOME_TERMS] = {1, 2, 15, 150, 1707, 20910, 268616, 3567400, 48555069, 673458874, 9481557398, 135119529972,
                                     1944997539623, 28235172753886, 412850231439153, 6074299605748746.0, 89857589279037102.0,
                                     1335623521633805028.0, 19936473955587624656.0, 298710089390201812048.0, 4490774010052865283744.0,
                                     67720348285795481957568.0, 1024048736429572060655319.0, 15524537851637363478060414.0,
                                     235895735639949246721659678.0};

// Lines on a grid of w = k/G (|w| ≤ D), each the ring taking it (pa, xa = Σ P e^(isθ)) and giving it (pe, xe =
// Σ P e^(−isθ), the given line's spin its own −s), and the rest at w = 0 (dc).
struct Grid {
  int G, K;
  double *pa, *pe;
  C *xa, *xe, dc{0, 0};
  Grid(ProbeWork &w, int g, double D) : G(g), K(static_cast<int>(std::floor(g * D + 1e-9))) {
    double *d = reinterpret_cast<double *>(slot(w, WARM_SLOTS - 1));
    pa = d; pe = d + (K + 1); xa = reinterpret_cast<C *>(d + 2 * (K + 1)); xe = xa + (K + 1);
    std::fill(pa, pa + 2 * (K + 1), 0.0); std::fill(xa, xa + 2 * (K + 1), C(0));
  }
  // a transition at w = iw/G (taken: iw > 0) of weight P, at the second pickup e = e^(isθ)
  void add(int iw, double P, C e) {
    if (iw > 0) { if (iw <= K) { pa[iw] += P; xa[iw] += P * e; } }
    else if (iw < 0) { if (-iw <= K) { pe[-iw] += P; xe[-iw] += P * std::conj(e); } }
    else dc += P * e;
  }
  // its lines at whole multiples of 1/keep (keep divides G: the others cancel), keyed key(iw); signed (a reflected
  // sector's: with the others' at the same w, the projected theory's, ≥ 0)
  template <class Key> int out(int keep, ProbeLine *raw, int maxRaw, Key key) const {
    int n = 0;
    for (int i = 1; i <= K && n < maxRaw; i++) {
      if (i % (G / keep) || !(std::abs(pa[i]) + std::abs(pe[i]) > 0)) continue;
      raw[n++] = {key(i), static_cast<double>(i) / G, pa[i], pe[i], xa[i].real(), xa[i].imag(), xe[i].real(), xe[i].imag()};
    }
    return n;
  }
};

// The phases e^(ikθ/2), k in −M/2 … M/2 (index k + M/2)
void phases(double theta, int M, C *ph) {
  for (int k = -M / 2; k <= M / 2; k++) ph[k + M / 2] = expi(0.5 * k * theta);
}

// A chiral half of a vertex operator's two-point function in one of the orbifold's sectors, weight h, at β: its
// coefficients a(ν), ν = k/2 (FFT order), real, into out. Untwisted: integer modes, the vacuum (1 − x)^(−2h); twisted:
// half-integer modes, the vacuum 4^(−2h)((1 + x^½)/(1 − x^½))^(±2h) (+ for the opposite pair V(u)V†(0), − for the same
// pair V(u)V(0)); each mode r thermal, n_r = 1/(e^(βr) − 1), or under the reflection g −1/(e^(βr) + 1):
// exp(±2h Σ_r (n_r/r)(x^r + x^(−r) ∓ 2)). The vacuum's series is taken to the index vmax (its coefficients from
// their recursions), the thermal factor's to where its terms fade, and the two multiplied on the contour at
// ε = tiltOf(β, need), as vertexHalves does the circle's; or (far) at β − ε, where the coefficients given back
// (ν < 0) stand over the rounding: then a(ν) e^(−βν), their partners'.
void vertexChiral(double h, double beta, bool twisted, bool g, bool same, int M, int vmax, double need, const FFT &fft, C *V, C *E, C *out, bool far = false) {
  const double t0 = tiltOf(beta, need, M), t = far ? beta - t0 : t0, sign = same ? -1 : 1;
  std::fill(V, V + M, C(0));
  std::fill(E, E + M, C(0));
  vmax = std::min(vmax, M / 2 - 1);
  if (twisted) {
    // ((1 + y)/(1 − y))^a, y = x^½: (1 − y²) f′ = 2a f, f_(n+1) = (2a f_n + (n − 1) f_(n−1))/(n + 1)
    const double a = sign * 2 * h, c0 = fd::exp(-2 * h * 2 * LN2);
    double fm = 0, f = 1;
    for (int n = 0; n <= vmax; n++) {
      V[n] = c0 * f * fd::exp(-0.5 * n * t);
      const double fn = (2 * a * f + (n - 1) * fm) / (n + 1);
      fm = f; f = fn;
    }
  } else {
    double c = 1;
    for (int N = 0; 2 * N <= vmax; N++) { V[2 * N] = c * fd::exp(-N * t); c *= (2 * h + N) / (N + 1); }
  }
  double sum = 0;
  for (int i = twisted ? 1 : 2; i < M / 2; i += 2) {
    const double r = 0.5 * i, n = g ? -1 / (fd::exp(beta * r) + 1) : 1 / fd::expm1(beta * r), x = sign * 2 * h * n / r;
    if (!(std::abs(x) * fd::exp(r * t) > 1e-18)) break;
    E[i] = x * fd::exp(-r * t); E[M - i] = x * fd::exp(r * t);
    sum += x;
  }
  E[0] = -2 * sign * sum; // (−4h Σ n_r/r either way)
  fft.forward(V);
  fft.forward(E);
  for (int j = 0; j < M; j++) out[j] = mul(V[j], cexp(E[j]));
  fft.inverse(out);
  for (int i = 0; i < M; i++) out[i] = {out[i].real(), 0};
  untilt(out, M, far ? -t0 : t0);
}

} // namespace

Sectors sectors(double zU, double bL, double bR) {
  // ln Z_Ug = −Σ_k ln(1 + qL^k)(1 + qR^k); ln Z_T = ln 2 − (βL + βR)/16 − Σ_r ln(1 − qL^r)(1 − qR^r), r = n − ½; Z_Tg with +
  const double lu = fd::log(zU);
  const double lug = -lnProd(bL, 1, false) - lnProd(bR, 1, false);
  const double lt = LN2 - (bL + bR) / 16 - lnProd(bL, -1, true) - lnProd(bR, -1, true);
  const double ltg = LN2 - (bL + bR) / 16 - lnProd(bL, 1, true) - lnProd(bR, 1, true);
  const double m = std::max({lu, lug, lt, ltg});
  const double U = fd::exp(lu - m), Ug = fd::exp(lug - m), T = fd::exp(lt - m), Tg = fd::exp(ltg - m), S = U + Ug + T + Tg;
  return {U / S, Ug / S, T / S, Tg / S};
}

// ---- The orbifold's twist fields ----
//
// σ's chiral block from an untwisted primary of weight h (Dixon, Friedan, Martinec and Shenker's double cover, on the
// torus): B_h(u) = (2πi)^(−1/8) (θ1'(0)/θ1(z|τ))^(1/8) W_A^(−1/2) e^(2πiΠh) q^(1/24)/η(τ), z = u/2π, τ = iβ/2π, where W_A
// and Π are the double cover's Prym differential's A-period and its period ratio. By Fay's identities,
// λ(2Π) = (θ2(z/2|2τ)/θ3(z/2|2τ))⁴ and √W_A = θ3(0|2Π)/θ3(z/2|2τ). Π comes from λ by Jacobi's nome series (e^(2πiΠ) is
// the nome of λ), its branch (a whole multiple of 2πi) the one by ln λ, which the theta series carry continuously
// along the contour (e^(2πiΠ)/λ stays near the positive axis). Near the cusp λ = 1, on a hot ring (β < π, wherever
// |1 − λ| < |λ|), λ holds Π only in 1 − λ, of the order of e^(−π²/β), under the series' rounding: there 1 − λ is a
// product in the dual frame (τ̃ = −1/2τ: θ3² − θ4² = 4θ2(2x|4T)θ3(2x|4T)), and Π comes from its nome, the nome of
// −1/2Π: ln e^(2πiΠ) = π²/ln q̃.
//
// τ = 2α_−½ᾱ_−½σ (h = h̄ = 9/16) is ∂X's leading term at a twist field, ∂X(z)σ(0) ~ z^(−½)α_−½σ, so its block is
// ⟨∂X(z)∂X(w)⟩ in σ's, z and w taken to the two twist fields: the double cover's odd Bergman kernel B, A-normalized,
// less the classical part, the momentum the block carries round the ring, 8π²h ω̂(z)ω̂(w) (ω̂ = ω/W_A). With
// ω = θ1(z − ẑ/2)/√(θ1(z)θ1(z − ẑ)) (the twist fields at 0 and ẑ = u/2π), B = ½[Y(z)/Y(w) K₋(z − w) + Y(w)/Y(z) K₊(z − w)]
// + κ ω(z)ω(w), Y = √(θ1(z)/θ1(z − ẑ)), K∓ = −∂Φ_(∓ẑ/2), Φ_a(x) = θ1(x + a)θ1'(0)/θ1(x)θ1(a); κ, its A-normalization,
// follows from T's Ward identity at a twist field (T's residue there is ∂ẑ ln B_h), and the h-dependent part from
// Rauch's variation of the period, ∂ẑ(2πiΠ) = −4π²ω̂(ẑ)² in the local coordinate. Together a first-order operator on
// σ's block: B^τ_h = B_h D_h, D_h = 2∂u ln[θ1(ẑ/2|τ) θ1(ẑ|τ)^(−½) W_A^(−1) e^(4πiΠh)] = Q + hP, P = 4∂u(2πiΠ),
// ∂u(2πiΠ) = ∂u ln λ/θ4(0|2Π)⁴ (dλ/dτ' = iπλ(1 − λ)θ3(0|τ')⁴), D_h → 1/u at u → 0 (τ's own OPE). τ's lines fall where
// σ's do, with the same projection and KMS. The lines of B_hL × conj B_hR̄ fall
// at 1/8 − Δ + K/2 (offset δ = 1/16 − h each side, the coefficients at k = 2(ν − δ) ≥ −2N, N the start's own
// oscillators); the twisted states the trace reaches are those of whole K (the projection onto states even under
// X → −X), and the ring gives back by KMS (the twisted sector's starts): a transition's partner has the weight
// e^(−βL νL − βR νR) of its own.
//
// Each block is sampled on two contours: near the real axis (Im u = −c), where the coefficients of the twisted
// states above (k ≥ 0) stand over the FFT's rounding, and near the strip's far edge (Im u = −(β − c)), where those of
// the untwisted states below do (k < 0: the ring giving back into a start's high levels, whose partners are the
// twisted ground's lines up into them). A start's blocks are stepped from its neighbours' by recurrences, each
// side's e^(hL) at h = x²/4, x = m/r ± nr: along a row (m ± 1) by e^(d(m)L), d(m) = h(m + 1) − h(m) = x/2r + 1/4r²,
// and from row to row (n + 1, at m = 0) by e^((±xr/2 + r²/4)L); in L + β, so that a heavy start's block, whose
// weight e^(−β h) would underflow, keeps its partners' (e^(−βν) back).
namespace {

constexpr double TCUT = 23;    // a start or a twisted state of weight under e^(−TCUT) of the ground's adds nothing (−100 dB)
constexpr double TINY = 1e-15; // a transition of a smaller weight is none
constexpr double NOISE = 1e-15; // the rounding of a coefficient, of the contour's samples' size
constexpr double FAINT = 1e-12; // a start whose lines are all under this adds nothing
constexpr int OCT = 64;         // the octaves the pairing tells apart
constexpr int TWIST_M = 512;    // the most points (past them, at β under 0.46, a start's hottest coefficients are left out:
                               // under 5e-12 of the whole at β = 2/9, the hottest Forte takes τ, to D = 40; 1024 points
                               // cost twice as much there)

// ln q − ln(λ/16) of Jacobi's nome series (above, twistContour)
C jacobiTail(C lam) {
  const C sq = csqrt(C(1) - lam), s4 = csqrt(sq), s1 = C(1) + s4, ds = mul(mul(s1, s1), C(1) + sq);
  const C eps = 0.5 * cdiv(lam, ds), e4 = mul(mul(eps, eps), mul(eps, eps));
  C ser = 0, pw = 1;
  for (int i = 1; i < NOME_TERMS; i++) {
    pw = mul(pw, e4);
    const C t = NOME[i] * pw;
    ser += t;
    if (size1(t) < 1e-17) break;
  }
  return clog(cdiv(C(8), ds)) + clog(C(1) + ser);
}

// θ3 (kind 3), θ4 (4) or θ2 (2) at x, of nome e^(−a), by its series round its largest term: ln θ and ∂x ln θ
struct LnD { C ln, d; };
LnD thetaSum(C x, double a, int kind) {
  const double off = kind == 2 ? 0.5 : 0, top = -PI * x.imag() / a - off; // (Re of −a v² + 2πivx is largest at v = −π Im x/a)
  const int n0 = static_cast<int>(std::floor(top));
  double emax = -INFINITY;
  for (int n = n0; n <= n0 + 1; n++) { const double v = n + off; emax = std::max(emax, -a * v * v - 2 * PI * v * x.imag()); }
  C S = 0, Sd = 0;
  const int span = static_cast<int>(std::sqrt(45 / a)) + 2;
  for (int n = n0 - span; n <= n0 + 1 + span; n++) {
    const double v = n + off, re = -a * v * v - 2 * PI * v * x.imag() - emax;
    if (re < -45) continue;
    const C t = cexp(C(re, 2 * PI * v * x.real())) * (kind == 4 && (n & 1) ? -1.0 : 1.0);
    S += t; Sd += C(0, 2 * PI * v) * t;
  }
  return {C(emax, 0) + clog(S), cdiv(Sd, S)};
}

// One side's blocks on the contour Im u = −depth: the h-independent part's logarithm (B) and L = ln e^(2πiΠ) − iu + shift;
// and for τ (Q, Pd given) its dressing D_h = Q + h Pd (the excited twist field's block over σ's, below)
void twistContour(double b, double depth, double shift, int M, const FFT &fft, C *tmp, C *B, C *P, C *Q = nullptr, C *Pd = nullptr) {
  if (Q) {
    // Q less its Π part: 2 ∂ ln θ1(z/2|τ) − ∂ ln θ1(z|τ) + 4 ∂ ln θ3(z/2|2τ) (the linear terms' i/4 and i/2 cancel); Pd, for now
    // ∂ ln λ = i + 4 ∂(ln θ2(z/2|2τ) − ln θ3(z/2|2τ))
    std::fill(Q, Q + M, C(0));
    addDLnTheta(1, 0.5, b, depth, 2, M, fft, tmp, Q);
    addDLnTheta(1, 1, b, depth, -1, M, fft, tmp, Q);
    addDLnTheta(3, 0.5, 2 * b, depth, 4, M, fft, tmp, Q);
    std::fill(Pd, Pd + M, C(0, 1));
    addDLnTheta(2, 0.5, 2 * b, depth, 4, M, fft, tmp, Pd);
    addDLnTheta(3, 0.5, 2 * b, depth, -4, M, fft, tmp, Pd);
  }
  // ln λ = 4(ln θ2(z/2|2τ) − ln θ3(z/2|2τ)) = 4(cst2 − cst3) + iu + 4 Σ (into P for now)
  std::fill(P, P + M, C(4) * (lnThetaConst(2, 2 * b) - lnThetaConst(3, 2 * b)));
  addLnTheta(2, 0.5, 2 * b, depth, 4, M, fft, tmp, P);
  addLnTheta(3, 0.5, 2 * b, depth, -4, M, fft, tmp, P);
  // B: −(ln 2π + iπ/2)/8 + (ln θ1'(0) − ln θ1(z|τ))/8 + ln θ3(z/2|2τ) − ln θ3(0|2Π) − Σ ln(1 − q^n), less −iu/16
  const C c0 = C(-fd::log(TAU) / 8, -PI / 16) + lnTheta1Prime(b) / 8 - lnThetaConst(1, b) / 8.0 + lnThetaConst(3, 2 * b) - lnEuler(b);
  std::fill(B, B + M, c0);
  addLnTheta(1, 1, b, depth, -0.125, M, fft, tmp, B);
  addLnTheta(3, 0.5, 2 * b, depth, 1, M, fft, tmp, B);
  for (int j = 0; j < M; j++) {
    const C iu{depth, 4 * PI * j / M}; // i·u, u = s − i·depth
    const C lnLam = P[j] + iu, lam = cexp(lnLam);
    // Jacobi's nome: q = ε + 2ε⁵ + 15ε⁹ + …, ε = (1 − s)/2(1 + s) = λ/2(1 + s)²(1 + s²), s = (1 − λ)^(1/4) (A005797), its log
    // by ln λ's branch: ln q = ln λ − ln 16 + ln(8/(1 + s)²(1 + s²)) + ln(1 + 2ε⁴ + …), the last two near the real axis.
    // Near the cusp λ = 1 (a hot ring's σ's close together, where ε → ½ and the series barely converges) the same
    // series from 1 − λ, the nome of −1/2Π, ln q = π²/ln q̃, on the branch the first gives (to within its 2πi)
    C lq = lnLam - 4 * LN2 + jacobiTail(lam), lam1 = C(1) - lam, dl1 = 0;
    const bool cusp = b < PI && cabs(lam1) < cabs(lam); // (where the dual frame's nome, e^(−π²/β), is under e^(−π))
    if (cusp) {
      // 1 − λ from the dual frame, where it is a product (θ3² − θ4² = 4θ2(2x|4T)θ3(2x|4T)), not a difference of
      // two near 1: λ = (θ4(w|τ̃)/θ3(w|τ̃))⁴, w = z/4τ, τ̃ = −1/2τ, nome e^(−π²/β); and its ∂u ln
      const C w{-depth / (4 * b), -PI * j / (M * b)}; // (u = s − i·depth, s = 4πj/M: w = −iu/4β)
      const double a1 = PI * PI / b;
      const LnD t3 = thetaSum(w, a1, 3), t4 = thetaSum(w, a1, 4), u2 = thetaSum(2.0 * w, 4 * a1, 2), u3 = thetaSum(2.0 * w, 4 * a1, 3);
      const C rho = cexp(2.0 * (t4.ln - t3.ln)), r1 = cdiv(rho, C(1) + rho);
      lam1 = cexp(C(2 * LN2) + u2.ln + u3.ln + clog(C(1) + rho) - 2.0 * t3.ln);
      dl1 = mul(C(0, -1 / (4 * b)), 2.0 * (u2.d + u3.d) - 2.0 * t3.d + 2.0 * mul(r1, t4.d - t3.d));
      // the nome of −1/2Π, from 1 − λ by Jacobi's series, ln q = π²/ln q̃ (on the branch the first gives, to within 2πi)
      const C lqd = cdiv(C(PI * PI), clog(lam1) - 4 * LN2 + jacobiTail(lam1));
      lq = lqd + C(0, TAU * std::nearbyint((lq - lqd).imag() / TAU));
    }
    // θ3(0|2Π) = Σ_n e^(2πiΠ n²) (and θ4(0|2Π), Σ n² e^(2πiΠ n²) for τ)
    const C nome = cexp(lq);
    C th = 1, t4 = 1, s2 = 0, p = nome, step = mul(nome, mul(nome, nome)), n2 = mul(nome, nome);
    for (int n = 1; n < 400 && cabs(p) > 1e-18; n++) {
      th += 2.0 * p; t4 += (n & 1 ? -2.0 : 2.0) * p; s2 += 2.0 * n * n * p;
      p = mul(p, step); step = mul(step, n2);
    }
    B[j] -= clog(th);
    P[j] = lq - iu + shift;
    if (Q) {
      // ∂u(2πiΠ) = ∂ ln λ/θ4(0|2Π)⁴ (dλ/dτ' = iπλ(1 − λ)θ3(0|τ')⁴, τ' = 2Π), at the cusp −∂ ln(1 − λ)/λθ3(0|2Π)⁴;
      // Q's Π part −4 ∂ ln θ3(0|2Π)
      const C t2 = mul(t4, t4), th2 = mul(th, th);
      const C dPi = cusp ? -1.0 * cdiv(dl1, mul(C(1) - lam1, mul(th2, th2))) : cdiv(Pd[j], mul(t2, t2));
      Q[j] -= 4.0 * mul(cdiv(s2, th), dPi);
      Pd[j] = 4.0 * dPi;
    }
  }
}

// The blocks e^(B + hL) of the starts x = m/r + σnr on one contour (one side), stepped (Gb, Bk: the row's m < 0)
struct Walker {
  C *A2, *E, *Cn2, *Gr, *Dr, *Snr, *G, *St, *Gb, *Bk;
  int M;
  Walker(ProbeWork &w, int &s, int m) : M(m) {
    C **a[10] = {&A2, &E, &Cn2, &Gr, &Dr, &Snr, &G, &St, &Gb, &Bk};
    for (C **p : a) *p = slot(w, s++, m + 16);
  }
  void init(const C *B, const C *L, double r, int sigma) { // at (0, 0)
    for (int j = 0; j < M; j++) {
      Gr[j] = cexp(B[j]); Dr[j] = cexp(L[j] / (4 * r * r)); Snr[j] = cexp(L[j] * (r * r / 4)); E[j] = cexp(L[j] * (0.5 * sigma));
      A2[j] = mul(Dr[j], Dr[j]); Cn2[j] = mul(Snr[j], Snr[j]);
    }
  }
  void row() { for (int j = 0; j < M; j++) { Gr[j] = mul(Gr[j], Snr[j]); Snr[j] = mul(Snr[j], Cn2[j]); Dr[j] = mul(Dr[j], E[j]); } }
  void begin() { std::copy(Gr, Gr + M, G); std::copy(Dr, Dr + M, St); std::copy(Gr, Gr + M, Gb); for (int j = 0; j < M; j++) Bk[j] = cdiv(A2[j], Dr[j]); }
  void forward() { for (int j = 0; j < M; j++) { G[j] = mul(G[j], St[j]); St[j] = mul(St[j], A2[j]); } }
  void backward() { for (int j = 0; j < M; j++) { Gb[j] = mul(Gb[j], Bk[j]); Bk[j] = mul(Bk[j], A2[j]); } }
};

} // namespace

int twistLines(double r, double bL, double bR, double theta, double D, double zOrb, bool tau, ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc) {
  D = std::min(D, static_cast<double>(DMAX));
  const double bmin = std::min(bL, bR), hot = TCUT / bmin, need = D + 2 * hot + 4;
  const double dmax = std::min(D + 1 + hot, STARTS); // the starts' Δ (a heavier one's lines given back fall past D)
  const int M = 2 * need + 8 < 122 ? 256 : std::min(TWIST_M, pointsFor(2 * need + 8));
  const FFT &fft = fftOf(w, M);
  const double b[2] = {bL, bR}, cN = tiltOf(bmin, need, M), cF[2] = {tiltOf(bL, need, M), tiltOf(bR, need, M)};
  // (scratch in slots of M + 16 points: at most 61 of them, ProbeWork::WARM_SLOTS of WARM_SLOT)
  const int stride = M + 16;
  int s = 0;
  const auto next = [&]() { return slot(w, s++, stride); };
  C *B = next(), *L = next(), *tmp = next();
  // τ's dressing [contour][side] (on a ring at rest the two sides' are one)
  C *Qd[2][2] = {}, *Pd[2][2] = {};
  if (tau) for (int c = 0; c < 2; c++) for (int side = 0; side < (bL != bR ? 2 : 1); side++) { Qd[c][side] = next(); Pd[c][side] = next(); }
  if (tau && bL == bR) for (int c = 0; c < 2; c++) { Qd[c][1] = Qd[c][0]; Pd[c][1] = Pd[c][0]; }
  // walkers [contour][side]: near (0) and far (1), left x = m/r + nr at βL, right x̄ = m/r − nr at βR
  Walker wN0(w, s, M), wN1(w, s, M), wF0(w, s, M), wF1(w, s, M);
  Walker *wk[2][2] = {{&wN0, &wN1}, {&wF0, &wF1}};
  // (on a ring at rest the two sides' contours are one)
  for (int c = 0; c < 2; c++) for (int side = 0; side < 2; side++) {
    if (side == 0 || bL != bR) twistContour(b[side], c ? b[side] - cF[side] : cN, b[side], M, fft, tmp, B, L, Qd[c][side], Pd[c][side]);
    wk[c][side]->init(B, L, r, side ? -1 : 1);
  }
  // each start's coefficients: FFT work (near and far, each side), and the two kinds: direct (ad: the block's, less
  // e^(−βh)) and given back (ar = ad e^(−βk/2): the partner's), from near (k ≥ 0, a light start's) or far
  C *fw[2][2], *ad[2], *ar[2];
  for (auto &c : fw) for (C *&x : c) x = next();
  for (C *&x : ad) x = next();
  for (C *&x : ar) x = next();
  // the untilts, by index: near e^(cN k/2), e^((cN − β)k/2); far e^((β − cF)k/2), e^(−cF k/2)
  double *ut[2][2][2];
  for (int c = 0; c < 2; c++) for (int side = 0; side < 2; side++) {
    double *d = reinterpret_cast<double *>(next());
    ut[c][side][0] = d; ut[c][side][1] = d + M;
    for (int i = 0; i < M; i++) { // (past e^700 a coefficient is under the rounding: none)
      const double k = kOf(i, M), bs = b[side];
      ut[c][side][0][i] = fd::exp(std::min(700.0, c ? 0.5 * (bs - cF[side]) * k : 0.5 * cN * k));
      ut[c][side][1][i] = fd::exp(std::min(700.0, c ? -0.5 * cF[side] * k : 0.5 * (cN - bs) * k));
    }
  }
  // e^(ikθ) by index, the right side's coefficients by parity (re, im), the lines' sums (Pd, Sd re, im, Pr, Sr re, im)
  C *psi = next();
  for (int i = 0; i < M; i++) psi[i] = expi(kOf(i, M) * theta);
  double *rre[2], *rim[2];
  for (int par = 0; par < 2; par++) { double *d = reinterpret_cast<double *>(next()); rre[par] = d; rim[par] = d + M; }
  const int Kspan = static_cast<int>(2 * D) + 4;
  double *acc = reinterpret_cast<double *>(next()); // (6 Kspan ≤ 2M)
  const double back = fd::exp(-(bL + bR) / 16) / zOrb; // the partners' e^(−(βL + βR)/16), and the norm
  const int Nn = static_cast<int>(std::sqrt(2 * dmax) / r) + 1;
  int n = 0;
  // a start's coefficients from its walkers' blocks at row position (fwd: G, else Gb), light: near ones too
  double noise[2][2];
  // (τ: each block dressed by D_h = Q + hP, h the side's, hs[side])
  const auto coefficients = [&](bool fwd, bool light, const double *hs) {
    for (int c = light ? 0 : 1; c < 2; c++) for (int side = 0; side < 2; side++) {
      const Walker &k = *wk[c][side];
      const C *G = fwd ? k.G : k.Gb;
      if (tau) { const C *Q = Qd[c][side], *P = Pd[c][side]; for (int j = 0; j < M; j++) fw[c][side][j] = mul(G[j], Q[j] + hs[side] * P[j]); }
      else std::copy(G, G + M, fw[c][side]);
      fft.inverse(fw[c][side]);
      // the rounding each coefficient carries: NOISE of the samples' size (Parseval: the coefficients' root sum of squares)
      double ss = 0;
      for (int i = 0; i < M; i++) { const C x = fw[c][side][i]; ss += x.real() * x.real() + x.imag() * x.imag(); }
      noise[c][side] = NOISE * std::sqrt(ss);
    }
    // each coefficient from the contour where its rounding, untilted, is the smaller (near for the twisted states above, k > 0;
    // far for the start's levels below, k < 0), and none where it is under its rounding; a heavy start's from the far one
    // alone (its direct coefficients above it, k > 0, under TINY: there the far contour's rounding would be all there is)
    for (int side = 0; side < 2; side++) for (int i = 0; i < M; i++) {
      const int c = light && noise[0][side] * ut[0][side][0][i] <= noise[1][side] * ut[1][side][0][i] ? 0 : 1;
      const C x = fw[c][side][i];
      if (!(size1(x) > noise[c][side])) { ad[side][i] = ar[side][i] = 0; continue; }
      ad[side][i] = !light && kOf(i, M) > 0 ? C(0) : x * ut[c][side][0][i]; ar[side][i] = x * ut[c][side][1][i];
    }
  };
  // one start's lines (its coefficients in ad, ar): (m, nn) and (−m, −nn), its lattice weight e^(−βL h − βR h̄) for direct
  // ones; and on a ring at rest its mirror (−m, nn) too, the same with L and R swapped: the same weights, X conjugated
  // (the same key). Each kind (direct, given back) pairs a left coefficient l with the right ones r that can reach TINY,
  // |r| ≥ TINY/(weight |l|): the hull of the right side's octaves (under its largest) down to there. Its largest line's weight back.
  const auto start = [&](int m, int nn, bool mirror) -> double {
    const double pl = m / r + nn * r, pr = m / r - nn * r, h = pl * pl / 4, hb = pr * pr / 4, delta = h + hb;
    const int K0 = static_cast<int>(std::ceil(-D - 0.125 + delta - 1e-9)), K1 = static_cast<int>(std::floor(D - 0.125 + delta + 1e-9));
    if (K1 < K0) return 0;
    const double mult = ((m == 0 && nn == 0) ? 1 : 2) * (mirror ? 2 : 1), cd = mult * fd::exp(-bL * h - bR * hb) / zOrb, cr = mult * back;
    const int nK = K1 - K0 + 1;
    std::fill(acc, acc + 6 * Kspan, 0.0);
    for (int kind = 0; kind < 2; kind++) {
      const C *Lc = kind ? ar[0] : ad[0], *Rc = kind ? ar[1] : ad[1];
      const double wt = kind ? cr : cd, sgn = kind ? -1 : 1; // (given back: e conjugated)
      double *P = acc + 3 * kind * Kspan - K0, *Sre = P + Kspan, *Sim = Sre + Kspan;
      double mL = 0, mR = 0;
      for (int i = 0; i < M; i++) { mL = std::max(mL, size1(Lc[i])); mR = std::max(mR, size1(Rc[i])); }
      if (!(wt * mL * mR >= TINY)) continue;
      // the right side by parity in k order (k + M/2 = 2j + parity), and its octaves' hulls, each with the larger ones'
      int lo[OCT], hi[OCT];
      std::fill(lo, lo + OCT, M); std::fill(hi, hi + OCT, -M);
      const int eR = std::ilogb(mR);
      for (int i = 0; i < M; i++) {
        const int k = kOf(i, M), t = k + M / 2, par = t & 1, jj = t >> 1;
        const C c = Rc[i];
        rre[par][jj] = c.real(); rim[par][jj] = c.imag();
        const double sz = size1(c);
        if (!(sz > 0)) continue;
        const int e = std::min(OCT - 1, eR - std::ilogb(sz));
        lo[e] = std::min(lo[e], k); hi[e] = std::max(hi[e], k);
      }
      for (int e = 1; e < OCT; e++) { lo[e] = std::min(lo[e], lo[e - 1]); hi[e] = std::max(hi[e], hi[e - 1]); }
      for (int i = 0; i < M; i++) {
        const C l = Lc[i];
        const double sl = wt * size1(l) * mR;
        if (!(sl >= TINY)) continue;
        const int e = std::min(OCT - 1, std::ilogb(sl / TINY) + 1);
        if (hi[e] < lo[e]) continue;
        const int kl = kOf(i, M), a = std::max(K0, (kl + lo[e] + 1) >> 1), b = std::min(K1, (kl + hi[e]) >> 1);
        if (b < a) continue;
        // kr = 2K − kl: t = 2K − kl + M/2, its parity kl's, j = K + c0
        const int par = kl & 1, c0 = (M / 2 - kl - par) / 2;
        const double *Rr = rre[par] + c0, *Ri = rim[par] + c0, lr = wt * l.real(), li = wt * l.imag(), qr = psi[i].real(), qi = sgn * psi[i].imag();
        for (int K = a; K <= b; K++) {
          const double x = lr * Rr[K] + li * Ri[K];
          P[K] += x; Sre[K] += x * qr; Sim[K] += x * qi;
        }
      }
    }
    // X = e^(−imnθ) e^(−iKθ) S, the given back's conjugated
    const C spin0 = expi(-m * nn * theta), turn = expi(-theta);
    C rot = mul(spin0, expi(-K0 * theta));
    const uint32_t name = TWIST | static_cast<uint32_t>(std::abs(m)) << 22 | static_cast<uint32_t>(nn) << 14;
    double top = 0;
    for (int q = 0; q < nK; q++, rot = mul(rot, turn)) {
      const int K = K0 + q;
      const double wv = 0.125 - delta + K, Pdk = acc[q], Prk = acc[3 * Kspan + q];
      C Xdk = mul(rot, C(acc[Kspan + q], acc[2 * Kspan + q])), Xrk = mul(std::conj(rot), C(acc[4 * Kspan + q], acc[5 * Kspan + q]));
      if (mirror) { Xdk = Xdk.real(); Xrk = Xrk.real(); }
      if (std::abs(wv) < 1e-9) { if (dc) { dc[0] += Xdk.real() + Xrk.real(); dc[1] += Xdk.imag() + Xrk.imag(); } continue; }
      top = std::max(top, std::abs(Pdk) + std::abs(Prk));
      if (!(std::abs(Pdk) + std::abs(Prk) > TINY) || n >= maxRaw) continue;
      const uint32_t key = name | static_cast<uint32_t>(K + 8192);
      // the direct transition taken (w > 0) and its partner given, or the other way round
      if (wv > 0) raw[n++] = {key, wv, Pdk, Prk, Xdk.real(), Xdk.imag(), Xrk.real(), -Xrk.imag()};
      else raw[n++] = {key, -wv, Prk, Pdk, Xrk.real(), Xrk.imag(), Xdk.real(), -Xdk.imag()};
    }
    return top;
  };
  // the starts by rows n ≥ 0 (m ≥ 0 on n = 0: (m, n) stands for (−m, −n) too), m from 0 both ways (on a ring at rest,
  // m < 0 as the mirrors of m > 0); a row's walk ends past its light starts at the second in a row whose lines are all
  // under FAINT, and the rows at one with no light starts whose m = 0 start's are (a heavy start's lines fall with its Δ
  // as the OPE's 4^(−Δ), and Δ grows along a row with |m|)
  const bool still = bL == bR;
  for (int nn = 0; nn <= Nn; nn++) {
    const double room = dmax - nn * nn * r * r / 2;
    if (room < 0) break;
    if (nn > 0) for (auto &c : wk) for (Walker *k : c) k->row();
    for (auto &c : wk) for (Walker *k : c) k->begin();
    const int Mm = static_cast<int>(r * std::sqrt(2 * room));
    // the light starts (bL h + bR h̄ ≤ TCUT) are those of m in [mlo, mhi]: their near blocks too
    const double qa = (bL + bR) / (r * r), qb = 2 * (bL - bR) * nn, qc = (bL + bR) * nn * nn * r * r - 4 * TCUT, disc = qb * qb - 4 * qa * qc;
    const double mlo = disc >= 0 ? (-qb - std::sqrt(disc)) / (2 * qa) : 1, mhi = disc >= 0 ? (-qb + std::sqrt(disc)) / (2 * qa) : 0;
    int faint = 0;
    bool rowFaint = false;
    for (int m = 0; m <= Mm && faint < 2; m++) {
      if (m > 0) for (int c = 0; c < 2; c++) { if (c == 0 && m - 1 > mhi) continue; for (Walker *k : wk[c]) k->forward(); }
      const bool light = m >= mlo && m <= mhi;
      const double hs[2] = {sq(m / r + nn * r) / 4, sq(m / r - nn * r) / 4};
      coefficients(true, light, hs);
      const double top = start(m, nn, still && nn > 0 && m > 0);
      faint = m > mhi && top < FAINT ? faint + 1 : 0;
      if (m == 0) rowFaint = std::floor(mhi) < std::ceil(mlo) && top < FAINT;
    }
    if (rowFaint) break;
    if (nn == 0 || still) continue;
    faint = 0;
    for (int m = -1; m >= -Mm && faint < 2; m--) {
      for (int c = 0; c < 2; c++) { if (c == 0 && m + 1 < mlo) continue; for (Walker *k : wk[c]) k->backward(); }
      const bool light = m >= mlo && m <= mhi;
      const double hs[2] = {sq(m / r + nn * r) / 4, sq(m / r - nn * r) / 4};
      coefficients(false, light, hs);
      const double top = start(m, nn, false);
      faint = m < mlo && top < FAINT ? faint + 1 : 0;
    }
  }
  return n;
}

// ---- The orbifold's cosines and modulus ----

int cosineSectorsImpl(double h, double hb, int jq, int kq, double bL, double bR, double theta, double D, const Sectors &s, ProbeLine *raw, int maxRaw,
                      ProbeWork &w, double *dc, uint32_t (*keyOf)(const void *, int, int, int), const void *ctx) {
  D = std::min(D, static_cast<double>(DMAX));
  const double give = giveOf(std::min(bL, bR)), need = D + give + 4;
  // the vacuum's series to where the thermal factor, spreading it by what the ring gives, leaves the lines to need right
  const int M = pointsFor(2 * (need + give) + 8), vmax = static_cast<int>(2 * (need + give) + 8);
  const FFT &fft = fftOf(w, M);
  C *V = slot(w, 0), *E = slot(w, 1), *aL = slot(w, 2), *aR = slot(w, 3), *ph = slot(w, 4);
  int *sig = reinterpret_cast<int *>(slot(w, 5));
  phases(theta, M, ph);
  int n = 0;
  // the g-twisted untwisted trace: the lattice's k = 0 to ±p, w = h + h̄ + N (key jq, kq, N), and its partner, the ring giving back
  // from ±p (the same line; a jump with w < 0 is the partner's line at −w, key −jq, −kq, −N)
  // (|N| < 256: the keys' room; past it a jump is the ring giving 190 units or more back, at β ≥ 0.2 nothing)
  const int N0 = std::max(-255, static_cast<int>(std::ceil(-D - h - hb - 1e-9))), N1 = std::min(255, static_cast<int>(std::floor(D - h - hb + 1e-9)));
  if (s.Ug > SHARE && N1 >= N0) {
    // each side's direct coefficients a(ν) from near the real axis where ν ≥ 0, and its given back ones r(ν) =
    // a(ν) e^(−βν) from near the strip's far edge where ν < 0, each the other from it by a factor under 1 (the
    // partner's from a(ν) alone would carry a ν < 0 coefficient's rounding up by e^(β|ν|))
    C *rL = slot(w, 8), *rR = slot(w, 9);
    vertexChiral(h, bL, false, true, false, M, vmax, need, fft, V, E, aL);
    vertexChiral(h, bL, false, true, false, M, vmax, need, fft, V, E, rL, true);
    vertexChiral(hb, bR, false, true, false, M, vmax, need, fft, V, E, aR);
    vertexChiral(hb, bR, false, true, false, M, vmax, need, fft, V, E, rR, true);
    for (int side = 0; side < 2; side++) {
      C *a = side ? aR : aL, *rr = side ? rR : rL;
      const double b = side ? bR : bL;
      for (int i = 0; i < M; i++) {
        const double nu = 0.5 * kOf(i, M);
        if (nu >= 0) rr[i] = a[i].real() * fd::exp(-b * nu);
        else a[i] = rr[i].real() * fd::exp(b * nu);
      }
    }
    const int nN = N1 - N0 + 1;
    double *pa = reinterpret_cast<double *>(slot(w, 6)), *pe = pa + nN;
    C *xa = slot(w, 7), *xe = xa + nN;
    std::fill(pa, pa + 2 * nN, 0.0); std::fill(xa, xa + 2 * nN, C(0));
    int nl = 0;
    for (int i = 0; i < M; i++) if (aL[i].real() != 0 || rL[i].real() != 0) sig[nl++] = i;
    const C spin0 = expi((h - hb) * theta);
    const double back = s.Ug * fd::exp(-bL * h - bR * hb);
    for (int p = 0; p < nl; p++) {
      const int kl = kOf(sig[p], M);
      const double al = aL[sig[p]].real(), gl = rL[sig[p]].real();
      const C el = mul(spin0, ph[kl + M / 2]);
      for (int N = N0; N <= N1; N++) {
        const int kr = 2 * N - kl;
        if (kr < -M / 2 || kr >= M / 2) continue;
        const int j = indexOf(kr, M);
        const double ar = aR[j].real(), gr = rR[j].real();
        if (ar == 0 && gr == 0) continue;
        const double P = s.Ug * al * ar, Pk = back * gl * gr; // (Pk = P e^(−βL(h + νL) − βR(h̄ + νR)))
        const C e = mul(el, std::conj(ph[kr + M / 2]));
        const double wv = h + hb + N;
        if (std::abs(wv) < 1e-9) { if (dc) { const C x = P * e + Pk * std::conj(e); dc[0] += x.real(); dc[1] += x.imag(); } continue; }
        if (wv > 0) { pa[N - N0] += P; xa[N - N0] += P * e; pe[N - N0] += Pk; xe[N - N0] += Pk * e; } // (the partner's spin −s, its e^(−i(−s)θ))
        else { pe[N - N0] += P; xe[N - N0] += P * std::conj(e); pa[N - N0] += Pk; xa[N - N0] += Pk * std::conj(e); }
      }
    }
    for (int N = N0; N <= N1 && n < maxRaw; N++) {
      const double wv = h + hb + N;
      // (signed: g's trace; with the untwisted trace's own, at the same w, it is the projected sector's, ≥ 0)
      if (std::abs(wv) < 1e-9 || !(std::abs(pa[N - N0]) + std::abs(pe[N - N0]) > 0)) continue;
      const uint32_t key = wv > 0 ? keyOf(ctx, jq, kq, N) : keyOf(ctx, -jq, -kq, -N);
      raw[n++] = {key, std::abs(wv), pa[N - N0], pe[N - N0], xa[N - N0].real(), xa[N - N0].imag(), xe[N - N0].real(), xe[N - N0].imag()};
    }
  }
  // the twisted sector, without and with g: the opposite pairs and the same pairs, at whole w (the half-integer ones cancel)
  Grid grid(w, 2, D);
  for (int g = 0; g < 2; g++) {
    const double sw = g ? s.Tg : s.T;
    if (!(sw > SHARE)) continue;
    for (int same = 0; same < 2; same++) {
      vertexChiral(h, bL, true, g, same, M, vmax, need, fft, V, E, aL);
      vertexChiral(hb, bR, true, g, same, M, vmax, need, fft, V, E, aR);
      const int nl = nonzero(aL, M, sig);
      for (int p = 0; p < nl; p++) {
        const int kl = kOf(sig[p], M);
        const double al = aL[sig[p]].real();
        for (int ks = -2 * (grid.K / 2); ks <= grid.K; ks += 2) { // (w = ks/2 whole)
          const int kr = ks - kl;
          if (kr < -M / 2 || kr >= M / 2) continue;
          const double ar = aR[indexOf(kr, M)].real();
          if (ar == 0) continue;
          grid.add(ks, sw * al * ar, mul(ph[kl + M / 2], std::conj(ph[kr + M / 2])));
        }
      }
    }
  }
  if (dc) { dc[0] += grid.dc.real(); dc[1] += grid.dc.imag(); }
  n += grid.out(1, raw + n, maxRaw - n, [&](int iw) { return keyOf(ctx, 0, 0, iw / 2); });
  return n;
}

int modulusSectors(double bL, double bR, double theta, double D, const Sectors &s, ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc) {
  D = std::min(D, static_cast<double>(DMAX));
  // each side's current J = i∂X without its zero mode: Σ_r r[(1 + n_r) x^r + n_r x^(−r)], r whole (g: n = −1/(e^(βr) + 1)) or
  // half-integer (twisted, n Bose or g's), on the grid 2ν
  const int R2 = static_cast<int>(2 * (D + giveOf(std::min(bL, bR)))) + 2; // 2ν up to
  double *jl = reinterpret_cast<double *>(slot(w, 0)) + R2, *jr = reinterpret_cast<double *>(slot(w, 1)) + R2;
  Grid grid(w, 2, D);
  C *ph = slot(w, 2) + R2; // e^(ikθ/2), |k| ≤ R2
  for (int k = -R2; k <= R2; k++) ph[k] = expi(0.5 * k * theta);
  const auto fill = [&](double *j, double b, bool twisted, bool g) {
    std::fill(j - R2, j + R2 + 1, 0.0);
    for (int i = twisted ? 1 : 2; i <= R2; i += 2) {
      const double r = 0.5 * i, n = g ? -1 / (fd::exp(b * r) + 1) : 1 / fd::expm1(b * r);
      j[i] = r * (1 + n); j[-i] = r * n;
    }
  };
  for (int sector = 0; sector < 3; sector++) { // Ug, T, Tg
    const bool twisted = sector > 0, g = sector != 1;
    const double sw = sector == 0 ? s.Ug : sector == 1 ? s.T : s.Tg;
    if (!(sw > SHARE)) continue;
    fill(jl, bL, twisted, g); fill(jr, bR, twisted, g);
    for (int il = -R2; il <= R2; il++) {
      if (jl[il] == 0) continue;
      const int lo = std::max(-R2, -grid.K - il), hi = std::min(R2, grid.K - il);
      for (int ir = lo; ir <= hi; ir++) {
        if (jr[ir] == 0) continue;
        grid.add(il + ir, sw * jl[il] * jr[ir], mul(ph[il], std::conj(ph[ir])));
      }
    }
  }
  if (dc) { dc[0] += grid.dc.real(); dc[1] += grid.dc.imag(); }
  return grid.out(1, raw, maxRaw, [](int iw) { return static_cast<uint32_t>(iw / 2); });
}

// ---- The Ising model ----

// σ: Di Francesco, Saleur and Zuber's ⟨σσ⟩ = |θ1'(0)/θ1(z)|^(1/4) Σ_(ν=1…4) |θν(z/2)| / Σ_(ν=2…4) |θν(0)|, each spin structure
// ν a block f_ν = (2πi)^(−1/8) (θ1'(0)/θ1(z|τ))^(1/8) θν(z/2|τ)^(1/2) and its conjugate (offset −1/16 for ν = 1, 2, +1/16 for 3, 4).
// The lines of half-integer K (at 3/8 and 5/8 + ℤ) cancel between ν = 1 and 2, and between 3 and 4: only whole K's are paired.
int isingSigmaLines(double bL, double bR, double theta, double D, ProbeLine *raw, int maxRaw, ProbeWork &w) {
  D = std::min(D, static_cast<double>(DMAX));
  const double need = D + giveOf(std::min(bL, bR)) + 4;
  const int M = pointsFor(2 * need + 8);
  const FFT &fft = fftOf(w, M);
  const double eps[2] = {tiltOf(bL, need, M), tiltOf(bR, need, M)};
  C *base[2] = {slot(w, 0), slot(w, 1)}, *tmp = slot(w, 2), *a[2][4], *ph = slot(w, 11);
  for (int nu = 0; nu < 4; nu++) { a[0][nu] = slot(w, 3 + nu); a[1][nu] = slot(w, 7 + nu); }
  int *sig = reinterpret_cast<int *>(slot(w, 12));
  for (int side = 0; side < 2; side++) {
    const double b = side ? bR : bL, e = eps[side];
    const C c0 = C(-fd::log(TAU) / 8, -PI / 16) + lnTheta1Prime(b) / 8 - lnThetaConst(1, b) / 8.0;
    std::fill(base[side], base[side] + M, c0);
    addLnTheta(1, 1, b, e, -0.125, M, fft, tmp, base[side]);
    for (int nu = 1; nu <= 4; nu++) {
      C *x = a[side][nu - 1];
      const C cn = 0.5 * lnThetaConst(nu, b);
      for (int j = 0; j < M; j++) x[j] = base[side][j] + cn;
      addLnTheta(nu, 0.5, b, e, 0.5, M, fft, tmp, x);
      for (int j = 0; j < M; j++) x[j] = cexp(x[j]);
      toCoefficients(x, M, fft, e);
    }
  }
  double zn = 0;
  for (int nu = 2; nu <= 4; nu++) zn += fd::exp(0.5 * (lnThetaZero(nu, bL) + lnThetaZero(nu, bR)));
  phases(theta, M, ph);
  Grid grid(w, 8, D);
  for (int nu = 0; nu < 4; nu++) {
    const int off = nu < 2 ? -1 : 1; // 8·2δ
    // 8w = 16δ + 4(kL + kR), |8w| ≤ K, kL + kR even
    const int k0 = static_cast<int>(std::ceil((-grid.K - off) / 4.0)), k1 = static_cast<int>(std::floor((grid.K - off) / 4.0));
    const int nl = nonzero(a[0][nu], M, sig);
    for (int p = 0; p < nl; p++) {
      const int kl = kOf(sig[p], M);
      const C al = a[0][nu][sig[p]];
      for (int ks = k0 + (k0 & 1); ks <= k1; ks += 2) {
        const int kr = ks - kl;
        if (kr < -M / 2 || kr >= M / 2) continue;
        const C ar = a[1][nu][indexOf(kr, M)];
        if (ar.real() == 0 && ar.imag() == 0) continue;
        grid.add(off + 4 * ks, (al.real() * ar.real() + al.imag() * ar.imag()) / zn, mul(ph[kl + M / 2], std::conj(ph[kr + M / 2])));
      }
    }
  }
  return grid.out(8, raw, maxRaw, [](int iw) { return static_cast<uint32_t>(iw); });
}

// ε = iψψ̄: in each spin structure Wick's ⟨ψ(u)ψ(0)⟩⟨ψ̄ψ̄⟩, ⟨ψψ⟩ = Σ_(r>0) [(1 − f_r) x^r + f_r x^(−r)] (+ ½, ψ0's, in the R sector),
// f_r = 1/(e^(βr) + 1) (NS, r ∈ ℕ − ½, and R, r ∈ ℕ) or −1/(e^(βr) − 1) (NS with (−1)^F), weighed by the sector's share of
// Z = (Z_R + Z_NS + Z_NS^(−1)^F)/2 (the R sector's (−1)^F trace holds no ε pair: its zero modes would need four ψ0's).
int isingEpsilonLines(double bL, double bR, double theta, double D, ProbeLine *raw, int maxRaw, ProbeWork &w, double *dc) {
  D = std::min(D, static_cast<double>(DMAX));
  const int R2 = static_cast<int>(2 * (D + giveOf(std::min(bL, bR)))) + 2;
  double *fl = reinterpret_cast<double *>(slot(w, 0)) + R2, *fr = reinterpret_cast<double *>(slot(w, 1)) + R2;
  // the sectors' Z (without (q q̄)^(−1/48)): NS Π(1 + q^r), NS (−1)^F Π(1 − q^r), R 2 (q q̄)^(1/16) Π(1 + q^n)
  const double l3 = lnProd(bL, 1, true) + lnProd(bR, 1, true), l4 = lnProd(bL, -1, true) + lnProd(bR, -1, true);
  const double l2 = LN2 - (bL + bR) / 16 + lnProd(bL, 1, false) + lnProd(bR, 1, false);
  const double m = std::max({l2, l3, l4}), z2 = fd::exp(l2 - m), z3 = fd::exp(l3 - m), z4 = fd::exp(l4 - m), zs = z2 + z3 + z4;
  Grid grid(w, 2, D);
  C *ph = slot(w, 2) + R2; // e^(ikθ/2), |k| ≤ R2
  for (int k = -R2; k <= R2; k++) ph[k] = expi(0.5 * k * theta);
  const auto fill = [&](double *a, double b, int sector) {
    std::fill(a - R2, a + R2 + 1, 0.0);
    for (int i = sector == 2 ? 2 : 1; i <= R2; i += 2) {
      const double r = 0.5 * i;
      if (sector == 4) { a[i] = 1 / -fd::expm1(-b * r); a[-i] = -1 / fd::expm1(b * r); }
      else { const double f = 1 / (fd::exp(b * r) + 1); a[i] = 1 - f; a[-i] = f; }
    }
    if (sector == 2) a[0] = 0.5;
  };
  for (int sector = 2; sector <= 4; sector++) {
    const double sw = (sector == 2 ? z2 : sector == 3 ? z3 : z4) / zs;
    if (!(sw > SHARE)) continue;
    fill(fl, bL, sector); fill(fr, bR, sector);
    for (int il = -R2; il <= R2; il++) {
      if (fl[il] == 0) continue;
      const int lo = std::max(-R2, -grid.K - il), hi = std::min(R2, grid.K - il);
      for (int ir = lo; ir <= hi; ir++) {
        if (fr[ir] == 0) continue;
        grid.add(il + ir, sw * fl[il] * fr[ir], mul(ph[il], std::conj(ph[ir])));
      }
    }
  }
  if (dc) { dc[0] += grid.dc.real(); dc[1] += grid.dc.imag(); }
  return grid.out(1, raw, maxRaw, [](int iw) { return static_cast<uint32_t>(iw / 2); });
}

} // namespace cft::model::warm
