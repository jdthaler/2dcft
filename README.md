# 2D CFT

The model of a ring of two-dimensional conformal field theory, in C++, that two projects play:

* **Forte's 2d CFTs** (<https://forte.jthaler.net/2dcft/>, [jdthaler/forte](https://github.com/jdthaler/forte)):
  a keyboard, each key a ring sized so that its gap is the key's note, struck by a probe.
* **PhuzzBox's Conformal Ring** (<https://phuzzbox.jthaler.net/2dcft/>,
  [jdthaler/phuzzbox](https://github.com/jdthaler/phuzzbox)): a pedal, the bass a source coupled to an
  operator on the ring, heard by Kubo's linear response at two pickups.

Both build their plugins and their WebAssembly from this one copy, fetched at a pinned commit. Before it
they each carried their own, and the two had drifted apart.

## What is in it

| File | What it holds |
| --- | --- |
| `model/2dcft-model.h`, `.cpp` | The catalog: every unitary c = 1 theory (the circle and its orbifold at any radius, and the three isolated ones), the minimal models, and the theories past c = 1. Their spectra and torus partition functions, a flux through the ring, and the ring in equilibrium at β turning at Ω (the ensemble, `solveBeta`, the circle's zero modes, Ising's ⟨ε⟩). The probes' spectral functions (`probeLines`), the quench from a boundary state, the line families and the Rational lock. |
| `model/2dcft-warm.h`, `.cpp` | The warm probes past the circle's: the orbifold's twist fields σ (from the double cover's Prym period) and τ (σ's blocks dressed by the twisted current's propagator), the sectors of its cosines and modulus that the circle has not (the reflection's trace and the twisted sector), and the Ising model's σ and ε from their torus correlators. Internal to `probeLines`. |
| `model/2dcft-minimal.h`, `.cpp` | The unitary minimal models: Kac tables, the A, D and E modular invariants, characters, S matrices, boundary states (Cardy's, and Behrend, Pearce, Petkova and Zuber's on D and E). |
| `model/2dcft-rational.h`, `.cpp` | The theories past c = 1 (parafermions, N = 1 and N = 2 minimal models, W-algebras, cosets, Ising × a minimal model): their representations, characters, S matrices and quenches. |
| `model/2dcft-fft.h`, `.cpp` | A radix-2 FFT, for the oscillators' distributions. |
| `model/2dcft-fdlibm.h`, `.cpp` | fdlibm as V8 computes `Math`, so that the model's numbers are the same to the last bit in the WebAssembly and every plugin (Forte's `forte/fdlibm.h`, copied but for its namespace). |
| `tests/model-tests.cpp` | The model against what is known independently of it (below). |

The namespace is `cft::model` (with `cft::model::minimal` and `cft::model::rational`). The physics, with
its equations, numbers, sources and simplifications, is written out in Forte's
[2d CFTs README](https://github.com/jdthaler/forte/blob/main/2dcft/README.md) and PhuzzBox's
[Conformal Ring README](https://github.com/jdthaler/phuzzbox/blob/main/2dcft/README.md); the comments in the
headers say what each function computes and in what units.

## Tests

`tests/model-tests.cpp` checks the model against:

* modular invariance of every kind of theory's Z, under τ → −1/τ and τ → τ + 1 (Cardy 1986);
* T-duality, R ↔ 1/R, and the circle's gap min(1/2R², R²/2);
* the partition numbers (OEIS A000041) and the minimal models' central charges, c = 1 − 6/m(m + 1)
  (Friedan, Qiu and Shenker 1984);
* Ising as the free Majorana fermion, Z = (|θ₂/η| + |θ₃/η| + |θ₄/η|)/2 from the theta functions'
  products, and ⟨ε⟩ = η η̄/2Z;
* Cardy's formula for the hot ring, ⟨Δ⟩ → π²c/3β² + c/12;
* T + T̄'s lines from the Virasoro algebra with KMS, 2k⟨h⟩ + c(k³ − k)/12 over 1 − e^(−βk), and
  detailed balance, pe = e^(−βw) pa with xe = e^(−βw) xa in both parts (the phase convention a second
  pickup round the ring relies on);
* the circle's zero modes against ln Z: ⟨p_L p_R⟩ = (1/2β) ∂ ln Z/∂ ln R;
* the warm probes past the circle against the theories they equal (Ginsparg 1988; Dijkgraaf, Verlinde and
  Verlinde 1988): the orbifold at r = 1 as the circle at R = 2 (σ as e^(iX/2), τ as e^(3iX/2), cos X as
  e^(iX), its modulus and cos 2X as the circle's three scalars of weights (1, 1)), the orbifold at √2 as two
  Ising models (σ, ε, the modulus as ε ⊗ ε, cos(X/√2) as σ ⊗ σ, τ as ε ⊗ σ), on rings down to β = 2/9 a
  side, with detailed balance, the cold limit and the same lines at every θ.

The players test far more of the model through their own WebAssembly (Forte's `test/2dcft-tests.mjs`,
PhuzzBox's `test/2dcft-tests.mjs`). CI runs these tests on Linux, macOS and Windows, and as WebAssembly
in Node with the Emscripten both players use (`emscripten-version`).

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build && ctest --test-dir build
```

## Using it

A player fetches this repository at a commit and adds it:

```cmake
FetchContent_Declare(cft GIT_REPOSITORY https://github.com/jdthaler/2dcft GIT_TAG <commit> SOURCE_SUBDIR fetch-only)
FetchContent_MakeAvailable(cft)
add_subdirectory(${cft_SOURCE_DIR} ${CMAKE_BINARY_DIR}/cft EXCLUDE_FROM_ALL)
target_link_libraries(<its target> PUBLIC cft_model)
```

To work on the model and a player at once, point the player at a local checkout:
`cmake --preset … -DFETCHCONTENT_SOURCE_DIR_CFT=/path/to/2dcft`.

## Changing the model

1. A pull request here, with its tests.
2. Then a pull request in each player that moves its pin to the new commit (its
   `native/cmake/dependencies.cmake`), rebuilds its WebAssembly and runs its own tests. A player that
   doesn't need the change yet can stay on the older commit.

## License

MIT (`LICENSE`). `model/2dcft-fdlibm.cpp` is fdlibm (Sun Microsystems) as modified by the V8 project,
under the notices at its top.
