# 2D CFT

The 2D CFT model in C++ (`README.md`), shared by Forte's 2d CFTs (jdthaler/forte,
`native/instruments/2dcft/`) and PhuzzBox's Conformal Ring (jdthaler/phuzzbox, `native/pedals/2dcft/`).
Each fetches this repository at a pinned commit (`native/cmake/dependencies.cmake`); nothing here is a
page or a plugin.

## Commands

- `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build && ctest --test-dir build`
  builds the library and runs `tests/model-tests.cpp`.

## Principles (Forte's)

- **Physics, not samples**, and **tested against something independent**, written in the test: a closed
  form, a symmetry (modular invariance, T-duality), a textbook limit (Cardy), a conservation law or KMS.
- **The same to the bit everywhere**: the model's transcendental functions come from `2dcft-fdlibm`
  (`fd::`), not the C library's, so its WebAssembly and plugins agree (the FFT's twiddles, from
  `std::polar`, are the one exception, as they were in Forte).
- **Allocation-free where the audio thread calls it** (`probeLines`, `ensemble`, `solveBeta`); the
  header says which functions allocate.

## Making a change

1. Work on a branch off `main`; a pull request into `main`, with *Why*, *What changed* and *Testing*.
2. The tests pass natively and as WebAssembly (CI's `tests` workflow runs both).
3. A change that a player needs is then a pull request in that player moving its pin, with its
   WebAssembly rebuilt and its own tests run. A change that alters numbers either player saves or
   tests (presets, reference values) says so in its pull request.
4. No versions or changelog here: each player's release notes say what a new pin brings.
