# The 2D CFT model: a static library, cft_model, for the projects that play it (Forte's 2d CFTs, PhuzzBox's
# Conformal Ring), which fetch this repository at a pinned commit and add it with add_subdirectory. Built on
# its own, it also builds and registers its tests (ctest).
cmake_minimum_required(VERSION 3.21)
project(cft_model LANGUAGES CXX)
if (PROJECT_IS_TOP_LEVEL)
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>") # static, as the plugins' runtime
endif()

add_library(cft_model STATIC
  model/2dcft-model.cpp model/2dcft-minimal.cpp model/2dcft-rational.cpp model/2dcft-fft.cpp model/2dcft-fdlibm.cpp model/2dcft-warm.cpp)
target_include_directories(cft_model PUBLIC model)
target_compile_features(cft_model PUBLIC cxx_std_20)
set_target_properties(cft_model PROPERTIES CXX_EXTENSIONS OFF POSITION_INDEPENDENT_CODE ON)
# No fused multiply-adds: the WebAssembly has none and rounds every product, and on Apple silicon clang would
# fuse them (x86-64 without -mfma has none), so the plugins give the WebAssembly's numbers on every machine.
if (NOT MSVC AND NOT EMSCRIPTEN)
  target_compile_options(cft_model PRIVATE -ffp-contract=off)
endif()

if (PROJECT_IS_TOP_LEVEL)
  enable_testing()
  add_executable(cft_model_tests tests/model-tests.cpp)
  target_link_libraries(cft_model_tests PRIVATE cft_model)
  if (MSVC)
    target_compile_options(cft_model_tests PRIVATE /utf-8) # (its messages name Δ, β, θ …)
  endif()
  if (EMSCRIPTEN)
    set_target_properties(cft_model_tests PROPERTIES SUFFIX ".cjs")
    target_link_options(cft_model_tests PRIVATE -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=node)
  endif()
  add_test(NAME model COMMAND cft_model_tests)
endif()
