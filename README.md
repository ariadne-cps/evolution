# Ariadne Evolution

[![Format Status](https://github.com/ariadne-cps/evolution/actions/workflows/format.yml/badge.svg)](https://github.com/ariadne-cps/evolution/actions/workflows/format.yml)
[![macOS Status](https://github.com/ariadne-cps/evolution/actions/workflows/macos.yml/badge.svg)](https://github.com/ariadne-cps/evolution/actions/workflows/macos.yml)
[![Ubuntu Status](https://github.com/ariadne-cps/evolution/actions/workflows/ubuntu.yml/badge.svg)](https://github.com/ariadne-cps/evolution/actions/workflows/ubuntu.yml)
[![Windows Status](https://github.com/ariadne-cps/evolution/actions/workflows/win.yml/badge.svg)](https://github.com/ariadne-cps/evolution/actions/workflows/win.yml)
[![Sanitizers Status](https://github.com/ariadne-cps/evolution/actions/workflows/sanitizers.yml/badge.svg)](https://github.com/ariadne-cps/evolution/actions/workflows/sanitizers.yml)
[![Coverage Status](https://github.com/ariadne-cps/evolution/actions/workflows/coverage.yml/badge.svg)](https://github.com/ariadne-cps/evolution/actions/workflows/coverage.yml)
[![codecov](https://codecov.io/gh/ariadne-cps/evolution/branch/main/graph/badge.svg)](https://codecov.io/gh/ariadne-cps/evolution)


Ariadne Evolution is a standalone C++20 library for approximate and validated evolution of continuous, discrete and hybrid dynamical systems. It provides evolvers, enclosures, orbits and first-order PDE solvers.
Although independently maintained and usable, this repository is also part of the [Ariadne repository structure](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md).

## Evolvers

- `ContinuousTimeEvolver<P>`: continuous-time systems, including differential equations and inclusions.
- `DiscreteTimeEvolver<P>`: discrete-time systems, with `DiscreteTimeInclusionEvolver` for validated difference inclusions.
- `HybridContinuousTimeEvolver<P>`: continuous-time hybrid automata.
- `HybridDiscreteTimeEvolver<P>`: discrete-time hybrid automata.
- `first_order_pde`: numerical solution of first-order PDEs.

The four evolver families use `ApproximateTag` for sampled evolution and `ValidatedTag` for rigorous set evolution. Supported combinations and examples are described in the [tutorial](tutorial/README.md).

## Layout

Public headers live under `include/evolution`, implementations in `src`, C++ tests in `tests`, Python bindings and tests in `python`, and standalone C++ and Python examples in `tutorial`. The umbrella header is `include/ariadne-evolution.hpp`.

See the [tutorial](tutorial/README.md), [design documentation](doc/) and [benchmarks](benchmarks/README.md).

## Dependencies

Evolution uses [System](https://github.com/ariadne-cps/system), [Integration](https://github.com/ariadne-cps/integration), [Equation Solving](https://github.com/ariadne-cps/equation-solving), [Tree](https://github.com/ariadne-cps/tree), [Drawing](https://github.com/ariadne-cps/drawing) and [Expression Set](https://github.com/ariadne-cps/expression-set) as Git submodules.
[Build](https://github.com/ariadne-cps/build) provides shared build configuration, [Testing](https://github.com/ariadne-cps/testing) supports tests, and [Benchmarking](https://github.com/ariadne-cps/benchmarking) supports standalone benchmarks.

## Evolution with neural functions

Neural Function is available through System. Load a frozen checkpoint with
`load_neural_function(directory)`, apply the resulting Function to a
`RealVectorExpression` using Symbolic's `apply`, and use the output expressions
in ordinary auxiliary, differential or difference assignments. The existing
approximate and validated evolvers consume the compiled mathematical system
without a separate neural-system type or an explicit symbolic expansion.

The usual numerical capability restrictions still apply: in particular, a
smooth Taylor-based integration method is not a general solver for a
nonsmooth ReLU vector field. Neuro-Symbolic's explicit expansion and specialist
constrained-set adapters are independent of Evolution and are not dependencies.

## Build and test

```bash
git clone --recurse-submodules https://github.com/ariadne-cps/evolution.git
cd evolution
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DPYTHON_ENFORCE_TESTS=ON
cmake --build build --parallel --target everything
ctest --test-dir build --output-on-failure
```

## Python bindings

The standalone build provides the `pyariadne_evolution` Python extension. See the [tutorial](tutorial/README.md) for installation and usage examples.
