# Ariadne Evolution tutorial

The C++ tutorial is an installed-library consumer: **its only header is
`#include "ariadne-evolution.hpp"`**. All public system declarations,
numerical backends and supporting types needed by its examples must be
available through that umbrella header. The standalone CMake project links
only the installed `AriadneEvolution::ariadne-evolution` target.

## Worked examples

Examples are intentionally selected for distinct **implemented**
contracts and syntax, not as a Cartesian product of system families,
paradigms and set semantics.

| Worked example | Syntax it illustrates |
| --- | --- |
| Autonomous ODAE, sampled and validated | `ContinuousTimeEvolver<ApproximateTag>` with two-argument `orbit`; `ContinuousTimeEvolver<ValidatedTag>` with `Semantics::UPPER` and `Semantics::LOWER` |
| Nonautonomous ODAE, sampled | Explicit `TimeVariable` in a continuous field |
| Ordinary structured ODAI, sampled and validated | Explicit `MidpointInputSampling` vs validated full-input `Semantics::UPPER` |
| Ordinary difference equation, sampled and validated | `DiscreteTimeEvolver<ApproximateTag>` and `DiscreteTimeEvolver<ValidatedTag>` with both UPPER and LOWER |
| Neural feedback in a difference equation | Retained Function application in an ordinary auxiliary assignment, followed by two validated steps |
| Ordinary difference inclusion, sampled and validated | `DiscreteTimeEvolver<ApproximateTag>` with explicit input policy vs `DiscreteTimeInclusionEvolver` with UPPER |
| Hybrid discrete map and reset alternatives | `HybridDiscreteTimeEvolver<ApproximateTag>` branch-complete sampled paths vs `HybridDiscreteTimeEvolver<ValidatedTag>` with an integer termination criterion and UPPER |
| Hybrid discrete inclusion with auxiliary event | Sampled and validated permissive transition where the same `a=x+u` determines guard, progression invariant and reset; whole-box input correlations are retained |
| Continuous hybrid modes and flow | `ContinuousTimeHybridAutomaton`, approximate topology, sampled and validated short equation and inclusion evolutions |
| First-order PDE | One bounded two-dimensional hyperbolic problem using `FirstOrderPDE` and `first_order_pde` |

The same variables, initial sets and dynamics are reused where possible.
The PDE appears once; the other combinations are represented by the minimal
additional calls needed to show genuinely different signatures. Numerical
samples are not set enclosures, and `Semantics::LOWER` is not an INNER
approximation.

The Python tutorial mirrors the eight dynamical-system families in the C++
tutorial in the same order, with equivalent numerical methods, inputs,
initial conditions, horizons and semantics. Both paradigms are exercised
for each family. The final first-order PDE example uses the same mass and
spatial matrices, characteristic decompositions, source, initial profile
and double-precision solver in both languages. In Python the diagonal
characteristic values are supplied as a RealVector and converted to the
native diagonal matrix by System. Evolution exposes both precision
overloads and the solution's read-only grid, indexed as uts[i, j, k].
Installed-consumer CI must validate the examples.

## Build and install

From the repository root:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPYTHON_ENFORCE_TESTS=ON
cmake --build build --parallel --target everything
cmake --install build --prefix install
```

## C++ tutorial

Build independently against the installed library:

```bash
cmake -S tutorial -B tutorial/build -DCMAKE_PREFIX_PATH="$PWD/install"
cmake --build tutorial/build --parallel
./tutorial/build/tutorial_evolution
```

On Windows the executable is `tutorial/build/tutorial_evolution.exe`.
Depending on the platform, configure the dynamic library search path to
include `install/lib` (or `install/bin` on Windows).

## Python tutorial

Point `PYTHONPATH` to the installed Python extension:
`install/lib/pythonX.Y/site-packages` on Unix, or
`install/Lib/site-packages` on Windows. Configure the library search path,
then run:

```bash
python tutorial/tutorial_evolution.py
```

Neither script requires pytest or graphics. Release CI builds and runs both
tutorials against installed artifacts on Ubuntu, macOS and Windows.
