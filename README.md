# kpm-bdg

A superconductor's quasiparticle density of states reveals whether the spectrum has a full gap or zero-energy nodes. This repository computes that spectrum for a square-lattice Bogoliubov-de Gennes, or BdG, Hamiltonian with imposed s-wave or bond-sign d-wave pairing.

The Kernel Polynomial Method, or KPM, estimates the density of states from Chebyshev moments of a sparse matrix. Exact diagonalization on small clusters and analytic clean-system limits provide independent checks. At zero pairing, the calculation must also recover the normal square-lattice spectrum from [kpm-tightbinding](https://github.com/FireHorseAutumn/kpm-tightbinding).

**Pairing is assumed, not derived.** There is no self-consistency loop, fluctuation calculation, or claim about the mechanism of cuprate superconductivity.

## s-wave: gap-edge reconstruction

The committed s-wave example uses `L=128`, `delta=0.2`, 2,000 moments, and four fixed-seed stochastic vectors. It reproduces the expected particle-hole symmetry and gap-edge structure:

- Peaks occur at `E=+-0.203408`, within one `0.012318` grid bin of `E=+-delta`.
- Mean DOS asymmetry is `1.11e-2`, inside the `5.70e-2` stochastic-noise envelope.
- In-gap weight is `1.4370e-2`, below twice the computed Jackson-kernel leakage of `2.8988e-2`.
- In the zero-pairing limit at `L=14`, the reconstruction matches the normal-lattice reference with L1 distance `0.1798`, against a regression bound of `0.35`.

The peak heights are finite because Jackson damping broadens the integrable singularities. Position and integrated weight are the meaningful checks, not an unbounded peak height. The recorded data are in [`data/dos_swave_L128.csv`](data/dos_swave_L128.csv); `./build/dos_figure` regenerates them.

## d-wave: linear low-energy weight

Bond-sign d-wave pairing changes the expected low-energy DOS from gapped to linear in `|E|`. At `L=512`, 2,000 moments, and 16 random vectors, the fitted exponent is **1.0489**, inside the prewritten interval `[0.9, 1.1]`.

The fitted slope is `0.225`, compared with the analytic lattice estimate `1/(8*pi*t*delta)=0.1989`. The slope is reported as diagnostic information; the exponent is the numerical check. The d-wave run also repeats the symmetry and zero-pairing references. All values and derivations are in [DESIGN.md](DESIGN.md).

## Realization-averaged disorder

The R6 rung adds static on-site chemical-potential offsets and averages the DOS over 32 independent box-disorder realizations. The full disorder width is `W=0.4`, with variance `W^2/12` and no per-realization recentering. Every disorder and KPM seed is fixed, and every realization's moments remain available for statistical checks.

At `L=32`, `delta=0.2`, 2,000 moments, and four stochastic vectors per realization, disjoint-half moment and DOS checks pass their pinned `6`-sigma and mean-square `2` bounds. The DOS integrates to `0.99999843`. The resolution is `0.03314*delta`; shape diagnostics are reported without a gap-collapse or thermodynamic-limit claim.

Independent controls recover the committed clean DOS exactly at zero disorder, match small-cluster exact diagonalization, and reproduce the nonzero-disorder atomic limit by Gauss-Legendre quadrature. The exact seed schedule and full measurements are in [DESIGN.md](DESIGN.md).

## Build and test

Requires CMake 3.20+, a C++20 compiler, and Eigen3. No CUDA toolkit is needed.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

CTest has six targets. If a `kpm-tightbinding` checkout is beside this repository, the tests also read its committed `L=14` reference data. Standalone builds skip those cross-repository comparisons and run the self-contained checks.

[DESIGN.md](DESIGN.md) documents the Hamiltonian, Nambu conventions, stochastic-noise bounds, exact references, and complete clean and disordered measurements.
