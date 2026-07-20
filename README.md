# Riemann-GUE-PoC

[![Build and Test](https://github.com/nataliatercero/Riemann-GUE-Chaos/actions/workflows/build.yml/badge.svg)](https://github.com/nataliatercero/Riemann-GUE-Chaos/actions/workflows/build.yml)

A numerical test of the **Montgomery-Odlyzko conjecture**: the non-trivial zeros of the
Riemann zeta function, once unfolded to unit mean spacing, exhibit the same spectral
statistics as the eigenvalues of random Hermitian matrices from the Gaussian Unitary
Ensemble (GUE).

The comparison is made through the **Spectral Form Factor (SFF)**,

$$K(t) = \left\langle \left\vert \sum_{n=1}^{L} e^{-iE_n t} \right\vert^2 \right\rangle,$$

which for chaotic spectra shows a universal dip-ramp-plateau signature, saturating at
$K(t) \to L$. The heavy numerics (matrix generation, diagonalization, unfolding,
windowing) run in C++; the analysis and final figure are produced in a Jupyter notebook.

## Project structure

```
CMakeLists.txt          Build configuration (C++20, Release, Eigen3 via FetchContent, OpenMP)
sff_engine.hpp           Shared SFF computation (sff::compute) and ensemble statistics
                         (sff::reduce: mean + standard error from sum/sum-of-squares)
main.cpp                 GUE ensemble: generates random Hermitian matrices, diagonalizes,
                         unfolds via the Wigner semicircle law, computes the SFF
                         -> sff_data.csv (t, K, K_sem)
zeta_sff.cpp             Reads Riemann zeta zeros, unfolds via the leading Riemann-von
                         Mangoldt term and windows them, computes the SFF
                         -> zeta_data.csv (t, K, K_sem)
tests/test_sff_engine.cpp  Unit tests for sff_engine.hpp against known analytical cases
SFF_Quantum_Chaos.ipynb  Loads both CSVs, applies logarithmic binning, runs a quantitative
                         plateau/chi-squared comparison, plots the final GUE vs. Riemann figure
zeros.txt                Input data: non-trivial zeta zeros (not tracked in git, see below)
```

## Requirements

- CMake 3.20+
- A C++20 compiler with OpenMP support (tested with MinGW-w64 GCC on Windows)
- Python 3 with `pandas`, `numpy`, `matplotlib`, `jupyter`

Eigen3 is fetched automatically by CMake; no manual installation needed.

## Getting the zeta zeros

`zeta_poc` reads the imaginary parts of the first `L * N` non-trivial zeros from
`zeros.txt` (one value per line, no header). Download them from Andrew Odlyzko's
tables:

```
https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1
```

This provides the first 100,000 zeros, accurate to 3e-9. Save the file as `zeros.txt`
in the project root, stripped of any leading whitespace.

## Building

```powershell
cmake -S . -B build -G "MinGW Makefiles"
cmake --build build
```

This produces three executables: `gue_poc`, `zeta_poc`, and `test_sff_engine`.

## Testing

`sff_engine.hpp` has unit tests against known analytical cases (a single zero energy
level, two opposite energy levels with a closed-form SFF, and hand-computed moments for
the statistics helper):

```powershell
ctest --test-dir build --output-on-failure
```

These run in CI on every push (see badge above) on a fresh Ubuntu/GCC environment,
independent of the Windows/MinGW machine this was developed on. The unit tests don't
need `zeros.txt` and run in milliseconds; `gue_poc` and `zeta_poc` are compiled in CI
to catch build regressions but are not executed there, since `gue_poc` alone takes
minutes at the current matrix size and `zeta_poc` needs the (untracked) zero data.

## Running

```powershell
.\build\gue_poc.exe    # writes sff_data.csv
.\build\zeta_poc.exe   # writes zeta_data.csv (needs zeros.txt)
jupyter notebook SFF_Quantum_Chaos.ipynb
```

Run all cells in the notebook to produce the comparative figure (`sff_analysis.png`).

## Configuration

Both executables share the same time grid: 200 points, logarithmically spaced between
`t = 0.1` and `t = 100`. Ensemble size and matrix/window size are compile-time
constants:

| Constant | File | Current value |
|---|---|---|
| `MatrixSize` / `WindowSize` | `main.cpp` / `zeta_sff.cpp` | 1000 |
| `EnsembleSize` / `WindowCount` | `main.cpp` / `zeta_sff.cpp` | 100 |

`WindowSize * WindowCount` must not exceed the number of zeros available in
`zeros.txt`. The theoretical plateau (`THEORETICAL_PLATEAU` in the notebook) must be
kept in sync with `MatrixSize` / `WindowSize` when these change.

## Methodology: unfolding both ensembles

Both spectra are unfolded to unit mean spacing before computing the SFF — this is not
optional. The Riemann zeros are unfolded with the leading Riemann-von Mangoldt term,
$e_n = \frac{E_n}{2\pi}\log\frac{E_n}{2\pi e}$. GUE eigenvalues are unfolded with the
mean integrated density of the Wigner semicircle law,

$$\bar N(E) = \frac{L}{2} + \frac{L}{\pi}\left[\arcsin\frac{E}{R} + \frac{E}{R}\sqrt{1-\left(\frac{E}{R}\right)^2}\right],
\qquad R = 2\sqrt{2L},$$

where $R$ is the semicircle radius for this project's normalization,
$H = (A + A^\dagger)/\sqrt{2}$. Skipping this step for GUE (an earlier version of this
project did) leaves the "disconnected" part of the SFF — tied to the overall shape of
the spectral density, not to universal level statistics — contaminating the plateau,
which then saturates measurably below $L$ rather than at $L$. Unfolding both spectra
the same way is what makes the comparison meaningful rather than coincidental.

## Statistical rigor

Both `main.cpp` and `zeta_sff.cpp` track the sum and sum-of-squares of the per-sample
SFF at each $t$, not just the mean, and export the standard error of the ensemble mean
(`K_sem`) alongside `K` in both CSVs (`sff::reduce` in `sff_engine.hpp`). The notebook
propagates this through the logarithmic binning (quadrature sum of the binned SEMs,
divided by bin count) and uses it for two checks:

- **Plateau agreement**: the plateau-averaged $K(t)$ (for $t \geq 20$) of each ensemble
  is compared against the theoretical value $L$ and against each other, via a z-score.
- **Full-domain reduced $\chi^2$**: reported for completeness, but expected to be large
  — with only $N = 100$ samples/windows, the GUE ramp starts later than the Riemann
  ramp (a finite-$N$ effect, not a disagreement in the underlying statistics), so
  point-by-point residuals in the ramp region are dominated by ensemble size rather
  than by any real discrepancy.

## Results

![Spectral Form Factor: GUE vs. Riemann Zeros](assets/sff_analysis.png)

At $L = 1000$, $N = 100$, both curves reproduce the universal dip-ramp-plateau
signature and saturate near the theoretical value $K(t) \to L = 1000$, marked by the
dashed line, with the shaded bands showing $\pm 1$ standard error of the ensemble mean.
The GUE curve reaches the ramp later than the Riemann curve — the finite-$N$ effect
described above, not a discrepancy in the underlying statistics.

Exact figures (plateau averages, z-scores, reduced $\chi^2$) are printed by the
notebook's "Quantitative comparison" section and are not duplicated here, since they
depend on the current `sff_data.csv` / `zeta_data.csv` and will drift if the ensemble
is regenerated with a different seed range or size.

This is the numerical signature the Montgomery-Odlyzko conjecture predicts: unfolded
Riemann zeros show the same two-level spectral correlations as GUE eigenvalues, even
though one sequence is deterministic (arising from the zeros of an analytic function)
and the other is drawn from a random matrix ensemble.

## Performance notes

- The ensemble loop in `main.cpp` and the window loop in `zeta_sff.cpp` are
  parallelized with OpenMP over independent samples/windows, using a custom
  `#pragma omp declare reduction` for element-wise `std::vector<double>` summation
  (see `sff_engine.hpp`).
- `std::execution::par_unseq` was benchmarked and rejected for this toolchain: GCC's
  libstdc++ on MinGW silently falls back to sequential execution without a TBB
  backend, giving no measurable speedup.
- Diagonalizing a single 1000x1000 Hermitian matrix takes ~6.5s on typical desktop
  hardware. This operation is memory-bandwidth-bound rather than compute-bound, so
  OpenMP parallelism across samples yields far less than linear speedup at this
  matrix size (unlike at `L = 200`, where matrices fit comfortably in cache).
- GUE sample generation is seeded deterministically by sample index, making runs
  fully reproducible regardless of thread scheduling.
