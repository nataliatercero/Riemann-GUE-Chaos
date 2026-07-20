# Riemann-GUE-PoC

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
sff_engine.hpp           Shared SFF computation, sff::compute(energies, times)
main.cpp                 GUE ensemble: generates random Hermitian matrices, diagonalizes,
                         computes the SFF -> sff_data.csv
zeta_sff.cpp             Reads Riemann zeta zeros, unfolds and windows them, computes the
                         SFF -> zeta_data.csv
SFF_Quantum_Chaos.ipynb  Loads both CSVs, applies logarithmic binning, plots the final
                         GUE vs. Riemann comparison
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

This produces two executables: `gue_poc` and `zeta_poc`.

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

## Results

![Spectral Form Factor: GUE vs. Riemann Zeros](assets/sff_analysis.png)

At $L = 1000$, $N = 100$, both curves reproduce the universal dip-ramp-plateau
signature and saturate at the same value, $K(t) \to L = 1000$, marked by the dashed
line. The GUE curve reaches the ramp later than the Riemann curve — a finite-$N$
effect of averaging over only 100 samples/windows, not a discrepancy in the
underlying statistics — but past $t \approx 40$ both series fluctuate around the same
plateau and are statistically indistinguishable.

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
