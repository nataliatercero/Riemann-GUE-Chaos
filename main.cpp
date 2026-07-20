#include "sff_engine.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>

using Complex = std::complex<double>;

constexpr double Pi = 3.14159265358979323846;

constexpr int MatrixSize = 1000;
constexpr int EnsembleSize = 100;
constexpr int TimePoints = 200;
constexpr double TimeMin = 0.1;
constexpr double TimeMax = 100.0;

// Off-diagonal entries of H = (A + A^dagger) / sqrt(2) have E|H_ij|^2 = 2, so the
// Wigner semicircle radius is R = 2 * sqrt(2 * MatrixSize).
const double SemicircleRadius = 2.0 * std::sqrt(2.0 * MatrixSize);

Eigen::VectorXd logSpace(double start, double end, int points) {
    Eigen::VectorXd t(points);
    const double logStart = std::log10(start);
    const double logEnd = std::log10(end);

    for (int i = 0; i < points; ++i) {
        const double frac = static_cast<double>(i) / (points - 1);
        t(i) = std::pow(10.0, logStart + frac * (logEnd - logStart));
    }

    return t;
}

Eigen::MatrixXcd sampleGUE(unsigned seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> dist(0.0, 1.0);

    Eigen::MatrixXcd A(MatrixSize, MatrixSize);

    for (int col = 0; col < MatrixSize; ++col) {
        for (int row = 0; row < MatrixSize; ++row) {
            A(row, col) = Complex(dist(rng), dist(rng));
        }
    }

    return (A + A.adjoint()) / std::sqrt(2.0);
}

// Unfolds raw eigenvalues to unit mean spacing using the mean integrated density
// of the Wigner semicircle law, the GUE analogue of the Riemann-von Mangoldt
// counting function used to unfold the zeta zeros in zeta_sff.cpp.
Eigen::VectorXd unfoldGUE(const Eigen::VectorXd& eigenvalues) {
    Eigen::VectorXd unfolded(eigenvalues.size());

    for (int i = 0; i < eigenvalues.size(); ++i) {
        const double x = std::clamp(eigenvalues(i) / SemicircleRadius, -1.0, 1.0);
        unfolded(i) = MatrixSize / 2.0
            + (MatrixSize / Pi) * (std::asin(x) + x * std::sqrt(1.0 - x * x));
    }

    return unfolded;
}

int main() {
    std::cout << "Running GUE ensemble simulation (L=" << MatrixSize
              << ", N=" << EnsembleSize << ")" << std::endl;

    const Eigen::VectorXd tEigen = logSpace(TimeMin, TimeMax, TimePoints);
    const std::vector<double> t(tEigen.data(), tEigen.data() + tEigen.size());

    std::vector<double> K(TimePoints, 0.0);
    std::vector<double> K2(TimePoints, 0.0);

    #pragma omp parallel for reduction(vec_plus:K,K2)
    for (int sample = 0; sample < EnsembleSize; ++sample) {
        const Eigen::MatrixXcd H = sampleGUE(static_cast<unsigned>(sample));
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(H);

        const Eigen::VectorXd ev = unfoldGUE(solver.eigenvalues());
        const std::vector<double> energies(ev.data(), ev.data() + ev.size());

        const std::vector<double> partial = sff::compute(energies, t);
        for (size_t k = 0; k < partial.size(); ++k) {
            K[k] += partial[k];
            K2[k] += partial[k] * partial[k];
        }
    }

    const sff::Statistics stats = sff::reduce(K, K2, EnsembleSize);

    std::ofstream file("sff_data.csv");
    file << "t,K,K_sem\n";
    for (int k = 0; k < TimePoints; ++k) {
        file << t[k] << "," << stats.mean[k] << "," << stats.standardError[k] << "\n";
    }

    std::cout << "Simulation complete: " << TimePoints << " points written to sff_data.csv" << std::endl;

    return 0;
}
