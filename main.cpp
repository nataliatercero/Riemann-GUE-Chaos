#include <Eigen/Dense>
#include <cmath>
#include <complex>
#include <fstream>
#include <iostream>
#include <random>

using Complex = std::complex<double>;

constexpr int MatrixSize = 200;
constexpr int EnsembleSize = 50;
constexpr int TimePoints = 200;
constexpr double TimeMin = 0.1;
constexpr double TimeMax = 100.0;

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

Eigen::MatrixXcd sampleGUE(std::mt19937& rng, std::normal_distribution<double>& dist) {
    Eigen::MatrixXcd A(MatrixSize, MatrixSize);

    for (int col = 0; col < MatrixSize; ++col) {
        for (int row = 0; row < MatrixSize; ++row) {
            A(row, col) = Complex(dist(rng), dist(rng));
        }
    }

    return (A + A.adjoint()) / std::sqrt(2.0);
}

void accumulateSFF(const Eigen::VectorXd& eigenvalues, const Eigen::VectorXd& t, Eigen::VectorXd& K) {
    const Eigen::VectorXcd phase = eigenvalues.cast<Complex>() * Complex(0.0, -1.0);

    for (int k = 0; k < TimePoints; ++k) {
        const Complex amplitude = (phase * t(k)).array().exp().sum();
        K(k) += std::norm(amplitude);
    }
}

int main() {
    std::cout << "Running GUE ensemble simulation (L=" << MatrixSize
              << ", N=" << EnsembleSize << ")" << std::endl;

    std::mt19937 rng(std::random_device{}());
    std::normal_distribution<double> dist(0.0, 1.0);

    const Eigen::VectorXd t = logSpace(TimeMin, TimeMax, TimePoints);
    Eigen::VectorXd K = Eigen::VectorXd::Zero(TimePoints);

    for (int sample = 0; sample < EnsembleSize; ++sample) {
        const Eigen::MatrixXcd H = sampleGUE(rng, dist);
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(H);
        accumulateSFF(solver.eigenvalues(), t, K);
    }

    K /= static_cast<double>(EnsembleSize);

    std::ofstream file("sff_data.csv");
    file << "t,K\n";
    for (int k = 0; k < TimePoints; ++k) {
        file << t(k) << "," << K(k) << "\n";
    }

    std::cout << "Simulation complete: " << TimePoints << " points written to sff_data.csv" << std::endl;

    return 0;
}
