#include <cmath>
#include <complex>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Complex = std::complex<double>;

constexpr double Pi = 3.14159265358979323846;
constexpr double E = 2.71828182845904523536;

constexpr int WindowSize = 200;
constexpr int WindowCount = 50;
constexpr int TotalZeros = WindowSize * WindowCount;
constexpr int TimePoints = 200;
constexpr double TimeMin = 0.1;
constexpr double TimeMax = 100.0;

std::vector<double> readZeros(const std::string& path, int count) {
    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("Cannot open " + path);
    }

    std::vector<double> zeros;
    zeros.reserve(count);

    double value;
    while (static_cast<int>(zeros.size()) < count && file >> value) {
        zeros.push_back(value);
    }

    if (static_cast<int>(zeros.size()) < count) {
        throw std::runtime_error("Not enough zeros in " + path);
    }

    return zeros;
}

std::vector<double> unfold(const std::vector<double>& zeros) {
    std::vector<double> unfolded(zeros.size());

    for (size_t i = 0; i < zeros.size(); ++i) {
        const double En = zeros[i];
        unfolded[i] = (En / (2.0 * Pi)) * std::log(En / (2.0 * Pi * E));
    }

    return unfolded;
}

std::vector<double> logSpace(double start, double end, int points) {
    std::vector<double> t(points);
    const double logStart = std::log10(start);
    const double logEnd = std::log10(end);

    for (int i = 0; i < points; ++i) {
        const double frac = static_cast<double>(i) / (points - 1);
        t[i] = std::pow(10.0, logStart + frac * (logEnd - logStart));
    }

    return t;
}

int main() {
    std::cout << "Running Zeta SFF pipeline (L=" << WindowSize
              << ", N=" << WindowCount << ")" << std::endl;

    const std::vector<double> zeros = readZeros("zeros.txt", TotalZeros);
    const std::vector<double> unfolded = unfold(zeros);
    const std::vector<double> t = logSpace(TimeMin, TimeMax, TimePoints);

    std::vector<double> K(TimePoints, 0.0);

    for (int window = 0; window < WindowCount; ++window) {
        const int offset = window * WindowSize;
        const double origin = unfolded[offset];

        std::vector<double> shifted(WindowSize);
        for (int n = 0; n < WindowSize; ++n) {
            shifted[n] = unfolded[offset + n] - origin;
        }

        for (int k = 0; k < TimePoints; ++k) {
            Complex amplitude(0.0, 0.0);
            for (int n = 0; n < WindowSize; ++n) {
                amplitude += std::exp(Complex(0.0, -shifted[n] * t[k]));
            }
            K[k] += std::norm(amplitude);
        }
    }

    for (double& value : K) {
        value /= static_cast<double>(WindowCount);
    }

    std::ofstream out("zeta_data.csv");
    out << "t,K\n";
    for (int k = 0; k < TimePoints; ++k) {
        out << t[k] << "," << K[k] << "\n";
    }

    std::cout << "Simulation complete: " << TimePoints << " points written to zeta_data.csv" << std::endl;

    return 0;
}
