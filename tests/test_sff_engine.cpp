#include "../sff_engine.hpp"
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;

void expectNear(double actual, double expected, double tol, const std::string& name) {
    if (std::abs(actual - expected) > tol) {
        std::cerr << "FAIL " << name << ": expected " << expected << ", got " << actual << "\n";
        ++failures;
    } else {
        std::cout << "PASS " << name << "\n";
    }
}

void testSingleZeroEnergyLevel() {
    const std::vector<double> energies{0.0};
    const std::vector<double> times{0.1, 1.0, 10.0, 100.0};
    const std::vector<double> K = sff::compute(energies, times);

    for (size_t i = 0; i < times.size(); ++i) {
        expectNear(K[i], 1.0, 1e-12, "single zero energy level");
    }
}

void testTwoOppositeEnergyLevels() {
    const double a = 3.7;
    const std::vector<double> energies{a, -a};
    const std::vector<double> times{0.5, 1.3, 2.0};
    const std::vector<double> K = sff::compute(energies, times);

    for (size_t i = 0; i < times.size(); ++i) {
        const double c = std::cos(a * times[i]);
        expectNear(K[i], 4.0 * c * c, 1e-9, "two opposite energy levels");
    }
}

void testOutputSizeMatchesTimes() {
    const std::vector<double> energies{1.0, 2.0, 3.0};
    const std::vector<double> times{0.1, 0.2, 0.3, 0.4, 0.5};
    const std::vector<double> K = sff::compute(energies, times);

    if (K.size() != times.size()) {
        std::cerr << "FAIL output size mismatch: expected " << times.size() << ", got " << K.size() << "\n";
        ++failures;
    } else {
        std::cout << "PASS output size matches times\n";
    }
}

void testReduceKnownMoments() {
    const std::vector<double> sum{6.0};
    const std::vector<double> sumSquares{14.0};
    const sff::Statistics stats = sff::reduce(sum, sumSquares, 3);

    expectNear(stats.mean[0], 2.0, 1e-12, "reduce mean");
    expectNear(stats.standardError[0], std::sqrt(2.0 / 3.0) / std::sqrt(3.0), 1e-9, "reduce standard error");
}

void testReduceZeroVariance() {
    const std::vector<double> sum{9.0};
    const std::vector<double> sumSquares{27.0};
    const sff::Statistics stats = sff::reduce(sum, sumSquares, 3);

    expectNear(stats.mean[0], 3.0, 1e-12, "reduce zero-variance mean");
    expectNear(stats.standardError[0], 0.0, 1e-12, "reduce zero-variance standard error");
}

}

int main() {
    testSingleZeroEnergyLevel();
    testTwoOppositeEnergyLevels();
    testOutputSizeMatchesTimes();
    testReduceKnownMoments();
    testReduceZeroVariance();

    if (failures > 0) {
        std::cerr << failures << " test(s) failed\n";
        return 1;
    }

    std::cout << "All tests passed\n";
    return 0;
}
