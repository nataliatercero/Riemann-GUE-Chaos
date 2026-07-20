#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <vector>

namespace sff {

using Complex = std::complex<double>;

inline std::vector<double> compute(const std::vector<double>& energies, const std::vector<double>& times) {
    std::vector<double> K(times.size());

    for (size_t k = 0; k < times.size(); ++k) {
        const double t = times[k];
        Complex amplitude(0.0, 0.0);

        for (double e : energies) {
            amplitude += std::exp(Complex(0.0, e * t));
        }

        K[k] = std::norm(amplitude);
    }

    return K;
}

struct Statistics {
    std::vector<double> mean;
    std::vector<double> standardError;
};

inline Statistics reduce(const std::vector<double>& sum, const std::vector<double>& sumSquares, int count) {
    Statistics stats{std::vector<double>(sum.size()), std::vector<double>(sum.size())};
    const double n = static_cast<double>(count);

    for (size_t k = 0; k < sum.size(); ++k) {
        stats.mean[k] = sum[k] / n;
        const double variance = sumSquares[k] / n - stats.mean[k] * stats.mean[k];
        const double stddev = std::sqrt(std::max(variance, 0.0));
        stats.standardError[k] = stddev / std::sqrt(n);
    }

    return stats;
}

}

#pragma omp declare reduction(vec_plus : std::vector<double> : \
    std::transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), std::plus<double>())) \
    initializer(omp_priv = omp_orig)
