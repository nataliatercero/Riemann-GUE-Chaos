#pragma once

#include <algorithm>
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

}

#pragma omp declare reduction(vec_plus : std::vector<double> : \
    std::transform(omp_out.begin(), omp_out.end(), omp_in.begin(), omp_out.begin(), std::plus<double>())) \
    initializer(omp_priv = omp_orig)
