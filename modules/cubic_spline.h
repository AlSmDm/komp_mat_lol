#ifndef CUBICSPLINE_H
#define CUBICSPLINE_H

#include "double_double.h"
#include <vector>
#include <array>
#include <algorithm>
#include <utility>
#include <stdexcept>
#include <cstddef>

namespace spline_ns {

template <std::size_t N>
std::array<double, N> operator+(const std::array<double, N>& a,
                                const std::array<double, N>& b) {
    std::array<double, N> r{};
    for (std::size_t i = 0; i < N; ++i) r[i] = a[i] + b[i];
    return r;
}

template <std::size_t N>
std::array<double, N> operator-(const std::array<double, N>& a,
                                const std::array<double, N>& b) {
    std::array<double, N> r{};
    for (std::size_t i = 0; i < N; ++i) r[i] = a[i] - b[i];
    return r;
}

template <std::size_t N>
std::array<double, N> operator*(const std::array<double, N>& a, double s) {
    std::array<double, N> r{};
    for (std::size_t i = 0; i < N; ++i) r[i] = a[i] * s;
    return r;
}

template <std::size_t N>
std::array<double, N> operator*(double s, const std::array<double, N>& a) {
    return a * s;
}

template <std::size_t N>
std::array<double, N> operator/(const std::array<double, N>& a, double s) {
    std::array<double, N> r{};
    for (std::size_t i = 0; i < N; ++i) r[i] = a[i] / s;
    return r;
}


template <typename T>
class cubic_spline {
private:
    std::vector<double> x_;
    std::vector<T>      a_;
    std::vector<T>      b_;
    std::vector<T>      c_;
    std::vector<T>      d_;
    bool is_built = false;

public:
    cubic_spline() = default;

    cubic_spline(const std::vector<double>& x, const std::vector<T>& a)
    {
        std::vector<std::pair<double, T>> pairs;
        pairs.reserve(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            pairs.emplace_back(x[i], a[i]);
        }
        std::sort(pairs.begin(), pairs.end(),
                  [](const auto& p, const auto& q) { return p.first < q.first; });

        x_.reserve(pairs.size());
        a_.reserve(pairs.size());
        for (auto& [xi, ai] : pairs) {
            x_.push_back(xi);
            a_.push_back(ai);
        }

        b_.assign(x_.size(), T{});
        c_.assign(x_.size(), T{});
        d_.assign(x_.size(), T{});
        is_built = false;
    }

    // из numerical_analysis_9th.pdf
    void build() {
        const std::size_t n = x_.size();
        if (n < 2) throw std::runtime_error("cubic_spline: need at least 2 points");

        std::vector<double> l = {1.0};
        std::vector<double> u = {0.0};
        std::vector<T>      z = {T{}};
        std::vector<double> h = {x_[1] - x_[0]};

        for (std::size_t i = 1; i + 1 < n; ++i) {
            h.push_back(x_[i + 1] - x_[i]);
            T p = (a_[i + 1] - a_[i]) * (3.0 / h[i])
                - (a_[i] - a_[i - 1]) * (3.0 / h[i - 1]);
            l.push_back(2.0 * (x_[i + 1] - x_[i - 1]) - h[i - 1] * u[i - 1]);
            u.push_back(h[i] / l[i]);
            z.push_back((p - z[i - 1] * (h[i - 1])) / l[i]);
        }

        l.push_back(1.0);
        z.push_back(T{});
        c_[n - 1] = T{};

        for (int j = static_cast<int>(n) - 2; j > -1; --j) {
            c_[j] = z[j] - c_[j + 1] * u[j];
            b_[j] = (a_[j + 1] - a_[j]) / h[j]
                  - (c_[j + 1] + c_[j] * 2.0) * (h[j] / 3.0);
            d_[j] = (c_[j + 1] - c_[j]) / (3.0 * h[j]);
        }
        is_built = true;
    }

    T get(double_double x) const {
        if (!is_built) throw std::runtime_error("cubic_spline is not built");
        if (x_.empty()) return T{};

        auto it = std::lower_bound(x_.begin(), x_.end(), x);
        if (it == x_.begin() && x == x_.front()) return a_.front();
        if (it == x_.begin()) {
            throw std::runtime_error("cubic_spline out of lower bound");
        }
        if (it == x_.end()) {
            throw std::runtime_error("cubic_spline out of upper bound");
        }

        std::size_t i = static_cast<std::size_t>(std::distance(x_.begin(), it) - 1);
        const double dx = (x - x_[i]).get_double();
        return a_[i] + b_[i] * dx + c_[i] * (dx * dx) + d_[i] * (dx * dx * dx);
    }
};

}

using spline_ns::cubic_spline;

#endif