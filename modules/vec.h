#ifndef VEC_H
#define VEC_H

#include <stdexcept>
#include <cmath>
#include <array>

template <std::size_t N> class Vec {
private:
    std::array<double, N> data{};
public:
    Vec() = default;

    Vec(std::initializer_list<double> xs) {
        if (xs.size() > N) {
            throw std::invalid_argument("too many args for vec initialization");
        }
        std::size_t i = 0;
        for (double v : xs) {
            data[i++] = v;
        }
    }

    double& operator[](std::size_t index) {
        return data[index];
    }

    const double& operator[](std::size_t index) const {
        return data[index];
    }
    
    Vec& operator+=(const Vec& other) {
        for (std::size_t i = 0; i < N; ++i) {
            (*this)[i] += other[i];
        }
        return *this;
    }

    Vec& operator-=(const Vec& other) {
        for (std::size_t i = 0; i < N; ++i) {
            (*this)[i] -= other[i];
        }
        return *this;
    }

    Vec& operator*=(double scalar) {
        for (std::size_t i = 0; i < N; ++i) {
            (*this)[i] *= scalar;
        }
        return *this;
    }

    Vec& operator/=(double scalar) {
        for (std::size_t i = 0; i < N; ++i) {
            (*this)[i] /= scalar;
        }
        return *this;
    }

    Vec operator-(const Vec& other) const {
        Vec result = *this;
        result -= other;
        return result;
    }

    Vec operator+(const Vec& other) const {
        Vec result = *this;
        result += other;
        return result;
    }

    Vec operator-() const {
        Vec result = Vec();
        result -= *this;
        return result;
    }

    Vec operator*(double scalar) const {
        Vec result = *this;
        result *= scalar;
        return result;
    }

    Vec operator/(double scalar) const {
        Vec result = *this;
        result /= scalar;
        return result;
    }
    
    double dot(const Vec& other) const {
        double result = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            result += (*this)[i] * other[i];
        }
        return result;
    }

    double norm() const {
        return std::sqrt(dot(*this));
    }

};

template <std::size_t N>
inline Vec<N> operator*(double scalar, const Vec<N>& v) {
    return v * scalar;
}

template <std::size_t Rows, std::size_t Cols>
class Mat {
    std::array<double, Rows * Cols> data_{};

public:
    Mat() = default;

    double& operator()(std::size_t i, std::size_t j) {
        return data_[i * Cols + j];
    }

    const double& operator()(std::size_t i, std::size_t j) const {
        return data_[i * Cols + j];
    }

    Mat& operator+=(const Mat& other) {
        for (std::size_t i = 0; i < Rows; ++i) {
            for (std::size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) += other(i, j);
            }
        }
        return *this;
    }

    Mat& operator-=(const Mat& other) {
        for (std::size_t i = 0; i < Rows; ++i) {
            for (std::size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) -= other(i, j);
            }
        }
        return *this;
    }

    Mat& operator*=(double k) {
        for (std::size_t i = 0; i < Rows; ++i) {
            for (std::size_t j = 0; j < Cols; ++j) {
                (*this)(i, j) *= k;
            }
        }
        return *this;
    }

    Mat operator*(double k) {
        Mat result = *this;
        result *= k;
        return result;
    }

    Mat operator+(const Mat& other) const {
        Mat result = *this;
        result += other;
        return result;
    }

    Mat operator-(const Mat& other) const {
        Mat result = *this;
        result -= other;
        return result;
    }
};


struct BodyMass {
    const char* name;
    double gm;
};


struct State {
    Vec<3> p;
    Vec<3> v;
    Mat<6, 6> phi;

    State& operator+=(const State& other) {
        p += other.p;
        v += other.v;
        phi += other.phi;
        return *this;
    }

    State& operator-=(const State& other) {
        p -= other.p;
        v -= other.v;
        phi -= other.phi;
        return *this;
    }

    State& operator*=(double k) {
        p = p * k;
        v = v * k;
        phi = phi * k;
        return *this;
    }

    State& operator/=(double k) {
        return *this *= (1.0 / k);
    }
};

inline State operator+(State a, const State& b) {
    a += b;
    return a;
}

inline State operator-(State a, const State& b) {
    a -= b;
    return a;
}

inline State operator*(State s, double k) {
    s *= k;
    return s;
}

inline State operator*(double k, State s) {
    s *= k;
    return s;
}

inline State operator/(State s, double k) {
    s /= k;
    return s;
}

#endif