#ifndef VEC_H
#define VEC_H

#include <stdexcept>
#include <cmath>
#include <array>

class Vec {
public:
    double x;
    double y;
    double z;
    
    Vec operator+(const Vec& other) const {
        return {x + other.x, y + other.y, z + other.z};
    }

    Vec operator-(const Vec& other) const {
        return {x - other.x, y - other.y, z - other.z};
    }

    Vec operator-() const {
        return {-x, -y, -z};
    }

    Vec operator*(double scalar) const {
        return {x * scalar, y * scalar, z * scalar};
    }
    
    Vec operator/(double scalar) const {
        return {x / scalar, y / scalar, z / scalar};
    }

    Vec& operator+=(const Vec& other) {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }

    Vec& operator-=(const Vec& other) {
        x -= other.x;
        y -= other.y;
        z -= other.z;
        return *this;
    }

    double& operator[](std::size_t index) {
        if (index == 0) return x;
        if (index == 1) return y;
        if (index == 2) return z;
        throw std::out_of_range("Vec index out of range");
    }

    const double& operator[](std::size_t index) const {
        if (index == 0) return x;
        if (index == 1) return y;
        if (index == 2) return z;
        throw std::out_of_range("Vec index out of range");
    }

    double dot(const Vec& other) const {
        return x * other.x + y * other.y + z * other.z;
    }

    double norm() const {
        return std::sqrt(dot(*this));
    }

};

inline Vec operator*(double scalar, const Vec& v) {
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
    Vec p;
    Vec v;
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

typedef std::array<double, 6> Vec6;

#endif