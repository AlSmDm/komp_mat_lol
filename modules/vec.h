#ifndef VEC_H
#define VEC_H

#include <cmath>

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

struct BodyMass {
    const char* name;
    double gm;
};

struct State {
    Vec p;
    Vec v;
};

#endif