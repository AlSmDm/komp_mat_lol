#ifndef FIT_TYPES_H
#define FIT_TYPES_H

#include <array>
#include "vec.h"

using Vec3 = std::array<double, 3>;
using Vec6 = std::array<double, 6>;
using Mat3 = std::array<std::array<double, 3>, 3>;
using Mat6 = std::array<std::array<double, 6>, 6>;

struct VariationalState
{
    State s;
    Mat6 phi{};
};

inline VariationalState operator+(const VariationalState &a,
                                  const VariationalState &b)
{
    VariationalState r;
    r.s.p = a.s.p + b.s.p;
    r.s.v = a.s.v + b.s.v;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            r.phi[i][j] = a.phi[i][j] + b.phi[i][j];
    return r;
}

inline VariationalState operator-(const VariationalState &a,
                                  const VariationalState &b)
{
    VariationalState r;
    r.s.p = a.s.p - b.s.p;
    r.s.v = a.s.v - b.s.v;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            r.phi[i][j] = a.phi[i][j] - b.phi[i][j];
    return r;
}

inline VariationalState operator-(const VariationalState &a)
{
    VariationalState r;
    r.s.p = -a.s.p;
    r.s.v = -a.s.v;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            r.phi[i][j] = -a.phi[i][j];
    return r;
}

inline VariationalState operator*(const VariationalState &a, double k)
{
    VariationalState r;
    r.s.p = a.s.p * k;
    r.s.v = a.s.v * k;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            r.phi[i][j] = a.phi[i][j] * k;
    return r;
}

inline VariationalState operator*(double k, const VariationalState &a)
{
    return a * k;
}

inline VariationalState operator/(const VariationalState &a, double k)
{
    return a * (1.0 / k);
}

inline Vec3 to_vec3(const Vec &v)
{
    return {v.x, v.y, v.z};
}

inline Vec to_vec(const Vec3 &v)
{
    return {v[0], v[1], v[2]};
}

#endif