#include "double_double.h"
#include <cmath>

double_double::double_double() : hi(0.0), lo(0.0) {}

double_double::double_double(double number1, double number2, bool norm)
    : hi(number1), lo(number2) {
    if (norm) normalize();
}

double_double::double_double(const std::string& str) {
    std::size_t p = str.find('.');
    if (p == std::string::npos) {
        hi = std::stod(str);
        lo = 0.0;
    } else {
        std::string int_part = str.substr(0, p);
        std::string frac_part = str.substr(p);
        if (int_part.empty()) int_part = "0";
        else if (int_part == "-") int_part = "-0";
        else if (int_part == "+") int_part = "+0";

        hi = std::stod(int_part);
        bool neg = (!int_part.empty() && int_part[0] == '-');
        std::string frac_str = (neg ? "-0" : "0") + frac_part;
        lo = std::stod(frac_str);
    }
    normalize();
}

std::pair<double, double> two_sum(double a, double b) {
    double s = a + b;
    double bb = s - a;
    double e = (a - (s - bb)) + (b - bb);
    return {s, e};
}

std::pair<double, double> two_prod(double a, double b) {
    double p = a * b;
    double e = std::fma(a, b, -p);
    return {p, e};
}

void double_double::normalize() {
    if (std::isnan(hi) || std::isnan(lo)) {
        hi = std::numeric_limits<double>::quiet_NaN();
        lo = 0.0;
        return;
    }
    if (std::isinf(hi)) {
        lo = 0.0;
        return;
    }
    auto r = two_sum(hi, lo);
    hi = r.first;
    lo = r.second;
    if (hi == 0.0) {
        hi = 0.0;
        lo = 0.0;
    }
}

double_double double_double::operator-() const {
    return double_double(-hi, -lo, false);
}

double_double& double_double::operator+=(const double_double& other) {
    auto [s, e] = two_sum(hi, other.hi);
    e += lo + other.lo;
    auto [s2, e2] = two_sum(s, e);
    hi = s2;
    lo = e2;
    normalize();
    return *this;
}

double_double& double_double::operator-=(const double_double& other) {
    return *this += (-other);
}

double_double& double_double::operator*=(const double_double& other) {
    *this = *this * other;
    return *this;
}

double_double& double_double::operator/=(const double_double& other) {
    *this = *this / other;
    return *this;
}

double_double& double_double::operator+=(double other) {
    return *this += double_double(other);
}
double_double& double_double::operator-=(double other) {
    return *this -= double_double(other);
}
double_double& double_double::operator*=(double other) {
    return *this *= double_double(other);
}
double_double& double_double::operator/=(double other) {
    return *this /= double_double(other);
}

double_double double_double::operator+(const double_double& other) const {
    double_double r = *this;
    r += other;
    return r;
}

double_double double_double::operator-(const double_double& other) const {
    return *this + (-other);
}

double_double double_double::operator*(const double_double& other) const {
    if (is_nan() || other.is_nan()) return double_double(NAN, 0.0, false);
    if (is_inf() || other.is_inf()) return double_double(hi * other.hi, 0.0, false);

    auto [p, e] = two_prod(hi, other.hi);
    e += hi * other.lo + lo * other.hi;
    auto [h, l] = two_sum(p, e);
    double l2 = l + lo * other.lo;
    return double_double(h, l2);
}

double_double double_double::operator/(const double_double& other) const {
    if (is_nan() || other.is_nan()) return double_double(NAN, 0.0, false);
    if (other.is_zero()) {
        if (is_zero()) return double_double(NAN, 0.0, false);
        return double_double(hi / other.hi, 0.0, false);
    }
    if (is_inf()) {
        if (other.is_inf()) return double_double(NAN, 0.0, false);
        return double_double(hi / other.hi, 0.0, false);
    }
    if (other.is_inf()) return double_double(0.0, 0.0, false);

    double q1 = hi / other.hi;
    double_double r = *this - other * double_double(q1);
    double q2 = r.hi / other.hi;
    r = r - other * double_double(q2);
    double q3 = r.hi / other.hi;
    r = r - other * double_double(q3);
    double q4 = r.hi / other.hi;

    double_double result(q1, q2);
    result += double_double(q3, q4);
    return result;
}

double_double operator*(double left, const double_double& right) {
    return double_double(left) * right;
}
double_double operator*(const double_double& left, double right) {
    return left * double_double(right);
}
double_double operator-(double left, const double_double& right) {
    return double_double(left) - right;
}
double_double operator-(const double_double& left, double right) {
    return left - double_double(right);
}
double_double operator+(double left, const double_double& right) {
    return double_double(left) + right;
}
double_double operator+(const double_double& left, double right) {
    return left + double_double(right);
}
double_double operator/(double left, const double_double& right) {
    return double_double(left) / right;
}
double_double operator/(const double_double& left, double right) {
    return left / double_double(right);
}

double double_double::get_double() const {
    return hi + lo;
}

std::pair<double, double> double_double::get_pair() const {
    return {hi, lo};
}

bool double_double::is_nan() const {
    return std::isnan(hi) || std::isnan(lo);
}
bool double_double::is_inf() const {
    return std::isinf(hi);
}
bool double_double::is_finite() const {
    return std::isfinite(hi) && std::isfinite(lo);
}
bool double_double::is_zero() const {
    return hi == 0.0 && lo == 0.0;
}

bool double_double::operator==(const double_double& other) const {
    if (is_nan() || other.is_nan()) return false;
    return hi == other.hi && lo == other.lo;
}

bool double_double::operator!=(const double_double& other) const {
    return !(*this == other);
}

bool double_double::operator<(const double_double& other) const {
    if (is_nan() || other.is_nan()) return false;
    if (hi != other.hi) return hi < other.hi;
    return lo < other.lo;
}

bool double_double::operator>(const double_double& other) const {
    return other < *this;
}

bool double_double::operator<=(const double_double& other) const {
    if (is_nan() || other.is_nan()) return false;
    return !(other < *this);
}

bool double_double::operator>=(const double_double& other) const {
    if (is_nan() || other.is_nan()) return false;
    return !(*this < other);
}

bool double_double::operator==(double other) const {
    return *this == double_double(other);
}
bool double_double::operator!=(double other) const {
    return *this != double_double(other);
}
bool double_double::operator<(double other) const {
    return *this < double_double(other);
}
bool double_double::operator>(double other) const {
    return *this > double_double(other);
}
bool double_double::operator<=(double other) const {
    return *this <= double_double(other);
}
bool double_double::operator>=(double other) const {
    return *this >= double_double(other);
}

bool operator==(double left, const double_double& right) {
    return double_double(left) == right;
}
bool operator!=(double left, const double_double& right) {
    return double_double(left) != right;
}
bool operator<(double left, const double_double& right) {
    return double_double(left) < right;
}
bool operator>(double left, const double_double& right) {
    return double_double(left) > right;
}
bool operator<=(double left, const double_double& right) {
    return double_double(left) <= right;
}
bool operator>=(double left, const double_double& right) {
    return double_double(left) >= right;
}

double_double abs(const double_double& x) {
    if (x.get_hi() < 0.0 || (x.get_hi() == 0.0 && x.get_lo() < 0.0)) {
        return -x;
    }
    return x;
}