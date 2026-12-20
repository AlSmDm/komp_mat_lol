#include "double_double.h"
#include <cmath>

double_double::double_double() {
    lo = 0.0;
    hi = 0.0;
}

double_double::double_double(double number1, double number2, bool norm) {
    hi = number1;
    lo = number2;
    if (norm) normalize();
}

double_double::double_double(const std::string& str) {
    std::size_t p = str.find('.');

    if (p == std::string::npos) {
        hi = std::stod(str);
        lo = 0.0;
    } else {
        hi = std::stod(str.substr(0, p));
        lo = std::stod("0" + str.substr(p));
    }

    normalize();
}

std::pair<double,double> two_prod(double a, double b) {
    double p = a * b;
    double e = std::fma(a, b, -p);
    return {p, e};
}

std::pair<double, double> two_sum(double a, double b) {
    double s = a + b;
    double e = std::fma(-1.0, s, a) + b;
    return {s, e};
}

void double_double::normalize() {
    auto result = two_sum(hi, lo);
    hi = result.first;
    lo = result.second;
}

double_double& double_double::operator+=(const double_double& other) {
    auto [s, e] = two_sum(hi, other.hi);
    e += lo + other.lo;
    auto [s_, e_] = two_sum(s, e);
    hi = s_;
    lo = e_;
}

double_double& double_double::operator-=(const double_double& other) {
    double_double neg_other = -other;
    *this += neg_other;
}

double_double double_double::operator+(const double_double& other) const {
    double_double result = *this;
    result += other;
    return result;
}

double_double double_double::operator-() const {
    return {-hi, -lo};
}

double_double double_double::operator-(const double_double& other) const {
    double_double second = -other;
    return *this + second;
}

double_double double_double::operator*(const double_double& other) const {
    auto [p, e] = two_prod(hi, other.hi);
    e += hi * other.lo + lo * other.hi;
    auto [h, l] = two_sum(p, e);
    e = l + lo * other.lo;
    return {h, e};
}

double_double operator*(const double left, const double_double& right) {
    double_double left_dd = left;
    return left * right;
}

double_double operator*(const double_double& left, const double right) {
    double_double right_dd = right;
    return left * right;
}

double_double operator+(const double left, const double_double& right) {
    double_double left_dd = left;
    return left + right;
}

double_double operator+(const double_double& left, const double right) {
    double_double right_dd = right;
    return left + right;
}

double_double double_double::operator/(const double_double& other) const {
    double q1 = hi / other.hi;
    double_double r = *this - other * double_double(q1);
    double q2 = r.hi / other.hi;
    r = r - other * double_double(q2);
    double q3 = r.hi / other.hi;
    auto [q, e] = two_sum(q1, q2);
    return {q, e + q3};
}

double double_double::get_double() const {
    return hi + lo;
}

std::pair<double, double> double_double::get_pair() const {
    return {hi, lo};
}

bool double_double::operator==(const double_double& other) const {
    return hi == other.hi && lo == other.lo;
}

bool double_double::operator!=(const double_double& other) const {
    return !(*this == other);
}

bool double_double::operator<(const double_double& other) const {
    double a = hi + lo;
    double b = other.hi + other.lo;
    if (a != b) return a < b;
    return lo < other.lo;
}

bool double_double::operator>(const double_double& other) const {
    return other < *this;
}

bool double_double::operator<=(const double_double& other) const {
    if (std::isnan(hi) || std::isnan(other.hi)) return false;
    return !(other < *this);
}

bool double_double::operator>=(const double_double& other) const {
    if (std::isnan(hi) || std::isnan(other.hi)) return false;
    return !(*this < other);
}