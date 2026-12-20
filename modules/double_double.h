#ifndef DOUBLE_DOUBLE
#define DOUBLE_DOUBLE

#include <utility>
#include <string>

class double_double {
    double hi;
    double lo;

public:
    double_double();
    double_double(double number1, double number2 = 0.0, bool norm = true);
    double_double(const std::string& str);

    void normalize();

    double_double operator-() const;

    double_double operator+(const double_double& other) const;
    double_double operator-(const double_double& other) const;
    double_double operator*(const double_double& other) const;
    double_double operator/(const double_double& other) const;

    double_double& operator+=(const double_double& other);
    double_double& operator-=(const double_double& other);
    double_double& operator*=(const double_double& other);
    double_double& operator/=(const double_double& other);

    double_double& operator+=(double other);
    double_double& operator-=(double other);
    double_double& operator*=(double other);
    double_double& operator/=(double other);

    double get_double() const;
    std::pair<double, double> get_pair() const;
    double get_hi() const { return hi; }
    double get_lo() const { return lo; }

    bool operator==(const double_double& other) const;
    bool operator!=(const double_double& other) const;
    bool operator<(const double_double& other) const;
    bool operator>(const double_double& other) const;
    bool operator<=(const double_double& other) const;
    bool operator>=(const double_double& other) const;

    bool operator==(double other) const;
    bool operator!=(double other) const;
    bool operator<(double other) const;
    bool operator>(double other) const;
    bool operator<=(double other) const;
    bool operator>=(double other) const;

    bool is_nan() const;
    bool is_inf() const;
    bool is_finite() const;
    bool is_zero() const;

    friend std::ostream& operator<<(std::ostream& os, const double_double& dd);
    friend std::istream& operator>>(std::istream& is, double_double& dd);
};

double_double operator*(double left, const double_double& right);
double_double operator*(const double_double& left, double right);
double_double operator-(double left, const double_double& right);
double_double operator-(const double_double& left, double right);
double_double operator+(double left, const double_double& right);
double_double operator+(const double_double& left, double right);
double_double operator/(double left, const double_double& right);
double_double operator/(const double_double& left, double right);

bool operator==(double left, const double_double& right);
bool operator!=(double left, const double_double& right);
bool operator<(double left, const double_double& right);
bool operator>(double left, const double_double& right);
bool operator<=(double left, const double_double& right);
bool operator>=(double left, const double_double& right);

std::pair<double, double> two_sum(double a, double b);
std::pair<double, double> two_prod(double a, double b);

double_double abs(const double_double& x);

#endif