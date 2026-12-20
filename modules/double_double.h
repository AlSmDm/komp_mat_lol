#ifndef DOUBLE_DOUBLE
#define DOUBLE_DOUBLE

#include <utility>
#include <string>

class double_double {
    double hi;
    double lo;
public:
    double_double();
    double_double(double number1, double number2=0.0, bool norm=true);
    double_double(const std::string& str);
    void normalize();
    double_double operator-() const;
    double_double operator+(const double_double& other) const;
    double_double operator-(const double_double& other) const;
    double_double operator*(const double_double& other) const;
    double_double operator/(const double_double& other) const;
    double_double& operator+=(const double_double& other);
    double_double& operator-=(const double_double& other);
    double get_double() const;
    std::pair<double, double> get_pair() const;
    bool operator==(const double_double& other) const;
    bool operator!=(const double_double& other) const;
    bool operator<(const double_double& other) const;
    bool operator>(const double_double& other) const;
    bool operator<=(const double_double& other) const;
    bool operator>=(const double_double& other) const;
};

double_double operator*(const double, const double_double& other);
double_double operator*(const double_double& left, const double right);
double_double operator+(const double, const double_double& other);
double_double operator+(const double_double& left, const double right);
std::pair<double, double> two_sum(double a, double b);
std::pair<double,double> two_prod(double a, double b);

#endif