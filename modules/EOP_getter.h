#ifndef EOP_GETTER
#define EOP_GETTER

#include "cubic_spline.h"
#include <array>
#include <string>

class EOP_getter {
private:
    cubic_spline<std::array<double, 5>> spline_;
    bool initialized_ = false;
public:
    EOP_getter() = default;
    void initialize(const std::string& filename);
    std::array<double, 5> get(double_double mjd_query) const;
};

#endif