#include "EOP_getter.h"

#include <fstream>
#include <sstream>
#include <iostream>

void EOP_getter::initialize(const std::string& filename) {
    std::ifstream in(filename);
    if (!in.is_open()) {
        throw std::runtime_error("EOP_getter: cannot open " + filename + "\n");
    }

    std::vector<double> mjd;
    std::vector<std::array<double, 5>> values;

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;

        std::istringstream ss(line);
        double t, a, b, c, d, e;
        if (!(ss >> t >> a >> b >> c >> d >> e)) {
            std::cerr << "EOP_getter: bad line: " << line << "\n";
            continue;
        }

        mjd.push_back(t);
        values.push_back({a, b, c, d, e});
    }

    spline_ = cubic_spline<std::array<double, 5>>(mjd, values);
    spline_.build();
    initialized_ = true;
}

std::array<double, 5> EOP_getter::get(double_double mjd_query) const {
    if (!initialized_) {
        throw std::runtime_error("EOP_getter: not initialized\n");
    }
    return spline_.get(mjd_query);
}