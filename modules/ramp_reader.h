#ifndef RAMP_READER_H
#define RAMP_READER_H

#include <vector>
#include <array>
#include <string>
#include <tuple>
#include <utility>
#include <map>

#include "double_double.h"

typedef std::tuple<double_double, double_double, int, double, double> rampTuple;

class ramp_reader {
    std::map<int, std::vector<rampTuple>> ramps_by_dsn;
    bool initialized = false;
    int binary_search(int station_id, double_double x) const;
public:
    void initialize(const std::string& filename);
    rampTuple get_ramp(int station_id, std::size_t i) const;
    std::pair<int,int> find_ramps(int station_id, double_double s_tai, double_double e_tai) const;
    double frequency_at(int station_id, double_double x_tai) const;
};

#endif