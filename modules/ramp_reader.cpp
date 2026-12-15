#include "ramp_reader.h"

#include <sstream>
#include <fstream>
#include <cmath>
#include <cinttypes>
#include <algorithm>

#include "light_time.h"

void ramp_reader::initialize(const std::string& filename) {
    std::ifstream in(filename);
    if (!in) throw std::runtime_error("Ramps: cannot open " + filename);

    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        char d;
        int dsn, n;
        if (!(ss >> d >> dsn >> n) || d != 'd') continue;

        auto& vec = ramps_by_dsn[dsn];
        vec.reserve(n);

        for (int k = 0; k < n; ++k) {
            if (!std::getline(in, line)) break;
            std::istringstream rs(line);

            std::string start1_str, start2_str, end1_str, end2_str;
            std::int64_t rate_int, rate_frac;
            std::int64_t freq1, freq2, freq3;
            int station_id_1, station_id_2;

            if (!(rs >> start1_str >> start2_str >> station_id_1
                     >> rate_int >> rate_frac
                     >> freq1 >> freq2 >> freq3
                     >> station_id_2 >> end1_str >> end2_str)) {
                continue;
            }

            vec.emplace_back(
                double_double(std::stod(start1_str), std::stod(start2_str)),
                double_double(std::stod(end1_str), std::stod(end2_str)),
                station_id_1,
                static_cast<double>(freq1) * 1.0e9 
                    + static_cast<double>(freq2 % 1000000000LL) 
                    + static_cast<double>(freq3) * 1.0e-9,
                static_cast<double>(rate_int) 
                    + static_cast<double>(rate_frac) * 1.0e-9
            );
        }

        std::sort(vec.begin(), vec.end(),
            [](const rampTuple& a, const rampTuple& b) {
                return std::get<0>(a) < std::get<0>(b);
            });
    }
    initialized = true;
}

rampTuple ramp_reader::get_ramp(int station_id, std::size_t i) const {
    if (!initialized) {
        throw std::runtime_error("ramp_reader: not initialized\n");
    }
    return ramps_by_dsn.at(station_id).at(i);
}

int ramp_reader::binary_search(int station_id, double_double x) const{
    const auto& ramps = ramps_by_dsn.at(station_id);
    int lo = 0, hi = ramps.size() - 1;
    while (lo <= hi) {
        int mid = lo + (hi - lo) / 2;
        const rampTuple& value = ramps.at(mid);
        if (std::get<0>(value) > x) {
            hi = mid - 1;
        } else if (std::get<1>(value) < x) {
            lo = mid + 1;
        } else {
            return mid;
        }
    }
    return -1;
}

std::pair<int,int> ramp_reader::find_ramps(int station_id, double_double s_tai, double_double e_tai) const {
    if (!initialized) {
        throw std::runtime_error("ramp_reader: not initialized\n");
    }
    
    auto it = ramps_by_dsn.find(station_id);
    if (it == ramps_by_dsn.end())
        throw std::runtime_error("ramp_reader: no ramps for station " + std::to_string(station_id));

    return { binary_search(station_id, s_tai),
             binary_search(station_id, e_tai) };
}

#include "constants.h"

double ramp_reader::frequency_at(int station_id, double_double x_tai) const {
    if (!initialized) {
        throw std::runtime_error("ramp_reader: not initialized\n");
    }
    const auto& ramps = ramps_by_dsn.at(station_id);
    int idx = binary_search(station_id, x_tai);
    if (idx < 0) {
        throw std::runtime_error("ramp_reader::frequency_at: no ramp for time");
    }
    auto [t_start, t_end, id, f0, rate] = ramps.at(idx);
    double dt_sec = (x_tai - t_start).get_double() * DAY;
    return f0 + rate * dt_sec;
}