#ifndef ORBIT_FITTER_H
#define ORBIT_FITTER_H

#include <array>
#include <vector>
#include <string>

#include "double_double.h"
#include "EOP_getter.h"
#include "DSN_getter.h"
#include "ramp_reader.h"

struct Observation {
    double t3_et;       // приём, ET (сек от J2000)
    double Tc;          // время счёта (сек)
    double ref_freq;    // опорная частота (Гц)
    int    rec_id;      // приёмная станция
    int    tr_id;       // передающая станция
    double y;           // наблюдённый доплер (Гц)
};

struct ObsSet {
    std::vector<Observation> items;
    double_double t_first_tai;    // TAI первого наблюдения (для t0)
};

struct FitResult {
    std::array<double, 6> beta;                 // финальные (x0,y0,z0,vx0,vy0,vz0)
    std::vector<double>   rms;                  // RMS на каждой итерации
    std::vector<std::array<double, 6>> deltas;  // δβ на каждой итерации
    std::vector<double>   final_residuals;      // невязки на финальном β
    int iterations = 0;
};

// Парсер файла наблюдений (obs_4.txt)
ObsSet read_observations(const std::string& filename,
                         const DSN_getter& dsn,
                         const EOP_getter& eop);

// Основной драйвер Гаусса-Ньютона.
//   beta0  — начальное приближение (x0,y0,z0,vx0,vy0,vz0) в момент t0_et,
//            в системе отсчёта, связанной с Меркурием (как Model::referenceState)
FitResult fit_orbit(const EOP_getter& eop,
                    const DSN_getter& dsn,
                    const ramp_reader& ramps,
                    const std::vector<Observation>& obs,
                    std::array<double, 6> beta0,
                    double t0_et,
                    double h_step = 60.0,
                    int    max_iter = 10);

// Отчёты: rms_log, residuals.txt, beta.txt с префиксом prefix
void dump_fit_report(const FitResult& r,
                     const std::vector<Observation>& obs,
                     const std::string& prefix);

void orbit_fitter();

#endif