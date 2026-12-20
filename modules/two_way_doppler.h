#ifndef TWO_WAY_DOPPLER_H
#define TWO_WAY_DOPPLER_H

#include "ramp_reader.h"
#include "EOP_getter.h"
#include "DSN_getter.h"
#include "vec.h"
#include "cubic_spline.h"

#include <vector>

struct Observation {
    double_double t3_et;
    double Tc;
    double ref_freq;
    double obs;
    int rec_id;
    int tr_id;
};

std::vector<Observation> load_observations(const EOP_getter &eop,
                                           const DSN_getter &dsn);

double integrate_ramps(const ramp_reader &ramps,
                       double_double t1s, double_double t1e,
                       double W, int tr_id);

std::pair<double, Vec<6>> compute_two_way_doppler(const EOP_getter &eop,
                               const DSN_getter &dsn,
                               const cubic_spline<State> &mes_states,
                               const ramp_reader &ramp_reader,
                               double_double t3,
                               double Tc,
                               double ref_freq,
                               int rec_id,
                               int tr_id);

void doppler_check();

#endif