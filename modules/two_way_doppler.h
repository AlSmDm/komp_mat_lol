#ifndef TWO_WAY_DOPPLER_H
#define TWO_WAY_DOPPLER_H

#include "ramp_reader.h"
#include "EOP_getter.h"
#include "DSN_getter.h"
#include "vec.h"
#include "cubic_spline.h"
#include "fit_types.h"

double compute_two_way_doppler(const EOP_getter &eop,
                               const DSN_getter &dsn,
                               const cubic_spline<Vec> &mes_states,
                               const ramp_reader &ramp_reader,
                               double t3,
                               double Tc,
                               double ref_freq,
                               int rec_id,
                               int tr_id);

std::pair<double, Vec6> compute_two_way_doppler_with_deriv(
        const EOP_getter& eop,
        const DSN_getter& dsn,
        const cubic_spline<VariationalState>& aug_states,
        const ramp_reader& ramps,
        double t3,
        double Tc,
        double ref_freq,
        int rec_id,
        int tr_id);

void doppler_check();

double integrate_ramps(const ramp_reader &ramps,
                       double_double t1s, double_double t1e,
                       double W, int tr_id);

#endif