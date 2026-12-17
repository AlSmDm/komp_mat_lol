#include "two_way_doppler.h"

extern "C" {
    #include "SpiceUsr.h"
}

#include <fstream>
#include <iomanip>
#include <sstream>
#include <iostream>

#include "constants.h"
#include "light_time.h"
#include "model.h"

double integrate_ramps(const ramp_reader& ramps, double_double t1s, double_double t1e, double W, int tr_id) {    
    auto [ind_start, ind_end] = ramps.find_ramps(tr_id, t1s, t1e);
    if (ind_start < 0 || ind_end < 0 || ind_end < ind_start) {
        throw std::runtime_error("compute_two_way_doppler: ramps not found for interval");
    }

    double integral = 0.0;
    double sum_W = 0.0;
    double e = 0.0;
    for (int i = ind_start; i <= ind_end; ++i) {
        auto [t_start, t_end, id, start_freq, ramp] = ramps.get_ramp(tr_id, i);
        
        if (i == ind_start) {
            start_freq = start_freq + ramp * ((-t_start + t1s) * DAY).get_double();
            t_start = t1s;
        }
        
        double Wi = ((t_end - t_start) * DAY).get_double();
        if (i == ind_end) Wi = W - sum_W;

        double freq = start_freq + ramp * Wi / 2.0;
        sum_W += Wi;
        double seg = freq * Wi;
        seg -= e;
        double s = integral + seg;
        e = (s - integral) - seg;
        integral = s;
    }
    
    if (std::abs(sum_W - W) > 1.0e-8) {
        std::ostringstream err_msg;
        err_msg << std::setprecision(15);
        err_msg << "Ramps don't cover interval: W = " << W << " s, sum_W =" << sum_W << " s";
        throw std::runtime_error(err_msg.str());
    }

    return integral;
}

double compute_two_way_doppler(const EOP_getter& eop,
                               const DSN_getter& dsn, 
                               const cubic_spline<Vec>& mes_states,
                               const ramp_reader& ramps, 
                               double t3,
                               double Tc,
                               double ref_freq,
                               int rec_id,
                               int tr_id)
{
    double t3e_et = t3 + Tc / 2.0;
    double t3s_et = t3 - Tc / 2.0;
    
    LightTimeResult end = solve_light_time(eop, dsn, mes_states, rec_id, tr_id, t3e_et);
    LightTimeResult start = solve_light_time(eop, dsn, mes_states, rec_id, tr_id, t3s_et);
    double t1s_et = start.t1;
    double t1e_et = end.t1;
    double round_trip_start = start.tau12 + start.tau23;
    double round_trip_end = end.tau12 + end.tau23;

    double W = Tc - (round_trip_end - round_trip_start);
    
    double_double t1s_tai = tt2tai(et2tt(t1s_et));
    double_double t1e_tai = tt2tai(et2tt(t1e_et));

    double result = (ref_freq - integrate_ramps(ramps, t1s_tai, t1e_tai, W, tr_id) / Tc) * M2;

    return result;
}

void doppler_check() {
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    EOP_getter eop;
    eop.initialize(EOP_FILE);

    DSN_getter dsn;
    dsn.initialize(STATIONS_FILE);

    ramp_reader ramps;
    ramps.initialize(RAMP_FILE);

    std::ifstream in("files/obs_4.txt");
    if (!in.is_open()) {
        throw std::runtime_error("doppler_check: cannot open files/obs_4.txt");
    }

    std::ofstream out("doppler comparison.txt");
    std::ofstream out_nsrp("doppler comparison no_srp.txt");
    if (!out.is_open() || !out_nsrp.is_open()) {
        throw std::runtime_error("doppler_check: cannot open output files");
    }
    out      << std::fixed << std::setprecision(9);
    out_nsrp << std::fixed << std::setprecision(9);

    Model model;
    const double h = 10.0;

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;

        std::istringstream ss(line);

        double t3_1, t3_2, comp_time;
        double ref_freq_int, ref_freq_frac;
        int data_type_id, recv_id, trans_id;
        double obs_int, obs_frac;
        int a, b, c, d, e, f;

        if (!(ss >> t3_1 >> t3_2 >> data_type_id >>
              comp_time >> ref_freq_int >> ref_freq_frac >>
              recv_id >> trans_id >> obs_int >> obs_frac >>
              a >> b >> c >> d >> e >> f)) {
            continue;
        }
        if (data_type_id != 12) continue;

        comp_time /= 100.0;

        double_double t3_tai(t3_1, t3_2);
        double t3_et = tt2et(dsn, eop, tai2tt(t3_tai), recv_id).get_double();

        double start_et = t3_et - 500.0;
        double end_et   = t3_et + 10.0;

        double ref_freq = 16777.216 * ref_freq_int + 0.001 * ref_freq_frac;
        double obs      = obs_int + obs_frac * 1e-9;

        model.set_srp_enabled(true);
        State mes0 = Model::referenceState(start_et);
        cubic_spline<Vec> mes_states =
            model.build_orbit_spline(mes0, start_et, end_et, h);
        double F2 = compute_two_way_doppler(eop, dsn, mes_states, ramps,
                                            t3_et, comp_time, ref_freq,
                                            recv_id, trans_id);
        out << F2 << " " << obs << " " << (F2 - obs) << '\n';

        model.set_srp_enabled(false);
        State mes0_n = Model::referenceState(start_et);
        cubic_spline<Vec> mes_states_n =
            model.build_orbit_spline(mes0_n, start_et, end_et, h);
        double F2_n = compute_two_way_doppler(eop, dsn, mes_states_n, ramps,
                                              t3_et, comp_time, ref_freq,
                                              recv_id, trans_id);
        out_nsrp << F2_n << " " << obs << " " << (F2_n - obs) << '\n';
    }

    kclear_c();
}

std::pair<double, Vec6>
compute_two_way_doppler_with_deriv(
        const EOP_getter& eop,
        const DSN_getter& dsn,
        const cubic_spline<VariationalState>& aug_states,
        const ramp_reader& ramps,
        double t3,
        double Tc,
        double ref_freq,
        int rec_id,
        int tr_id)
{
    double t3e_et = t3 + Tc / 2.0;
    double t3s_et = t3 - Tc / 2.0;

    LightTimeDeriv end = solve_light_time_deriv(
        eop, dsn, aug_states, rec_id, tr_id, t3e_et);
    LightTimeDeriv start = solve_light_time_deriv(
        eop, dsn, aug_states, rec_id, tr_id, t3s_et);

    double t1s_et = start.t1;
    double t1e_et = end.t1;

    double round_trip_start = start.tau12 + start.tau23;
    double round_trip_end   = end.tau12   + end.tau23;

    double W = Tc - (round_trip_end - round_trip_start);

    double_double t1s_tai = tt2tai(et2tt(t1s_et));
    double_double t1e_tai = tt2tai(et2tt(t1e_et));

    double I = integrate_ramps(ramps, t1s_tai, t1e_tai, W, tr_id);
    double F = (ref_freq - I / Tc) * M2;

    double f_e = ramps.frequency_at(tr_id, t1e_tai);
    double f_s = ramps.frequency_at(tr_id, t1s_tai);

    Vec6 dF{};
    for (int j = 0; j < 6; ++j) {
        double dI = f_e * end.dt1[j] - f_s * start.dt1[j];
        dF[j] = -M2 / Tc * dI;
    }

    return {F, dF};
}