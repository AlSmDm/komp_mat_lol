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
    //std::cerr << "ind_start = " << ind_start << ", ind_end = " << ind_end << std::endl;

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
        std::cerr << "ind = " << i << ", freq = " << freq << ", Wi = " << Wi << ", ramp = " << ramp << ", start_freq = " << start_freq;
    }
    
    if (std::abs(sum_W - W) > 1.0e-8) {
        std::ostringstream err_msg;
        err_msg << std::setprecision(15);
        err_msg << "Ramps don't cover interval: W = " << W << " s, sum_W =" << sum_W << " s";
        throw std::runtime_error(err_msg.str());
    }

    std::cerr << "integral = " << integral << ", sum_W = " << sum_W << ", W = " << W << std::endl;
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
    double W = Tc - ((t3e_et - t1e_et) - (t3s_et - t1s_et));
    
    double_double t1s_tai = tt2tai(et2tt(t1s_et));
    double_double t1e_tai = tt2tai(et2tt(t1e_et));

    double result = (ref_freq - integrate_ramps(ramps, t1s_tai, t1e_tai, W, tr_id) / Tc) * M2;

    std::cerr << "ref_freq = " << ref_freq << ", result = " << result << std::endl;
    std::cerr << "t1s_tai = " << t1s_tai.get_double() << ", t1e_tai = " << t1e_tai.get_double() << std::endl;
    std::cerr << "t1s_et = " << t1s_et << ", t1e_et = " << t1e_et << std::endl;
    std::cerr << "recv_id = " << rec_id << ", tr_id = " << tr_id << std::endl << std::endl;

    return result;
}

void doppler_check() {
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    std::cerr << std::fixed << std::setprecision(6);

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
    if (!out.is_open()) {
        throw std::runtime_error("doppler_check: cannot open doppler comparison.txt");
    }

    Model model;
    const double h = 60.0;
    double_double start_tai(2455643.0, -0.20480902777777774);
    start_tai = start_tai - 500 / DAY;
    double start_et = jd2et(tai2tt(start_tai)).get_double();

    double_double end_tai(2455644.0, 0.18405671296296292);
    end_tai = end_tai + 200 / DAY;
    double end_et = jd2et(tai2tt(end_tai)).get_double();

    State mes0 = Model::referenceState(start_et);
    cubic_spline<Vec> mes_states = model.build_orbit_spline(mes0, start_et, end_et, h);
    int count = 0;

    std::string line;
    while (std::getline(in, line) && count < 10) {
        count++;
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
            a >> b >> c >> d >> e >> f
        )) {
            continue;
        }

        if (data_type_id != 12) { continue; }

        double_double t3_tai(t3_1, t3_2);
        double t3_et = tt2et(dsn, eop, tai2tt(t3_tai), recv_id).get_double();
        comp_time /= 1000;
        double ref_freq = 16777.216 * ref_freq_int + 0.001 * ref_freq_frac;
        double obs = obs_int + obs_frac * 1e-9;

        double F2 = compute_two_way_doppler(eop, dsn, mes_states, ramps, 
                                            t3_et, comp_time, ref_freq,
                                            recv_id, trans_id);

        // std::cerr << std::fixed << std::setprecision(15);
        std::cerr << "F2 = " << F2 << ", obs = " << obs << ", F2 - obs = " << F2 - obs << std::endl << std::endl;
    }

    kclear_c();
}