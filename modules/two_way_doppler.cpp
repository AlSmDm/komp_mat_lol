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

std::pair<double, Vec<6>> compute_two_way_doppler(
        const EOP_getter& eop,
        const DSN_getter& dsn,
        const cubic_spline<State>& states,
        const ramp_reader& ramps,
        double_double t3,
        double Tc,
        double ref_freq,
        int rec_id,
        int tr_id)
{
    double_double t3e_et = t3 + Tc / 2.0;
    double_double t3s_et = t3 - Tc / 2.0;

    LightTimeResult end = solve_light_time(
        eop, dsn, states, rec_id, tr_id, t3e_et);
    LightTimeResult start = solve_light_time(
        eop, dsn, states, rec_id, tr_id, t3s_et);

    double_double t1s_et = start.t1;
    double_double t1e_et = end.t1;

    double_double round_trip_start = start.tau12 + start.tau23;
    double_double round_trip_end = end.tau12 + end.tau23;

    double_double W = Tc - (round_trip_end - round_trip_start);

    double_double t1s_tai = tt2tai(et2tt(t1s_et.get_double()));
    double_double t1e_tai = tt2tai(et2tt(t1e_et.get_double()));

    double I = integrate_ramps(ramps, t1s_tai, t1e_tai, W.get_double(), tr_id);
    double F = (ref_freq - I / Tc) * M2;

    double f_e = ramps.frequency_at(tr_id, t1e_tai);
    double f_s = ramps.frequency_at(tr_id, t1s_tai);

    Vec<6> dF = -M2 / Tc * (f_e * end.dt1 - f_s * start.dt1);

    return {F, dF};
}

std::vector<Observation> load_observations(const EOP_getter &eop,
                                           const DSN_getter &dsn)
{
    std::ifstream in("files/obs_4.txt");
    if (!in.is_open())
        throw std::runtime_error("load_observations: cannot open files/obs_4.txt");

    std::vector<Observation> v;
    std::string line;

    while (std::getline(in, line)) {
        if (line.empty())
            continue;

        std::istringstream ss(line);
        double t3_1, t3_2, comp_time;
        double ref_freq_int, ref_freq_frac;
        int data_type_id, recv_id, trans_id;
        double obs_int, obs_frac;
        int a, b, c, d, e, f;

        if (!(ss >> t3_1 >> t3_2 >> data_type_id >> comp_time >> ref_freq_int >> 
            ref_freq_frac >> recv_id >> trans_id >> obs_int >> obs_frac 
            >> a >> b >> c >> d >> e >> f)) {
            continue;
        }

        if (data_type_id != 12) {
            continue;
        }

        double_double t3_tai(t3_1, t3_2);
        double_double t3_et = tt2et(dsn, eop, tai2tt(t3_tai), recv_id);

        Observation o;
        o.t3_et = t3_et;
        o.Tc = comp_time / 1000.0;
        o.ref_freq = 16777.216 * ref_freq_int + 0.001 * ref_freq_frac;
        o.obs = obs_int + obs_frac * 1e-9;
        o.rec_id = recv_id;
        o.tr_id = trans_id;

        if (std::abs(o.obs) > 1.0e6) {
            std::cerr << "load_observations: outlier obs="
                      << o.obs << " at t3_et=" << o.t3_et.get_double() << "\n";
            continue;
        }

        v.push_back(o);
    }

    return v;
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

    std::vector<Observation> observations = load_observations(eop, dsn);

    if (observations.empty()) {
        throw std::runtime_error("doppler_check: no valid observations");
    }

    double_double min_et = observations.front().t3_et;
    double_double max_et = observations.front().t3_et;

    for (const auto& ob : observations) {
        if (ob.t3_et < min_et) {
            min_et = ob.t3_et;
        }
        if (ob.t3_et > max_et) {
            max_et = ob.t3_et;
        }
    }

    const double_double start_et = min_et - 500.0;
    const double_double end_et = max_et + 10.0;

    Model model;
    const double h = 10.0;

    State mes0 = Model::referenceState(start_et.get_double());

    std::cout << "Начало вычисления траектории MESSENGER" << std::endl;
    cubic_spline<State> mes_states = model.build_state_spline(mes0, start_et.get_double(), end_et.get_double(), h);
    std::cout << "Траектория MESSENGER вычислена. Начало вычисления допплеровского сдвига и запись результатов в файл..." << std::endl;

    std::ofstream out("./results/doppler_summary.csv");

    if (!out.is_open()) {
        throw std::runtime_error("doppler_check: cannot open doppler_summary.csv");
    }

    out << std::fixed << std::setprecision(9);

    out << "F2,obs,error\n";

    for (const auto& ob : observations) {

        auto [F2, dF] = compute_two_way_doppler(
            eop,
            dsn,
            mes_states,
            ramps,
            ob.t3_et,
            ob.Tc,
            ob.ref_freq,
            ob.rec_id,
            ob.tr_id
        );

        out << F2 << "," << ob.obs << "," << F2 - ob.obs << '\n';
    }

    out.close();
    std::cerr << "Вычисление допплеровского сдвига закончено.\n";

    kclear_c();
}