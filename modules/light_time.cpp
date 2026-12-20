#include "light_time.h"

extern "C" {
    #include "sofa.h"
    #include "sofam.h"
    #include "SpiceUsr.h"
}

#include <algorithm>
#include <vector>
#include <stdexcept>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>

#include "model.h"

double_double et2jd(double_double et) {
    return et / DAY + J2000;
}

double_double jd2et(double_double jd) {
    return (jd - J2000) * DAY;
}

double_double jd2mjd(double_double jd) {
    return jd - 2400000.5;
}

double_double et2tt(double_double et) {
    double state[6], lt_tt;

    spkez_c(
        1000000001,
        et.get_double(),
        "J2000",
        "NONE",
        1000000000,
        state,
        &lt_tt
    );

    double_double tdb = et2jd(et);

    return tdb + state[0] / DAY;
}

double_double tt2et(const DSN_getter& dsn, const EOP_getter& eop, double_double tt, int station_id) {
    State dsn_state_ter = dsn.get_state(station_id);
    dsn_state_ter.p += (tt - STATION_JD).get_double() * dsn_state_ter.v;
    double elong = std::atan2(dsn_state_ter.p[1], dsn_state_ter.p[0]);
    double u = std::sqrt(std::pow(dsn_state_ter.p[0], 2) + std::pow(dsn_state_ter.p[1], 2));
    double v = dsn_state_ter.p[2];
    
    double_double tai = tt2tai(tt);
    double mjd = jd2mjd(tai).get_double();
    auto [pmx, pmy, dif_tai_ut1, dx, dy] = eop.get(mjd);
    double_double ut = tai - dif_tai_ut1 * MS_TO_DAYS;

    auto [tt1, tt2] = tt.get_pair();
    double dtr = iauDtdb(tt1, tt2, std::fmod(ut.get_double() + 0.5, 1.0), elong, u, v);
    return jd2et(tt) + dtr;
}

double_double tt2tai(double_double tt) {
    auto [tt1, tt2] = tt.get_pair();
    double tai1, tai2;
    iauTttai(tt1, tt2, &tai1, &tai2);
    return {tai1, tai2};
}

double_double tai2tt(double_double tai) {
    auto [tai1, tai2] = tai.get_pair();
    double tt1, tt2;
    iauTaitt(tai1, tai2, &tt1, &tt2);
    return {tt1, tt2};
}

Vec<3> get_dsn_ssb_pos(const EOP_getter& eop, const DSN_getter& dsn, double_double et, int station_id) {
    double_double tt = et2tt(et);
    double_double tai = tt2tai(tt);
    
    double CIP_x, CIP_y;
    auto [tt1, tt2] = tt.get_pair();
    iauXy06(tt1, tt2, &CIP_x, &CIP_y);
    
    double mjd = jd2mjd(tai).get_double();
    auto [pmx, pmy, dif_tai_ut1, dx, dy] = eop.get(mjd);
    CIP_x += dx * DMAS2R;
    CIP_y += dy * DMAS2R;
    pmx *= DMAS2R;
    pmy *= DMAS2R;
    double_double ut = tai - dif_tai_ut1 * MS_TO_DAYS;
    auto [ut1, ut2] = ut.get_pair();

    double C2T[3][3];
    iauC2txy(tt1, tt2, ut1, ut2, CIP_x, CIP_y, pmx, pmy, C2T);

    State dsn_state_ter = dsn.get_state(station_id);
    double_double tdb = et2jd(et);
    dsn_state_ter.p += (tdb - STATION_JD).get_double() * dsn_state_ter.v;
    double dsn_state_arr[3] = {dsn_state_ter.p[0],
                               dsn_state_ter.p[1],
                               dsn_state_ter.p[2]};

    double dsn_state_cel[3] = {0.0, 0.0, 0.0};
    iauTrxp(C2T, dsn_state_arr, dsn_state_cel);

    double state_tt[6];
    double lt_tt;
    spkezr_c("EARTH",
             et.get_double(),
             "J2000",
             "NONE",
             "SOLAR SYSTEM BARYCENTER",
             state_tt,
             &lt_tt);

    return {dsn_state_cel[0] + state_tt[0],
            dsn_state_cel[1] + state_tt[1],
            dsn_state_cel[2] + state_tt[2]};
}

LightTimeResult solve_light_time(const EOP_getter& eop,
                           const DSN_getter& dsn,
                           const cubic_spline<State>& mes_states,
                           int reciever_id,
                           int transmitter_id,
                           double_double t3,
                           double_double tol,
                           int max_iter)
{
    Vec<3> dsn_pos3 = get_dsn_ssb_pos(eop, dsn, t3, reciever_id);
    auto states3 = Model::get_state(t3.get_double());
    
    double_double tau23 = 0.0;
    int downlink_iter = 0;
    for (; downlink_iter < max_iter; ++downlink_iter) {
        double_double t2 = t3 - tau23;
        auto states2 = Model::get_state(t2.get_double());
        Vec<3> mes_pos = mes_states.get(t2.get_double()).p + states2[MERCURY].p;
        double_double tau23_new = (mes_pos - dsn_pos3).norm() / C;
        
        for (std::size_t i = 0; i < body_masses.size(); ++i) {
            double gm = body_masses[i].gm;
            if (gm == 0.0) continue;

            Vec<3> r3 = dsn_pos3 - states3[i].p;
            Vec<3> r2 = mes_pos - states2[i].p;
            Vec<3> r23 = r3 - r2;
            
            double term = (i == 0) ? (2.0 * gm / (C * C)) : 0.0;
            double_double rel = (2.0 * gm / (C * C * C)) * std::log(
                (r3.norm() + r2.norm() + r23.norm() + term) /
                (r2.norm() + r3.norm() - r23.norm() + term)
            );
            tau23_new += rel;
        }
        
        if (abs(tau23_new - tau23) < tol) {
            tau23 = tau23_new;
            break;
        }
        tau23 = tau23_new;
    }

    double_double t2 = t3 - tau23;
    auto states2 = Model::get_state(t2.get_double());
    Vec<3> mes_pos2 = mes_states.get(t2.get_double()).p + states2[MERCURY].p;

    double_double tau12 = 0.0;
    int uplink_iter = 0;
    for (; uplink_iter < max_iter; ++uplink_iter) {
        double_double t1 = t2 - tau12;
        auto states1 = Model::get_state(t1.get_double());
        Vec<3> dsn_pos1 = get_dsn_ssb_pos(eop, dsn, t1, transmitter_id);
        double_double tau12_new = (mes_pos2 - dsn_pos1).norm() / C;
        
        for (std::size_t i = 0; i < body_masses.size(); ++i) {
            double gm = body_masses[i].gm;
            if (gm == 0.0) continue;

            Vec<3> r2 = mes_pos2 - states2[i].p;
            Vec<3> r1 = dsn_pos1 - states1[i].p;
            Vec<3> r12 = r2 - r1;
            
            double term = (i == 0) ? (2.0 * gm / (C * C)) : 0.0;
            double_double rel = (2.0 * gm / (C * C * C)) * std::log(
                (r2.norm() + r1.norm() + r12.norm() + term) /
                (r1.norm() + r2.norm() - r12.norm() + term)
            );
            tau12_new += rel;
        }
        
        if (abs(tau12_new - tau12) < tol) {
            tau12 = tau12_new;
            break;
        }
        tau12 = tau12_new;
    }

    double_double t1 = t2 - tau12;

    Vec<3> v2 = mes_states.get(t2.get_double()).v + states2[MERCURY].v;

    Vec<3> n23 = mes_pos2 - dsn_pos3;
    n23 = n23 / n23.norm();
    
    Vec<3> dsn_pos1 = get_dsn_ssb_pos(eop, dsn, t1, transmitter_id);
    
    State st = dsn.get_state(transmitter_id);
    Vec<3> v1 = { st.v[0] / DAY, st.v[1] / DAY, st.v[2] / DAY };

    Vec<3> n12 = mes_pos2 - dsn_pos1;
    n12 = n12 / n12.norm();

    double denom23 = C + n23.dot(v2);
    double denom12 = C - n12.dot(v1);

    State node2 = mes_states.get(t2.get_double());

    LightTimeResult result = {};
    result.t1 = t1;
    result.tau12 = tau12;
    result.t2 = t2;
    result.tau23 = tau23;
    result.t3 = t3;
    result.uplink_iter = uplink_iter + 1;
    result.downlink_iter = downlink_iter + 1;

    for (int j = 0; j < 6; ++j) {
        Vec<3> phi_p{
            node2.phi(0, j),
            node2.phi(1, j),
            node2.phi(2, j)
        };

        result.dtau23[j] = n23.dot(phi_p) / denom23;
        result.dt2[j] = -result.dtau23[j];

        double num12 = n12.dot(phi_p) - n12.dot(v2 - v1) * result.dtau23[j];
        result.dtau12[j] = num12 / denom12;
        result.dt1 = result.dt2 - result.dtau12;
    }

    return result;
}

std::vector<std::pair<double_double, int>> load_lt_t3() {
    std::ifstream in("files/lt_4.txt");
    
    std::vector<std::pair<double_double, int>> lt_t3 = {};

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }

        std::istringstream ss(line);
        std::string t3_str;
        double a, b, c;
        int station_id;
        if (!(ss >> t3_str >> a >> b >> c >> station_id)) {
            std::cerr << "light_time_check: bad line: " << line << "\n";
            continue;
        }

        double_double t3_jdb = double_double(t3_str);

        lt_t3.emplace_back(t3_jdb, station_id);
    }

    return lt_t3;
}

void light_time_check() {
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    EOP_getter eop;
    eop.initialize(EOP_FILE);

    DSN_getter dsn;
    dsn.initialize(STATIONS_FILE);

    const double h = 60.0;
    Model model;

    std::vector<std::pair<double_double, int>> lt_t3 = load_lt_t3();
    
    double_double min_jdb = lt_t3.front().first;
    double_double max_jdb = lt_t3.front().first;
    for (const auto [t3_jdb, id] : lt_t3) {
        if (min_jdb > t3_jdb) {
            min_jdb = t3_jdb;
        }
        if (max_jdb < t3_jdb) {
            max_jdb = t3_jdb;
        }
    }

    double et_start = (jd2et(min_jdb) - 500.0).get_double();
    double et_end = (jd2et(max_jdb) + 500.0).get_double();
    State mes0 = Model::referenceState(et_start);

    std::cout << "Вычисление траектории MESSENGER для вычисления Light-Time" << std::endl;
    cubic_spline<State> mes_states = model.build_state_spline(mes0, et_start, et_end, h);
    std::cout << "Вычисление траектории окончено. Вычисление Light-Time и запись в файл..." << std::endl;

    {
        std::ofstream csv("./results/light_time_summary.csv");
        if (!csv.is_open()) {
           throw std::runtime_error("light_time_check: cannot open light_time_summary.csv");
        }

        csv << std::fixed << std::setprecision(15);
        csv << "t3_jdb,tau23,tau12,station_id\n";

        for (std::size_t i = 0; i < lt_t3.size(); ++i) {
            auto [t3_jdb, station_id] = lt_t3[i];
            double_double t3 = jd2et(t3_jdb);

            auto result = solve_light_time(eop, dsn, mes_states, station_id, station_id, t3);

            csv << t3_jdb.get_double() << ","
                << result.tau23.get_double() << ","
                << result.tau12.get_double() << ","
                << station_id << "\n";
        }
    }

    std::cout << "Запись Light-Time окончена" << std::endl;
    kclear_c();
}