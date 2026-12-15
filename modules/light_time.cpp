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

double_double et2tt(double et) {
    double state[6], lt_tt;

    spkez_c(
        1000000001,
        et,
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
    double elong = std::atan2(dsn_state_ter.p.y, dsn_state_ter.p.x);
    double u = std::sqrt(std::pow(dsn_state_ter.p.x, 2) + std::pow(dsn_state_ter.p.y, 2));
    double v = dsn_state_ter.p.z;
    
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

Vec get_dsn_ssb_pos(const EOP_getter& eop, const DSN_getter& dsn, double et, int station_id) {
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
    double dsn_state_arr[3] = {dsn_state_ter.p.x,
                               dsn_state_ter.p.y,
                               dsn_state_ter.p.z};

    double dsn_state_cel[3] = {0.0, 0.0, 0.0};
    iauTrxp(C2T, dsn_state_arr, dsn_state_cel);

    double state_tt[6];
    double lt_tt;
    spkezr_c("EARTH",
             et,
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
                           const cubic_spline<Vec>& mes_states,
                           int reciever_id,
                           int transmitter_id,
                           double t3,
                           double tol,
                           int max_iter)
{
    Vec dsn_pos3 = get_dsn_ssb_pos(eop, dsn, t3, reciever_id);
    auto states3 = Model::get_state(t3);
    
    double tau23 = 0.0;
    int downlink_iter = 0;
    for (; downlink_iter < max_iter; ++downlink_iter) {
        double t2 = t3 - tau23;
        auto states2 = Model::get_state(t2);
        Vec mes_pos = mes_states.get(t2) + states2[MERCURY].p;
        double tau23_new = (mes_pos - dsn_pos3).norm() / C;
        
        for (std::size_t i = 0; i < body_masses.size(); ++i) {
            double gm = body_masses[i].gm;
            if (gm == 0.0) continue;

            Vec r3 = dsn_pos3 - states3[i].p;
            Vec r2 = mes_pos - states2[i].p;
            Vec r23 = r3 - r2;
            
            double term = (i == 0) ? (2.0 * gm / (C * C)) : 0.0;
            double rel = (2.0 * gm / (C * C * C)) * std::log(
                (r3.norm() + r2.norm() + r23.norm() + term) /
                (r2.norm() + r3.norm() - r23.norm() + term)
            );
            tau23_new += rel;
        }
        
        if (std::abs(tau23_new - tau23) < tol) {
            tau23 = tau23_new;
            break;
        }
        tau23 = tau23_new;
    }

    double t2 = t3 - tau23;
    auto states2 = Model::get_state(t2);
    Vec mes_pos2 = mes_states.get(t2) + states2[MERCURY].p;

    double tau12 = tau23;
    int uplink_iter = 0;
    for (; uplink_iter < max_iter; ++uplink_iter) {
        double t1 = t2 - tau12;
        auto states1 = Model::get_state(t1);
        Vec dsn_pos1 = get_dsn_ssb_pos(eop, dsn, t1, transmitter_id);
        double tau12_new = (mes_pos2 - dsn_pos1).norm() / C;
        
        for (std::size_t i = 0; i < body_masses.size(); ++i) {
            double gm = body_masses[i].gm;
            if (gm == 0.0) continue;

            Vec r2 = mes_pos2 - states2[i].p;
            Vec r1 = dsn_pos1 - states1[i].p;
            Vec r12 = r2 - r1;
            
            double term = (i == 0) ? (2.0 * gm / (C * C)) : 0.0;
            double rel = (2.0 * gm / (C * C * C)) * std::log(
                (r2.norm() + r1.norm() + r12.norm() + term) /
                (r1.norm() + r2.norm() - r12.norm() + term)
            );
            tau12_new += rel;
        }
        
        if (std::abs(tau12_new - tau12) < tol) {
            tau12 = tau12_new;
            break;
        }
        tau12 = tau12_new;
    }

    double t1 = t2 - tau12;
    return {t1, tau12, t2, tau23, t3, uplink_iter + 1, downlink_iter + 1};
}

namespace {

inline Vec mat3_vec(const Mat3& M, const Vec& v) {
    return {
        M[0][0]*v.x + M[0][1]*v.y + M[0][2]*v.z,
        M[1][0]*v.x + M[1][1]*v.y + M[1][2]*v.z,
        M[2][0]*v.x + M[2][1]*v.y + M[2][2]*v.z
    };
}

inline Vec3 phi_p_col(const Mat6& phi, int j) {
    return {phi[0][j], phi[1][j], phi[2][j]};
}

} // namespace

LightTimeDeriv solve_light_time_deriv(
        const EOP_getter& eop,
        const DSN_getter& dsn,
        const cubic_spline<VariationalState>& aug_states,
        int receiver_id,
        int transmitter_id,
        double t3,
        double tol,
        int max_iter)
{
    LightTimeDeriv res;
    res.t3 = t3;

    // ---------- DOWNLINK ----------
    Vec dsn_pos3 = get_dsn_ssb_pos(eop, dsn, t3, receiver_id);
    auto states3 = Model::get_state(t3);

    double tau23 = 0.0;
    int dl_iter = 0;

    for (; dl_iter < max_iter; ++dl_iter) {
        double t2 = t3 - tau23;
        auto node2 = aug_states.get(t2);
        auto states2 = Model::get_state(t2);
        Vec mes_pos = node2.s.p + states2[MERCURY].p;

        double tau23_new = (mes_pos - dsn_pos3).norm() / C;

        for (std::size_t i = 0; i < body_masses.size(); ++i) {
            double gm = body_masses[i].gm;
            if (gm == 0.0) continue;
            Vec r3 = dsn_pos3 - states3[i].p;
            Vec r2 = mes_pos - states2[i].p;
            Vec r23 = r3 - r2;
            double term = (i == 0) ? (2.0 * gm / (C * C)) : 0.0;
            double rel = (2.0 * gm / (C * C * C)) * std::log(
                (r3.norm() + r2.norm() + r23.norm() + term) /
                (r2.norm() + r3.norm() - r23.norm() + term));
            tau23_new += rel;
        }

        if (std::abs(tau23_new - tau23) < tol) {
            tau23 = tau23_new;
            break;
        }
        tau23 = tau23_new;
    }

    double t2 = t3 - tau23;
    auto node2 = aug_states.get(t2);
    auto states2 = Model::get_state(t2);
    Vec mes_pos2 = node2.s.p + states2[MERCURY].p;
    Vec v2 = node2.s.v;                  // KA velocity at t2

    // n23 = (r_KA - r_station) / |...|
    Vec n23 = (mes_pos2 - dsn_pos3);
    n23 = n23 / n23.norm();

    // ---------- UPLINK ----------
    double tau12 = tau23;
    int ul_iter = 0;

    for (; ul_iter < max_iter; ++ul_iter) {
        double t1 = t2 - tau12;
        auto states1 = Model::get_state(t1);
        Vec dsn_pos1 = get_dsn_ssb_pos(eop, dsn, t1, transmitter_id);
        double tau12_new = (mes_pos2 - dsn_pos1).norm() / C;

        for (std::size_t i = 0; i < body_masses.size(); ++i) {
            double gm = body_masses[i].gm;
            if (gm == 0.0) continue;
            Vec r2 = mes_pos2 - states2[i].p;
            Vec r1 = dsn_pos1 - states1[i].p;
            Vec r12 = r2 - r1;
            double term = (i == 0) ? (2.0 * gm / (C * C)) : 0.0;
            double rel = (2.0 * gm / (C * C * C)) * std::log(
                (r2.norm() + r1.norm() + r12.norm() + term) /
                (r1.norm() + r2.norm() - r12.norm() + term));
            tau12_new += rel;
        }

        if (std::abs(tau12_new - tau12) < tol) {
            tau12 = tau12_new;
            break;
        }
        tau12 = tau12_new;
    }

    double t1 = t2 - tau12;

    // ---------- DERIVATIVES wrt beta ----------
    // t2 = t3 - tau23, t3 fixed => dt2_j = -dtau23_j
    // tau23 = |r_KA(t2) - r_dsn3| / c + rel
    // dtau23_j = n23 . (dr_KA/dbeta_j + v2 * dt2_j) / c + rel_deriv
    // In Newtonian approximation:
    //   dtau23_j = n23 . Phi_p_j / (c + n23 . v2)
    //
    // Let's write it in a clean form:
    //   dtau23_j = (n23 . Phi_p_j) / (c + n23 . v2)

    Vec dsn_pos1 = get_dsn_ssb_pos(eop, dsn, t1, transmitter_id);
    auto states1 = Model::get_state(t1);
    Vec v1 = states1[0].v;  // approximate: use Sun velocity? better use dsn_state_ter.v
    // Actually station velocity: use DSN_getter::get_state
    {
        State st = dsn.get_state(transmitter_id);
        // st.v is in km/day (from the code: vx / 1000 / 365.25)
        v1 = {st.v.x / DAY, st.v.y / DAY, st.v.z / DAY};
    }

    Vec n12 = (mes_pos2 - dsn_pos1);
    n12 = n12 / n12.norm();

    double denom23 = C + n23.dot(v2);
    double denom12 = C - n12.dot(v1);

    for (int j = 0; j < 6; ++j) {
        Vec3 phi_p = phi_p_col(node2.phi, j);
        Vec phi_p_v = to_vec(phi_p);

        double dtau23_j = n23.dot(phi_p_v) / denom23;
        res.dtau23[j] = dtau23_j;
        res.dt2[j] = -dtau23_j;

        double num12 = n12.dot(phi_p_v)
                     - n12.dot(v2 - v1) * dtau23_j;
        double dtau12_j = num12 / denom12;

        res.dtau12[j] = dtau12_j;
        res.dt1[j] = res.dt2[j] - dtau12_j;
    }

    res.t1 = t1;
    res.tau12 = tau12;
    res.t2 = t2;
    res.tau23 = tau23;
    res.t3 = t3;
    res.uplink_iter = ul_iter + 1;
    res.downlink_iter = dl_iter + 1;

    return res;
}

void light_time_check() {
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    EOP_getter eop;
    eop.initialize(EOP_FILE);

    DSN_getter dsn;
    dsn.initialize(STATIONS_FILE);

    std::ifstream in("files/lt_4.txt");
    if (!in.is_open()) {
        throw std::runtime_error("light_time_check: cannot open files/lt_4.txt");
    }

    std::ofstream out("light time comparison.txt");
    if (!out.is_open()) {
        throw std::runtime_error("light_time_check: cannot open light time comparison.txt");
    }

    const double h = 60.0;
    Model model;

    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;

        std::istringstream ss(line);
        std::string t3_str;
        double a, b, c;
        int station_id;
        if (!(ss >> t3_str >> a >> b >> c >> station_id)) {
            std::cerr << "light_time_check: bad line: " << line << "\n";
            continue;
        }

        double_double t3_jdb = double_double(t3_str);
        double_double t3 = jd2et(t3_jdb);
        double et_start = (t3 - 500.0).get_double();
        double et_end = t3.get_double();
        State mes0 = Model::referenceState(et_start);
        cubic_spline<Vec> mes_states = model.build_orbit_spline(mes0, et_start, et_end, h);
        
        auto result = solve_light_time(eop, dsn, mes_states, station_id, station_id, t3.get_double());
        out << std::fixed << std::setprecision(15);
        out << t3_jdb.get_double() << " " << result.tau23 << " " << result.tau12 << " " << station_id << '\n';
    }

    kclear_c();
}