#include "model.h"

extern "C" {
    #include "SpiceUsr.h"
    #include "sofa.h"
    #include "sofam.h"
}

#include <iomanip>
#include <iostream>
#include <fstream>
#include <cmath>


Model::Model() {
    grav = shGravCreate(160, body_masses[1].gm / AU / AU / AU * DAY * DAY,
                        RADIUS_MERCURY);
    shGravLoadCoefficients(grav, HARMONICS_FILE.c_str());
    shGravSetCoefficientC(grav, 0, 0, 0.0);
    shGravSetCoefficientS(grav, 0, 0, 0.0);
}

State Model::spice_state(const char* target, const char* observer, double_double et) {
    const double t = et.get_double();
    const double dt = (et - t).get_double();
    double state[6], lt;
    spkezr_c(target, t, "J2000", "NONE", observer, state, &lt);
    for (int k = 0; k < 3; ++k)
        state[k] = std::fma(state[k + 3], dt, state[k]);

    return {{state[0], state[1], state[2]},
            {state[3], state[4], state[5]},
            {}};
}

std::array<State, body_masses.size()> Model::get_state(double_double et) {
    std::array<State, body_masses.size()> states{};
    for (std::size_t i = 0; i < body_masses.size(); ++i)
        states[i] = spice_state(body_masses[i].name, "SOLAR SYSTEM BARYCENTER", et);
    return states;
}

State Model::referenceState(double_double et) {
    return spice_state("MESSENGER", "MERCURY", et);
}

std::pair<Vec<3>, Mat<3, 3>>
Model::comp_sun_pressure(Vec<3> pos, double_double et) {
    std::array<State, body_masses.size()> states = get_state(et);

    Vec<3> a = {0.0, 0.0, 0.0};
    Mat<3, 3> phi = {};

    Vec<3> from_sun = pos - states[0].p;
    double d_sun = from_sun.norm();
    Vec<3> to_sun_unit = -from_sun / d_sun;
    Vec<3> to_merc = states[1].p - pos;

    double proj = to_merc.dot(to_sun_unit);
    Vec<3> perp_vec = to_merc - proj * to_sun_unit;
    double perp_dist = perp_vec.norm();

    if (proj > 0.0 && proj < d_sun && perp_dist < RADIUS_MERCURY) {
        return {a, phi};
    }

    double inv_r3 = 1.0 / (d_sun * d_sun * d_sun);
    double K = P0 * CR * AU * AU / 1000 * MESSENGER_AREA / MESSENGER_MASS;
    a = K * (inv_r3 * from_sun);

    Vec<3> n = -to_sun_unit;
    for (std::size_t j = 0; j < 3; ++j) {
       for (std::size_t k = 0; k < 3; ++k) {
            const double delta = (j == k) ? 1.0 : 0.0;
            phi(j, k) = K * inv_r3 * (delta - 3.0 * n[j] * n[k]);
        }
    }

    return {a, phi};
}

Vec<3> Model::comp_merc_acc_mods(Vec<3> pos, double et) {
    double d = et / DAY;
    double T = d / 36525.0;

    double M1 = (174.791086 + 4.092335 * d) * DD2R;
    double M2 = (349.582171 + 8.184670 * d) * DD2R;
    double M3 = (164.373257 + 12.277005 * d) * DD2R;
    double M4 = (339.164343 + 16.369340 * d) * DD2R;
    double M5 = (153.955429 + 20.461675 * d) * DD2R;

    double a0 = (281.0097 - 0.0328 * T) * DD2R;
    double b0 = (61.4143 - 0.0049 * T) * DD2R;
    double W = 329.5469 + 6.1385025 * d
        + 0.00993822 * std::sin(M1)
        - 0.00104581 * std::sin(M2)
        - 0.00010280 * std::sin(M3)
        - 0.00002364 * std::sin(M4)
        - 0.00000532 * std::sin(M5);
    W *= DD2R;

    double M2C[3][3];
    iauIr(M2C);
    iauRz(-W, M2C);
    iauRx(-90.0 * DD2R + b0, M2C);
    iauRz(-90.0 * DD2R - a0, M2C);

    Vec<3> AU_pos = pos / AU;
    double pos_arr[3] = {AU_pos[0], AU_pos[1], AU_pos[2]};
    double merc_pos[3] = {0.0, 0.0, 0.0};
    iauTrxp(M2C, pos_arr, merc_pos);

    double acc[3] = {0.0, 0.0, 0.0};
    shGravCalculate(grav, merc_pos[0], merc_pos[1], merc_pos[2], acc);
    double modifications[3] = {0.0, 0.0, 0.0};
    iauRxp(M2C, acc, modifications);

    Vec<3> result = {modifications[0], modifications[1], modifications[2]};
    result = result * AU / DAY / DAY;

    return result;
}

std::pair<Vec<3>, Mat<3, 3>>
Model::eih(Vec<3> pos, Vec<3> vel, int index,
           const std::array<State, body_masses.size()>& states)
{
    const int N = body_masses.size();

    Vec<3> first_part{0.0, 0.0, 0.0};
    double PhiA = 0.0;
    Mat<3, 3> A = {};

    std::array<Vec<3>, N> a_Newton{};
    std::array<Vec<3>, N> dAB{};
    std::array<double, N> rAB{};

    for (int i = 0; i < N; ++i) {
        if (i == index) continue;

        dAB[i] = states[i].p - pos;
        rAB[i] = dAB[i].norm();

        const double gm_r3 = body_masses[i].gm
            / (rAB[i] * rAB[i] * rAB[i]);

        a_Newton[i] = gm_r3 * dAB[i];

        PhiA += body_masses[i].gm / rAB[i];

        first_part += a_Newton[i];

        const Vec<3> n = dAB[i] / rAB[i];

        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                const double delta = (j == k) ? 1.0 : 0.0;

                A(j, k) += gm_r3 * (delta - 3.0 * n[j] * n[k]);
            }
        }
    }

    std::array<Vec<3>, N> a_body{};

    Vec<3> second_part{0.0, 0.0, 0.0};

    for (int i = 0; i < N; ++i) {
        if (i == index) continue;

        double PhiB = 0.0;

        for (int j = 0; j < N; ++j) {
            if (i == j) continue;

            Vec<3> d = states[j].p - states[i].p;
            double r = d.norm();

            PhiB += body_masses[j].gm / r;

            a_body[i] += d * (body_masses[j].gm / (r * r * r));
        }

        Vec<3> nAB = dAB[i] / rAB[i];
        double nv = nAB.dot(states[i].v);

        double part =
            vel.dot(vel)
            + 2.0 * states[i].v.dot(states[i].v)
            - 4.0 * vel.dot(states[i].v)
            - 1.5 * nv * nv
            - 4.0 * PhiA
            - PhiB
            + 0.5 * dAB[i].dot(a_body[i]);

        second_part += a_Newton[i] * part;
    }

    Vec<3> third_part{0.0, 0.0, 0.0};

    for (int i = 0; i < N; ++i) {
        if (i == index) continue;

        Vec<3> nAB = dAB[i] / rAB[i];

        third_part -= (vel - states[i].v)
            * (body_masses[i].gm / (rAB[i] * rAB[i])
               * nAB.dot(4.0 * vel - 3.0 * states[i].v));
    }

    Vec<3> fourth_part{0.0, 0.0, 0.0};

    for (int i = 0; i < N; ++i) {
        if (i == index) continue;

        fourth_part += a_body[i] * (body_masses[i].gm / rAB[i]);
    }

    return {
        first_part
        + (second_part + third_part + 3.5 * fourth_part)
        / (C * C),
        A
    };
}

State Model::deriv(double_double et, const State& y) {
    std::array<State, body_masses.size()> states = get_state(et);

    Vec<3> mes_pos_ssb = y.p + states[1].p;
    Vec<3> mes_vel_ssb = y.v + states[1].v;

    Mat<3, 3> A{};

    auto [mes_acc_ssb, A_eih] = eih(mes_pos_ssb, mes_vel_ssb,
                                    MESSENGER, states);
    auto [merc_acc, A_merc] = eih(states[1].p, states[1].v,
                                     MERCURY, states);

    Vec<3> mes_acc = mes_acc_ssb - merc_acc;
    A += A_eih;

    mes_acc += comp_merc_acc_mods(y.p, et.get_double());

    auto [mes_acc_srp, A_srp] = comp_sun_pressure(mes_pos_ssb, et);
    mes_acc += mes_acc_srp;
    A += A_srp;

    State out;
    out.p = y.v;
    out.v = mes_acc;

    for (int j = 0; j < 6; ++j) {
        for (int i = 0; i < 3; ++i)
            out.phi(i, j) = y.phi(i + 3, j);

        for (int i = 0; i < 3; ++i) {
            double v = 0.0;
            for (int k = 0; k < 3; ++k)
                v += A(i, k) * y.phi(k, j);
            out.phi(i + 3, j) = v;
        }
    }

    return out;
}

State Model::rk8_step(double et, const State& y, double h) {
    std::array<State, 13> k{};

    for (int i = 0; i < 13; ++i) {
        State yn = y;
        for (int j = 0; j <= i; ++j) {
            yn.p += h * RK8_a[i][j] * k[j].p;
            yn.v += h * RK8_a[i][j] * k[j].v;
            for (std::size_t r = 0; r < 6; ++r) {
                for (std::size_t c = 0; c < 6; ++c) {
                    yn.phi(r, c) += h * RK8_a[i][j] * k[j].phi(r, c);
                }
            }
        }
        k[i] = deriv(double_double(et) + RK8_c[i] * h, yn);
    }

    State out = y;
    for (int i = 0; i < 13; ++i) {
        out.p += h * RK8_b[i] * k[i].p;
        out.v += h * RK8_b[i] * k[i].v;
        for (std::size_t r = 0; r < 6; ++r) {
            for (std::size_t c = 0; c < 6; ++c) {
                out.phi(r, c) += h * RK8_b[i] * k[i].phi(r, c);
            }
        }
    }
    return out;
}

cubic_spline<Vec<3>> Model::build_orbit_spline(const State& mes0, double et0,
                                            double et_max, double h)
{
    std::vector<double> t_nodes;
    std::vector<Vec<3>>    pos_nodes;
    State cur = mes0;
    double et = et0;
    t_nodes.push_back(et);
    pos_nodes.push_back(cur.p);

    while (et <= et_max) {
        cur = rk8_step(et, cur, h);
        et += h;
        t_nodes.push_back(et);
        pos_nodes.push_back(cur.p);
    }

    cubic_spline<Vec<3>> spline(t_nodes, pos_nodes);
    spline.build();
    return spline;
}

cubic_spline<State>
Model::build_state_spline(const State& y0,
                                double et0, double et_max, double h)
{
    std::vector<double> t_nodes;
    std::vector<State> nodes;
    State cur = y0;
    double et = et0;
    t_nodes.push_back(et);
    nodes.push_back(cur);

    while (et <= et_max) {
        cur = rk8_step(et, cur, h);
        et += h;
        t_nodes.push_back(et);
        nodes.push_back(cur);
    }

    cubic_spline<State> spline(t_nodes, nodes);
    spline.build();
    return spline;
}

cubic_spline<Vec<3>> Model::build_ref_orbit_spline(double et0, double et_max,
                                                double h)
{
    return build_orbit_spline(referenceState(et0), et0, et_max, h);
}

void Model::model_check() {
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    double et0 = (JD0 - J2000) * DAY;
    double et_cur = et0;
    double et_max = et0 + 20 * 3600;
    double h = 60.0;
    State mes = referenceState(et0);

    std::cout << "Начало вычисления тестовой траектории MESSENGER..." << std::endl;

    {
        std::ofstream csv("./results/model_summary.csv");
        if (!csv.is_open()) {
           throw std::runtime_error("model_check: cannot open model_summary.csv");
        }
        csv << std::setprecision(15);
        csv << "minutes,x,y,z,vx,vy,vz,ref_x,ref_y,ref_z,ref_vx,ref_vy,ref_vz\n";

        while (et_cur < et_max) {
            mes = rk8_step(et_cur, mes, h);
            et_cur += h;
            State mes_ref = referenceState(et_cur);

            csv << (et_cur - et0) / 60.0 << ","
                << mes.p[0] << "," << mes.p[1] << "," << mes.p[2] << ","
                << mes.v[0] << "," << mes.v[1] << "," << mes.v[2] << ","
                << mes_ref.p[0] << "," << mes_ref.p[1] << "," << mes_ref.p[2] << ","
                << mes_ref.v[0] << "," << mes_ref.v[1] << "," << mes_ref.v[2] << "\n";
        }
    }

    std::cout << "Вычисление тестовой траектории MESSENGER закончено" << std::endl;
    kclear_c();
}