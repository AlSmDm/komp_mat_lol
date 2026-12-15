#include "model.h"

extern "C" {
    #include "SpiceUsr.h"
    #include "sofa.h"
    #include "sofam.h"
    // если в shGrav есть готовая гессиана — объявите её:
    // void shGravHessian(ShGrav g, double x, double y, double z, double H[3][3]);
}

#include <iostream>
#include <fstream>
#include <cmath>

// Слабый символ: если shGravHessian не определена — она вернёт нули.
// Реализацию аналитической гессианы сферических гармоник нужно
// добавить в shGrav (см. пояснение в конце).
__attribute__((weak))
void shGravHessian(ShGrav, double, double, double, double H[3][3]) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            H[i][j] = 0.0;
}

namespace {

inline void set_mat3(Mat3& M, int i, int j, double v) { M[i][j] = v; }

inline Mat3 mat3_zero() { return Mat3{}; }

inline Vec mat3_apply(const Mat3& M, const Vec& v) {
    return {
        M[0][0]*v.x + M[0][1]*v.y + M[0][2]*v.z,
        M[1][0]*v.x + M[1][1]*v.y + M[1][2]*v.z,
        M[2][0]*v.x + M[2][1]*v.y + M[2][2]*v.z
    };
}

inline void mat3_add(Mat3& A, const Mat3& B) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            A[i][j] += B[i][j];
}

inline void mat3_add_scaled(Mat3& A, const Mat3& B, double s) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            A[i][j] += s * B[i][j];
}

} // namespace

// ============ existing: comp_sun_pressure, comp_merc_acc_mods ============

Vec Model::comp_sun_pressure(Vec pos, double et) {
    std::array<State, body_masses.size()> states = get_state(et);

    Vec from_sun = pos - states[0].p;
    double d_sun = from_sun.norm();
    Vec to_sun_unit = -from_sun / d_sun;
    Vec to_merc = states[1].p - pos;

    double proj = to_merc.dot(to_sun_unit);
    Vec perp_vec = to_merc - proj * to_sun_unit;
    double perp_dist = perp_vec.norm();

    if (proj > 0.0 && proj < d_sun && perp_dist < RADIUS_MERCURY) {
        return {0.0, 0.0, 0.0};
    }

    double inv_r3 = 1.0 / (d_sun * d_sun * d_sun);
    double factor = P0 * CR * AU * AU / 1000 * inv_r3
                  * MESSENGER_AREA / MESSENGER_MASS;
    return factor * from_sun;
}

Vec Model::comp_merc_acc_mods(Vec pos, double et) {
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

    Vec AU_pos = pos / AU;
    double pos_arr[3] = {AU_pos.x, AU_pos.y, AU_pos.z};
    double merc_pos[3] = {0.0, 0.0, 0.0};
    iauTrxp(M2C, pos_arr, merc_pos);

    double acc[3] = {0.0, 0.0, 0.0};
    shGravCalculate(grav, merc_pos[0], merc_pos[1], merc_pos[2], acc);
    double modifications[3] = {0.0, 0.0, 0.0};
    iauRxp(M2C, acc, modifications);

    Vec result = {modifications[0], modifications[1], modifications[2]};
    result = result * AU / DAY / DAY;

    return result;
}

// ============ EIH and its jacobian ============

Vec Model::eih(Vec pos, Vec vel, int index,
               const std::array<State, body_masses.size()>& states)
{
    const int N = body_masses.size();
    Vec first_part{0.0, 0.0, 0.0};
    double PhiA = 0.0;

    std::array<Vec, N> a_Newton{};
    std::array<Vec, N> dAB{};
    std::array<double, N> rAB{};

    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        dAB[i] = states[i].p - pos;
        rAB[i] = dAB[i].norm();
        a_Newton[i] = body_masses[i].gm * dAB[i]
                    / (rAB[i] * rAB[i] * rAB[i]);
        PhiA += body_masses[i].gm / rAB[i];
        first_part += a_Newton[i];
    }

    Vec second_part{0.0, 0.0, 0.0};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        double PhiB = 0.0;
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            PhiB += body_masses[j].gm
                  / (states[i].p - states[j].p).norm();
        }
        Vec nAB = dAB[i] / rAB[i];
        double nv = nAB.dot(states[i].v);
        double part =
            vel.dot(vel)
            + 2.0 * states[i].v.dot(states[i].v)
            - 4.0 * vel.dot(states[i].v)
            - 1.5 * nv * nv
            - 4.0 * PhiA
            - PhiB
            + 0.5 * dAB[i].dot(a_Newton[i]);
        second_part += a_Newton[i] * part;
    }

    Vec third_part{0.0, 0.0, 0.0};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        Vec nAB = dAB[i] / rAB[i];
        third_part += (vel - states[i].v)
            * (body_masses[i].gm / (rAB[i] * rAB[i])
               * nAB.dot(4.0 * vel - 3.0 * states[i].v));
    }

    Vec fourth_part{0.0, 0.0, 0.0};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        fourth_part += a_Newton[i] * (body_masses[i].gm / rAB[i]);
    }

    return first_part
         + (second_part + third_part + 3.5 * fourth_part) / (C * C);
}

void Model::eih_jacobians(Vec pos, Vec vel, int index,
                          const std::array<State, body_masses.size()>& states,
                          Mat3& A, Mat3& B)
{
    const int N = body_masses.size();
    A = Mat3{};
    B = Mat3{};

    std::array<Vec, N> dAB{};
    std::array<double, N> rAB{};
    std::array<Vec, N> nAB{};
    std::array<Vec, N> a_Newton{};
    std::array<Mat3, N> da_dr{};

    Vec first_part{0.0, 0.0, 0.0};
    double PhiA = 0.0;

    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        dAB[i] = states[i].p - pos;
        rAB[i] = dAB[i].norm();
        nAB[i] = dAB[i] / rAB[i];

        double gm = body_masses[i].gm;
        a_Newton[i] = gm * dAB[i] / (rAB[i]*rAB[i]*rAB[i]);
        PhiA += gm / rAB[i];
        first_part += a_Newton[i];

        double gm_r3 = gm / (rAB[i]*rAB[i]*rAB[i]);
        for (int p = 0; p < 3; ++p)
            for (int q = 0; q < 3; ++q)
                da_dr[i][p][q] = gm_r3
                    * (3.0 * nAB[i].x * nAB[i].x * 0  // placeholder
                       ); // filled below
        // fill properly using Vec access
        double nx = nAB[i].x, ny = nAB[i].y, nz = nAB[i].z;
        da_dr[i][0][0] = gm_r3 * (3.0*nx*nx - 1.0);
        da_dr[i][0][1] = gm_r3 * (3.0*nx*ny);
        da_dr[i][0][2] = gm_r3 * (3.0*nx*nz);
        da_dr[i][1][0] = da_dr[i][0][1];
        da_dr[i][1][1] = gm_r3 * (3.0*ny*ny - 1.0);
        da_dr[i][1][2] = gm_r3 * (3.0*ny*nz);
        da_dr[i][2][0] = da_dr[i][0][2];
        da_dr[i][2][1] = da_dr[i][1][2];
        da_dr[i][2][2] = gm_r3 * (3.0*nz*nz - 1.0);
    }

    // Newtonian part
    Mat3 A_newton{};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        mat3_add(A_newton, da_dr[i]);
    }

    // Second part
    Mat3 A2{}, B2{};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        Vec n = nAB[i];
        double nv = n.dot(states[i].v);

        double PhiB = 0.0;
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            PhiB += body_masses[j].gm
                  / (states[i].p - states[j].p).norm();
        }

        double part = vel.dot(vel)
            + 2.0 * states[i].v.dot(states[i].v)
            - 4.0 * vel.dot(states[i].v)
            - 1.5 * nv * nv
            - 4.0 * PhiA
            - PhiB
            + 0.5 * dAB[i].dot(a_Newton[i]);

        Vec dpart_dv = vel * 2.0 - states[i].v * 4.0;
        Vec dpart_dr = (states[i].v - n * nv) * (3.0 * nv / rAB[i])
                     - first_part * 4.0
                     + a_Newton[i] * 0.5;

        for (int p = 0; p < 3; ++p) {
            for (int q = 0; q < 3; ++q) {
                double dpr_dq = (q == 0 ? dpart_dr.x :
                                 q == 1 ? dpart_dr.y : dpart_dr.z);
                double dpv_dq = (q == 0 ? dpart_dv.x :
                                 q == 1 ? dpart_dv.y : dpart_dv.z);
                double ai_p = (p == 0 ? a_Newton[i].x :
                               p == 1 ? a_Newton[i].y : a_Newton[i].z);
                A2[p][q] += part * da_dr[i][p][q] + ai_p * dpr_dq;
                B2[p][q] += ai_p * dpv_dq;
            }
        }
    }

    // Third part
    Mat3 A3{}, B3{};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        Vec n = nAB[i];
        Vec q_vec = vel * 4.0 - states[i].v * 3.0;
        double nq = n.dot(q_vec);
        double gm = body_masses[i].gm;
        double S = gm / (rAB[i]*rAB[i]) * nq;

        // dS/dr = da_dr * q  (as column vector)
        Vec dS_dr = mat3_apply(da_dr[i], q_vec);
        Vec dS_dv = n * (4.0 * gm / (rAB[i]*rAB[i]));

        Vec dv = vel - states[i].v;

        for (int p = 0; p < 3; ++p) {
            for (int q = 0; q < 3; ++q) {
                double dS_dv_q = (q == 0 ? dS_dv.x :
                                  q == 1 ? dS_dv.y : dS_dv.z);
                double dS_dr_q = (q == 0 ? dS_dr.x :
                                  q == 1 ? dS_dr.y : dS_dr.z);
                double dv_p = (p == 0 ? dv.x :
                               p == 1 ? dv.y : dv.z);
                B3[p][q] += (p == q ? S : 0.0) + dv_p * dS_dv_q;
                A3[p][q] += dv_p * dS_dr_q;
            }
        }
    }

    // Fourth part
    Mat3 A4{};
    for (int i = 0; i < N; ++i) {
        if (i == index) continue;
        double gm_r = body_masses[i].gm / rAB[i];
        for (int p = 0; p < 3; ++p) {
            double ai_p = (p == 0 ? a_Newton[i].x :
                           p == 1 ? a_Newton[i].y : a_Newton[i].z);
            for (int q = 0; q < 3; ++q) {
                double ai_q = (q == 0 ? a_Newton[i].x :
                               q == 1 ? a_Newton[i].y : a_Newton[i].z);
                A4[p][q] += gm_r * da_dr[i][p][q] + ai_p * ai_q;
            }
        }
    }

    // Assemble
    double inv_c2 = 1.0 / (C * C);
    for (int p = 0; p < 3; ++p) {
        for (int q = 0; q < 3; ++q) {
            A[p][q] = A_newton[p][q]
                    + (A2[p][q] + A3[p][q] + 3.5 * A4[p][q]) * inv_c2;
            B[p][q] = (B2[p][q] + B3[p][q]) * inv_c2;
        }
    }
}

// ============ SRP jacobian ============

void Model::comp_sun_pressure_jacobian(Vec pos, double et, Mat3& A) {
    A = Mat3{};
    std::array<State, body_masses.size()> states = get_state(et);

    Vec from_sun = pos - states[0].p;
    double d_sun = from_sun.norm();
    Vec to_sun_unit = -from_sun / d_sun;
    Vec to_merc = states[1].p - pos;

    double proj = to_merc.dot(to_sun_unit);
    Vec perp_vec = to_merc - proj * to_sun_unit;
    double perp_dist = perp_vec.norm();

    if (proj > 0.0 && proj < d_sun && perp_dist < RADIUS_MERCURY) {
        return;  // в тени — производная 0
    }

    double K = P0 * CR * AU * AU / 1000 * MESSENGER_AREA / MESSENGER_MASS;
    double inv_r3 = 1.0 / (d_sun * d_sun * d_sun);
    double inv_r5 = inv_r3 / (d_sun * d_sun);

    double nx = from_sun.x / d_sun;
    double ny = from_sun.y / d_sun;
    double nz = from_sun.z / d_sun;

    // ∂a/∂r = K * (I/r³ - 3 d d^T / r⁵) = K/r³ * (I - 3 n n^T)
    double c1 = K * inv_r3;
    double c2 = 3.0 * K * inv_r5;

    A[0][0] = c1 - c2 * from_sun.x * from_sun.x;
    A[0][1] =    - c2 * from_sun.x * from_sun.y;
    A[0][2] =    - c2 * from_sun.x * from_sun.z;
    A[1][0] = A[0][1];
    A[1][1] = c1 - c2 * from_sun.y * from_sun.y;
    A[1][2] =    - c2 * from_sun.y * from_sun.z;
    A[2][0] = A[0][2];
    A[2][1] = A[1][2];
    A[2][2] = c1 - c2 * from_sun.z * from_sun.z;
}

// ============ Mercury harmonics jacobian ============

void Model::comp_merc_acc_mods_jacobian(Vec pos, double et, Mat3& A) {
    A = Mat3{};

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

    Vec AU_pos = pos / AU;
    double pos_arr[3] = {AU_pos.x, AU_pos.y, AU_pos.z};
    double merc_pos[3] = {0.0, 0.0, 0.0};
    iauTrxp(M2C, pos_arr, merc_pos);

    double H[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    shGravHessian(grav, merc_pos[0], merc_pos[1], merc_pos[2], H);

    // A_J2000 = M2C^T * H * M2C / DAY^2
    // Сначала H * M2C
    double HM[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double s = 0.0;
            for (int k = 0; k < 3; ++k)
                s += H[i][k] * M2C[k][j];
            HM[i][j] = s;
        }
    // Затем M2C^T * HM
    double M2C_T[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            M2C_T[i][j] = M2C[j][i];

    double tmp[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double s = 0.0;
            for (int k = 0; k < 3; ++k)
                s += M2C_T[i][k] * HM[k][j];
            tmp[i][j] = s;
        }

    double inv_day2 = 1.0 / (DAY * DAY);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            A[i][j] = tmp[i][j] * inv_day2;
}

// ============ deriv and deriv_aug ============

State Model::deriv(double et, const State& mes_state) {
    std::array<State, body_masses.size()> states = get_state(et);
    Vec mes_pos_ssb = mes_state.p + states[1].p;
    Vec mes_vel_ssb = mes_state.v + states[1].v;
    Vec mes_acc_ssb = eih(mes_pos_ssb, mes_vel_ssb, MESSENGER, states);
    Vec merc_acc = eih(states[1].p, states[1].v, MERCURY, states);
    Vec mes_acc_merc = mes_acc_ssb - merc_acc;
    mes_acc_merc += comp_merc_acc_mods(mes_state.p, et);
    mes_acc_merc += comp_sun_pressure(mes_pos_ssb, et);
    return {mes_state.v, mes_acc_merc};
}

VariationalState Model::deriv_aug(double et, const VariationalState& y) {
    std::array<State, body_masses.size()> states = get_state(et);

    Vec mes_pos_ssb = y.s.p + states[1].p;
    Vec mes_vel_ssb = y.s.v + states[1].v;

    // Acceleration
    Vec mes_acc_ssb = eih(mes_pos_ssb, mes_vel_ssb, MESSENGER, states);
    Vec merc_acc = eih(states[1].p, states[1].v, MERCURY, states);
    Vec mes_acc = mes_acc_ssb - merc_acc;
    mes_acc += comp_merc_acc_mods(y.s.p, et);
    mes_acc += comp_sun_pressure(mes_pos_ssb, et);

    VariationalState out;
    out.s = {y.s.v, mes_acc};

    // Jacobians A = ∂a/∂r, B = ∂a/∂v
    Mat3 A{}, B{};

    Mat3 A_eih{}, B_eih{};
    eih_jacobians(mes_pos_ssb, mes_vel_ssb, MESSENGER, states, A_eih, B_eih);
    mat3_add(A, A_eih);
    mat3_add(B, B_eih);

    Mat3 A_srp{};
    comp_sun_pressure_jacobian(mes_pos_ssb, et, A_srp);
    mat3_add(A, A_srp);

    Mat3 A_harm{};
    comp_merc_acc_mods_jacobian(y.s.p, et, A_harm);
    mat3_add(A, A_harm);

    // Variational equations
    for (int j = 0; j < 6; ++j) {
        for (int i = 0; i < 3; ++i)
            out.phi[i][j] = y.phi[i+3][j];   // d(dr/dβ)/dt = dv/dβ

        for (int i = 0; i < 3; ++i) {
            double v = 0.0;
            for (int k = 0; k < 3; ++k) {
                v += A[i][k] * y.phi[k][j];
                v += B[i][k] * y.phi[k+3][j];
            }
            out.phi[i+3][j] = v;
        }
    }

    return out;
}

// ============ RK8 ============

State Model::rk8_step(double et, const State& mes_state, double h) {
    std::array<State, 13> k{};
    for (int i = 0; i < 13; ++i) {
        State yn = {mes_state.p, mes_state.v};
        for (int j = 0; j <= i; ++j) {
            yn.p += h * RK8_a[i][j] * k[j].p;
            yn.v += h * RK8_a[i][j] * k[j].v;
        }
        k[i] = deriv(et + RK8_c[i] * h, yn);
    }
    State result = {mes_state.p, mes_state.v};
    for (int i = 0; i < 13; ++i) {
        result.p += h * RK8_b[i] * k[i].p;
        result.v += h * RK8_b[i] * k[i].v;
    }
    return result;
}

VariationalState Model::rk8_step_aug(double et,
                                     const VariationalState& y,
                                     double h)
{
    std::array<VariationalState, 13> k{};
    for (int i = 0; i < 13; ++i) {
        VariationalState yn = y;
        for (int j = 0; j <= i; ++j) {
            yn.s.p += h * RK8_a[i][j] * k[j].s.p;
            yn.s.v += h * RK8_a[i][j] * k[j].s.v;
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c)
                    yn.phi[r][c] += h * RK8_a[i][j] * k[j].phi[r][c];
        }
        k[i] = deriv_aug(et + RK8_c[i] * h, yn);
    }
    VariationalState out = y;
    for (int i = 0; i < 13; ++i) {
        out.s.p += h * RK8_b[i] * k[i].s.p;
        out.s.v += h * RK8_b[i] * k[i].s.v;
        for (int r = 0; r < 6; ++r)
            for (int c = 0; c < 6; ++c)
                out.phi[r][c] += h * RK8_b[i] * k[i].phi[r][c];
    }
    return out;
}

// ============ splines ============

cubic_spline<Vec> Model::build_orbit_spline(const State& mes0, double et0,
                                            double et_max, double h)
{
    std::vector<double> t_nodes;
    std::vector<Vec>    pos_nodes;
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

    cubic_spline<Vec> spline(t_nodes, pos_nodes);
    spline.build();
    return spline;
}

cubic_spline<VariationalState>
Model::build_variational_spline(const VariationalState& y0,
                                double et0, double et_max, double h)
{
    std::vector<double> t_nodes;
    std::vector<VariationalState> nodes;
    VariationalState cur = y0;
    double et = et0;
    t_nodes.push_back(et);
    nodes.push_back(cur);

    while (et <= et_max) {
        cur = rk8_step_aug(et, cur, h);
        et += h;
        t_nodes.push_back(et);
        nodes.push_back(cur);
    }

    cubic_spline<VariationalState> spline(t_nodes, nodes);
    spline.build();
    return spline;
}

// ============ other (unchanged) ============

Model::Model() {
    grav = shGravCreate(160, body_masses[1].gm / AU / AU / AU * DAY * DAY,
                        RADIUS_MERCURY);
    shGravLoadCoefficients(grav, HARMONICS_FILE.c_str());
    shGravSetCoefficientC(grav, 0, 0, 0.0);
    shGravSetCoefficientS(grav, 0, 0, 0.0);
}

std::array<State, body_masses.size()> Model::get_state(double et) {
    std::array<State, body_masses.size()> states{};
    double state[6];
    double lt;
    for (std::size_t i = 0; i < body_masses.size(); ++i) {
        spkezr_c(body_masses[i].name, et, "J2000", "NONE",
                 "SOLAR SYSTEM BARYCENTER", state, &lt);
        states[i] = {{state[0], state[1], state[2]},
                     {state[3], state[4], state[5]}};
    }
    return states;
}

State Model::referenceState(double et) {
    double state[6];
    double lt;
    spkezr_c("MESSENGER", et, "J2000", "NONE", "MERCURY", state, &lt);
    return {{state[0], state[1], state[2]},
            {state[3], state[4], state[5]}};
}

cubic_spline<Vec> Model::build_ref_orbit_spline(double et0, double et_max,
                                                double h)
{
    // существующая реализация без изменений
    return build_orbit_spline(referenceState(et0), et0, et_max, h);
}

void Model::model_check() {
    // без изменений
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    double et0 = (JD0 - J2000) * DAY;
    double et_cur = et0;
    double et_max = et0 + 20 * 3600;
    double h = 60.0;

    State mes = referenceState(et0);
    double max_err_r = 0.0;
    double max_err_v = 0.0;

    std::cout << "Start writing..." << std::endl;
    std::ofstream out("model comparison.txt");

    while (et_cur < et_max) {
        mes = rk8_step(et_cur, mes, h);
        et_cur += h;
        State mes_ref = referenceState(et_cur);

        Vec err_p = mes.p - mes_ref.p;
        Vec err_v = mes.v - mes_ref.v;
        if (out.is_open()) {
            out << (et_cur - et0) / 60 << " "
                << err_p.norm() << " "
                << err_v.norm() << std::endl;
        }
        if (err_p.norm() > max_err_r) max_err_r = err_p.norm();
        if (err_v.norm() > max_err_v) max_err_v = err_v.norm();
    }
    out.close();
    std::cout << "File has been written" << std::endl;
    std::cout << "max |dr| = " << max_err_r << " km" << std::endl;
    std::cout << "max |dv| = " << max_err_v << " km/s" << std::endl;
    kclear_c();
}