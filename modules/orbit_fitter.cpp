#include "orbit_fitter.h"

extern "C"
{
#include "SpiceUsr.h"
}

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <limits>

#include "constants.h"
#include "light_time.h"
#include "model.h"
#include "two_way_doppler.h" // + prototype of integrate_ramps

namespace
{

    constexpr int NV = 6;

    // Плоский тип STM (6x6), чтобы cubic_spline<std::array<double,N>> работал
    // без дополнительных операторов (они уже есть в spline_ns для N=36).
    using STMflat = std::array<double, 36>;
    using Phi6 = std::array<std::array<double, 6>, 6>;

    struct AugState
    {
        Vec p;
        Vec v;
        Phi6 Phi;
    };

    // ---- Якобиан ускорения через конечные разности deriv ----
    void dacc_drv(Model &m, double et, Vec r, Vec v,
                  double dadr[3][3], double dadv[3][3],
                  double er = 1.0,    // км
                  double ev = 1.0e-4) // км/с
    {
        for (int j = 0; j < 3; ++j)
        {
            Vec dr{0, 0, 0}, dv{0, 0, 0};
            (&dr.x)[j] = er;
            (&dv.x)[j] = ev;

            State ap = m.deriv(et, {r + dr, v});
            State am = m.deriv(et, {r - dr, v});
            Vec da = (ap.v - am.v) * (0.5 / er);
            dadr[0][j] = da.x;
            dadr[1][j] = da.y;
            dadr[2][j] = da.z;

            State bp = m.deriv(et, {r, v + dv});
            State bm = m.deriv(et, {r, v - dv});
            Vec db = (bp.v - bm.v) * (0.5 / ev);
            dadv[0][j] = db.x;
            dadv[1][j] = db.y;
            dadv[2][j] = db.z;
        }
    }

    // ---- Правые части для расширенной системы (r, v, Φ) ----
    AugState deriv_aug(Model &m, double et, const AugState &s)
    {
        State ds = m.deriv(et, {s.p, s.v});
        double dadr[3][3], dadv[3][3];
        dacc_drv(m, et, s.p, s.v, dadr, dadv);

        AugState d;
        d.p = ds.p; // v
        d.v = ds.v; // a

        for (int j = 0; j < NV; ++j)
        {
            for (int k = 0; k < 3; ++k)
            {
                d.Phi[k][j] = s.Phi[3 + k][j]; // dΦ_r/dt = Φ_v
                double acc = 0.0;
                for (int mm = 0; mm < 3; ++mm)
                {
                    acc += dadr[k][mm] * s.Phi[mm][j];
                    acc += dadv[k][mm] * s.Phi[3 + mm][j];
                }
                d.Phi[3 + k][j] = acc; // dΦ_v/dt = ∂a/∂r·Φ_r + ∂a/∂v·Φ_v
            }
        }
        return d;
    }

    AugState rk8_step_aug(Model &m, double et, const AugState &s, double h)
    {
        std::array<AugState, 13> k{};
        for (int i = 0; i < 13; ++i)
        {
            AugState yn = s;
            for (int j = 0; j <= i; ++j)
            {
                double a = h * RK8_a[i][j];
                yn.p += k[j].p * a;
                yn.v += k[j].v * a;
                for (int rr = 0; rr < NV; ++rr)
                    for (int cc = 0; cc < NV; ++cc)
                        yn.Phi[rr][cc] += a * k[j].Phi[rr][cc];
            }
            k[i] = deriv_aug(m, et + RK8_c[i] * h, yn);
        }
        AugState res = s;
        for (int i = 0; i < 13; ++i)
        {
            double b = h * RK8_b[i];
            res.p += k[i].p * b;
            res.v += k[i].v * b;
            for (int rr = 0; rr < NV; ++rr)
                for (int cc = 0; cc < NV; ++cc)
                    res.Phi[rr][cc] += b * k[i].Phi[rr][cc];
        }
        return res;
    }

    STMflat to_flat(const Phi6 &P)
    {
        STMflat F{};
        for (int i = 0; i < NV; ++i)
            for (int j = 0; j < NV; ++j)
                F[i * NV + j] = P[i][j];
        return F;
    }

    Phi6 from_flat(const STMflat &F)
    {
        Phi6 P{};
        for (int i = 0; i < NV; ++i)
            for (int j = 0; j < NV; ++j)
                P[i][j] = F[i * NV + j];
        return P;
    }

    // ---- Три сплайна: позиция, скорость, Φ ----
    struct OrbitData
    {
        cubic_spline<Vec> pos;
        cubic_spline<Vec> vel;
        cubic_spline<STMflat> Phi;
    };

    OrbitData build_orbit_data(Model &model, const State &mes0,
                               double t0, double tmax, double h)
    {
        std::vector<double> t;
        std::vector<Vec> ps, vs;
        std::vector<STMflat> phis;

        AugState cur;
        cur.p = mes0.p;
        cur.v = mes0.v;
        for (int i = 0; i < NV; ++i)
            for (int j = 0; j < NV; ++j)
                cur.Phi[i][j] = (i == j) ? 1.0 : 0.0;

        double et = t0;
        t.push_back(et);
        ps.push_back(cur.p);
        vs.push_back(cur.v);
        phis.push_back(to_flat(cur.Phi));

        while (et <= tmax)
        {
            cur = rk8_step_aug(model, et, cur, h);
            et += h;
            t.push_back(et);
            ps.push_back(cur.p);
            vs.push_back(cur.v);
            phis.push_back(to_flat(cur.Phi));
        }

        OrbitData d;
        d.pos = cubic_spline<Vec>(t, ps);
        d.pos.build();
        d.vel = cubic_spline<Vec>(t, vs);
        d.vel.build();
        d.Phi = cubic_spline<STMflat>(t, phis);
        d.Phi.build();
        return d;
    }

    // ---- Скорость станции через центральную разность ----
    Vec dsn_ssb_vel(const EOP_getter &eop, const DSN_getter &dsn,
                    double et, int station_id, double dt_s = 10.0)
    {
        double d = dt_s / DAY;
        Vec pp = get_dsn_ssb_pos(eop, dsn, et + d, station_id);
        Vec pm = get_dsn_ssb_pos(eop, dsn, et - d, station_id);
        return (pp - pm) * (1.0 / (2.0 * dt_s)); // км/с
    }

    // ---- Оценка одного наблюдения: невязка + якобиан ----
    struct EvalResult
    {
        double residual;
        std::array<double, NV> J;
    };

    EvalResult evaluate_observation(const EOP_getter &eop,
                                    const DSN_getter &dsn,
                                    const cubic_spline<Vec> &pos_spline,
                                    const cubic_spline<Vec> &vel_spline,
                                    const cubic_spline<STMflat> &phi_spline,
                                    const ramp_reader &ramps,
                                    const Observation &o)
    {
        // 1. Границы счёта
        double t3e_et = o.t3_et + o.Tc / 2.0;
        double t3s_et = o.t3_et - o.Tc / 2.0;

        LightTimeResult end = solve_light_time(eop, dsn, pos_spline,
                                               o.rec_id, o.tr_id, t3e_et);
        LightTimeResult start = solve_light_time(eop, dsn, pos_spline,
                                                 o.rec_id, o.tr_id, t3s_et);

        double t1s_et = start.t1;
        double t1e_et = end.t1;
        double W = o.Tc - ((t3e_et - t1e_et) - (t3s_et - t1s_et));

        // 2. Невязка — та же формула, что в compute_two_way_doppler
        double_double t1s_tai = tt2tai(et2tt(t1s_et));
        double_double t1e_tai = tt2tai(et2tt(t1e_et));
        double integral = integrate_ramps(ramps, t1s_tai, t1e_tai, W, o.tr_id);
        double F2 = (o.ref_freq - integral / o.Tc) * M2;

        EvalResult r;
        r.residual = F2 - o.y;

        // 3. t2 и Φ(t2)
        double t2 = 0.5 * (end.t2 + start.t2);
        Phi6 Phi = from_flat(phi_spline.get(t2));

        // 4. Состояние КА и станций в SSB
        auto st2 = Model::get_state(t2);
        Vec r2 = pos_spline.get(t2) + st2[MERCURY].p;
        Vec v2 = vel_spline.get(t2) + st2[MERCURY].v;

        Vec r3 = get_dsn_ssb_pos(eop, dsn, t3e_et, o.rec_id);
        Vec v3 = dsn_ssb_vel(eop, dsn, t3e_et, o.rec_id);
        Vec r1 = get_dsn_ssb_pos(eop, dsn, start.t1, o.tr_id);
        Vec v1 = dsn_ssb_vel(eop, dsn, start.t1, o.tr_id);

        Vec d23 = r3 - r2;
        double rho23 = d23.norm();
        Vec rh23 = d23 * (1.0 / rho23);
        Vec d12 = r2 - r1;
        double rho12 = d12.norm();
        Vec rh12 = d12 * (1.0 / rho12);

        Vec w23 = v3 - v2;
        Vec w12 = v2 - v1;

        auto proj = [](Vec h)
        {
            return [h](Vec x)
            { return x - h * h.dot(x); }; // (I − ĥĥᵀ)·x
        };
        auto P23 = proj(rh23);
        auto P12 = proj(rh12);

        // ∂ρ̇23/∂r2 = −(I − ĥĥᵀ)·(v3 − v2) / ρ23
        // ∂ρ̇23/∂v2 = −ρ̂23
        // ∂ρ̇12/∂r2 = +(I − ĥĥᵀ)·(v2 − v1) / ρ12
        // ∂ρ̇12/∂v2 = +ρ̂12
        Vec M23_r = P23(w23) * (-1.0 / rho23);
        Vec M23_v = rh23 * (-1.0);
        Vec M12_r = P12(w12) * (+1.0 / rho12);
        Vec M12_v = rh12 * (+1.0);

        // 5. Цепное правило через Φ: J_j = −M2·(fT/c)·[∂ρ̇23/∂β_j − ∂ρ̇12/∂β_j]
        double fT = o.ref_freq;
        for (int j = 0; j < NV; ++j)
        {
            Vec phi_r{Phi[0][j], Phi[1][j], Phi[2][j]};
            Vec phi_v{Phi[3][j], Phi[4][j], Phi[5][j]};

            double drho23 = M23_r.dot(phi_r) + M23_v.dot(phi_v);
            double drho12 = M12_r.dot(phi_r) + M12_v.dot(phi_v);

            r.J[j] = -M2 * (fT / C) * (drho23 - drho12);
        }
        return r;
    }

    // ---- Холецкий с диагональным масштабированием ----
    //      Решает (AᵀA)·δ = −Aᵀr
    std::array<double, NV> solve_cholesky(
        const std::vector<std::array<double, NV>> &A,
        const std::vector<double> &r)
    {
        double N[NV][NV] = {};
        double b[NV] = {};
        for (std::size_t i = 0; i < A.size(); ++i)
        {
            for (int j = 0; j < NV; ++j)
            {
                b[j] -= A[i][j] * r[i];
                for (int k = 0; k < NV; ++k)
                    N[j][k] += A[i][j] * A[i][k];
            }
        }
        double s[NV];
        for (int j = 0; j < NV; ++j)
        {
            if (N[j][j] <= 0.0)
                throw std::runtime_error("N diag <= 0");
            s[j] = std::sqrt(N[j][j]);
        }
        for (int i = 0; i < NV; ++i)
        {
            b[i] /= s[i];
            for (int j = 0; j < NV; ++j)
                N[i][j] /= (s[i] * s[j]);
        }
        double L[NV][NV] = {};
        for (int i = 0; i < NV; ++i)
        {
            for (int j = 0; j <= i; ++j)
            {
                double sum = N[i][j];
                for (int k = 0; k < j; ++k)
                    sum -= L[i][k] * L[j][k];
                if (i == j)
                {
                    if (sum <= 0.0)
                        throw std::runtime_error("Cholesky not SPD");
                    L[i][j] = std::sqrt(sum);
                }
                else
                {
                    L[i][j] = sum / L[j][j];
                }
            }
        }
        double y[NV];
        for (int i = 0; i < NV; ++i)
        {
            double sum = b[i];
            for (int k = 0; k < i; ++k)
                sum -= L[i][k] * y[k];
            y[i] = sum / L[i][i];
        }
        std::array<double, NV> d{};
        for (int i = NV - 1; i >= 0; --i)
        {
            double sum = y[i];
            for (int k = i + 1; k < NV; ++k)
                sum -= L[k][i] * d[k];
            d[i] = sum / L[i][i];
        }
        for (int j = 0; j < NV; ++j)
            d[j] /= s[j];
        return d;
    }

} // namespace

// ==============================================================
//                       Публичный интерфейс
// ==============================================================

ObsSet read_observations(const std::string &filename,
                         const DSN_getter &dsn,
                         const EOP_getter &eop)
{
    std::ifstream in(filename);
    if (!in.is_open())
        throw std::runtime_error("read_observations: cannot open " + filename);

    ObsSet set;
    std::string line;
    while (std::getline(in, line))
    {
        if (line.empty())
            continue;
        std::istringstream ss(line);

        double t3_1, t3_2, comp_time;
        double ref_freq_int, ref_freq_frac;
        int data_type_id, recv_id, trans_id;
        double obs_int, obs_frac;
        int a, b, c, d, e, f;

        if (!(ss >> t3_1 >> t3_2 >> data_type_id >> comp_time >> ref_freq_int >> ref_freq_frac >> recv_id >> trans_id >> obs_int >> obs_frac >> a >> b >> c >> d >> e >> f))
            continue;

        if (data_type_id != 12)
            continue;

        double_double t3_tai(t3_1, t3_2);
        if (set.items.empty())
            set.t_first_tai = t3_tai;

        double t3_et = tt2et(dsn, eop, tai2tt(t3_tai), recv_id).get_double();
        Observation o;
        o.t3_et = t3_et;
        o.Tc = comp_time / 1000.0;
        o.ref_freq = 16777.216 * ref_freq_int + 0.001 * ref_freq_frac;
        o.rec_id = recv_id;
        o.tr_id = trans_id;
        o.y = obs_int + obs_frac * 1e-9;
        set.items.push_back(o);
    }
    std::sort(set.items.begin(), set.items.end(),
              [](const Observation &a, const Observation &b)
              {
                  return a.t3_et < b.t3_et;
              });
    return set;
}

FitResult fit_orbit(const EOP_getter &eop,
                    const DSN_getter &dsn,
                    const ramp_reader &ramps,
                    const std::vector<Observation> &obs,
                    std::array<double, NV> beta0,
                    double t0_et,
                    double h_step,
                    int max_iter)
{
    if (obs.empty())
        throw std::runtime_error("fit_orbit: no observations");

    const double NaN = std::numeric_limits<double>::quiet_NaN();

    FitResult res;
    res.final_residuals.assign(obs.size(), NaN);

    auto beta = beta0;
    res.beta = beta;

    double tmin_obs = obs.front().t3_et;
    double tmax = obs.back().t3_et + 3600.0;
    if (t0_et > tmin_obs - 1800.0)
        t0_et = tmin_obs - 1800.0;

    Model model;

    for (int it = 0; it < max_iter; ++it)
    {
        // --- 1. Орбита и STM ---
        State mes0{
            {beta[0], beta[1], beta[2]},
            {beta[3], beta[4], beta[5]}};

        OrbitData od;
        try
        {
            od = build_orbit_data(model, mes0, t0_et, tmax, h_step);
        }
        catch (const std::exception &e)
        {
            std::cerr << "iter " << it << ": orbit integration failed: "
                      << e.what() << " — stopping\n";
            break;
        }

        // --- 2. Невязки + якобиан, с пропуском ошибок ---
        std::vector<std::array<double, NV>> A;
        std::vector<double> r;
        std::vector<double> all_r(obs.size(), NaN);

        int n_ok = 0, n_nosignal = 0, n_other = 0;

        A.reserve(obs.size());
        r.reserve(obs.size());

        for (std::size_t i = 0; i < obs.size(); ++i)
        {
            try
            {
                EvalResult ev = evaluate_observation(
                    eop, dsn, od.pos, od.vel, od.Phi, ramps, obs[i]);
                A.push_back(ev.J);
                r.push_back(ev.residual);
                all_r[i] = ev.residual;
                ++n_ok;
            }
            catch (const std::exception &e)
            {
                std::string msg = e.what();
                if (msg.find("ramps not found") != std::string::npos)
                    ++n_nosignal;
                else
                    ++n_other;
                // остаётся NaN
            }
        }

        std::cerr << "iter " << it
                  << ":  ok=" << n_ok
                  << "  no-signal=" << n_nosignal
                  << "  other-err=" << n_other
                  << "  total=" << obs.size() << "\n";

        res.final_residuals = all_r;

        if (n_ok < NV)
        {
            std::cerr << "  too few valid observations for a 6-parameter fit"
                      << " — stopping (need at least " << NV << ")\n";
            break;
        }

        double sumsq = 0.0;
        for (double v : r)
            sumsq += v * v;
        double rms = std::sqrt(sumsq / n_ok);
        res.rms.push_back(rms);
        std::cerr << "  RMS over " << n_ok << " obs = " << rms << " Hz\n";

        // --- 3. Шаг Гаусса-Ньютона (с мягким отказом) ---
        std::array<double, NV> delta{};
        try
        {
            delta = solve_cholesky(A, r);
        }
        catch (const std::exception &e)
        {
            std::cerr << "  solver failed: " << e.what() << " — stopping\n";
            break;
        }
        res.deltas.push_back(delta);

        // --- 4. Обновление ---
        double alpha = (it == 0) ? 0.1 : 1.0;
        for (int j = 0; j < NV; ++j)
            beta[j] += alpha * delta[j];
        res.beta = beta;
        res.iterations = it + 1;

        // --- 5. Критерий остановки ---
        double dn = 0.0, bn = 0.0;
        for (int j = 0; j < NV; ++j)
        {
            dn += delta[j] * delta[j];
            bn += beta[j] * beta[j];
        }
        if (std::sqrt(dn) < 1e-9 * std::max(1.0, std::sqrt(bn)))
        {
            std::cerr << "converged at iter " << it << "\n";
            break;
        }
    }

    // --- 6. Финальные невязки по итоговому beta ---
    {
        State mes0_final{
            {res.beta[0], res.beta[1], res.beta[2]},
            {res.beta[3], res.beta[4], res.beta[5]}};
        try
        {
            OrbitData od_final = build_orbit_data(model, mes0_final,
                                                  t0_et, tmax, h_step);
            std::vector<double> final_r(obs.size(), NaN);
            for (std::size_t i = 0; i < obs.size(); ++i)
            {
                try
                {
                    auto ev = evaluate_observation(eop, dsn,
                                                   od_final.pos,
                                                   od_final.vel,
                                                   od_final.Phi,
                                                   ramps, obs[i]);
                    final_r[i] = ev.residual;
                }
                catch (...)
                {
                    // NaN
                }
            }
            res.final_residuals = final_r;
        }
        catch (...)
        {
            // оставляем то, что было на последней итерации
        }
    }

    return res;
}

void dump_fit_report(const FitResult& r,
                     const std::vector<Observation>& obs,
                     const std::string& prefix)
{
    {
        std::ofstream log(prefix + "_log.txt");
        log << std::scientific << std::setprecision(10);
        log << "# iter  RMS\n";
        for (std::size_t i = 0; i < r.rms.size(); ++i)
            log << i << " " << r.rms[i] << "\n";

        log << "\n# iter  d_x0 d_y0 d_z0 d_vx0 d_vy0 d_vz0\n";
        for (std::size_t i = 0; i < r.deltas.size(); ++i) {
            log << i;
            for (int j = 0; j < NV; ++j) log << " " << r.deltas[i][j];
            log << "\n";
        }

        log << "\n# final beta (km, km/s)\n";
        for (int j = 0; j < NV; ++j) log << r.beta[j] << "\n";

        if (!r.rms.empty())
            log << "\n# final RMS = " << r.rms.back() << "\n";
    }

    // residuals с NaN в местах пропусков
    {
        std::ofstream f(prefix + "_residuals.txt");
        f << std::scientific << std::setprecision(10);
        f << "# t_days  residual_Hz\n";
        double t0 = obs.empty() ? 0.0 : obs.front().t3_et;
        for (std::size_t i = 0; i < obs.size(); ++i) {
            double tdays = (obs[i].t3_et - t0) / DAY;
            double res = (i < r.final_residuals.size())
                         ? r.final_residuals[i]
                         : std::numeric_limits<double>::quiet_NaN();
            f << tdays << " " << res << "\n";
        }
    }

    {
        std::ofstream b(prefix + "_beta.txt");
        b << std::scientific << std::setprecision(15);
        b << "x0  " << r.beta[0] << "\n"
          << "y0  " << r.beta[1] << "\n"
          << "z0  " << r.beta[2] << "\n"
          << "vx0 " << r.beta[3] << "\n"
          << "vy0 " << r.beta[4] << "\n"
          << "vz0 " << r.beta[5] << "\n";
        if (!r.rms.empty())
            b << "# final RMS = " << r.rms.back() << " Hz\n";
    }
}

void orbit_fitter()
{
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    EOP_getter eop;
    eop.initialize(EOP_FILE);
    DSN_getter dsn;
    dsn.initialize(STATIONS_FILE);
    ramp_reader ramps;
    ramps.initialize(RAMP_FILE);

    ObsSet obs_all = read_observations("files/obs_4.txt", dsn, eop);
    if (obs_all.items.empty())
        throw std::runtime_error("no observations");

    // Используем то же окно, что doppler_check
    double_double start_tai(2455643.0, -0.20480902777777774);
    start_tai = start_tai - 500.0 / DAY;
    double start_et = jd2et(tai2tt(start_tai)).get_double();

    double_double end_tai(2455644.0, 0.18405671296296292);
    end_tai = end_tai + 200.0 / DAY;
    double end_et = jd2et(tai2tt(end_tai)).get_double();

    std::vector<Observation> obs;
    obs.reserve(obs_all.items.size());
    for (const auto &o : obs_all.items)
    {
        if (o.t3_et >= start_et && o.t3_et <= end_et)
            obs.push_back(o);
    }
    std::cerr << "observations in window: " << obs.size()
              << " / " << obs_all.items.size() << "\n";
    if (obs.empty())
        throw std::runtime_error("orbit_fitter: no obs in [start_et, end_et]");

    // Начальное состояние — из SPICE на start_et
    State mes0 = Model::referenceState(start_et);

    std::array<double, 6> beta0 = {
        mes0.p.x, mes0.p.y, mes0.p.z,
        mes0.v.x, mes0.v.y, mes0.v.z};

    FitResult fit = fit_orbit(eop, dsn, ramps, obs, beta0, start_et,
                              /*h_step=*/60.0, /*max_iter=*/10);

    dump_fit_report(fit, obs, "fit");

    std::cout << "final RMS  = " << fit.rms.back() << " Hz\n";
    std::cout << "iterations = " << fit.iterations << "\n";

    kclear_c();
}