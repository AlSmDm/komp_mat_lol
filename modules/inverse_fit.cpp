#include "inverse_fit.h"

extern "C"
{
#include "SpiceUsr.h"
}

#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <limits>

#include "model.h"
#include "light_time.h"
#include "two_way_doppler.h"

void verify_derivative()
{
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    EOP_getter eop;
    eop.initialize(EOP_FILE);
    DSN_getter dsn;
    dsn.initialize(STATIONS_FILE);
    ramp_reader ramps;
    ramps.initialize(RAMP_FILE);

    auto obs = load_observations(eop, dsn);
    if (obs.empty())
        throw std::runtime_error("no observations");

    double t3_min = obs.front().t3_et;
    double t3_max = obs.front().t3_et;
    for (const auto &o : obs)
    {
        t3_min = std::min(t3_min, o.t3_et);
        t3_max = std::max(t3_max, o.t3_et);
    }

    double et0 = t3_min - 6000.0;
    double et_max = t3_max + 500.0;
    double h = 30.0;

    Model model;
    State mes0 = Model::referenceState(et0);

    VariationalState y0;
    y0.s = {mes0.p, mes0.v};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            y0.phi[i][j] = (i == j ? 1.0 : 0.0);

    auto spline = model.build_variational_spline(y0, et0, et_max, h);

    // Возьмём первое наблюдение
    std::size_t idx = 0;
    auto [F0, dF] = compute_two_way_doppler_with_deriv(
        eop, dsn, spline, ramps,
        obs[idx].t3_et, obs[idx].Tc,
        obs[idx].ref_freq,
        obs[idx].rec_id, obs[idx].tr_id);

    // Конечные разности
    // eps для положения: 1 км, для скорости: 1e-3 км/с
    double eps[6] = {1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3};

    for (int j = 0; j < 6; ++j)
    {
        Vec6 b_plus = {
            mes0.p.x, mes0.p.y, mes0.p.z,
            mes0.v.x, mes0.v.y, mes0.v.z};
        b_plus[j] += eps[j];

        VariationalState y0p;
        y0p.s = {{b_plus[0], b_plus[1], b_plus[2]},
                 {b_plus[3], b_plus[4], b_plus[5]}};
        for (int i = 0; i < 6; ++i)
            for (int k = 0; k < 6; ++k)
                y0p.phi[i][k] = (i == k ? 1.0 : 0.0);

        auto spline_p = model.build_variational_spline(y0p, et0, et_max, h);

        auto [Fp, dFp] = compute_two_way_doppler_with_deriv(
            eop, dsn, spline_p, ramps,
            obs[idx].t3_et, obs[idx].Tc,
            obs[idx].ref_freq,
            obs[idx].rec_id, obs[idx].tr_id);

        double fd = (Fp - F0) / eps[j];
        std::cout << "j=" << j
                  << "  analytic=" << dF[j]
                  << "  numeric=" << fd
                  << "  ratio=" << (dF[j] / fd) << std::endl;
    }

    kclear_c();
}

std::vector<Observation> load_observations(const EOP_getter &eop,
                                           const DSN_getter &dsn)
{
    std::ifstream in("files/obs_4.txt");
    if (!in.is_open())
        throw std::runtime_error("load_observations: cannot open files/obs_4.txt");

    std::vector<Observation> v;
    std::string line;
    std::size_t total = 0, kept = 0, dropped_obs = 0, dropped_parse = 0;

    while (std::getline(in, line))
    {
        if (line.empty())
            continue;
        ++total;

        std::istringstream ss(line);
        double t3_1, t3_2, comp_time;
        double ref_freq_int, ref_freq_frac;
        int data_type_id, recv_id, trans_id;
        double obs_int, obs_frac;
        int a, b, c, d, e, f;

        if (!(ss >> t3_1 >> t3_2 >> data_type_id >> comp_time >> ref_freq_int >> ref_freq_frac >> recv_id >> trans_id >> obs_int >> obs_frac >> a >> b >> c >> d >> e >> f))
        {
            ++dropped_parse;
            continue;
        }

        if (data_type_id != 12)
        {
            ++dropped_parse;
            continue;
        }

        double_double t3_tai(t3_1, t3_2);
        double t3_et = tt2et(dsn, eop, tai2tt(t3_tai), recv_id).get_double();

        Observation o;
        o.t3_et = t3_et;
        o.Tc = comp_time / 1000.0;
        o.ref_freq = 16777.216 * ref_freq_int + 0.001 * ref_freq_frac;
        o.obs = obs_int + obs_frac * 1e-9;
        o.rec_id = recv_id;
        o.tr_id = trans_id;

        // --- Фильтр выбросов ---
        // Типичный доплер MESSENGER: |obs| <= ~2e5 Гц (сотни кГц).
        // Отбрасываем всё, что на порядки больше.
        if (std::abs(o.obs) > 1.0e6)
        {
            ++dropped_obs;
            std::cerr << "load_observations: outlier obs="
                      << o.obs << " at t3_et=" << o.t3_et << "\n";
            continue;
        }

        // Разумный Tc: секунды, не 1e9
        if (!(o.Tc > 0.0 && o.Tc < 1.0e4))
        {
            ++dropped_obs;
            std::cerr << "load_observations: bad Tc="
                      << o.Tc << " at t3_et=" << o.t3_et << "\n";
            continue;
        }

        // Разумный ref_freq: X-band 7-8 ГГц или S-band 2-3 ГГц
        if (!((o.ref_freq > 6.5e9 && o.ref_freq < 8.5e9) ||
              (o.ref_freq > 1.8e9 && o.ref_freq < 3.5e9)))
        {
            ++dropped_obs;
            std::cerr << "load_observations: bad ref_freq="
                      << o.ref_freq << " at t3_et=" << o.t3_et << "\n";
            continue;
        }

        v.push_back(o);
        ++kept;
    }

    std::cerr << "load_observations: total=" << total
              << " kept=" << kept
              << " dropped_parse=" << dropped_parse
              << " dropped_obs=" << dropped_obs << "\n";

    return v;
}
namespace
{

    Vec6 solve6(Mat6 A, Vec6 b)
    {
        // Gauss–Jordan
        for (int i = 0; i < 6; ++i)
        {
            int piv = i;
            for (int r = i + 1; r < 6; ++r)
                if (std::abs(A[r][i]) > std::abs(A[piv][i]))
                    piv = r;
            std::swap(A[i], A[piv]);
            std::swap(b[i], b[piv]);

            double d = A[i][i];
            if (std::abs(d) < 1e-30)
                throw std::runtime_error("solve6: singular matrix");
            for (int c = i; c < 6; ++c)
                A[i][c] /= d;
            b[i] /= d;

            for (int r = 0; r < 6; ++r)
            {
                if (r == i)
                    continue;
                double k = A[r][i];
                for (int c = i; c < 6; ++c)
                    A[r][c] -= k * A[i][c];
                b[r] -= k * b[i];
            }
        }
        return b;
    }

} // namespace

void run_inverse_fit()
{
    furnsh_c("files/de442t.bsp");
    furnsh_c("files/msgr_final.bsp");

    EOP_getter eop;
    eop.initialize(EOP_FILE);
    DSN_getter dsn;
    dsn.initialize(STATIONS_FILE);
    ramp_reader ramps;
    ramps.initialize(RAMP_FILE);

    auto obs = load_observations(eop, dsn);
    if (obs.empty())
        throw std::runtime_error("no observations");

    // после auto obs = load_observations(eop, dsn);
    for (std::size_t i = 0; i < std::min<std::size_t>(3, obs.size()); ++i)
    {
        std::cout << "obs[" << i << "]"
                  << " t3_et=" << obs[i].t3_et
                  << " Tc=" << obs[i].Tc
                  << " ref_freq=" << obs[i].ref_freq
                  << " obs=" << obs[i].obs << "\n";
    }

    double t3_min = obs.front().t3_et;
    double t3_max = obs.front().t3_et;
    for (const auto &o : obs)
    {
        t3_min = std::min(t3_min, o.t3_et);
        t3_max = std::max(t3_max, o.t3_et);
    }

    double et0 = t3_min - 3000.0;
    double et_max = t3_max + 100.0;
    double h = 30.0;

    Model model;
    State mes0 = Model::referenceState(et0);

    Vec6 beta = {
        mes0.p.x, mes0.p.y, mes0.p.z,
        mes0.v.x, mes0.v.y, mes0.v.z};

    std::ofstream summary("fit_summary.txt");
    summary << std::setprecision(15);
    summary << "iter rms factor "
            << "dx0 dy0 dz0 dvx0 dvy0 dvz0\n";

    const int max_iter = 45;
    const std::size_t n = obs.size();

    // Лямбда: функция вычисления RMS для заданного beta.
    auto compute_rms = [&](const Vec6 &b,
                           std::vector<double> *r_out,
                           std::vector<Vec6> *J_out,
                           double *rms_out) -> bool
    {
        try
        {
            VariationalState y0;
            y0.s = {{b[0], b[1], b[2]}, {b[3], b[4], b[5]}};
            for (int i = 0; i < 6; ++i)
                for (int j = 0; j < 6; ++j)
                    y0.phi[i][j] = (i == j ? 1.0 : 0.0);

            auto spline = model.build_variational_spline(y0, et0, et_max, h);

            if (r_out)
                r_out->assign(n, 0.0);
            if (J_out)
                J_out->assign(n, Vec6{});

            double sum_r2 = 0.0;
            for (std::size_t i = 0; i < n; ++i)
            {
                auto [F, dF] = compute_two_way_doppler_with_deriv(
                    eop, dsn, spline, ramps,
                    obs[i].t3_et, obs[i].Tc,
                    obs[i].ref_freq,
                    obs[i].rec_id, obs[i].tr_id);
                double r = F - obs[i].obs;
                sum_r2 += r * r;
                if (r_out)
                    (*r_out)[i] = r;
                if (J_out)
                    (*J_out)[i] = dF;
            }
            *rms_out = std::sqrt(sum_r2 / n);
            return true;
        }
        catch (const std::exception &e)
        {
            std::cerr << "  compute_rms: " << e.what() << "\n";
            *rms_out = std::numeric_limits<double>::infinity();
            return false;
        }
    };

    double current_rms = 0.0;
    std::vector<double> r;
    std::vector<Vec6> J;

    for (int iter = 0; iter < max_iter; ++iter)
    {
        compute_rms(beta, &r, &J, &current_rms);

        std::cout << "iter " << iter
                  << "  RMS = " << current_rms << std::endl;

        // Сохраняем невязки
        {
            std::ofstream csv("fit_iter_" + std::to_string(iter) + "_residuals.csv");
            csv << std::setprecision(15);
            csv << "t3_et,residual\n";
            for (std::size_t i = 0; i < n; ++i)
                csv << obs[i].t3_et << "," << r[i] << "\n";
        }

        // Строим JTJ и JTr
        Mat6 JTJ{};
        Vec6 JTr{};
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
            {
                double s = 0.0;
                for (std::size_t k = 0; k < n; ++k)
                    s += J[k][i] * J[k][j];
                JTJ[i][j] = s;
            }
        for (int i = 0; i < 6; ++i)
        {
            double s = 0.0;
            for (std::size_t k = 0; k < n; ++k)
                s += J[k][i] * r[k];
            JTr[i] = -s;
        }

        Vec6 delta = solve6(JTJ, JTr);
        // Диагностика обусловленности
        double tr = 0.0, mx = 0.0;
        for (int i = 0; i < 6; ++i)
        {
            tr += JTJ[i][i];
            mx = std::max(mx, std::abs(JTJ[i][i]));
        }
        std::cout << "  tr(JTJ)=" << tr
                  << "  max|diag|=" << mx
                  << "  ratio=" << (mx / tr) << "\n";
        std::cout << "  delta = ";
        for (int j = 0; j < 6; ++j)
            std::cout << delta[j] << " ";
        std::cout << "\n";

        // ---- LINE SEARCH ----
        // Пробуем delta * factor, factor = 1, 1/2, ..., 1/128.
        // Принимаем первый factor, который даёт RMS < current_rms.
        double accepted_factor = 0.0;
        Vec6 accepted_delta{};
        double new_rms = current_rms;

        for (double factor = 1.0; factor >= 1.0 / 4096.0; factor *= 0.5)
        {
            Vec6 beta_try;
            for (int j = 0; j < 6; ++j)
                beta_try[j] = beta[j] + factor * delta[j];

            double rms_try = std::numeric_limits<double>::infinity();
            bool ok = compute_rms(beta_try, nullptr, nullptr, &rms_try);

            std::cout << "    try factor=" << factor
                      << " ok=" << ok
                      << " RMS=" << rms_try << std::endl;

            if (rms_try < current_rms)
            {
                accepted_factor = factor;
                for (int j = 0; j < 6; ++j)
                    accepted_delta[j] = factor * delta[j];
                new_rms = rms_try;
                break;
            }
        }

        if (accepted_factor == 0.0)
        {
            std::cout << "    line search failed: no decreasing step found. "
                      << "Stopping." << std::endl;
            summary << iter << " " << current_rms << " 0";
            for (int j = 0; j < 6; ++j)
                summary << " 0";
            summary << "\n";
            break;
        }

        summary << iter << " " << current_rms << " " << accepted_factor;
        for (int j = 0; j < 6; ++j)
            summary << " " << accepted_delta[j];
        summary << "\n";

        for (int j = 0; j < 6; ++j)
            beta[j] += accepted_delta[j];

        current_rms = new_rms;
    }

    summary.close();
    kclear_c();
}