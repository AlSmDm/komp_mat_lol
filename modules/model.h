#ifndef MODEL_H
#define MODEL_H

#include <array>

#include "constants.h"
#include "vec.h"
#include "grav.h"
#include "cubic_spline.h"

class Model {
private:
    ShGrav grav;
    bool srp_enabled_ = true;
    Vec comp_merc_acc_mods(Vec pos, double et);
    std::pair<Vec, Mat<3, 3>> comp_sun_pressure(Vec pos, double et);
    std::pair<Vec, Mat<3, 3>> eih(Vec pos, Vec vel, int index,
            const std::array<State, body_masses.size()>& states);
    State deriv(double et, const State& mes_state);

public:
    Model();
    static std::array<State, body_masses.size()> get_state(double et);
    static State referenceState(double et);
    State rk8_step(double et, const State& mes_state, double h);
    cubic_spline<Vec> build_orbit_spline(const State& mes0, double et0,
                                         double et_max, double h);
    cubic_spline<Vec> build_ref_orbit_spline(double et0, double et_max,
                                             double h);
    cubic_spline<State> build_state_spline(const State& y0,
                                double et0, double et_max, double h);
    void model_check();
};

#endif