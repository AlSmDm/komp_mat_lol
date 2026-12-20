#ifndef MODEL_H
#define MODEL_H

#include <array>

#include "constants.h"
#include "double_double.h"
#include "vec.h"
#include "grav.h"
#include "cubic_spline.h"

class Model {
private:
    ShGrav grav;
    Vec<3> comp_merc_acc_mods(Vec<3> pos, double et);
    std::pair<Vec<3>, Mat<3, 3>> comp_sun_pressure(Vec<3> pos, double_double et);
    std::pair<Vec<3>, Mat<3, 3>> eih(Vec<3> pos, Vec<3> vel, int index,
            const std::array<State, body_masses.size()>& states);
    State deriv(double_double et, const State& mes_state);

public:
    Model();
    static State spice_state(const char* target, const char* observer, double_double et);
    static std::array<State, body_masses.size()> get_state(double_double et);
    static State referenceState(double_double et);
    State rk8_step(double et, const State& mes_state, double h);
    cubic_spline<Vec<3>> build_orbit_spline(const State& mes0, double et0,
                                         double et_max, double h);
    cubic_spline<Vec<3>> build_ref_orbit_spline(double et0, double et_max,
                                             double h);
    cubic_spline<State> build_state_spline(const State& y0,
                                double et0, double et_max, double h);
    void model_check();
};

#endif