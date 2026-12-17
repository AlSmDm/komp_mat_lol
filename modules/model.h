#ifndef MODEL_H
#define MODEL_H

#include <array>

#include "constants.h"
#include "vec.h"
#include "grav.h"
#include "cubic_spline.h"
#include "fit_types.h"

class Model {
private:
    ShGrav grav;
    bool srp_enabled_ = true;
    Vec comp_merc_acc_mods(Vec pos, double et);
    Vec comp_sun_pressure(Vec pos, double et);
    Vec eih(Vec pos, Vec vel, int index,
            const std::array<State, body_masses.size()>& states);

    void eih_jacobians(Vec pos, Vec vel, int index,
                       const std::array<State, body_masses.size()>& states,
                       Mat3& A, Mat3& B);

    void comp_merc_acc_mods_jacobian(Vec pos, double et, Mat3& A);
    void comp_sun_pressure_jacobian(Vec pos, double et, Mat3& A);

    State deriv(double et, const State& mes_state);
    VariationalState deriv_aug(double et, const VariationalState& y);

public:
    Model();
    static std::array<State, body_masses.size()> get_state(double et);
    static State referenceState(double et);
    void set_srp_enabled(bool v) { srp_enabled_ = v; }   
    bool get_srp_enabled() const { return srp_enabled_; }

    State rk8_step(double et, const State& mes_state, double h);
    VariationalState rk8_step_aug(double et, const VariationalState& y, double h);

    cubic_spline<Vec> build_orbit_spline(const State& mes0, double et0,
                                         double et_max, double h);
    cubic_spline<VariationalState>
    build_variational_spline(const VariationalState& y0,
                             double et0, double et_max, double h);
    cubic_spline<Vec> build_ref_orbit_spline(double et0, double et_max,
                                             double h);
    void model_check();
};

#endif