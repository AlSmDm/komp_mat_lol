#ifndef LIGHT_TIME_H
#define LIGHT_TIME_H

#include "EOP_getter.h"
#include "DSN_getter.h"
#include "double_double.h"
#include "fit_types.h"

template <typename T>
class cubic_spline;

double_double et2jd(double_double et);
double_double jd2et(double_double jd);
double_double jd2mjd(double_double jd);
double_double et2tt(double et);
double_double tt2et(const DSN_getter& dsn, const EOP_getter& eop, double_double tt, int station_id);
double_double tt2tai(double_double tt);
double_double tai2tt(double_double tai);

Vec get_dsn_ssb_pos(const EOP_getter& eop, const DSN_getter& dsn, double et, int station_id);

struct LightTimeResult {
    double t1{};
    double tau12{};
    double t2{};
    double tau23{};
    double t3{};
    int uplink_iter{};
    int downlink_iter{};
};

struct LightTimeDeriv : LightTimeResult {
    Vec6 dt1{};
    Vec6 dt2{};
    Vec6 dtau12{};
    Vec6 dtau23{};
};

LightTimeResult solve_light_time(const EOP_getter& eop,
                           const DSN_getter& dsn,
                           const cubic_spline<Vec>& mes_states,
                           int reciever_id,
                           int transmitter_id,
                           double t3,
                           double tol=1e-11,
                           int max_iter=50);

LightTimeDeriv solve_light_time_deriv(
        const EOP_getter& eop,
        const DSN_getter& dsn,
        const cubic_spline<VariationalState>& aug_states,
        int receiver_id,
        int transmitter_id,
        double t3,
        double tol = 1e-11,
        int max_iter = 50);                           

void light_time_check();

#endif