#ifndef LIGHT_TIME_H
#define LIGHT_TIME_H

#include "EOP_getter.h"
#include "DSN_getter.h"
#include "double_double.h"
#include "vec.h"

template <typename T>
class cubic_spline;

double_double et2jd(double_double et);
double_double jd2et(double_double jd);
double_double jd2mjd(double_double jd);
double_double et2tt(double_double et);
double_double tt2et(const DSN_getter& dsn, const EOP_getter& eop, double_double tt, int station_id);
double_double tt2tai(double_double tt);
double_double tai2tt(double_double tai);

Vec<3> get_dsn_ssb_pos(const EOP_getter& eop, const DSN_getter& dsn, double_double et, int station_id);

struct LightTimeResult {
    double_double t1{};
    double_double tau12{};
    double_double t2{};
    double_double tau23{};
    double_double t3{};
    Vec<6> dt1{};
    Vec<6> dt2{};
    Vec<6> dtau12{};
    Vec<6> dtau23{};
    int uplink_iter{};
    int downlink_iter{};
};

LightTimeResult solve_light_time(const EOP_getter& eop,
                           const DSN_getter& dsn,
                           const cubic_spline<State>& mes_states,
                           int reciever_id,
                           int transmitter_id,
                           double_double t3,
                           double_double tol=1e-11,
                           int max_iter=50);

void light_time_check();

#endif