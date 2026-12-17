#ifndef INVERSE_FIT_H
#define INVERSE_FIT_H

#include "EOP_getter.h"
#include "DSN_getter.h"

struct Observation {
    double t3_et;
    double Tc;
    double ref_freq;
    double obs;
    int rec_id;
    int tr_id;
};

std::vector<Observation> load_observations(const EOP_getter &eop,
                                           const DSN_getter &dsn);

void run_inverse_fit();

#endif