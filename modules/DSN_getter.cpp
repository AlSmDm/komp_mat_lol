#include "DSN_getter.h"

#include <sstream>
#include <fstream>

void DSN_getter::initialize(const std::string& filename) {
    std::ifstream in(filename);
    if (!in)
        throw std::runtime_error("DSN terrestial position: cannot open " + filename);

    std::string line;

    while (std::getline(in, line)) {
        std::stringstream ss(line);

        std::string id_str;
        std::string diameter;
        std::string type;

        double x, y, z;
        double vx, vy, vz;

        if (!(ss >> id_str >> diameter >> type >> x >> y >> z >> vx >> vy >> vz))
            continue;

        states.emplace(std::stoi(id_str),
            State{{
                    x / 1000, 
                    y / 1000, 
                    z / 1000,
                },
                {
                    vx / 1000 / 365.25, 
                    vy / 1000 / 365.25, 
                    vz / 1000 / 365.25
                },
                {}
        });
    }

    initialized_ = true;
}

State DSN_getter::get_state(int id) const{
    if (!initialized_) {
        throw std::runtime_error("DSN_getter: not initialized\n");
    }
    return states.at(id);
}