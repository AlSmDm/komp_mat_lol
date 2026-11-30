#ifndef DSN_GETTER
#define DSN_GETTER

#include "vec.h"

#include <map>
#include <string>

class DSN_getter {
    std::map<int, State> states;
    bool initialized_ = false;
public:
    DSN_getter() = default;
    void initialize(const std::string& filename);
    State get_state(int id) const;
};

#endif