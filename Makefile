CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Ilibs -Imodules -Ilibs/cspice/include/ -Ilibs/sofa -Ilibs/SHTOOLS/include/
LDLIBS :=  ~/lib/libsofa_c.a ./libs/SHTOOLS/lib/libSHTOOLS.a -lfftw3 -llapack -lblas -lgfortran ./libs/cspice/lib/cspice.a -lm

OBJ_DIR := build
BIN := kompmat

SRCS := main.cpp \
        modules/model.cpp \
        modules/light_time.cpp \
		modules/EOP_getter.cpp \
		modules/double_double.cpp \
		modules/DSN_getter.cpp \
		modules/ramp_reader.cpp \
		modules/inverse_fit.cpp \
		modules/two_way_doppler.cpp \
        libs/grav.cpp

OBJS := $(patsubst %.cpp,$(OBJ_DIR)/%.o,$(SRCS))

DEPS := $(OBJS:.o=.d)

.PHONY: all fullclean clean run debug

all: $(BIN)

$(BIN): $(OBJS)
	g++ $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

$(OBJ_DIR)/%.o: %.cpp
	@mkdir -p $(dir $@)
	g++ $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

run: $(BIN)
	./$(BIN)

debug: CXXFLAGS += -g -O0 -DDEBUG
debug: fullclean all

clean:
	rm -rf $(OBJ_DIR) $(BIN)

fullclean:
	rm -rf $(OBJ_DIR) $(BIN) *.csv *.png