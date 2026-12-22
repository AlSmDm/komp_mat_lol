CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Ilibs -Imodules -Ilibs/cspice/include/ -Ilibs/sofa -Ilibs/SHTOOLS/include/
LDLIBS :=  ~/lib/libsofa_c.a ./libs/SHTOOLS/lib/libSHTOOLS.a -lfftw3 -llapack -lblas -lgfortran ./libs/cspice/lib/cspice.a -lm

OBJ_DIR := build
RES_DIR := results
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

PYTHON := python3
VENV := .venv
VENV_PYTHON := $(VENV)/bin/python
REQUIREMENTS := requirements.txt

.PHONY: all fullclean clean run debug venv plots clean-venv

all: $(BIN)

$(RES_DIR):
	mkdir -p $(RES_DIR)

$(BIN): $(OBJS)
	g++ $(CXXFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)

$(OBJ_DIR)/%.o: %.cpp
	@mkdir -p $(dir $@)
	g++ $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(DEPS)

run: $(RES_DIR) $(BIN)
	./$(BIN)

debug: CXXFLAGS += -g -O0 -DDEBUG
debug: fullclean all

clean:
	rm -rf $(OBJ_DIR) $(BIN)

fullclean:
	rm -rf $(OBJ_DIR) $(BIN)  $(RES_DIR)

$(VENV)/bin/python:
	$(PYTHON) -m venv $(VENV)

$(VENV)/.requirements-installed: $(VENV)/bin/python $(REQUIREMENTS)
	$(VENV_PYTHON) -m pip install --upgrade pip
	$(VENV_PYTHON) -m pip install -r $(REQUIREMENTS)
	touch $@

venv: $(VENV)/.requirements-installed

plots: venv
	-$(VENV_PYTHON) plots/model_error.py
	@echo "\n"
	-$(VENV_PYTHON) plots/light_time_error.py
	@echo "\n"
	-$(VENV_PYTHON) plots/doppler_error.py
	@echo "\n"
	-$(VENV_PYTHON) plots/plot_fit.py

clean-venv:
	rm -rf $(VENV)