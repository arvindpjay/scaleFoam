# T-01: Kinetic precipitation unit test — links PhreeqcRM only (no OpenFOAM)

PHREEQCRM_DIR = $(HOME)/scaleFoam/deps/PhreeqcRM/install

CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall
INCLUDES = -I$(PHREEQCRM_DIR)/include
LDFLAGS  = -L$(PHREEQCRM_DIR)/lib -Wl,-rpath,$(PHREEQCRM_DIR)/lib
LIBS     = -lPhreeqcRM

TARGET = t01_kinetics_batch
SRC    = t01_kinetics_batch.cpp

.PHONY: all clean run

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $< $(LDFLAGS) $(LIBS)

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) t01_results.csv
