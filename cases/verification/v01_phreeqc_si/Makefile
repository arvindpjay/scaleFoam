# V-01: Calcite SI batch test — links PhreeqcRM only (no OpenFOAM)

PHREEQCRM_DIR = $(HOME)/scaleFoam/deps/PhreeqcRM/install

CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall
INCLUDES = -I$(PHREEQCRM_DIR)/include
LDFLAGS  = -L$(PHREEQCRM_DIR)/lib -Wl,-rpath,$(PHREEQCRM_DIR)/lib
LIBS     = -lPhreeqcRM

TARGET = v01_si_batch
SRC    = v01_si_batch.cpp

.PHONY: all clean run

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $< $(LDFLAGS) $(LIBS)

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) v01_results.csv
