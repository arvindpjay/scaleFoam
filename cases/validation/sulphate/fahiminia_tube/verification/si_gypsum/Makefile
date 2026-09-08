# F-18 verification 1: gypsum SI batch test - links PhreeqcRM only (no OpenFOAM)

PHREEQCRM_DIR = $(HOME)/scaleFoam/deps/PhreeqcRM/install

CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall
INCLUDES = -I$(PHREEQCRM_DIR)/include
LDFLAGS  = -L$(PHREEQCRM_DIR)/lib -Wl,-rpath,$(PHREEQCRM_DIR)/lib
LIBS     = -lPhreeqcRM

TARGET = si_batch
SRC    = si_batch.cpp

.PHONY: all clean run

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $< $(LDFLAGS) $(LIBS)

run: $(TARGET)
	./$(TARGET) ../../../../../../chemistry/phreeqc.dat si_gypsum_phreeqc.csv 6.45
	./$(TARGET) ../../../../../../chemistry/phreeqc.dat si_gypsum_phreeqc_1atm.csv 1.0
	./$(TARGET) $(HOME)/scaleFoam/deps/PhreeqcRM/src/database/pitzer.dat si_gypsum_pitzer.csv 6.45
	./$(TARGET) $(HOME)/scaleFoam/deps/PhreeqcRM/src/database/pitzer.dat si_gypsum_pitzer_1atm.csv 1.0

clean:
	rm -f $(TARGET) si_gypsum_*.csv
