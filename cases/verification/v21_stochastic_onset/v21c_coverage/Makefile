# V-21c: coverage arithmetic unit test.
#
# It compiles the SHIPPED header rather than a copy, so it needs OpenFOAM's
# scalar and List headers and the OpenFOAM library; PhreeqcRM is not involved.
CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra -DWM_DP -DWM_LABEL_SIZE=32 \
           -DNoRepository -Wno-old-style-cast
SRCDIR   = ../../../../src/scaleFoam
FOAMINC  = -I$(SRCDIR) \
           -I$(WM_PROJECT_DIR)/src/OpenFOAM/lnInclude \
           -I$(WM_PROJECT_DIR)/src/OSspecific/POSIX/lnInclude
FOAMLIB  = -L$(WM_PROJECT_DIR)/platforms/$(WM_OPTIONS)/lib -lOpenFOAM -ldl -lpthread

TARGET   = t_coverage
SRC      = t_coverage.cpp

.PHONY: all clean run
all: $(TARGET)
$(TARGET): $(SRC) $(SRCDIR)/fluid/stochasticOnset.H
	$(CXX) $(CXXFLAGS) $(FOAMINC) -o $@ $< $(FOAMLIB)
run: $(TARGET)
	./$(TARGET)
clean:
	rm -f $(TARGET) t_coverage_reference.csv
