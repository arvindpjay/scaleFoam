# T-03: Kern-Seaton removal unit test — no OpenFOAM, no PhreeqcRM
CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra
TARGET   = t03_kern_seaton
SRC      = t03_kern_seaton.cpp

.PHONY: all clean run
all: $(TARGET)
$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $<
run: $(TARGET)
	./$(TARGET)
clean:
	rm -f $(TARGET) t03_reference.csv
