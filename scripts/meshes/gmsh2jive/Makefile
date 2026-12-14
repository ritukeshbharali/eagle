CXX      ?= g++
CXXFLAGS ?= -std=c++11 -O2 -Wall -Wextra -pedantic

PROGRAMS = gmsh2jive

all: $(PROGRAMS)

%: %.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f $(PROGRAMS)

.PHONY: all clean
