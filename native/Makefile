CXX ?= c++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
VERSION ?= $(shell sed -n "s/^VERSION = '\(.*\)'/\1/p" ../mitoweaver/__init__.py)
LDLIBS ?= -pthread
ifeq ($(shell uname),Linux)
LDLIBS += -lstdc++fs
endif

mw-build: mw_build.cpp parallel_work.hpp
	$(CXX) $(CXXFLAGS) -DMW_VERSION='"$(VERSION)"' $(LDFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f mw-build
