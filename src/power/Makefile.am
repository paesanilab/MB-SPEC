include $(top_srcdir)/build-aux/programs.am

EXTRA_DIST = README.md

bin_PROGRAMS = power-response power-spectrum

power_response_SOURCES = response.cpp
power_response_CXXFLAGS = $(AM_CXXFLAGS) $(OPENMP_CXXFLAGS)
power_spectrum_SOURCES = spectrum.cpp
