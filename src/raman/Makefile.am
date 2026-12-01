include $(top_srcdir)/build-aux/programs.am

EXTRA_DIST = README.md

bin_PROGRAMS = raman-polarizability raman-response raman-spectrum

raman_polarizability_SOURCES = polarizability.cpp
raman_polarizability_CXXFLAGS = $(AM_CXXFLAGS) $(OPENMP_CXXFLAGS)
raman_response_SOURCES = response.cpp
raman_spectrum_SOURCES = spectrum.cpp
