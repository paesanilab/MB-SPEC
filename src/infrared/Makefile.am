include $(top_srcdir)/build-aux/programs.am

EXTRA_DIST = README.md

bin_PROGRAMS = ir-dipole ir-response ir-spectrum

ir_dipole_SOURCES = dipole.cpp
ir_dipole_CXXFLAGS = $(AM_CXXFLAGS) $(OPENMP_CXXFLAGS)
# The LTP2011 1B dipole surface inverts 3x3 rotations through LAPACKE (mat_tools).
ir_dipole_LDADD = $(LDADD) $(LAPACKE_LIBS)
ir_response_SOURCES = response.cpp
ir_spectrum_SOURCES = spectrum.cpp
