include $(top_srcdir)/build-aux/programs.am

AM_CPPFLAGS += -DUNITTEST_DIR='"$(abs_srcdir)"' \
               -DUNITTEST_BUILDDIR='"$(abs_builddir)"' \
               -DUNITTEST_BINDIR='"$(abs_top_builddir)/src"'

check_PROGRAMS = unittest-ir unittest-raman unittest-power unittest-sfg check-inputs check-historical
TESTS = $(check_PROGRAMS)
AM_TESTS_ENVIRONMENT = MB_SPEC_EXTENDED=1; export MB_SPEC_EXTENDED;

unittest_ir_SOURCES = unittest-ir.cpp
unittest_ir_LDADD = $(LDADD) $(LAPACKE_LIBS)
unittest_raman_SOURCES = unittest-raman.cpp
unittest_power_SOURCES = unittest-power.cpp
unittest_sfg_SOURCES = unittest-sfg.cpp
check_inputs_SOURCES = check-inputs.cpp
check_inputs_LDADD =
check_historical_SOURCES = check-historical.cpp
check_historical_LDADD =
noinst_HEADERS = test_support.h json_options.h

EXTRA_DIST = README.md generate_references.py reference_cases.py check-install.sh \
             inputs/ir.json inputs/raman.json inputs/power.json inputs/sfg.json inputs/fresnel.json \
             inputs/ir-quickstart.json \
             inputs/bulk-water.xyz inputs/bulk-water.lammpstrj \
             inputs/f-water.xyz inputs/f-water.lammpstrj \
             inputs/air-water.lammpstrj inputs/graphene-water.lammpstrj \
             inputs/alumina.xyz inputs/alumina.lammpstrj \
             references/ir.json references/raman.json references/power.json references/sfg.json

EXTRA_DIST += build-historical.sh \
              historical/inputs/fresnel.json \
              historical/inputs/generate-inputs.py \
              historical/inputs/ir.json \
              historical/inputs/power.json \
              historical/inputs/raman.json \
              historical/inputs/sfg.json \
              historical/inputs/water4-sfg.lammpstrj \
              historical/inputs/water4-vel.lammpstrj \
              historical/inputs/water4.xyz \
              historical/references/PROVENANCE \
              historical/references/ir/dipole.dat \
              historical/references/ir/response.dat \
              historical/references/ir/spectrum.dat \
              historical/references/power/response.dat \
              historical/references/power/spectrum.dat \
              historical/references/raman/polarizability.dat \
              historical/references/raman/response-iso.dat \
              historical/references/raman/response.dat \
              historical/references/raman/spectrum-iso.dat \
              historical/references/raman/spectrum.dat \
              historical/references/sfg/fresnel-ppp.dat \
              historical/references/sfg/fresnel-pss.dat \
              historical/references/sfg/fresnel-sps.dat \
              historical/references/sfg/fresnel-ssp.dat \
              historical/references/sfg/response-xxz.dat \
              historical/references/sfg/response-xzx.dat \
              historical/references/sfg/response-zzz.dat \
              historical/references/sfg/spectrum-xxz.dat \
              historical/references/sfg/spectrum-xzx.dat \
              historical/references/sfg/spectrum-zzz.dat

# Test runs retain diagnostics until the build tree is cleaned for distribution.
distclean-local:
	rm -rf .build/runs
