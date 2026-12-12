SUBDIRS = src

EXTRA_DIST = \
    CITATION.cff \
    README.md \
    Installation.md \
    m4/README.md

# JSON configuration templates, installed to $(pkgdatadir)/json_template/.
nobase_dist_pkgdata_DATA = \
    json_template/ir.json \
    json_template/power.json \
    json_template/raman.json \
    json_template/sfg.json

installcheck-local:
	$(SHELL) "$(srcdir)/src/unittests/check-install.sh" "$(DESTDIR)$(bindir)" "$(DESTDIR)$(pkgdatadir)"
