AUTOMAKE_OPTIONS = foreign

# JSTG03_DIR (source /sphenix/user/tmengel/jstg03/setup.sh): the jstg03 jetbackground (TowerRhoToBackground) before the release
AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(JSTG03_DIR)/install/include \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem`root-config --incdir`

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(JSTG03_DIR)/install/lib \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

lib_LTLIBRARIES = \
  librhoflow_io.la \
  librhoflow.la

pkginclude_HEADERS = \
  SubtractTowersFlowN.h \
  TowerFlowQn.h \
  TowerRhoFlowToBackground.h

ROOTDICTS = \
  TowerFlowQn_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = $(ROOTDICTS:.cc=_rdict.pcm)

librhoflow_io_la_SOURCES = \
  $(ROOTDICTS) \
  TowerFlowQn.cc

librhoflow_io_la_LIBADD = \
  -lphool

librhoflow_la_SOURCES = \
  SubtractTowersFlowN.cc \
  TowerRhoFlowToBackground.cc

librhoflow_la_LIBADD = \
  librhoflow_io.la \
  -lcalo_io \
  -lglobalvertex_io \
  -ljetbackground_io \
  -ljetbackground \
  -lfun4all \
  -lSubsysReco

%_Dict.cc: %.h %LinkDef.h
	rootcint -f $@ @CINTDEFS@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

%_Dict_rdict.pcm: %_Dict.cc ;

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals_rhoflow_io \
  testexternals_rhoflow

testexternals_rhoflow_io_SOURCES = testexternals.cc
testexternals_rhoflow_io_LDADD = librhoflow_io.la
testexternals_rhoflow_SOURCES = testexternals.cc
testexternals_rhoflow_LDADD = librhoflow.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
