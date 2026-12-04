AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64 \
  -L$(ROOTSYS)/lib

pkginclude_HEADERS = \
  AnaTree.h \
  AnaTreev1.h \
  AnaUtils.h \
  CaloFlowTree.h \
  EventCut.h \
  EventCutReport.h \
  EventSelector.h \
  MinBiasCut.h \
  RhoEtaCalibLookup.h \
  RhoSubDebug.h \
  SimEpdGeom.h \
  TriggerSelect.h \
  UECompTree.h \
  UEConeTree.h \
  RhoOmitTree.h \
  TowerDumpTree.h \
  TowerInfoCopy.h \
  EmcFlowTree.h \
  EmbedQA.h \
  JesTree.h \
  PyoTowerMaker.h \
  NodeSizePrint.h \
  NodeRename.h \
  ZVertexCut.h 

lib_LTLIBRARIES = \
  libmyana.la

libmyana_la_SOURCES = \
  AnaTree.cc \
  AnaTreev1.cc \
  AnaUtils.cc \
  CaloFlowTree.cc \
  EventCutReport.cc \
  EventSelector.cc \
  MinBiasCut.cc \
  RhoSubDebug.cc \
  SimEpdGeom.cc \
  TriggerSelect.cc \
  UECompTree.cc \
  UEConeTree.cc \
  RhoOmitTree.cc \
  TowerDumpTree.cc \
  TowerInfoCopy.cc \
  EmcFlowTree.cc \
  EmbedQA.cc \
  JesTree.cc \
  PyoTowerMaker.cc \
  NodeSizePrint.cc \
  NodeRename.cc \
  ZVertexCut.cc 

libmyana_la_LIBADD = \
  -lfun4all \
  -lphool \
  -lcalo_io \
  -lcalotrigger_io \
  -lcentrality_io \
  -ljetbase \
  -ljetbackground_io \
  -ljetbackground \
  -lglobalvertex_io \
  -lglobalvertex \
  -lphhepmc_io \
  -lphhepmc \
  -lepd_io \
  -lmbd_io \
  -lphg4hit \
  -lSubsysReco \
  -lfastjet \
  -lfastjettools \
  -lEG


BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD   = libmyana.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
