#ifndef FUN4ALL_MBDEPDGLOBAL_C
#define FUN4ALL_MBDEPDGLOBAL_C

// MBD and sEPD reconstruction and the global vertex of the central run-31 HIJING G4Hits segments that have no
// central DST_MBD_EPD / DST_GLOBAL (segments >= 15000), as the central passes (Fun4All_G4_MBD_EPD.C:
// MbdDigitization + MbdReco, PHG4EPDModuleReco; Fun4All_G4_Global.C: GlobalVertexReco), in one job and one output
// file per segment. Only the BBC and EPD hits, the truth container (MbdDigitization needs the primary vertex and the
// hit particles), the HepMC map and the headers are read.
//
//   root -l -b -q 'Fun4All_MbdEpdGlobal.C(nEvents, segment, "out.root")'
#include <GlobalVariables.C>

#include <G4_EPD.C>
#include <G4_Global.C>
#include <G4_Input.C>
#include <G4_Mbd.C>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllSyncManager.h>

#include <phool/recoConsts.h>

#include <TSystem.h>

#include <iostream>
#include <string>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libg4dst.so )

int Fun4All_MbdEpdGlobal(
    const int nEvents           = 0,
    const int segment           = 15000,
    const std::string & outfile = "DST_MBD_EPD_GLOBAL_test.root",
    const std::string & hijdir  = "/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/g4hits/run0031"
)
{
    const int run_number = 31;
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );
    se -> VerbosityDownscale( 100 );
    CDBInterface::instance() -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    Enable::CDB = true;
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    rc -> set_IntFlag( "RUNNUMBER", run_number );
    se -> getSyncManager() -> SegmentNumber( segment );

    auto * in = new Fun4AllDstInputManager( "DSTin0" );
    for ( const char * b : { "DST#TPC#G4HIT_TPC", "DST#MVTX#G4HIT_MVTX", "DST#INTT#G4HIT_INTT", "DST#MICROMEGAS#G4HIT_MICROMEGAS", "DST#G4HIT_BH_1",
                             "DST#CEMC#G4HIT_CEMC", "DST#HCALIN#G4HIT_HCALIN", "DST#HCALOUT#G4HIT_HCALOUT" } )
    {
        in -> BranchSelect( b, 0 );
    }
    in -> AddFile( Form( "%s/G4Hits_sHijing_0_20fm-%010d-%06d.root", hijdir.c_str(), run_number, segment ) );
    se -> registerInputManager( in );
    se -> registerSubsystem( new FlagHandler() );

    Enable::MBDRECO = true;
    Mbd_Reco();
    EPD_Tiles();
    Enable::GLOBAL_RECO = true;
    Global_Reco();

    auto * out = new Fun4AllDstOutputManager( "DSTOUT", outfile );
    for ( const char * node : { "Sync", "EventHeader", "MbdPmtContainer", "MbdOut", "MbdVertexMap", "TOWERINFO_SIM_EPD", "TOWERINFO_CALIB_EPD", "GlobalVertexMap" } )
    {
        out -> AddNode( node );
    }
    se -> registerOutputManager( out );

    se -> run( nEvents );
    se -> End();
    se -> PrintTimer();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
    return 0;
}

#endif // FUN4ALL_MBDEPDGLOBAL_C
