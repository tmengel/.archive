#ifndef FUN4ALL_UECONE_SIM_C
#define FUN4ALL_UECONE_SIM_C

#include <GlobalVariables.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbackground/RetowerCEMC.h>

#include <myana/UEConeTree.h>

#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libmyana.so )

// Per-ring tower sums and random cones (UEConeTree), a friend of the UECompTree of the same segment
// (same inputs, same event order), for the pedestal checks of the background methods.
//   jet_flag <= 0: MB HIJING;  10 / 20 / 30: PYTHIA8 JetN embedded (cones kept > 0.8 from the two leading
//   R = 0.4 truth jets).
// Reads only DST_CALO_CLUSTER, DST_GLOBAL (vertex) and, for the jet samples, DST_TRUTH_JET.
void Fun4All_UECone_Sim(
    const int nEvents           = -1,
    const int segment           = 0,
    const int jet_flag          = -1,
    const std::string & outfile = "TREE_UECONE.root"
)
{
    const int run_number = 31;
    const bool is_mb = ( jet_flag <= 0 );
    std::cout << "Fun4All_UECone_Sim: " << ( is_mb ? std::string( "mb" ) : Form( "jet%d", jet_flag ) ) << ", segment " << segment
              << "\n  output " << outfile << std::endl;

    Enable::VERBOSITY = 0;
    Enable::CDB = true;
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );
    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );

    std::vector< std::string > dsttypes = { "DST_CALO_CLUSTER", "DST_GLOBAL" };
    if ( !is_mb )
    {
        dsttypes.push_back( "DST_TRUTH_JET" );
    }
    for ( const auto & DSTTPYE : dsttypes )
    {
        std::string infile = is_mb
            ? Form( "%s_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), run_number, segment )
            : Form( "%s_pythia8_Jet%d_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), jet_flag, run_number, segment );
        std::cout << "\tAdding input file: " << infile << std::endl;
        auto input = new Fun4AllDstInputManager( Form( "DSTINPUT_%s", DSTTPYE.c_str() ) );
        input -> AddFile( infile );
        se -> registerInputManager( input );
    }
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    auto * rcemc = new RetowerCEMC( "RetowerCEMC" );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    se -> registerSubsystem( rcemc );

    auto * tree = new UEConeTree( outfile );
    tree -> set_segment( segment );
    tree -> set_vertex_type( GlobalVertex::MBD );
    tree -> set_tower_prefix( "TOWERINFO_CALIB" );
    if ( !is_mb )
    {
        tree -> set_truth_jet_node( "AntiKt_Truth_r04", 0.8 );
    }
    se -> registerSubsystem( tree );

    se -> run( nEvents );
    se -> End();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif // FUN4ALL_UECONE_SIM_C
