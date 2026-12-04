#ifndef FUN4ALL_RHOOMIT_SIM_C
#define FUN4ALL_RHOOMIT_SIM_C

#include <GlobalVariables.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbase/Jet.h>
#include <jetbase/TowerJetInput.h>

#include <jetbackground/DetermineTowerRhoJstg.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbackground/TowerRho.h>

#include <myana/RhoOmitTree.h>

#include <TSystem.h>

#include <iostream>
#include <string>
#include <utility>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libmyana.so )

// Per-layer rho (DetermineTowerRhoJstg, MULT, kT R = 0.4, configured as in Fun4All_UEComp_Sim.C) for
// 0 ... 5 omitted hardest jets per layer (RhoOmitTree), a friend of the UECompTree of the same segment
// (same inputs, same event order).
//   jet_flag <= 0: MB HIJING;  10 / 20 / 30: PYTHIA8 JetN embedded.
// Reads only DST_CALO_CLUSTER and DST_GLOBAL (vertex).
void Fun4All_RhoOmit_Sim(
    const int nEvents           = -1,
    const int segment           = 0,
    const int jet_flag          = -1,
    const std::string & outfile = "TREE_RHOOMIT.root"
)
{
    const int run_number = 31;
    const bool is_mb = ( jet_flag <= 0 );
    const std::vector< int > omits = { 0, 1, 2, 3, 4, 5 };
    std::cout << "Fun4All_RhoOmit_Sim: " << ( is_mb ? std::string( "mb" ) : Form( "jet%d", jet_flag ) ) << ", segment " << segment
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

    for ( const std::string DSTTPYE : { "DST_CALO_CLUSTER", "DST_GLOBAL" } )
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

    auto tower_input = []( Jet::SRC src )
    {
        auto * in = new TowerJetInput( src, "TOWERINFO_CALIB" );
        in -> set_GlobalVertexType( GlobalVertex::MBD );
        return in;
    };

    const std::vector< std::pair< std::string, Jet::SRC > > rho_layers = {
        { "CEMC", Jet::CEMC_TOWERINFO_RETOWER }, { "HCALIN", Jet::HCALIN_TOWERINFO }, { "HCALOUT", Jet::HCALOUT_TOWERINFO } };

    auto * tree = new RhoOmitTree( outfile );
    tree -> set_segment( segment );
    for ( const int nomit : omits )
    {
        std::vector< std::string > nodes;
        for ( const auto & [ name, src ] : rho_layers )
        {
            const std::string node = Form( "TowerRho_%s_MULT_omit%d", name.c_str(), nomit );
            auto * dtr = new DetermineTowerRhoJstg( Form( "DetermineTowerRhoJstg_%s_omit%d", name.c_str(), nomit ) );
            dtr -> add_method( TowerRho::Method::MULT, node );
            dtr -> add_input( tower_input( src ) );
            dtr -> set_omit_nhardest( nomit );
            se -> registerSubsystem( dtr );
            nodes.push_back( node );
        }
        tree -> add_setting( nomit, nodes );
    }
    se -> registerSubsystem( tree );

    se -> run( nEvents );
    se -> End();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif // FUN4ALL_RHOOMIT_SIM_C
