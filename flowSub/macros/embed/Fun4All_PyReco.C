#ifndef FUN4ALL_PYRECO_C
#define FUN4ALL_PYRECO_C

#include <GlobalVariables.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbase/FastJetOptions.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <myana/JesTree.h>
#include <myana/PyoTowerMaker.h>

#include <TSystem.h>

#include <iostream>
#include <string>
#include <utility>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libmyana.so )

// PYTHIA-only reco jets of one embedding DST of Fun4All_EmbedCalo.C: towers = embedded - HIJING-only (PyoTowerMaker,
// |dE| < threshold set to 0), then the jet chain of HIJetReco (RetowerCEMC frac_cut 1, no rescale; TowerJetInput on
// the retowered EMCal + IHCal + OHCal, MBD vertex; anti-kT, FastJetAlgoSub as in HIJetReco) on those
// towers, R = 0.2 and 0.4. JesTree writes the event info, the truth jets of the DST and the PYTHIA-only jets.
void Fun4All_PyReco( const int nEvents = 0, const std::string & infile = "DST_EMBEDCALO_Jet20_sHijing_0_20fm-0000000031-000000-0.root", const std::string & outfile = "TREE_PYRECO.root", const float threshold = 0.03 )
{
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    Enable::CDB = true;
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", 31 );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );

    auto * in = new Fun4AllDstInputManager( "DSTin" );
    in -> AddFile( infile );
    se -> registerInputManager( in );
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    const std::string prefix = "TOWERINFO_CALIB_PYO";
    auto * pyo = new PyoTowerMaker();
    pyo -> set_threshold( threshold );
    pyo -> set_out_prefix( prefix );
    se -> registerSubsystem( pyo );

    auto * rcemc = new RetowerCEMC( "RetowerCEMC_Pyo" );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( prefix );
    se -> registerSubsystem( rcemc );

    auto * reco = new JetReco( "TowerJetReco_Pyo" );
    auto * incemc = new TowerJetInput( Jet::CEMC_TOWERINFO_RETOWER, prefix );
    auto * inihcal = new TowerJetInput( Jet::HCALIN_TOWERINFO, prefix );
    auto * inohcal = new TowerJetInput( Jet::HCALOUT_TOWERINFO, prefix );
    for ( auto * input : { incemc, inihcal, inohcal } )
    {
        input -> set_GlobalVertexType( GlobalVertex::MBD );
        reco -> add_input( input );
    }
    for ( const auto & [ r, tag ] : std::vector< std::pair< float, std::string > >{ { 0.2, "r02" }, { 0.4, "r04" } } )
    {
        reco -> add_algo( new FastJetAlgoSub( Jet::ANTIKT, r ), "AntiKt_Tower_" + tag + "_Pyo" );
    }
    reco -> set_algo_node( "ANTIKT" );
    reco -> set_input_node( "TOWER" );
    se -> registerSubsystem( reco );

    auto * tree = new JesTree( outfile );
    tree -> set_vertex_type( GlobalVertex::MBD );
    tree -> add_jets( "truth", "AntiKt_Truth_r04", 5 );
    tree -> add_jets( "truth_r02", "AntiKt_Truth_r02", 5 );
    tree -> add_jets( "pyo_r04", "AntiKt_Tower_r04_Pyo", 1 );
    tree -> add_jets( "pyo_r02", "AntiKt_Tower_r02_Pyo", 1 );
    se -> registerSubsystem( tree );

    se -> run( nEvents );
    se -> End();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif // FUN4ALL_PYRECO_C
