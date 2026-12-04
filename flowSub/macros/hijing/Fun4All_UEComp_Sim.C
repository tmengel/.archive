#ifndef FUN4ALL_UECOMP_SIM_C
#define FUN4ALL_UECOMP_SIM_C

#include <GlobalVariables.C>

#include <HIJetReco.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <centrality/CentralityReco.h>
#include <calotrigger/MinimumBiasClassifier.h>

#include <eventplaneinfo/EventPlaneReco.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbase/Jet.h>
#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <jetbackground/CaloFlow.h>
#include <jetbackground/CaloFlowReco.h>
#include <jetbackground/CopyAndSubtractJets.h>
#include <jetbackground/DetermineTowerBackground.h>
#include <jetbackground/DetermineTowerRhoJstg.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbackground/TowerRho.h>
#include <jetbackground/TowerRhoToBackground.h>

#include <myana/SimEpdGeom.h>
#include <myana/UECompTree.h>

#include <TSystem.h>

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libeventplaneinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libmyana.so )

// Seeds, UE estimates and v2 of three background methods, side by side, in the central MDC2 run-31
// simulation (0-20 fm HIJING with the flow afterburner, no pileup; segment N of every sample holds the
// same HIJING events):
//   sample = "mb"                  : minimum-bias HIJING        (jet_flag <= 0)
//   sample = "jet10|jet20|jet30"   : PYTHIA8 JetN embedded       (jet_flag = 10, 20, 30)
//
// 1. Iterative method, nominal (HIJetReco.C MakeHITowerJets, do_flow = iter_flow, default 3 = sEPD):
//      R = 0.2 raw seeds -> DetermineTowerBackground (seed type 0: pT > 5, D > 3) -> CopyAndSubtractJets
//      -> DetermineTowerBackground (seed type 1: subtracted pT > 7). flowSub's DetermineTowerBackground
//      reads the seed-type-0 pT cut from SetSeedJetPt (default 7); master hard-codes 5, so 5 is set here.
//      A twin of the 2nd iteration with SetFlow(1) (same seeds, same strips) gives the calorimeter plane
//      and |q2|, so the iterative v2 can be projected on any plane (UECompTree).
// 2. Per-layer rho, as on coresoftware branch jstgtf03 (DetermineTowerRhoJstg = its DetermineTowerRho):
//      one instance per layer, MULT, kT R = 0.4, 2 hardest jets omitted, default jet acceptance;
//      TowerRhoToBackground -> TowerInfoBackground_Rho (no eta calibration, v2 = 0).
// 3. CaloFlow internal (flow-aware) rejection, with its UE model and seed windows; CaloFlow_NoRej as
//    the no-rejection reference.
// Output: one UECompTree per job (see src/myana/UECompTree.h for the branches).
void Fun4All_UEComp_Sim(
    const int nEvents                = -1,
    const int segment                = 0,
    const int jet_flag               = -1,
    const std::string & outfile      = "TREE_UECOMP.root",
    const int iter_flow              = 3,     // HIJETS::do_flow of the nominal iterative chain
    const bool do_pythia_towers      = true,  // embedded samples: embedded G4 energy per tower (reads DST_CALO_G4HIT)
    const float truth_jet_ptmin      = 3.0
)
{
    const int run_number             = 31;
    const std::string cdbtag         = "MDC2";
    const bool is_mb = ( jet_flag <= 0 );
    const std::string sample = is_mb ? std::string( "mb" ) : Form( "jet%d", jet_flag );
    if ( iter_flow < 0 || iter_flow > 3 )
    {
        std::cout << "Fun4All_UEComp_Sim: iter_flow must be 0-3 (HIJetReco do_flow)" << std::endl;
        gSystem -> Exit( 1 );
    }
    const bool pythia_towers = do_pythia_towers && !is_mb;
    std::cout << "Fun4All_UEComp_Sim: sample " << sample << ", segment " << segment << ", iterative do_flow = " << iter_flow
              << ( pythia_towers ? ", embedded tower energy on" : "" ) << "\n  output " << outfile << std::endl;

    Enable::VERBOSITY = 0;
    Enable::CDB = true;

    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    CDBInterface::instance() -> Verbosity( Enable::VERBOSITY );

    se -> registerSubsystem( new FlagHandler() );

    // ---- inputs, found through FROG
    std::vector< std::string > dsttypes = is_mb
        ? std::vector< std::string >{ "DST_CALO_CLUSTER", "DST_GLOBAL", "DST_MBD_EPD", "G4Hits" }
        : std::vector< std::string >{ "DST_CALO_CLUSTER", "DST_GLOBAL", "DST_MBD_EPD", "DST_TRUTH_G4HIT", "DST_TRUTH_JET" };
    if ( pythia_towers )
    {
        dsttypes.push_back( "DST_CALO_G4HIT" );
    }
    for ( const auto & DSTTPYE : dsttypes )
    {
        std::string infile = is_mb
            ? Form( "%s_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), run_number, segment )
            : Form( "%s_pythia8_Jet%d_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), jet_flag, run_number, segment );
        std::cout << "\tAdding input file: " << infile << std::endl;
        auto input = new Fun4AllDstInputManager( Form( "DSTINPUT_%s", DSTTPYE.c_str() ) );
        input -> AddFile( infile );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );
    }

    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    // ---- event characterization (no event is rejected)
    auto * mb = new MinimumBiasClassifier( "MinimumBiasClassifier" );
    mb -> setIsSim( true );
    mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    se -> registerSubsystem( mb );

    auto * cr = new CentralityReco( "CentralityReco" );
    cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    se -> registerSubsystem( cr );

    se -> registerSubsystem( new SimEpdGeom() );
    auto * epreco = new EventPlaneReco( "EventPlaneReco" );
    epreco -> set_inputNode( "TOWERINFO_CALIB_EPD" );
    se -> registerSubsystem( epreco );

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

    // ---- 1. iterative method, nominal
    {
        auto * tjr = new JetReco( "TowerJetReco_Seeds" );
        for ( const auto src : { Jet::CEMC_TOWERINFO_RETOWER, Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
        {
            tjr -> add_input( tower_input( src ) );
        }
        tjr -> add_algo( HIJETS::GetFJAlgo( 0.2 ), "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );
        tjr -> set_algo_node( "ANTIKT" );
        tjr -> set_input_node( "TOWER" );
        se -> registerSubsystem( tjr );

        auto * dtb1 = new DetermineTowerBackground( "DetermineTowerBackground_Iter1" );
        dtb1 -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
        dtb1 -> SetFlow( iter_flow );
        dtb1 -> SetSeedType( 0 );
        dtb1 -> SetSeedJetD( 3 );
        dtb1 -> SetSeedJetPt( 5 );  // master's hard-coded seed-type-0 cut
        dtb1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( dtb1 );

        auto * casj = new CopyAndSubtractJets( "CopyAndSubtractJets_Iter" );
        casj -> SetFlowModulation( iter_flow );
        casj -> set_towerinfo( true );
        casj -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( casj );

        auto * dtb2 = new DetermineTowerBackground( "DetermineTowerBackground_Iter2" );
        dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
        dtb2 -> SetFlow( iter_flow );
        dtb2 -> SetSeedType( 1 );
        dtb2 -> SetSeedJetPt( 7 );
        dtb2 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( dtb2 );

        // twin: same seeds and strips, calorimeter plane -> Psi_c and |q2|
        auto * dtb2c = new DetermineTowerBackground( "DetermineTowerBackground_Iter2_CaloPlane" );
        dtb2c -> SetBackgroundOutputName( "TowerInfoBackground_Sub2_CaloPlane" );
        dtb2c -> SetFlow( 1 );
        dtb2c -> SetSeedType( 1 );
        dtb2c -> SetSeedJetPt( 7 );
        dtb2c -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( dtb2c );
    }

    // ---- 2. per-layer rho (jstgtf03)
    const std::vector< std::pair< std::string, Jet::SRC > > rho_layers = {
        { "CEMC", Jet::CEMC_TOWERINFO_RETOWER }, { "HCALIN", Jet::HCALIN_TOWERINFO }, { "HCALOUT", Jet::HCALOUT_TOWERINFO } };
    std::vector< std::string > rho_nodes, rho_seed_nodes;
    for ( const auto & [ name, src ] : rho_layers )
    {
        const std::string node = "TowerRho_" + name + "_MULT";
        auto * dtr = new DetermineTowerRhoJstg( "DetermineTowerRhoJstg_" + name );
        dtr -> add_method( TowerRho::Method::MULT, node );
        dtr -> add_input( tower_input( src ) );
        se -> registerSubsystem( dtr );
        rho_nodes.push_back( node );
        rho_seed_nodes.push_back( node + "_SeedJets" );
    }
    auto * r2b = new TowerRhoToBackground( "TowerRhoToBackground" );
    r2b -> set_emcal_rho_node( rho_nodes[0] );
    r2b -> set_ihcal_rho_node( rho_nodes[1] );
    r2b -> set_ohcal_rho_node( rho_nodes[2] );
    r2b -> set_background_node( "TowerInfoBackground_Rho" );
    r2b -> set_vertex_type( GlobalVertex::MBD );
    se -> registerSubsystem( r2b );

    // ---- 3. CaloFlow
    for ( const auto & [ node, rejection ] : std::vector< std::pair< std::string, int > >{
              { "CaloFlow", CaloFlowReco::REJECT_INTERNAL }, { "CaloFlow_NoRej", CaloFlowReco::REJECT_NONE } } )
    {
        auto * cf = new CaloFlowReco( "CaloFlowReco_" + node );
        cf -> set_output_node( node );
        cf -> set_tower_prefix( "TOWERINFO_CALIB" );
        cf -> set_vertex_type( GlobalVertex::MBD );
        cf -> set_psi2_source( CaloFlow::PSI2_TRUTH );
        cf -> set_rejection( rejection );
        cf -> set_store_detail( rejection == CaloFlowReco::REJECT_INTERNAL );
        se -> registerSubsystem( cf );
    }

    // ---- tree
    auto * tree = new UECompTree( outfile );
    tree -> set_segment( segment );
    tree -> set_vertex_type( GlobalVertex::MBD );
    tree -> set_tower_prefix( "TOWERINFO_CALIB" );
    tree -> add_seed_set( "iter1", { "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" }, 1, "", Jet::PROPERTY::prop_SeedD );
    tree -> add_seed_set( "iter2", { "AntiKt_TowerInfo_HIRecoSeedsSub_r02" }, 2, "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );
    tree -> add_seed_set( "rho", rho_seed_nodes, 1, "", kPropSignedSumeT );
    tree -> add_background( "iter1_bkg", "TowerInfoBackground_Sub1" );
    tree -> add_background( "iter2_bkg", "TowerInfoBackground_Sub2" );
    tree -> add_background( "iter2c_bkg", "TowerInfoBackground_Sub2_CaloPlane" );
    tree -> add_background( "rho_bkg", "TowerInfoBackground_Rho" );
    tree -> set_iterative_v2_nodes( "TowerInfoBackground_Sub2", "TowerInfoBackground_Sub2_CaloPlane" );
    tree -> add_rho( "rho", rho_nodes );
    tree -> add_caloflow( "cf", "CaloFlow" );
    tree -> add_caloflow( "cfnorej", "CaloFlow_NoRej" );
    tree -> set_hepmc_node( "PHHepMCGenEventMap" );
    tree -> set_hijing_embedding_id( 0 );
    if ( !is_mb )
    {
        tree -> add_truth_jets( "tjet04", "AntiKt_Truth_r04", truth_jet_ptmin );
        tree -> add_truth_jets( "tjet02", "AntiKt_Truth_r02", truth_jet_ptmin );
    }
    tree -> set_pythia_towers( pythia_towers );
    se -> registerSubsystem( tree );

    se -> run( nEvents );
    se -> End();
    se -> PrintTimer();

    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif // FUN4ALL_UECOMP_SIM_C
