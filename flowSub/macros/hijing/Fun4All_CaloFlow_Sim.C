#ifndef FUN4ALL_CALOFLOW_SIM_C
#define FUN4ALL_CALOFLOW_SIM_C

#include <GlobalVariables.C>

#include <HIJetReco.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <centrality/CentralityReco.h>
#include <calotrigger/MinimumBiasClassifier.h>

#include <eventplaneinfo/EventPlaneReco.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <jetbackground/CaloFlow.h>
#include <jetbackground/CaloFlowReco.h>
#include <jetbackground/CopyAndSubtractJets.h>
#include <jetbackground/DetermineTowerBackground.h>
#include <jetbackground/RetowerCEMC.h>

#include <myana/CaloFlowTree.h>
#include <myana/SimEpdGeom.h>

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

// Event-by-event calorimeter v2 in the central MDC2 run-31 simulation, 0-20 fm HIJING with
// the flow afterburner, no pileup:
//   sample = "mb"                  : minimum-bias HIJING
//   sample = "jet10|jet20|jet30"   : PYTHIA8 JetN embedded in the same HIJING events
// Segment N of every sample holds the same HIJING events (same event numbers, b and Psi_n),
// so the MB and embedded trees can be matched event by event (branches segment, evt).
//
// Inputs (found through FROG, one segment = 200 events):
//   DST_CALO_CLUSTER (towers), DST_GLOBAL (vertex), DST_MBD_EPD (MBD, sEPD towers),
//   truth HepMC (PHHepMCGenEventMap) from G4Hits (mb) or DST_TRUTH_G4HIT (embedded),
//   DST_TRUTH_JET (embedded; PYTHIA-only truth jets).
//
// CaloFlowReco instances, all measuring CEMC (retowered), HCALIN, HCALOUT and ALL with
// respect to the same Psi2 (psi2_source = "truth" | "sepd" | "calo"):
//   CaloFlow         internal, flow-aware jet rejection (the method under study)
//   CaloFlow_NoRej   no jet rejection (reference: the full non-flow contamination)
//   CaloFlow_Iter    exclusion from the iterative method's 2nd-iteration seeds
//                    (subtracted R=0.2 jets, pT > 7 GeV), eta strips |deta| < 0.4 as in
//                    DetermineTowerBackground's flow        [do_iter_seeds]
//   CaloFlow_Truth   exclusion of the truth (PYTHIA) R=0.4 jets with pT > 5 GeV, cones
//                    R = 0.4 -- the oracle                  [embedded samples only]
// Output: one tree (CaloFlowTree) per job.
void Fun4All_CaloFlow_Sim(
    const int nEvents                = -1,
    const int segment                = 0,
    const int jet_flag               = -1,
    const std::string & outfile      = "TREE_CALOFLOW.root",
    const int psi2_mode_input        = 0, // 0 truth, 1 sepd, 2 calo
    const bool do_iter_seeds         = true,
    const bool do_sepd               = true
)
{
    const int run_number             = 31;
    const std::string cdbtag       = "MDC2";
    std::string sample;
    if ( jet_flag <= 0 )
    {
        sample = "mb";
    }
    else
    {
        sample = Form( "jet%d", jet_flag );
    }

    const bool is_mb = ( sample == "mb" );
    int jet_pt = 0;
    if ( !is_mb )
    {
        if ( sample.rfind( "jet", 0 ) != 0 || ( jet_pt = std::atoi( sample.c_str() + 3 ) ) <= 0 )
        {
            std::cout << "Fun4All_CaloFlow_Sim: unknown sample " << sample << " (mb, jet10, jet20, jet30)" << std::endl;
            gSystem -> Exit( 1 );
        }
    }

    std::string psi2_source;
    int psi2_mode = CaloFlow::PSI2_TRUTH;
    if ( psi2_mode_input == 0 ) { psi2_source = "truth"; psi2_mode = CaloFlow::PSI2_TRUTH; }
    else if ( psi2_mode_input == 1 ) { psi2_source = "sepd"; psi2_mode = CaloFlow::PSI2_SEPD; }
    else if ( psi2_mode_input == 2 ) { psi2_source = "calo"; psi2_mode = CaloFlow::PSI2_CALO; }
    else
    {
        std::cout << "Fun4All_CaloFlow_Sim: unknown psi2_mode_input " << psi2_mode_input << " (0 truth, 1 sepd, 2 calo)" << std::endl;
        gSystem -> Exit( 1 );
    }
    if ( psi2_mode == CaloFlow::PSI2_SEPD && !do_sepd )
    {
        std::cout << "Fun4All_CaloFlow_Sim: psi2_source = sepd needs do_sepd = true" << std::endl;
        gSystem -> Exit( 1 );
    }

    // ---- input files
    std::cout << "Fun4All_CaloFlow_Sim: sample " << sample << ", segment " << segment
              << ", Psi2 from " << psi2_source << "\n  output " << outfile << std::endl;

    Enable::VERBOSITY = 0;
    Enable::CDB = true;

    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    CDBInterface::instance() -> Verbosity( Enable::VERBOSITY );

    se -> registerSubsystem( new FlagHandler() );

    // inputs found through FROG, as in Fun4All_UEScaling_Pass2.C
    const std::vector< std::string > dsttypes = is_mb
        ? std::vector< std::string >{ "DST_CALO_CLUSTER", "DST_GLOBAL", "DST_MBD_EPD", "G4Hits" }
        : std::vector< std::string >{ "DST_CALO_CLUSTER", "DST_GLOBAL", "DST_MBD_EPD", "DST_TRUTH_G4HIT", "DST_TRUTH_JET" };
    for ( const auto & DSTTPYE : dsttypes )
    {
        std::string infile = is_mb
            ? Form( "%s_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), run_number, segment )
            : Form( "%s_pythia8_Jet%d_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), jet_pt, run_number, segment );
        std::cout << "\tAdding input file: " << infile << std::endl;
        auto input = new Fun4AllDstInputManager( Form( "DSTINPUT_%s", DSTTPYE.c_str() ) );
        input -> AddFile( infile );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );
    }

    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    // ---- event characterization (no event is rejected: flags go to the tree)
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

    if ( do_sepd )
    {
        // EventPlaneReco takes the CDB SEPD_EventPlaneCalib (one exists for sHijing_0_20fm run 31).
        // SimEpdGeom provides TOWERGEOM_EPD in case the input RUN nodes lack it.
        se -> registerSubsystem( new SimEpdGeom() );
        auto * epreco = new EventPlaneReco( "EventPlaneReco" );
        epreco -> set_inputNode( "TOWERINFO_CALIB_EPD" );
        se -> registerSubsystem( epreco );
    }

    auto * rcemc = new RetowerCEMC( "RetowerCEMC" );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    se -> registerSubsystem( rcemc );

    // ---- the iterative method's seeds (HIJetReco.C chain, flow off), for CaloFlow_Iter
    if ( do_iter_seeds )
    {
        auto * tjr = new JetReco( "TowerJetReco_Seeds" );
        for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER, Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
        {
            auto * input = new TowerJetInput( src, "TOWERINFO_CALIB" );
            input -> set_GlobalVertexType( GlobalVertex::MBD );
            tjr -> add_input( input );
        }
        tjr -> add_algo( HIJETS::GetFJAlgo( 0.2 ), "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );
        tjr -> set_algo_node( "ANTIKT" );
        tjr -> set_input_node( "TOWER" );
        se -> registerSubsystem( tjr );

        auto * dtb1 = new DetermineTowerBackground( "DetermineTowerBackground_Iter1" );
        dtb1 -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
        dtb1 -> SetFlow( 0 );
        dtb1 -> SetSeedType( 0 );
        dtb1 -> SetSeedJetD( 3 );
        dtb1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( dtb1 );

        auto * casj = new CopyAndSubtractJets( "CopyAndSubtractJets_Iter" );
        casj -> SetFlowModulation( 0 );
        casj -> set_towerinfo( true );
        casj -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( casj );

        auto * dtb2 = new DetermineTowerBackground( "DetermineTowerBackground_Iter2" );
        dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
        dtb2 -> SetFlow( 0 );
        dtb2 -> SetSeedType( 1 );
        dtb2 -> SetSeedJetPt( 7 );
        dtb2 -> set_jetnode( "AntiKt_TowerInfo_HIRecoSeedsSub_r02" );
        dtb2 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
        se -> registerSubsystem( dtb2 );
    }

    // ---- calorimeter v2
    auto make_flow = [&]( const std::string & node, const int rejection )
    {
        auto * cf = new CaloFlowReco( "CaloFlowReco_" + node );
        cf -> set_output_node( node );
        cf -> set_tower_prefix( "TOWERINFO_CALIB" );
        cf -> set_vertex_type( GlobalVertex::MBD );
        cf -> set_psi2_source( psi2_mode );
        cf -> set_rejection( rejection );
        return cf;
    };

    std::vector< std::string > flow_nodes;

    auto * cf = make_flow( "CaloFlow", CaloFlowReco::REJECT_INTERNAL );
    se -> registerSubsystem( cf );
    flow_nodes.push_back( "CaloFlow" );

    cf = make_flow( "CaloFlow_NoRej", CaloFlowReco::REJECT_NONE );
    se -> registerSubsystem( cf );
    flow_nodes.push_back( "CaloFlow_NoRej" );

    if ( do_iter_seeds )
    {
        cf = make_flow( "CaloFlow_Iter", CaloFlowReco::REJECT_EXTERNAL );
        cf -> add_exclusion_jets( "AntiKt_TowerInfo_HIRecoSeedsSub_r02", 0.0, 10.0, 2 );
        cf -> set_mask_shape( CaloFlow::MASK_ETASTRIP );
        cf -> set_mask_radius( 0.4 );
        se -> registerSubsystem( cf );
        flow_nodes.push_back( "CaloFlow_Iter" );
    }

    if ( !is_mb )
    {
        cf = make_flow( "CaloFlow_Truth", CaloFlowReco::REJECT_EXTERNAL );
        cf -> add_exclusion_jets( "AntiKt_Truth_r04", 5.0 );
        se -> registerSubsystem( cf );
        flow_nodes.push_back( "CaloFlow_Truth" );
    }

    // ---- tree
    auto * tree = new CaloFlowTree( outfile );
    tree -> set_segment( segment );
    tree -> set_vertex_type( GlobalVertex::MBD );
    tree -> set_eventplane_node( do_sepd ? "EventplaneinfoMap" : "" );
    tree -> set_hepmc_node( "PHHepMCGenEventMap" );
    tree -> set_hijing_embedding_id( 0 );
    if ( !is_mb )
    {
        tree -> set_truth_jet_node( "AntiKt_Truth_r04", 5.0 );
    }
    for ( const auto & node : flow_nodes )
    {
        tree -> add_caloflow_node( node );
    }
    se -> registerSubsystem( tree );

    se -> run( nEvents );
    se -> End();
    se -> PrintTimer();

    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif // FUN4ALL_CALOFLOW_SIM_C
