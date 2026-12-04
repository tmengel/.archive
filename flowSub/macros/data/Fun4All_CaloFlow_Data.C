#ifndef FUN4ALL_CALOFLOW_DATA_C
#define FUN4ALL_CALOFLOW_DATA_C

#include <GlobalVariables.C>

#include <G4_CEmc_Spacal.C>
#include <G4_HcalIn_ref.C>
#include <G4_HcalOut_ref.C>
#include <G4_Input.C>

#include <HIJetReco.C>

#include <Calo_Calib.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <mbd/MbdReco.h>
#include <epd/EpdReco.h>
#include <zdcinfo/ZdcReco.h>
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexReco.h>
#include <centrality/CentralityReco.h>
#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/TriggerRunInfoReco.h>
#include <eventplaneinfo/EventPlaneReco.h>

#include <jetbase/JetReco.h>
#include <jetbase/TowerJetInput.h>

#include <jetbackground/CaloFlow.h>
#include <jetbackground/CaloFlowReco.h>
#include <jetbackground/CopyAndSubtractJets.h>
#include <jetbackground/DetermineTowerBackground.h>
#include <jetbackground/RetowerCEMC.h>

#include <myana/CaloFlowTree.h>
#include <myana/EventSelector.h>
#include <myana/MinBiasCut.h>
#include <myana/TriggerSelect.h>

#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libeventplaneinfo.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libmyana.so )

// Event-by-event calorimeter v2 in Au+Au data (one DST_CALOFITTING segment with its ZDC and sEPD
// partners), the data counterpart of macros/hijing/Fun4All_CaloFlow_Sim.C. Reconstruction up to the
// calibrated towers, sEPD event plane, vertex and centrality as in Fun4All_RhoSubDebug_Data.C;
// events: MB trigger (bit 10) and the MB classifier. Then the same CaloFlowReco instances as in sim
// (no truth, so no CaloFlow_Truth):
//   CaloFlow        internal, flow-aware jet rejection
//   CaloFlow_NoRej  no rejection
//   CaloFlow_Iter   iterative 2nd-iteration seeds, eta strips 0.4        [do_iter_seeds]
// psi2_mode 1 (sEPD, default) or 2 (calo). Every tree stores q2 per slot and the sEPD planes, so
// v2 for the other plane follows from the same tree.
void Fun4All_CaloFlow_Data(
    const int nEvents                 = 100,
    const std::string & infile_calo   = "DST_CALOFITTING_run2auau_pro001_pcdb001_v001-00054912-00000.root",
    const std::string & infile_zdc    = "DST_ZDC_RAW_run2auau_pro001_pcdb001_v001-00054912-00000.root",
    const std::string & infile_sepd   = "DST_SEPD_RAW_run2auau_pro001_pcdb001_v001-00054912-00000.root",
    const std::string & outfile       = "TREE_CALOFLOW_data.root",
    const int psi2_mode_input         = 1, // 1 sepd, 2 calo
    const bool do_iter_seeds          = true,
    const std::string & cdbtag        = "newcdbtag"
)
{
    int psi2_mode = CaloFlow::PSI2_SEPD;
    if ( psi2_mode_input == 2 ) { psi2_mode = CaloFlow::PSI2_CALO; }
    else if ( psi2_mode_input != 1 )
    {
        std::cout << "Fun4All_CaloFlow_Data: psi2_mode_input " << psi2_mode_input << " (1 sepd, 2 calo; no truth in data)" << std::endl;
        gSystem -> Exit( 1 );
    }

    Enable::VERBOSITY = 0;

    auto runseg = Fun4AllUtils::GetRunSegment( infile_calo );
    const int run_number = runseg.first;
    const int segment = runseg.second;
    std::cout << "Fun4All_CaloFlow_Data: run " << run_number << " segment " << segment << ", output " << outfile << std::endl;

    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    CDBInterface::instance() -> Verbosity( Enable::VERBOSITY );

    se -> registerSubsystem( new FlagHandler() );

    int ifile = 0;
    for ( const auto & infile : { infile_calo, infile_zdc, infile_sepd } )
    {
        std::cout << "  input " << ifile << ": " << infile << std::endl;
        auto * input = new Fun4AllDstInputManager( Form( "DSTINPUT_%d", ifile ) );
        input -> AddFile( infile );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );
        ++ifile;
    }

    const CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;

    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    se -> registerSubsystem( new TriggerRunInfoReco() );
    se -> registerSubsystem( new MbdReco() );

    auto * sepdbuilder = new CaloTowerBuilder( "SEPDBUILDER" );
    sepdbuilder -> set_detector_type( CaloTowerDefs::SEPD );
    sepdbuilder -> set_builder_type( buildertype );
    sepdbuilder -> set_processing_type( CaloWaveformProcessing::TEMPLATE );
    sepdbuilder -> set_nsamples( 12 );
    sepdbuilder -> set_offlineflag();
    se -> registerSubsystem( sepdbuilder );
    se -> registerSubsystem( new EpdReco() );

    auto * caZDC = new CaloTowerBuilder( "ZDCBUILDER" );
    caZDC -> set_detector_type( CaloTowerDefs::ZDC );
    caZDC -> set_builder_type( buildertype );
    caZDC -> set_processing_type( CaloWaveformProcessing::FAST );
    caZDC -> set_nsamples( 16 );
    caZDC -> set_offlineflag();
    se -> registerSubsystem( caZDC );
    auto * zdc = new ZdcReco();
    zdc -> set_zdc1_cut( 0.0 );
    zdc -> set_zdc2_cut( 0.0 );
    se -> registerSubsystem( zdc );

    se -> registerSubsystem( new GlobalVertexReco() );

    Process_Calo_Calib();

    auto * epreco = new EventPlaneReco();
    epreco -> set_inputNode( "TOWERINFO_CALIB_SEPD" );
    epreco -> set_EventPlaneInfoNodeName( "EventplaneinfoMap" );
    se -> registerSubsystem( epreco );

    se -> registerSubsystem( new MinimumBiasClassifier() );
    se -> registerSubsystem( new CentralityReco() );

    auto * rcemc = new RetowerCEMC();
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    se -> registerSubsystem( rcemc );

    // MB trigger and MB classifier, as Fun4All_RhoSubDebug_Data.C
    auto * es = new EventSelector();
    auto * tcut = new TriggerSelect();
    tcut -> SetPacket( 14001 );
    tcut -> SelectTrigger( 10 );
    es -> AddCut( tcut );
    auto * mbcut = new MinBiasCut();
    mbcut -> SetNodeName( "MinimumBiasInfo" );
    es -> AddCut( mbcut );
    es -> PrintCuts();
    se -> registerSubsystem( es );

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
    se -> registerSubsystem( make_flow( "CaloFlow", CaloFlowReco::REJECT_INTERNAL ) );
    flow_nodes.push_back( "CaloFlow" );
    se -> registerSubsystem( make_flow( "CaloFlow_NoRej", CaloFlowReco::REJECT_NONE ) );
    flow_nodes.push_back( "CaloFlow_NoRej" );
    if ( do_iter_seeds )
    {
        auto * cf = make_flow( "CaloFlow_Iter", CaloFlowReco::REJECT_EXTERNAL );
        cf -> add_exclusion_jets( "AntiKt_TowerInfo_HIRecoSeedsSub_r02", 0.0, 10.0, 2 );
        cf -> set_mask_shape( CaloFlow::MASK_ETASTRIP );
        cf -> set_mask_radius( 0.4 );
        se -> registerSubsystem( cf );
        flow_nodes.push_back( "CaloFlow_Iter" );
    }

    // ---- tree (no truth in data)
    auto * tree = new CaloFlowTree( outfile );
    tree -> set_segment( segment );
    tree -> set_vertex_type( GlobalVertex::MBD );
    tree -> set_eventplane_node( "EventplaneinfoMap" );
    tree -> set_hepmc_node( "" );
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

#endif // FUN4ALL_CALOFLOW_DATA_C
