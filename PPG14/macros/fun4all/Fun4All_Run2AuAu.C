#ifndef _FUN4ALL_RUN2AUAU_C_
#define _FUN4ALL_RUN2AUAU_C_

#include <HIJetReco.C>
#include <Calo_Calib.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <mbd/MbdReco.h>
#include <epd/EpdReco.h>
#include <zdcinfo/ZdcReco.h>
#include <globalvertex/GlobalVertexReco.h>
#include <centrality/CentralityReco.h>

#include <calotrigger/MinimumBiasClassifier.h>
#include <calotrigger/TriggerRunInfoReco.h>

#include <eventselection/EventSelector.h>
#include <eventselection/LeadJetCut.h>
#include <eventselection/MinBiasCut.h>
#include <eventselection/TriggerSelect.h>
#include <eventselection/ZVertexCut.h>
#include <eventselection/MissingSebFilter.h>

#include <anatreewriter/TreeWriter.h>
#include <anatreewriter/SimTree.h>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libeventselection.so )
R__LOAD_LIBRARY( libanatreewriter.so )
R__LOAD_LIBRARY( libcalo_reco.so )

namespace HIJETS
{ 
    // additional params 
    float seed_D = 3;
    float seed_pT = 7.0;
    float seed_comp_Cut = 3.0;
    bool ReweightFlow = true;   
    std::vector< float > Rs = { 0.2, 0.3, 0.4, 0.5 }; 
    TowerJetInput * TowerInput (Jet::SRC src) {   
        auto input = new TowerJetInput(src, HIJETS::tower_prefix);
        input->set_GlobalVertexType(HIJETS::vertex_type);
        return input;
    };

    std::vector< Jet::SRC > raw_tower_inputs = {
        Jet::CEMC_TOWERINFO_RETOWER,
        Jet::HCALIN_TOWERINFO,
        Jet::HCALOUT_TOWERINFO
    };

    std::vector< Jet::SRC > sub_tower_inputs = {
        Jet::CEMC_TOWERINFO_SUB1,
        Jet::HCALIN_TOWERINFO_SUB1,
        Jet::HCALOUT_TOWERINFO_SUB1
    };

    std::string JetNode( const float R, const bool sub = true)
    {
        if (sub) {
            return Form("%s_TowerInfo_r0%d_Sub1", HIJETS::algo_prefix.c_str(), static_cast<int>(R * 10));
        } else {
            return Form("%s_TowerInfo_r0%d", HIJETS::algo_prefix.c_str(), static_cast<int>(R * 10));
        }
    };

    std::string RawSeedNode = "AntiKt_TowerInfo_HIRecoSeedsRaw_r02";

};

namespace SETTINGS
{
    bool IS_SIM = false;
    bool IS_DATA = false;
    bool FIT_WAVEFORMS = false;
    bool CALIBRATE_CALO = false;
};

void GetJets();
void CalcRho();

void Fun4All_Run2AuAu ( 
    const int nEvents = 100,
    const std::string & infile = "DST_CALOFITTING_run2auau_pro001_pcdb001_v001-00054912-00000.root",
    const std::string & outfile = "test_00054912-00000.root",
    const std::string & cdbtag = "newcdbtag"
)
{
    
    std::cout << "Fun4All" << std::endl;

    Enable::VERBOSITY = 0;
    Enable::HIJETS_VERBOSITY = 0;
    SETTINGS::IS_SIM = false;
    SETTINGS::IS_DATA = true;

    SETTINGS::FIT_WAVEFORMS = false; // no waveform fitting in this skimmer
    SETTINGS::CALIBRATE_CALO = true; // always calibrate calo
    HIJETS::tower_prefix = "TOWERINFO_CALIB";
    HIJETS::do_vertex_type = true;
    HIJETS::vertex_type = GlobalVertex::MBD;

    HIJETS::do_flow = 0.0;
    HIJETS::seed_comp_Cut = 3.0;
    HIJETS::seed_D = 3.0;
    HIJETS::seed_pT = 7.0;
    HIJETS::ReweightFlow = true; // doesn't matter do_flow is false

    HIJETS::Rs = { 0.2, 0.3, 0.4 };
    std::cout << "Fun4All_AuAuJets: Verbosity set to " << Enable::VERBOSITY << std::endl;
    std::cout << "Fun4All_AuAuJets: HIJETS::do_flow = " << HIJETS::do_flow << std::endl;
    std::cout << "IS_SIM = " << SETTINGS::IS_SIM << ", IS_DATA = " << SETTINGS::IS_DATA << std::endl;
   
    auto runseg = Fun4AllUtils::GetRunSegment( infile );
    int run_number = runseg.first;
    int segment = runseg.second;
   
    ////////////////////////////////////////
    // Fun4All
    auto se = Fun4AllServer::instance();
    se -> Verbosity( Enable::VERBOSITY  );

    auto rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    CDBInterface::instance( ) -> Verbosity( Enable::VERBOSITY );
    
    auto input = new Fun4AllDstInputManager( "DSTINPUT" );
    std::cout << "\tAdding input file: " << infile << std::endl;
    input -> AddFile( infile );
    input -> Verbosity( Enable::VERBOSITY );
    se -> registerInputManager( input );
    
    CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;
    auto ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    auto geoLocation = CDBInterface::instance() -> getUrl( "calo_geo" );
    ingeom -> AddFile( geoLocation );
    se -> registerInputManager( ingeom );

    
    Process_Calo_Calib(); 
    
    TriggerRunInfoReco *triggerruninforeco = new TriggerRunInfoReco();
    se->registerSubsystem(triggerruninforeco);

    auto mbdreco = new MbdReco();
    se -> registerSubsystem( mbdreco );

    CaloTowerBuilder *caZDC = new CaloTowerBuilder("ZDCBUILDER");
    caZDC->set_detector_type(CaloTowerDefs::ZDC);
    caZDC->set_builder_type(buildertype);
    caZDC->set_processing_type(CaloWaveformProcessing::FAST);
    caZDC->set_nsamples(16);
    caZDC->set_offlineflag();
    se->registerSubsystem(caZDC);

    auto zdcreco = new ZdcReco();
    // zdcreco -> set_zdc1_cut(0.0);
    // zdcreco -> set_zdc2_cut(0.0);
    se -> registerSubsystem( zdcreco );

    CaloTowerBuilder *caEPD = new CaloTowerBuilder("SEPDBUILDER");
    caEPD->set_detector_type(CaloTowerDefs::SEPD);
    caEPD->set_builder_type(buildertype);
    caEPD->set_processing_type(CaloWaveformProcessing::TEMPLATE);
    caEPD->set_nsamples(12);
    caEPD->set_offlineflag();
    se->registerSubsystem(caEPD);

    auto epdreco = new EpdReco();
    epdreco -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem(epdreco);

    auto gvertex = new GlobalVertexReco();
    se -> registerSubsystem( gvertex );


    auto rcemc = new RetowerCEMC(); 
    rcemc -> Verbosity( Enable::VERBOSITY );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 ); //fraction of retower that must be masked to mask the full retower
    // remc -> set_do_rescale( true );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( rcemc );

    auto ep = new EventPlaneReco();
    ep -> Verbosity( Enable::VERBOSITY );
    // ep -> set_isSim( SETTINGS::IS_SIM );
    // ep -> set_sepd_epreco( true );
    se -> registerSubsystem( ep );    

    auto mb = new MinimumBiasClassifier();
    if ( SETTINGS::IS_SIM ) {
        mb -> setIsSim( true );
        mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
        mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    }
    mb -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( mb );

    auto cr = new CentralityReco( );
    if ( SETTINGS::IS_SIM ) {
        cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
        cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
        cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    }
    cr -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( cr );

    // // event selection
    // auto es = new EventSelector( );
    // es -> Verbosity( Enable::VERBOSITY );
    // // if ( SETTINGS::IS_DATA ) {
    //     // auto trigger = new TriggerSelect();
    //     // trigger -> SetPacket( 14001 );
    //     // trigger -> SelectTrigger( 10 );
    //     // es -> AddCut( trigger );
    //     // auto msf = new MissingSebFilter( );
    //     // msf -> SetNodeNames( {
    //     //     "TOWERINFO_CALIB_CEMC_RETOWER",
    //     //     "TOWERINFO_CALIB_HCALIN",
    //     //     "TOWERINFO_CALIB_HCALOUT"
    //     //     } );
    //     // msf -> setThreshold( 1.0 / 16.0 ); // allow up to 90 dead channels in the ECal
    //     // msf->Verbosity( Enable::VERBOSITY );
    //     // es -> AddCut( msf );
    // }
    // // minimum bias only
    // // auto mbc = new MinBiasCut( );
    // // mbc -> SetNodeName( "MinimumBiasInfo" );
    // es -> AddCut( mbc );
  
    // es -> PrintCuts( );
    // se -> registerSubsystem( es );

    GetJets();
    CalcRho();

   


    auto anaout = new TreeWriter( outfile );
    anaout -> add_zvrtx_node ("GlobalVertexMap" );
    anaout -> add_cent_node ( "CentralityInfo" );
    anaout -> add_mbd_node ( "MbdOut" );
    anaout -> add_gl1_node ( "14001" );
    anaout -> add_sepd_node ( "TOWERINFO_CALIB_SEPD" );
    anaout -> add_cemc_node ( "TOWERINFO_CALIB_CEMC_RETOWER" );
    anaout -> add_hcalin_node ( "TOWERINFO_CALIB_HCALIN" );
    anaout -> add_hcalout_node ( "TOWERINFO_CALIB_HCALOUT" );
    // anaout -> add_cemc_sub1_node ( "TOWERINFO_CALIB_CEMC_RETOWER_SUB1" );
    // anaout -> add_hcalin_sub1_node ( "TOWERINFO_CALIB_HCALIN_SUB1" );
    // anaout -> add_hcalout_sub1_node ( "TOWERINFO_CALIB_HCALOUT_SUB1" );

    std::vector < std::string > rho_nodes = {
        "TowerRho_MULT_CEMC",
        "TowerRho_MULT_HCALIN",
        "TowerRho_MULT_HCALOUT",
        "TowerRho_MULT",
        "TowerRho_AREA_CEMC",
        "TowerRho_AREA_HCALIN",
        "TowerRho_AREA_HCALOUT",
        "TowerRho_AREA"
    };
    for ( const auto & node : rho_nodes ) { anaout -> add_rho_node ( node ); }

    anaout -> do_towerbkgd_nodes ( true );
    anaout -> add_rawseed_node ( "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );

    std::vector < std::string > rawjet_nodes = {
        // "AntiKt_TowerInfo_r02",
        "AntiKt_TowerInfo_r03",
        // "AntiKt_TowerInfo_r04"
    };
    for ( const auto & node : rawjet_nodes ) { anaout -> add_rawjet_node ( node ); }

    std::vector < std::string > sub1jet_nodes = {
        // "AntiKt_TowerInfo_r02_Sub1",
        "AntiKt_TowerInfo_r03_Sub1",
        // "AntiKt_TowerInfo_r04_Sub1",
        "AntiKt_TowerInfo_HIRecoSeedsSub_r02"
    };
    for ( const auto & node : sub1jet_nodes ) {  anaout -> add_sub1jet_node ( node ); }
            

    anaout -> Verbosity( Enable::VERBOSITY  );
    se -> registerSubsystem( anaout );

    // auto anaout = new SimTree( outfile );
    // anaout -> add_zvrtx_node ( "GlobalVertexMap" );
    // anaout -> add_cent_node ( "CentralityInfo" );
    // // anaout -> add_event_header ( "EventHeader" );
    // anaout -> add_sub1jet_node ( "AntiKt_TowerInfo_r03_Sub1" );
    // // anaout -> add_ep_info ( "EventplaneinfoMap" );
    // // anaout -> add_cemc_node ( "TOWERINFO_CALIB_CEMC_RETOWER" );
    // // anaout -> add_hcalin_node ( "TOWERINFO_CALIB_HCALIN" );
    // // anaout -> add_hcalout_node ( "TOWERINFO_CALIB_HCALOUT" );
    // // anaout -> do_towerbkgd( true );
    // anaout -> Verbosity( 0 );
    // se -> registerSubsystem( anaout );

    se -> run( nEvents );
    se -> End( );   
    se -> PrintTimer( );

    
    CDBInterface::instance() -> Print();
    delete se;

    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );

}

void GetJets()
{


    int verbosity = std::max( Enable::VERBOSITY, Enable::HIJETS_VERBOSITY );
   
    if ( verbosity > 0 ) {
        std::cout << "Starting GetJets" << std::endl;
    }

    auto se = Fun4AllServer::instance();
    
    auto towerjetreco = new JetReco( );
    for ( const auto & src : HIJETS::raw_tower_inputs ) { towerjetreco -> add_input( HIJETS::TowerInput( src ) ); }
    towerjetreco -> add_algo( HIJETS::GetFJAlgo(0.2) , HIJETS::RawSeedNode );
    towerjetreco -> set_algo_node( HIJETS::jet_node );
    towerjetreco -> set_input_node( "TOWER" );
    towerjetreco -> Verbosity( verbosity );
    se -> registerSubsystem( towerjetreco );

    auto dtb = new DetermineTowerBackground( );
    dtb -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    dtb -> SetFlow( HIJETS::do_flow );
    dtb -> SetSeedType( 0 );
    dtb -> SetSeedExclusionDR( 0.3 ); // don't exclude towers around seeds for the first background estimate
    dtb -> SetSeedJetD( HIJETS::seed_D );
    dtb -> SetSeedMaxConst( HIJETS::seed_comp_Cut );
    dtb -> UseReweighting( HIJETS::ReweightFlow );
    dtb -> Verbosity( verbosity ); 
    dtb -> set_towerNodePrefix( HIJETS::tower_prefix );
    se  -> registerSubsystem( dtb );

    auto casj = new CopyAndSubtractJets( );
    casj -> SetFlowModulation( HIJETS::do_flow );
    casj -> Verbosity( verbosity ); 
    casj -> set_towerinfo( true );
    casj -> set_towerNodePrefix( HIJETS::tower_prefix );
    se   -> registerSubsystem( casj );
    
    auto dtb2 = new DetermineTowerBackground( );
    dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    dtb2 -> SetFlow( HIJETS::do_flow );
    dtb2 -> SetSeedExclusionDR( 0.3 ); // exclude towers around subtracted seeds for the second background estimate
    dtb2 -> SetSeedType( 1 );
    dtb2 -> SetSeedJetPt( HIJETS::seed_pT );
    dtb2 -> Verbosity( verbosity );
    dtb2 -> UseReweighting( HIJETS::ReweightFlow );
    dtb2 -> set_towerNodePrefix( HIJETS::tower_prefix );
    se   -> registerSubsystem( dtb2 );
    
    auto st = new SubtractTowers( );
    st -> SetFlowModulation( HIJETS::do_flow );
    st -> Verbosity( verbosity );
    st -> set_towerinfo( true );
    st -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( st );

    towerjetreco = new JetReco( );
    for ( const auto & src : HIJETS::sub_tower_inputs ) { towerjetreco -> add_input( HIJETS::TowerInput( src ) ); }
    for ( const auto &R : HIJETS::Rs ) { towerjetreco -> add_algo( HIJETS::GetFJAlgo(R), HIJETS::JetNode(R, true) ); }
    towerjetreco -> set_algo_node( HIJETS::jet_node );
    towerjetreco -> set_input_node( "TOWER" );
    towerjetreco -> Verbosity( verbosity );
    se -> registerSubsystem( towerjetreco );

    towerjetreco = new JetReco( );
    for ( const auto & src : HIJETS::raw_tower_inputs ) { towerjetreco -> add_input( HIJETS::TowerInput( src ) ); }
    for ( const auto &R : HIJETS::Rs ) { towerjetreco -> add_algo( HIJETS::GetFJAlgo(R), HIJETS::JetNode(R, false) ); }
    towerjetreco -> set_algo_node( HIJETS::jet_node );
    towerjetreco -> set_input_node( "TOWER" );
    towerjetreco -> Verbosity( verbosity );
    se -> registerSubsystem( towerjetreco );

    if ( verbosity > 0 ) {
        std::cout << "Done GetJets." << std::endl;
    }
    return;

}

void CalcRho()
{
    if ( Enable::VERBOSITY > 0 ) 
    {
        std::cout << "Starting CalcRho" << std::endl;
    }
    auto se = Fun4AllServer::instance();

    auto towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_CEMC" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    se -> registerSubsystem( towRhoCalc );
    
    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALIN" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );  

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALOUT" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA_CEMC" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    se -> registerSubsystem( towRhoCalc );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA_HCALIN" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA_HCALOUT" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );
    
    towRhoCalc = new DetermineTowerRho();  
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    if ( Enable::VERBOSITY > 0 ) {
        std::cout << "Done CalcRho." << std::endl;
    }
    return;

}
 


#endif // _FUN4ALL_RUN2AUAU_C_
