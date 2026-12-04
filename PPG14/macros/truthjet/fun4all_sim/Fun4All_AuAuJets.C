#ifndef _FUN4ALL_AUAUJETS_C_
#define _FUN4ALL_AUAUJETS_C_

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

#include <eventselection/EventSelector.h>
#include <eventselection/LeadJetCut.h>
#include <eventselection/MinBiasCut.h>
#include <eventselection/TriggerSelect.h>
#include <eventselection/ZVertexCut.h>
#include <eventselection/MissingSebFilter.h>

#include <anatreewriter/SimTree.h>

#include <calomanip/CaloManip.h>
#include <calomanip/CaloSpy.h>

#include <jetbackground/SubtractTowersRho.h>
// #include <jetbackground/DetermineTowerBackgroundv2.h>

#include <myana/AnaConf.h>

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
R__LOAD_LIBRARY( libcalomanip.so )
R__LOAD_LIBRARY( libmyana.so )

namespace HIJETS
{ 
    // additional params 
    float seed_D = 3;
    float seed_pT = 7.0;
    float seed_comp_Cut = 3.0;
    float DR_EXCL = 0.4;
    bool ReweightFlow = true;   
    std::vector< float > Rs = { 0.2, 0.3, 0.4, 0.5 }; 
    TowerJetInput * TowerInput (Jet::SRC src, std::string prefix = HIJETS::tower_prefix ) {   
        auto input = new TowerJetInput(src, prefix);
        input->set_GlobalVertexType(HIJETS::vertex_type);
        return input;
    };
    int psi2_mode = 0;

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

    // AntiKt_TowerInfo_HIRecoSeedsSub_r02
    // AnitKt_TowerInfo_HIRecoSeedsSub_r02
    std::string JetNode( const float R, const bool sub = true)
    {
        if (sub) {
            return Form("%s_TowerInfo_r0%d_Sub1", HIJETS::algo_prefix.c_str(), static_cast<int>(R * 10));
        } else {
            return Form("%s_TowerInfo_r0%d", HIJETS::algo_prefix.c_str(), static_cast<int>(R * 10));
        }
    };
    std::string JetNodeMult( const float R)
    {
        return Form("%s_TowerInfo_r0%d_MultSub", HIJETS::algo_prefix.c_str(), static_cast<int>(R * 10));
    };
    std::string JetNodeArea( const float R)
    {
        return Form("%s_TowerInfo_r0%d_AreaSub", HIJETS::algo_prefix.c_str(), static_cast<int>(R * 10));
    };


    std::string RawSeedNode = "AntiKt_TowerInfo_HIRecoSeedsRaw_r02";
    std::string Sub1SeedNode = "AntiKt_TowerInfo_HIRecoSeedsSub_r02";

};

namespace SETTINGS
{
    bool IS_SIM = false;
    bool IS_DATA = false;
    bool CALIBRATE_CALO = true;
    bool RESCALE_CALOS = false;
};

void GetJets();
void CalcRho();

void Fun4All_AuAuJets ( const std::string & conffile = "conftest.txt" )
{

    auto conf = new AnaConf();
    if ( !conf -> Load( conffile ) ) { std::cerr << "Failed to load config file: " << conffile << std::endl; return; }
    std::cout << "Fun4All" << std::endl;

    const int num_events            = conf -> GetInt( "num_events", -1 );
    const int run_number            = conf -> GetInt( "run_number", 31 );
    const int first_segment         = conf -> GetInt( "first_segment", 0 );
    const int num_segments          = conf -> GetInt( "num_segments", 1 );
    const int jet_flag              = conf -> GetInt( "jet_flag", 0 );
    const int ue_flow_flag          = conf -> GetInt( "ue_flow_flag", 0 );
    const int ue_psi2_flag          = conf -> GetInt( "ue_psi2_flag", 0 );
    const int upscale_calo_flag     = conf -> GetInt( "upscale_calo_flag", 0 );
    const float upscale_calo_factor = conf -> GetFloat( "upscale_calo_factor", 1.0f );
    auto jet_Rs                     = conf -> float_vectors[ "jet_R" ];

    std::string cdbtag              = conf -> GetString( "cdbtag", "" );
    std::string outfile             = conf -> GetString( "outfile", "test.root" );

    std::cout << "Configuration:" << std::endl;
    std::cout << "\tnum_events = " << num_events << std::endl;
    std::cout << "\trun_number = " << run_number << std::endl;
    std::cout << "\tfirst_segment = " << first_segment << std::endl;
    std::cout << "\tnum_segments = " << num_segments << std::endl;
    std::cout << "\tjet_flag = " << jet_flag << std::endl;
    std::cout << "\tue_flow_flag = " << ue_flow_flag << std::endl;
    std::cout << "\tue_psi2_flag = " << ue_psi2_flag << std::endl;
    std::cout << "\tupscale_calo_flag = " << upscale_calo_flag << std::endl;
    std::cout << "\tupscale_calo_factor = " << upscale_calo_factor << std::endl;
    for ( size_t i = 0; i < jet_Rs.size(); ++i )
    {
        std::cout << "\tjet_R[" << i << "] = " << jet_Rs[i] << std::endl;
    }


    SETTINGS::IS_SIM = ( run_number < 1000 );
    SETTINGS::IS_DATA = !SETTINGS::IS_SIM;
    SETTINGS::CALIBRATE_CALO = true;
    SETTINGS::RESCALE_CALOS = upscale_calo_flag > 0;
    std::cout << "\nSettings:" << std::endl;
    if ( cdbtag.empty() ) 
    {
        // defualt cdbtag based on sim vs data
        std::cout << "\t\tNo CDB tag specified. Using default based on run number: " << run_number << std::endl;
        if ( SETTINGS::IS_SIM ) 
        {
            cdbtag = "MDC2";
        }
        else
        {
            cdbtag = "ProdA_2024";
        }
    }
    std::cout << "\tCDB tag: " << cdbtag << std::endl;
    std::cout << "\tOutput file: " << outfile << std::endl;

    Enable::VERBOSITY           = conf -> GetInt( "verbosity", 0 );
    Enable::HIJETS_VERBOSITY    = conf -> GetInt( "hijets_verbosity", 0 );

    HIJETS::tower_prefix        = "TOWERINFO_CALIB";
    HIJETS::do_vertex_type      = true;
    HIJETS::vertex_type         = GlobalVertex::MBD;
    HIJETS::Rs                  = jet_Rs;

    // UE stuff
    HIJETS::do_flow             = ue_flow_flag;
    HIJETS::psi2_mode           = ue_psi2_flag;
    HIJETS::DR_EXCL             = conf -> GetFloat( "DR_EXCL", 0.4 );
    HIJETS::seed_comp_Cut       = conf -> GetFloat( "seed_comp_Cut", 3.0 );
    HIJETS::seed_D              = conf -> GetFloat( "seed_D", 3.0 );
    HIJETS::seed_pT             = conf -> GetFloat( "seed_pT", 7.0 );
    HIJETS::ReweightFlow        = true; // doesn't matter do_flow is false
    std::cout << "HIJETS settings:" << std::endl;
    std::cout << "\tdo_flow = " << HIJETS::do_flow << std::endl;
    std::cout << "\tpsi2_mode = " << HIJETS::psi2_mode << std::endl;
    std::cout << "\tDR_EXCL = " << HIJETS::DR_EXCL << std::endl;
    std::cout << "\tseed_comp_Cut = " << HIJETS::seed_comp_Cut << std::endl;
    std::cout << "\tseed_D = " << HIJETS::seed_D << std::endl;
    std::cout << "\tseed_pT = " << HIJETS::seed_pT << std::endl;
    
    
    // Fun4All
    auto se = Fun4AllServer::instance();
    se -> Verbosity( Enable::VERBOSITY  );

    auto rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    CDBInterface::instance( ) -> Verbosity( Enable::VERBOSITY );
    

    // for ( const auto & DSTTPYE : { "DST_CALO_CLUSTER", "DST_GLOBAL",  "DST_MBD_EPD" , "DST_TRUTH_JET"} ) //DST_TRUTH_G4HIT
    // {

    //     std::string infile = "";
    //     if ( jet_flag > 0 )
    //     {
    //         // embedded
    //         infile = Form( "%s_pythia8_Jet%d_sHijing_0_20fm-%010d-%06d.root", DSTTPYE, jet_flag, run_number, segment );
    //     }
    //     else
    //     {
    //         // no jets (mb hijing)
    //         auto infile = Form( "%s_sHijing_0_20fm-%010d-%06d.root", DSTTPYE, run_number, segment );
    //         if ( std::string(DSTTPYE) == "DST_TRUTH_JET" )
    //         {
    //             // sub out DST_TRUTH_JET for G4Hits since the truth jet node is only in the G4Hits files
    //             infile =Form( "G4Hits_sHijing_0_20fm-%010d-%06d.root", run_number, segment );
    //         }
    //     }
    //     std::cout << "\tAdding input file: " << infile << std::endl;
    //     auto input = new Fun4AllDstInputManager( Form( "DSTINPUT_%s", DSTTPYE ) );
    //     input -> AddFile( infile );
    //     input -> Verbosity( Enable::VERBOSITY );
    //     se -> registerInputManager( input );
    // }

    // // calo geometry from CDB
    // CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;

    // auto ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    // auto geoLocation = CDBInterface::instance() -> getUrl( "calo_geo" );
    // ingeom -> AddFile( geoLocation );
    // se -> registerInputManager( ingeom );
    
    // if ( SETTINGS::CALIBRATE_CALO ) 
    // { 
    //     Process_Calo_Calib(); 
    // }

    // if ( SETTINGS::RESCALE_CALOS )
    // {
    //     for ( const auto & layer : {"CEMC", "HCALIN", "HCALOUT"} )
    //     {
    //         auto cm = new CaloManip(Form("CaloRescale_%s", layer));
    //         auto input_node = HIJETS::tower_prefix + "_" + layer;
    //         auto org_node = HIJETS::tower_prefix + "_ORIGINAL_" + layer;
    //         std::cout << "CaloManip for " << layer << ": input node = " << input_node << ", original node = " << org_node << std::endl;
    //         cm -> setInput( input_node );
    //         cm -> scaleE( 1.11 );
    //         cm -> copyOriginal( true, org_node );
    //         cm -> Verbosity( Enable::VERBOSITY  );
    //         se -> registerSubsystem( cm );
    //     }
    // }

    // if ( SETTINGS::IS_DATA )  
    // {
    //     auto mbdreco = new MbdReco();
    //     se -> registerSubsystem( mbdreco );
      
    //     auto epdreco = new EpdReco();
    //     epdreco -> Verbosity( Enable::VERBOSITY );
    //     se -> registerSubsystem( epdreco );
      
    //     auto gvertex = new GlobalVertexReco();
    //     se -> registerSubsystem( gvertex );
      
    //     auto zdcreco = new ZdcReco();
    //     zdcreco -> set_zdc1_cut(0.0);
    //     zdcreco -> set_zdc2_cut(0.0);
    //     se -> registerSubsystem( zdcreco );
    // }

    // auto rcemc = new RetowerCEMC( ); 
    // rcemc -> set_towerinfo( true );
    // rcemc -> set_frac_cut( 0.5 ); 
    // rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    // rcemc -> Verbosity( Enable::VERBOSITY );
    // se -> registerSubsystem( rcemc );

    // if ( SETTINGS::RESCALE_CALOS  && false )
    // {
    //     auto rcemc2 = new RetowerCEMC( ); 
    //     rcemc2 -> set_towerinfo( true );
    //     rcemc2 -> set_frac_cut( 0.5 ); 
    //     rcemc2 -> set_towerNodePrefix( "TOWERINFO_CALIB_ORIGINAL" );
    //     rcemc2 -> Verbosity( Enable::VERBOSITY );
    //     se -> registerSubsystem( rcemc2 );
    // }

    // auto ep = new EventPlaneReco( );
    // ep -> Verbosity( Enable::VERBOSITY );
    // if ( SETTINGS::IS_SIM ) {
    //     ep -> set_inputNode( "TOWERINFO_CALIB_EPD" );
    // }
    // // ep -> set_isSim( SETTINGS::IS_SIM );
    // // ep -> set_sepd_epre/co( true );
    // se -> registerSubsystem( ep );    

    // auto mb = new MinimumBiasClassifier( );
    // mb -> Verbosity( Enable::VERBOSITY );
    // if ( SETTINGS::IS_SIM ) {
    //     mb -> setIsSim( true );
    //     mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    //     mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    // }
    // se -> registerSubsystem( mb );

    // auto cr = new CentralityReco( );
    // cr -> Verbosity( Enable::VERBOSITY );
    // if ( SETTINGS::IS_SIM ) {
    //     cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    //     cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    //     cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    // }
    // se -> registerSubsystem( cr );

    // auto es = new EventSelector( );
    // es -> Verbosity( Enable::VERBOSITY );

    // auto mbc = new MinBiasCut( );
    // mbc -> SetNodeName( "MinimumBiasInfo" );
    // es -> AddCut( mbc );

    // auto zvc = new ZVertexCut( 60, -60 );
    // zvc -> SetNodeName( "GlobalVertexMap" );
    // es -> AddCut( zvc );

    // es -> PrintCuts( );
    // se -> registerSubsystem( es );

    // GetJets();

    // // CalcRho();

    // if ( SETTINGS::RESCALE_CALOS && false )
    // { 
    //     auto cspy = new CaloSpy("calospy.root");
    //     cspy -> AddCaloNode( HIJETS::tower_prefix + "_CEMC_RETOWER" );
    //     cspy -> AddCaloNode( HIJETS::tower_prefix + "_HCALIN" );
    //     cspy -> AddCaloNode( HIJETS::tower_prefix + "_HCALOUT" );
    //     // cspy -> AddCaloNode( HIJETS::tower_prefix + "_ORIGINAL_CEMC_RETOWER" );
    //     // cspy -> AddCaloNode( HIJETS::tower_prefix + "_ORIGINAL_HCALIN" );
    //     // cspy -> AddCaloNode( HIJETS::tower_prefix + "_ORIGINAL_HCALOUT" );
    //     // cspy -> AddCaloNode( "MULTSUB_" + HIJETS::tower_prefix + "_CEMC" );
    //     cspy -> AddCaloNode( "MULTSUB_" + HIJETS::tower_prefix + "_HCALIN" );
    //     cspy -> AddCaloNode( "MULTSUB_" + HIJETS::tower_prefix + "_HCALOUT" );
    //     cspy -> AddCaloNode( "AREASUB_" + HIJETS::tower_prefix + "_CEMC_RETOWER" );
    //     cspy -> AddCaloNode( "AREASUB_" + HIJETS::tower_prefix + "_HCALIN" );
    //     cspy -> AddCaloNode( "AREASUB_" + HIJETS::tower_prefix + "_HCALOUT" );

    //     cspy -> Verbosity( Enable::VERBOSITY );
    //     se -> registerSubsystem( cspy );
    // }


    // auto anaout = new SimTree( outfile );
    // anaout -> add_zvrtx_node ( "GlobalVertexMap" );
    // anaout -> add_cent_node ( "CentralityInfo" );
    // anaout -> add_event_header ( "EventHeader" );
    // anaout -> add_sub1jet_node ( HIJETS::JetNode( 0.3, true ) );
    // anaout -> add_multjet_node ( HIJETS::JetNodeMult( 0.3 ) );
    // // anaout -> add_areajet_node ( HIJETS::JetNodeArea( 0.3 ) );
    // anaout -> add_rawjet_node ( HIJETS::JetNode( 0.3, false ) );
    // anaout -> add_truthnode ( "G4TruthInfo" );
    // anaout -> add_ep_info ( "EventplaneinfoMap" );
    // anaout -> do_towerbkgd( true );
    // anaout -> do_rho( true );
    // // if ( jet_flag > 0 )
    // // {
    // //    anaout -> add_truthjet_node ( Form( "AntiKt_Truth_r03" ) );
    // // }
    // anaout -> Verbosity( Enable::VERBOSITY  );
    // se -> registerSubsystem( anaout );


    se -> run( num_events );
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
    FastJetOptions fj_opts( {Jet::ANTIKT, 0.2, 0} );
    towerjetreco -> add_algo( new FastJetAlgoSub( fj_opts ) , HIJETS::RawSeedNode );
    towerjetreco -> set_algo_node( HIJETS::jet_node );
    towerjetreco -> set_input_node( "TOWER" );
    towerjetreco -> Verbosity( verbosity );
    se -> registerSubsystem( towerjetreco );

    // auto dtb = new DetermineTowerBackgroundv2( );
    // dtb -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    // dtb -> SetFlowMode( HIJETS::do_flow );
    // dtb -> SetPsi2Mode( HIJETS::psi2_mode );
    // dtb -> SetIHCAL_TowerInfoNode( "TOWERINFO_CALIB_HCALIN" );
    // dtb -> SetOHCAL_TowerInfoNode( "TOWERINFO_CALIB_HCALOUT" );
    // dtb -> SetCEMC_RetowerInfoNode( "TOWERINFO_CALIB_CEMC_RETOWER" );
    // dtb -> SetSeedJetName( HIJETS::RawSeedNode );
    // dtb -> SetSeedType( 0 );
    // dtb -> SetSeedJetPt( 5.0 );
    // dtb -> SetNOmitSeeds( 2 );
    // dtb -> Verbosity( 0 ); 
    // se  -> registerSubsystem( dtb );

    auto dtb = new DetermineTowerBackground( );
    dtb -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    dtb -> SetFlow( HIJETS::do_flow );
    // dtb -> SetSeedExclusionDR( HIJETS::DR_EXCL );
    // dtb -> SetOverwriteCaloV2( overwrite_cdb );
    dtb -> SetSeedType( 0 );
    dtb -> SetSeedJetPt( 5.0 );
    dtb -> SetSeedJetD( 3.0 );
    dtb -> SetSeedMaxConst( 3.0 );
    dtb -> Verbosity( 0 );
    dtb -> UseReweighting( HIJETS::ReweightFlow );
    dtb -> set_towerNodePrefix( HIJETS::tower_prefix );
    se   -> registerSubsystem( dtb );

    auto casj = new CopyAndSubtractJets( );
    casj -> SetFlowModulation( HIJETS::do_flow );
    casj -> set_rawseed_node( HIJETS::RawSeedNode );
    casj -> set_subseed_node( HIJETS::Sub1SeedNode );
    casj -> set_background_node( "TowerInfoBackground_Sub1" );
    casj -> set_jet_node( HIJETS::jet_node );
    casj -> set_input_node( "TOWER" );
    casj -> Verbosity( verbosity ); 
    casj -> set_towerinfo( true );
    casj -> set_towerNodePrefix( HIJETS::tower_prefix );
    se   -> registerSubsystem( casj );

    // auto dtb3 = new DetermineTowerBackgroundv2( "DetermineTowerBackground_Sub2" );
    // dtb3 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    // dtb3 -> SetFlowMode( HIJETS::do_flow );
    // dtb3 -> SetPsi2Mode( HIJETS::psi2_mode );
    // dtb3 -> SetIHCAL_TowerInfoNode( "TOWERINFO_CALIB_HCALIN" );
    // dtb3 -> SetOHCAL_TowerInfoNode( "TOWERINFO_CALIB_HCALOUT" );
    // dtb3 -> SetCEMC_RetowerInfoNode( "TOWERINFO_CALIB_CEMC_RETOWER" );
    // dtb3 -> SetSeedJetName( HIJETS::Sub1SeedNode );
    // dtb3 -> SetSeedType( 1 );
    // dtb3 -> SetSeedJetPt( 7.0 );
    // dtb3 -> SetNOmitSeeds( 2 );
    // dtb3 -> Verbosity( 0 );
    // se  -> registerSubsystem( dtb3 );
    
    auto dtb2 = new DetermineTowerBackground( );
    dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    dtb2 -> SetFlow( HIJETS::do_flow );
    // dtb2 -> SetSeedExclusionDR( HIJETS::DR_EXCL); 
    // dtb2 -> SetOverwriteCaloV2( overwrite_cdb );
    dtb2 -> SetSeedType( 1 );
    dtb2 -> SetSeedJetPt( 7.0 );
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

   
    auto towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_CEMC" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    // auto subrho = new SubtractTowersRho();    
    // subrho -> set_rhoNode("TowerRho_MULT_CEMC");
    // subrho -> add_targetTowerNode( "TOWERINFO_CALIB_CEMC" );
    // subrho -> set_subSuffix( "MULTSUB" );
    // subrho -> set_globalVertexType( HIJETS::vertex_type );
    // subrho -> Verbosity( verbosity );
    // se -> registerSubsystem( subrho );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALIN" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );  

    // subrho = new SubtractTowersRho();
    // subrho -> set_rhoNode("TowerRho_MULT_HCALIN");
    // subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALIN" );
    // subrho -> set_subSuffix( "MULTSUB" );
    // subrho -> set_globalVertexType( HIJETS::vertex_type );
    // subrho -> Verbosity( verbosity );
    // se -> registerSubsystem( subrho );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALOUT" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    // subrho = new SubtractTowersRho();
    // subrho -> set_rhoNode("TowerRho_MULT_HCALOUT");
    // subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALOUT" );
    // subrho -> set_subSuffix( "MULTSUB" );
    // subrho -> set_globalVertexType( HIJETS::vertex_type );
    // subrho -> Verbosity( verbosity );
    // se -> registerSubsystem( subrho );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA_CEMC" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    se -> registerSubsystem( towRhoCalc );

    // subrho = new SubtractTowersRho();
    // subrho -> set_rhoNode("TowerRho_AREA_CEMC");
    // subrho -> add_targetTowerNode( "TOWERINFO_CALIB_CEMC_RETOWER" );
    // subrho -> set_subSuffix( "AREASUB" );
    // subrho -> set_globalVertexType( HIJETS::vertex_type );
    // subrho -> Verbosity( verbosity  );
    // se -> registerSubsystem( subrho );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA_HCALIN" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    // subrho = new SubtractTowersRho();
    // subrho -> set_rhoNode("TowerRho_AREA_HCALIN");
    // subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALIN" );
    // subrho -> set_subSuffix( "AREASUB" );
    // subrho -> set_globalVertexType( HIJETS::vertex_type );
    // subrho -> Verbosity( verbosity );
    // se -> registerSubsystem( subrho );

    towRhoCalc = new DetermineTowerRho();
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA_HCALOUT" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    // subrho = new SubtractTowersRho();
    // subrho -> set_rhoNode("TowerRho_AREA_HCALOUT");
    // subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALOUT" );
    // subrho -> set_subSuffix( "AREASUB" );
    // subrho -> set_globalVertexType( HIJETS::vertex_type );
    // subrho -> Verbosity( verbosity );
    // se -> registerSubsystem( subrho );  

    towRhoCalc = new DetermineTowerRho();  
    towRhoCalc -> add_method( TowerRho::Method::AREA, "TowerRho_AREA" );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALIN_TOWERINFO ) );
    towRhoCalc -> add_tower_input( HIJETS::TowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( towRhoCalc );

    // reconstruct jets with mult-subtracted towers
    towerjetreco = new JetReco( );
    for ( const auto & src : { Jet::CEMC_TOWERINFO, Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } ) { towerjetreco -> add_input( HIJETS::TowerInput( src , "MULTSUB_" + HIJETS::tower_prefix ) ); }
    for ( const auto &R : HIJETS::Rs ) { towerjetreco -> add_algo( HIJETS::GetFJAlgo(R), HIJETS::JetNodeMult(R) ); }
    towerjetreco -> set_algo_node( HIJETS::jet_node );
    towerjetreco -> set_input_node( "TOWER" );
    towerjetreco -> Verbosity( verbosity );
    se -> registerSubsystem( towerjetreco );

    // area
    towerjetreco = new JetReco( );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER, Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } ) { towerjetreco -> add_input( HIJETS::TowerInput( src , "AREASUB_" + HIJETS::tower_prefix ) ); }
    for ( const auto &R : HIJETS::Rs ) { towerjetreco -> add_algo( HIJETS::GetFJAlgo(R), HIJETS::JetNodeArea(R) ); }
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

#endif // _FUN4ALL_AUAU_JETS_C
