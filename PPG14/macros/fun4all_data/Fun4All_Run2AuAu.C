#ifndef _FUN4ALL_RUN2AUAU_C_
#define _FUN4ALL_RUN2AUAU_C_

#include <Calo_Calib.C>

#include <HIJetReco.C>

#include <GlobalVariables.C>

#include <G4_ActsGeom.C>
#include <G4_Centrality.C>
#include <G4_Global.C>
#include <G4_Magnet.C>
#include <HIJetReco.C>
#include <Jet_QA.C>
#include <QA.C>
#include <Trkr_Reco.C>
#include <Trkr_RecoInit.C>
#include <Trkr_TpcReadoutInit.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllUtils.h>

#include <phool/recoConsts.h>

#include <mbd/MbdReco.h>
#include <epd/EpdReco.h>
#include <zdcinfo/ZdcReco.h>
#include <globalvertex/GlobalVertexReco.h>
#include <centrality/CentralityReco.h>
#include <calotrigger/MinimumBiasClassifier.h>

#include <tf03_tools/EventSelector.h>
#include <tf03_tools/MinBiasCut.h>
#include <tf03_tools/ZVertexCut.h>
#include <tf03_tools/TriggerSelect.h>
#include <tf03_tools/AnaTreev1.h>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )

R__LOAD_LIBRARY( libjetbase.so )

R__LOAD_LIBRARY( libtf03_tools.so )


TowerJetInput * GetTowerInput( const Jet::SRC src, const std::string & prefix = "TOWERINFO_CALIB"  ) 
{   
    auto * input = new TowerJetInput( src, prefix );
    input -> set_GlobalVertexType( GlobalVertex::MBD );
    return input;
}

void Fun4All_Run2AuAu ( 
    const int nEvents           = 100,
    const std::string & infile  = "DST_CALOFITTING_run2auau_pro001_pcdb001_v001-00054912-00000.root",
    const std::string & outfile = "output.root",
    const std::string & cdbtag  = "ProdA_2024"
)
{
    

    Enable::VERBOSITY = 0;

    auto runseg    = Fun4AllUtils::GetRunSegment( infile );
    int run_number = runseg.first;
    int segment    = runseg.second;
   
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );

    auto * cdb = CDBInterface::instance();
    cdb -> Verbosity( Enable::VERBOSITY );

    auto * flag = new FlagHandler();
    se -> registerSubsystem(flag);

    auto * input = new Fun4AllDstInputManager( "DSTINPUT" );
    input -> AddFile( infile );
    input -> Verbosity( Enable::VERBOSITY );
    se -> registerInputManager( input );

    CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    auto geoLocation = CDBInterface::instance() -> getUrl( "calo_geo" );
    ingeom -> AddFile( geoLocation );
    se -> registerInputManager( ingeom );

    // Global_Reco();

    auto * mbdreco = new MbdReco();
    se -> registerSubsystem( mbdreco );

    auto * caEPD = new CaloTowerBuilder( "SEPDBUILDER" );
    caEPD -> set_detector_type( CaloTowerDefs::SEPD );
    caEPD -> set_builder_type( CaloTowerDefs::kPRDFTowerv4 );
    caEPD -> set_processing_type( CaloWaveformProcessing::TEMPLATE );
    caEPD -> set_nsamples( 12 );
    caEPD -> set_offlineflag();
    se -> registerSubsystem( caEPD );

    auto * epdreco = new EpdReco();
    epdreco -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem(epdreco);
   
    // auto * caZDC = new CaloTowerBuilder( "ZDCBUILDER" );
    // caZDC -> set_detector_type( CaloTowerDefs::ZDC );
    // caZDC -> set_builder_type( CaloTowerDefs::kPRDFTowerv4 );
    // caZDC -> set_processing_type( CaloWaveformProcessing::FUNCFIT );
    // caZDC -> set_funcfit_type( 2 );
    // caZDC -> set_nsamples( 16 );
    // caZDC -> set_offlineflag();
    // se->registerSubsystem( caZDC );

    auto * zdcreco = new ZdcReco();
    zdcreco -> set_zdc1_cut( 0.0 );
    zdcreco -> set_zdc2_cut( 0.0 );
    se -> registerSubsystem( zdcreco );

    auto * gvertex = new GlobalVertexReco();
    se -> registerSubsystem( gvertex );

    // Centrality();

    Process_Calo_Calib(); 

    // auto * mb = new MinimumBiasClassifier();
    // mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    // mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    // mb -> Verbosity( Enable::VERBOSITY );
    // se -> registerSubsystem( mb );

    auto * cr = new CentralityReco( );
    // cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    // cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    // cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    cr -> Verbosity( Enable::VERBOSITY +2 );
    se -> registerSubsystem( cr );
    

    auto * rcemc = new RetowerCEMC(); 
    rcemc -> Verbosity( Enable::VERBOSITY );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( rcemc );

    auto * es = new EventSelector( );
    es -> Verbosity( Enable::VERBOSITY );

    auto * trigger = new TriggerSelect();
    trigger -> SetPacket( 14001 );
    trigger -> SelectTrigger( 10 );
    es -> AddCut( trigger );

    // auto * mbc = new MinBiasCut( );
    // mbc -> SetNodeName( "MinimumBiasInfo" );
    // es -> AddCut( mbc );

    es -> PrintCuts( );
    se -> registerSubsystem( es );


    auto * tjr = new JetReco( "TowerJetReco_Emb" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER, Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
    {
        tjr -> add_input( GetTowerInput( src , "TOWERINFO_CALIB" ) );
    }
    tjr -> add_algo( HIJETS::GetFJAlgo( 0.2 ), "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_Towers_r0%d", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );

    auto * dtb1 = new DetermineTowerBackground( "DetermineTowerBackground1_Emb" );
    dtb1 -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    dtb1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    dtb1 -> SetFlow( 0 );
    dtb1 -> SetSeedJetPt( 5.0 );
    dtb1 -> SetSeedJetD( 3.0 );
    dtb1 -> SetSeedMaxConst( 3.0 );
    dtb1 -> Verbosity( 0 );
    dtb1 -> UseReweighting( true );
    se -> registerSubsystem( dtb1 );

    auto * casj1 = new CopyAndSubtractJets( "CopyAndSubtractJets_Emb" );
    casj1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    casj1 -> SetFlowModulation( 0 );
    casj1 -> Verbosity( 0 );
    casj1 -> set_towerinfo( true );
    se -> registerSubsystem( casj1 );

    auto * dtb2 = new DetermineTowerBackground( "DetermineTowerBackground_Emb_Sub1" );
    dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    dtb2 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    dtb2 -> SetFlow( 0 );
    dtb2 -> SetSeedJetPt( 7.0 );
    dtb2 -> Verbosity( 0 );
    dtb2 -> UseReweighting( true );
    se -> registerSubsystem( dtb2 );

    auto * st1 = new SubtractTowers( "SubtractTowers_Emb" );
    st1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    st1 -> SetFlowModulation( 0 );
    st1 -> Verbosity( 0 );
    st1 -> set_towerinfo( true );
    se -> registerSubsystem( st1 );

    tjr = new JetReco( "TowerJetReco_Emb_Sub1" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_SUB1 , Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1 } )
    {
        tjr -> add_input( GetTowerInput( src , "TOWERINFO_CALIB" ) );
    }
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_Towers_r0%d_Sub1", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );
    
    auto * anaout = new AnaTreev1( outfile );
    anaout -> add_zvrtx_node( "GlobalVertexMap" );
    anaout -> add_mbd_node( "MbdOut" );
    anaout -> add_cent_node( "CentralityInfo" );
    anaout -> add_sub1jet_node( Form( "AntiKt_Towers_r03_Sub1" ) );
    anaout -> add_pythia_reco_node( Form( "AntiKt_Towers_r03" ) );
    anaout -> add_towerbkgd_v2_node( "TowerInfoBackground_Sub2" );
    anaout -> save_sumeT( "TOWERINFO_CALIB_CEMC_RETOWER", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT" );
    anaout -> Verbosity( Enable::VERBOSITY + 2 );
    se -> registerSubsystem( anaout );


    se -> run( nEvents );
    se -> End( );   
    se -> PrintTimer( );

    
    CDBInterface::instance() -> Print();
    delete se;

    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );

}

#endif