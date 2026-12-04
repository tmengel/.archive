#ifndef FUN4ALL_AUAUJETS_SKIMMER_C
#define FUN4ALL_AUAUJETS_SKIMMER_C

#include <HIJetReco.C>
#include <QA.C> // I don't know why this is needed, but without it there is a shit ton of error output
#include "/sphenix/u/bseidlitz/work/macros/calibrations/calo/emcal_calib_y2/run2auau/hackedCaloCalib.C"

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

#include <underlyingevent/RandomConeTowerReco.h>

#include <caloreco/CaloTowerCalib.h>
#include <caloreco/CaloTowerStatus.h>
#include <caloreco/RawClusterBuilderTemplate.h>
#include <caloreco/RawClusterPositionCorrection.h>

#include <calib_emc_pi0/pi0EtaByEta.h>
#include <litecaloeval/LiteCaloEval.h>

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
R__LOAD_LIBRARY( libunderlyingevent.so )

R__LOAD_LIBRARY(libcalo_reco.so)
R__LOAD_LIBRARY(libLiteCaloEvalTowSlope.so)
R__LOAD_LIBRARY(libcalibCaloEmc_pi0.so)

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

    std::string JetNode( const float R, const bool sub = true){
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

void Fun4All_AuAuJets_Skimmer ( 
    const int nEvents = 100,
    const std::string & infile = "DST_CALOFITTING_run2auau_ana502_2024p022_v001-00054263-00000.root",
    const std::string & outfile = "DST_JETS_run2auau_ana502_2024p022_v001-00054263-00000.root",
    const std::string & cdbtag = "ProdA_2024",
    const int jetpTmin = 15
)
{
    
    std::cout << "Fun4All" << std::endl;
    ////////////////////////////////////////
    // settings
    Enable::VERBOSITY = 0;
    Enable::HIJETS_VERBOSITY = 0;
    SETTINGS::IS_SIM = false;
    SETTINGS::IS_DATA = true;

    SETTINGS::FIT_WAVEFORMS = false; // no waveform fitting in this skimmer
    SETTINGS::CALIBRATE_CALO = true; // always calibrate calo
    HIJETS::tower_prefix = "TOWERINFO_CALIB";
    HIJETS::do_vertex_type = true;
    HIJETS::vertex_type = GlobalVertex::MBD;

    HIJETS::do_flow =  false; // event plane w/ sEPD for simulation, no flow for data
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
    
    ////////////////////////////////////////
    // Input 

        auto input = new Fun4AllDstInputManager( "DSTINPUT" );
        std::cout << "\tAdding input file: " << infile << std::endl;
        input -> AddFile( infile );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );

    
    ////////////////////////////////////////
    // Reco

        CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;
        auto ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
        auto geoLocation = CDBInterface::instance() -> getUrl( "calo_geo" );
        ingeom -> AddFile( geoLocation );
        se -> registerInputManager( ingeom );

        if ( SETTINGS::CALIBRATE_CALO ) {
            Process_Calo_Calib();
        }
        
        if ( SETTINGS::IS_DATA ) {
            auto mbdreco = new MbdReco();
            se -> registerSubsystem( mbdreco );

            auto epdreco = new EpdReco();
            epdreco -> Verbosity( Enable::VERBOSITY );
            se -> registerSubsystem(epdreco);

            auto gvertex = new GlobalVertexReco();
            se -> registerSubsystem( gvertex );

            auto zdcreco = new ZdcReco();
            zdcreco -> set_zdc1_cut(0.0);
            zdcreco -> set_zdc2_cut(0.0);
            se -> registerSubsystem( zdcreco );
        }

        auto ep = new EventPlaneReco();
        ep -> Verbosity( Enable::VERBOSITY );
        ep -> set_isSim( SETTINGS::IS_SIM );
        ep -> set_sepd_epreco( true );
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

        // Clusters
        std::cout << "Building clusters" << std::endl;
        std::unique_ptr<RawClusterBuilderTemplate> ClusterBuilder = std::make_unique<RawClusterBuilderTemplate>("EmcRawClusterBuilderTemplate");
        ClusterBuilder->Detector("CEMC");
        ClusterBuilder->set_threshold_energy(0.07);  // for when using basic calibration
        std::string emc_prof = getenv("CALIBRATIONROOT");
        emc_prof += "/EmcProfile/CEMCprof_Thresh30MeV.root";
        ClusterBuilder->LoadProfile(emc_prof);
        ClusterBuilder->set_UseTowerInfo(1);  // to use towerinfo objects rather than old RawTower
        ClusterBuilder->setOutputClusterNodeName("CLUSTERINFO_CEMC");
        ClusterBuilder->set_UseAltZVertex(1);
        se->registerSubsystem(ClusterBuilder.release());

        GetJets();
        CalcRho();

    ////////////////////////////////////////
    // Analysis    
       
        ////////////////////////////////////////
        // event selector
           
            auto es = new EventSelector( );
            es -> Verbosity( Enable::VERBOSITY );

            if ( SETTINGS::IS_SIM ) {   
                /// Hook for pythia jets
                auto leadjetcut = new LeadJetCut( );
                leadjetcut -> SetNodeName( "AntiKt_Truth_r04" );
                if ( jetpTmin == 10 ) { leadjetcut -> SetRange( 10, 30) ;}
                if ( jetpTmin == 30 ) { leadjetcut -> SetRange( 30, 1000 ); }
                es -> AddCut( leadjetcut );
            }
            else 
            {
                auto trigger = new TriggerSelect();
                trigger -> SetPacket( 14001 );
                trigger -> SelectTrigger( 10 );
                es -> AddCut( trigger );

                // if ( jetpTmin > 0 ) {
                //     auto leadjetcut = new LeadJetCut( );
                //     leadjetcut -> SetNodeName( "AntiKt_TowerInfo_r03_Sub1" );
                //     leadjetcut -> SetRange( jetpTmin, 1000 ); // set the lead jet pT range
                //     es -> AddCut( leadjetcut );
                // }

                
            }

            auto msf = new MissingSebFilter( );
            msf -> SetNodeNames( {
                "TOWERINFO_CALIB_CEMC",
                "TOWERINFO_CALIB_HCALIN",
                "TOWERINFO_CALIB_HCALOUT"
                } );
            es -> AddCut( msf );
            
            /// minimum bias only
            auto mbc = new MinBiasCut( );
            mbc -> SetNodeName( "MinimumBiasInfo" );
            es -> AddCut( mbc );

            // z-vertex cut
            auto zvc = new ZVertexCut( 60, -60 );
            zvc -> SetNodeName( "GlobalVertexMap" );
            es -> AddCut( zvc );

            es -> PrintCuts( );
            se -> registerSubsystem( es );

 
            
    
        ////////////////////////////////////////


        ////////////////////////////////////////
        /// random cones
            rc->set_IntFlag( "PPG04RANDOMSEED", int( segment^run_number & 0xFFFFFFF ) );
            for ( const auto & R : HIJETS::Rs ) {
                auto rct = new RandomConeTowerReco();
                rct -> Verbosity( Enable::VERBOSITY );
                for ( const auto & src : HIJETS::raw_tower_inputs ) { rct -> add_input( src, HIJETS::tower_prefix ); }
                rct -> set_R( R );
                rct -> set_abs_eta( 1.0 - R ); // set abs eta based on R
                rct -> set_masked_threshold( 0.0 );   
                rct -> set_output_node( Form("RandomCone_r0%d", static_cast<int>(R * 10)) );
                se -> registerSubsystem( rct );

                rct = new RandomConeTowerReco();
                rct -> Verbosity( Enable::VERBOSITY );
                for ( const auto & src : HIJETS::sub_tower_inputs ) { rct -> add_input( src, HIJETS::tower_prefix ); }
                rct -> set_R( R );
                rct -> set_abs_eta( 1.0 - R );
                rct -> set_masked_threshold( 0.0 );
                rct -> set_output_node( Form("RandomCone_r0%d_Sub1", static_cast<int>(R * 10)) );
                se -> registerSubsystem( rct );
            }
        ////////////////////////////////////////
            
       
    ////////////////////////////////////////

    auto ca = new pi0EtaByEta("calomodulename", outfile);
    ca->set_timing_cut_width(16);  // does nothing currently
    ca->apply_vertex_cut(true);    // default
    ca->set_vertex_cut(20.);
    ca->set_pt1BaseClusCut(1.3);  // default
    ca->set_pt2BaseClusCut(0.7);  // default
    ca->set_NclusDeptFac(1.4);    // default
    ca->set_RunTowByTow(false);
    ca->set_reqTrig(false);
    ca->set_GlobalVertexType(GlobalVertex::MBD);
    ca->set_requireVertex(true);
    const std::string &fieldname = "CEMC_calib_ADC_to_ETower";
      std::string m_fieldname = fieldname;

    ca->set_calib_fieldname(m_fieldname);
    se->registerSubsystem(ca);

    // auto outjet = new Fun4AllDstOutputManager( "DSTOUTJETS", outfile );
    // se -> registerOutputManager( outjet );

    std::cout << "Run4All" << std::endl;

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
    
    auto rcemc = new RetowerCEMC(); 
    rcemc -> Verbosity( verbosity );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 0.5 ); //fraction of retower that must be masked to mask the full retower
    rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( rcemc );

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
    dtb -> SetSeedJetD( HIJETS::seed_D );
    dtb -> SetSeedMaxConst( HIJETS::seed_comp_Cut );
    dtb -> set_towerinfo( true );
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
    dtb2 -> SetSeedType( 1 );
    dtb2 -> SetSeedJetPt( HIJETS::seed_pT );
    dtb2 -> Verbosity( verbosity );
    dtb2 -> set_towerinfo( true );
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

#endif // FUN4ALL_AUAUJETS_SKIMMER_C
