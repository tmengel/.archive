#ifndef FUN4ALL_AUAUJETS_SIM_C
#define FUN4ALL_AUAUJETS_SIM_C

#include <Calo_Calib.C>
#include <HIJetReco.C>
#include <QA.C> // I don't know why this is needed, but without it there is a shit ton of error output

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>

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
#include <eventselection/ZVertexCut.h>
#include <eventselection/MissingSebFilter.h>

#include <underlyingevent/RandomConeTowerReco.h>

#include <anatreewriter/AnaTreeWriter.h>

#include <calomanip/CaloSpy.h>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )

R__LOAD_LIBRARY( libcalomanip.so )
R__LOAD_LIBRARY( libeventselection.so )
R__LOAD_LIBRARY( libunderlyingevent.so )
R__LOAD_LIBRARY( libanatreewriter.so )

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

void Fun4All_AuAuJets_Sim ( 
    const int nEvents = -1,
    const int segment = 0,
    const int run_number = 30,
    const int jetpTmin = 30,
    const std::string & outfile = "AnaTree_pythia8_Jet10_sHijing_0_20fm_50kHz_bkg_0_20fm-0000000023-000000.root",
    const std::string & cdbtag = "MDC2"
)
{
    std::cout << "Fun4All" << std::endl;

    ////////////////////////////////////////
    // settings
    Enable::VERBOSITY = 0;
    Enable::HIJETS_VERBOSITY = 0;
    SETTINGS::IS_SIM = run_number < 1000; // assume run numbers < 1000 are simulation
    SETTINGS::IS_DATA = !SETTINGS::IS_SIM;
    SETTINGS::CALIBRATE_CALO = false; // always calibrate calo
    HIJETS::tower_prefix = "TOWERINFO_CALIB";
    HIJETS::do_vertex_type = true;
    HIJETS::vertex_type = GlobalVertex::MBD;
    HIJETS::do_flow =  0; // event plane w/ sEPD for simulation, no flow for data
    
    HIJETS::seed_comp_Cut = 3.0;
    HIJETS::seed_D = 4.0;
    HIJETS::seed_pT = 7;
    HIJETS::ReweightFlow = true;

    HIJETS::Rs = { 0.2, 0.3, 0.4 };
    std::cout << "Fun4All_AuAuJets: Verbosity set to " << Enable::VERBOSITY << std::endl;
    std::cout << "Fun4All_AuAuJets: HIJETS::do_flow = " << HIJETS::do_flow << std::endl;
    std::cout << "IS_SIM = " << SETTINGS::IS_SIM << ", IS_DATA = " << SETTINGS::IS_DATA << std::endl;
    ////////////////////////////////////////
    // Fun4All
        auto se = Fun4AllServer::instance();
        se -> Verbosity( Enable::VERBOSITY  );

        auto rc = recoConsts::instance();
        rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
        rc -> set_uint64Flag( "TIMESTAMP", run_number );
        CDBInterface::instance( ) -> Verbosity( Enable::VERBOSITY +1);

    ////////////////////////////////////////
    // input 

        if ( SETTINGS::IS_SIM ) {
        
            // loop over 1000 segments
            
            
                if ( run_number == 23 || (run_number == 30 && jetpTmin != 0) ) {

                    std::vector < std::string > input_dsts = {
                        "DST_CALO_CLUSTER",
                        "DST_GLOBAL",
                        "DST_MBD_EPD",
                        "DST_TRUTH_JET",
                        "DST_BBC_G4HIT",
                        "DST_CALO_G4HIT",
                        "DST_TRKR_G4HIT",
                        "DST_TRUTH_G4HIT"
                    };
                    for ( const auto & dst : input_dsts ) {
                        // int isegment = segment*10;
                        auto input = new Fun4AllDstInputManager( Form("%s", dst.c_str()) );
                        for ( int isegment = segment*10; isegment < (segment + 1) * 10; isegment++) 
                        {
                            std::string infile = Form("%s_pythia8_Jet%d_sHijing_0_20fm-%010d-%06d.root",  dst.c_str(), jetpTmin, run_number, isegment );
                            std::cout << "\tAdding input file: " << infile << std::endl;
                            input -> AddFile( infile );   
                        }
                        input -> Verbosity( Enable::VERBOSITY );
                        se -> registerInputManager( input );
                    }
                } else if ( run_number == 14 || (run_number == 30 && jetpTmin == 0) ){
                    // hijing only
                    std::vector < std::string > input_dsts = {
                        "DST_CALO_CLUSTER",
                        "DST_GLOBAL",
                        "DST_MBD_EPD",
                    };
                    for ( const auto & dst : input_dsts ) {
                        // int isegment = segment*10;
                        auto input = new Fun4AllDstInputManager( Form("%s", dst.c_str()) );
                        for ( int isegment =  segment*10; isegment < (segment + 1) * 10; isegment++) 
                        {
                            std::string infile = Form("%s_sHijing_0_20fm-%010d-%06d.root",  dst.c_str(), run_number, isegment );
                            std::cout << "\tAdding input file: " << infile << std::endl;
                            input -> AddFile( infile );
                        }
                        input -> Verbosity( Enable::VERBOSITY );
                        se -> registerInputManager( input );
                    }
                } //end if run_number == 14
            // } // segment loop

            
         
        } else {
            std::string infile = Form("DST_CALOFITTING_run2auau_new_newcdbtag_v007-%08d-%05d.root", run_number, segment);
            auto input = new Fun4AllDstInputManager( "DSTINPUT" );
            std::cout << "\tAdding input file: " << infile << std::endl;
            input -> AddFile( infile );
            input -> Verbosity( Enable::VERBOSITY );
            se -> registerInputManager( input );
        }
    
    ////////////////////////////////////////
    // reco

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

        auto mb = new MinimumBiasClassifier();
        if ( SETTINGS::IS_SIM ) {
            mb -> setIsSim( true );
            // mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
            // mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
            mb -> setOverwriteScale("/sphenix/user/dlis/Projects/centrality/cdb/calibrations_sim/scales/cdb_centrality_scale_hijing.root");
            mb -> setOverwriteVtx("/sphenix/user/dlis/Projects/centrality/cdb/calibrations_sim/vertexscales/cdb_centrality_vertex_scale_hijing.root");
 
        }
        mb -> Verbosity( Enable::VERBOSITY );
        se -> registerSubsystem( mb );

        auto cr = new CentralityReco( );
        if ( SETTINGS::IS_SIM ) {
            cr->setOverwriteScale("/sphenix/user/dlis/Projects/centrality/cdb/calibrations_sim/scales/cdb_centrality_scale_hijing.root");
            cr->setOverwriteVtx("/sphenix/user/dlis/Projects/centrality/cdb/calibrations_sim/vertexscales/cdb_centrality_vertex_scale_hijing.root");
            cr->setOverwriteDivs("/sphenix/user/dlis/Projects/centrality/cdb/calibrations_sim/divs/cdb_centrality_hijing.root");
        }
        cr -> Verbosity( Enable::VERBOSITY );
        se -> registerSubsystem( cr );

    

    ////////////////////////////////////////
    // analysis    
       
        ////////////////////////////////////////
        // event selector
           
            auto es = new EventSelector( );
            es -> Verbosity( Enable::VERBOSITY );

            if ( SETTINGS::IS_SIM && ( run_number == 23 || (run_number == 30 && jetpTmin != 0) ) ) {   
                /// Hook for pythia jets
                auto leadjetcut = new LeadJetCut( );
                leadjetcut -> SetNodeName( "AntiKt_Truth_r04" );
                if ( jetpTmin == 10 ) { leadjetcut -> SetRange( 10, 30) ;}
                if ( jetpTmin == 20 ) { leadjetcut -> SetRange( 20, 30 ); }
                if ( jetpTmin == 30 ) { leadjetcut -> SetRange( 30, 50 ); }
                if ( jetpTmin == 50 ) { leadjetcut -> SetRange( 50, 1000 ); }
                es -> AddCut( leadjetcut );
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

        GetJets();
        CalcRho();
        ////////////////////////////////////////
        /// random cones
            rc->set_IntFlag( "PPG04RANDOMSEED", int( jetpTmin^segment^run_number & 0xFFFFFFF ) );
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
        // tree

            std::string spyfile = outfile;
            if ( spyfile.find("AnaTree") == std::string::npos ) {
                std::cout << "Warning: AnaTree not found in outfile name, using default AnaTreeSpy file name." << std::endl;
                spyfile = "AnaTreeSpy.root";
            }
            else {
                std::cout << "Using AnaTreeSpy file name: " << spyfile << std::endl;
                spyfile.replace(spyfile.find("AnaTree"), 7, "CaloSpy");     
            }
            auto spy = new CaloSpy( spyfile );
            spy -> Verbosity( Enable::VERBOSITY);
            std::vector<std::string> calo_nodes = {
                "TOWERINFO_CALIB_CEMC_RETOWER",
                "TOWERINFO_CALIB_HCALIN",
                "TOWERINFO_CALIB_HCALOUT",
                "TOWERINFO_CALIB_CEMC_RETOWER_SUB1",
                "TOWERINFO_CALIB_HCALIN_SUB1",
                "TOWERINFO_CALIB_HCALOUT_SUB1"
            };
            for ( const auto & node : calo_nodes ) {
                spy -> AddCaloNode( node );
            }
            spy -> Normalize( true );
            se -> registerSubsystem( spy );

            auto anaout = new AnaTreeWriter( outfile );
            anaout -> add_zvrtx_node ("GlobalVertexMap" );
            anaout -> add_cent_node ( "CentralityInfo" );
            // anaout -> add_ep_info ( "EventPlaneInfo" );
            if ( SETTINGS::IS_DATA ) {
                anaout -> add_sepd_node( "TOWERINFO_CALIB_SEPD" );
            } else {
                if ( jetpTmin != 0 ) {
                    anaout -> add_g4truth_node( "G4TruthInfo" );
                    anaout -> add_event_header( "EventHeader" );
                }
                anaout -> add_sepd_node( "TOWERINFO_CALIB_EPD" );
            }

            // rcones
            std::vector < std::string > rcnodes = {
                "RandomCone_r02",
                "RandomCone_r03",
                "RandomCone_r04",
                "RandomCone_r02_Sub1",
                "RandomCone_r03_Sub1",
                "RandomCone_r04_Sub1"
            };
            for ( const auto & node : rcnodes ) {
                anaout -> add_random_cone_node( node );
            }  

            // jetnodes
            std::vector < std::string > jet_nodes = {
                "AntiKt_TowerInfo_r03_Sub1",
                "AntiKt_TowerInfo_r03"
            };
            for ( const auto & node : jet_nodes ) {
                anaout -> add_jet_node( node );
            } 
            if( run_number == 23 || (run_number == 30 && jetpTmin != 0) ) {
                anaout -> add_jet_node( "AntiKt_Truth_r03" );
            }
            anaout -> set_min_jet_energy( 5.0 );
            
            // seed nodes
            std::vector < std::string > seed_nodes = {
                "AntiKt_TowerInfo_HIRecoSeedsRaw_r02",
                "AntiKt_TowerInfo_HIRecoSeedsSub_r02"
            };
            for ( const auto & node : seed_nodes ) {
                anaout -> add_seed_node( node );
            }
            // rho nodes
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
            for ( const auto & node : rho_nodes ) {
                anaout -> add_rho_node( node );
            }
            
        
            // anaout -> do_ue_tree( true );
            if ( SETTINGS::IS_SIM  && ( run_number == 23 || (run_number == 30 && jetpTmin != 0) ) ) {
                anaout -> do_flow_tree( true );
            }
            anaout -> Verbosity( Enable::VERBOSITY  );
            se -> registerSubsystem( anaout );



        ////////////////////////////////////////
    
    ////////////////////////////////////////


    std::cout << "Run4All" << std::endl;

    se -> run( nEvents );
    se -> End( );   
    se -> PrintTimer( );
    //if ( Enable::VERBOSITY > 0 ) {
        CDBInterface::instance() -> Print();
    //}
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
    
    if ( HIJETS::do_flow == 3 ) {

        auto rc = recoConsts::instance();
        rc -> set_uint64Flag( "TIMESTAMP", 54754 );
        auto ep = new EventPlaneReco();
        ep -> Verbosity( Enable::VERBOSITY );
        ep -> set_isSim( SETTINGS::IS_SIM );
        ep -> set_sepd_epreco( true );
        se -> registerSubsystem( ep );    
        rc -> set_uint64Flag( "TIMESTAMP", 54748 );
    }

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
    dtb -> UseReweighting( HIJETS::ReweightFlow );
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
    if ( Enable::VERBOSITY > 0 ) {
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

#endif // FUN4ALL_PYTHIAHIJING_JETS_C
