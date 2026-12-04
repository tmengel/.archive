#ifndef FUN4ALL_AUAUJETS_C
#define FUN4ALL_AUAUJETS_C

#include <Calo_Calib.C>
#include <HIJetReco.C>
#include <QA.C> // I don't know why this is needed, but without it there is a shit ton of error output

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllUtils.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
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
// #include <eventselection/LeadJetHook.h>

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
    bool CALIBRATE_CALO = false;
};

void CalcRho();

void Fun4All_AuAuJets_Merger ( 
    const std::string & inputlist = "/sphenix/user/tmengel/AuAu-Dijets/condor/skimmed_runs/54467.list"
)
{
    
    std::cout << "Fun4All" << std::endl;
    ////////////////////////////////////////
    // settings
    Enable::VERBOSITY = 0;

    ////////////////////////////////////////
    // Fun4All
        auto se = Fun4AllServer::instance();
        se -> Verbosity( Enable::VERBOSITY  );
    
    ////////////////////////////////////////
    // Input 

        int idx = 0;
        int run_number, segment;
        std::vector<std::string> inputlist_vec;
        if ( inputlist.find(".list") != std::string::npos ) {
            std::ifstream infile( inputlist );
            std::string line;
            while ( std::getline( infile, line ) ) {
                if ( !line.empty() && line[0] != '#' ) {
                    inputlist_vec.push_back( line );
                }
            }
            infile.close();
        } else {
            inputlist_vec.push_back( inputlist );
        }

        if ( inputlist_vec.empty() ) {
            std::cerr << "Error: No input files found in " << inputlist << std::endl;
            return;
        }

        std::cout << "Found " << inputlist_vec.size() << " input files." << std::endl;
        for ( const auto & infile : inputlist_vec ) {
            std::cout << "\tAdding input file: " << infile << std::endl;
            if ( idx == 0 ) {
                std::pair<int, int> runseg = Fun4AllUtils::GetRunSegment( infile );
                run_number = runseg.first;
                segment = runseg.second;
            }

            idx++;
        }
        auto input = new Fun4AllDstInputManager( "DSTINPUT" );
        input -> AddListFile( inputlist );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );
        
        auto rc = recoConsts::instance();
        rc -> set_StringFlag( "CDB_GLOBALTAG", "ProdA_2024" );
        rc -> set_uint64Flag( "TIMESTAMP", run_number );
        CDBInterface::instance( ) -> Verbosity( Enable::VERBOSITY );

        std::string outfile = Form("/sphenix/tg/tg01/jets/tmengel/run2auau/data_skimmed_ana/DST_SKIMMED_new_newcdbtag_v007-%08d-%05d.root", run_number, segment);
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
        
        CalcRho();

    ////////////////////////////////////////
    // Analysis    
       
        ////////////////////////////////////////
        // event selector
           
            auto es = new EventSelector( );
            es -> Verbosity( Enable::VERBOSITY );
            auto leadjetcut = new LeadJetCut( );
            leadjetcut -> SetNodeName( "AntiKt_TowerInfo_r03_Sub1" );
            leadjetcut -> SetRange( 15, 1000 );
            es -> AddCut( leadjetcut );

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
        // ana tree
            auto anaout = new AnaTreeWriter( outfile );
            anaout -> add_zvrtx_node ("GlobalVertexMap" );
            anaout -> add_cent_node ( "CentralityInfo" );
            anaout -> add_ep_info ( "EventPlaneInfo" );
            anaout -> add_sepd_node( "TOWERINFO_CALIB_SEPD" );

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
            if( run_number == 23 || run_number == 30 ) {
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
            
        
            anaout -> do_ue_tree( true );
            anaout -> Verbosity( Enable::VERBOSITY  );
            se -> registerSubsystem( anaout );

       
    ////////////////////////////////////////

    // auto outjet = new Fun4AllDstOutputManager( "DSTOUTJETS", outfile );
    // se -> registerOutputManager( outjet );


    std::cout << "Run4All" << std::endl;

    se -> run( -1 );
    se -> End( );   
    se -> PrintTimer( );
    if ( Enable::VERBOSITY > 0 ) {
        CDBInterface::instance() -> Print();
    }
    delete se;

    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );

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
