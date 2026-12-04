#ifndef FUN4ALL_AUAUJETS_C
#define FUN4ALL_AUAUJETS_C

#include <Calo_Calib.C>
#include <HIJetReco.C>
#include <QA.C> // I don't know why this is needed, but without it there is a shit ton of error output

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>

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




void Fun4All_AuAuJets_Pass2_EP ( 
    const int nEvents = 10000,
    const int run_number = 54806,
    const std::string & infile = "/sphenix/tg/tg01/jets/tmengel/run2auau/epnearest/AnaTree_new_newcdbtag_v007-00054849-00000.root",
    const std::string & outfile = "AnaTree_pythia8_Jet10_sHijing_0_20fm_50kHz_bkg_0_20fm-0000000023-000000.root",
    const std::string & cdbtag = "ProdA_2024"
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

        auto rc = recoConsts::instance();
        rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
        rc -> set_uint64Flag( "TIMESTAMP", run_number );
        CDBInterface::instance( ) -> Verbosity( Enable::VERBOSITY +1);

    ////////////////////////////////////////
    // input 

      
        auto input = new Fun4AllDstInputManager( "DSTINPUT" );
        std::cout << "\tAdding input file: " << infile << std::endl;
        input -> AddFile( infile );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );
    
    ////////////////////////////////////////
    // reco

        CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;
        auto ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
        auto geoLocation = CDBInterface::instance() -> getUrl( "calo_geo" );
        ingeom -> AddFile( geoLocation );
        se -> registerInputManager( ingeom );

    
        auto ep = new EventPlaneReco();
        ep -> Verbosity( Enable::VERBOSITY );
        ep -> set_sepd_epreco( true );
        se -> registerSubsystem( ep );    

    ////////////////////////////////////////
    // analysis    
       
        ////////////////////////////////////////
        // event selector
           
            auto es = new EventSelector( );
            es -> Verbosity( Enable::VERBOSITY );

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

       
        // ////////////////////////////////////////
        // // tree

      

            auto anaout = new AnaTreeWriter( outfile );
            anaout -> add_zvrtx_node ("GlobalVertexMap" );
            anaout -> add_cent_node ( "CentralityInfo" );
            anaout -> add_ep_info ( "EventPlaneInfo" );
            anaout -> add_sepd_node( "TOWERINFO_CALIB_SEPD" );

       
        //     anaout -> do_ue_tree( true );
        //     // anaout -> do_flow_tree( SETTINGS::IS_SIM );
            anaout -> Verbosity( Enable::VERBOSITY  );
            se -> registerSubsystem( anaout );



        // ////////////////////////////////////////
    
    ////////////////////////////////////////



    std::cout << "Run4All" << std::endl;

    se -> run( nEvents );
    se -> End( );   
    se -> PrintTimer( );
    CDBInterface::instance() -> Print();
    delete se;

    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );

}


#endif // FUN4ALL_PYTHIAHIJING_JETS_C
