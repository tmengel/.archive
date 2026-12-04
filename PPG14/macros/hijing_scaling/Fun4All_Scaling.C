#ifndef _FUN4ALL_SCALING_C_
#define _FUN4ALL_SCALING_C_

#include <HIJetReco.C>

#include <Calo_Calib.C>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>


#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertexReco.h>

#include <centrality/CentralityReco.h>

#include <calotrigger/MinimumBiasClassifier.h>

#include <eventselection/EventSelector.h>
#include <eventselection/MinBiasCut.h>
#include <eventselection/ZVertexCut.h>

#include <anatreewriter/SimTree.h>

#include <calomanip/CaloManip.h>
#include <calomanip/CaloManipFromTree.h>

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


void Fun4All_Scaling ( 
    const int nEvents               = 10,
    const int run_number            = 31,
    const int segment               = 0,
    const int jet_flag              = 10,
    const int scale_calo            = 1,
    const std::string & outfile     = "output.root",
    const std::string & cdbtag      = "MDC2"
)
{
     
    Enable::VERBOSITY           = 0;
    Enable::HIJETS_VERBOSITY    = 0;

    HIJETS::tower_prefix        = "TOWERINFO_CALIB";
    HIJETS::do_vertex_type      = true;
    HIJETS::vertex_type         = GlobalVertex::MBD;
    HIJETS::do_flow             = 0;

    auto TowerInput = []( Jet::SRC src, std::string prefix = HIJETS::tower_prefix ) 
    {   
        auto * input = new TowerJetInput( src, prefix );
        input -> set_GlobalVertexType( HIJETS::vertex_type );
        return input;
    };

    std::cout << "Calo rescaling is " << scale_calo << std::endl;

    auto * se = Fun4AllServer::instance();
    se -> Verbosity( Enable::VERBOSITY  );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );

    CDBInterface::instance( ) -> Verbosity( Enable::VERBOSITY );
    
    std::vector< std::string > DSTTYPES = { "DST_CALO_CLUSTER", "DST_GLOBAL",  "DST_MBD_EPD"  };
    
    if ( jet_flag > 0 )
    {
        DSTTYPES.push_back( "DST_TRUTH_JET" );
        DSTTYPES.push_back( "DST_TRUTH_G4HIT" );
    }
    else
    {
        DSTTYPES.push_back( "G4Hits" );
    }

    for ( const auto & DSTTPYE : DSTTYPES ) 
    {
        std::string infile = Form( "%s_pythia8_Jet%d_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), jet_flag, run_number, segment );
        if ( jet_flag == 0 )
        {
            infile = Form( "%s_sHijing_0_20fm-%010d-%06d.root", DSTTPYE.c_str(), run_number, segment );
        }

        std::cout << "\tAdding input file: " << infile << std::endl;

        auto * input = new Fun4AllDstInputManager( Form( "DSTINPUT_%s", DSTTPYE.c_str() ) );
        input -> AddFile( infile );
        input -> Verbosity( Enable::VERBOSITY );
        se -> registerInputManager( input );
    }

    CaloTowerDefs::BuilderType buildertype = CaloTowerDefs::kPRDFTowerv4;

    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );
    
    if ( !true ) 
    { 
        Process_Calo_Calib(); 
    }

    auto * rcemc = new RetowerCEMC( ); 
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    rcemc -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( rcemc );

    if ( scale_calo == 1 )
    {
        std::cout << "Using CaloManipFromTree for calo rescaling with scale factor 1.11" << std::endl;

        for ( const auto & layer : {"CEMC_RETOWER", "HCALIN", "HCALOUT"} )
        {
            auto * cm = new CaloManipFromTree(Form("CaloRescaleFromTree_%s", layer));
            
            auto input_node = HIJETS::tower_prefix + "_" + layer;
            auto org_node   = HIJETS::tower_prefix + "_ORIGINAL_" + layer;
            auto tree_file = Form("/sphenix/tg/tg01/jets/tmengel/mdc2/june20/run31_mb_unscaled_june20/mb-%05d.root", segment);
            
            std::cout << "CaloManipFromTree for " << layer << ": input node = " << input_node << ", original node = " << org_node << std::endl;
            std::cout << "CaloManipFromTree: tree file = " << tree_file << std::endl;
            
            std::string layer_lower = layer;
            std::transform(layer_lower.begin(), layer_lower.end(), layer_lower.begin(), ::tolower);
            if (layer_lower == "cemc_retower") 
            {
                layer_lower = "cemc";
            }
            std::cout << "CaloManipFromTree: tree layer = " << layer_lower << std::endl;

            cm -> setNodeInput( input_node );
            cm -> setTreeInput( tree_file, layer_lower );
            cm -> scaleE( 1.11 );
            cm -> Verbosity( Enable::VERBOSITY  );
            se -> registerSubsystem( cm );
        }
    }
    else if ( scale_calo == 2 )
    {
        std::cout << "Using CaloManip for calo rescaling with scale factor 1.11" << std::endl;
        
        for ( const auto & layer : {"CEMC", "HCALIN", "HCALOUT"} )
        {
            auto cm = new CaloManip(Form("CaloRescale_%s", layer));
            auto input_node = HIJETS::tower_prefix + "_" + layer;
            auto org_node = HIJETS::tower_prefix + "_ORIGINAL_" + layer;
            std::cout << "CaloManip for " << layer << ": input node = " << input_node << ", original node = " << org_node << std::endl;
            cm -> setInput( input_node );
            cm -> scaleE( 1.11 );
            cm -> copyOriginal( true, org_node );
            cm -> Verbosity( Enable::VERBOSITY  );
            se -> registerSubsystem( cm );
        }
    }

    if ( HIJETS::do_flow > 0 )
    {
        auto * ep = new EventPlaneReco( );
        ep -> Verbosity( Enable::VERBOSITY );
        ep -> set_inputNode( "TOWERINFO_CALIB_EPD" );
        se -> registerSubsystem( ep );    
    }
   
    auto * mb = new MinimumBiasClassifier( );
    mb -> Verbosity( Enable::VERBOSITY );
    mb -> setIsSim( true );
    mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    se -> registerSubsystem( mb );

    auto * cr = new CentralityReco( );
    cr -> Verbosity( Enable::VERBOSITY );
    cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    se -> registerSubsystem( cr );

    auto * es = new EventSelector( );
    es -> Verbosity( Enable::VERBOSITY );
    if ( jet_flag > 0 )
    {
        auto * mbc = new MinBiasCut( );
        mbc -> SetNodeName( "MinimumBiasInfo" );
        es -> AddCut( mbc );
        auto * zvc = new ZVertexCut( 60, -60 );
        zvc -> SetNodeName( "GlobalVertexMap" );
        es -> AddCut( zvc );
    }
    es -> PrintCuts( );
    se -> registerSubsystem( es );

    auto * towerjetreco = new JetReco( "TowerJetReco" );
    for ( const auto & src : {
            Jet::CEMC_TOWERINFO_RETOWER,
            Jet::HCALIN_TOWERINFO,
            Jet::HCALOUT_TOWERINFO
        }
    )
    {
        towerjetreco -> add_input( TowerInput( src, HIJETS::tower_prefix ) );
    }
    towerjetreco -> add_algo( HIJETS::GetFJAlgo( 0.2 ), "AntiKt_TowerInfo_HIRecoSeedsRaw_r02" );
    towerjetreco -> add_algo( HIJETS::GetFJAlgo( 0.3 ), "AntiKt_Tower_r03" );
    towerjetreco -> set_algo_node( "ANTIKT" );
    towerjetreco -> set_input_node( "TOWER" );
    towerjetreco -> Verbosity( Enable::HIJETS_VERBOSITY );
    se -> registerSubsystem( towerjetreco );

    auto * dtb = new DetermineTowerBackground( "DTB1" );
    dtb -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    dtb -> SetFlow( HIJETS::do_flow );
    dtb -> SetSeedType( 0 );
    dtb -> SetSeedJetPt( 5.0 );
    dtb -> SetSeedJetD( 3.0 );
    dtb -> SetSeedMaxConst( 3.0 );
    dtb -> Verbosity( 0 );
    dtb -> UseReweighting( true );
    dtb -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( dtb );

    auto * casj = new CopyAndSubtractJets( "CASJ" );
    casj -> SetFlowModulation( HIJETS::do_flow );
    casj -> Verbosity( Enable::HIJETS_VERBOSITY );
    casj -> set_towerinfo( true );
    casj -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( casj );

    auto * dtb2 = new DetermineTowerBackground( "DTB2" );
    dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    dtb2 -> SetFlow( HIJETS::do_flow );
    dtb2 -> SetSeedType( 1 );
    dtb2 -> SetSeedJetPt( 7.0 );
    dtb2 -> Verbosity( 0 );
    dtb2 -> UseReweighting( true );
    dtb2 -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( dtb2 );

    auto * st = new SubtractTowers( "ST" );
    st -> SetFlowModulation( HIJETS::do_flow );
    st -> Verbosity( 0 );
    st -> set_towerinfo( true );
    st -> set_towerNodePrefix( HIJETS::tower_prefix );
    se -> registerSubsystem( st );

    auto * towerjetreco_sub = new JetReco( "TowerJetRecoSub" );
    for ( const auto & src : {
            Jet::CEMC_TOWERINFO_SUB1,
            Jet::HCALIN_TOWERINFO_SUB1,
            Jet::HCALOUT_TOWERINFO_SUB1 
        }
    )
    {
        towerjetreco_sub -> add_input( TowerInput( src, HIJETS::tower_prefix ) );
    }
    towerjetreco_sub -> add_algo( HIJETS::GetFJAlgo( 0.3 ), "AntiKt_Tower_r03_Sub1");
    towerjetreco_sub -> set_algo_node( "ANTIKT" );
    towerjetreco_sub -> set_input_node( "TOWER" );
    towerjetreco_sub -> Verbosity( Enable::HIJETS_VERBOSITY );
    se -> registerSubsystem( towerjetreco_sub );


    auto * anaout = new SimTree( outfile );
    anaout -> add_zvrtx_node ( "GlobalVertexMap" );
    anaout -> add_cent_node ( "CentralityInfo" );
    anaout -> add_event_header ( "EventHeader" );
    anaout -> add_sub1jet_node ( "AntiKt_Tower_r03_Sub1" );
    if ( jet_flag == 0 )
    {
        anaout -> add_cemc_node ( "TOWERINFO_CALIB_CEMC_RETOWER" );
        anaout -> add_hcalin_node ( "TOWERINFO_CALIB_HCALIN" );
        anaout -> add_hcalout_node ( "TOWERINFO_CALIB_HCALOUT" );
    }
    if ( jet_flag > 0 )
    {
       anaout -> add_truthjet_node ( Form( "AntiKt_Truth_r03" ) );
    }
    anaout -> Verbosity( Enable::VERBOSITY  );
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
