#ifndef FUN4ALL_EMBEDCALO_C
#define FUN4ALL_EMBEDCALO_C

// PYTHIA8 jets embedded into the central MDC2 run-31 HIJING G4Hits, calorimeter towers of the embedded event AND of
// the HIJING event alone with the same noise, in one job.
//
// Per event:
//   1. the HIJING G4 hits (G4HIT_CEMC/HCALIN/HCALOUT/BBC/EPD) and the HIJING HepMC event (embedding id 0, already
//      simulated) are read from the central G4Hits file (TPC/MVTX/INTT/MICROMEGAS hits and the HIJING G4TruthInfo
//      are not read);
//   2. waveform sim + tower builder + status + calib on the HIJING hits -> TOWERINFO_CALIB_HIJ_<det> (the chain's
//      waveform / raw-tower nodes are renamed at InitRun so that the second chain creates its own, see TowerChain);
//   3. PHPythia8 (Detroit tune, JS config of the trigger, PHPy8JetTrigger R = 0.4, |eta| < 1.5) at the HIJING vertex
//      (set_reuse_vertex(0), as the central embedding), Geant4 of the PYTHIA event with the full detector: its hits
//      are added to the same G4HIT nodes;
//   4. the identical tower chain again on the merged hits -> TOWERINFO_CALIB_<det> (embedded). Both chains take the
//      pedestal waveforms of the same pedestal event (DST2 input), so the noise realization is the same;
//   5. MbdOut, the global vertex and the sEPD towers are read from the central run-31 DST_MBD_EPD / DST_GLOBAL of the
//      same segments (HIJING only: the PYTHIA event adds nothing measurable there; this avoids reading the 10 GB
//      HIJING G4TruthInfo that MbdDigitization needs), then MinimumBias + centrality (sim scales), sEPD event planes
//      and the PYTHIA truth jets (embedding flag 2) R = 0.2 / 0.4.
// Output: one DST with the tower nodes (embedded TOWERINFO_CALIB_<det>, HIJING-only TOWERINFO_CALIB_HIJ_<det>), TOWERINFO_CALIB_EPD, MbdOut, GlobalVertexMap,
// CentralityInfo, MinimumBiasInfo, EventplaneinfoMap, AntiKt_Truth_r02/r04, EventHeader (HIJING reaction plane).
//
//   root -l -b -q 'Fun4All_EmbedCalo.C(nEvents, "Jet20", firstSegment, nSegments, "out.root", ..., nSkip)'
// trigger: Jet10, Jet15, Jet20, Jet30, Jet40, Jet50 (JS configs, pT-hat min 5.5 / 7 / 10 / 15 / 22 / 29 GeV) or
// Detroit (PYTHIA minimum bias, no trigger). HIJING segments firstSegment ... firstSegment + nSegments - 1 (200
// events each); the production runs 100 events per job: nSegments = 1, nSkip = 0 or 100.
#include <GlobalVariables.C>

#include <G4Setup_sPHENIX.C>

#include <G4_Input.C>
#include <G4_RunSettings.C>

#include <phpythia8/PHPy8JetTrigger.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <caloreco/CaloTowerBuilder.h>
#include <caloreco/CaloTowerCalib.h>
#include <caloreco/CaloTowerStatus.h>
#include <caloreco/CaloWaveformProcessing.h>

#include <calowaveformsim/CaloWaveformSim.h>

#include <calotrigger/MinimumBiasClassifier.h>
#include <centrality/CentralityReco.h>
#include <eventplaneinfo/EventPlaneReco.h>

#include <jetbase/FastJetAlgo.h>
#include <jetbase/JetReco.h>
#include <g4jets/TruthJetInput.h>

#include <myana/NodeRename.h>
#include <myana/NodeSizePrint.h>
#include <myana/SimEpdGeom.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllNoSyncDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllSyncManager.h>

#include <phool/PHRandomSeed.h>
#include <phool/recoConsts.h>

#include <TRandom3.h>
#include <TSystem.h>

#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libg4dst.so )
R__LOAD_LIBRARY( libCaloWaveformSim.so )
R__LOAD_LIBRARY( libcalo_reco.so )
R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )
R__LOAD_LIBRARY( libeventplaneinfo.so )
R__LOAD_LIBRARY( libjetbase.so )
R__LOAD_LIBRARY( libg4jets.so )
R__LOAD_LIBRARY( libmyana.so )

namespace
{
    // the TOWERINFO tower chain of the release macros (G4_CEmc_Spacal.C, G4_HcalIn_ref.C, G4_HcalOut_ref.C).
    // CaloWaveformSim and CaloTowerBuilder create their output nodes unconditionally, so a second chain in the same
    // job would write into orphaned containers: for tag "HIJ" the waveform and raw-tower nodes of this chain are renamed
    // (NodeRename, at InitRun, before the second chain's InitRun) and the status / calib modules read the renamed
    // nodes; the calibrated output is TOWERINFO_CALIB_HIJ_<det>. The tag "" is the plain chain.
    void TowerChain( const std::string & tag, CaloTowerDefs::DetectorSystem det, const std::string & name )
    {
        auto * se = Fun4AllServer::instance();
        const std::string pre = tag.empty() ? "" : tag + "_";
        auto * wf = new CaloWaveformSim( tag + name + "CaloWaveformSim" );
        wf -> set_detector_type( det );
        wf -> set_detector( name );
        wf -> set_timewidth( 0.2 );
        wf -> set_peakpos( 6 );
        if ( det == CaloTowerDefs::CEMC )
        {
            wf -> get_light_collection_model().load_data_file(
                std::string( getenv( "CALIBRATIONROOT" ) ) + std::string( "/CEMC/LightCollection/Prototype3Module.xml" ),
                "data_grid_light_guide_efficiency", "data_grid_fiber_trans" );
        }
        if ( det == CaloTowerDefs::HCALOUT )
        {
            wf -> set_calibName( "HCALOUT_calib_ADC_to_ETower" );
        }
        se -> registerSubsystem( wf );

        auto * tb = new CaloTowerBuilder( tag + name + "CaloTowerBuilder" );
        tb -> set_detector_type( det );
        tb -> set_nsamples( 12 );
        tb -> set_dataflag( false );
        tb -> set_processing_type( CaloWaveformProcessing::TEMPLATE );
        tb -> set_builder_type( CaloTowerDefs::kWaveformTowerSimv1 );
        tb -> set_softwarezerosuppression( true, det == CaloTowerDefs::CEMC ? 60 : 30 );
        se -> registerSubsystem( tb );

        if ( !tag.empty() )
        {
            auto * rn = new NodeRename( tag + name + "NodeRename" );
            rn -> add_rename( "WAVEFORM_" + name, "WAVEFORM_" + pre + name );
            rn -> add_rename( "TOWERS_" + name, "TOWERS_" + pre + name );
            se -> registerSubsystem( rn );
        }

        auto * st = new CaloTowerStatus( tag + name + "STATUS" );
        st -> set_detector_type( det );
        st -> set_inputNodePrefix( "TOWERS_" + pre );
        se -> registerSubsystem( st );

        auto * cal = new CaloTowerCalib( tag + name + "CALIB" );
        cal -> set_detector_type( det );
        cal -> set_inputNodePrefix( "TOWERS_" + pre );
        cal -> set_outputNodePrefix( "TOWERINFO_CALIB_" + pre );
        se -> registerSubsystem( cal );
    }

    void AllTowerChains( const std::string & tag )
    {
        TowerChain( tag, CaloTowerDefs::CEMC, "CEMC" );
        TowerChain( tag, CaloTowerDefs::HCALIN, "HCALIN" );
        TowerChain( tag, CaloTowerDefs::HCALOUT, "HCALOUT" );
    }
}  // namespace

int Fun4All_EmbedCalo(
    const int nEvents            = 10,
    const std::string & trigger  = "Jet20",
    const int firstSegment       = 0,
    const int nSegments          = 1,
    const std::string & outfile  = "DST_EMBEDCALO_test.root",
    const std::string & hijdir   = "/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/g4hits/run0031",
    const std::string & peddir   = "/sphenix/lustre01/sphnxpro/mdc2/files",
    const std::string & centraldir = "/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/nopileup",
    const std::string & mbdepddir = "/sphenix/tg/tg01/jets/tmengel/hijing_emb/mbdepd",
    const bool tracking_g4 = true,   // false: no MVTX / INTT / TPC / MICROMEGAS volumes in the PYTHIA Geant4 (timing option)
    const int verbosity_downscale = 100,
    const int nSkip = 0              // HIJING events skipped at the start (e.g. 100: the second half of a segment)
)
{
    const int run_number = 31;
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );
    se -> VerbosityDownscale( verbosity_downscale );
    CDBInterface::instance() -> Verbosity( 0 );
    PHRandomSeed::Verbosity( 1 );

    auto * rc = recoConsts::instance();
    RunSettings( run_number );
    Enable::CDB = true;
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );
    rc -> set_IntFlag( "RUNNUMBER", run_number );
    se -> getSyncManager() -> SegmentNumber( firstSegment );

    // ---- PYTHIA8 at the HIJING vertex (as Fun4All_G4_Embed.C of the central production)
    Input::VERBOSITY = 0;
    Input::EMBED = true;   // sets the PYTHIA embedding id to 2 and reuses the vertex of embedding id 0
    INPUTEMBED::REPEAT = false;
    Input::BEAM_CONFIGURATION = Input::AA_COLLISION;
    Input::PYTHIA8 = true;
    std::string cfg = std::string( getenv( "CALIBRATIONROOT" ) ) + "/Generators/JetStructure_TG/";
    int jetpt = 0;
    if ( trigger == "Detroit" )
    {
        cfg = std::string( getenv( "CALIBRATIONROOT" ) ) + "/Generators/phpythia8_detroit_minBias.cfg";
    }
    else if ( trigger.rfind( "Jet", 0 ) == 0 )
    {
        jetpt = std::stoi( trigger.substr( 3 ) );
        cfg += Form( "phpythia8_%dGeV_JS_MDC2.cfg", jetpt );
    }
    else
    {
        std::cout << "Fun4All_EmbedCalo: unknown trigger " << trigger << std::endl;
        gSystem -> Exit( 1 );
    }
    if ( gSystem -> AccessPathName( cfg.c_str() ) )
    {
        std::cout << "Fun4All_EmbedCalo: PYTHIA config " << cfg << " not found" << std::endl;
        gSystem -> Exit( 1 );
    }
    PYTHIA8::config_file[0] = cfg;
    InputInit();
    if ( jetpt > 0 )
    {
        auto * jt = new PHPy8JetTrigger();
        jt -> SetEtaHighLow( 1.5, -1.5 );
        jt -> SetJetR( 0.4 );
        jt -> SetMinJetPt( jetpt );
        INPUTGENERATOR::Pythia8[0] -> register_trigger( jt );
        INPUTGENERATOR::Pythia8[0] -> set_trigger_AND();
    }
    Input::ApplysPHENIXBeamParameter( INPUTGENERATOR::Pythia8 );
    InputRegister();
    std::cout << "Fun4All_EmbedCalo: " << trigger << ", PYTHIA config " << cfg << ", HIJING segments " << firstSegment << "-" << firstSegment + nSegments - 1
              << "\n  output " << outfile << std::endl;

    se -> registerSubsystem( new FlagHandler() );

    // ---- HIJING G4Hits: only the calorimeter, MBD and EPD hits, the HepMC event and the headers are read
    auto * hij = new Fun4AllDstInputManager( "DSTin0" );
    for ( const char * b : { "DST#TPC#G4HIT_TPC", "DST#MVTX#G4HIT_MVTX", "DST#INTT#G4HIT_INTT", "DST#MICROMEGAS#G4HIT_MICROMEGAS", "DST#G4TruthInfo", "DST#G4HIT_BH_1",
                             "DST#BBC#G4HIT_BBC", "DST#EPD#G4HIT_EPD" } )
    {
        hij -> BranchSelect( b, 0 );
    }
    // the first file is opened right away (skipping events needs open files), the others queue up
    for ( int s = firstSegment; s < firstSegment + nSegments; ++s )
    {
        const std::string fn = Form( "%s/G4Hits_sHijing_0_20fm-%010d-%06d.root", hijdir.c_str(), run_number, s );
        if ( s == firstSegment ) hij -> fileopen( fn ); else hij -> AddFile( fn );
    }
    hij -> Verbosity( 1 );
    se -> registerInputManager( hij );
    // MBD / sEPD and global-vertex DSTs of the same segments (same events, synchronized by the Sync node): the central
    // ones for segments < 15000, otherwise the DST_MBD_EPD_GLOBAL of Fun4All_MbdEpdGlobal.C (one file per segment)
    const int lastSegment = firstSegment + nSegments - 1;
    if ( lastSegment < 15000 )
    {
        for ( const auto & [ type, sub ] : std::vector< std::pair< std::string, std::string > >{ { "DST_MBD_EPD", "mbdepd" }, { "DST_GLOBAL", "global" } } )
        {
            auto * in = new Fun4AllDstInputManager( "DSTin_" + type );
            for ( int s = firstSegment; s <= lastSegment; ++s )
            {
                const std::string fn = Form( "%s/%s/run%04d/%s_sHijing_0_20fm-%010d-%06d.root", centraldir.c_str(), sub.c_str(), run_number, type.c_str(), run_number, s );
                if ( s == firstSegment ) in -> fileopen( fn ); else in -> AddFile( fn );
            }
            se -> registerInputManager( in );
        }
    }
    else if ( firstSegment >= 15000 )
    {
        auto * in = new Fun4AllDstInputManager( "DSTin_MBD_EPD_GLOBAL" );
        for ( int s = firstSegment; s <= lastSegment; ++s )
        {
            const std::string fn = Form( "%s/DST_MBD_EPD_GLOBAL_sHijing_0_20fm-%010d-%06d.root", mbdepddir.c_str(), run_number, s );
            if ( s == firstSegment ) in -> fileopen( fn ); else in -> AddFile( fn );
        }
        se -> registerInputManager( in );
    }
    else
    {
        std::cout << "Fun4All_EmbedCalo: a job must not straddle segment 15000 (central / own MBD-EPD inputs)" << std::endl;
        gSystem -> Exit( 1 );
    }

    // ---- pedestal waveforms (one random file of the central set), repeated
    {
        TRandom3 rnd{ PHRandomSeed() };
        std::ostringstream ped;
        ped << peddir << "/pedestal-54256-0" << std::setw( 4 ) << std::setfill( '0' ) << rnd.Integer( 3260 ) << ".root";
        auto * pin = new Fun4AllNoSyncDstInputManager( "DST2" );
        pin -> AddFile( ped.str() );
        pin -> Repeat();
        se -> registerInputManager( pin );
        std::cout << "Fun4All_EmbedCalo: pedestals from " << ped.str() << std::endl;
    }
    auto * ingeo = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeo -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeo );

    // ---- 1. HIJING-only towers (before Geant4 adds the PYTHIA hits): TOWERINFO_CALIB_HIJ_<det>
    AllTowerChains( "HIJ" );
    auto hitprint = []( const std::string & name )
    {
        auto * p = new NodeSizePrint( name );
        for ( const char * n : { "G4HIT_CEMC", "G4HIT_HCALIN", "G4HIT_HCALOUT", "TOWERINFO_CALIB_CEMC", "TOWERINFO_CALIB_HIJ_CEMC" } )
        {
            p -> add_node( n );
        }
        p -> set_max_events( 3 );
        return p;
    };
    se -> registerSubsystem( hitprint( "NodeSizePrint_beforeG4" ) );

    // ---- 2. Geant4 of the PYTHIA event, full detector as the central embedding
    Enable::MBD = true;
    Enable::PIPE = true;
    Enable::MVTX = tracking_g4;
    Enable::INTT = tracking_g4;
    Enable::TPC = tracking_g4;
    Enable::MICROMEGAS = tracking_g4;
    Enable::CEMC = true;
    Enable::HCALIN = true;
    Enable::MAGNET = true;
    Enable::HCALOUT = true;
    Enable::EPD = true;
    Enable::PLUGDOOR = true;
    Enable::BLACKHOLE = true;
    Enable::BLACKHOLE_FORWARD_SAVEHITS = false;
    G4Init();
    G4Setup();

    // ---- 3. embedded towers, event characterization, truth jets
    se -> registerSubsystem( hitprint( "NodeSizePrint_afterG4" ) );
    AllTowerChains( "" );
    se -> registerSubsystem( hitprint( "NodeSizePrint_afterEMB" ) );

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
    se -> registerSubsystem( new SimEpdGeom() );
    auto * ep = new EventPlaneReco( "EventPlaneReco" );
    ep -> set_inputNode( "TOWERINFO_CALIB_EPD" );
    se -> registerSubsystem( ep );

    auto * tj = new JetReco( "TRUTHJETRECO" );
    auto * tji = new TruthJetInput( Jet::PARTICLE );
    tji -> add_embedding_flag( 2 );
    tj -> add_input( tji );
    tj -> add_algo( new FastJetAlgo( Jet::ANTIKT, 0.2 ), "AntiKt_Truth_r02" );
    tj -> add_algo( new FastJetAlgo( Jet::ANTIKT, 0.4 ), "AntiKt_Truth_r04" );
    tj -> set_algo_node( "ANTIKT" );
    tj -> set_input_node( "TRUTH" );
    se -> registerSubsystem( tj );

    // ---- output
    auto * out = new Fun4AllDstOutputManager( "DSTOUT", outfile );
    for ( const char * node : { "Sync", "EventHeader", "TOWERINFO_CALIB_CEMC", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT",
                                "TOWERINFO_CALIB_HIJ_CEMC", "TOWERINFO_CALIB_HIJ_HCALIN", "TOWERINFO_CALIB_HIJ_HCALOUT", "TOWERINFO_CALIB_EPD",
                                "MbdOut", "MbdVertexMap", "GlobalVertexMap", "CentralityInfo", "MinimumBiasInfo", "EventplaneinfoMap",
                                "AntiKt_Truth_r02", "AntiKt_Truth_r04" } )
    {
        out -> AddNode( node );
    }
    se -> registerOutputManager( out );

    if ( nSkip > 0 )
    {
        std::cout << "Fun4All_EmbedCalo: skipping " << nSkip << " events" << std::endl;
        se -> skip( nSkip );
    }
    se -> run( nEvents );
    se -> End();
    CDBInterface::instance() -> Print();
    se -> PrintTimer();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
    return 0;
}

#endif // FUN4ALL_EMBEDCALO_C
