#ifndef _FUN4ALL_RHOSUBDEBUG_ITER_SIM_C_
#define _FUN4ALL_RHOSUBDEBUG_ITER_SIM_C_

#include <GlobalVariables.C>

#include <G4_CEmc_Spacal.C>
#include <G4_HcalIn_ref.C>
#include <G4_HcalOut_ref.C>
#include <G4_Input.C>

#include <HIJetReco.C>

#include <Calo_Calib.C>

#include <fun4all/Fun4AllServer.h>
#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllDstOutputManager.h>
#include <fun4all/Fun4AllUtils.h>

#include <ffamodules/CDBInterface.h>

#include <phool/recoConsts.h>

#include <mbd/MbdReco.h>

#include <epd/EpdReco.h>

#include <zdcinfo/ZdcReco.h>

#include <globalvertex/GlobalVertexReco.h>

#include <centrality/CentralityReco.h>

#include <calotrigger/MinimumBiasClassifier.h>

#include <jetbase/FastJetOptions.h>

#include <jetbackground/CopyAndSubtractJets.h>
#include <jetbackground/DetermineTowerBackground.h>
#include <jetbackground/DetermineTowerBackgroundv1.h>
#include <jetbackground/DetermineTowerRho.h>
#include <jetbackground/TowerRho.h>
#include <jetbackground/FastJetAlgoSub.h>
#include <jetbackground/RetowerCEMC.h>
#include <jetbackground/SubtractTowers.h>
#include <jetbackground/SubtractTowersRhov1.h>

#include <myana/EventSelector.h>
#include <myana/MinBiasCut.h>
#include <myana/ZVertexCut.h>
#include <myana/TriggerSelect.h>
#include <myana/AnaTreev1.h>
#include <myana/RhoEtaCalibLookup.h>
#include <myana/RhoSubDebug.h>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )

R__LOAD_LIBRARY( libcalotrigger.so )
R__LOAD_LIBRARY( libcentrality.so )

R__LOAD_LIBRARY( libmbd.so )
R__LOAD_LIBRARY( libepd.so )
R__LOAD_LIBRARY( libzdcinfo.so )
R__LOAD_LIBRARY( libglobalvertex.so )

R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libjetbase.so )

R__LOAD_LIBRARY( libmyana.so )

TowerJetInput * GetTowerInput( 
    const Jet::SRC src, 
    const std::string & prefix = "TOWERINFO_CALIB" 
);

// Rho method vs the traditional iterative HI background, for embedded
// pythia8 Jet<jet_flag> + sHijing simulation. One job = one segment.
//
//   path 1 (rho)       : DetermineTowerRho -> SubtractTowersRhov1 -> MULTSUB_TOWERINFO_CALIB_*
//                        -> AntiKt_TowerInfo_r03_Rho1
//   path 2 (iterative) : the HIJetReco.C MakeHITowerJets chain
//                        R=0.2 raw seeds -> DetermineTowerBackground (seed type 0, D > 3)
//                        -> CopyAndSubtractJets -> DetermineTowerBackground (seed type 1,
//                        subtracted seeds pT > 7) -> SubtractTowers -> TOWERINFO_CALIB_*_SUB1
//                        -> AntiKt_TowerInfo_r03_Iter
//
// Flow modulation is off in both, as in HIJetReco.C's default (do_flow = 0).
// DetermineTowerBackgroundv1 is not run here: its SubtractTowers would write the
// same *_SUB1 tower nodes as the iterative chain.
//
// Writes two files:
//   outfile_tree  : AnaTreev1 output
//   outfile_hists : RhoSubDebug histograms, labelled for this comparison
void Fun4All_RhoSubDebug_Iter_Sim (
    const int nEvents                    = -1,
    const int jet_flag                   = 30,
    const std::string & infile           = "/sphenix/tg/tg01/jets/tmengel/ppg14/sim_scaling/08_14_2026_v001/dsts/jet30_hijing/unsclaed/DST_UNSCALED_jet30_hijing31_pass2-00000.root",
    const std::string & outfile_tree     = "TREE_RHOSUBDEBUG.root",
    const std::string & outfile_hists    = "HISTS_RHOSUBDEBUG.root",
    const int run_number                 = 31,
    const std::string & cdbtag           = "MDC2",
    const std::string & eta_weights      = "file",
    const bool seed_flatten              = false
)
{

    std::cout << "Fun4All_RhoSubDebug_Iter_Sim: run " << run_number
              << " jet_flag " << jet_flag << "\n  input: " << infile << std::endl;

    Enable::VERBOSITY = 0;
    Enable::CDB = true;
        
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );

    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", cdbtag );
    rc -> set_uint64Flag( "TIMESTAMP", run_number );

    auto * cdb = CDBInterface::instance();
    cdb -> Verbosity( Enable::VERBOSITY );
    
    auto * flag = new FlagHandler();
    se -> registerSubsystem( flag );

    // one pass2 DST per job -- these already carry TOWERINFO_CALIB_*, MbdOut,
    // GlobalVertexMap, PHHepMCGenEventMap and AntiKt_Truth_r0*, so the whole
    // chain below runs off a single input (same convention as
    // Fun4All_UEScaling_Pass3.C)
    auto * input = new Fun4AllDstInputManager( "DSTINPUT" );
    input -> AddFile( infile );
    input -> Verbosity( Enable::VERBOSITY );
    se -> registerInputManager( input );

    auto * rcemc = new RetowerCEMC( "RetowerCEMC" );
    rcemc -> set_towerinfo( true );
    rcemc -> set_frac_cut( 1.0 );
    rcemc -> set_do_rescale( false );
    rcemc -> set_towerNodePrefix( HIJETS::tower_prefix );
    rcemc -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( rcemc );

    auto * mb = new MinimumBiasClassifier(  "MinimumBiasClassifier" );
    mb -> setIsSim( true );
    mb -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    mb -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    mb -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( mb );

    auto * cr = new CentralityReco( "CentralityReco" );
    cr -> setOverwriteScale( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/scales/cdb_centrality_scale_1.root" );
    cr -> setOverwriteVtx( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/vertexscales/cdb_centrality_vertex_scale_1.root" );
    cr -> setOverwriteDivs( "/sphenix/user/dlis/Projects/centrality/cdb/calibrations/divs/cdb_centrality_1.root" );
    cr -> Verbosity( Enable::VERBOSITY );
    se -> registerSubsystem( cr );

    auto * es = new EventSelector( "EventSelector" );
    es -> Verbosity( Enable::VERBOSITY );
    auto * mbc = new MinBiasCut();
    mbc -> SetNodeName( "MinimumBiasInfo" );
    es -> AddCut( mbc );
    auto * zvc = new ZVertexCut( 60.0, -60.0 );
    zvc -> SetNodeName( "GlobalVertexMap" );
    es -> AddCut( zvc );
    es -> PrintCuts();
    se -> registerSubsystem( es );

    const std::string sub1_seed_raw = "AntiKt_TowerInfo_HIRecoSeedsRaw_r02";
    const std::string sub1_seed_sub = "AntiKt_TowerInfo_HIRecoSeedsSub_r02";
    const std::string rho_kt_seed = "Kt_TowerInfo_HIRecoSeedsRaw_r04";
    std::vector< float > jetRs = {  0.3 };
    // akT seeds and raw aKT jets
    auto * tjr = new JetReco( "TowerJetReco_Raw_akT" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER , Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
    {  
        tjr -> add_input( GetTowerInput( src , HIJETS::tower_prefix ) );
    }
    tjr -> add_algo( HIJETS::GetFJAlgo( 0.2 ), sub1_seed_raw );
    for ( const auto & R : jetRs )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_TowerInfo_r0%d", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );

    tjr = new JetReco( "TowerJetReco_Raw_kT" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER , Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
    {   
        tjr -> add_input( GetTowerInput( src , HIJETS::tower_prefix ) );
    }
    FastJetOptions kt_fj_opts({Jet::KT, JET_R, 0.4, VERBOSITY, static_cast<float>(Enable::HIJETS_VERBOSITY)});  
    tjr -> add_algo( new FastJetAlgoSub(kt_fj_opts), rho_kt_seed );
    tjr -> set_algo_node( "KT" );
    tjr -> set_input_node( "TOWER" );
    tjr -> Verbosity( 0 );
    se -> registerSubsystem( tjr );

    // now rho
    //
    // DetermineTowerRho runs with no eta cut of any kind (its default since 2026-09),
    // so its all-layer clustering is exactly the external JetReco kT pass and nothing
    // blinds it to jets in 0.7 < |eta| < 1.1. The old behaviour was set_abs_eta(1.1)
    // + set_jet_abs_eta(0.7).
    //
    // eta_weights: where w[ieta] in UE = rho * cosh(eta) * w comes from
    //   "file"     the calibration file (RhoEtaCalibLookup). It was derived with the old
    //              0.7 jet cut, so its normalization no longer matches rho (STATUS.md F2)
    //   "flat"     w = 1
    //   "strip"    event by event: this event's unmasked ring <E_T> / layer <E_T>
    //   "regional" event by event: median pT/N of the jets near each ring / rho
    // seed_flatten: rank the seeds by eta-flattened pT (DetermineTowerRho::set_seed_flattening)
    TowerRho::EtaProfile eta_profile = TowerRho::EtaProfile::ETA_FLAT;
    if ( eta_weights == "strip" ) { eta_profile = TowerRho::EtaProfile::ETA_STRIP; }
    else if ( eta_weights == "regional" ) { eta_profile = TowerRho::EtaProfile::ETA_REGIONAL; }
    else if ( eta_weights != "file" && eta_weights != "flat" )
    {
        std::cout << "unknown eta_weights \"" << eta_weights << "\" (file, flat, strip, regional)" << std::endl;
        gSystem -> Exit( 1 );
    }
    const bool use_event_weights = ( eta_weights != "file" );
    std::cout << "rho eta weights: " << eta_weights << ( seed_flatten ? ", seeds ranked by flattened pT" : "" ) << std::endl;

    auto * trc = new DetermineTowerRho( "DetermineTowerRho_CEMC_Mult" );
    trc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_CEMC", "Kt_TowerRho_CEMC_r04", "Kt_TowerRho_CEMC_r04_Seeds" );
    trc -> set_eta_profile( eta_profile );
    trc -> set_seed_flattening( seed_flatten );
    trc -> add_tower_input( GetTowerInput( Jet::CEMC_TOWERINFO_RETOWER ) );
    se -> registerSubsystem( trc );

    trc = new DetermineTowerRho( "DetermineTowerRho_HCALIN_Mult" );
    trc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALIN", "Kt_TowerRho_HCALIN_r04", "Kt_TowerRho_HCALIN_r04_Seeds" );
    trc -> set_eta_profile( eta_profile );
    trc -> set_seed_flattening( seed_flatten );
    trc -> add_tower_input( GetTowerInput( Jet::HCALIN_TOWERINFO ) );
    se -> registerSubsystem( trc );  
    
    trc = new DetermineTowerRho( "DetermineTowerRho_HCALOUT_Mult" );
    trc -> add_method( TowerRho::Method::MULT, "TowerRho_MULT_HCALOUT", "Kt_TowerRho_HCALOUT_r04", "Kt_TowerRho_HCALOUT_r04_Seeds" );
    trc -> set_eta_profile( eta_profile );
    trc -> set_seed_flattening( seed_flatten );
    trc -> add_tower_input( GetTowerInput( Jet::HCALOUT_TOWERINFO ) );
    se -> registerSubsystem( trc );

    
    // rho eta-shape calibration for this run, or the dataset default
    // (calibrations/rho_eta/README.md)
    const std::string rho_eta_calib_path = RhoEtaCalibLookup::GetCalibPath( run_number );


    auto * subrho = new SubtractTowersRhov1(  "SubtractTowersRho_CEMC_Mult" );
    subrho -> set_rhoNode("TowerRho_MULT_CEMC");
    subrho -> add_targetTowerNode( "TOWERINFO_CALIB_CEMC_RETOWER" );
    if ( use_event_weights ) { subrho -> set_useEventEtaWeights( true ); }
    else { subrho -> set_etaCalib_directPath( rho_eta_calib_path ); }
    subrho -> set_subSuffix( "MULTSUB" );
    subrho -> set_globalVertexType( GlobalVertex::MBD );
    se -> registerSubsystem( subrho );

    subrho = new SubtractTowersRhov1( "SubtractTowersRho_HCALIN_Mult" );
    subrho -> set_rhoNode("TowerRho_MULT_HCALIN");
    subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALIN" );
    if ( use_event_weights ) { subrho -> set_useEventEtaWeights( true ); }
    else { subrho -> set_etaCalib_directPath( rho_eta_calib_path ); }
    subrho -> set_subSuffix( "MULTSUB" );
    subrho -> set_globalVertexType( GlobalVertex::MBD );
    se -> registerSubsystem( subrho );

    subrho = new SubtractTowersRhov1( "SubtractTowersRho_HCALOUT_Mult" );
    subrho -> set_rhoNode("TowerRho_MULT_HCALOUT");
    subrho -> add_targetTowerNode( "TOWERINFO_CALIB_HCALOUT" );
    if ( use_event_weights ) { subrho -> set_useEventEtaWeights( true ); }
    else { subrho -> set_etaCalib_directPath( rho_eta_calib_path ); }
    subrho -> set_subSuffix( "MULTSUB" );
    subrho -> set_globalVertexType( GlobalVertex::MBD );
    se -> registerSubsystem( subrho );

    tjr = new JetReco( "TowerJetReco_Rho" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_RETOWER , Jet::HCALIN_TOWERINFO, Jet::HCALOUT_TOWERINFO } )
    {
        tjr -> add_input( GetTowerInput( src , "MULTSUB_TOWERINFO_CALIB" ) );
    }
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_TowerInfo_r0%d_Rho1", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    // tjr -> Verbosity( 10 );
    se -> registerSubsystem( tjr );

    // ---- traditional iterative background: HIJetReco.C MakeHITowerJets ----
    // (the R=0.2 raw seeds AntiKt_TowerInfo_HIRecoSeedsRaw_r02 are made above)
    auto * dtb1 = new DetermineTowerBackground( "DetermineTowerBackground_Iter1" );
    dtb1 -> SetBackgroundOutputName( "TowerInfoBackground_Sub1" );
    dtb1 -> SetFlow( 0 );
    dtb1 -> SetSeedType( 0 );                            // raw seeds, D = max tower E / <E>
    dtb1 -> SetSeedJetD( 3 );
    dtb1 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    dtb1 -> Verbosity( 0 );
    se -> registerSubsystem( dtb1 );

    auto * casj = new CopyAndSubtractJets( "CopyAndSubtractJets_Iter" );
    casj -> SetFlowModulation( 0 );
    casj -> set_towerinfo( true );
    casj -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    casj -> Verbosity( 0 );
    se -> registerSubsystem( casj );                    // -> AntiKt_TowerInfo_HIRecoSeedsSub_r02

    auto * dtb2 = new DetermineTowerBackground( "DetermineTowerBackground_Iter2" );
    dtb2 -> SetBackgroundOutputName( "TowerInfoBackground_Sub2" );
    dtb2 -> SetFlow( 0 );
    dtb2 -> SetSeedType( 1 );                            // subtracted seeds, pT cut
    dtb2 -> SetSeedJetPt( 7 );
    dtb2 -> set_jetnode( "AntiKt_TowerInfo_HIRecoSeedsSub_r02" );
    dtb2 -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    dtb2 -> Verbosity( 0 );
    se -> registerSubsystem( dtb2 );

    auto * st = new SubtractTowers( "SubtractTowers_Iter" );
    st -> set_inputTowerBackgroundNode( "TowerInfoBackground_Sub2" );
    st -> SetFlowModulation( 0 );
    st -> set_towerinfo( true );
    st -> set_towerNodePrefix( "TOWERINFO_CALIB" );
    st -> Verbosity( 0 );
    se -> registerSubsystem( st );

    tjr = new JetReco( "TowerJetReco_Iter" );
    for ( const auto & src : { Jet::CEMC_TOWERINFO_SUB1, Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1 } )
    {
        tjr -> add_input( GetTowerInput( src , "TOWERINFO_CALIB" ) );
    }
    for ( const auto & R : { 0.3 } )
    {
        tjr -> add_algo( HIJETS::GetFJAlgo( R ), Form( "AntiKt_TowerInfo_r0%d_Iter", static_cast<int>( R * 10 ) ) );
    }
    tjr -> set_algo_node( "ANTIKT" );
    tjr -> set_input_node( "TOWER" );
    se -> registerSubsystem( tjr );

    auto * dbg = new RhoSubDebug( "RhoSubDebug", outfile_hists );
    dbg -> set_external_kt_node( rho_kt_seed );
    dbg -> set_background_node( "TowerInfoBackground_Sub2" );
    dbg -> set_rho_nodes( "TowerRho_MULT_CEMC", "TowerRho_MULT_HCALIN", "TowerRho_MULT_HCALOUT" );
    dbg -> set_jet_nodes( "AntiKt_TowerInfo_r03_Rho1", "AntiKt_TowerInfo_r03_Iter" );
    // seeds of the iterative method: 2nd iteration (subtracted R=0.2 jets tagged 2) and
    // 1st iteration (raw R=0.2 jets tagged 1). R=0.2 anti-kT vs R=0.4 kT seeds are never
    // the same jet, so count them as the same object within the kT radius.
    dbg -> set_bkgd_seed_node( "AntiKt_TowerInfo_HIRecoSeedsSub_r02", 2 );
    dbg -> set_bkgd_seed_node_iter1( "AntiKt_TowerInfo_HIRecoSeedsRaw_r02", 1 );
    dbg -> set_seed_share_dR( 0.4 );
    dbg -> set_labels( "Rho (MULTSUB)", "Iterative (SUB1)", "Iterative, 2nd iteration", "Iterative, 1st iteration" );
    dbg -> set_vertex_type( GlobalVertex::MBD );
    dbg -> set_saved_kt_nodes( "Kt_TowerRho_CEMC_r04", "Kt_TowerRho_HCALIN_r04", "Kt_TowerRho_HCALOUT_r04" );
    // the replica has no eta cuts by default, like DetermineTowerRho; the per-layer
    // seeds are read from what the module saved (they differ from the replica's pT
    // ranking only with seed_flatten)
    dbg -> set_saved_seed_nodes( "Kt_TowerRho_CEMC_r04_Seeds", "Kt_TowerRho_HCALIN_r04_Seeds", "Kt_TowerRho_HCALOUT_r04_Seeds" );
    dbg -> set_eta_weight_label( eta_weights + ( seed_flatten ? ", flattened seeds" : "" ) );

    dbg -> set_truth_jet_node( "AntiKt_Truth_r03" );
    dbg -> set_truth_cuts( 5.0, 0.8 );
    // seeds vs the two leading R=0.4 truth jets (same R as the kT seeds)
    dbg -> set_truth_seed_node( "AntiKt_Truth_r04" );
    dbg -> set_nprint( 0 );
    se -> registerSubsystem( dbg );

    auto * anaout = new AnaTreev1( outfile_tree );
    anaout -> Verbosity( Enable::VERBOSITY );
    anaout -> add_zvrtx_node( "GlobalVertexMap" );
    anaout -> add_cent_node( "CentralityInfo" );
    anaout -> add_mbd_node( "MbdOut" );
    anaout -> add_minbias_node( "MinimumBiasInfo" );
    anaout -> add_event_header( "EventHeader" );

    if ( jet_flag > 0 ) 
    {
        anaout -> add_phHep_node( "PHHepMCGenEventMap" );
        anaout -> add_truth_jet_node( "AntiKt_Truth_r03" );
    }
    
    anaout -> add_sub1_jet_node( "AntiKt_TowerInfo_r03_Iter", "TowerInfoBackground_Sub2" );
    anaout -> add_towerbkgd_v2_node( "TowerInfoBackground_Sub2" );

    anaout -> add_rho_jet_node( "AntiKt_TowerInfo_r03_Rho1" , "TowerRho_MULT_CEMC", "TowerRho_MULT_HCALIN", "TowerRho_MULT_HCALOUT" );
    for ( const auto & rho_node : { "TowerRho_MULT_CEMC", "TowerRho_MULT_HCALIN", "TowerRho_MULT_HCALOUT" } )
    {
        anaout -> add_rho_nodes( rho_node );
    }
    anaout -> add_jet_node( rho_kt_seed );
    // anaout -> add_cemc_node( "MULTSUB_TOWERINFO_CALIB_CEMC_RETOWER" , true );
    // anaout -> add_ihcal_node( "MULTSUB_TOWERINFO_CALIB_HCALIN" , true );
    // anaout -> add_ohcal_node( "MULTSUB_TOWERINFO_CALIB_HCALOUT" , true );
   
    
    se -> registerSubsystem( anaout );
 
    se -> run( nEvents );
    se -> End( );   
    se -> PrintTimer( );

    CDBInterface::instance() -> Print();

    delete se;

    std::cout << "Done4All" << std::endl;

    gSystem -> Exit( 0 );

}

TowerJetInput * GetTowerInput( 
    const Jet::SRC src, 
    const std::string & prefix 
) 
{   
    auto * input = new TowerJetInput( src, prefix );
    input -> set_GlobalVertexType( GlobalVertex::MBD );
    return input;
}

#endif