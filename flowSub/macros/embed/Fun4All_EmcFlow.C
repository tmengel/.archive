#ifndef FUN4ALL_EMCFLOW_C
#define FUN4ALL_EMCFLOW_C

#include <GlobalVariables.C>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <phool/recoConsts.h>

#include <globalvertex/GlobalVertex.h>

#include <myana/EmbedQA.h>
#include <myana/EmcFlowTree.h>

#include <TSystem.h>

#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libmyana.so )

// EMCal-only flow estimators vs the HIJING-only tower modulation (EmcFlowTree) and the embedding QA histograms
// (EmbedQA) on one embedding DST of Fun4All_EmbedCalo.C. The segment number is taken from the file name
// (...-<segment>-<half>.root). qafile = "" writes no QA.
void Fun4All_EmcFlow( const int nEvents = 0, const std::string & infile = "DST_EMBEDCALO_Jet20_sHijing_0_20fm-0000000031-000000-0.root", const std::string & outfile = "TREE_EMCFLOW.root", const std::string & qafile = "QA_EMBED.root" )
{
    // segment and half from the file name ...-0000000031-<segment>-<half>.root (or ...-<segment>.root)
    int segment = -1;
    {
        std::string base = infile.substr( infile.rfind( '/' ) + 1 );
        base = base.substr( 0, base.rfind( ".root" ) );
        std::vector< std::string > f;
        size_t p0 = 0;
        for ( size_t p = base.find( '-' ); p != std::string::npos; p = base.find( '-', p0 ) )
        {
            f.push_back( base.substr( p0, p - p0 ) );
            p0 = p + 1;
        }
        f.push_back( base.substr( p0 ) );
        // the 10-digit run number is followed by the segment; a 1-digit half may follow
        for ( size_t i = 0; i + 1 < f.size(); ++i )
        {
            if ( f[i].size() == 10 )
            {
                segment = std::stoi( f[i + 1] );
                if ( i + 2 < f.size() )
                {
                    segment = ( 2 * segment ) + std::stoi( f[i + 2] );  // unique per 100-event file
                }
                break;
            }
        }
    }
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 1 );
    auto * rc = recoConsts::instance();
    Enable::CDB = true;
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", 31 );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );

    auto * in = new Fun4AllDstInputManager( "DSTin" );
    in -> AddFile( infile );
    se -> registerInputManager( in );
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    // registered before the tree: EmcFlowTree::End closes the PHTFileServer files, so the QA must be written first
    if ( !qafile.empty() )
    {
        auto * qa = new EmbedQA( qafile );
        qa -> set_vertex_type( GlobalVertex::MBD );
        qa -> set_truth_jet_node( "AntiKt_Truth_r04" );
        se -> registerSubsystem( qa );
    }
    auto * tree = new EmcFlowTree( outfile );
    tree -> set_segment( segment );
    tree -> set_vertex_type( GlobalVertex::MBD );
    tree -> set_truth_jet_node( "AntiKt_Truth_r04" );
    se -> registerSubsystem( tree );

    se -> run( nEvents );
    se -> End();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif // FUN4ALL_EMCFLOW_C
