#ifndef __DPHI_C__
#define __DPHI_C__

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

void myText( double x, double y, int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

int sim( 
    const std::string & run = "full_run31",
    const std::string & tag = "march17_matched",
    const std::string & outfile = "hadded_jet20_all.root",
    const std::string & indir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2"
)
{   

    
    const std::vector< double > weights { 4.1970e+10 , 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
    const std::vector< double > t_pt_ranges = { -1, 10, 20, 30, 200};
    const std::vector< std::string > sample_names = { "mb", "jet10", "jet20", "jet30" };

    auto fout = new TFile( outfile.c_str(), "RECREATE" );
    auto tout = new TTree( "T", "T" );

    float _zvrtx = 0.0;
    int _cent = 0;
    float _psi2 = 0.0;
    double _weight= 1.0;
    int _sample_id = -1;

    float sumeT_all = 0.0;
    float sumeT_omit = 0.0;

    std::vector< float > tj_e_acc {};
    std::vector< float > tj_pt_acc {};
    std::vector< float > tj_eta_acc {};
    std::vector< float > tj_phi_acc {};
    
    std::vector< float > rj_e_acc {};
    std::vector< float > rj_pt_acc {};
    std::vector< float > rj_eta_acc {};
    std::vector< float > rj_phi_acc {};
    std::vector< float > rj_unsub_pt_acc {};
    std::vector< float > rj_unsub_e_acc {};
    std::vector< float > rj_tj_dr_acc {};
    std::vector< float > rj_tj_id_acc {};

    std::vector< float > mj_e_acc {};
    std::vector< float > mj_pt_acc {};
    std::vector< float > mj_eta_acc {};
    std::vector< float > mj_phi_acc {};
    std::vector< float > mj_tj_dr_acc {};
    std::vector< float > mj_tj_id_acc {};

    std::vector< float > uj_e_acc {};
    std::vector< float > uj_pt_acc {};
    std::vector< float > uj_eta_acc {};
    std::vector< float > uj_phi_acc {};
    std::vector< float > uj_tj_dr_acc {};
    std::vector< float > uj_tj_id_acc {};

    {
        tout -> Branch( "sample_id", &_sample_id, "sample_id/I" );
        tout -> Branch( "zvrtx", &_zvrtx, "zvrtx/F" );
        tout -> Branch( "cent", &_cent, "cent/I" );
        tout -> Branch( "psi2", &_psi2, "psi2/F" );
        tout -> Branch( "weight", &_weight, "weight/D" );
        tout -> Branch( "sumeT_all", &sumeT_all, "sumeT_all/F" );
        tout -> Branch( "sumeT_omit", &sumeT_omit, "sumeT_omit/F" );
        
        tout -> Branch( "tj_e", &tj_e_acc );
        tout -> Branch( "tj_pt", &tj_pt_acc );
        tout -> Branch( "tj_eta", &tj_eta_acc );
        tout -> Branch( "tj_phi", &tj_phi_acc );
        
        tout -> Branch( "rj_e", &rj_e_acc );
        tout -> Branch( "rj_pt", &rj_pt_acc );
        tout -> Branch( "rj_eta", &rj_eta_acc );
        tout -> Branch( "rj_phi", &rj_phi_acc );
        tout -> Branch( "rj_unsub_pt", &rj_unsub_pt_acc );
        tout -> Branch( "rj_unsub_e", &rj_unsub_e_acc );
        tout -> Branch( "rj_tj_dr", &rj_tj_dr_acc );
        tout -> Branch( "rj_tj_id", &rj_tj_id_acc );
        
        tout -> Branch( "mj_e", &mj_e_acc );
        tout -> Branch( "mj_pt", &mj_pt_acc );
        tout -> Branch( "mj_eta", &mj_eta_acc );
        tout -> Branch( "mj_phi", &mj_phi_acc );
        tout -> Branch( "mj_tj_dr", &mj_tj_dr_acc );
        tout -> Branch( "mj_tj_id", &mj_tj_id_acc );
        
        tout -> Branch( "uj_e", &uj_e_acc );
        tout -> Branch( "uj_pt", &uj_pt_acc );    
        tout -> Branch( "uj_eta", &uj_eta_acc );
        tout -> Branch( "uj_phi", &uj_phi_acc );
        tout -> Branch( "uj_tj_dr", &uj_tj_dr_acc );
        tout -> Branch( "uj_tj_id", &uj_tj_id_acc );
    }


    // +1 is inclusive (All files)
    TH1D * h1_tpt1[sample_names.size() + 1];
    TH1D * h1_rpt1[sample_names.size() + 1 ];
    TH1D * h1_mpt1[sample_names.size() + 1 ];
    TH1D * h1_upt1[sample_names.size() + 1];

    TH1D * h1_tpt[sample_names.size() + 1];
    TH1D * h1_rpt[sample_names.size() + 1 ];
    TH1D * h1_mpt[sample_names.size() + 1];
    TH1D * h1_upt[sample_names.size() + 1 ];

    TH1D * h1_tpt_m[sample_names.size() + 1];
    TH1D * h1_rpt_m[sample_names.size() + 1];
    TH1D * h1_mpt_m[sample_names.size() + 1];
    TH1D * h1_upt_m[sample_names.size() + 1];

    TH3D * h3_rpt1_cent_sumeT_all[sample_names.size() + 1];
    TH3D * h3_rpt1_cent_sumeT_omit[sample_names.size() + 1];

    for ( size_t i = 0; i <= sample_names.size(); ++i )
    {
        if ( i == sample_names.size() )
        {
            h1_tpt1[i] = new TH1D("h1_tpt1_all", "h1_tpt1_all", 100, 0, 100 );
            h1_rpt1[i] = new TH1D("h1_rpt1_all", "h1_rpt1_all", 100, 0, 100 );
            h1_mpt1[i] = new TH1D("h1_mpt1_all", "h1_mpt1_all", 100, 0, 100 );
            h1_upt1[i] = new TH1D("h1_upt1_all", "h1_upt1_all", 100, 0, 100 );
            
            h1_tpt[i] = new TH1D("h1_tpt_all", "h1_tpt_all", 100, 0, 100 );
            h1_rpt[i] = new TH1D("h1_rpt_all", "h1_rpt_all", 100, 0, 100 );
            h1_mpt[i] = new TH1D("h1_mpt_all", "h1_mpt_all", 100, 0, 100 );
            h1_upt[i] = new TH1D("h1_upt_all", "h1_upt_all", 100, 0, 100 );

            h1_tpt_m[i] = new TH1D("h1_tpt_m_all", "h1_tpt_m_all", 100, 0, 100 );
            h1_rpt_m[i] = new TH1D("h1_rpt_m_all", "h1_rpt_m_all", 100, 0, 100 );
            h1_mpt_m[i] = new TH1D("h1_mpt_m_all", "h1_mpt_m_all", 100, 0, 100 );
            h1_upt_m[i] = new TH1D("h1_upt_m_all", "h1_upt_m_all", 100, 0, 100 );
            
            h3_rpt1_cent_sumeT_all[i] = new TH3D( "h3_rpt1_cent_sumeT_all_all", "", 100, 0, 100, 100, 0, 100, 210, -100, 2000 );
            h3_rpt1_cent_sumeT_omit[i] = new TH3D( "h3_rpt1_cent_sumeT_omit_all", "", 100, 0, 100, 100, 0, 100, 210, -100, 2000 );
            continue;
        }
        
        h1_tpt1[i] = new TH1D( Form("h1_tpt1_%s", sample_names[i].c_str()), Form("h1_tpt1_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_rpt1[i] = new TH1D( Form("h1_rpt1_%s", sample_names[i].c_str()), Form("h1_rpt1_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_mpt1[i] = new TH1D( Form("h1_mpt1_%s", sample_names[i].c_str()), Form("h1_mpt1_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_upt1[i] = new TH1D( Form("h1_upt1_%s", sample_names[i].c_str()), Form("h1_upt1_%s", sample_names[i].c_str()), 100, 0, 100 );
       
        h1_tpt[i] = new TH1D( Form("h1_tpt_%s", sample_names[i].c_str()), Form("h1_tpt_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_rpt[i] = new TH1D( Form("h1_rpt_%s", sample_names[i].c_str()), Form("h1_rpt_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_mpt[i] = new TH1D( Form("h1_mpt_%s", sample_names[i].c_str()), Form("h1_mpt_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_upt[i] = new TH1D( Form("h1_upt_%s", sample_names[i].c_str()), Form("h1_upt_%s", sample_names[i].c_str()), 100, 0, 100 );
       
        h1_tpt_m[i] = new TH1D( Form("h1_tpt_m_%s", sample_names[i].c_str()), Form("h1_tpt_m_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_rpt_m[i] = new TH1D( Form("h1_rpt_m_%s", sample_names[i].c_str()), Form("h1_rpt_m_%s", sample_names[i].c_str()), 100, 0, 100 );  
        h1_mpt_m[i] = new TH1D( Form("h1_mpt_m_%s", sample_names[i].c_str()), Form("h1_mpt_m_%s", sample_names[i].c_str()), 100, 0, 100 );
        h1_upt_m[i] = new TH1D( Form("h1_upt_m_%s", sample_names[i].c_str()), Form("h1_upt_m_%s", sample_names[i].c_str()), 100, 0, 100 );
    
        h3_rpt1_cent_sumeT_all[i] = new TH3D( Form("h3_rpt1_cent_sumeT_all_%s", sample_names[i].c_str()), "", 100, 0, 100, 100, 0, 100, 210, -100, 2000 );
        h3_rpt1_cent_sumeT_omit[i] = new TH3D( Form("h3_rpt1_cent_sumeT_omit_%s", sample_names[i].c_str()), "", 100, 0, 100, 100, 0, 100, 210, -100, 2000 );
    }   

    std::cout << "Initialized histograms and output tree branches." << std::endl;


    // Loop over input files and fill output tree
    for ( size_t isamp = 0; isamp < sample_names.size(); ++isamp )
    {
        const auto & infile = Form("%s/%s_%s_%s.root", indir.c_str(), run.c_str(), sample_names[isamp].c_str(), tag.c_str());
        std::cout << "Processing file: " << infile << std::endl;

        auto fin = TFile::Open( infile, "READ" );
        if ( !fin || !fin->IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }
        t -> SetBranchStatus("*", false); // disable all branches
        
        float zvrtx = 0.0;
        int cent = 0;
        float psi2 = 0.0;
        
        float sumeT_cemc = 0.0;
        float sumeT_hcalin = 0.0;
        float sumeT_hcalout = 0.0;

        std::vector< float > * tj_e = 0;
        std::vector< float > * tj_pt = 0;
        std::vector< float > * tj_eta = 0;
        std::vector< float > * tj_phi = 0;

        std::vector< float > * rj_e = 0;
        std::vector< float > * rj_pt = 0;
        std::vector< float > * rj_eta = 0;
        std::vector< float > * rj_phi = 0;
        std::vector< float > * rj_unsub_pt = 0;
        std::vector< float > * rj_unsub_e = 0;
        std::vector< float > * rj_tj_dr = 0;
        std::vector< float > * rj_tj_id = 0;

        std::vector< float > * mj_e = 0;
        std::vector< float > * mj_pt = 0;
        std::vector< float > * mj_eta = 0;
        std::vector< float > * mj_phi = 0;
        std::vector< float > * mj_tj_dr = 0;
        std::vector< float > * mj_tj_id = 0;

        std::vector< float > * uj_e = 0;
        std::vector< float > * uj_pt = 0;
        std::vector< float > * uj_eta = 0;
        std::vector< float > * uj_phi = 0;
        std::vector< float > * uj_tj_dr = 0;
        std::vector< float > * uj_tj_id = 0;

        {
            t -> SetBranchStatus( "zvrtx", true );
            t -> SetBranchAddress( "zvrtx", &zvrtx );
            t -> SetBranchStatus( "cent", true );
            t -> SetBranchAddress( "cent", &cent );
            t -> SetBranchStatus( "psi2", true );
            t -> SetBranchAddress( "psi2", &psi2 );

            t -> SetBranchStatus( "sumeT_cemc", true );
            t -> SetBranchAddress( "sumeT_cemc", &sumeT_cemc );
            t -> SetBranchStatus( "sumeT_hcalin", true );
            t -> SetBranchAddress( "sumeT_hcalin", &sumeT_hcalin );
            t -> SetBranchStatus( "sumeT_hcalout", true );
            t -> SetBranchAddress( "sumeT_hcalout", &sumeT_hcalout );
            
            t -> SetBranchStatus( "tj_e", true );
            t -> SetBranchAddress( "tj_e", &tj_e );
            t -> SetBranchStatus( "tj_pt", true );
            t -> SetBranchAddress( "tj_pt", &tj_pt );
            t -> SetBranchStatus( "tj_eta", true );
            t -> SetBranchAddress( "tj_eta", &tj_eta );
            t -> SetBranchStatus( "tj_phi", true );
            t -> SetBranchAddress( "tj_phi", &tj_phi );

            t -> SetBranchStatus( "rj_e", true );
            t -> SetBranchAddress( "rj_e", &rj_e );
            t -> SetBranchStatus( "rj_pt", true );
            t -> SetBranchAddress( "rj_pt", &rj_pt );
            t -> SetBranchStatus( "rj_eta", true );
            t -> SetBranchAddress( "rj_eta", &rj_eta );
            t -> SetBranchStatus( "rj_phi", true );
            t -> SetBranchAddress( "rj_phi", &rj_phi );
            t -> SetBranchStatus( "rj_unsub_e", true );
            t -> SetBranchAddress( "rj_unsub_e", &rj_unsub_e );
            t -> SetBranchStatus( "rj_unsub_pt", true );
            t -> SetBranchAddress( "rj_unsub_pt", &rj_unsub_pt );
            t -> SetBranchStatus( "rj_tj_dr", true );
            t -> SetBranchAddress( "rj_tj_dr", &rj_tj_dr );
            t -> SetBranchStatus( "rj_tj_id", true );
            t -> SetBranchAddress( "rj_tj_id", &rj_tj_id );
        
            t -> SetBranchStatus( "mj_e", true );
            t -> SetBranchAddress( "mj_e", &mj_e );
            t -> SetBranchStatus( "mj_pt", true );
            t -> SetBranchAddress( "mj_pt", &mj_pt );
            t -> SetBranchStatus( "mj_eta", true );
            t -> SetBranchAddress( "mj_eta", &mj_eta );
            t -> SetBranchStatus( "mj_phi", true );
            t -> SetBranchAddress( "mj_phi", &mj_phi );
            t -> SetBranchStatus( "mj_tj_dr", true );
            t -> SetBranchAddress( "mj_tj_dr", &mj_tj_dr );
            t -> SetBranchStatus( "mj_tj_id", true );
            t -> SetBranchAddress( "mj_tj_id", &mj_tj_id );
        
            t -> SetBranchStatus( "uj_e", true );
            t -> SetBranchAddress( "uj_e", &uj_e );
            t -> SetBranchStatus( "uj_pt", true );
            t -> SetBranchAddress( "uj_pt", &uj_pt );
            t -> SetBranchStatus( "uj_eta", true );
            t -> SetBranchAddress( "uj_eta", &uj_eta );
            t -> SetBranchStatus( "uj_phi", true );
            t -> SetBranchAddress( "uj_phi", &uj_phi );
            t -> SetBranchStatus( "uj_tj_dr", true );
            t -> SetBranchAddress( "uj_tj_dr", &uj_tj_dr );
            t -> SetBranchStatus( "uj_tj_id", true );
            t -> SetBranchAddress( "uj_tj_id", &uj_tj_id );
        
        }

        const double tpt1_min = t_pt_ranges[isamp];
        const double tpt1_max = t_pt_ranges[isamp+1];
        const double weight = weights[isamp];
        std::cout << "Sample: " << sample_names[isamp] << ", weight: " << weight << ", truth jet pt range: [" << tpt1_min << ", " << tpt1_max << ")" << std::endl;
        const bool is_mb = (sample_names[isamp] == "mb");
        if ( is_mb )
        {
            std::cout << "Processing MB sample, no truth jet pt cut will be applied." << std::endl;
            continue; // for mb, we want to keep all events to properly calculate weights, so skip rest of loop which applies cuts and fills histograms
        } 
        if (is_mb) std::cout << "Ididn't skip mb sample, this is a bug." << std::endl;
        // Loop over entries in tree and fill output tree
        int naccepted = 0;
        for ( int entry = 0; entry < nentries; ++entry )
        {
            if ( entry % (nentries / 10) == 0 ) std::cout << "Processing entry " << entry << " / " << nentries << std::endl;
            
            t -> GetEntry( entry );
            
            if ( std::abs(zvrtx) > 100 ) continue; // skip events with bad vertex
            
            // get lead truth jet in eta
            bool accept_event = true;

            for ( size_t i = 0; i < tj_pt -> size(); ++i )
            {
                if ( i == 0 ){
                    if ( tj_pt -> at(i) < tpt1_min || tj_pt -> at(i) >= tpt1_max ) 
                    {
                        accept_event = false;
                    }
                }
            }
            if ( is_mb ) accept_event = true; // for mb, we want to keep all events to properly calculate weights

            if ( !accept_event ) continue; // for non-mb samples, apply truth jet pt cut. For mb, we want to keep all events to properly calculate weights

            // clear vectors
            tj_e_acc.clear();
            tj_pt_acc.clear();
            tj_eta_acc.clear();
            tj_phi_acc.clear();
            rj_e_acc.clear();
            rj_pt_acc.clear();
            rj_eta_acc.clear();
            rj_phi_acc.clear();
            rj_unsub_pt_acc.clear();
            rj_unsub_e_acc.clear();
            rj_tj_dr_acc.clear();
            rj_tj_id_acc.clear();
            mj_e_acc.clear();
            mj_pt_acc.clear();
            mj_eta_acc.clear();
            mj_phi_acc.clear();
            mj_tj_dr_acc.clear();
            mj_tj_id_acc.clear();
            uj_e_acc.clear();
            uj_pt_acc.clear();
            uj_eta_acc.clear();
            uj_phi_acc.clear();
            uj_tj_dr_acc.clear();
            uj_tj_id_acc.clear();

            _zvrtx = zvrtx;
            _cent = cent;
            _psi2 = psi2;
            _weight = weight;
            _sample_id = static_cast<int>(isamp);
            
            sumeT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
            sumeT_omit = sumeT_all;

            // find leading two reco 

            for ( size_t i = 0; i < rj_pt -> size(); ++i )
            {
                if ( i > 1 ) break; // only consider leading two jets
                float eT = rj_e -> at(i) / cosh( rj_eta -> at(i) );
                sumeT_omit -= eT;
            }
            
            // fill jet vectors
            for ( size_t i = 0; i < tj_pt -> size(); ++i )
            {
                tj_e_acc.push_back( tj_e -> at(i) );
                tj_pt_acc.push_back( tj_pt -> at(i) );
                tj_eta_acc.push_back( tj_eta -> at(i) );
                tj_phi_acc.push_back( tj_phi -> at(i) );
                if ( i == 0 ) 
                {
                    h1_tpt1[isamp] -> Fill( tj_pt -> at(i) );
                    h1_tpt1[sample_names.size()] -> Fill( tj_pt -> at(i) , weight );
                }
                h1_tpt[isamp] -> Fill( tj_pt -> at(i) );
                h1_tpt[sample_names.size()] -> Fill( tj_pt -> at(i), weight );

                // see if this tjetis matched to a reco jet
                bool matched = false;
                for ( size_t j = 0; j < rj_tj_id -> size(); ++j )
                {
                    if ( rj_tj_id -> at(j) == i ) 
                    {
                        matched = true;
                        break;
                    }
                }
                if ( matched )
                {
                    h1_tpt_m[isamp] -> Fill( tj_pt -> at(i) );
                    h1_tpt_m[sample_names.size()] -> Fill( tj_pt -> at(i), weight );
                }          
            }


            for ( size_t i = 0; i < rj_pt -> size(); ++i )
            {
                if ( rj_pt -> at(i) < 8.0 ) break; // only consider jets above 8 GeV
                rj_e_acc.push_back( rj_e -> at(i) );
                rj_pt_acc.push_back( rj_pt -> at(i) );
                rj_eta_acc.push_back( rj_eta -> at(i) );
                rj_phi_acc.push_back( rj_phi -> at(i) );
                rj_unsub_pt_acc.push_back( rj_unsub_pt -> at(i) );
                rj_unsub_e_acc.push_back( rj_unsub_e -> at(i) );
                if ( i == 0 ) 
                {
                    h1_rpt1[isamp] -> Fill( rj_pt -> at(i) );
                    h3_rpt1_cent_sumeT_all[isamp] -> Fill( rj_pt -> at(i), cent, sumeT_all );
                    h3_rpt1_cent_sumeT_omit[isamp] -> Fill( rj_pt -> at(i), cent, sumeT_omit );
                   
                    h1_rpt1[sample_names.size()] -> Fill( rj_pt -> at(i), weight );
                    h3_rpt1_cent_sumeT_all[sample_names.size()] -> Fill( rj_pt -> at(i), cent, sumeT_all, weight );
                    h3_rpt1_cent_sumeT_omit[sample_names.size()] -> Fill( rj_pt -> at(i), cent, sumeT_omit, weight );
                }

                h1_rpt[isamp] -> Fill( rj_pt -> at(i) );
                h1_rpt[sample_names.size()] -> Fill( rj_pt -> at(i), weight );
                if ( is_mb ) continue; // no need to fill dr and id for mb since we won't be applying lead jet veto
                rj_tj_dr_acc.push_back( rj_tj_dr -> at(i) );
                rj_tj_id_acc.push_back( rj_tj_id -> at(i) );
                if ( rj_tj_id -> at(i) >= 0 ) 
                {
                    h1_rpt_m[isamp] -> Fill( rj_pt -> at(i) );
                    h1_rpt_m[sample_names.size()] -> Fill( rj_pt -> at(i), weight );
                } 
            }
            for ( size_t i = 0; i < mj_pt -> size(); ++i )
            {
                if ( mj_pt -> at(i) < 8.0 ) break; // only consider jets above 8 GeV
                mj_e_acc.push_back( mj_e -> at(i) );
                mj_pt_acc.push_back( mj_pt -> at(i) );
                mj_eta_acc.push_back( mj_eta -> at(i) );
                mj_phi_acc.push_back( mj_phi -> at(i) );
                if ( i == 0 ){
                    h1_mpt1[isamp] -> Fill( mj_pt -> at(i) );
                    h1_mpt1[sample_names.size()] -> Fill( mj_pt -> at(i), weight );
                }
                h1_mpt[isamp] -> Fill( mj_pt -> at(i) );
                h1_mpt[sample_names.size()] -> Fill( mj_pt -> at(i), weight );
                if ( is_mb ) continue; 
                mj_tj_id_acc.push_back( mj_tj_id -> at(i) );  
                if ( mj_tj_id -> at(i) >= 0 ) 
                {
                    h1_mpt_m[isamp] -> Fill( mj_pt -> at(i) );
                    h1_mpt_m[sample_names.size()] -> Fill( mj_pt -> at(i), weight );
                }

            }
            for ( size_t i = 0; i < uj_pt -> size(); ++i )
            {
                if ( uj_pt -> at(i) < 8.0 ) break; // only consider jets above 8 GeV
                uj_e_acc.push_back( uj_e -> at(i) );
                uj_pt_acc.push_back( uj_pt -> at(i) );
                uj_eta_acc.push_back( uj_eta -> at(i) );
                uj_phi_acc.push_back( uj_phi -> at(i) );
                if ( i == 0 )                {
                    h1_upt1[isamp] -> Fill( uj_pt -> at(i) );
                    h1_upt1[sample_names.size()] -> Fill( uj_pt -> at(i), weight );
                }
                h1_upt[isamp] -> Fill( uj_pt -> at(i) );
                h1_upt[sample_names.size()] -> Fill( uj_pt -> at(i), weight );
                if ( is_mb ) continue;
                uj_tj_dr_acc.push_back( uj_tj_dr -> at(i) );
                uj_tj_id_acc.push_back( uj_tj_id -> at(i) ); 
                if ( uj_tj_id -> at(i) >= 0 ) 
                {
                    h1_upt_m[isamp] -> Fill( uj_pt -> at(i) );
                    h1_upt_m[sample_names.size()] -> Fill( uj_pt -> at(i), weight );
                }
            }

            naccepted ++;
            tout -> Fill();
        }
            
        std::cout << "Accepted " << naccepted << " events for sample " << sample_names[isamp] << std::endl;
        std::cout << "Total weight for sample " << sample_names[isamp] << ": " << naccepted * weight << std::endl;
        fin -> Close();
    }

    std::cout << "Writing output file: " << outfile << std::endl;

    fout -> cd();
    tout -> Write();
    for ( size_t i = 0; i <= sample_names.size(); ++i )
    {
        h1_tpt1[i] -> Write();
        h1_rpt1[i] -> Write();
        h1_mpt1[i] -> Write();
        h1_upt1[i] -> Write();
        h1_tpt[i] -> Write();
        h1_rpt[i] -> Write();
        h1_mpt[i] -> Write();
        h1_upt[i] -> Write();
        h1_tpt_m[i] -> Write();
        h1_rpt_m[i] -> Write();
        h1_mpt_m[i] -> Write();
        h1_upt_m[i] -> Write();
        h3_rpt1_cent_sumeT_all[i] -> Write();
        h3_rpt1_cent_sumeT_omit[i] -> Write();
    }

    auto fout_histonly = new TFile( Form("%s_histonly.root", outfile.substr(0, outfile.size()-5).c_str()), "RECREATE" );
    fout_histonly -> cd();
    for ( size_t i = 0; i <= sample_names.size(); ++i )
    {
        h1_tpt1[i] -> Write();
        h1_rpt1[i] -> Write();
        h1_mpt1[i] -> Write();
        h1_upt1[i] -> Write();
        h1_tpt[i] -> Write();
        h1_rpt[i] -> Write();
        h1_mpt[i] -> Write();
        h1_upt[i] -> Write();
        h1_tpt_m[i] -> Write();
        h1_rpt_m[i] -> Write();
        h1_mpt_m[i] -> Write();
        h1_upt_m[i] -> Write();
        h3_rpt1_cent_sumeT_all[i] -> Write();
        h3_rpt1_cent_sumeT_omit[i] -> Write();
    }

    std::cout << "Finished writing output files." << std::endl;

    fout -> Close();
    fout_histonly -> Close();

    std::cout << "All done!" << std::endl;

    return 0;
}

int dat( 
    const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", 
    const std::string & outfile = "dr_04_grl_v4_pt1_25gev.root" )
{
    
    std::cout << "Starting to make weights..." << std::endl;

    auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    auto t = (TTree*)fin -> Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }
    t -> SetBranchStatus("*", false); // disable all branches

    int cent = -1;
    float zvrtx = -999;
    float sum_eT_all = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_unsub_pT = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_eta = 0;
    {
        t -> SetBranchStatus("cent", true);
        t -> SetBranchStatus("zvrtx", true);
        t -> SetBranchStatus("sum_eT_all", true);
        t -> SetBranchStatus("jet_pT", true);
        t -> SetBranchStatus("jet_unsub_pT", true);
        t -> SetBranchStatus("jet_unsub_E", true);
        t -> SetBranchStatus("jet_E", true);
        t -> SetBranchStatus("jet_phi", true);
        t -> SetBranchStatus("jet_eta", true);
        t -> SetBranchAddress("cent", &cent);
        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchAddress("sum_eT_all", &sum_eT_all);
        t -> SetBranchAddress("jet_pT", &jet_pT);
        t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);
        t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
        t -> SetBranchAddress("jet_E", &jet_E);
        t -> SetBranchAddress("jet_phi", &jet_phi);
        t -> SetBranchAddress("jet_eta", &jet_eta);
    }
    std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;

    int _sample_id = 0; // mb
    float _sumeT_omit = 0.0;

    std::vector< float > rj_e_acc {};
    std::vector< float > rj_pt_acc {};
    std::vector< float > rj_eta_acc {};
    std::vector< float > rj_phi_acc {};
    std::vector< float > rj_unsub_pt_acc {};
    std::vector< float > rj_unsub_e_acc {};

    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    double weight = 1.0;
    tout -> Branch( "sample_id", &_sample_id, "sample_id/I" );
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "cent", &cent, "cent/I" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "sumeT_all", &sum_eT_all, "sumeT_all/F" );
    tout -> Branch( "sumeT_omit", &_sumeT_omit, "sumeT_omit/F" );
    tout -> Branch( "rj_e", &rj_e_acc );
    tout -> Branch( "rj_pt", &rj_pt_acc );
    tout -> Branch( "rj_eta", &rj_eta_acc );
    tout -> Branch( "rj_phi", &rj_phi_acc );
    tout -> Branch( "rj_unsub_pt", &rj_unsub_pt_acc );
    tout -> Branch( "rj_unsub_e", &rj_unsub_e_acc );

    TH1D * h1_rpt1 = new TH1D("h1_rpt1_all", "h1_rpt1_all", 100, 0, 100 );
    TH1D * h1_upt1 = new TH1D("h1_upt1_all", "h1_upt1_all", 100, 0, 100 );
    TH1D * h1_rpt = new TH1D("h1_rpt_all", "h1_rpt_all", 100, 0, 100 );
    TH1D * h1_upt = new TH1D("h1_upt_all", "h1_upt_all", 100, 0, 100 );
    TH3D * h3_rpt1_cent_sumeT_all = new TH3D( "h3_rpt1_cent_sumeT_all_all", "", 100, 0, 100, 100, 0, 100, 210, -100, 2000 );
    TH3D * h3_rpt1_cent_sumeT_omit = new TH3D( "h3_rpt1_cent_sumeT_omit_all", "", 100, 0, 100, 100, 0, 100, 210, -100, 2000 );

    std::cout << "Starting to loop over entries..." << std::endl;
    for ( int j = 0; j < nentries; ++j )
    {
        if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
        t -> GetEntry(j);
        if ( std::abs(zvrtx) > 100 ) { continue; } // skip events with bad vertex

        weight = 1.0; // for data, weight is always 1
        _sample_id = 0; // for data, sample_id is always 0 (mb)

        // clear vectors
        rj_e_acc.clear();
        rj_pt_acc.clear();
        rj_eta_acc.clear();
        rj_phi_acc.clear();
        rj_unsub_pt_acc.clear();
        rj_unsub_e_acc.clear(); 

        // data actually isn't sorted already
        std::vector<  std::pair< size_t, float> > acc_jet{};
        for ( size_t i = 0; i < jet_pT -> size(); ++i )
        {
            if ( jet_pT -> at(i) < 8.0 ) continue; // only consider jets above 8 GeV
            if ( !AnaUtils::accept_jet_eta( jet_eta -> at(i) , zvrtx , 0.3 ) ) continue;
            if ( jet_E -> at(i) <= 0 ) continue; // skip jets with negative energy (shouldn't be any, but just in case)
            acc_jet.push_back( std::make_pair(i, jet_pT -> at(i)) );
        }
        // sort jets by pT
        std::sort( acc_jet.begin(), acc_jet.end(), []( const std::pair<size_t, float> & a, const std::pair<size_t, float> & b ) {
            return a.second > b.second; // sort in descending order
        } );

        _sumeT_omit = sum_eT_all;
        for ( size_t i = 0; i < acc_jet.size(); ++i )
        {
            if ( i > 1 ) break; // only consider leading two jets for sumeT_omit
            float eT = jet_E -> at( acc_jet[i].first ) / cosh( jet_eta -> at( acc_jet[i].first ) );
            _sumeT_omit -= eT;
        }

        for ( size_t i = 0; i < acc_jet.size(); ++i )
        {
            size_t idx = acc_jet[i].first;
            rj_e_acc.push_back( jet_E -> at(idx) );
            rj_pt_acc.push_back( jet_pT -> at(idx) );
            rj_eta_acc.push_back( jet_eta -> at(idx) );
            rj_phi_acc.push_back( jet_phi -> at(idx) );
            rj_unsub_pt_acc.push_back( jet_unsub_pT -> at(idx) );
            rj_unsub_e_acc.push_back( jet_unsub_E -> at(idx) );
        
           
            if ( i == 0 ) 
            {
                h1_rpt1 -> Fill( jet_pT -> at(idx) );
                h3_rpt1_cent_sumeT_all -> Fill( jet_pT -> at(idx), cent, sum_eT_all );
                h3_rpt1_cent_sumeT_omit -> Fill( jet_pT -> at(idx), cent, _sumeT_omit );
                h1_upt1 -> Fill( jet_unsub_pT -> at(idx) );
            }
            h1_rpt -> Fill( jet_pT -> at(idx) );
            h1_upt -> Fill( jet_unsub_pT -> at(idx) );
        }
        tout -> Fill();
        

        
    } // end loop over entries
   
    std::cout << "Finished looping over entries. Now writing output file..." << std::endl;
    fout -> cd();
    tout -> Write();
    h1_rpt1 -> Write();
    h1_upt1 -> Write();
    h1_rpt -> Write();
    h1_upt -> Write();
    h3_rpt1_cent_sumeT_all -> Write();
    h3_rpt1_cent_sumeT_omit -> Write();
    
    auto fout_histonly = new TFile( Form("%s_histonly.root", outfile.substr(0, outfile.size()-5).c_str()), "RECREATE" );
    fout_histonly -> cd();
    h1_rpt1 -> Write();
    h1_upt1 -> Write();
    h1_rpt -> Write();
    h1_upt -> Write();
    h3_rpt1_cent_sumeT_all -> Write();
    h3_rpt1_cent_sumeT_omit -> Write();

    std::cout << "Finished writing output files." << std::endl;
    std::cout << "All done!" << std::endl;
    fout -> Close();
    fout_histonly -> Close();

    return 0;
}

int preprocess()
{
    std::string run31_file = "rootfiles/full_run31_march17_matched_prcocessed.root";
    std::string scaled_run31_file = "rootfiles/full_run31_scaled_march17_matched_prcocessed.root";
    if ( gSystem -> AccessPathName( run31_file.c_str() ) != 0 )
    {
        std::cerr << "Error: File " << run31_file << " does not exist. Please run the sim function with the appropriate input and output file names." << std::endl;
        sim(
            "full_run31",
            "march17_matched",
            "rootfiles/full_run31_march17_matched_prcocessed.root"
        );
    }
    if ( gSystem -> AccessPathName( scaled_run31_file.c_str() ) != 0 )
    {       
        std::cerr << "Error: File " << scaled_run31_file << " does not exist. Please run the sim function with the appropriate input and output file names." << std::endl;
        sim(
            "full_run31",
            "scaled_march17_matched",
            "rootfiles/full_run31_scaled_march17_matched_prcocessed.root"
        );
    }
    std::string data_file = "rootfiles/run2auau_dr04_grl_v4_pt1_8gev.root";
    if ( gSystem -> AccessPathName( data_file.c_str() ) != 0 )
    {
        std::cerr << "Error: File " << data_file << " does not exist. Please run the dat function with the appropriate input and output file names." << std::endl;
        dat(
            "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root",
            "rootfiles/run2auau_dr04_grl_v4_pt1_8gev.root"
        );
    }
    
    return 0;
}

TH1D * get_sumeT_weight( const std::string & datfile, const std::string & simfile, 
    const int cent_min, const int cent_max, const float pT1_min, const float pT1_max = -1 ,
    const std::string & prefix = ""
) 
{
    // open data and sim files
    auto f_dat = TFile::Open( datfile.c_str(), "READ" );
    if ( !f_dat || !f_dat -> IsOpen() ) { std::cerr << "Error: Could not open data file: " << datfile << std::endl; return nullptr; }
    auto f_sim = TFile::Open( simfile.c_str(), "READ" );
    if ( !f_sim || !f_sim -> IsOpen() ) { std::cerr << "Error: Could not open sim file: " << simfile << std::endl; return nullptr; }

    // get 3D histograms of leading jet pT vs centrality vs sumeT for data and sim
    // x, y, z = pt, cent, sumeT_omit
    auto h3_dat = (TH3D*)f_dat -> Get("h3_rpt1_cent_sumeT_omit_all") -> Clone("h3_dat");
    auto h3_sim = (TH3D*)f_sim -> Get("h3_rpt1_cent_sumeT_omit_all") -> Clone("h3_sim");
    h3_dat -> SetDirectory(0);
    h3_sim -> SetDirectory(0);
    h3_dat -> Sumw2();
    h3_sim -> Sumw2();
    f_dat -> Close();
    f_sim -> Close();

    int binpt1_min = h3_dat -> GetXaxis() -> FindBin( pT1_min );
    int binpt1_max = pT1_max > 0 ? h3_dat -> GetXaxis() -> FindBin( pT1_max ) : h3_dat -> GetXaxis() -> GetNbins();
    int bincent_min = h3_dat -> GetYaxis() -> FindBin( cent_min - 0.5 ); // subtract 0.5 to get correct bin since centrality bins are 0-5, 5-10, etc
    int bincent_max = h3_dat -> GetYaxis() -> FindBin( cent_max - 0.5 );

    h3_dat -> GetXaxis() -> SetRange( binpt1_min, binpt1_max );
    h3_dat -> GetYaxis() -> SetRange( bincent_min, bincent_max );
    h3_sim -> GetXaxis() -> SetRange( binpt1_min, binpt1_max );
    h3_sim -> GetYaxis() -> SetRange( 1, h3_sim -> GetYaxis() -> GetNbins() ); // for sim, we will

    auto h1_cent_dat = (TH1D*)h3_dat -> ProjectionY() -> Clone("h1_cent_dat");
    auto h1_cent_sim = (TH1D*)h3_sim -> ProjectionY() -> Clone("h1_cent_sim");
    auto h1_pt_dat = (TH1D*)h3_dat -> ProjectionX() -> Clone("h1_pt_dat");
    auto h1_pt_sim = (TH1D*)h3_sim -> ProjectionX() -> Clone("h1_pt_sim");
    auto h1_sumeT_dat = (TH1D*)h3_dat -> ProjectionZ() -> Clone("h1_sumeT_dat");
    auto h1_sumeT_sim = (TH1D*)h3_sim -> ProjectionZ() -> Clone("h1_sumeT_sim");


    auto h1_dat = (TH1D*)h1_sumeT_dat -> Clone("h1_dat");
    auto h1_sim = (TH1D*)h1_sumeT_sim -> Clone("h1_sim");
    h1_dat -> Scale( 1.0 / h1_dat -> Integral() );
    h1_sim -> Scale( 1.0 / h1_sim -> Integral() );

    // ratio of data to sim
    auto h1_w = (TH1D*)h1_dat -> Clone("h1_weight");
    h1_w -> Divide( h1_sim );

    SetsPhenixStyle();

    auto c = new TCanvas();
    auto h1_sim_dup = (TH1D*)h1_sim -> Clone("h1_sim_dup");
    h1_sim_dup -> Multiply( h1_w );
    h1_dat -> SetLineColor(kBlack);
    h1_dat -> SetMarkerStyle(20);
    h1_sim -> SetLineColor(kRed);
    h1_sim -> SetLineStyle(2);
    h1_sim_dup -> SetLineColor(kBlue);
    h1_sim_dup -> SetLineStyle(3);
    h1_dat -> Draw("hist");
    h1_sim -> Draw("hist same");
    h1_sim_dup -> Draw("hist same");
    h1_dat -> GetXaxis() -> SetTitle("#SigmaE_{T} (GeV)");
    h1_dat -> GetYaxis() -> SetTitle("Normalized Entries");
    myText( 0.15, 0.85, kBlack, Form("cent = %d-%d%%", cent_min, cent_max) );
    myText( 0.15, 0.80, kBlack, Form("p_{T,1} = %.1f-%.1f GeV", pT1_min, pT1_max > 0 ? pT1_max : 100.0) );
    myText( 0.15, 0.75, kBlack ," Data");
    myText( 0.15, 0.70, kRed, " Sim");
    myText( 0.15, 0.65, kBlue, " Sim x Weight");
    c -> SaveAs( Form("%ssumeT_weights_cent%d-%d_pt1_%.1f-%.1f.png", prefix.c_str(), cent_min, cent_max, pT1_min, pT1_max > 0 ? pT1_max : 100.0) );
    // c -> SaveAs( Form("
        // sumeT_weights_cent%d-%d_pt1_%.1f-%.1f.png", cent_min, cent_max, pT1_min, pT1_max > 0 ? pT1_max : 100.0) );
    delete c;

    // auto fout = TFile::Open( Form("sumeT_weights_cent%d-%d_pt1_%.1f-%.1f.root", cent_min, cent_max, pT1_min, pT1_max > 0 ? pT1_max : 100.0), "RECREATE" );
    auto fout = new TFile( Form("%ssumeT_weights_cent%d-%d_pt1_%.1f-%.1f.root", prefix.c_str(), cent_min, cent_max, pT1_min, pT1_max > 0 ? pT1_max : 100.0), "RECREATE" );
    fout -> cd();
    h1_w -> Write();
    h3_dat -> Write();
    h3_sim -> Write();
    h1_dat -> Write();
    h1_sim -> Write();
    h1_sim_dup -> Write();
    h1_sumeT_dat -> Write();
    h1_sumeT_sim -> Write();
    h1_pt_dat -> Write();
    h1_pt_sim -> Write();
    h1_cent_dat -> Write();
    h1_cent_sim -> Write();
    fout -> Close();

    std::cout << "Successfully calculated weights." << std::endl;
    return h1_w;
}

int calc_dphi ( 
    const std::string & infile, 
    const int cent_min, const int cent_max, 
    const float pT1_min, const float pT1_max,
    const float pT2_min, const float pT2_max,
    const std::string & outfile = "dphi.root",
    TH1D * h1_weight = nullptr )
{
    auto f = TFile::Open( infile.c_str(), "READ" );
    if ( !f || !f -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    auto t = (TTree*)f -> Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }
    t -> SetBranchStatus("*", false); // disable all branches
    // only the rjets
    float zvrtx = -999;
    int cent = -1;
    double weight = 1.0;
    float sumeT_all = 0, sumeT_omit = 0;
    std::vector< float > * rj_pt = 0;
    std::vector< float > * rj_phi = 0;
    std::vector< float > * rj_eta = 0;
    {
        t -> SetBranchStatus("zvrtx", true);
        t -> SetBranchStatus("cent", true);
        t -> SetBranchStatus("weight", true);
        t -> SetBranchStatus("sumeT_all", true);
        t -> SetBranchStatus("sumeT_omit", true);
        t -> SetBranchStatus("rj_pt", true);
        t -> SetBranchStatus("rj_phi", true);
        t -> SetBranchStatus("rj_eta", true);
        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchAddress("cent", &cent);
        t -> SetBranchAddress("weight", &weight);
        t -> SetBranchAddress("sumeT_all", &sumeT_all);
        t -> SetBranchAddress("sumeT_omit", &sumeT_omit);
        t -> SetBranchAddress("rj_pt", &rj_pt);
        t -> SetBranchAddress("rj_phi", &rj_phi);
        t -> SetBranchAddress("rj_eta", &rj_eta);
    }
    if ( h1_weight ) 
    {
        h1_weight -> SetDirectory(0);
    }

    TH1D * h1_dphi = new TH1D("h1_dphi", "h1_dphi", 32 , 0 , TMath::Pi() );
    TH1D * h1_dphi_excl = new TH1D("h1_dphi_excl", "h1_dphi_excl", 32 , 0 , TMath::Pi() );
    TH1D * h1_dphi_deta = new TH1D("h1_dphi_deta", "h1_dphi_deta", 32 , 0 , TMath::Pi() );

    TH1D * h1_nleads = new TH1D("h1_nleads", "h1_nleads", 210, -100, 2000 );
    TH1D * h1_cent = new TH1D("h1_cent", "h1_cent", 100, 0, 100 );
    TH1D * h1_sumeT = new TH1D("h1_sumeT", "h1_sumeT", 210, -100, 2000 );
    TH1D * h1_pt1 = new TH1D("h1_pt1", "h1_pt1", 100, 0, 100 );

    for ( int j = 0; j < nentries; ++j )
    {
        if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
        t -> GetEntry(j);

        double w = 1.0;
        double entry_weight = weight;
        if ( h1_weight ) 
        {
            int weight_bin = h1_weight -> FindBin( sumeT_omit );
            w = h1_weight -> GetBinContent( weight_bin );
        }
        if ( w == 0 ) continue; // skip events that have zero weight
        entry_weight = entry_weight * w;
        entry_weight = 1.0;
        if ( cent < cent_min || cent >= cent_max ) continue; // apply centrality selection

        

        float pt1 = rj_pt -> size() > 0 ? rj_pt -> at(0) : -1;
        if ( pt1 < pT1_min || (pT1_max > 0 && pt1 >= pT1_max) ) continue; // apply leading jet pT selection
        
        h1_nleads -> Fill( sumeT_omit, entry_weight );
        h1_cent -> Fill( cent, entry_weight );
        h1_sumeT -> Fill( sumeT_omit, entry_weight );
        h1_pt1 -> Fill( pt1, entry_weight );

        for ( size_t i = 1; i < rj_pt -> size(); ++i )
        {
            float pt2 = rj_pt -> at(i);
            if ( pt2 < pT2_min || (pT2_max > 0 && pt2 >= pT2_max) ) continue; // apply subleading jet pT selection
            float dphi = AnaUtils::dphi_wrap( rj_phi -> at(0), rj_phi -> at(i) );
            float deta = AnaUtils::deta_abs( rj_eta -> at(0), rj_eta -> at(i) );
            h1_dphi -> Fill( dphi, entry_weight );
            if ( deta > 0.8 ) 
            {
                h1_dphi_deta -> Fill( dphi, entry_weight );
            }
            if (i == 1) // only fill exclusive leading-subleading dphi
            {
            h1_dphi_excl -> Fill( dphi, entry_weight );
            }
        }
    }
    std::cout << "Finished looping over entries. Now writing output file..." << std::endl;
    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    fout -> cd();
    h1_dphi -> Write();
    h1_nleads -> Write();
    h1_cent -> Write();
    h1_sumeT -> Write();
    h1_pt1 -> Write();
    h1_dphi_excl -> Write();
    h1_dphi_deta -> Write();
    fout -> Close();
    std::cout << "Finished writing output file." << std::endl;
    f -> Close();
    return 0;

}

int dphi()
{
    if (true) preprocess();

    std::string run31_file = "rootfiles/full_run31_march17_matched_prcocessed.root";
    std::string scaled_run31_file = "rootfiles/full_run31_scaled_march17_matched_prcocessed.root";
    std::string data_file = "rootfiles/run2auau_dr04_grl_v4_pt1_8gev.root";

    SetsPhenixStyle();

    const int CENTBINS[] = { 0, 10 };
    const int NCENTBINS = sizeof(CENTBINS) / sizeof(int) - 1;
    
    float pT1_min = 25.0;
    float pT1_max = -1.0;
    float pT2_min = 8.0;
    float pT2_max = -1.0;
    float deta_min = 0.0;

    gSystem ->Exec( "mkdir -p weights" );
    gSystem ->Exec( "mkdir -p rootfiles" );
    for ( int i = 0; i < NCENTBINS; ++i )
    {
        int cent_min = CENTBINS[i];
        int cent_max = CENTBINS[i+1];
        std::cout << "Calculating weights and dphi for centrality bin " << cent_min << "-" << cent_max << "%" << std::endl;

        auto h1_w_cent = get_sumeT_weight( data_file, scaled_run31_file, cent_min, cent_max, pT1_min, pT1_max , "weights/scaled_" );
        calc_dphi( 
            scaled_run31_file, 0, 100, pT1_min, pT1_max, pT2_min, pT2_max, 
            Form("rootfiles/dphi_scaled_run31_cent%d-%d.root", cent_min, cent_max),
            h1_w_cent 
        );
        
        auto h1_w_cent_MB = get_sumeT_weight( data_file, scaled_run31_file, cent_min, cent_max, 0.0, -1.0 , "weights/scaled_mb_" );
        calc_dphi( 
            scaled_run31_file, 0, 100, pT1_min, pT1_max, pT2_min, pT2_max,
            Form("rootfiles/dphi_scaled_run31_cent%d-%d_MB.root", cent_min, cent_max),
            h1_w_cent_MB
        );
        
        auto h1_w_cent2 = get_sumeT_weight( data_file, run31_file, cent_min, cent_max, pT1_min, pT1_max , "weights/unscaled_" );
        calc_dphi( 
            run31_file, 0, 100, pT1_min, pT1_max, pT2_min, pT2_max, 
            Form("rootfiles/dphi_run31_cent%d-%d.root", cent_min, cent_max),
            h1_w_cent2
        );
        
        auto h1_w_cent2_MB = get_sumeT_weight( data_file, run31_file, cent_min, cent_max, 0.0, -1.0 , "weights/unscaled_mb_" );
        calc_dphi( 
            run31_file, 0, 100, pT1_min, pT1_max, pT2_min, pT2_max,
            Form("rootfiles/dphi_run31_cent%d-%d_MB.root", cent_min, cent_max),
            h1_w_cent2_MB
        );

        // calc_dphi( data_file, 
        //     cent_min, cent_max,
        //     pT1_min, pT1_max,
        //     pT2_min, pT2_max,
        //     Form("rootfiles/dphi_data_cent%d-%d.root", cent_min, cent_max)
        // );
    }

    std::cout << "All done!" << std::endl;
    return 0;
}

#endif