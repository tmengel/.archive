#ifndef _PLOT_ALL_C_
#define _PLOT_ALL_C_

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const int CENT_I = 0;
const int CENT_F = 10;
const float RECO_PT_THRES = 25.0;
// const double w_10 = 3.997e+06 / 2184801.0;
// const double w_20 = 6.218e+04 / 2126361.0;
// const double w_30 = 2.502e+03 / 2071435.0;



void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}


int plot_type(const std::string & type = "scaled")
{

    std::string indir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2/";
    // std::string type = "scaled";
    const std::string & outdir  = Form("plots_%s", type.c_str() );

    const std::vector< std::string > infiles = {
        Form("%s/full_run31_jet10_%s_v2.root", indir.c_str(), type.c_str()),
        Form("%s/full_run31_jet20_%s_v2.root", indir.c_str(), type.c_str()),
        Form("%s/full_run31_jet30_%s_v2.root", indir.c_str(), type.c_str()),
    };
    // 
    const std::vector<double> weights { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
    const std::vector< double > t_pt_min = { 10, 20, 30 };
    const std::vector< double > t_pt_max = { 20, 30, 200 };
    const std::vector< double > r_pt_min = { -1, -1, -1 };
    const std::vector< double > r_pt_max = { 200, 200, 200 };

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    SetsPhenixStyle();

    

    TH1F * h1_cent[infiles.size()];
    TH1F * h1_zvrtx[infiles.size()];
    TH1F * h1_tpT[infiles.size()];
    TH1F * h1_tpT_matched[infiles.size()];
    TH1F * h1_tpT_unmatched[infiles.size()];
    TH1F * h1_tpT_matched_rpT_above_thres[infiles.size()];
    TH1F * h1_tpT1[infiles.size()];
    TH1F * h1_tpT1_matched[infiles.size()];
    TH1F * h1_tpT1_unmatched[infiles.size()];
    TH1F * h1_tpT1_matched_rpT_above_thres[infiles.size()];
    TH1F * h1_rpT[infiles.size()];
    TH1F * h1_rpT_matched[infiles.size()];
    TH1F * h1_rpT_unmatched[infiles.size()];

    // auto h1_cent = new TH1F( "h_cent", "h_cent", 100, 0, 100 );
    // auto h1_zvrtx = new TH1F( "h_zvrtx", "h_zvrtx", 100, -100, 100 );
    
    // auto h1_tpT = new TH1F( "h_tpT", "h_tpT", 200, 0, 100 );
    // auto h1_tpT_matched = new TH1F( "h_tpT_matched", "h_tpT_matched", 200, 0, 100 );
    // auto h1_tpT_unmatched = new TH1F( "h_tpT_unmatched", "h_tpT_unmatched", 200, 0, 100 );
    // auto h1_tpT_matched_rpT_above_thres = new TH1F( "h_tpT_matched_rpT_above_thres", "h_tpT_matched_rpT_above_thres", 200, 0, 100 );
    
    // auto h1_tpT1 = new TH1F( "h_tpT1", "h_tpT1", 200, 0, 100 );
    // auto h1_tpT1_matched = new TH1F( "h_tpT1_matched", "h_tpT1_matched", 200, 0, 100 );
    // auto h1_tpT1_unmatched = new TH1F( "h_tpT1_unmatched", "h_tpT1_unmatched", 200, 0, 100 );
    // auto h1_tpT1_matched_rpT_above_thres = new TH1F( "h_tpT1_matched_rpT_above_thres", "h_tpT1_matched_rpT_above_thres", 200, 0, 100 );
   
    // auto h1_rpT = new TH1F( "h_rpT", "h_rpT", 200, 0, 100 );
    // auto h1_rpT_matched = new TH1F( "h_rpT_matched", "h_rpT_matched", 200, 0, 100 );
    // auto h1_rpT_unmatched = new TH1F( "h_rpT_unmatched", "h_rpT_unmatched", 200, 0, 100 );

    auto h1_cent_all = new TH1F( "h_cent_all", "h_cent_all", 50, 0, 100 );
    auto h1_zvrtx_all = new TH1F( "h_zvrtx_all", "h_zvrtx_all", 50, -100, 100 );
    auto h1_tpT_all = new TH1F( "h_tpT_all", "h_tpT_all", 50, 0, 100 );
    auto h1_tpT_matched_all = new TH1F( "h_tpT_matched_all", "h_tpT_matched_all", 50, 0, 100 );
    auto h1_tpT_unmatched_all = new TH1F( "h_tpT_unmatched_all", "h_tpT_unmatched_all", 50, 0, 100 );
    auto h1_tpT_matched_rpT_above_thres_all = new TH1F( "h_tpT_matched_rpT_above_thres_all", "h_tpT_matched_rpT_above_thres_all", 50, 0, 100 );
    auto h1_tpT1_all = new TH1F( "h_tpT1_all", "h_tpT1_all", 50, 0, 100 );
    auto h1_tpT1_matched_all = new TH1F( "h_tpT1_matched_all", "h_tpT1_matched_all", 50, 0, 100 );
    auto h1_tpT1_unmatched_all = new TH1F( "h_tpT1_unmatched_all", "h_tpT1_unmatched_all", 50, 0, 100 );
    auto h1_tpT1_matched_rpT_above_thres_all = new TH1F( "h_tpT1_matched_rpT_above_thres_all", "h_tpT1_matched_rpT_above_thres_all", 50, 0, 100 );
    auto h1_rpT_all = new TH1F( "h_rpT_all", "h_rpT_all", 50, 0, 100 );
    auto h1_rpT_matched_all = new TH1F( "h_rpT_matched_all", "h_rpT_matched_all", 50, 0, 100 );
    auto h1_rpT_unmatched_all = new TH1F( "h_rpT_unmatched_all", "h_rpT_unmatched_all", 50, 0, 100 );

    auto fout = TFile::Open( Form("%s/jet_pt_comparison.root", outdir.c_str()), "RECREATE" );
    fout -> cd();
    // start loop over input files
    for ( size_t i = 0; i < infiles.size(); ++i )
    {
        const std::string & infile = infiles[i];


        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t )
        {
            std::cerr << "Error: Could not find T in file: " << infile << std::endl;
            return -1;
        }

        int nentries = t -> GetEntries();

        double this_weight = weights[i] ;
        double this_t_pt_min = t_pt_min[i];
        double this_t_pt_max = t_pt_max[i];
        double this_r_pt_min = r_pt_min[i];
        double this_r_pt_max = r_pt_max[i];
        std::cout << "Processing file: " << infile << std::endl;
        std::cout << "Entries: " << nentries << std::endl;
        std::cout << "Weight: " << this_weight << std::endl;
        std::cout << "Truth jet pT range: [" << this_t_pt_min << ", " << this_t_pt_max << "]" << std::endl;
        std::cout << "Reco jet pT range: [" << this_r_pt_min << ", " << this_r_pt_max << "]" << std::endl;

        float zvrtx;
        int cent;
        std::vector< float > * tjet_e = 0;
        std::vector< float > * tjet_pT = 0;
        std::vector< float > * tjet_eta = 0;
        std::vector< float > * tjet_phi = 0;
        std::vector< float > * tjet_near_rjet_dR = 0;
        std::vector< float > * tjet_near_rjet_id = 0;
        std::vector< float > * rjet_e = 0;
        std::vector< float > * rjet_pT = 0;
        std::vector< float > * rjet_eta = 0;
        std::vector< float > * rjet_phi = 0;
        std::vector< float > * rjet_unsub_pT = 0;
        std::vector< float > * rjet_unsub_E = 0;
        std::vector< float > * rjet_near_tjet_dR = 0;
        std::vector< float > * rjet_near_tjet_id = 0;

        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchAddress("cent", &cent);
        t -> SetBranchAddress("tj_e", &tjet_e);
        t -> SetBranchAddress("tj_pt", &tjet_pT);
        t -> SetBranchAddress("tj_eta", &tjet_eta);
        t -> SetBranchAddress("tj_phi", &tjet_phi);
        t -> SetBranchAddress("tj_rj_dr", &tjet_near_rjet_dR);
        t -> SetBranchAddress("tj_rj_id", &tjet_near_rjet_id);
        t -> SetBranchAddress("rj_e", &rjet_e);
        t -> SetBranchAddress("rj_pt", &rjet_pT);
        t -> SetBranchAddress("rj_eta", &rjet_eta);
        t -> SetBranchAddress("rj_phi", &rjet_phi);
        t -> SetBranchAddress("rj_unsub_pt", &rjet_unsub_pT);
        t -> SetBranchAddress("rj_unsub_e", &rjet_unsub_E);
        t -> SetBranchAddress("rj_tj_dr", &rjet_near_tjet_dR);
        t -> SetBranchAddress("rj_tj_id", &rjet_near_tjet_id);

        // init histograms for this file
        h1_cent[i] = new TH1F( Form("h_cent_%zu", i), Form("h_cent_%zu", i), 100, 0, 100 );
        h1_zvrtx[i] = new TH1F( Form("h_zvrtx_%zu", i), Form("h_zvrtx_%zu", i), 100, -100, 100 );
        h1_tpT[i] = new TH1F( Form("h_tpT_%zu", i), Form("h_tpT_%zu", i), 200, 0, 100 );
        h1_tpT_matched[i] = new TH1F( Form("h_tpT_matched_%zu", i), Form("h_tpT_matched_%zu", i), 200, 0, 100 );
        h1_tpT_unmatched[i] = new TH1F( Form("h_tpT_unmatched_%zu", i), Form("h_tpT_unmatched_%zu", i), 200, 0, 100 );
        h1_tpT_matched_rpT_above_thres[i] = new TH1F( Form("h_tpT_matched_rpT_above_thres_%zu", i), Form("h_tpT_matched_rpT_above_thres_%zu", i), 200, 0, 100 );
        h1_tpT1[i] = new TH1F( Form("h_tpT1_%zu", i), Form("h_tpT1_%zu", i), 200, 0, 100 );
        h1_tpT1_matched[i] = new TH1F( Form("h_tpT1_matched_%zu", i), Form("h_tpT1_matched_%zu", i), 200, 0, 100 );
        h1_tpT1_unmatched[i] = new TH1F( Form("h_tpT1_unmatched_%zu", i), Form("h_tpT1_unmatched_%zu", i), 200, 0, 100 );
        h1_tpT1_matched_rpT_above_thres[i] = new TH1F( Form("h_tpT1_matched_rpT_above_thres_%zu", i), Form("h_tpT1_matched_rpT_above_thres_%zu", i), 200, 0, 100 );
        h1_rpT[i] = new TH1F( Form("h_rpT_%zu", i), Form("h_rpT_%zu", i), 200, 0, 100 );
        h1_rpT_matched[i] = new TH1F( Form("h_rpT_matched_%zu", i), Form("h_rpT_matched_%zu", i), 200, 0, 100 );
        h1_rpT_unmatched[i] = new TH1F( Form("h_rpT_unmatched_%zu", i), Form("h_rpT_unmatched_%zu", i), 200, 0, 100 );


       

        std::vector< float > weights {};
        std::vector< int > naccs  {};
        int nacc = 0;
        for ( int j = 0; j < nentries; ++j )
        {
            if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
            
            t -> GetEntry(j);
            
            if ( cent <= CENT_I || cent > CENT_F )
            {
                continue;
            }

            h1_cent[i] -> Fill( cent );
            h1_zvrtx[i] -> Fill( zvrtx );
            h1_cent_all -> Fill( cent , this_weight );
            h1_zvrtx_all -> Fill( zvrtx , this_weight );
            
            
            float pt_lead = -1;
            for ( size_t itjet = 0; itjet < tjet_pT->size(); ++itjet )
            {
                if ( tjet_pT->at(itjet) > pt_lead )
                {
                    pt_lead = tjet_pT->at(itjet);
                }
            }
            if ( pt_lead <= this_t_pt_min || pt_lead > this_t_pt_max )
            {
                continue;
            }
            // pt_lead = -1;
            // for ( size_t ijet = 0; ijet < rjet_pT->size(); ++ijet )
            // {
            //     if ( rjet_pT->at(ijet) > pt_lead )
            //     {
            //         pt_lead = rjet_pT->at(ijet);
            //     }
            // }
            // if ( pt_lead < this_r_pt_min || pt_lead > this_r_pt_min )
            // {
            //     continue;
            // }

            nacc++;

            for ( size_t itjet = 0; itjet < tjet_pT->size(); ++itjet )
            {

                h1_tpT[i] -> Fill( tjet_pT->at(itjet) );
                h1_tpT_all -> Fill( tjet_pT->at(itjet) , this_weight );

                if ( itjet == 0 )
                {
                    h1_tpT1[i] -> Fill( tjet_pT->at(itjet) );
                    h1_tpT1_all -> Fill( tjet_pT->at(itjet) , this_weight );

                }
                if ( int(tjet_near_rjet_id->at(itjet)) != -1 )
                {
                    int matched_ijet = tjet_near_rjet_id->at(itjet);

                    h1_tpT_matched[i] -> Fill( tjet_pT->at(itjet) );
                    h1_rpT_matched[i] -> Fill( rjet_pT->at(matched_ijet) );
                    h1_tpT_matched_all -> Fill( tjet_pT->at(itjet) , this_weight );
                    h1_rpT_matched_all -> Fill( rjet_pT->at(matched_ijet) , this_weight );
                    if ( itjet == 0 )
                    {
                        h1_tpT1_matched[i] -> Fill( tjet_pT->at(itjet) );
                        h1_tpT1_matched_all -> Fill( tjet_pT->at(itjet) , this_weight );

                    }
                    if ( rjet_pT->at(matched_ijet) >= RECO_PT_THRES )
                    {
                        h1_tpT_matched_rpT_above_thres[i] -> Fill( tjet_pT->at(itjet) );
                        h1_tpT_matched_rpT_above_thres_all -> Fill( tjet_pT->at(itjet) , this_weight );
                        if ( itjet == 0 )
                        {
                            h1_tpT1_matched_rpT_above_thres[i] -> Fill( tjet_pT->at(itjet) );
                            h1_tpT1_matched_rpT_above_thres_all -> Fill( tjet_pT->at(itjet) , this_weight );
                        }
                    }
                }
                else
                {
                    h1_tpT_unmatched[i] -> Fill( tjet_pT->at(itjet) );
                    h1_tpT_unmatched_all -> Fill( tjet_pT->at(itjet) , this_weight );
                    if ( itjet == 0 )
                    {
                        h1_tpT1_unmatched[i] -> Fill( tjet_pT->at(itjet) );
                        h1_tpT1_unmatched_all -> Fill( tjet_pT->at(itjet) , this_weight );
                    }
                }
            }


            for ( size_t ijet = 0; ijet < rjet_pT->size(); ++ijet )
            {
                h1_rpT[i] -> Fill( rjet_pT->at(ijet) );
                h1_rpT_all -> Fill( rjet_pT->at(ijet) , this_weight );
                if ( rjet_near_tjet_id->at(ijet) >= 0 )
                {
                    h1_rpT_matched[i] -> Fill( rjet_pT->at(ijet) );
                    h1_rpT_matched_all -> Fill( rjet_pT->at(ijet) , this_weight );
                }
                else
                {
                    h1_rpT_unmatched[i] -> Fill( rjet_pT->at(ijet) );
                    h1_rpT_unmatched_all -> Fill( rjet_pT->at(ijet) , this_weight );
                }
            }
        }
        std::cout << "Total entries processed: " << nentries << std::endl;
        std::cout << "Entries passing centrality cut: " << nacc << std::endl;
        std::cout << "Entries passing all cuts: " << nacc << std::endl;
        weights.push_back( this_weight );
        naccs.push_back( nacc );

        // scale histograms by weight
        h1_cent[i] -> Scale( this_weight );
        h1_zvrtx[i] -> Scale( this_weight );
        h1_tpT[i] -> Scale( this_weight );
        h1_tpT_matched[i] -> Scale( this_weight );
        h1_tpT_unmatched[i] -> Scale( this_weight );
        h1_tpT_matched_rpT_above_thres[i] -> Scale( this_weight );
        h1_rpT[i] -> Scale( this_weight );
        h1_rpT_matched[i] -> Scale( this_weight );
        h1_rpT_unmatched[i] -> Scale( this_weight );
        h1_tpT1[i] -> Scale( this_weight );
        h1_tpT1_matched[i] -> Scale( this_weight );
        h1_tpT1_unmatched[i] -> Scale( this_weight );   
        h1_tpT1_matched_rpT_above_thres[i] -> Scale( this_weight );
        
        // write histograms to file
        fout -> cd();
        h1_cent[i] -> Write();
        h1_zvrtx[i] -> Write();
        h1_tpT[i] -> Write();
        h1_tpT_matched[i] -> Write();
        h1_tpT_unmatched[i] -> Write();
        h1_tpT_matched_rpT_above_thres[i] -> Write();
        h1_rpT[i] -> Write();
        h1_rpT_matched[i] -> Write();
        h1_rpT_unmatched[i] -> Write();
        h1_tpT1[i] -> Write();
        h1_tpT1_matched[i] -> Write();
        h1_tpT1_unmatched[i] -> Write();
        h1_tpT1_matched_rpT_above_thres[i] -> Write();
        

        std::cout << "Histograms from file " << infile << " saved to: " << fout -> GetName() << std::endl;
        fin -> Close();
    }

   
    fout -> cd();
    h1_cent_all -> Write();
    h1_zvrtx_all -> Write();
    h1_tpT_all -> Write();
    h1_tpT_matched_all -> Write();
    h1_tpT_unmatched_all -> Write();
    h1_tpT_matched_rpT_above_thres_all -> Write();
    h1_tpT1_all -> Write();
    h1_tpT1_matched_all -> Write();
    h1_tpT1_unmatched_all -> Write();
    h1_tpT1_matched_rpT_above_thres_all -> Write();
    h1_rpT_all -> Write();
    h1_rpT_matched_all -> Write();
    h1_rpT_unmatched_all -> Write();

    auto c = new TCanvas( );
    c -> cd();
    gPad -> SetLogy();

    h1_tpT_all -> SetLineColor(kBlack);
    h1_tpT_all -> SetLineWidth(2);
    h1_tpT_all -> GetXaxis() -> SetTitle("p_{T,1}^{Truth} (GeV)");
    h1_tpT_all -> GetYaxis() -> SetTitle("Prob");

    h1_tpT_all -> Scale( 1.0 / h1_tpT_all -> Integral() );

    h1_tpT_matched_rpT_above_thres_all -> SetLineColor(kRed);
    h1_tpT_matched_rpT_above_thres_all -> SetLineWidth(2);
    h1_tpT_matched_rpT_above_thres_all -> SetLineStyle(kDashed);

    h1_tpT_matched_rpT_above_thres_all -> Scale( 1.0 / h1_tpT_matched_rpT_above_thres_all -> Integral() );

    c -> cd();
    h1_tpT_all -> Draw("HIST");
    // h1_tpT_all-> GetXaxis() -> SetRangeUser(0, 71);
    h1_tpT_matched_rpT_above_thres_all -> Draw("HIST SAME");
    // h1_tpT_matched_all-> GetYaxis() -> SetRangeUser(1e-3, 1e0);
    myText( 0.6, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
    myText( 0.6, 0.80, kBlack, "HIJING + Jet 10,20,30", 0.04 );
    myText( 0.6, 0.75, kBlack, Form("%d-%d%%", CENT_I, CENT_F), 0.04 );
    myText( 0.6, 0.70, kBlack, Form("All truth jets"), 0.04 );
    myText( 0.6, 0.65, kRed, Form("Matched p_{T}^{Reco} > %.1f GeV", RECO_PT_THRES), 0.04 );

    c -> Update();
    c -> SaveAs( Form("%s/tjet_pt_comparison_cent_%d-%d.png", outdir.c_str(), CENT_I, CENT_F) );
    delete c;
    
    std::cout << "All files processed." << std::endl;

    fout -> Close();

    std::cout << "Histograms saved" << std::endl;

    return 0;
}

int plot_all()
{
    if ( true )
    {
        int ret = plot_type("scaled");
        if ( ret != 0 )    {
            std::cerr << "Error in plot_type for scaled" << std::endl;
            return ret;
        }
        ret = plot_type("matched");
        if ( ret != 0 )    {
            std::cerr << "Error in plot_type for matched" << std::endl;
            return ret;
        }
    }


    auto fscaled = TFile::Open( "plots_scaled/jet_pt_comparison.root", "READ" );
    if ( !fscaled )
    {
        std::cerr << "Error: Could not open scaled file" << std::endl;
        return -1;
    }
    auto fmatched = TFile::Open( "plots_matched/jet_pt_comparison.root", "READ" );
    if ( !fmatched )    {
        std::cerr << "Error: Could not open matched file" << std::endl;
        return -1;
    }

    std::cout << "Comparing scaled and matched histograms..." << std::endl;

    SetsPhenixStyle();

    auto c = new TCanvas( );
    c -> cd();
    gPad -> SetLogy();

    auto h1_tpT_scaled = (TH1F*)fscaled->Get("h_tpT_all");
    auto h1_tpT_matched = (TH1F*)fmatched->Get("h_tpT_all");
    auto h1_tpT_matched_rpT_above_thres_scaled = (TH1F*)fscaled->Get("h_tpT_matched_rpT_above_thres_all");
    auto h1_tpT_matched_rpT_above_thres_matched = (TH1F*)fmatched->Get("h_tpT_matched_rpT_above_thres_all");
    if ( !h1_tpT_scaled || !h1_tpT_matched || !h1_tpT_matched_rpT_above_thres_scaled || !h1_tpT_matched_rpT_above_thres_matched )
    {
        std::cerr << "Error: Could not retrieve histograms from files" << std::endl;
        return -1;
    }

    h1_tpT_scaled -> SetLineColor( kBlack );
    h1_tpT_scaled -> SetLineWidth( 2 );
    h1_tpT_scaled -> GetXaxis() -> SetTitle("p_{T}^{Truth} (GeV)");
    h1_tpT_scaled -> GetYaxis() -> SetTitle("Prob");
    h1_tpT_matched -> SetLineColor( kBlue );
    h1_tpT_matched -> SetLineWidth( 2 );
    h1_tpT_matched -> SetLineStyle( kDashed );
    h1_tpT_matched -> GetXaxis() -> SetTitle("p_{T}^{Truth} (GeV)");
    h1_tpT_matched -> GetYaxis() -> SetTitle("Prob");
    h1_tpT_matched_rpT_above_thres_scaled -> SetLineColor( kBlue );
    h1_tpT_matched_rpT_above_thres_scaled -> SetLineWidth( 2 );
    h1_tpT_matched_rpT_above_thres_scaled -> GetXaxis() -> SetTitle("p_{T}^{Truth} (GeV)");
    h1_tpT_matched_rpT_above_thres_scaled -> GetYaxis() -> SetTitle("Prob");
    h1_tpT_matched_rpT_above_thres_matched -> SetLineColor( kRed );
    h1_tpT_matched_rpT_above_thres_matched -> SetLineWidth( 2 );
    h1_tpT_matched_rpT_above_thres_matched -> SetLineStyle( kDashed );
    h1_tpT_matched_rpT_above_thres_matched -> GetXaxis() -> SetTitle("p_{T}^{Truth} (GeV)");
    h1_tpT_matched_rpT_above_thres_matched -> GetYaxis() -> SetTitle("Prob");


    h1_tpT_scaled -> Scale( 1.0 / h1_tpT_scaled -> Integral() );
    h1_tpT_matched -> Scale( 1.0 / h1_tpT_matched -> Integral() );
    h1_tpT_matched_rpT_above_thres_scaled -> Scale( 1.0 / h1_tpT_matched_rpT_above_thres_scaled -> Integral() );
    h1_tpT_matched_rpT_above_thres_matched -> Scale( 1.0 / h1_tpT_matched_rpT_above_thres_matched -> Integral() );


    h1_tpT_scaled -> Draw("HIST");
    h1_tpT_scaled-> GetXaxis() -> SetRangeUser(12, 69);
    h1_tpT_scaled -> GetYaxis() -> SetRangeUser(1e-10, 1e2);
    // h1_tpT_matched -> Draw("HIST SAME");
    h1_tpT_matched_rpT_above_thres_scaled -> Draw("HIST SAME");
    h1_tpT_matched_rpT_above_thres_matched -> Draw("HIST SAME");
    myText( 0.6, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
    myText( 0.6, 0.80, kBlack, "HIJING + Jet 10,20,30", 0.04 );
    myText( 0.6, 0.75, kBlack, Form("%d-%d%%", CENT_I, CENT_F), 0.04 );
    myText( 0.6, 0.70, kBlack, Form("All truth jets"), 0.04 );
    myText( 0.6, 0.65, kRed, Form("Matched p_{T}^{Reco} > %.1f GeV", RECO_PT_THRES), 0.04 );
    myText( 0.6, 0.60, kBlue, "x1.11 E_{tower} scaling", 0.04 );
    c -> Update();
    c -> SaveAs( "tjet_pt_comparison_scaled_vs_matched.png" );
    delete c;


    fscaled -> Close();
    fmatched -> Close();

    return 0;

}

# endif // _PLOT_C_