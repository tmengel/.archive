#include <AnaUtils.h>

#include <PlotUtils.h>

R__LOAD_LIBRARY( libmyana.so )

struct InTree {
 
 public:
 
    double weight;

    int pthat;
    int jetR;
    int flow_mode;
    
    float zvrtx;
    float b;
    int cent;

    float psi2_truth, psi2_sped;
    
    float g4truth_v2;

    float sub2_towerbkgd_cemc[24], sub2_towerbkgd_hcalin[24], sub2_towerbkgd_hcalout[24];
    float sub2_v2, sub1_v2;
    float sub2_psi2, sub1_psi2;

    float sum_eT_cemc, sum_eT_hcalin, sum_eT_hcalout;
    float sum_eT_cemc_sub1, sum_eT_hcalin_sub1, sum_eT_hcalout_sub1;
    
    std::vector< float > * rj_pt = nullptr;
    std::vector< float > * rj_eta = nullptr;
    std::vector< float > * rj_phi = nullptr;
    std::vector< float > * rj_e = nullptr;
    std::vector< float > * rj_unsub_pt = nullptr;
    std::vector< float > * rj_unsub_e = nullptr;
    std::vector< float > * tj_pt = nullptr;
    std::vector< float > * tj_eta = nullptr;
    std::vector< float > * tj_phi = nullptr;
    std::vector< float > * tj_e = nullptr;

    int nentries = 0;
    TFile * fin = nullptr;
    TTree * t = nullptr;

    InTree( const std::string & infile ) {
        std::cout << "Opening file: " << infile << std::endl;

        fin = TFile::Open( infile.c_str(), "READ" );
        if ( !fin || fin->IsZombie() ) { std::cerr << "Error opening input file: " << infile << std::endl; throw std::runtime_error("Failed to open input file"); }
        t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: TTree 'T' not found in file: " << infile << std::endl; throw std::runtime_error("TTree not found in input file"); }
        nentries = t->GetEntries();
        std::cout << "Number of entries in TTree: " << nentries << std::endl;
        t -> SetBranchStatus("*", false);
        if ( true ) 
        {
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchStatus("b", true);
            t -> SetBranchStatus("psi2_truth", true);
            t -> SetBranchStatus("psi2_sped", true);
            t -> SetBranchStatus("g4truth_v2", true);
            t -> SetBranchStatus("cent", true);
            t -> SetBranchStatus("weight", true);
            t -> SetBranchStatus("pthat", true);
            t -> SetBranchStatus("jetR", true);
            t -> SetBranchStatus("flow_mode", true);

            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchAddress("b", &b);
            t -> SetBranchAddress("cent", &cent);
            t -> SetBranchAddress("psi2_truth", &psi2_truth);
            t -> SetBranchAddress("psi2_sped", &psi2_sped);
            t -> SetBranchAddress("g4truth_v2", &g4truth_v2);
            t -> SetBranchAddress("weight", &weight);
            t -> SetBranchAddress("pthat", &pthat);
            t -> SetBranchAddress("jetR", &jetR);
            t -> SetBranchAddress("flow_mode", &flow_mode);

            if ( t -> GetBranch("sub1_psi2") ) 
            {
                t -> SetBranchStatus("sub1_psi2", true);
                t -> SetBranchStatus("sub2_psi2", true);
                t -> SetBranchStatus("sub1_v2", true);
                t -> SetBranchAddress("sub1_psi2", &sub1_psi2);
                t -> SetBranchAddress("sub2_psi2", &sub2_psi2);
                t -> SetBranchAddress("sub1_v2", &sub1_v2);
            }
            
            t -> SetBranchStatus("sub2_v2", true);
            t -> SetBranchStatus("sub2_towerbkgd_cemc", true);
            t -> SetBranchStatus("sub2_towerbkgd_hcalin", true);
            t -> SetBranchStatus("sub2_towerbkgd_hcalout", true);
            t -> SetBranchAddress("sub2_v2", &sub2_v2);
            t -> SetBranchAddress("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc);
            t -> SetBranchAddress("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin);
            t -> SetBranchAddress("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout);

            t -> SetBranchStatus("sum_eT_cemc", true);
            t -> SetBranchStatus("sum_eT_hcalin", true);
            t -> SetBranchStatus("sum_eT_hcalout", true);
            t -> SetBranchAddress("sum_eT_cemc", &sum_eT_cemc);
            t -> SetBranchAddress("sum_eT_hcalin", &sum_eT_hcalin);
            t -> SetBranchAddress("sum_eT_hcalout", &sum_eT_hcalout);
            if ( t -> GetBranch("sum_eT_cemc_sub1") ) 
            {
                t -> SetBranchStatus("sum_eT_cemc_sub1", true);
                t -> SetBranchStatus("sum_eT_hcalin_sub1", true);
                t -> SetBranchStatus("sum_eT_hcalout_sub1", true);
                t -> SetBranchAddress("sum_eT_cemc_sub1", &sum_eT_cemc_sub1);
                t -> SetBranchAddress("sum_eT_hcalin_sub1", &sum_eT_hcalin_sub1);
                t -> SetBranchAddress("sum_eT_hcalout_sub1", &sum_eT_hcalout_sub1);
            }

            t -> SetBranchStatus("rj_pt", true);
            t -> SetBranchStatus("rj_eta", true);
            t -> SetBranchStatus("rj_phi", true);
            t -> SetBranchStatus("rj_e", true);
            t -> SetBranchStatus("rj_unsub_pt", true);
            t -> SetBranchStatus("rj_unsub_e", true);
            t -> SetBranchStatus("tj_pt", true);
            t -> SetBranchStatus("tj_eta", true);
            t -> SetBranchStatus("tj_phi", true);
            t -> SetBranchStatus("tj_e", true);

            t -> SetBranchAddress("rj_pt", &rj_pt);
            t -> SetBranchAddress("rj_eta", &rj_eta);
            t -> SetBranchAddress("rj_phi", &rj_phi);
            t -> SetBranchAddress("rj_e", &rj_e);
            t -> SetBranchAddress("rj_unsub_pt", &rj_unsub_pt);
            t -> SetBranchAddress("rj_unsub_e", &rj_unsub_e);
            t -> SetBranchAddress("tj_pt", &tj_pt);
            t -> SetBranchAddress("tj_eta", &tj_eta);
            t -> SetBranchAddress("tj_phi", &tj_phi);
            t -> SetBranchAddress("tj_e", &tj_e);
        }
        std::cout << "Finished setting branch addresses." << std::endl;
    }

    ~InTree() {
        if ( fin ) { fin->Close(); }
    }

    void GetEntry( const int entry ) {
        t->GetEntry(entry);
    }

};

int comp(){

    std::string fnew = "/sphenix/user/tmengel/PPG14/macros/truthjet/calov2/rootfiles/tree_flow1_R03_new/all.root";
    std::string fold = "/sphenix/user/tmengel/PPG14/macros/truthjet/calov2/rootfiles/tree_flow1_R03_old/all.root";
    
    auto * intree_new = new InTree( fnew );
    auto * intree_old = new InTree( fold );

    auto * h_rpt_cent_new = new TH2D("h_rpt_cent_new", ";cent;pt;Entries", 10, 0, 100, 50, 0, 100);
    auto * h_rpt_cent_old = new TH2D("h_rpt_cent_old", ";cent;pt;Entries", 10, 0, 100, 50, 0, 100);
    auto * h_rpt_new = new TH1D("h_rpt_new", ";pt;Entries", 50, 0, 100);
    auto * h_rpt_old = new TH1D("h_rpt_old", ";pt;Entries", 50, 0, 100);
    auto * h_tpt_new = new TH1D("h_tpt_new", ";pt;Entries", 50, 0, 100);
    auto * h_tpt_old = new TH1D("h_tpt_old", ";pt;Entries", 50, 0, 100); 

    auto * h_v2_cent_new = new TH2D("h_v2_cent_new", ";cent;v2;Entries", 10, 0, 100, 200, -1, 1);
    auto * h_v2_cent_old = new TH2D("h_v2_cent_old", ";cent;v2;Entries", 10, 0, 100, 200, -1, 1);

    auto * h_v2_new = new TH1D("h_v2_new", ";v2;Entries", 200, -0.5, 0.5);
    auto * h_v2_old = new TH1D("h_v2_old", ";v2;Entries", 200, -0.5, 0.5);
    
    auto * h_sub2_emcal_cent_new = new TH2D("h_sub2_emcal_cent_new", ";cent;sub2 emcal bkgd;Entries", 10, 0, 100, 100, -0.5, 2);
    auto * h_sub2_emcal_cent_old = new TH2D("h_sub2_emcal_cent_old", ";cent;sub2 emcal bkgd;Entries", 10, 0, 100, 100, -0.5, 2);
    auto * h_sub2_ohcal_cent_new = new TH2D("h_sub2_ohcal_cent_new", ";cent;sub2 hcalout bkgd;Entries", 10, 0, 100, 100, -0.5, 2);
    auto * h_sub2_ohcal_cent_old = new TH2D("h_sub2_ohcal_cent_old", ";cent;sub2 hcalout bkgd;Entries", 10, 0, 100, 100, -0.5, 2);

    std::cout << "Starting event loop over new tree with " << intree_new->nentries << " entries..." << std::endl;
    for ( int entry = 0; entry < intree_new-> nentries; ++entry ) {
        intree_new -> GetEntry( entry );
        for ( size_t irj = 0; irj < intree_new->rj_pt->size(); ++irj ) {
            h_rpt_cent_new -> Fill( intree_new->cent, intree_new->rj_pt->at(irj) , intree_new->weight );
        }
        h_v2_cent_new -> Fill( intree_new->cent, intree_new->sub2_v2 , intree_new->weight );
        h_v2_new -> Fill( intree_new->sub2_v2, intree_new->weight );
        for ( int i = 0; i < 24; i++ ) {
            h_sub2_emcal_cent_new -> Fill( intree_new->cent, intree_new->sub2_towerbkgd_cemc[i], intree_new->weight );
            h_sub2_ohcal_cent_new -> Fill( intree_new->cent, intree_new->sub2_towerbkgd_hcalout[i], intree_new->weight );
        }
        if ( intree_new->cent <= 50 && intree_new->cent > 0 ) {
           
            h_v2_new -> Fill( intree_new->sub2_v2, intree_new->weight );
            for ( size_t irj = 0; irj < intree_new->rj_pt->size(); ++irj ) {
                h_rpt_new -> Fill( intree_new->rj_pt->at(irj) , intree_new->weight );
            }
            for ( size_t itj = 0; itj < intree_new->tj_pt->size(); ++itj ) {
                h_tpt_new -> Fill( intree_new->tj_pt->at(itj) , intree_new->weight );
            }
        }
    }
    std::cout << "Finished looping over new tree with " << intree_new->nentries << " entries." << std::endl;
    for ( int entry = 0; entry < intree_old-> nentries; ++entry ) {
        intree_old -> GetEntry( entry );
        for ( size_t irj = 0; irj < intree_old->rj_pt->size(); ++irj ) {
            h_rpt_cent_old -> Fill( intree_old->cent, intree_old->rj_pt->at(irj) , intree_old->weight );
        }
        h_v2_cent_old -> Fill( intree_old->cent, intree_old->sub2_v2 , intree_old->weight );
        h_v2_old -> Fill( intree_old->sub2_v2, intree_old->weight );
        for ( int i = 0; i < 24; i++ ) {
            h_sub2_emcal_cent_old -> Fill( intree_old->cent, intree_old->sub2_towerbkgd_cemc[i], intree_old->weight );
            h_sub2_ohcal_cent_old -> Fill( intree_old->cent, intree_old->sub2_towerbkgd_hcalout[i], intree_old->weight );
        }
        if ( intree_old->cent <= 50 && intree_old->cent > 0 ) {
            
            h_v2_old -> Fill( intree_old->sub2_v2, intree_old->weight );
            for ( size_t irj = 0; irj < intree_old->rj_pt->size(); ++irj ) {
                h_rpt_old -> Fill( intree_old->rj_pt->at(irj) , intree_old->weight );
            }
            for ( size_t itj = 0; itj < intree_old->tj_pt->size(); ++itj ) {
                h_tpt_old -> Fill( intree_old->tj_pt->at(itj) , intree_old->weight );
            }
        }
    }
    std::cout << "Finished looping over old tree with " << intree_old->nentries << " entries." << std::endl;

    PlotUtils::SetStyle();
    auto * c = new TCanvas();
    gPad -> SetRightMargin(0.05);
    
    c -> cd();
    gPad -> SetLogy();
    h_rpt_old -> SetLineColor(kRed);
    h_rpt_old -> Draw("hist");
    h_rpt_new -> SetLineColor(kBlue);
    h_rpt_new -> Draw("hist same");
    PlotUtils::myText(0.2, 0.85, kRed, "Old");
    PlotUtils::myText(0.2, 0.8 , kBlue, "New");
    c -> SaveAs("comp_rpt.pdf");

    h_v2_new -> SetLineColor(kBlue);
    h_v2_old -> SetLineColor(kRed);
    c -> Clear();
    h_v2_old -> Draw("hist");
    h_v2_new -> Draw("hist same");
    TLine * lmean = new TLine( h_v2_old->GetMean(), 0, h_v2_old->GetMean(), h_v2_old->GetMaximum() );
    lmean -> SetLineColor(kRed);
    lmean -> SetLineStyle(kDashed);
    lmean -> Draw("same");
    TLine * lmean_new = new TLine( h_v2_new->GetMean(), 0, h_v2_new->GetMean(), h_v2_new->GetMaximum() );
    lmean_new -> SetLineColor(kBlue);
    lmean_new -> SetLineStyle(kDashed);
    lmean_new -> Draw("same");
    PlotUtils::myText(0.2, 0.85, kRed, Form("Old, mean = %.4f", h_v2_old->GetMean()) );
    PlotUtils::myText(0.2, 0.8 , kBlue, Form("New, mean = %.4f", h_v2_new->GetMean()) );
    c -> SaveAs("comp_v2.pdf");

    c -> Clear();
    gPad -> SetLogy(0);
    auto * p_v2_cent_old = (TH2D*)h_v2_cent_old -> ProfileX("p_v2_cent_old", 1, h_v2_cent_old->GetYaxis()->GetNbins() , "s");
    auto * p_v2_cent_new = (TH2D*)h_v2_cent_new -> ProfileX("p_v2_cent_new", 1, h_v2_cent_new->GetYaxis()->GetNbins() , "s");
    p_v2_cent_old -> SetLineColor(kRed);
    p_v2_cent_old -> SetMarkerColor(kRed);
    p_v2_cent_old -> SetMarkerStyle(20);
    p_v2_cent_old -> GetYaxis()->SetRangeUser( -0.1, 0.2 );
    p_v2_cent_old -> GetYaxis() -> SetTitle("<v2>");
    p_v2_cent_old -> Draw("E1");
    p_v2_cent_new -> SetLineColor(kBlue);
    p_v2_cent_new -> SetMarkerColor(kBlue);
    p_v2_cent_new -> SetMarkerStyle(20);
    p_v2_cent_new -> Draw("E1 same");
    PlotUtils::myText(0.2, 0.85, kRed, "Old");
    PlotUtils::myText(0.2, 0.8 , kBlue, "New");
    c -> SaveAs("comp_v2_cent.pdf");

    auto * p_sub2_emcal_cent_old = (TH2D*)h_sub2_emcal_cent_old -> ProfileX("p_sub2_emcal_cent_old", 1, h_sub2_emcal_cent_old->GetYaxis()->GetNbins() , "s");
    auto * p_sub2_emcal_cent_new = (TH2D*)h_sub2_emcal_cent_new -> ProfileX("p_sub2_emcal_cent_new", 1, h_sub2_emcal_cent_new->GetYaxis()->GetNbins() , "s");
    p_sub2_emcal_cent_old -> SetLineColor(kRed);
    p_sub2_emcal_cent_old -> SetMarkerColor(kRed);
    p_sub2_emcal_cent_old -> SetMarkerStyle(20);
    p_sub2_emcal_cent_old -> Draw("E1");
    p_sub2_emcal_cent_old -> GetYaxis()->SetTitle("<UE> Emcal");
    p_sub2_emcal_cent_new -> SetLineColor(kBlue);
    p_sub2_emcal_cent_new -> SetMarkerColor(kBlue);
    p_sub2_emcal_cent_new -> SetMarkerStyle(20);
    p_sub2_emcal_cent_new -> Draw("E1 same");
    PlotUtils::myText(0.2, 0.85, kRed, "Old");
    PlotUtils::myText(0.2, 0.8 , kBlue, "New");
    c -> SaveAs("comp_sub2_emcal_cent.pdf");

    auto * p_sub2_ohcal_cent_old = (TH2D*)h_sub2_ohcal_cent_old -> ProfileX("p_sub2_ohcal_cent_old", 1, h_sub2_ohcal_cent_old->GetYaxis()->GetNbins() , "s");
    auto * p_sub2_ohcal_cent_new = (TH2D*)h_sub2_ohcal_cent_new -> ProfileX("p_sub2_ohcal_cent_new", 1, h_sub2_ohcal_cent_new->GetYaxis()->GetNbins() , "s");
    p_sub2_ohcal_cent_old -> SetLineColor(kRed);
    p_sub2_ohcal_cent_old -> SetMarkerColor(kRed);
    p_sub2_ohcal_cent_old -> SetMarkerStyle(20);
    p_sub2_ohcal_cent_old -> Draw("E1");
    p_sub2_ohcal_cent_old -> GetYaxis()->SetTitle("<UE> Ohcal");
    p_sub2_ohcal_cent_new -> SetLineColor(kBlue);
    p_sub2_ohcal_cent_new -> SetMarkerColor(kBlue);
    p_sub2_ohcal_cent_new -> SetMarkerStyle(20);
    p_sub2_ohcal_cent_new -> Draw("E1 same");
    PlotUtils::myText(0.2, 0.85, kRed, "Old");
    PlotUtils::myText(0.2, 0.8 , kBlue, "New");
    c -> SaveAs("comp_sub2_ohcal_cent.pdf");    





    auto * fout = TFile::Open( "comp.root", "RECREATE" );
    
    h_rpt_cent_new -> Write();
    h_rpt_cent_old -> Write();
    h_v2_cent_new -> Write();
    h_v2_cent_old -> Write();
    h_v2_new -> Write();
    h_v2_old -> Write();
    h_sub2_emcal_cent_new -> Write();
    h_sub2_emcal_cent_old -> Write();
    h_sub2_ohcal_cent_new -> Write();
    h_sub2_ohcal_cent_old -> Write();

    fout -> Close();
    std::cout << "Comparison histograms written to comp.root" << std::endl;

    return 0;
}