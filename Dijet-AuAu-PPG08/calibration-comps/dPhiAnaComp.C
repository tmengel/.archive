#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

const int COLORS[] = {kBlack,  kAzure-2, kMagenta+2, kRed,  kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.5;
const float LINE_WIDTH = 1.5;

inline float dphi_wrap(float phi1, float phi2)
{
    float dphi = phi2-phi1;
    if (dphi > TMath::Pi())
    {
        dphi -= 2 * TMath::Pi();
    }
    if (dphi < -TMath::Pi())
    {
        dphi += 2 * TMath::Pi();
    }
    return fabs(dphi);
}

inline float deta_abs(float eta1, float eta2)
{
    return fabs(eta2 - eta1);
}

void dPhiAnaComp( const std::string & output_file = "dPhiEtaCutsData_comp.root", const std::string & plotdir = "./") 
{

    gErrorIgnoreLevel = kWarning;

    std::string  input_file = "/sphenix/user/tmengel/AuAu-Dijets/condor_skim/datav5/2024_2035.root";
 
    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);

    std::cout << "dPhiEtaCuts: Processing input file..." << std::endl;
    const float CENTBINS[] = { 0, 10, 30, 50, 90 };
    const int N_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

    const int N_DPHIBINS = 32;
    float DPHIBINS[N_DPHIBINS + 1];
    for (int i = 0; i <= N_DPHIBINS; ++i) 
    {
        DPHIBINS[i] = 0.0+ i * (TMath::Pi() / N_DPHIBINS);
    }

    const float PTBINS[] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 }; 
    const int nPTBINS = sizeof(PTBINS) / sizeof(PTBINS[0]) - 1;
    const float PT_LEAD_START = 25.0;
    
    const float LEAD_PT_MIN = 25.0;
    const float LEAD_PT_MAX = 100.0;
    const float SUBLEAD_PT_MIN = 8.0;
    const float SUBLEAD_PT_MAX = 1000.1;

    const float DETACUT = 0.8;

    const float ZVRTX_MAX = 60.0;

    const float DIJETCUT = (3.0/4.0) * TMath::Pi();

    // OPEN and init -------------------------------------------
    std::cout << "dPhiEtaCuts: Starting with input file: " << input_file << std::endl;
    auto fin = TFile::Open(input_file.c_str(), "READ");
    if ( !fin || !fin->IsOpen() ) 
    {
        std::cerr << "Error: Could not open input file: " << input_file << std::endl;
        exit(-1);
    }
    
    auto t = (TTree*)fin->Get("T");
    if ( !t )
    {
        std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
        exit(-1);
    }
    
    int event_id, centrality;
    float zvrtx;
    float leading_jet_pT, leading_jet_eta, leading_jet_phi;
    std::vector<float> *sublead_jet_pT = 0;
    std::vector<float> *sublead_jet_eta = 0;
    std::vector<float> *sublead_jet_phi = 0;
    t->SetBranchAddress("event_id", &event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
    t->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
    t->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
    t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
    t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
    t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
    int nentries = t->GetEntries();
    std::cout << "Number of entries in tree T: " << nentries << std::endl;


    // Histograms ---------------------------------------------
    auto h2_dphi_inclusive = new TH2F("h2_dphi_inclusive", "h2_dphi_inclusive", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_inclusive_deta = new TH2F("h2_dphi_inclusive_deta", "h2_dphi_inclusive_deta", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_inclusive_dijet = new TH2F("h2_dphi_inclusive_dijet", "h2_dphi_inclusive_dijet", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_inclusive_dijet_eta08 = new TH2F("h2_dphi_inclusive_dijet_eta08", "h2_dphi_inclusive_dijet_eta08", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);

    auto h2_dphi_exclusive = new TH2F("h2_dphi_exclusive", "h2_dphi_exclusive", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_exclusive_deta = new TH2F("h2_dphi_exclusive_deta", "h2_dphi_exclusive_deta", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_exclusive_dijet = new TH2F("h2_dphi_exclusive_dijet", "h2_dphi_exclusive_dijet", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_exclusive_dijet_eta08 = new TH2F("h2_dphi_exclusive_dijet_eta08", "h2_dphi_exclusive_dijet_eta08", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);

    auto h1_cents = new TH1F("h1_cents", "h1_cents", N_CENTBINS, CENTBINS);
    auto h1_cent_rebin = new TH1F("h1_cent_rebin", "h1_cent_rebin", 100, 0, 100);
    auto h1_zvrtx = new TH1F("h1_zvrtx", "h1_zvrtx", 100, -100, 100);
    auto h_pt_dat = new TH1F("h_pt_dat", "h_pt_dat", 50, 0, 100);
    auto h_dpt = new TH1F("h_dpt", "h_dpt", 100, -50, 50);


    int nEvents[N_CENTBINS] = {0};
    int nLeadJets[N_CENTBINS] = {0};
    int nLeadJetsDijets[N_CENTBINS] = {0};

    int nLeadJets_inclusive[N_CENTBINS] = {0};
    int nLeadJetsDijets_inclusive[N_CENTBINS] = {0};
    int nLeadJetsDijets_inclusive_eta08[N_CENTBINS] = {0};
    int nLeadJets_inclusive_eta08[N_CENTBINS] = {0};
    for (int i = 0; i < nentries; ++i) 
    {

        if (i % 10000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

       
        t->GetEntry(i);
        h1_cent_rebin->Fill( centrality );
        h1_zvrtx->Fill( zvrtx );

        int cent_bin = h1_cents->FindBin(centrality) - 1;
        h1_cents->Fill(centrality);

        if ( cent_bin < 0 || cent_bin >= N_CENTBINS ) { continue; }
        if ( fabs(zvrtx) > ZVRTX_MAX ) { continue; }

        // make sure the lead jet is the lead jet (i made these trees a while ago...)
        bool is_leading_jet = true;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) > leading_jet_pT)
            {
                is_leading_jet = false;
                break;
            }
        }
        if (!is_leading_jet)
        {
            std::cout << "You idiot, the leading jet is not the leading jet!" << std::endl;
            continue;
        }


        nEvents[cent_bin]++;

        if( leading_jet_pT < LEAD_PT_MIN || leading_jet_pT >= LEAD_PT_MAX ) { continue;  }

        nLeadJets[cent_bin]++;

        // check dijet condition
        bool passes_dijet_cut = false;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX) { continue; }
            float dphi_jet = dphi_wrap(leading_jet_phi, sublead_jet_phi->at(ijet));
            if (fabs(dphi_jet) >= DIJETCUT)
            {
                passes_dijet_cut = true;
            }
        }

        if (passes_dijet_cut)
        {
            nLeadJetsDijets[cent_bin]++;
        }

        // find first subleading
        bool has_pt2 = false;
        float subleadpt = -1;
        float subleadeta = -99;
        float subleadphi = -99;
        int subleadindex = -1;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX) { continue; }
            if (sublead_jet_pT->at(ijet) > subleadpt)
            {
                subleadpt = sublead_jet_pT->at(ijet);
                subleadeta = sublead_jet_eta->at(ijet);
                subleadphi = sublead_jet_phi->at(ijet);
                subleadindex = ijet;
                has_pt2 = true;
            }
        }

        if (!has_pt2)
        {
            continue;
        }
    
        float dphi_exclusive = dphi_wrap(leading_jet_phi, subleadphi);
        float deta_exclusive = deta_abs(leading_jet_eta, subleadeta);
        std::vector < float > dphi_inclusive {};
        std::vector < float > deta_inclusive {};
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if ( sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX ) { continue; }
            float dphi_jet = dphi_wrap(leading_jet_phi, sublead_jet_phi->at(ijet));
            float deta_jet = deta_abs(leading_jet_eta, sublead_jet_eta->at(ijet));
            dphi_inclusive.push_back(dphi_jet);
            deta_inclusive.push_back(deta_jet);
        }


        // fill exclusive histograms
        h2_dphi_exclusive ->Fill( dphi_exclusive, centrality );

        if ( deta_exclusive > DETACUT ) 
        { 
            h2_dphi_exclusive_deta ->Fill( dphi_exclusive, centrality );  
        }

        if ( passes_dijet_cut ) 
        { 
            h2_dphi_exclusive_dijet ->Fill( dphi_exclusive, centrality );  
        }

        if ( passes_dijet_cut && deta_exclusive > DETACUT ) 
        { 
            h2_dphi_exclusive_dijet_eta08 ->Fill( dphi_exclusive, centrality );
        }

        // fill inclusive histograms
        bool fiiled_inc = false;
        bool fiiled_inc_deta = false;
        bool fiiled_inc_dijet = false;
        bool fiiled_inc_dijet_eta08 = false;
        for (unsigned int i = 0; i < dphi_inclusive.size(); ++i)
        {
            h2_dphi_inclusive ->Fill( dphi_inclusive[i], centrality );
            fiiled_inc = true;
            if ( deta_inclusive[i] > DETACUT ) 
            { 
                h2_dphi_inclusive_deta ->Fill( dphi_inclusive[i], centrality );  
                fiiled_inc_deta = true;
            }
            if ( passes_dijet_cut ) 
            { 
                h2_dphi_inclusive_dijet ->Fill( dphi_inclusive[i], centrality ); 
                fiiled_inc_dijet = true; 
            }
            if ( passes_dijet_cut && deta_inclusive[i] > DETACUT ) 
            { 
                h2_dphi_inclusive_dijet_eta08 ->Fill( dphi_inclusive[i], centrality );
                fiiled_inc_dijet_eta08 = true;
            }
        }
        if (fiiled_inc) { nLeadJets_inclusive[cent_bin]++; }
        if (fiiled_inc_deta) { nLeadJets_inclusive_eta08[cent_bin]++; }
        if (fiiled_inc_dijet) { nLeadJetsDijets_inclusive[cent_bin]++; }
        if (fiiled_inc_dijet_eta08) { nLeadJetsDijets_inclusive_eta08[cent_bin]++; }

        // fill pT histogram
        h_pt_dat ->Fill( leading_jet_pT );
        for (unsigned int i = 0; i < sublead_jet_pT->size(); ++i)
        {
            if ( sublead_jet_pT->at(i) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(i) >= SUBLEAD_PT_MAX ) { continue; }
            h_pt_dat->Fill( sublead_jet_pT->at(i) );
            h_dpt->Fill( sublead_jet_pT->at(i) - leading_jet_pT );
        }  
    } // End of event loop

    std::cout << "Summary of processed events:" << std::endl;
    for (int i = 0; i < N_CENTBINS; ++i)
    {
        std::cout << "Centrality bin " << i << " (" << CENTBINS[i] << "-" << CENTBINS[i+1] << "%): "
                  << "Total Events = " << nEvents[i]
                  << ", Leading Jets = " << nLeadJets[i]
                  << ", Dijet Events = " << nLeadJetsDijets[i] << std::endl;
    }

    // scale cent_rebin and zvrtx
    h1_cent_rebin->Scale(1.0 / h1_cent_rebin->Integral());
    // h1_zvrtx->Scale(1.0 / h1_zvrtx->Integral());
    // float ncent0 = h1_cents->GetBinContent(1);
        
    input_file = "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_30_new_ProdA_2024-00000030_skim.root";
    auto fin_mc = TFile::Open(input_file.c_str(), "READ");
    if (!fin_mc || !fin_mc->IsOpen()) 
    {
        std::cerr << "Error: Could not open input file: " << input_file << std::endl;
        exit(-1);
    }
    auto t_mc = (TTree*)fin_mc->Get("T");
    if (!t_mc)
    {
        std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
        exit(-1);
    }
    t_mc->SetBranchAddress("event_id", &event_id);
    t_mc->SetBranchAddress("zvrtx", &zvrtx);
    t_mc->SetBranchAddress("centrality", &centrality);
    t_mc->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
    t_mc->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
    t_mc->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
    t_mc->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
    t_mc->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
    t_mc->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
    int nentries_mc = t_mc->GetEntries();
    std::cout << "Number of entries in tree T: " << nentries_mc << std::endl;

    // Histograms ---------------------------------------------
    auto h2_dphi_inclusive_mc = new TH2F("h2_dphi_inclusive_mc", "h2_dphi_inclusive_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_inclusive_deta_mc = new TH2F("h2_dphi_inclusive_deta_mc", "h2_dphi_inclusive_deta_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_inclusive_dijet_mc = new TH2F("h2_dphi_inclusive_dijet_mc", "h2_dphi_inclusive_dijet_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_inclusive_dijet_eta08_mc = new TH2F("h2_dphi_inclusive_dijet_eta08_mc", "h2_dphi_inclusive_dijet_eta08_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);

    auto h2_dphi_exclusive_mc = new TH2F("h2_dphi_exclusive_mc", "h2_dphi_exclusive_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_exclusive_deta_mc = new TH2F("h2_dphi_exclusive_deta_mc", "h2_dphi_exclusive_deta_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_exclusive_dijet_mc = new TH2F("h2_dphi_exclusive_dijet_mc", "h2_dphi_exclusive_dijet_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    auto h2_dphi_exclusive_dijet_eta08_mc = new TH2F("h2_dphi_exclusive_dijet_eta08_mc", "h2_dphi_exclusive_dijet_eta08_mc", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);

    auto h1_cents_mc = new TH1F("h1_cents_mc", "h1_cents_mc", N_CENTBINS, CENTBINS);
    auto h1_cent_rebin_mc = new TH1F("h1_cent_rebin_mc", "h1_cent_rebin_mc", 100, 0, 100);
    auto h1_cent_rebin_mc_reweighted = new TH1F("h1_cent_rebin_mc_reweighted", "h1_cent_rebin_mc_reweighted", 100, 0, 100);
    auto h1_zvrtx_mc = new TH1F("h1_zvrtx_mc", "h1_zvrtx_mc", 100, -100, 100);
    auto h_pt_mc = new TH1F("h_pt_mc", "h_pt_mc", 50, 0, 100);
    auto h_dpt_mc = new TH1F("h_dpt_mc", "h_dpt_mc", 100, -50, 50);

    int nEvents_mc[N_CENTBINS] = {0};
    int nLeadJets_mc[N_CENTBINS] = {0};
    int nLeadJetsDijets_mc[N_CENTBINS] = {0};
    int nLeadJets_inclusive_mc[N_CENTBINS] = {0};
    int nLeadJetsDijets_inclusive_mc[N_CENTBINS] = {0};
    int nLeadJetsDijets_inclusive_eta08_mc[N_CENTBINS] = {0};
    int nLeadJets_inclusive_eta08_mc[N_CENTBINS] = {0};
    std::cout << "Starting MC event loop..." << std::endl;
    for (int i = 0; i < nentries_mc; ++i) 
    {

        if (i % 10000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

       
        t_mc->GetEntry(i);
        int cent_bin = h1_cents_mc->FindBin(centrality) - 1;
        h1_cent_rebin_mc->Fill( centrality );
        h1_zvrtx_mc->Fill( zvrtx );
    }


    for (int i = 0; i < nentries_mc; ++i) 
    {

        if (i % 10000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

       
        t_mc->GetEntry(i);

        int cent_bin = h1_cents_mc->FindBin(centrality) - 1;
        h1_cents_mc->Fill(centrality);
        if ( cent_bin < 0 || cent_bin >= N_CENTBINS ) { continue; }
        if ( fabs(zvrtx) > ZVRTX_MAX ) { continue; }

        float cent_weight = h1_cent_rebin->GetBinContent( h1_cent_rebin->FindBin( centrality ) );
        float cent_weight_mc = h1_cent_rebin_mc->GetBinContent( h1_cent_rebin_mc->FindBin( centrality ) );
        // float total_weight = cent_weight/cent_weight_mc;
        // float zvrtx_weight = h1_zvrtx->GetBinContent( h1_zvrtx->FindBin( zvrtx ) );
        float total_weight = cent_weight;
        // if ( cent_weight > 0.0 && zvrtx_weight > 0.0 )
        // {
        //     total_weight = cent_weight;
        // }
        // // fill cent and zvrtx histograms
        h1_cent_rebin_mc_reweighted->Fill( centrality , total_weight );
        h1_zvrtx_mc->Fill( zvrtx , total_weight );

       
        // make sure the lead jet is the lead jet (i made these trees a while ago...)
        bool is_leading_jet = true;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) > leading_jet_pT)
            {
                is_leading_jet = false;
                break;
            }
        }
        if (!is_leading_jet)
        {
            std::cout << "You idiot, the MC leading jet is not the leading jet!" << std::endl;
            continue;
        }


        nEvents_mc[cent_bin]++;

        if( leading_jet_pT < LEAD_PT_MIN || leading_jet_pT >= LEAD_PT_MAX ) { continue;  }

        nLeadJets_mc[cent_bin]++;

        // check dijet condition
        bool passes_dijet_cut = false;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX) { continue; }
            float dphi_jet = dphi_wrap(leading_jet_phi, sublead_jet_phi->at(ijet));
            if (fabs(dphi_jet) >= DIJETCUT)
            {
                passes_dijet_cut = true;
            }
        }

        if (passes_dijet_cut)
        {
            nLeadJetsDijets_mc[cent_bin]++;
        }

        // find first subleading
        bool has_pt2 = false;
        float subleadpt = -1;
        float subleadeta = -99;
        float subleadphi = -99;
        int subleadindex = -1;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX) { continue; }
            if (sublead_jet_pT->at(ijet) > subleadpt)
            {
                subleadpt = sublead_jet_pT->at(ijet);
                subleadeta = sublead_jet_eta->at(ijet);
                subleadphi = sublead_jet_phi->at(ijet);
                subleadindex = ijet;
                has_pt2 = true;
            }
        }

        if (!has_pt2)
        {
            continue;
        }
    
        float dphi_exclusive = dphi_wrap(leading_jet_phi, subleadphi);
        float deta_exclusive = deta_abs(leading_jet_eta, subleadeta);
        std::vector < float > dphi_inclusive {};
        std::vector < float > deta_inclusive {};
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX) { continue; }
            float dphi_jet = dphi_wrap(leading_jet_phi, sublead_jet_phi->at(ijet));
            float deta_jet = deta_abs(leading_jet_eta, sublead_jet_eta->at(ijet));
            dphi_inclusive.push_back(dphi_jet);
            deta_inclusive.push_back(deta_jet);
        }


        // fill exclusive histograms
        h2_dphi_exclusive_mc ->Fill( dphi_exclusive, centrality , total_weight );

        if ( deta_exclusive > DETACUT ) 
        { 
            h2_dphi_exclusive_deta_mc ->Fill( dphi_exclusive, centrality , total_weight );
        }

        if ( passes_dijet_cut ) 
        { 
            h2_dphi_exclusive_dijet_mc ->Fill( dphi_exclusive, centrality , total_weight );
        }

        if ( passes_dijet_cut && deta_exclusive > DETACUT ) 
        { 
            h2_dphi_exclusive_dijet_eta08_mc ->Fill( dphi_exclusive, centrality , total_weight );
        }

        // fill inclusive histograms
        bool fiiled_inc = false;
        bool fiiled_inc_deta = false;
        bool fiiled_inc_dijet = false;
        bool fiiled_inc_dijet_eta08 = false;
        for (unsigned int i = 0; i < dphi_inclusive.size(); ++i)
        {
            h2_dphi_inclusive_mc ->Fill( dphi_inclusive[i], centrality , total_weight );
            fiiled_inc = true;
            if ( deta_inclusive[i] > DETACUT ) 
            { 
                h2_dphi_inclusive_deta_mc ->Fill( dphi_inclusive[i], centrality , total_weight ); 
                fiiled_inc_deta = true;
            }
            if ( passes_dijet_cut ) 
            { 
                h2_dphi_inclusive_dijet_mc ->Fill( dphi_inclusive[i], centrality , total_weight );
                fiiled_inc_dijet = true;
            }
            if ( passes_dijet_cut && deta_inclusive[i] > DETACUT ) 
            { 
                h2_dphi_inclusive_dijet_eta08_mc ->Fill( dphi_inclusive[i], centrality , total_weight );
                fiiled_inc_dijet_eta08 = true;
            }
        }
        // fill counters
        if (fiiled_inc) { nLeadJets_inclusive_mc[cent_bin]++; }
        if (fiiled_inc_deta) { nLeadJets_inclusive_eta08_mc[cent_bin]++; }
        if (fiiled_inc_dijet) { nLeadJetsDijets_inclusive_mc[cent_bin]++; }
        if (fiiled_inc_dijet_eta08) { nLeadJetsDijets_inclusive_eta08_mc[cent_bin]++; }

        // fill pT histogram
        h_pt_mc ->Fill( leading_jet_pT , total_weight );
        for (unsigned int i = 0; i < sublead_jet_pT->size(); ++i)
        {
            if (sublead_jet_pT->at(i) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(i) >= SUBLEAD_PT_MAX) { continue; }
            h_pt_mc->Fill( sublead_jet_pT->at(i) , total_weight );
            h_dpt_mc->Fill( sublead_jet_pT->at(i) - leading_jet_pT , total_weight );
        }  

    } // End of event loop

    std::cout << "MC Summary of processed events:" << std::endl;
    for (int i = 0; i < N_CENTBINS; ++i)
    {
        std::cout << "Centrality bin " << i << " (" << CENTBINS[i] << "-" << CENTBINS[i+1] << "%): "
                  << "Total Events = " << nEvents_mc[i]
                  << ", Leading Jets = " << nLeadJets_mc[i]
                  << ", Dijet Events = " << nLeadJetsDijets_mc[i] << std::endl;
    }


    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    TLegend * leg;
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    fout->cd();


    const float YI = 0.8;
    const float YF = 2.5;
    const float SI = (7.0/8.0)*TMath::Pi();
    const float SF = TMath::Pi();

    c = new TCanvas();
   
    leg = new TLegend(0.18, 0.45, 0.3, 0.66);

    for (int icent = 0; icent < 1; ++icent)
    {
        
        c->cd();
        gPad->SetTicks(1);

        auto h1_dphi_inc_dat = (TH1F*)h2_dphi_inclusive->ProjectionX( Form("h1_dphi_inc_dat_cent%d", icent), icent+1, icent+1 );
        auto h1_dphi_eta08_dat = (TH1F*)h2_dphi_inclusive_deta->ProjectionX( Form("h1_dphi_eta08_dat_cent%d", icent), icent+1, icent+1 );
        auto h1_dphi_inc_dijet_dat = (TH1F*)h2_dphi_inclusive_dijet->ProjectionX( Form("h1_dphi_inc_dijet_dat_cent%d", icent), icent+1, icent+1 );
        auto h1_dphi_eta08_dijet_dat = (TH1F*)h2_dphi_inclusive_dijet_eta08->ProjectionX( Form("h1_dphi_eta08_dijet_dat_cent%d", icent), icent+1, icent+1 );
        
        auto h1_dphi_inc_mc = (TH1F*)h2_dphi_inclusive_mc->ProjectionX( Form("h1_dphi_inc_mc_cent%d", icent), icent+1, icent+1 );
        auto h1_dphi_eta08_mc = (TH1F*)h2_dphi_inclusive_deta_mc->ProjectionX( Form("h1_dphi_eta08_mc_cent%d", icent), icent+1, icent+1 );
        auto h1_dphi_inc_dijet_mc = (TH1F*)h2_dphi_inclusive_dijet_mc->ProjectionX( Form("h1_dphi_inc_dijet_mc_cent%d", icent), icent+1, icent+1 );
        auto h1_dphi_eta08_dijet_mc = (TH1F*)h2_dphi_inclusive_dijet_eta08_mc->ProjectionX( Form("h1_dphi_eta08_dijet_mc_cent%d", icent), icent+1, icent+1 );

        
        float binwidth = h1_dphi_inc_dat->GetXaxis()->GetBinWidth(1); // should be same for all

        // h1_dphi_inc_dat -> Scale( 1.0 / ( nLeadJets[icent] * binwidth ) );
        // h1_dphi_eta08_dat -> Scale( 1.0 / ( nLeadJets[icent] * binwidth ) );
        // h1_dphi_inc_dijet_dat -> Scale( 1.0 / ( nLeadJets[icent] * binwidth ) );
        // h1_dphi_eta08_dijet_dat -> Scale( 1.0 / ( nLeadJets[icent] * binwidth ) );
        // h1_dphi_inc_dat -> Scale( 1.0 / ( nLeadJets_inclusive[icent] * binwidth ) );
        // h1_dphi_eta08_dat -> Scale( 1.0 / ( nLeadJets_inclusive_eta08[icent] * binwidth ) );
        // h1_dphi_inc_dijet_dat -> Scale( 1.0 / ( nLeadJetsDijets_inclusive[icent] * binwidth ) );
        h1_dphi_eta08_dijet_dat -> Scale( 1.0 / ( nLeadJetsDijets_inclusive_eta08[icent] ), "width" );

        // h1_dphi_inc_mc -> Scale( 1.0 / ( nLeadJets_mc[icent] * binwidth ) );
        // h1_dphi_eta08_mc -> Scale( 1.0 / ( nLeadJets_mc[icent] * binwidth ) );
        // h1_dphi_inc_dijet_mc -> Scale( 1.0 / ( nLeadJets_mc[icent] * binwidth ) );
        // h1_dphi_eta08_dijet_mc -> Scale( 1.0 / ( nLeadJets_mc[icent] * binwidth ) );
        // h1_dphi_inc_mc -> Scale( 1.0 / ( nLeadJets_inclusive_mc[icent] * binwidth ) );
        // h1_dphi_eta08_mc -> Scale( 1.0 / ( nLeadJets_inclusive_eta08_mc[icent] * binwidth ) );
        // h1_dphi_inc_dijet_mc -> Scale( 1.0 / ( nLeadJetsDijets_inclusive_mc[icent] * binwidth ) );
        h1_dphi_eta08_dijet_mc -> Scale( 1.0 / ( nLeadJetsDijets_inclusive_eta08_mc[icent] * binwidth ) , "width" );

        // h1_dphi_inc_mc->Scale( ncent0 / ncent0_mc );
        // h1_dphi_eta08_mc->Scale( ncent0 / ncent0_mc );
        // h1_dphi_inc_dijet_mc->Scale( ncent0 / ncent0_mc );
        // h1_dphi_eta08_dijet_mc->Scale( ncent0 / ncent0_mc );
       
        float min_y = 1000.0;
        float max_y = 0.0;
        std::vector < TH1F* > all_hists = {
            // h1_dphi_inc_dat,
            // h1_dphi_eta08_dat,
            // h1_dphi_inc_dijet_dat,
            h1_dphi_eta08_dijet_dat,
            // h1_dphi_inc_mc,
            // h1_dphi_eta08_mc,
            // h1_dphi_inc_dijet_mc,
            h1_dphi_eta08_dijet_mc
        };
        std::vector < int > colors = {
            kRed,
            //  kRed+2, kBlue, 
            kBlue+2,
            // kGreen+2, kGreen+4, kMagenta+2, kMagenta+4
        };

        std::vector < std::string > labels = {
            // "Inclusive",
            // "Inclusive, |#Delta#eta| > 0.8",
            // "Inclusive, Dijet Requirement",
            "Au+Au, Dijet Cut, |#Delta#eta| > 0.8",
            // "Inclusive MC",
            // "Inclusive MC, |#Delta#eta| > 0.8",
            // "Inclusive MC, Dijet Cut",
            "MC, Dijet Cut, |#Delta#eta| > 0.8"
        };
        for (size_t ih = 0; ih < all_hists.size(); ++ih)
        {
            all_hists[ih]->SetLineColor( colors[ih] );
            float local_max = all_hists[ih]->GetMaximum();
            if (local_max > max_y) { max_y = local_max; }
            float local_min = all_hists[ih]->GetMinimum();
            if (local_min < min_y) { min_y = local_min; }
        }

        min_y = 0; 
        max_y = 1.0;

        if (icent > 0) { max_y = max_y * (1.2/1.9); }
        auto frame = new TH1F("frame", "frame", 10, 0, TMath::Pi());
        frame->SetMaximum(max_y);
        frame->SetMinimum(min_y);
        frame->GetXaxis()->SetRangeUser(0, TMath::Pi());
        frame->GetXaxis()->SetTitle("#Delta#varphi");
        frame->GetYaxis()->SetTitle("#frac{1}{N_{lead}} #frac{dN}{d#Delta#varphi}");
        frame->Draw();

        for ( size_t ih = 0; ih < all_hists.size(); ++ih)
        {
            all_hists[ih]->Draw("HIST same");
            fout->cd();
            all_hists[ih]->Write();
        }

        // kBlack,  kAzure-2, kMagenta+2, kRed,  kAzure-2
        float dy = 0.05;
        tex->SetTextSize(0.035);
        tex->DrawLatex(0.19, 0.9, Form("p_{T,1} #geq %.1f GeV", LEAD_PT_MIN));
        tex->DrawLatex(0.19, 0.9-1*dy, Form("p_{T,2} > %.1f GeV", SUBLEAD_PT_MIN));
        tex->DrawLatex(0.19, 0.9-2*dy, Form("%d - %d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        tex->DrawLatex(0.19, 0.9-3*dy, "#Delta#varphi_{1,2} #geq 2#pi/3");
        tex->SetTextSize(0.035);
        dy = 0.05;
        float lx = 0.4;
        for ( size_t ih = 0; ih < all_hists.size(); ++ih)
        {
            tex->SetTextColor( colors[ih] );
            tex->DrawLatex(lx, 0.9 - ih*dy, labels[ih].c_str() );
        }
        c->Update();
        fout->cd();    

    }
    
    c->cd();
    c->SaveAs(Form("%s/dPhi_Cent0.png", plotdir.c_str()));
    c->SaveAs(Form("%s/dPhi_Cent0.pdf",  plotdir.c_str()));
    delete c;
    delete leg;


    fout->cd();
    h2_dphi_inclusive->Write();
    h2_dphi_inclusive_deta->Write();
    h2_dphi_inclusive_dijet->Write();
    h2_dphi_inclusive_dijet_eta08->Write();
    h2_dphi_exclusive->Write();
    h2_dphi_exclusive_deta->Write();
    h2_dphi_exclusive_dijet->Write();
    h2_dphi_exclusive_dijet_eta08->Write();
    h1_cent_rebin->Write();
    h1_zvrtx->Write();
    h_pt_dat->Write();
    h_dpt->Write();
    h2_dphi_inclusive_mc->Write();
    h2_dphi_inclusive_deta_mc->Write();
    h2_dphi_inclusive_dijet_mc->Write();
    h2_dphi_inclusive_dijet_eta08_mc->Write();
    h2_dphi_exclusive_mc->Write();
    h2_dphi_exclusive_deta_mc->Write();
    h2_dphi_exclusive_dijet_mc->Write();
    h2_dphi_exclusive_dijet_eta08_mc->Write();
    h1_cent_rebin_mc->Write();
    h1_cent_rebin_mc_reweighted->Write();
    h1_zvrtx_mc->Write();
    h_pt_mc->Write();
    h_dpt_mc->Write();  
    fout->Close();

    std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
    // END ---------------------------------------------------------
    fin->Close();
    fin_mc->Close();
    std::cout << "PlotTrees: Finished processing input file." << std::endl;
    return;
    // END done ----------------------------------------------------

}


// void dPhiAnaComp() 
// {

//     dPhiAnaData("/sphenix/user/tmengel/AuAu-Dijets/condor_skim/datav5/2024_2035.root",
//                 "dPhiEtaCutsData_plots.root",
//                 "data/",
//                 true);
//     dPhiAnaData("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_20_new_ProdA_2024-00000030_skim.root",
//             "dPhiEtaCutsData_sim.root",
//             "sim/",
//             true,
//             "dPhiEtaCutsData_plots.root");

//     auto fdata = TFile::Open("dPhiEtaCutsData_plots.root", "READ");
//     auto fsim = TFile::Open("dPhiEtaCutsData_sim.root", "READ");
//     if ( !fdata || !fsim || !fdata->IsOpen() || !fsim->IsOpen() )
//     {
//         std::cerr << "Error: Could not open data or sim files for comparison." << std::endl;
//         return;
//     }
//     auto h2_dphi_cent_data = (TH2F*)fdata->Get("h2_dphi_cent");
//     auto h2_dphi_cent_sim = (TH2F*)fsim->Get("h2_dphi_cent");
//     auto h2_dphi_cent_eta08_data = (TH2F*)fdata->Get("h2_dphi_cent_eta08");
//     auto h2_dphi_cent_eta08_sim = (TH2F*)fsim->Get("h2_dphi_cent_eta08");
//     if ( !h2_dphi_cent_data || !h2_dphi_cent_sim || !h2_dphi_cent_eta08_data || !h2_dphi_cent_eta08_sim )
//     {
//         std::cerr << "Error: Could not find required histograms in data or sim files." << std::endl;
//         return;
//     }
    
//     // silence warnings
//     gErrorIgnoreLevel = kWarning;

//     SetsPhenixStyle();
//     TH1::SetDefaultSumw2();
//     TH2::SetDefaultSumw2();
//     gStyle->SetOptStat(0);
//     gStyle->SetOptTitle(0);
//     gStyle->SetPalette(kBird);

//     // OPEN and init -------------------------------------------
//     std::cout << "dPhiEtaCuts: Starting with input file: " << input_file << std::endl;
//     auto fin = TFile::Open(input_file.c_str(), "READ");
//     if (!fin || !fin->IsOpen()) 
//     {
//         std::cerr << "Error: Could not open input file: " << input_file << std::endl;
//         exit(-1);
//     }
    
//     auto t = (TTree*)fin->Get("T");
//     if (!t)
//     {
//         std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
//         exit(-1);
//     }
    
//     int event_id, centrality;
//     float zvrtx;
//     float leading_jet_pT, leading_jet_eta, leading_jet_phi;
//     std::vector<float> *sublead_jet_pT = 0;
//     std::vector<float> *sublead_jet_eta = 0;
//     std::vector<float> *sublead_jet_phi = 0;
//     std::vector<float> *deta = 0;
//     std::vector<float> *dphi = 0;
//     std::vector<float> *xj = 0;
    
//     t->SetBranchAddress("event_id", &event_id);
//     t->SetBranchAddress("zvrtx", &zvrtx);
//     t->SetBranchAddress("centrality", &centrality);
//     t->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
//     t->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
//     t->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
//     if (use_newname) 
//     {
//         t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
//         t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
//         t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
//     } else 
//     {
//         t->SetBranchAddress("jet_pT_Sub1", &sublead_jet_pT);
//         t->SetBranchAddress("jet_eta_Sub1", &sublead_jet_eta);
//         t->SetBranchAddress("jet_phi_Sub1", &sublead_jet_phi);
//     }
//     t->SetBranchAddress("deta", &deta);
//     t->SetBranchAddress("dphi", &dphi);
//     t->SetBranchAddress("xj", &xj);
    
//     int nentries = t->GetEntries();
//     std::cout << "Number of entries in tree T: " << nentries << std::endl;

//     // TTree Init done ------------------------------------------------
      
//     std::cout << "dPhiEtaCuts: Processing input file..." << std::endl;
//     const float CENTBINS[] = {0, 10, 30, 50, 90};
//     const int N_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

//     const int N_DPHIBINS = 32;
//     float DPHIBINS[N_DPHIBINS + 1];
//     for (int i = 0; i <= N_DPHIBINS; ++i) {
//         DPHIBINS[i] = 0.0+ i * (TMath::Pi() / N_DPHIBINS);
//     }

//     const int N_PHIBINS = 32;
//     float PHIBINS[N_PHIBINS + 1];
//     for (int i = 0; i <= N_PHIBINS; ++i) {
//         PHIBINS[i] = -TMath::Pi() + i * (2.0 * TMath::Pi() / N_PHIBINS);
//     }

//     const float PTBINS[] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 }; 
//     const int nPTBINS = sizeof(PTBINS) / sizeof(PTBINS[0]) - 1;
    
//     // float CALIB_SCALE = 142.0/152.0;
//     // float CALIB_SCALE = 0.9;
//     const float PT_LEAD_START = 25.0;
//     int nPT1BINS = 0;
//     for (int i = 0; i < nPTBINS; ++i) 
//     {
//         if (PTBINS[i] >= PT_LEAD_START) 
//         {
//             nPT1BINS++;
//         }
//     }
//     float PT1BINS[nPT1BINS + 1];
//     int idx = 0;
//     for (int i = 0; i <= nPTBINS; ++i)
//     {
//         if (PTBINS[i] >= PT_LEAD_START) 
//         {
//             PT1BINS[idx] = PTBINS[i];
//             idx++;
//         }
//     }

//     const float DETACUT = 0.8;

//     // Histograms ---------------------------------------------
//     auto h1_cents = new TH1F("h1_cents", "h1_cents", N_CENTBINS, CENTBINS);
//     auto h2_pt1_cent = new TH2F("h2_pt1_cent", "h2_pt1_cent", nPTBINS, PTBINS, N_CENTBINS, CENTBINS);
//     auto h2_pt2_cent = new TH2F("h2_pt2_cent", "h2_pt2_cent", nPTBINS, PTBINS, N_CENTBINS, CENTBINS);
//     auto h2_dphi_cent = new TH2F("h2_dphi_cent", "h2_dphi_cent", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     auto h2_dphi_cent_eta08 = new TH2F("h2_dphi_cent_eta08", "h2_dphi_cent_eta08", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);


//     auto h1_cent_rebin = new TH1F("h1_cent_rebin", "h1_cent_rebin", 100, 0, 100);
    
//     float NEVENTS[N_CENTBINS] = {0};
//     float NPAIRS[N_CENTBINS] = {0};
//     float NEVENTS_eta08[N_CENTBINS] = {0};
//     // TTree processing -------------------------------------

//     std::cout << "Starting event loop..." << std::endl;
//     const float LEAD_PT_MIN = 25.0;
//     const float LEAD_PT_MAX = 35.0;
//     const float SUBLEAD_PT_MIN = 10.1;
//     const float SUBLEAD_PT_MAX = 1000.1;
//     for (int i = 0; i < nentries; ++i) 
//     {

//         if (i % 10000 == 0) 
//         {
//             std::cout << "Processing entry " << i << " of " << nentries << std::endl;
//         }
//         // if( i == 100000 ) break; // for testing

       
//         t->GetEntry(i);
//         int cent_bin = h1_cents->FindBin(centrality) - 1;
//         h1_cents->Fill(centrality);
//         if (cent_bin < 0 || cent_bin >= N_CENTBINS)
//         {
//             continue; // Skip events with out-of-range centrality
//         }
        
       
//         if( leading_jet_pT < LEAD_PT_MIN || leading_jet_pT >= LEAD_PT_MAX )
//         {
//             // std::cout << "Skipping event " << event_id << " with leading jet pT " << leading_jet_pT << std::endl;   
//             continue; // Skip events with leading jet pT outside the desired range
//         }

   
//         NEVENTS[cent_bin] += 1.0;

//         float leading_sublead_jet_pT = -1;
//         float leading_sublead_jet_eta = -1;
//         float leading_sublead_jet_phi = -1;
//         for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
//         {
//             if (sublead_jet_pT->at(ijet) > leading_sublead_jet_pT) 
//             {
//                 leading_sublead_jet_pT = sublead_jet_pT->at(ijet);
//                 leading_sublead_jet_eta = sublead_jet_eta->at(ijet);
//                 leading_sublead_jet_phi = sublead_jet_phi->at(ijet);
//             }
            
//         }

//         if (leading_sublead_jet_pT < SUBLEAD_PT_MIN  || leading_sublead_jet_pT >= SUBLEAD_PT_MAX)
//         { // Skip events with leading subleading jet pT below threshold
//             continue;
//         }

//         if (true)
//         {
//             float deta_value = leading_sublead_jet_eta - leading_jet_eta;
//             float dphi_value = leading_sublead_jet_phi - leading_jet_phi;
//             if (dphi_value > TMath::Pi()) 
//             { 
//                 dphi_value -= 2 * TMath::Pi(); 
//             }
//             if (dphi_value < -TMath::Pi()) 
//             { 
//                 dphi_value += 2 * TMath::Pi(); 
//             }
//             dphi_value = fabs(dphi_value); // Use absolute value of dphi

//             NPAIRS[cent_bin] += 1.0;
//             h2_dphi_cent->Fill(dphi_value, centrality);
//             // if (fabs(deta_value) > 0.8)
//             // {
//             //     NEVENTS_eta08[cent_bin] += 1.0;
//             //     h2_dphi_cent_eta08->Fill(dphi_value, centrality);
//             // }
        
//         }
                    
//         for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
//         {
//             if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN  || sublead_jet_pT->at(ijet) >= SUBLEAD_PT_MAX)
//             {
//                 continue; // Skip subleading jets below pT threshold
//             }
//             float deta_value = sublead_jet_eta->at(ijet) - leading_jet_eta;
//             float dphi_value = sublead_jet_phi->at(ijet) - leading_jet_phi;
//             if (dphi_value > TMath::Pi()) 
//             { 
//                 dphi_value -= 2 * TMath::Pi(); 
//             }
//             if (dphi_value < -TMath::Pi()) 
//             { 
//                 dphi_value += 2 * TMath::Pi(); 
//             }

//             dphi_value = fabs(dphi_value);
//             // h2_dphi_cent->Fill(dphi_value, centrality);
//             if (fabs(deta_value) > 0.8)
//             {
//                 NEVENTS_eta08[cent_bin] += 1.0;
//                 h2_dphi_cent_eta08->Fill(dphi_value, centrality);
//             }
//         }
//     } // End of event loop

//     for (int icent = 0; icent < N_CENTBINS; ++icent)
//     {
//         std::cout << "Centrality bin " << icent << " (" << CENTBINS[icent] << "-" << CENTBINS[icent+1] << "%): "
//                   << "NEVENTS = " << NEVENTS[icent] 
//                   << ", NPAIRS = " << NPAIRS[icent]
//                   << ", NEVENTS(|deta|>0.8) = " << NEVENTS_eta08[icent]
//                   << std::endl;
//     }

//     TCanvas * c;
//     gStyle->SetOptStat(0);
//     gStyle->SetOptFit(0);
//     gStyle->SetOptTitle(0);

//     TLatex * tex = new TLatex();
//     tex->SetNDC();
//     // tex->SetTextSize(0.04);
//     TLegend * leg;
//     auto fout = TFile::Open(output_file.c_str(), "RECREATE");
//     fout->cd();


//     const float YI = 0.8;
//     const float YF = 2.5;
//     const float SI = (7.0/8.0)*TMath::Pi();
//     const float SF = TMath::Pi();

//     c = new TCanvas("c","c", 3*800, 800);
//     c->Divide(3,1);
//     // gPad->SetLeftMargin(0.15);
//     // gPad->SetRightMargin(0.05);
//     // gPad->SetBottomMargin(0.15);
//     // gPad->SetTopMargin(0.05);
//     // gPad->SetTicks(1);

//     leg = new TLegend(0.18, 0.55, 0.3, 0.66);
//     leg->SetFillStyle(0);
//     leg->SetFillColor(0);
//     leg->SetBorderSize(0);
//     // leg->SetTextSize(0.03);
//     leg->SetTextFont(42);

//     for (int icent = 0; icent < N_CENTBINS-1; ++icent)
//     {
//         // c = new TCanvas(Form("c_cent%d", icent), Form("c_cent%d", icent), 800, 800);
//         // gPad->SetLeftMargin(0.15);
//         // gPad->SetRightMargin(0.05);
//         // gPad->SetBottomMargin(0.15);
//         // gPad->SetTopMargin(0.05);
//         // gPad->SetTicks(1);
        
//         // leg = new TLegend(0.58, 0.8, 0.85, 0.93);
//         // leg->SetFillStyle(0);
//         // leg->SetFillColor(0);
//         // leg->SetBorderSize(0);
//         // leg->SetTextSize(0.035);
//         // leg->SetTextFont(42);

//         c->cd(icent+1);
//         gPad->SetLeftMargin(0.13);
//         gPad->SetRightMargin(0.01);
//         gPad->SetBottomMargin(0.13);
//         gPad->SetTopMargin(0.01);
//         gPad->SetTicks(1);


//         h2_dphi_cent->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi = (TH1F*)h2_dphi_cent->ProjectionX(Form("h1_dphi_cent%d", icent), icent+1, icent+1);
//         h2_dphi_cent_eta08->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta08 = (TH1F*)h2_dphi_cent_eta08->ProjectionX(Form("h1_dphi_cent%d_eta08", icent), icent+1, icent+1);
      
//         float y0 = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(0.8), h1_dphi->GetXaxis()->FindBin(YF));
//         float y0_eta08 = h1_dphi_eta08->Integral(h1_dphi_eta08->GetXaxis()->FindBin(0.8), h1_dphi_eta08->GetXaxis()->FindBin(YF));
//         auto h1_dphi_eta08_scaled = (TH1F*)h1_dphi_eta08->Clone("h1_dphi_eta08_scaled");
//         h1_dphi_eta08_scaled->Scale(y0 / y0_eta08);

//         float y0_dphi = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.4));
//         TF1 * f1_v3 = new TF1("f1_v3", Yeildv3, 0, TMath::Pi(), 3);
//         f1_v3->SetParNames("Y0", "v2", "v3");
//         f1_v3->SetLineStyle(1);
//         f1_v3->SetParameter(0, y0_dphi);
//         f1_v3->SetParameter(1, 0.);
//         f1_v3->SetParameter(2, 0.);
//         h1_dphi_eta08_scaled->Fit(f1_v3, "0RlQ", "", 0, 2.5);


//         float y0_fit = f1_v3->GetParameter(0);
//         float v2_fit = f1_v3->GetParameter(1);
//         float v3_fit = f1_v3->GetParameter(2);
//         float y0_fit_err = f1_v3->GetParError(0);
//         float v2_fit_err = f1_v3->GetParError(1);
//         float v3_fit_err = f1_v3->GetParError(2);

//         // auto h1_dphi_bkdg = (TH1F*)h1_dphi_eta08_scaled->Clone("h1_dphi_bkdg");
//         // auto h1_dphi_subbed = (TH1F*)h1_dphi->Clone("h1_dphi_subbed");

//         // f1_v3->SetNpx(32);

//         // auto h1_dphi_bkdg = (TH1F*)f1_v3->GetHistogram();
//         // // adjust binning
//         // double dphi_bins[N_DPHIBINS + 1];
//         // for (int ibin = 0; ibin <= h1_dphi->GetNbinsX(); ++ibin)
//         // {
//         //     dphi_bins[ibin] = h1_dphi->GetXaxis()->GetBinLowEdge(ibin+1);
//         // }
//         // dphi_bins[N_DPHIBINS] = h1_dphi->GetXaxis()->GetBinUpEdge(N_DPHIBINS);
//         // h1_dphi_bkdg->SetBins(N_DPHIBINS, dphi_bins);
//         // h1_dphi_bkdg->SetName("h1_dphi_bkdg");

//         // do subtraction
//         // h1_dphi_subbed->Add(h1_dphi_bkdg, -1.0);
//         // h1_dphi_subbed->SetLineColor(kBlack);
//         // h1_dphi_subbed->SetLineWidth(LINE_WIDTH);
//         // h1_dphi_subbed->SetMarkerStyle(MARKERS[3]);
//         // h1_dphi_subbed->SetMarkerSize(MARKER_SIZE);
//         // h1_dphi_subbed->SetMarkerColor(kBlack);
//         // h1_dphi_bkdg



//         // for (int bin = 1; bin <= h1_dphi_bkdg->GetNbinsX(); ++bin)
//         // {
//         //     float x = h1_dphi_bkdg->GetXaxis()->GetBinCenter(bin);
//         //     float x0 = h1_dphi_bkdg->GetXaxis()->GetBinLowEdge(bin);
//         //     float x1 = h1_dphi_bkdg->GetXaxis()->GetBinUpEdge(bin);
//         //     float y = f1_v3->Integral(x0, x1)/(x1 - x0);
//         //     h1_dphi_bkdg->SetBinContent(bin, y);
//         //     h1_dphi_bkdg->SetBinError(bin, 0);
//         // }

//         // h1_dphi_subbed->Add(h1_dphi_bkdg, -1.0);
//         // h1_dphi_subbed->Scale(1.0/h1_dphi_subbed->Integral(), "width");
//         // h1_dphi_eta08_scaled->Scale(1.0/h1_dphi_eta08_scaled->Integral(), "width");
//         // h1_dphi->Scale(1.0/h1_dphi->Integral(), "width");
//         // h1_dphi_bkdg->Scale(1.0/h1_dphi_bkdg->Integral(), "width");

       
//         TF1 * f1_v3_extended = new TF1("f1_v3_extended", Yeildv3, 0, TMath::Pi(), 3);
//         // y0 = h1_dphi_eta08_scaled->Integral(h1_dphi_eta08_scaled->GetXaxis()->FindBin(0.8), h1_dphi_eta08_scaled->GetXaxis()->FindBin(2.5),"width")/(2.5-0.8);
//         f1_v3_extended->SetParameters(y0_fit, f1_v3->GetParameter(1), f1_v3->GetParameter(2));
//         f1_v3_extended->SetLineStyle(2);
//         f1_v3_extended->SetLineColor(COLORS[3]);
//         f1_v3_extended->SetLineWidth(LINE_WIDTH);

//         // float y0_dphi_subbed = h1_dphi_subbed->Integral(h1_dphi_subbed->GetXaxis()->FindBin(SI), h1_dphi_subbed->GetXaxis()->FindBin(SF));
//         // float y0_unsubbed = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(SI), h1_dphi->GetXaxis()->FindBin(SF));

//         std::vector<std::string> hist_labs = {
//             Form("Exclusive"),
//             Form("Inclusive, |#Delta#eta| > 0.8"),
//             // Form("Fit to |#Delta#eta| > 0.8"),
//             // Form("Bkgd :  v_{2} = %.2f #pm %.2f, v_{3} = %.2f #pm %.2f",  v2_fit, v2_fit_err, v3_fit, v3_fit_err),
//             // Form("Exclusive - Bkgd : Y_{0} = %.2f", y0_dphi_subbed)
//         };
//         std::vector<TH1F*> hists = { h1_dphi , h1_dphi_eta08  };
//         float min_y = 100.0;
//         float max_y = 0.0;
//         for (size_t ih = 0; ih < hists.size(); ++ih)
//         {
//             hists[ih]->SetLineColor(COLORS[ih]);
//             hists[ih]->SetLineWidth(LINE_WIDTH);
//             hists[ih]->SetMarkerStyle(MARKERS[ih]);
//             hists[ih]->SetMarkerSize(MARKER_SIZE);
//             hists[ih]->SetMarkerColor(COLORS[ih]);
//             float local_max = hists[ih]->GetMaximum();
//             if (local_max > max_y) { max_y = local_max; }
//             float local_min = hists[ih]->GetMinimum();
//             if (local_min < min_y) { min_y = local_min; }

//             hists[ih]->GetXaxis()->SetTitle("#Delta#phi");
//             hists[ih]->GetYaxis()->SetTitle("Counts");
//             hists[ih]->GetXaxis()->SetTitleFont(42);
//             hists[ih]->GetYaxis()->SetTitleOffset(2.1);
//             // hists[ih]->GetYaxis()->SetTitleSize(0.04);
//             hists[ih]->GetXaxis()->SetTitleOffset(1.1);
//             // hists[ih]->GetXaxis()->SetTitleSize(0.05);
//         }

        
//         min_y = 0; 
//         max_y = max_y * 1.9;
//         if (icent > 0) { max_y = max_y * (1.2/1.9); }
//         auto frame = new TH1F("frame", "frame", 10, 0, TMath::Pi());
//         frame->SetMaximum(max_y);
//         frame->SetMinimum(min_y);
//         frame->GetXaxis()->SetRangeUser(0, TMath::Pi());
//         frame->GetXaxis()->SetTitle("#Delta#varphi");
//         frame->GetYaxis()->SetTitle("Counts");
//         frame->GetYaxis()->SetTitleOffset(1.41);
//         // frame->GetYaxis()->SetTitleSize(0.04);
//         frame->GetXaxis()->SetTitleOffset(1.1);
//         // frame->GetXaxis()->SetTitleSize(0.04);
//         frame->Draw();

//         TBox * boxs = new TBox((7.0/8.0)* TMath::Pi(), 0, TMath::Pi(), max_y);
//         boxs->SetFillColorAlpha(COLORS[2], 0.1);
//         boxs->SetLineColor(COLORS[2]);
//         boxs->SetLineWidth(LINE_WIDTH);
//         boxs->Draw("same");

//         y0_dphi = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.4),"width")/(h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(1.4)) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(1.0)));
//         // std::cout << "Cent " << icent << ": y0_dphi = " << y0_dphi << std::endl;
//         // TBox * box = new TBox(0.8, 0, 2.5, y0_dphi);
//         // box->SetFillColorAlpha(COLORS[0], 0.2);
//         // box->SetLineColor(COLORS[0]);
//         // box->SetLineWidth(LINE_WIDTH);
//         // box->Draw("same");
//         auto h1_dphi_scaling = (TH1F*)h1_dphi->Clone("h1_dphi_scaling");
//         h1_dphi_scaling->GetXaxis()->SetRangeUser(0.8, 2.5);
//         h1_dphi_scaling->SetFillColorAlpha(COLORS[0], 0.2);
//         h1_dphi_scaling->SetLineColor(COLORS[0]);
//         h1_dphi_scaling->SetLineWidth(LINE_WIDTH);
//         h1_dphi_scaling->SetMarkerStyle(1);
//         h1_dphi_scaling->SetMarkerSize(0);
//         // smooth the line
//         h1_dphi_scaling->Smooth(1);

//         // h1_dphi_scaling->Draw("same hist");

//         for (size_t ih = 0; ih < hists.size(); ++ih)
//         {
//             hists[ih]->GetYaxis()->SetRangeUser(min_y, max_y);
//             if (ih == 0)
//             {
//                 hists[ih]->Draw("PE same");
//             }
//             else
//             {
//                 hists[ih]->Draw("PE same");
//             }
//             if (icent == 0) {  leg->AddEntry(hists[ih], hist_labs[ih].c_str(), "lep"); }
//             fout->cd();
//             hists[ih]->Write();
//         }



//         f1_v3_extended->SetRange(2.5, TMath::Pi());
//         f1_v3_extended->SetLineColor(COLORS[3]);
//         f1_v3_extended->SetLineWidth(LINE_WIDTH);
//         f1_v3_extended->SetLineStyle(2);

//         f1_v3->SetRange(0, 2.5);
//         f1_v3->SetLineColor(COLORS[3]);
//         f1_v3->SetLineWidth(LINE_WIDTH);
//         f1_v3->SetLineStyle(1); 
//         f1_v3_extended->Draw("same");
//         f1_v3->Draw("same");
//         // leg->AddEntry(f1_v3, Form("Comb. Bkg fit"), "l");
        

//         auto f1_v3_eta08 = new TF1("f1_v3_eta08", Yeildv3, 0, 2.5, 3);
//         float y0_eta08_fit = (h1_dphi_eta08->Integral(h1_dphi_eta08->GetXaxis()->FindBin(0.8), h1_dphi_eta08->GetXaxis()->FindBin(2.5),"width"))/(h1_dphi_eta08->GetXaxis()->GetBinUpEdge(h1_dphi_eta08->GetXaxis()->FindBin(2.5)) - h1_dphi_eta08->GetXaxis()->GetBinLowEdge(h1_dphi_eta08->GetXaxis()->FindBin(0.8)));
//         f1_v3_eta08->SetParameters(y0_eta08_fit, v2_fit, v3_fit);
//         f1_v3_eta08->FixParameter(1, v2_fit);
//         f1_v3_eta08->FixParameter(2, v3_fit);
//         // h1_dphi_eta08->Fit(f1_v3_eta08, "0RlQ", "", 0, 2.5);

//         f1_v3_eta08->SetLineStyle(1);
//         f1_v3_eta08->SetLineColor(COLORS[2]);
//         f1_v3_eta08->SetLineWidth(LINE_WIDTH);
//         f1_v3_eta08->Draw("same");

//         auto f1_v3_eta08_extended = new TF1("f1_v3_eta08_extended", Yeildv3, 2.5, TMath::Pi(), 3);
//         f1_v3_eta08_extended->SetParameters(y0_eta08_fit, v2_fit, v3_fit);
//         f1_v3_eta08_extended->SetLineStyle(2);
//         f1_v3_eta08_extended->SetLineColor(COLORS[2]);
//         f1_v3_eta08_extended->SetLineWidth(LINE_WIDTH);
//         f1_v3_eta08_extended->Draw("same");

//         // if (icent ==0) 
//         // {
//         //     leg->
//         // }
//         leg->Draw("same");
//         float dy = 0.065;
//         tex->DrawLatex(0.18, 0.92, sPHENIX_Tag.c_str());
//         tex->DrawLatex(0.18, 0.92-dy, DataType_Tag.c_str());
//         tex->DrawLatex(0.18, 0.92-2*dy, Form("%.1f #leq p_{T,1} < %.1f GeV", LEAD_PT_MIN, LEAD_PT_MAX));
//         tex->DrawLatex(0.18, 0.92-3*dy, Form("p_{T,2} > %.1f GeV", SUBLEAD_PT_MIN));
//         // tex->DrawLatex(0.18, 0.77, Form("%.1f #leq p_{T2} < %.1f GeV", SUBLEAD_PT_MIN, SUBLEAD_PT_MAX));
//         tex->DrawLatex(0.18, 0.92-4*dy, Form("%d - %d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
//         // c->SaveAs(Form("%s/dPhi_Cent%d-%d.png", plotdir.c_str(), (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
//         // c->SaveAs(Form("%s/dPhi_Cent%d-%d.pdf",  plotdir.c_str(), (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        
//         c->Update();

//         // h2_dphi_cent->Scale(1.0/NEVENTS[icent], "width");
//         fout->cd();    
//         // c->Write();
//         f1_v3_extended->Write();

//         // delete c;
//         // delete leg;
//     }
    
//     c->cd();
//     c->SaveAs(Form("%s/dPhi_CentAll.png", plotdir.c_str()));
//     c->SaveAs(Form("%s/dPhi_CentAll.pdf",  plotdir.c_str()));
//     delete c;
//     delete leg;


    
//     fout->cd();
//     h2_dphi_cent->Write();
//     h2_dphi_cent_eta08->Write();
//     h2_pt1_cent->Write();
//     h2_pt2_cent->Write();
//     fout->Close();

//     std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
//     // END ---------------------------------------------------------
//         fin->Close();
//         std::cout << "PlotTrees: Finished processing input file." << std::endl;
       
//         return;
//     // END done ----------------------------------------------------

// }


// void dPhiEtaCutsSim()
// {
//     std::vector<std::string> input_files = {
//         "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_20_new_ProdA_2024-00000030_skim.root",
//         "/sphenix/user/tmengel/AuAu-Dijets/condor_skim/datav5/2024_2035.root",
//         "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_ana502_2024p022_v001_newcalib.root",
//         "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_newcalib.root",
//         "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_oldcalib.root"
//     };
//     std::string outdir= "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi";
//     std::vector<std::string> outdirs =
//     {
//         outdir + "/Sim_ProdA_2024-jet20",
//         outdir + "/Data_newcdbtag_v007_oldcalib_2024_2035",
//         outdir + "/Data_ana502_2024p022_v001_newcalib",
//         outdir + "/Data_newcdbtag_v007_newcalib",
//         outdir + "/Data_newcdbtag_v007_oldcalib"
//     };

    
//     for (size_t i = 0; i < input_files.size(); ++i)
//     {
//         std::cout << "----------------------------------------\n\n" << std::endl;

//         std::string input_file = input_files[i];
//         std::string output_file = outdirs[i] + "/dPhiEtaCuts.root";
//         gSystem->Exec(Form("mkdir -p %s", outdirs[i].c_str()));
//         std::string plotdir = outdirs[i] + "/plots";
//         gSystem->Exec(Form("mkdir -p %s", plotdir.c_str()));
//         std::cout << "Processing file: " << input_file << std::endl;
//         std::cout << "Output file: " << output_file << std::endl;
//         std::cout << "Plot dir: " << plotdir << std::endl;
//         if (i > 1){
//             // new names
//             dPhiEtaCutsPlot(input_file, output_file, plotdir, true);
//         }
//         else
//         {
//             dPhiEtaCutsPlot(input_file, output_file, plotdir, false);
//         }
//         // dPhiEtaCutsPlot(input_file, output_file, plotdir);
//     }
//     gSystem->Exit(0);
    
// }
// {
    

//     // OPEN and init -------------------------------------------
//         std::cout << "dPhiEtaCuts: Starting with input file: " << input_file << std::endl;
//         auto fin = TFile::Open(input_file.c_str(), "READ");
//         if (!fin || !fin->IsOpen()) {
//             std::cerr << "Error: Could not open input file: " << input_file << std::endl;
//             exit(-1);
//         }
        
//         auto t = (TTree*)fin->Get("T");
//         if (!t) {
//             std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
//             exit(-1);
//         }
        
//         int event_id, centrality;
//         float zvrtx;
//         float leading_jet_pT, leading_jet_eta, leading_jet_phi;
//         // float leading_jet_pT_truth, leading_jet_eta_truth, leading_jet_phi_truth;
//         std::vector<float> *sublead_jet_pT = 0;
//         std::vector<float> *sublead_jet_eta = 0;
//         std::vector<float> *sublead_jet_phi = 0;
//         // std::vector<float> *sublead_jet_pT_truth = 0;
//         // std::vector<float> *sublead_jet_eta_truth = 0;
//         // std::vector<float> *sublead_jet_phi_truth = 0;
//         std::vector<float> *deta = 0;
//         std::vector<float> *dphi = 0;
//         std::vector<float> *xj = 0;
        
//         t->SetBranchAddress("event_id", &event_id);
//         t->SetBranchAddress("zvrtx", &zvrtx);
//         t->SetBranchAddress("centrality", &centrality);
//         t->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
//         t->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
//         t->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
//         t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
//         t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
//         t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
//         t->SetBranchAddress("deta", &deta);
//         t->SetBranchAddress("dphi", &dphi);
//         t->SetBranchAddress("xj", &xj);
        
//         int nentries = t->GetEntries();
//         std::cout << "Number of entries in tree T: " << nentries << std::endl;

//     // TTree Init done ------------------------------------------------
      
//     std::cout << "dPhiEtaCuts: Processing input file..." << std::endl;
//     const float CENTBINS[] = {0, 10, 30, 60};
//     const int N_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

//     const int N_DPHIBINS = 32;
//     float DPHIBINS[N_DPHIBINS + 1];
//     for (int i = 0; i <= N_DPHIBINS; ++i) {
//         DPHIBINS[i] = 0.0+ i * (TMath::Pi() / N_DPHIBINS);
//     }


//     TH2F * h2_dphi_cent = new TH2F("h2_dphi_cent", "h2_dphi_cent", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     TH2F * h2_dphi_cent_eta06 = new TH2F("h2_dphi_cent_eta06", "h2_dphi_cent_eta06", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     TH2F * h2_dphi_cent_eta08 = new TH2F("h2_dphi_cent_eta08", "h2_dphi_cent_eta08", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     float NEVENTS[N_CENTBINS] = {0};
//     float NPAIRS[N_CENTBINS] = {0};
//     float NEVENTS_eta06[N_CENTBINS] = {0};
//     float NEVENTS_eta08[N_CENTBINS] = {0};
//     // TTree processing -------------------------------------

//     bool do_exclusive = false; // Set to true for exclusive cuts, false for inclusive cuts
//     std::cout << "Starting event loop..." << std::endl;
//     for (int i = 0; i < nentries; ++i) 
//     {

//         if (i % 10000 == 0) 
//         {
//             std::cout << "Processing entry " << i << " of " << nentries << std::endl;
//         }

//         t->GetEntry(i);
//         if (centrality < 0 || centrality >= CENTBINS[N_CENTBINS]) {
//             continue; // Skip events with invalid centrality
//         }
//         int cent_bin = -1;
//         for (int ibin = 0; ibin < N_CENTBINS; ++ibin)
//         {
//             if (centrality >= CENTBINS[ibin] && centrality < CENTBINS[ibin + 1])
//             {
//                 cent_bin = ibin;
//                 break;
//             }
//         }

//         NEVENTS[cent_bin] += 1.0;

//         float leading_sublead_jet_pT = -1;
//         float leading_sublead_jet_eta = -1;
//         float leading_sublead_jet_phi = -1;
//         for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
//         {
//             if (sublead_jet_pT->at(ijet) > leading_sublead_jet_pT) 
//             {
//                 leading_sublead_jet_pT = sublead_jet_pT->at(ijet);
//                 leading_sublead_jet_eta = sublead_jet_eta->at(ijet);
//                 leading_sublead_jet_phi = sublead_jet_phi->at(ijet);
//             }
//         }

//         if (leading_sublead_jet_pT < 10)
//         { // Skip events with leading subleading jet pT below threshold
//             continue;
//         }

//         if (do_exclusive)
//         {
//             float deta_value = leading_sublead_jet_eta - leading_jet_eta;
//             float dphi_value = leading_sublead_jet_phi - leading_jet_phi;
//             if (dphi_value > TMath::Pi()) 
//             { 
//                 dphi_value -= 2 * TMath::Pi(); 
//             }
//             if (dphi_value < -TMath::Pi()) 
//             { 
//                 dphi_value += 2 * TMath::Pi(); 
//             }
//             dphi_value = fabs(dphi_value); // Use absolute value of dphi

//             NPAIRS[cent_bin] += 1.0;
//             h2_dphi_cent->Fill(dphi_value, centrality);

//             if (fabs(deta_value) > 0.6)
//             {
//                 NEVENTS_eta06[cent_bin] += 1.0;
//                 h2_dphi_cent_eta06->Fill(dphi_value, centrality);
//             }
//             if (fabs(deta_value) > 0.8)
//             {
//                 NEVENTS_eta08[cent_bin] += 1.0;
//                 h2_dphi_cent_eta08->Fill(dphi_value, centrality);
//             }
        
//         }
//         else
//         {            
//             for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
//             {
//                 if (sublead_jet_pT->at(ijet) < 10.0) 
//                 {
//                     continue; // Skip subleading jets below pT threshold
//                 }
//                 float deta_value = sublead_jet_eta->at(ijet) - leading_jet_eta;
//                 float dphi_value = sublead_jet_phi->at(ijet) - leading_jet_phi;
//                 if (dphi_value > TMath::Pi()) 
//                 { 
//                     dphi_value -= 2 * TMath::Pi(); 
//                 }
//                 if (dphi_value < -TMath::Pi()) 
//                 { 
//                     dphi_value += 2 * TMath::Pi(); 
//                 }
//                 dphi_value = fabs(dphi_value);

//                 NPAIRS[cent_bin] += 1.0;
//                 h2_dphi_cent->Fill(dphi_value, centrality);

//                 if (fabs(deta_value) > 0.6)
//                 {
//                 NEVENTS_eta06[cent_bin] += 1.0;
//                     h2_dphi_cent_eta06->Fill(dphi_value, centrality);
//                 }
//                 if (fabs(deta_value) > 0.8)
//                 {
//                     NEVENTS_eta08[cent_bin] += 1.0;
//                     h2_dphi_cent_eta08->Fill(dphi_value, centrality);
//                 }
//             }
//         }
        
//     } // End of event loop

//     TH1F * h1_dphi_zyam_subbed[N_CENTBINS];
//     TH1F * h1_dphi_v2_subbed[N_CENTBINS];
//     TH1F * h1_dphi_v3_subbed[N_CENTBINS];
//     for (int icent = 0; icent < N_CENTBINS; ++icent)
//     {
//         h2_dphi_cent->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi = (TH1F*)h2_dphi_cent->ProjectionX(Form("h1_dphi_cent%d", icent), icent+1, icent+1);
//         h2_dphi_cent_eta06->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta06 = (TH1F*)h2_dphi_cent_eta06->ProjectionX(Form("h1_dphi_cent%d_eta06", icent), icent+1, icent+1);

//         float y0 = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.5));
//         float y0_eta06 = h1_dphi_eta06->Integral(h1_dphi_eta06->GetXaxis()->FindBin(1.0), h1_dphi_eta06->GetXaxis()->FindBin(1.5));
//         auto h1_dphi_eta06_scaled = (TH1F*)h1_dphi_eta06->Clone("h1_dphi_eta06_scaled");
//         h1_dphi_eta06_scaled->Scale(y0 / y0_eta06);

//         auto h1_dphi_zyamsub = (TH1F*)h1_dphi->Clone("h1_dphi_sub");
//         auto h1_dphi_v2sub = (TH1F*)h1_dphi->Clone("h1_dphi_v2sub");
//         auto h1_dphi_v3sub = (TH1F*)h1_dphi->Clone("h1_dphi_v3sub");



//     }

//     TCanvas * c;
//     gStyle->SetOptStat(0);
//     gStyle->SetOptFit(0);
//     gStyle->SetOptTitle(0);

//     TLatex * tex = new TLatex();
//     tex->SetNDC();
//     tex->SetTextFont(42);
//     tex->SetTextSize(0.035);
//     TLegend * leg;
//     auto fout = TFile::Open("dPhiEtaCuts_output.root", "RECREATE");
//     for (int icent = 0; icent < N_CENTBINS; ++icent)
//     {
//         c = new TCanvas(Form("c_cent%d", icent), Form("c_cent%d", icent), 800, 800);
//         gPad->SetLeftMargin(0.15);
//         gPad->SetRightMargin(0.05);
//         gPad->SetBottomMargin(0.15);
//         gPad->SetTopMargin(0.05);
//         gPad->SetTicks(1);
//         // gPad->SetLogy();
        
//         TLegend * leg = new TLegend(0.18, 0.50, 0.45, 0.68);
//         leg->SetFillStyle(0);
//         leg->SetFillColor(0);
//         leg->SetBorderSize(0);
//         // leg->SetTextFont(42);
        
//         h2_dphi_cent->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi = (TH1F*)h2_dphi_cent->ProjectionX(Form("h1_dphi_cent%d", icent), icent+1, icent+1);
//         h1_dphi->SetLineColor(kBlack);
//         h1_dphi->SetLineWidth(LINE_WIDTH);
//         h1_dphi->SetMarkerStyle(MARKERS[0]);
//         h1_dphi->SetMarkerSize(MARKER_SIZE);
//         h1_dphi->SetMarkerColor(COLORS[0]);
//         h1_dphi->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi->Scale(1.0 / NEVENTS[icent], "width");
//         h1_dphi->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi->GetYaxis()->SetTitleOffset(1.8);
//         float max_y = h1_dphi->GetMaximum()*2.5;
//         h1_dphi->GetYaxis()->SetRangeUser(0, max_y);
//         h1_dphi->Draw("PE");
//         leg->AddEntry(h1_dphi, Form("|#Delta#eta| > 0"), "lep");

       

//         // 06
//         h2_dphi_cent_eta06->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta06 = (TH1F*)h2_dphi_cent_eta06->ProjectionX(Form("h1_dphi_cent%d_eta06", icent), icent+1, icent+1);
//         h1_dphi_eta06->SetLineColor(COLORS[2]);
//         h1_dphi_eta06->SetLineWidth(LINE_WIDTH);
//         h1_dphi_eta06->SetMarkerStyle(MARKERS[2]);
//         h1_dphi_eta06->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_eta06->SetMarkerColor(COLORS[2]);
//         h1_dphi_eta06->Scale(1.0 / NEVENTS[icent], "width");
//         // h1_dphi_eta06->Draw("PE same");
//         // leg->AddEntry(h1_dphi_eta06, Form("|#Delta#eta| > 0.6, N_{pair} = %.0f", NEVENTS_eta06[icent]), "lep");
        
//         // // 08   
//         h2_dphi_cent_eta08->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta08 = (TH1F*)h2_dphi_cent_eta08->ProjectionX(Form("h1_dphi_cent%d_eta08", icent), icent+1, icent+1);
//         h1_dphi_eta08->SetLineColor(COLORS[3]);
//         h1_dphi_eta08->SetLineWidth(LINE_WIDTH);
//         h1_dphi_eta08->SetMarkerStyle(MARKERS[3]);
//         h1_dphi_eta08->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_eta08->SetMarkerColor(COLORS[3]);
//         h1_dphi_eta08->Scale(1.0 / NEVENTS[icent], "width");
//         // h1_dphi_eta08->Draw("PE same");
//         // leg->AddEntry(h1_dphi_eta08, Form("|#Delta#eta| > 0.8, N_{pair} = %.0f", NEVENTS_eta08[icent]), "lep");


//         float dX = h1_dphi->GetXaxis()->GetBinWidth(1);
//         float x0 = h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(1.0));
//         int bin14 = h1_dphi->GetXaxis()->FindBin(1.4);
//         float x1 = h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(1.5));
//         // std::cout << "x0: " << x0 << ", x1: " << x1 << ", dX: " << dX << std::endl;
//         dX = (x1-x0);
//         float y0 = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.5));
//         float y0_eta08 = h1_dphi_eta06->Integral(h1_dphi_eta06->GetXaxis()->FindBin(1.0), h1_dphi_eta06->GetXaxis()->FindBin(1.5));
//         // scale up h1_dphi_eta08 to match h1_dphi in the range [1.0, 1.4]
//         auto h1_dphi_eta06_scaled = (TH1F*)h1_dphi_eta06->Clone("h1_dphi_eta06_scaled");
//         h1_dphi_eta06_scaled->Scale(y0 / y0_eta08);
//         h1_dphi_eta06_scaled->SetLineColor(COLORS[2]);
//         h1_dphi_eta06_scaled->SetLineWidth(LINE_WIDTH);
//         h1_dphi_eta06_scaled->SetMarkerStyle(kFullCircle);
//         h1_dphi_eta06_scaled->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_eta06_scaled->SetMarkerColor(COLORS[2]);
//         h1_dphi_eta06_scaled->Draw("PE same");
//         leg->AddEntry(h1_dphi_eta06_scaled, Form("|#Delta#eta| > 0.6 (scaled)"), "lep");


//         // shade the "signal" region between 3/4pi and pi
//         TBox * boxs = new TBox(0.75 * TMath::Pi(), 0, TMath::Pi(), max_y);
//         boxs->SetFillColorAlpha(COLORS[1], 0.1);
//         boxs->SetLineColor(COLORS[1]);
//         boxs->SetLineWidth(LINE_WIDTH);
//         boxs->Draw("same");
//         // leg->AddEntry(box, "Signal region", "f");


//         // show the ZYAM for no deta cut
//         float y0_dphi = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.5),"width")/(h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(1.5)) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(1.0)));
//         std::cout << "y0_dphi: " << y0_dphi << std::endl;
//         // shade the area between 1.0 and 1.4 under the curve
//         TBox * box = new TBox(1.0, 0, 1.5, y0_dphi);
//         box->SetFillColorAlpha(COLORS[0], 0.3);
//         box->SetLineColor(COLORS[0]);
//         box->SetLineWidth(LINE_WIDTH);
//         box->Draw("same");
//         // leg->AddEntry(box, Form("ZYAM |#Delta#eta| > 0"), "f");
//         // draw a straigh line at y0_dphi
//         TLine * line = new TLine(0, y0_dphi, TMath::Pi(), y0_dphi);
//         line->SetLineColor(COLORS[0]);
//         line->SetLineWidth(LINE_WIDTH);
//         line->SetLineStyle(2);
//         line->Draw("same");
        
//         float sig_zyam = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(0.75 * TMath::Pi()), h1_dphi->GetXaxis()->FindBin(TMath::Pi()));
//         float sig_zyam_sub = y0_dphi * (h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(TMath::Pi())) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(0.75 * TMath::Pi())));
//         std::cout << "sig_zyam: " << sig_zyam << ", sig_zyam_sub: " << sig_zyam_sub << std::endl;
//         leg->AddEntry(line, Form("ZYAM , Sig =%.2f", sig_zyam - sig_zyam_sub), "l");


//         TF1 * f1 = new TF1("f1", Yeild, 0, TMath::Pi()/2, 2);
//         f1->SetParNames("Y0", "v2");
//         f1->SetLineStyle(1);
//         f1->SetParameter(0, y0_dphi);
//         // f1->FixParameter(0, y0_dphi);
//         h1_dphi_eta06_scaled->Fit(f1, "QNR", "", 0, TMath::Pi()/2);
//         f1->SetLineColor(COLORS[2]);
//         f1->SetLineWidth(LINE_WIDTH);
//         // f1->Draw("same");
//         TF1 * f1_extended = new TF1("f1_extended", Yeild, 0, TMath::Pi(), 2);
//         f1_extended->SetParameters(f1->GetParameter(0), f1->GetParameter(1));
//         f1_extended->SetLineStyle(2);
//         f1_extended->SetLineColor(COLORS[2]);
//         f1_extended->SetLineWidth(LINE_WIDTH);
//         f1_extended->Draw("same");


//         float sig_v2_sub = f1_extended->Integral(f1_extended->GetXaxis()->FindBin(0.75 * TMath::Pi()), f1_extended->GetXaxis()->FindBin(TMath::Pi()));
        
//         std::cout << "sig_v2_sub: " << sig_v2_sub << std::endl;
//         leg->AddEntry(f1_extended, Form("Bkg w/ v_{2} , Sig = %.2f", sig_zyam - sig_v2_sub), "l");
        
       


//         // fit now 06 to Yeildv3 function from 0 to 2 
//         TF1 * f1_v3 = new TF1("f1_v3", Yeildv3, 0, 2.0, 3);
//         f1_v3->SetParNames("Y0", "v2", "v3");
//         f1_v3->SetLineStyle(1);
//         f1_v3->SetParameter(0, y0_dphi);
//         // f1_v3->FixParameter(0, y0_dphi);
//         f1_v3->SetParameter(1, f1->GetParameter(1));
//         // f1_v3->FixParameter(1, f1->GetParameter(1));
//         h1_dphi_eta06_scaled->Fit(f1_v3, "QNR", "", 0, 2.0);
//         f1_v3->SetLineColor(COLORS[3]);
//         f1_v3->SetLineWidth(LINE_WIDTH);
//         // f1_v3->Draw("same");
//         // leg->AddEntry(f1_v3, Form("|#Delta#eta| > 0.6, Y0 = %.2f, v2 = %.2f, v3 = %.2f", f1_v3->GetParameter(0), f1_v3->GetParameter(1), f1_v3->GetParameter(2)), "l");
//         // extend the fit from 2 to pi
//         TF1 * f1_v3_extended = new TF1("f1_v3_extended", Yeildv3, 0, TMath::Pi(), 3);
//         f1_v3_extended->SetParameters(f1_v3->GetParameter(0), f1_v3->GetParameter(1), f1_v3->GetParameter(2));
//         f1_v3_extended->SetLineStyle(2);
//         f1_v3_extended->SetLineColor(COLORS[3]);
//         f1_v3_extended->SetLineWidth(LINE_WIDTH);
//         f1_v3_extended->Draw("same");

//         float sig_v3_sub = f1_v3_extended->Integral(f1_v3_extended->GetXaxis()->FindBin(0.75 * TMath::Pi()), f1_v3_extended->GetXaxis()->FindBin(TMath::Pi()));
//         leg->AddEntry(f1_v3_extended, Form("Bkg w/ v_{2} & v_{3} , Sig = %.2f", sig_zyam - sig_v3_sub), "l");


//         // auto h1_dphi_eta08_scaled_sub = (TH1F*)h1_dphi_eta08_scaled->Clone("h1_dphi_eta08_scaled_sub");
//         // // flip 0,pi/2 and subtract
//         // for (int ibin = 1; ibin <= h1_dphi_eta08_scaled_sub->GetNbinsX(); ++ibin)
//         // {
//         //     // subtract first bin from last bin, second bin from second last bin, etc.
//         //     int ibin_flip = h1_dphi_eta08_scaled_sub->GetNbinsX() - ibin + 1;
//         //     float content = h1_dphi->GetBinContent(ibin) - h1_dphi_eta08_scaled->GetBinContent(ibin_flip);
//         //     float error = sqrt(pow(h1_dphi->GetBinError(ibin), 2) + pow(h1_dphi_eta08_scaled->GetBinError(ibin_flip), 2));
//         //     h1_dphi_eta08_scaled_sub->SetBinContent(ibin, content);
//         //     h1_dphi_eta08_scaled_sub->SetBinError(ibin, error);
//         // }
//         // h1_dphi_eta08_scaled_sub->SetLineColor(COLORS[5]);
//         // h1_dphi_eta08_scaled_sub->SetLineWidth(LINE_WIDTH);
//         // h1_dphi_eta08_scaled_sub->SetMarkerStyle(kOpenSquare);
//         // h1_dphi_eta08_scaled_sub->SetMarkerSize(MARKER_SIZE);
//         // h1_dphi_eta08_scaled_sub->SetMarkerColor(COLORS[5]);
//         // h1_dphi_eta08_scaled_sub->GetYaxis()->SetRangeUser(0, h1_dphi_eta08_scaled_sub->GetMaximum() * 2.1);
//         // h1_dphi_eta08_scaled_sub->GetXaxis()->SetTitle("#Delta#phi");
//         // h1_dphi_eta08_scaled_sub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         // h1_dphi_eta08_scaled_sub->GetYaxis()->SetTitleOffset(1.8);
//         // h1_dphi_eta08_scaled_sub->Draw("PE");
//         // leg->AddEntry(h1_dphi_eta08_scaled_sub, Form("|#Delta#eta| > 0.8 (scaled & sub.)"), "lep");


//         // float Y0 = h1_dphi_eta08->Integral(h1_dphi_eta08->GetXaxis()->FindBin(1.0), h1_dphi_eta08->GetXaxis()->FindBin(1.2)) / (h1_dphi_eta08->GetXaxis()->FindBin(1.2) - h1_dphi_eta08->GetXaxis()->FindBin(1.0));
//         // TF1 * f1_const = new TF1("bkg", Yeild, 0, TMath::Pi(), 2);
//         // f1_const->SetParNames("Y0", "v2");
//         // f1_const->SetLineStyle(2);
//         // f1_const->SetParameter(0, Y0);
//         // f1_const->FixParameter(0, Y0);
//         // h1_dphi_eta08->Fit(f1_const, "NR", "", 0, TMath::Pi()/2);
//         // f1_const->SetLineColor(COLORS[4]);
//         // f1_const->SetLineWidth(LINE_WIDTH);
//         // f1_const->Draw("same");
//         // leg->AddEntry(f1_const, Form("|#Delta#eta| > 0.8, Y0 = %.2f, v2 = %.2f", f1_const->GetParameter(0), f1_const->GetParameter(1)), "l");
        
//         leg->SetBorderSize(0);
//         // leg->SetTextFont(42);
//         leg->SetTextSize(0.03);
//         leg->Draw("same");

        

//         auto h1_dphi_zyamsub = (TH1F*)h1_dphi->Clone("h1_dphi_sub");
//         auto h1_dphi_v2sub = (TH1F*)h1_dphi->Clone("h1_dphi_v2sub");
//         auto h1_dphi_v3sub = (TH1F*)h1_dphi->Clone("h1_dphi_v3sub");

//         // convert zyam v2 and v3 to histos
//         auto h1_dphi_zyamfit = new TH1F("h1_dphi_zyamfit", "h1_dphi_zyamfit", N_DPHIBINS, DPHIBINS);
//         auto h1_dphi_v2fit = (TH1F*)f1_extended->GetHistogram()->Clone("h1_dphi_v2fit");
//         auto h1_dphi_v3fit = (TH1F*)f1_v3_extended->GetHistogram()->Clone("h1_dphi_v3fit");
//         // set bins to be identical to h1_dphi
//         h1_dphi_zyamfit->SetBins(h1_dphi->GetNbinsX(), h1_dphi->GetXaxis()->GetXbins()->GetArray());
//         for (int ibin = 1; ibin <= h1_dphi->GetNbinsX(); ++ibin)
//         {
//             h1_dphi_zyamfit->SetBinContent(ibin, y0_dphi);
//             h1_dphi_zyamfit->SetBinError(ibin, 0);
//         }
//         // h1_dphi_v2fit->SetBins(h1_dphi->GetNbinsX(), h1_dphi->GetXaxis()->GetXbins()->GetArray());
//         // h1_dphi_v3fit->SetBins(h1_dphi->GetNbinsX(), h1_dphi->GetXaxis()->GetXbins()->GetArray());
        
//         h1_dphi_zyamsub->Add(h1_dphi_zyamfit, -1);
//         h1_dphi_v2sub->Add(h1_dphi_v2fit, -1);
//         h1_dphi_v3sub->Add(h1_dphi_v3fit, -1);
        
//         h1_dphi_zyamsub->SetName(Form("h1_dphi_zyamsub_cent%d", icent));
//         h1_dphi_zyamsub->SetLineColor(COLORS[0]);
//         h1_dphi_zyamsub->SetLineWidth(LINE_WIDTH);
//         h1_dphi_zyamsub->SetMarkerStyle(MARKERS[0]);
//         h1_dphi_zyamsub->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_zyamsub->SetMarkerColor(COLORS[0]);
//         h1_dphi_zyamsub->GetYaxis()->SetRangeUser(0, h1_dphi_zyamsub->GetMaximum() * 2.1);
//         h1_dphi_zyamsub->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_zyamsub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_zyamsub->GetYaxis()->SetTitleOffset(1.8);
//         // h1_d
//         // phi_zyamsub->Draw("PE");
//         // leg->AddEntry(h1_dphi_zyamsub, Form("ZYAM sub., Sig = %.2f", sig_zyam - sig_zyam_sub), "lep");
        
//         h1_dphi_v2sub->SetName(Form("h1_dphi_v2sub_cent%d", icent));
//         h1_dphi_v2sub->SetLineColor(COLORS[2]);
//         h1_dphi_v2sub->SetLineWidth(LINE_WIDTH);
//         h1_dphi_v2sub->SetMarkerStyle(MARKERS[2]);
//         h1_dphi_v2sub->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_v2sub->SetMarkerColor(COLORS[2]);
//         h1_dphi_v2sub->GetYaxis()->SetRangeUser(0, h1_dphi_v2sub->GetMaximum() * 2.1);
//         h1_dphi_v2sub->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_v2sub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_v2sub->GetYaxis()->SetTitleOffset(1.8);
//         // h1_dphi_v2sub->Draw("PE");

//         h1_dphi_v3sub->SetName(Form("h1_dphi_v3sub_cent%d", icent));
//         h1_dphi_v3sub->SetLineColor(COLORS[3]);
//         h1_dphi_v3sub->SetLineWidth(LINE_WIDTH);
//         h1_dphi_v3sub->SetMarkerStyle(MARKERS[3]);
//         h1_dphi_v3sub->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_v3sub->SetMarkerColor(COLORS[3]);
//         h1_dphi_v3sub->GetYaxis()->SetRangeUser(0, h1_dphi_v3sub->GetMaximum() * 2.1);
//         h1_dphi_v3sub->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_v3sub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_v3sub->GetYaxis()->SetTitleOffset(1.8);


//         // for (int ibin = 1; ibin <= h1_dphi->GetNbinsX(); ++ibin)
//         // {
//         //     float content_zyam = h1_dphi->GetBinContent(ibin) - y0_dphi;
//         //     float error_zyam = h1_dphi->GetBinError(ibin);
//         //     if (content_zyam < 0) content_zyam = 0;
//         //     h1_dphi_zyamsub->SetBinContent(ibin, content_zyam);
//         //     h1_dphi_zyamsub->SetBinError(ibin, error_zyam);

//         //     // float content_v2 = h1_dphi->GetBinContent(ibin) - f1_extended->Eval(h1_dphi->GetXaxis()->GetBinCenter(ibin));
//         //     // float error_v2 = h1_dphi->GetBinError(ibin);
//         //     // if (content_v2 < 0) content_v2 = 0;
//         //     // h1_dphi_v2sub->SetBinContent(ibin, content_v2);
//         //     // h1_dphi_v2sub->SetBinError(ibin, error_v2);



//         tex->DrawLatex(0.2, 0.9, sPHENIX_Tag.c_str());
//         tex->DrawLatex(0.2, 0.85, DataType_Tag.c_str());
//         tex->DrawLatex(0.2, 0.8, "25 #leq p_{T1} #leq 35 GeV");
//         tex->DrawLatex(0.2, 0.75, "p_{T2} #geq 10 GeV (Inclusive)");
//         tex->DrawLatex(0.2, 0.7, Form("%d-%d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
//         c->SaveAs(Form("dPhi_Cent%d-%d.png", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        
//         fout->cd();
//         h1_dphi->SetName(Form("h1_dphi_cent%d_deta0", icent));
//         h1_dphi->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_eta06->SetName(Form("h1_dphi_cent%d_deta06", icent));
//         h1_dphi_eta06->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_eta06->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_eta08->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_eta08->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_eta08->SetName(Form("h1_dphi_cent%d_deta08", icent));
//         h1_dphi->Write();
//         h1_dphi_eta06->Write();
//         h1_dphi_eta08->Write();
//         h1_dphi_zyamsub->Write();
//         h1_dphi_v2sub->Write();
//         h1_dphi_v3sub->Write();
//         h1_dphi_zyamfit->Write();
//         h1_dphi_v2fit->Write();
//         h1_dphi_v3fit->Write();
//         c->Write();
//         delete c;
//     }
//     fout->cd();
//     h2_dphi_cent->SetName("h2_dphi_eta0");
//     h2_dphi_cent->GetXaxis()->SetTitle("#Delta#phi");
//     h2_dphi_cent->GetYaxis()->SetTitle("Centrality [%]");
//     h2_dphi_cent_eta06->SetName("h2_dphi_eta06");
//     h2_dphi_cent_eta06->GetXaxis()->SetTitle("#Delta#phi");
//     h2_dphi_cent_eta06->GetYaxis()->SetTitle("Centrality [%]");
//     h2_dphi_cent_eta08->GetXaxis()->SetTitle("#Delta#phi");
    
//     h2_dphi_cent_eta08->SetName("h2_dphi_eta08");
//     h2_dphi_cent->Write();
//     h2_dphi_cent_eta06->Write();
//     h2_dphi_cent_eta08->Write();


   
//     fout->Close();

//     std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
//     // END ---------------------------------------------------------
//         fin->Close();
//         std::cout << "PlotTrees: Finished processing input file." << std::endl;
//         gSystem->Exit(0);
//     // END done ----------------------------------------------------

// }

