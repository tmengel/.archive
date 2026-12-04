#include <iostream>
#include <string>
#include <cstdio>

#include <sPhenixStyle.C>

const int COLORS[] = {kBlack,  kAzure-2, kMagenta+2, kRed,  kGreen-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond};
const int OPEN_MARKERS[] = { kOpenCircle, kOpenSquare, kOpenTriangleUp, kOpenTriangleDown, kOpenDiamond};
const float MARKER_SIZE = 1.5;
const float LINE_WIDTH = 1.5;

const float CentBins[] = {0, 10, 30, 50, 90};
const int nCentBins = sizeof(CentBins) / sizeof(CentBins[0]) - 1;

const float JetpTBins[] = { 5.0, 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 }; 
const int nJetpTBins = sizeof(JetpTBins) / sizeof(JetpTBins[0]) - 1;

const int nSeedpTBins = 70;
const float SeedpTMin = -20.0;
const float SeedpTMax = 50.0;
float SeedpTBins[nSeedpTBins + 1];

const int nSeedpTBinsRaw = 120;
const float SeedpTMinRaw = -20.0;
const float SeedpTMaxRaw = 100.0;
float SeedpTBinsRaw[nSeedpTBinsRaw + 1];

const float JetPtBinsRaw[] = {-30, -20, -15, -10, -5 , 0 , 5.0, 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8, 60.0, 70.0, 80.0, 90.0, 100.0 };
const int nJetPtBinsRaw = sizeof(JetPtBinsRaw) / sizeof(JetPtBinsRaw[0]) - 1;

const int nFracBins = 50;
const float FracMin = 0.0;
const float FracMax = 1.0;
float FracBins[nFracBins + 1];

const int nPhiBins = 64;
const float PhiMin = -1.0*TMath::Pi();
const float PhiMax = TMath::Pi();
float PhiBins[nPhiBins + 1];

const int nEtaBins = 26; // add 2 for over/under flow
const float EtaMin = -1.2;
const float EtaMax = 1.2;
float EtaBins[nEtaBins + 1];

const int nZVtxBins = 60;
const float ZVtxMin = -60;
const float ZVtxMax = 60;
float ZVtxBins[nZVtxBins + 1];

const int nRhoMBins = 50;
float RhoMBins[nRhoMBins + 1];
const float RhoMMin = 0.0;
const float RhoMMax = 1.5;

const int nRhoABins = 40;
float RhoABins[nRhoABins + 1];
const float RhoAMin = 0.0;
const float RhoAMax = 50.0;

const int nAvgCaloEnBins = 50;
float AvgCaloEnBins[nAvgCaloEnBins + 1];
const float AvgCaloEnMin = -25.0;
const float AvgCaloEnMax = 25.0;

const int nUEBins = 200;
float UEBins[nUEBins + 1];
const float UEMin = -100.0;
const float UEMax = 100.0;

const int nCountBins = 100;
const float CountMin = -0.5;
const float CountMax = 99.5;
float CountBins[nCountBins + 1];

void SetBinning()
{
    for (int i = 0; i <= nSeedpTBins; ++i) {
        SeedpTBins[i] = SeedpTMin + i * (SeedpTMax - SeedpTMin) / nSeedpTBins;
    }
    for (int i = 0; i <= nSeedpTBinsRaw; ++i) {
        SeedpTBinsRaw[i] = SeedpTMinRaw + i * (SeedpTMaxRaw - SeedpTMinRaw) / nSeedpTBinsRaw;
    }
    for (int i = 0; i <= nFracBins; ++i) {
        FracBins[i] = FracMin + i * (FracMax - FracMin) / nFracBins;
    }
    for (int i = 0; i <= nPhiBins; ++i) {
        PhiBins[i] = PhiMin + i * (PhiMax - PhiMin) / nPhiBins;
    }
    for (int i = 0; i <= nEtaBins; ++i) {
        EtaBins[i] = EtaMin + i * (EtaMax - EtaMin) / nEtaBins;
    }
    for (int i = 0; i <= nZVtxBins; ++i) {
        ZVtxBins[i] = ZVtxMin + i * (ZVtxMax - ZVtxMin) / nZVtxBins;
    }
    for (int i = 0; i <= nRhoMBins; ++i) {
        RhoMBins[i] = RhoMMin + i * (RhoMMax - RhoMMin) / nRhoMBins;
    }
    for (int i = 0; i <= nRhoABins; ++i) {
        RhoABins[i] = RhoAMin + i * (RhoAMax - RhoAMin) / nRhoABins;
    }
    for (int i = 0; i <= nAvgCaloEnBins; ++i) {
        AvgCaloEnBins[i] = AvgCaloEnMin + i * (AvgCaloEnMax - AvgCaloEnMin) / nAvgCaloEnBins;
    }
    for (int i = 0; i <= nUEBins; ++i) {
        UEBins[i] = UEMin + i * (UEMax - UEMin) / nUEBins;
    }
    for (int i = 0; i <= nCountBins; ++i) {
        CountBins[i] = CountMin + i * (CountMax - CountMin) / nCountBins;
    }
    return;
}

int MakeHists(
    const std::string &input_file = "jet15_new_newcdbtag_v007_newcalibv3/54953.root",
    const std::string &output_file = "MakeHistosOut.root"
)
{

    // silence warnings
    gErrorIgnoreLevel = kWarning;

    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);

    // OPEN and init -------------------------------------------
        std::cout << "MakeHists: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }

        auto trun = (TTree*)fin->Get("run");
        if (!trun) {
            std::cerr << "Error: Could not find tree 'run' in the input file." << std::endl;
            exit(-1);
        }

        int n_accepted_events, run_number;
        trun->SetBranchAddress("n_accepted_events", &n_accepted_events);
        trun->SetBranchAddress("run_number", &run_number);
        trun->GetEntry(0);
        std::cout << "Run number: " << run_number << ", n_accepted_events: " << n_accepted_events << std::endl;
        
        auto t = (TTree*)fin->Get("T");
        if (!t) {
            std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
            exit(-1);
        }

        int event_id = -1, centrality = -1;
        float zvrtx;
        float leading_jet_pT, lead_jet_energy;
        int lead_jet_index = -1;
        t->SetBranchAddress("event_id", &event_id);
        t->SetBranchAddress("zvrtx", &zvrtx);
        t->SetBranchAddress("centrality", &centrality);
        t->SetBranchAddress("lead_jet_pT", &leading_jet_pT);
        t->SetBranchAddress("lead_jet_energy", &lead_jet_energy);
        t->SetBranchAddress("lead_jet_index", &lead_jet_index);

        int n_jets_Sub1 = 0;
        std::vector <float> * jet_pT_Sub1 = 0;
        std::vector <float> * jet_eta_Sub1 = 0;
        std::vector <float> * jet_phi_Sub1 = 0;
        std::vector <float> * jet_energy_Sub1 = 0;
        std::vector <float> * jet_energy_hcalin_Sub1 = 0;
        std::vector <float> * jet_energy_hcalout_Sub1 = 0;
        std::vector <float> * jet_energy_cemc_Sub1 = 0;
        std::vector <int>   * matched_raw_index = 0;
        std::vector <float> * jet_subbed_pT_Sub1= 0;
        t->SetBranchAddress("n_jets_Sub1", &n_jets_Sub1);
        t->SetBranchAddress("jet_pT_Sub1", &jet_pT_Sub1);
        t->SetBranchAddress("jet_eta_Sub1", &jet_eta_Sub1);
        t->SetBranchAddress("jet_phi_Sub1", &jet_phi_Sub1);
        t->SetBranchAddress("jet_energy_Sub1", &jet_energy_Sub1);
        t->SetBranchAddress("jet_energy_hcalin_Sub1", &jet_energy_hcalin_Sub1);
        t->SetBranchAddress("jet_energy_hcalout_Sub1", &jet_energy_hcalout_Sub1);
        t->SetBranchAddress("jet_energy_cemc_Sub1", &jet_energy_cemc_Sub1);
        t->SetBranchAddress("matched_raw_index", &matched_raw_index);
        t->SetBranchAddress("jet_subbed_pT", &jet_subbed_pT_Sub1);

        int n_negative_jets_Sub1 = 0;
        std::vector <float> * negative_jet_pT_Sub1 = 0;
        std::vector <float> * negative_jet_eta_Sub1 = 0;
        std::vector <float> * negative_jet_phi_Sub1 = 0;
        std::vector <float> * negative_jet_energy_Sub1 = 0;
        std::vector <float> * negative_jet_energy_hcalin_Sub1 = 0;
        std::vector <float> * negative_jet_energy_hcalout_Sub1 = 0;
        std::vector <float> * negative_jet_energy_cemc_Sub1 = 0;
        t->SetBranchAddress("n_negative_jets_Sub1", &n_negative_jets_Sub1);
        t->SetBranchAddress("negative_jet_pT_Sub1", &negative_jet_pT_Sub1);
        t->SetBranchAddress("negative_jet_eta_Sub1", &negative_jet_eta_Sub1);
        t->SetBranchAddress("negative_jet_phi_Sub1", &negative_jet_phi_Sub1);
        t->SetBranchAddress("negative_jet_energy_Sub1", &negative_jet_energy_Sub1);
        t->SetBranchAddress("negative_jet_energy_hcalin_Sub1", &negative_jet_energy_hcalin_Sub1);
        t->SetBranchAddress("negative_jet_energy_hcalout_Sub1", &negative_jet_energy_hcalout_Sub1);
        t->SetBranchAddress("negative_jet_energy_cemc_Sub1", &negative_jet_energy_cemc_Sub1);

        int n_jets = 0;
        std::vector <float> * jet_pT = 0;
        std::vector <float> * jet_eta = 0;
        std::vector <float> * jet_phi = 0;
        std::vector <float> * jet_energy = 0;
        std::vector <float> * jet_energy_hcalin = 0;
        std::vector <float> * jet_energy_hcalout = 0;
        std::vector <float> * jet_energy_cemc = 0;
        t->SetBranchAddress("n_jets", &n_jets);
        t->SetBranchAddress("jet_pT", &jet_pT);
        t->SetBranchAddress("jet_eta", &jet_eta);
        t->SetBranchAddress("jet_phi", &jet_phi);
        t->SetBranchAddress("jet_energy", &jet_energy);
        t->SetBranchAddress("jet_energy_hcalin", &jet_energy_hcalin );
        t->SetBranchAddress("jet_energy_hcalout", &jet_energy_hcalout);
        t->SetBranchAddress("jet_energy_cemc", &jet_energy_cemc);

        std::vector <float> * ue_Sub1_cemc = 0;
        std::vector <float> * ue_Sub1_hcalin = 0;
        std::vector <float> * ue_Sub1_hcalout = 0;
        std::vector <float> * ue_Sub2_cemc = 0;
        std::vector <float> * ue_Sub2_hcalin = 0;
        std::vector <float> * ue_Sub2_hcalout = 0;
        t->SetBranchAddress("ue_sub1_cemc", &ue_Sub1_cemc);
        t->SetBranchAddress("ue_sub1_hcalin", &ue_Sub1_hcalin);
        t->SetBranchAddress("ue_sub1_hcalout", &ue_Sub1_hcalout);
        t->SetBranchAddress("ue_sub2_cemc", &ue_Sub2_cemc);
        t->SetBranchAddress("ue_sub2_hcalin", &ue_Sub2_hcalin);
        t->SetBranchAddress("ue_sub2_hcalout", &ue_Sub2_hcalout);

        float rho_M_cemc, rho_M_hcalin, rho_M_hcalout;
        float rho_A_cemc, rho_A_hcalin, rho_A_hcalout;
        float rho_M, rho_M_sigma;
        float rho_A, rho_A_sigma;
        t->SetBranchAddress("rho_M_cemc", &rho_M_cemc);
        t->SetBranchAddress("rho_M_hcalin", &rho_M_hcalin);
        t->SetBranchAddress("rho_M_hcalout", &rho_M_hcalout);
        t->SetBranchAddress("rho_A_cemc", &rho_A_cemc);    
        t->SetBranchAddress("rho_A_hcalin", &rho_A_hcalin);
        t->SetBranchAddress("rho_A_hcalout", &rho_A_hcalout);
        t->SetBranchAddress("rho_M", &rho_M);
        t->SetBranchAddress("rho_M_sigma", &rho_M_sigma);
        t->SetBranchAddress("rho_A", &rho_A);
        t->SetBranchAddress("rho_A_sigma", &rho_A_sigma);

        float rc_eta, rc_phi, rc_energy;
        float rc_energy_hcalin, rc_energy_hcalout, rc_energy_cemc;
        float rc_eta_Sub1, rc_phi_Sub1, rc_energy_Sub1;
        float rc_energy_hcalin_Sub1, rc_energy_hcalout_Sub1, rc_energy_cemc_Sub1;
        t->SetBranchAddress("rc_eta", &rc_eta);
        t->SetBranchAddress("rc_phi", &rc_phi);
        t->SetBranchAddress("rc_energy", &rc_energy);
        t->SetBranchAddress("rc_energy_hcalin", &rc_energy_hcalin);
        t->SetBranchAddress("rc_energy_hcalout", &rc_energy_hcalout);
        t->SetBranchAddress("rc_energy_cemc", &rc_energy_cemc);
        t->SetBranchAddress("rc_eta_Sub1", &rc_eta_Sub1);
        t->SetBranchAddress("rc_phi_Sub1", &rc_phi_Sub1);
        t->SetBranchAddress("rc_energy_Sub1", &rc_energy_Sub1);
        t->SetBranchAddress("rc_energy_hcalin_Sub1", &rc_energy_hcalin_Sub1);
        t->SetBranchAddress("rc_energy_hcalout_Sub1", &rc_energy_hcalout_Sub1);
        t->SetBranchAddress("rc_energy_cemc_Sub1", &rc_energy_cemc_Sub1);

        int nseeds_raw = 0, nseeds_sub = 0;
        std::vector <float> * seed_pT_raw = 0;
        std::vector <float> * seed_eta_raw = 0;
        std::vector <float> * seed_phi_raw = 0;
        std::vector <float> * seed_energy_raw = 0;
        std::vector <float> * seed_pT_sub = 0;
        std::vector <float> * seed_eta_sub = 0;
        std::vector <float> * seed_phi_sub = 0;
        std::vector <float> * seed_energy_sub = 0;
        t->SetBranchAddress("n_seeds_raw", &nseeds_raw);
        t->SetBranchAddress("seed_pT_raw", &seed_pT_raw);
        t->SetBranchAddress("seed_eta_raw", &seed_eta_raw);
        t->SetBranchAddress("seed_phi_raw", &seed_phi_raw);
        t->SetBranchAddress("seed_energy_raw", &seed_energy_raw);
        t->SetBranchAddress("n_seeds_sub", &nseeds_sub);
        t->SetBranchAddress("seed_pT_sub", &seed_pT_sub);
        t->SetBranchAddress("seed_eta_sub", &seed_eta_sub);
        t->SetBranchAddress("seed_phi_sub", &seed_phi_sub);
        t->SetBranchAddress("seed_energy_sub", &seed_energy_sub);
        
        float avg_seed_energy_cemc_raw = 0, avg_seed_energy_hcalin_raw = 0, avg_seed_energy_hcalout_raw = 0;
        float avg_seed_energy_cemc_sub = 0, avg_seed_energy_hcalin_sub = 0, avg_seed_energy_hcalout_sub = 0;
        std::vector <float> * raw_tower_energies = 0;
        std::vector <float> * sub_tower_energies = 0;
        t->SetBranchAddress("avg_seed_energy_cemc_raw", &avg_seed_energy_cemc_raw);
        t->SetBranchAddress("avg_seed_energy_hcalin_raw", &avg_seed_energy_hcalin_raw);
        t->SetBranchAddress("avg_seed_energy_hcalout_raw", &avg_seed_energy_hcalout_raw);
        t->SetBranchAddress("avg_seed_energy_cemc_sub", &avg_seed_energy_cemc_sub);  
        t->SetBranchAddress("avg_seed_energy_hcalin_sub", &avg_seed_energy_hcalin_sub);
        t->SetBranchAddress("avg_seed_energy_hcalout_sub", &avg_seed_energy_hcalout_sub);
        t->SetBranchAddress("raw_tower_energies", &raw_tower_energies);
        t->SetBranchAddress("sub_tower_energies", &sub_tower_energies);

        int nentries = t->GetEntries();
        std::cout << "Number of entries in T: " << nentries << std::endl;



        // Set binning
        SetBinning();

        // create histograms -------------------------------------------
        TH2D * h2_jetPt_UE_vs_cent = new TH2D("h2_jetPt_UE_vs_cent", "h2_jetPt_UE_vs_cent", nCentBins, CentBins, nUEBins, UEBins);
        TH2D * h2_jetPt_raw_vs_cent = new TH2D("h2_jetPt_raw_vs_cent", "h2_jetPt_raw_vs_cent", nCentBins, CentBins, nJetPtBinsRaw, JetPtBinsRaw);
        TH2D * h2_jetPt_sub1_vs_cent = new TH2D("h2_jetPt_sub1_vs_cent", "h2_jetPt_sub1_vs_cent", nCentBins, CentBins, nJetpTBins, JetpTBins);
        TH2D * h2_jetEn_vs_cent = new TH2D("h2_jetEn_vs_cent", "h2_jetEn_vs_cent", nCentBins, CentBins, nJetPtBinsRaw, JetPtBinsRaw);

        TH2D * h2_leadJetPt_vs_cent = new TH2D("h2_leadJetPt_vs_cent", "h2_leadJetPt_vs_cent", nCentBins, CentBins, nJetpTBins, JetpTBins);
        TH2D * h2_nNegJets_Sub1_vs_cent = new TH2D("h2_nNegJets_Sub1_vs_cent", "h2_nNegJets_Sub1_vs_cent", nCentBins, CentBins, nCountBins, CountBins);        
        TH2D * h2_njets_Ptgr5_wleadPtgr25_vs_cent = new TH2D("h2_njets_Ptgr5_wleadPtgr25_vs_cent", "h2_njets_Ptgr5_wleadPtgr25_vs_cent", nCentBins, CentBins, nCountBins, CountBins);

        TH2D * h2_rhoM_vs_cent = new TH2D("h2_rhoM_vs_cent", "h2_rhoM_vs_cent", nCentBins, CentBins, nRhoMBins, RhoMBins);
        TH2D * h2_rhoA_vs_cent = new TH2D("h2_rhoA_vs_cent", "h2_rhoA_vs_cent", nCentBins, CentBins, nRhoABins, RhoABins);
        TH2D * h2_rhoM_cemc_vs_cent = new TH2D("h2_rhoM_cemc_vs_cent", "h2_rhoM_cemc_vs_cent", nCentBins, CentBins, nRhoMBins, RhoMBins);
        TH2D * h2_rhoM_hcalin_vs_cent = new TH2D("h2_rhoM_hcalin_vs_cent", "h2_rhoM_hcalin_vs_cent", nCentBins, CentBins, nRhoMBins, RhoMBins);
        TH2D * h2_rhoM_hcalout_vs_cent = new TH2D("h2_rhoM_hcalout_vs_cent", "h2_rhoM_hcalout_vs_cent", nCentBins, CentBins, nRhoMBins, RhoMBins);
        TH2D * h2_rhoA_cemc_vs_cent = new TH2D("h2_rhoA_cemc_vs_cent", "h2_rhoA_cemc_vs_cent", nCentBins, CentBins, nRhoABins, RhoABins);
        TH2D * h2_rhoA_hcalin_vs_cent = new TH2D("h2_rhoA_hcalin_vs_cent", "h2_rhoA_hcalin_vs_cent", nCentBins, CentBins, nRhoABins, RhoABins);
        TH2D * h2_rhoA_hcalout_vs_cent = new TH2D("h2_rhoA_hcalout_vs_cent", "h2_rhoA_hcalout_vs_cent", nCentBins, CentBins, nRhoABins, RhoABins);
        TH2D * h2_ueSub1_cemc_vs_cent = new TH2D("h2_ueSub1_cemc_vs_cent", "h2_ueSub1_cemc_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_ueSub1_hcalin_vs_cent = new TH2D("h2_ueSub1_hcalin_vs_cent", "h2_ueSub1_hcalin_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_ueSub1_hcalout_vs_cent = new TH2D("h2_ueSub1_hcalout_vs_cent", "h2_ueSub1_hcalout_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_ueSub2_cemc_vs_cent = new TH2D("h2_ueSub2_cemc_vs_cent", "h2_ueSub2_cemc_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_ueSub2_hcalin_vs_cent = new TH2D("h2_ueSub2_hcalin_vs_cent", "h2_ueSub2_hcalin_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_ueSub2_hcalout_vs_cent = new TH2D("h2_ueSub2_hcalout_vs_cent", "h2_ueSub2_hcalout_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);

        TH3D * h3_seed_raw_eta_phi_vs_cent = new TH3D("h3_seed_raw_eta_phi_vs_cent", "h3_seed_raw_eta_phi_vs_cent", nCentBins, CentBins, nEtaBins, EtaBins, nPhiBins, PhiBins);
        TH3D * h3_seed_sub_eta_phi_vs_cent = new TH3D("h3_seed_sub_eta_phi_vs_cent", "h3_seed_sub_eta_phi_vs_cent", nCentBins, CentBins, nEtaBins, EtaBins, nPhiBins, PhiBins);
        TH2D * h2_jetphi_vs_cent = new TH2D("h2_jetphi_vs_cent", "h2_jetphi_vs_cent", nCentBins, CentBins, nPhiBins, PhiBins);
        TH2D * h2_jeteta_vs_cent = new TH2D("h2_jeteta_vs_cent", "h2_jeteta_vs_cent", nCentBins, CentBins, nEtaBins, EtaBins);

        TH2D * h2_rcSubE_vs_cent = new TH2D("h2_rcSubE_vs_cent", "h2_rcSubE_vs_cent", nCentBins, CentBins, nUEBins, UEBins);
        TH2D * h2_rcRawE_vs_cent = new TH2D("h2_rcRawE_vs_cent", "h2_rcRawE_vs_cent", nCentBins, CentBins, nUEBins, UEBins);

        TH2D * h2_jetrawCaloCemcFrac_vs_cent = new TH2D("h2_jetrawCaloCemcFrac_vs_cent", "h2_jetrawCaloCemcFrac_vs_cent", nCentBins, CentBins, nFracBins, FracBins);
        TH2D * h2_jetrawCaloHcalinFrac_vs_cent = new TH2D("h2_jetrawCaloHcalinFrac_vs_cent", "h2_jetrawCaloHcalinFrac_vs_cent", nCentBins, CentBins, nFracBins, FracBins);
        TH2D * h2_jetrawCaloHcaloutFrac_vs_cent = new TH2D("h2_jetrawCaloHcaloutFrac_vs_cent", "h2_jetrawCaloHcaloutFrac_vs_cent", nCentBins, CentBins, nFracBins, FracBins);
        TH2D * h2_jetSubCaloCemcFrac_vs_cent = new TH2D("h2_jetSubCaloCemcFrac_vs_cent", "h2_jetSubCaloCemcFrac_vs_cent", nCentBins, CentBins, nFracBins, FracBins);
        TH2D * h2_jetSubCaloHcalinFrac_vs_cent = new TH2D("h2_jetSubCaloHcalinFrac_vs_cent", "h2_jetSubCaloHcalinFrac_vs_cent", nCentBins, CentBins, nFracBins, FracBins);
        TH2D * h2_jetSubCaloHcaloutFrac_vs_cent = new TH2D("h2_jetSubCaloHcaloutFrac_vs_cent", "h2_jetSubCaloHcaloutFrac_vs_cent", nCentBins, CentBins, nFracBins, FracBins);

        TH1D * h1_zvtx = new TH1D("h1_zvtx", "h1_zvtx", nZVtxBins, ZVtxBins);
        TH1D * h1_cent = new TH1D("h1_cent", "h1_cent", nCentBins, CentBins);
        TH2D * h2_nseedsrawgr7_vs_cent = new TH2D("h2_nseedsrawgr7_vs_cent", "h2_nseedsrawgr7_vs_cent", nCentBins, CentBins, nCountBins, CountBins);
        TH2D * h2_nseedsubgr7_vs_cent = new TH2D("h2_nseedsubgr7_vs_cent", "h2_nseedsubgr7_vs_cent", nCentBins, CentBins, nCountBins, CountBins);

        TH3D * h3_sub1UEcemc_eta_cent = new TH3D("h3_sub1UEcemc_eta_cent", "h3_sub1UEcemc_eta_cent", nCentBins, CentBins, nEtaBins, EtaBins, nUEBins, UEBins);
        TH3D * h3_sub1UEhcalin_eta_cent = new TH3D("h3_sub1UEhcalin_eta_cent", "h3_sub1UEhcalin_eta_cent", nCentBins, CentBins, nEtaBins, EtaBins, nUEBins, UEBins);
        TH3D * h3_sub1UEhcalout_eta_cent = new TH3D("h3_sub1UEhcalout_eta_cent", "h3_sub1UEhcalout_eta_cent", nCentBins, CentBins, nEtaBins, EtaBins, nUEBins, UEBins);
        TH3D * h3_sub2UEcemc_eta_cent = new TH3D("h3_sub2UEcemc_eta_cent", "h3_sub2UEcemc_eta_cent", nCentBins, CentBins, nEtaBins, EtaBins, nUEBins, UEBins);
        TH3D * h3_sub2UEhcalin_eta_cent = new TH3D("h3_sub2UEhcalin_eta_cent", "h3_sub2UEhcalin_eta_cent", nCentBins, CentBins, nEtaBins, EtaBins, nUEBins, UEBins);
        TH3D * h3_sub2UEhcalout_eta_cent = new TH3D("h3_sub2UEhcalout_eta_cent", "h3_sub2UEhcalout_eta_cent", nCentBins, CentBins, nEtaBins, EtaBins, nUEBins, UEBins);

        TH2D * h2_avgCemcEn_raw_vs_cent = new TH2D("h2_avgCemcEn_raw_vs_cent", "h2_avgCemcEn_raw_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_avgHcalinEn_raw_vs_cent = new TH2D("h2_avgHcalinEn_raw_vs_cent", "h2_avgHcalin_raw_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_avgHcaloutEn_raw_vs_cent = new TH2D("h2_avgHcaloutEn_raw_vs_cent", "h2_avgHcalout_raw_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_avgCemcEn_sub_vs_cent = new TH2D("h2_avgCemcEn_sub_vs_cent", "h2_avgCemcEn_sub_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_avgHcalinEn_sub_vs_cent = new TH2D("h2_avgHcalinEn_sub _vs_cent", "h2_avgHcalinEn_sub_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_avgHcaloutEn_sub_vs_cent = new TH2D("h2_avgHcaloutEn_sub_vs_cent", "h2_avgHcaloutEn_sub_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_towerEraw_vs_cent = new TH2D("h2_towerEraw_vs_cent", "h2_towerEraw_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        TH2D * h2_towerEsub_vs_cent = new TH2D("h2_towerEsub_vs_cent", "h2_towerEsub_vs_cent", nCentBins, CentBins, nAvgCaloEnBins, AvgCaloEnBins);
        // create output file -------------------------------------------
        auto fout = TFile::Open(output_file.c_str(), "RECREATE");

        // loop over entries -------------------------------------------
        for (int i = 0; i < nentries; ++i)
         {
            if (i % 10000 == 0) 
            {
                std::cout << "Processing entry " << i << " / " << nentries << "\r" << std::flush;
            }
            t->GetEntry(i);

            // fill histograms -------------------------------------------
            h1_zvtx->Fill(zvrtx);
            h1_cent->Fill(centrality);
            h2_leadJetPt_vs_cent->Fill(centrality, leading_jet_pT);

            h2_rhoM_vs_cent->Fill(centrality, rho_M);
            h2_rhoA_vs_cent->Fill(centrality, rho_A);
            h2_rhoM_cemc_vs_cent->Fill(centrality, rho_M_cemc);
            h2_rhoM_hcalin_vs_cent->Fill(centrality, rho_M_hcalin);
            h2_rhoM_hcalout_vs_cent->Fill(centrality, rho_M_hcalout);
            h2_rhoA_cemc_vs_cent->Fill(centrality, rho_A_cemc);
            h2_rhoA_hcalin_vs_cent->Fill(centrality, rho_A_hcalin);
            h2_rhoA_hcalout_vs_cent->Fill(centrality, rho_A_hcalout);

            h2_rcSubE_vs_cent->Fill(centrality, rc_energy_Sub1);
            h2_rcRawE_vs_cent->Fill(centrality, rc_energy);

            h2_nNegJets_Sub1_vs_cent->Fill(centrality, 1.0*n_negative_jets_Sub1);

            for (int ieta = 0; ieta < ue_Sub1_cemc->size(); ++ieta) 
            {
                h3_sub1UEcemc_eta_cent->Fill(centrality, ue_Sub1_cemc->at(ieta), 1.0*ieta);
                h3_sub1UEhcalin_eta_cent->Fill(centrality, ue_Sub1_hcalin->at(ieta), 1.0*ieta);
                h3_sub1UEhcalout_eta_cent->Fill(centrality, ue_Sub1_hcalout->at(ieta), 1.0*ieta);
                h3_sub2UEcemc_eta_cent->Fill(centrality, ue_Sub2_cemc->at(ieta), 1.0*ieta);
                h3_sub2UEhcalin_eta_cent->Fill(centrality, ue_Sub2_hcalin->at(ieta), 1.0*ieta);
                h3_sub2UEhcalout_eta_cent->Fill(centrality, ue_Sub2_hcalout->at(ieta), 1.0*ieta);

                h2_ueSub1_cemc_vs_cent->Fill(centrality, ue_Sub1_cemc->at(ieta));
                h2_ueSub1_hcalin_vs_cent->Fill(centrality, ue_Sub1_hcalin->at(ieta));
                h2_ueSub1_hcalout_vs_cent->Fill(centrality, ue_Sub1_hcalout->at(ieta));
                h2_ueSub2_cemc_vs_cent->Fill(centrality, ue_Sub2_cemc->at(ieta));
                h2_ueSub2_hcalin_vs_cent->Fill(centrality, ue_Sub2_hcalin->at(ieta));
                h2_ueSub2_hcalout_vs_cent->Fill(centrality, ue_Sub2_hcalout->at(ieta));
            }

            int n_seeds_raw_gr7 = 0;
            int n_seeds_sub_gr7 = 0;
            int n_jets_sub1_gr5 = 0;
            bool has_lead_jet_gr25 = (leading_jet_pT >= 25.0);

            //  loop sub1 jets
            for (int ij = 0; ij < jet_pT_Sub1->size(); ++ij) 
            {
                float jpt = jet_pT_Sub1->at(ij);
                float jeta = jet_eta_Sub1->at(ij);
                float jphi = jet_phi_Sub1->at(ij);
                float jen = jet_energy_Sub1->at(ij);
                float jen_cemc = jet_energy_cemc_Sub1->at(ij);
                float jen_hcalin = jet_energy_hcalin_Sub1->at(ij);
                float jen_hcalout = jet_energy_hcalout_Sub1->at(ij);
                float jsubpt = jet_subbed_pT_Sub1->at(ij);
                int raw_index = matched_raw_index->at(ij);
                if(jpt > 5.0) 
                {
                    n_jets_sub1_gr5++;
                }
                h2_jetPt_sub1_vs_cent->Fill(centrality, jpt);
                h2_jetEn_vs_cent->Fill(centrality, jen);
                h2_jetphi_vs_cent->Fill(centrality, jphi);
                h2_jeteta_vs_cent->Fill(centrality, jeta);
                if (jen != 0)
                {
                    h2_jetSubCaloCemcFrac_vs_cent->Fill(centrality, jen_cemc / jen);
                    h2_jetSubCaloHcalinFrac_vs_cent->Fill(centrality, jen_hcalin / jen);
                    h2_jetSubCaloHcaloutFrac_vs_cent->Fill(centrality, jen_hcalout / jen);
                }
                if (raw_index >= 0) 
                {
                    h2_jetPt_UE_vs_cent->Fill(centrality, jsubpt );
                }
            } // end loop sub1 jets

            if (has_lead_jet_gr25) 
            {
                h2_njets_Ptgr5_wleadPtgr25_vs_cent->Fill(centrality, 1.0*n_jets_sub1_gr5);
            }
            
            
            // loop raw jets
            for (int ij = 0; ij < jet_pT->size(); ++ij) 
            {
                float jpt = jet_pT->at(ij);
                float jeta = jet_eta->at(ij);
                float jphi = jet_phi->at(ij);
                float jen = jet_energy->at(ij);     
                float jen_cemc = jet_energy_cemc->at(ij);
                float jen_hcalin = jet_energy_hcalin->at(ij);
                float jen_hcalout = jet_energy_hcalout->at(ij);
                h2_jetPt_raw_vs_cent->Fill(centrality, jpt);
                if (jen != 0)
                {       
                    h2_jetrawCaloCemcFrac_vs_cent->Fill(centrality, jen_cemc / jen);
                    h2_jetrawCaloHcalinFrac_vs_cent->Fill(centrality, jen_hcalin / jen);
                    h2_jetrawCaloHcaloutFrac_vs_cent->Fill(centrality, jen_hcalout / jen);
                }
            } // end loop raw jets

            // loop negative sub1 jets
            for (int ij = 0; ij < negative_jet_pT_Sub1->size(); ++ij) 
            {
               
                float jen = negative_jet_energy_Sub1->at(ij);
                h2_jetEn_vs_cent ->Fill(centrality, jen);
            } // end loop negative sub1 jets

            // loop raw seeds
            for (int isd = 0; isd < nseeds_raw; ++isd) 
            {
                h3_seed_raw_eta_phi_vs_cent->Fill(centrality, seed_eta_raw->at(isd), seed_phi_raw->at(isd));
                if (seed_pT_raw->at(isd) > 7.0)
                {
                    n_seeds_raw_gr7++;
                }
            } // end loop raw seeds
            h2_nseedsrawgr7_vs_cent->Fill(centrality, 1.0*n_seeds_raw_gr7);
            
            // loop sub seeds
            for (int isd = 0; isd < nseeds_sub; ++isd) 
            {
                h3_seed_sub_eta_phi_vs_cent->Fill(centrality, seed_eta_sub->at(isd), seed_phi_sub->at(isd));
                if (seed_pT_sub->at(isd) > 7.0)
                {
                    n_seeds_sub_gr7++;
                }
            } // end loop sub seeds
            h2_nseedsubgr7_vs_cent->Fill(centrality, 1.0*n_seeds_sub_gr7);

            h2_avgCemcEn_raw_vs_cent->Fill(centrality, avg_seed_energy_cemc_raw);
            h2_avgHcalinEn_raw_vs_cent->Fill(centrality, avg_seed_energy_hcalin_raw);
            h2_avgHcaloutEn_raw_vs_cent->Fill(centrality, avg_seed_energy_hcalout_raw);
            h2_avgCemcEn_sub_vs_cent->Fill(centrality, avg_seed_energy_cemc_sub);
            h2_avgHcalinEn_sub_vs_cent->Fill(centrality, avg_seed_energy_hcalin_sub);
            h2_avgHcaloutEn_sub_vs_cent->Fill(centrality, avg_seed_energy_hcalout_sub);
            for (int it = 0; it < raw_tower_energies->size(); ++it) 
            {
                h2_towerEraw_vs_cent->Fill(centrality, raw_tower_energies->at(it));
            }
            for (int it = 0; it < sub_tower_energies->size(); ++it) 
            {
                h2_towerEsub_vs_cent->Fill(centrality, sub_tower_energies->at(it));
            }   
        }
        std::cout << std::endl << "Finished looping over entries." << std::endl;
        // write histograms -------------------------------------------
        std::vector<TH1*> hists1d = {
            h1_zvtx,
            h1_cent
        };
        std::vector<TH2*> hists2d = {
            h2_jetPt_UE_vs_cent,
            h2_jetPt_raw_vs_cent,
            h2_jetPt_sub1_vs_cent,
            h2_jetEn_vs_cent,   
            h2_leadJetPt_vs_cent,
            h2_nNegJets_Sub1_vs_cent,
            h2_njets_Ptgr5_wleadPtgr25_vs_cent,
            h2_rhoM_vs_cent,
            h2_rhoA_vs_cent,
            h2_rhoM_cemc_vs_cent,
            h2_rhoM_hcalin_vs_cent,
            h2_rhoM_hcalout_vs_cent,
            h2_rhoA_cemc_vs_cent,   
            h2_rhoA_hcalin_vs_cent,
            h2_rhoA_hcalout_vs_cent,        
            h2_jetphi_vs_cent,
            h2_jeteta_vs_cent,
            h2_rcSubE_vs_cent,
            h2_rcRawE_vs_cent,
            h2_jetrawCaloCemcFrac_vs_cent,
            h2_jetrawCaloHcalinFrac_vs_cent,
            h2_jetrawCaloHcaloutFrac_vs_cent,
            h2_jetSubCaloCemcFrac_vs_cent,
            h2_jetSubCaloHcalinFrac_vs_cent,    
            h2_jetSubCaloHcaloutFrac_vs_cent,
            h2_nseedsrawgr7_vs_cent,
            h2_nseedsubgr7_vs_cent,
            h2_avgCemcEn_raw_vs_cent,
            h2_avgHcalinEn_raw_vs_cent,
            h2_avgHcaloutEn_raw_vs_cent,
            h2_avgCemcEn_sub_vs_cent,
            h2_avgHcalinEn_sub_vs_cent,
            h2_avgHcaloutEn_sub_vs_cent,
            h2_towerEraw_vs_cent,
            h2_towerEsub_vs_cent,
            h2_ueSub1_cemc_vs_cent,
            h2_ueSub1_hcalin_vs_cent,
            h2_ueSub1_hcalout_vs_cent,
            h2_ueSub2_cemc_vs_cent,
            h2_ueSub2_hcalin_vs_cent,
            h2_ueSub2_hcalout_vs_cent
        };
        std::vector<TH3*> hists3d = {
            h3_seed_raw_eta_phi_vs_cent,
            h3_seed_sub_eta_phi_vs_cent,    
            h3_sub1UEcemc_eta_cent,
            h3_sub1UEhcalin_eta_cent,   
            h3_sub1UEhcalout_eta_cent,
            h3_sub2UEcemc_eta_cent,
            h3_sub2UEhcalin_eta_cent,
            h3_sub2UEhcalout_eta_cent
        };
        for (auto h : hists1d) {
            h->Write();
        }
        for (auto h : hists2d) {
            h->Write();
        }
        for (auto h : hists3d) {
            h->Write();
        }
        fout->Close();

        std::cout << "Output written to " << output_file << std::endl;

        fin->Close();


        return 0;
}