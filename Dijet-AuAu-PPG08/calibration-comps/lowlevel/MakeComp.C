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

std::vector<TH1D*> getXSlices2D(TH2D * h2)
{   
    if (!h2) {
        std::cerr << "Error: Null histogram pointer passed to getXSlices." << std::endl;
        return {};
    }
    std::vector<TH1D*> slices {};
    int nxbins = h2->GetNbinsX();
    for (int ix = 1; ix <= nxbins; ++ix)
    {
        h2->GetXaxis()->SetRange(ix, ix);
        auto hslice = (TH1D*)h2->ProjectionY(Form("%s_cent%d", h2->GetName(), ix-1));
        if ( hslice ) {
            slices.push_back(hslice);
        }
    }
    return slices;

}
TH1D * getProfX(TH2D * h2)
{
    if (!h2) {
        std::cerr << "Error: Null histogram pointer passed to getProjX." << std::endl;
        return nullptr;
    }
    auto hprof = (TH1D*)h2->ProfileX(Form("%s_profX", h2->GetName()), 0, -1, "s");
    return hprof;
}

std::vector<TH2D*> getCentSlices3D(TH3D * h3)
{   
    if (!h3) {
        std::cerr << "Error: Null histogram pointer passed to getCentSlices3D." << std::endl;
        return {};
    }
    std::vector<TH2D*> slices {};
    int ncentbins = h3->GetNbinsX();
    for (int icent = 1; icent <= ncentbins; ++icent)
    {
        h3->GetXaxis()->SetRange(icent, icent);
        auto hslice = (TH2D*)h3->Project3D("yz")->Clone(Form("%s_cent%d", h3->GetName(), icent-1));
        if ( hslice ) {
            hslice->GetXaxis()->SetTitle("#eta");
            hslice->GetYaxis()->SetTitle("#phi");
            slices.push_back(hslice);
        }
    }
    return slices;

}

int MakeComp(
    const std::string & input_file_new = "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/lowlevel/histfiles/new/2024.root",
    const std::string & input_file_old = "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/lowlevel/histfiles/old/2024.root",
    const std::string & output_dir = "comps/"
)
{
    gSystem->Exec(Form("mkdir -p %s", output_dir.c_str()));

    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);
    gErrorIgnoreLevel = kWarning;

    std::cout << "MakeHists: Starting with input file: " << input_file_new << std::endl;
    auto fin_new = TFile::Open(input_file_new.c_str(), "READ");
    if (!fin_new || !fin_new->IsOpen()) {
        std::cerr << "Error: Could not open input file: " << input_file_new << std::endl;
        exit(-1);
    }
    std::cout << "MakeHists: Starting with input file: " << input_file_old << std::endl;
    auto fin_old = TFile::Open(input_file_old.c_str(), "READ");
    if (!fin_old || !fin_old->IsOpen()) {
        std::cerr << "Error: Could not open input file: " << input_file_old << std::endl;
        exit(-1);
    }

    // get all histograms from new file
    auto h2_jetPt_UE_vs_cent_new = (TH2D*)fin_new->Get("h2_jetPt_UE_vs_cent");
    auto h2_jetPt_raw_vs_cent_new = (TH2D*)fin_new->Get("h2_jetPt_raw_vs_cent");
    auto h2_jetPt_sub1_vs_cent_new = (TH2D*)fin_new->Get("h2_jetPt_sub1_vs_cent");
    auto h2_jetEn_vs_cent_new = (TH2D*)fin_new->Get("h2_jetEn_vs_cent");

    auto h2_leadJetPt_vs_cent_new = (TH2D*)fin_new->Get("h2_leadJetPt_vs_cent");
    auto h2_nNegJets_Sub1_vs_cent_new = (TH2D*)fin_new->Get("h2_nNegJets_Sub1_vs_cent");
    auto h2_njets_Ptgr5_wleadPtgr25_vs_cent_new = (TH2D*)fin_new->Get("h2_njets_Ptgr5_wleadPtgr25_vs_cent");

    auto h2_rhoM_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoM_vs_cent");
    auto h2_rhoA_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoA_vs_cent");
    auto h2_rhoM_cemc_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoM_cemc_vs_cent");
    auto h2_rhoM_hcalin_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoM_hcalin_vs_cent");
    auto h2_rhoM_hcalout_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoM_hcalout_vs_cent");
    auto h2_rhoA_cemc_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoA_cemc_vs_cent");
    auto h2_rhoA_hcalin_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoA_hcalin_vs_cent");
    auto h2_rhoA_hcalout_vs_cent_new = (TH2D*)fin_new->Get("h2_rhoA_hcalout_vs_cent");
    auto h2_ueSub1_cemc_vs_cent_new = (TH2D*)fin_new->Get("h2_ueSub1_cemc_vs_cent");
    auto h2_ueSub1_hcalin_vs_cent_new = (TH2D*)fin_new->Get("h2_ueSub1_hcalin_vs_cent");
    auto h2_ueSub1_hcalout_vs_cent_new = (TH2D*)fin_new->Get("h2_ueSub1_hcalout_vs_cent");
    auto h2_ueSub2_cemc_vs_cent_new = (TH2D*)fin_new->Get("h2_ueSub2_cemc_vs_cent");
    auto h2_ueSub2_hcalin_vs_cent_new = (TH2D*)fin_new->Get("h2_ueSub2_hcalin_vs_cent");
    auto h2_ueSub2_hcalout_vs_cent_new = (TH2D*)fin_new->Get("h2_ueSub2_hcalout_vs_cent");

    auto h3_seed_raw_eta_phi_vs_cent_new = (TH3D*)fin_new->Get("h3_seed_raw_eta_phi_vs_cent");
    auto h3_seed_sub_eta_phi_vs_cent_new = (TH3D*)fin_new->Get("h3_seed_sub_eta_phi_vs_cent");
    auto h2_jetphi_vs_cent_new = (TH2D*)fin_new->Get("h2_jetphi_vs_cent");
    auto h2_jeteta_vs_cent_new = (TH2D*)fin_new->Get("h2_jeteta_vs_cent");

    auto h2_rcSubE_vs_cent_new = (TH2D*)fin_new->Get("h2_rcSubE_vs_cent");
    auto h2_rcRawE_vs_cent_new = (TH2D*)fin_new->Get("h2_rcRawE_vs_cent");
    
    auto h2_jetrawCaloCemcFrac_vs_cent_new = (TH2D*)fin_new->Get("h2_jetrawCaloCemcFrac_vs_cent");
    auto h2_jetrawCaloHcalinFrac_vs_cent_new = (TH2D*)fin_new->Get("h2_jetrawCaloHcalinFrac_vs_cent");
    auto h2_jetrawCaloHcaloutFrac_vs_cent_new = (TH2D*)fin_new->Get("h2_jetrawCaloHcaloutFrac_vs_cent");
    auto h2_jetSubCaloCemcFrac_vs_cent_new = (TH2D*)fin_new->Get("h2_jetSubCaloCemcFrac_vs_cent");
    auto h2_jetSubCaloHcalinFrac_vs_cent_new = (TH2D*)fin_new->Get("h2_jetSubCaloHcalinFrac_vs_cent");
    auto h2_jetSubCaloHcaloutFrac_vs_cent_new = (TH2D*)fin_new->Get("h2_jetSubCaloHcaloutFrac_vs_cent");

    auto h1_zvtx_new = (TH1D*)fin_new->Get("h1_zvtx");
    auto h1_cent_new = (TH1D*)fin_new->Get("h1_cent");

    auto h2_nseedsrawgr7_vs_cent_new = (TH2D*)fin_new->Get("h2_nseedsrawgr7_vs_cent");
    auto h2_nseedsubgr7_vs_cent_new = (TH2D*)fin_new->Get("h2_nseedsubgr7_vs_cent");
    
    auto h3_sub1UEcemc_eta_cent_new = (TH3D*)fin_new->Get("h3_sub1UEcemc_eta_cent");
    auto h3_sub1UEhcalin_eta_cent_new = (TH3D*)fin_new->Get("h3_sub1UEhcalin_eta_cent");
    auto h3_sub1UEhcalout_eta_cent_new = (TH3D*)fin_new->Get("h3_sub1UEhcalout_eta_cent");
    auto h3_sub2UEcemc_eta_cent_new = (TH3D*)fin_new->Get("h3_sub2UEcemc_eta_cent");
    auto h3_sub2UEhcalin_eta_cent_new = (TH3D*)fin_new->Get("h3_sub2UEhcalin_eta_cent");
    auto h3_sub2UEhcalout_eta_cent_new = (TH3D*)fin_new->Get("h3_sub2UEhcalout_eta_cent");  

    auto h2_avgCemcEn_raw_vs_cent_new = (TH2D*)fin_new->Get("h2_avgCemcEn_raw_vs_cent");
    auto h2_avgHcalinEn_raw_vs_cent_new = (TH2D*)fin_new->Get("h2_avgHcalinEn_raw_vs_cent");
    auto h2_avgHcaloutEn_raw_vs_cent_new = (TH2D*)fin_new->Get("h2_avgHcaloutEn_raw_vs_cent");
    auto h2_avgCemcEn_sub_vs_cent_new = (TH2D*)fin_new->Get("h2_avgCemcEn_sub_vs_cent");
    auto h2_avgHcalinEn_sub_vs_cent_new = (TH2D*)fin_new->Get("h2_avgHcalinEn_sub_vs_cent");
    auto h2_avgHcaloutEn_sub_vs_cent_new = (TH2D*)fin_new->Get("h2_avgHcaloutEn_sub_vs_cent");

    auto h2_towerEraw_vs_cent_new = (TH2D*)fin_new->Get("h2_towerEraw_vs_cent");
    auto h2_towerEsub_vs_cent_new = (TH2D*)fin_new->Get("h2_towerEsub_vs_cent");

    // change names to indicate new
    h2_jetPt_UE_vs_cent_new->SetName("h2_jetPt_UE_vs_cent_new");
    h2_jetPt_raw_vs_cent_new->SetName("h2_jetPt_raw_vs_cent_new");
    h2_jetPt_sub1_vs_cent_new->SetName("h2_jetPt_sub1_vs_cent_new");
    h2_jetEn_vs_cent_new->SetName("h2_jetEn_vs_cent_new");
    h2_leadJetPt_vs_cent_new->SetName("h2_leadJetPt_vs_cent_new");
    h2_nNegJets_Sub1_vs_cent_new->SetName("h2_nNegJets_Sub1_vs_cent_new");
    h2_njets_Ptgr5_wleadPtgr25_vs_cent_new->SetName("h2_njets_Ptgr5_wleadPtgr25_vs_cent_new");
    h2_rhoM_vs_cent_new->SetName("h2_rhoM_vs_cent_new");
    h2_rhoA_vs_cent_new->SetName("h2_rhoA_vs_cent_new");
    h2_rhoM_cemc_vs_cent_new->SetName("h2_rhoM_cemc_vs_cent_new");
    h2_rhoM_hcalin_vs_cent_new->SetName("h2_rhoM_hcalin_vs_cent_new");
    h2_rhoM_hcalout_vs_cent_new->SetName("h2_rhoM_hcalout_vs_cent_new");
    h2_rhoA_cemc_vs_cent_new->SetName("h2_rhoA_cemc_vs_cent_new");
    h2_rhoA_hcalin_vs_cent_new->SetName("h2_rhoA_hcalin_vs_cent_new");
    h2_rhoA_hcalout_vs_cent_new->SetName("h2_rhoA_hcalout_vs_cent_new");
    h2_ueSub1_cemc_vs_cent_new->SetName("h2_ueSub1_cemc_vs_cent_new");
    h2_ueSub1_hcalin_vs_cent_new->SetName("h2_ueSub1_hcalin_vs_cent_new");
    h2_ueSub1_hcalout_vs_cent_new->SetName("h2_ueSub1_hcalout_vs_cent_new");
    h2_ueSub2_cemc_vs_cent_new->SetName("h2_ueSub2_cemc_vs_cent_new");
    h2_ueSub2_hcalin_vs_cent_new->SetName("h2_ueSub2_hcalin_vs_cent_new");
    h2_ueSub2_hcalout_vs_cent_new->SetName("h2_ueSub2_hcalout_vs_cent_new");
    h3_seed_raw_eta_phi_vs_cent_new->SetName("h3_seed_raw_eta_phi_vs_cent_new");
    h3_seed_sub_eta_phi_vs_cent_new->SetName("h3_seed_sub_eta_phi_vs_cent_new");
    h2_jetphi_vs_cent_new->SetName("h2_jetphi_vs_cent_new");
    h2_jeteta_vs_cent_new->SetName("h2_jeteta_vs_cent_new");
    h2_rcSubE_vs_cent_new->SetName("h2_rcSubE_vs_cent_new");
    h2_rcRawE_vs_cent_new->SetName("h2_rcRawE_vs_cent_new");
    h2_jetrawCaloCemcFrac_vs_cent_new->SetName("h2_jetrawCaloCemcFrac_vs_cent_new");
    h2_jetrawCaloHcalinFrac_vs_cent_new->SetName("h2_jetrawCaloHcalinFrac_vs_cent_new");
    h2_jetrawCaloHcaloutFrac_vs_cent_new->SetName("h2_jetrawCaloHcaloutFrac_vs_cent_new");
    h2_jetSubCaloCemcFrac_vs_cent_new->SetName("h2_jetSubCaloCemcFrac_vs_cent_new");
    h2_jetSubCaloHcalinFrac_vs_cent_new->SetName("h2_jetSubCaloHcalinFrac_vs_cent_new");
    h2_jetSubCaloHcaloutFrac_vs_cent_new->SetName("h2_jetSubCaloHcaloutFrac_vs_cent_new");
    h1_zvtx_new->SetName("h1_zvtx_new");
    h1_cent_new->SetName("h1_cent_new");
    h2_nseedsrawgr7_vs_cent_new->SetName("h2_nseedsrawgr7_vs_cent_new");
    h2_nseedsubgr7_vs_cent_new->SetName("h2_nseedsubgr7_vs_cent_new");
    h3_sub1UEcemc_eta_cent_new->SetName("h3_sub1UEcemc_eta_cent_new");
    h3_sub1UEhcalin_eta_cent_new->SetName("h3_sub1UEhcalin_eta_cent_new");
    h3_sub1UEhcalout_eta_cent_new->SetName("h3_sub1UEhcalout_eta_cent_new");
    h3_sub2UEcemc_eta_cent_new->SetName("h3_sub2UEcemc_eta_cent_new");
    h3_sub2UEhcalin_eta_cent_new->SetName("h3_sub2UEhcalin_eta_cent_new");
    h3_sub2UEhcalout_eta_cent_new->SetName("h3_sub2UEhcalout_eta_cent_new");
    h2_avgCemcEn_raw_vs_cent_new->SetName("h2_avgCemcEn_raw_vs_cent_new");
    h2_avgHcalinEn_raw_vs_cent_new->SetName("h2_avgHcalinEn_raw_vs_cent_new");
    h2_avgHcaloutEn_raw_vs_cent_new->SetName("h2_avgHcaloutEn_raw_vs_cent_new");
    h2_avgCemcEn_sub_vs_cent_new->SetName("h2_avgCemcEn_sub_vs_cent_new");
    // h2_avgHcalinEn_sub_vs_cent_new->SetName("h2_avgHcalinEn_sub_vs_cent_new");
    h2_avgHcaloutEn_sub_vs_cent_new->SetName("h2_avgHcaloutEn_sub_vs_cent_new");
    h2_towerEraw_vs_cent_new->SetName("h2_towerEraw_vs_cent_new");
    h2_towerEsub_vs_cent_new->SetName("h2_towerEsub_vs_cent_new");


    // get all histograms from new file
    auto h2_jetPt_UE_vs_cent_old = (TH2D*)fin_old->Get("h2_jetPt_UE_vs_cent");
    auto h2_jetPt_raw_vs_cent_old = (TH2D*)fin_old->Get("h2_jetPt_raw_vs_cent");
    auto h2_jetPt_sub1_vs_cent_old = (TH2D*)fin_old->Get("h2_jetPt_sub1_vs_cent");
    auto h2_jetEn_vs_cent_old = (TH2D*)fin_old->Get("h2_jetEn_vs_cent");

    auto h2_leadJetPt_vs_cent_old = (TH2D*)fin_old->Get("h2_leadJetPt_vs_cent");
    auto h2_nNegJets_Sub1_vs_cent_old = (TH2D*)fin_old->Get("h2_nNegJets_Sub1_vs_cent");
    auto h2_njets_Ptgr5_wleadPtgr25_vs_cent_old = (TH2D*)fin_old->Get("h2_njets_Ptgr5_wleadPtgr25_vs_cent");

    auto h2_rhoM_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoM_vs_cent");
    auto h2_rhoA_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoA_vs_cent");
    auto h2_rhoM_cemc_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoM_cemc_vs_cent");
    auto h2_rhoM_hcalin_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoM_hcalin_vs_cent");
    auto h2_rhoM_hcalout_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoM_hcalout_vs_cent");
    auto h2_rhoA_cemc_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoA_cemc_vs_cent");
    auto h2_rhoA_hcalin_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoA_hcalin_vs_cent");
    auto h2_rhoA_hcalout_vs_cent_old = (TH2D*)fin_old->Get("h2_rhoA_hcalout_vs_cent");
    auto h2_ueSub1_cemc_vs_cent_old = (TH2D*)fin_old->Get("h2_ueSub1_cemc_vs_cent");
    auto h2_ueSub1_hcalin_vs_cent_old = (TH2D*)fin_old->Get("h2_ueSub1_hcalin_vs_cent");
    auto h2_ueSub1_hcalout_vs_cent_old = (TH2D*)fin_old->Get("h2_ueSub1_hcalout_vs_cent");
    auto h2_ueSub2_cemc_vs_cent_old = (TH2D*)fin_old->Get("h2_ueSub2_cemc_vs_cent");
    auto h2_ueSub2_hcalin_vs_cent_old = (TH2D*)fin_old->Get("h2_ueSub2_hcalin_vs_cent");
    auto h2_ueSub2_hcalout_vs_cent_old = (TH2D*)fin_old->Get("h2_ueSub2_hcalout_vs_cent");

    auto h3_seed_raw_eta_phi_vs_cent_old = (TH3D*)fin_old->Get("h3_seed_raw_eta_phi_vs_cent");
    auto h3_seed_sub_eta_phi_vs_cent_old = (TH3D*)fin_old->Get("h3_seed_sub_eta_phi_vs_cent");
    auto h2_jetphi_vs_cent_old = (TH2D*)fin_old->Get("h2_jetphi_vs_cent");
    auto h2_jeteta_vs_cent_old = (TH2D*)fin_old->Get("h2_jeteta_vs_cent");

    auto h2_rcSubE_vs_cent_old = (TH2D*)fin_old->Get("h2_rcSubE_vs_cent");
    auto h2_rcRawE_vs_cent_old = (TH2D*)fin_old->Get("h2_rcRawE_vs_cent");
    
    auto h2_jetrawCaloCemcFrac_vs_cent_old = (TH2D*)fin_old->Get("h2_jetrawCaloCemcFrac_vs_cent");
    auto h2_jetrawCaloHcalinFrac_vs_cent_old = (TH2D*)fin_old->Get("h2_jetrawCaloHcalinFrac_vs_cent");
    auto h2_jetrawCaloHcaloutFrac_vs_cent_old = (TH2D*)fin_old->Get("h2_jetrawCaloHcaloutFrac_vs_cent");
    auto h2_jetSubCaloCemcFrac_vs_cent_old = (TH2D*)fin_old->Get("h2_jetSubCaloCemcFrac_vs_cent");
    auto h2_jetSubCaloHcalinFrac_vs_cent_old = (TH2D*)fin_old->Get("h2_jetSubCaloHcalinFrac_vs_cent");
    auto h2_jetSubCaloHcaloutFrac_vs_cent_old = (TH2D*)fin_old->Get("h2_jetSubCaloHcaloutFrac_vs_cent");

    auto h1_zvtx_old = (TH1D*)fin_old->Get("h1_zvtx");
    auto h1_cent_old = (TH1D*)fin_old->Get("h1_cent");

    auto h2_nseedsrawgr7_vs_cent_old = (TH2D*)fin_old->Get("h2_nseedsrawgr7_vs_cent");
    auto h2_nseedsubgr7_vs_cent_old = (TH2D*)fin_old->Get("h2_nseedsubgr7_vs_cent");
    
    auto h3_sub1UEcemc_eta_cent_old = (TH3D*)fin_old->Get("h3_sub1UEcemc_eta_cent");
    auto h3_sub1UEhcalin_eta_cent_old = (TH3D*)fin_old->Get("h3_sub1UEhcalin_eta_cent");
    auto h3_sub1UEhcalout_eta_cent_old = (TH3D*)fin_old->Get("h3_sub1UEhcalout_eta_cent");
    auto h3_sub2UEcemc_eta_cent_old = (TH3D*)fin_old->Get("h3_sub2UEcemc_eta_cent");
    auto h3_sub2UEhcalin_eta_cent_old = (TH3D*)fin_old->Get("h3_sub2UEhcalin_eta_cent");
    auto h3_sub2UEhcalout_eta_cent_old = (TH3D*)fin_old->Get("h3_sub2UEhcalout_eta_cent");  

    auto h2_avgCemcEn_raw_vs_cent_old = (TH2D*)fin_old->Get("h2_avgCemcEn_raw_vs_cent");
    auto h2_avgHcalinEn_raw_vs_cent_old = (TH2D*)fin_old->Get("h2_avgHcalinEn_raw_vs_cent");
    auto h2_avgHcaloutEn_raw_vs_cent_old = (TH2D*)fin_old->Get("h2_avgHcaloutEn_raw_vs_cent");
    auto h2_avgCemcEn_sub_vs_cent_old = (TH2D*)fin_old->Get("h2_avgCemcEn_sub_vs_cent");
    auto h2_avgHcalinEn_sub_vs_cent_old = (TH2D*)fin_old->Get("h2_avgHcalinEn_sub_vs_cent");
    auto h2_avgHcaloutEn_sub_vs_cent_old = (TH2D*)fin_old->Get("h2_avgHcaloutEn_sub_vs_cent");

    auto h2_towerEraw_vs_cent_old = (TH2D*)fin_old->Get("h2_towerEraw_vs_cent");
    auto h2_towerEsub_vs_cent_old = (TH2D*)fin_old->Get("h2_towerEsub_vs_cent");

    std::cout << "Finished getting histograms from files." << std::endl;

    TCanvas * c;
    TLatex * tex;
    TLegend * leg;
    const std::vector<std::string> cent_labels = {"0-10%", "10-30%", "30-50%", "50-90%"};
    const std::string oldlabel = "Old Calib.";
    const std::string newlabel = "New Calib.";
    const std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
    const std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";

    std::vector< std::pair<TH2D * , TH2D *> > h2_pairs = {
        {h2_jetPt_UE_vs_cent_new, h2_jetPt_UE_vs_cent_old},
        {h2_jetPt_raw_vs_cent_new, h2_jetPt_raw_vs_cent_old},
        {h2_jetPt_sub1_vs_cent_new, h2_jetPt_sub1_vs_cent_old},
        {h2_jetEn_vs_cent_new, h2_jetEn_vs_cent_old},
        {h2_leadJetPt_vs_cent_new, h2_leadJetPt_vs_cent_old},
        {h2_towerEraw_vs_cent_new, h2_towerEraw_vs_cent_old},
        {h2_towerEsub_vs_cent_new, h2_towerEsub_vs_cent_old}
    };
    std::vector< std::string > xlabs = {
        "p_{T}^{raw} - p_{T}^{Sub} [GeV]",
        "p_{T}^{raw} [GeV]",
        "p_{T}^{sub} [GeV]",
        "E [GeV]",
        "p_{T,1} [GeV]",
        "E_{tower}^{raw} [GeV]",
        "E_{tower}^{sub} [GeV]"
    };
    std::vector<std::string> outnames = {
        "jetpT_UE",
        "jetpT_raw",
        "jetpT_sub1",
        "jetE",
        "leadJetpT",
        "towerE_raw",
        "towerE_sub"
    };
    std::vector<bool> normalize = {
        true,
        true,
        true,
        true,
        true,
        true,
        true
    };
    if (outnames.size() != xlabs.size() || outnames.size() != h2_pairs.size() ) 
    {
        std::cerr << "Error: Mismatched sizes in overlay vector attempting to make overlay plots." << std::endl;
        return 1;
    }
    std::cout << "Starting overlay plots..." << std::endl;
    for ( size_t i=0; i< h2_pairs.size(); ++i ) 
    {
        if (!h2_pairs[i].first ){
            std::cerr << "Warning: Null histogram pointer found for pair index " << i << std::endl;
            continue;
        }
        if (!h2_pairs[i].second ){
            std::cerr << "Warning: Null histogram pointer found for pair index " << i << std::endl;
            continue;
        }
        auto h1_olds = getXSlices2D(h2_pairs[i].second);
        auto h1_news = getXSlices2D(h2_pairs[i].first);

        for ( size_t j=0; j<h1_olds.size() && j< h1_news.size(); ++j )
        {
            c = new TCanvas(Form("c_%s_cent%d", h2_pairs[i].first->GetName(), (int)j), "", 1400,1200);
            c->cd();
            gPad->SetLeftMargin(0.15);
            gPad->SetBottomMargin(0.15);
            gPad->SetTopMargin(0.05);
            gPad->SetRightMargin(0.05);
            gPad->SetLogy();

            leg = new TLegend(0.6, 0.8, 0.8, 0.9);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);

            tex = new TLatex();
            tex->SetNDC();
            tex->SetTextFont(42);
            tex->SetTextSize(0.04);

            // h1_news[j]->Scale(1.0 / h1_news[j]->Integral(), "width");
            // h1_olds[j]->Scale(1.0 / h1_olds[j]->Integral(), "width");
            if (normalize[i])
            {
                if (h1_news[j]->Integral() != 0) h1_news[j]->Scale(1.0 / h1_news[j]->Integral(), "width");
                if (h1_olds[j]->Integral() != 0) h1_olds[j]->Scale(1.0 / h1_olds[j]->Integral(), "width");
            }
            float maxy = std::max(h1_news[j]->GetMaximum(), h1_olds[j]->GetMaximum());
            h1_olds[j]->GetYaxis()->SetRangeUser(1e-5, 100*maxy);


            h1_olds[j]->SetLineColor(COLORS[0]);
            h1_olds[j]->SetMarkerColor(COLORS[0]);
            h1_olds[j]->SetMarkerStyle(MARKERS[0]);
            h1_olds[j]->SetMarkerSize(MARKER_SIZE);
            h1_olds[j]->SetLineWidth(LINE_WIDTH);
            h1_olds[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_olds[j]->GetYaxis()->SetTitle("Counts");
            h1_olds[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_olds[j]->Draw("PE");

            h1_news[j]->SetLineColor(COLORS[1]);
            h1_news[j]->SetMarkerColor(COLORS[1]);
            h1_news[j]->SetMarkerStyle(MARKERS[1]);
            h1_news[j]->SetMarkerSize(MARKER_SIZE);
            h1_news[j]->SetLineWidth(LINE_WIDTH);
            h1_news[j]->Draw("PE SAME");
            leg->AddEntry(h1_olds[j], oldlabel.c_str(), "lp");
            leg->AddEntry(h1_news[j], newlabel.c_str(), "lp");
            leg->Draw("SAME");
           
            tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
            tex->DrawLatex(0.2, 0.83, DataType_Tag.c_str());
            tex->DrawLatex(0.2, 0.78, cent_labels[j].c_str());
            float mean_old = h1_olds[j]->GetMean();
            float mean_new = h1_news[j]->GetMean();
            float mean_ratio = (mean_old != 0) ? (mean_new / mean_old) : 0;
            tex->DrawLatex(0.2, 0.73, Form("#mu_{new}/#mu_{old} = %.3f", mean_ratio));

            std::string outname = Form("%s/%s_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
            c->SaveAs(outname.c_str());
            delete c;
            delete leg;
            delete tex;
        }

        auto h1_olds_denom = getXSlices2D(h2_pairs[i].second);
        auto h1_news_denom = getXSlices2D(h2_pairs[i].first);
        // make ratio plot
        for ( size_t j=0; j<h1_olds_denom.size() && j< h1_news_denom.size(); ++j )
        {
            c = new TCanvas(Form("c_ratio_%s_cent%d", h2_pairs[i].first->GetName(), (int)j), "", 1400,1200);
            c->cd();
            gPad->SetLeftMargin(0.15);
            gPad->SetBottomMargin(0.15);
            gPad->SetTopMargin(0.05);
            gPad->SetRightMargin(0.05);
            // gPad->SetLogy();

            leg = new TLegend(0.6, 0.8, 0.8, 0.9);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);

            tex = new TLatex();
            tex->SetNDC();
            tex->SetTextFont(42);
            tex->SetTextSize(0.04);

            auto h1_ratio = (TH1D*)h1_news_denom[j]->Clone(Form("h1_ratio_%s_cent%d", h2_pairs[i].first->GetName(), (int)j));
            h1_ratio->Scale(1.0 / h1_ratio->Integral(), "width");
            h1_olds_denom[j]->Scale(1.0 / h1_olds_denom[j]->Integral(), "width");
            h1_ratio->Divide(h1_olds_denom[j]);
            h1_ratio->GetYaxis()->SetRangeUser(0, 2.5);
            h1_ratio->SetLineColor(COLORS[2]);
            h1_ratio->SetMarkerColor(COLORS[2]);
            h1_ratio->SetMarkerStyle(MARKERS[2]);
            h1_ratio->SetMarkerSize(MARKER_SIZE);
            h1_ratio->SetLineWidth(LINE_WIDTH);
            h1_ratio->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_ratio->GetYaxis()->SetTitle("New / Old");
            h1_ratio->GetYaxis()->SetTitleOffset(1.5);
            h1_ratio->Draw("PE");

            leg->AddEntry(h1_ratio, "New / Old", "lp");
            leg->Draw("SAME");
           
            tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
            tex->DrawLatex(0.2, 0.83, DataType_Tag.c_str());
            tex->DrawLatex(0.2, 0.78, cent_labels[j].c_str());
            // tex->DrawLatex(0.2, 0.73, Form("#mu_{new}/#mu_{old} = %.3f", (h1_olds_denom[j]->GetMean() != 0) ? (h1_ratio->GetMean() / h1_olds_denom[j]->GetMean()) : 0));
            std::string outname = Form("%s/ratio_%s_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
            c->SaveAs(outname.c_str());
            delete c;
            delete leg;
            delete tex;
            delete h1_ratio;
        }//

       
    } // end loop over h2_pairs


    h2_pairs.clear();
    xlabs.clear();
    outnames.clear();
    
    
    h2_pairs = {
        {h2_rhoM_vs_cent_new, h2_rhoM_vs_cent_old},
        {h2_rhoA_vs_cent_new, h2_rhoA_vs_cent_old},
        {h2_rhoM_cemc_vs_cent_new, h2_rhoM_cemc_vs_cent_old},
        {h2_rhoA_cemc_vs_cent_new, h2_rhoA_cemc_vs_cent_old},
        {h2_ueSub1_cemc_vs_cent_new, h2_ueSub1_cemc_vs_cent_old},
        {h2_ueSub1_hcalout_vs_cent_new, h2_ueSub1_hcalout_vs_cent_old},
        {h2_ueSub2_cemc_vs_cent_new, h2_ueSub2_cemc_vs_cent_old},
        {h2_ueSub2_hcalout_vs_cent_new, h2_ueSub2_hcalout_vs_cent_old}
    };
    
    xlabs = {
        "#rho_{M} [GeV]",
        "#rho_{A} [GeV]",
        "#rho_{M}^{CEMC} [GeV]",
        "#rho_{A}^{CEMC} [GeV]",
        "UE_{Sub,1}^{CEMC} [GeV]",
        "UE_{Sub,1}^{HCALOUT} [GeV]",
        "UE_{Sub,2}^{CEMC} [GeV]",
        "UE_{Sub,2}^{HCALOUT} [GeV]"
    };
    outnames = {
        "rhoM",
        "rhoA",
        "rhoM_cemc",
        "rhoA_cemc",
        "ueSub1_cemc",
        "ueSub1_hcalout",
        "ueSub2_cemc",
        "ueSub2_hcalout"
    };
    if (outnames.size() != xlabs.size() || outnames.size() != h2_pairs.size() ) 
    {
        std::cerr << "Error: Mismatched sizes in overlay vectors! at rhoM/rhoA" << std::endl;
        return 1;
    }
    std::cout << "Creating overlay plots..." << std::endl;
    for ( size_t i=0; i<h2_pairs.size(); ++i ) 
    {


        if ( !h2_pairs[i].first )
        {
            std::cout << "  WARNING: new histogram " << outnames[i] << " is null, skipping overlay..." << std::endl;
            continue;
        }
        if ( !h2_pairs[i].second )
        {
            std::cout << "  WARNING: old histogram " << outnames[i] << " is null, skipping overlay..." << std::endl;
            continue;
        }


        bool scaleX = (i >= 4); // scale X for UE plots
        auto h1_olds = getXSlices2D(h2_pairs[i].second);
        auto h1_news = getXSlices2D(h2_pairs[i].first);
        c = new TCanvas(Form("c_%s_cent%d", outnames[i].c_str(), (int)i), "", 1400,1200);
        c->cd();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);
        gPad->SetRightMargin(0.05);
        gPad->SetLogy();

        leg = new TLegend(0.6, 0.4, 0.8, 0.9);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.04);
        leg->SetNColumns(1);

        float max = -9999;
        for ( size_t j=0; j<h1_olds.size() && j<h1_news.size(); ++j )
        {
            h1_olds[j]->Scale(1.0 / h1_olds[j]->Integral(), "width");
            h1_news[j]->Scale(1.0 / h1_news[j]->Integral(), "width");
            h1_olds[j]->GetYaxis()->SetTitle("Probability Density");
            h1_news[j]->GetYaxis()->SetTitle("Probability Density");
            h1_olds[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_news[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_olds[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_news[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            if ( scaleX )
            {
                h1_olds[j]->GetXaxis()->SetRangeUser(-0.5, 63.5);
                h1_news[j]->GetXaxis()->SetRangeUser(-0.5, 63.5);
            }
            h1_olds[j]->SetMarkerSize(MARKER_SIZE);
            h1_news[j]->SetMarkerSize(MARKER_SIZE);
            h1_olds[j]->SetLineWidth(LINE_WIDTH);
            h1_news[j]->SetLineWidth(LINE_WIDTH);
            h1_olds[j]->SetMarkerStyle(MARKERS[j]);
            h1_news[j]->SetMarkerStyle(OPEN_MARKERS[j]);
            h1_olds[j]->SetMarkerColor(COLORS[j]);
            h1_news[j]->SetMarkerColor(COLORS[j]);
            h1_olds[j]->SetLineColor(COLORS[j]);
            h1_news[j]->SetLineColor(COLORS[j]);

            if ( h1_olds[j]->GetMaximum() > max ) max = h1_olds[j]->GetMaximum();
            if ( h1_news[j]->GetMaximum() > max ) max = h1_news[j]->GetMaximum();
        }
        for ( size_t j=0; j<h1_olds.size() && j<h1_news.size(); ++j )
        {
            h1_olds[j]->GetYaxis()->SetRangeUser(1e-6, 15 * max);
            if ( j==0 ) h1_olds[j]->Draw("PE");
            else h1_olds[j]->Draw("PE SAME");
            h1_news[j]->Draw("PE SAME");
            leg->AddEntry(h1_olds[j], Form("%s %s", cent_labels[j].c_str(), oldlabel.c_str()), "lp");
            leg->AddEntry(h1_news[j], Form("%s %s", cent_labels[j].c_str(), newlabel.c_str()), "lp");
        }
        leg->Draw("SAME");
        tex = new TLatex();
        tex->SetNDC();
        tex->SetTextFont(42);
        tex->SetTextSize(0.04);
        tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
        tex->DrawLatex(0.2, 0.83, DataType_Tag.c_str());

        std::string outname = Form("%s/%s_cent_overlay.png", output_dir.c_str(), outnames[i].c_str());
        c->SaveAs(outname.c_str());
        delete c;
        delete leg;
        delete tex;
    } // end loop over h2_pairs

    h2_pairs.clear();
    xlabs.clear();
    outnames.clear();

    h2_pairs = {
        {h2_nNegJets_Sub1_vs_cent_old, h2_nNegJets_Sub1_vs_cent_new},
        {h2_njets_Ptgr5_wleadPtgr25_vs_cent_old, h2_njets_Ptgr5_wleadPtgr25_vs_cent_new},
        {h2_nseedsubgr7_vs_cent_old, h2_nseedsubgr7_vs_cent_new}
    };
    xlabs = {
        "N_{jets}^{Sub1}(E < 0)",
        "N_{jets}(p_{T}>5 , p_{T,1}>25 )",
        "N_{seeds}^{sub}(p_{T}>7)"
    };
    outnames = {
        "nNegJets_Sub1",
        "njets_Ptgr5_wleadPtgr25",
        "nseedsubgr7"
    };
    if (outnames.size() != xlabs.size() || outnames.size() != h2_pairs.size() ) 
    {
        std::cerr << "Error: Mismatched sizes in overlay vectors!" << std::endl;
        return 1;
    }
    std::cout << "Starting overlay of jet and seed multiplicity histograms..." << std::endl;
    for ( size_t i=0; i<h2_pairs.size(); ++i ) 
    {
        auto h1_news = getXSlices2D(h2_pairs[i].second);
        auto h1_olds = getXSlices2D(h2_pairs[i].first);
        for ( size_t j=0; j<h1_olds.size() && j<h1_news.size(); ++j )
        {
            c = new TCanvas(Form("c_%s_cent%d", outnames[i].c_str(), (int)j), "", 1200, 800);
            gPad->SetLeftMargin(0.2);
            gPad->SetBottomMargin(0.2);
            gPad->SetTopMargin(0.05);
            gPad->SetRightMargin(0.05);

            tex = new TLatex();
            tex->SetNDC();
            tex->SetTextFont(42);
            tex->SetTextSize(0.04);

            h1_news[j]->Scale(1.0 / h1_news[j]->Integral(), "width");
            h1_olds[j]->Scale(1.0 / h1_olds[j]->Integral(), "width");
            
            float maxy = std::max(h1_news[j]->GetMaximum(), h1_olds[j]->GetMaximum());
            h1_news[j]->GetYaxis()->SetRangeUser(0, 2 * maxy);
            h1_news[j]->GetXaxis()->SetRangeUser(0, 20);
            h1_olds[j]->GetXaxis()->SetRangeUser(0, 20);
            h1_olds[j]->SetLineColor(COLORS[0]);
            h1_olds[j]->SetMarkerColor(COLORS[0]);
            h1_olds[j]->SetMarkerStyle(MARKERS[0]);
            h1_olds[j]->SetMarkerSize(MARKER_SIZE);
            h1_olds[j]->SetLineWidth(LINE_WIDTH);
            h1_olds[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_olds[j]->GetYaxis()->SetTitle("Probability Density");
            h1_olds[j]->GetYaxis()->SetTitleOffset(1.1);

            // h1_olds[j]->Draw("HIST");
            std::cout << "  Drawing old " << outnames[i] << " cent " << j << " with integral = " << h1_olds[j]->Integral() << std::endl;

            h1_news[j]->SetLineColor(COLORS[1]);
            h1_news[j]->SetMarkerColor(COLORS[1]);
            h1_news[j]->SetMarkerStyle(MARKERS[1]);
            h1_news[j]->SetMarkerSize(MARKER_SIZE);
            h1_news[j]->SetLineWidth(LINE_WIDTH);
            h1_news[j]->GetYaxis()->SetRangeUser(0, 1.5 * maxy);
            h1_news[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_news[j]->GetYaxis()->SetTitle("Probability Density");
            h1_news[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_news[j]->GetXaxis()->SetNdivisions(515);
            h1_news[j]->Draw("PE");
            h1_olds[j]->Draw("PE SAME");
            leg = new TLegend(0.5, 0.7, 0.6, 0.8);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.04);
            leg->AddEntry(h1_olds[j], Form("%s #mu = %.2f", oldlabel.c_str(), h1_olds[j]->GetMean()), "lp");
            leg->AddEntry(h1_news[j], Form("%s #mu = %.2f", newlabel.c_str(), h1_news[j]->GetMean()), "lp");
            leg->Draw("SAME");
            tex->DrawLatex(0.25, 0.88, sPHENIX_Tag.c_str());
            tex->DrawLatex(0.25, 0.83, DataType_Tag.c_str());
            tex->DrawLatex(0.25, 0.78, cent_labels[j].c_str());

            std::string outname = Form("%s/%s_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
            c->SaveAs(outname.c_str());
            delete c;
            delete leg;
            delete tex;
        }
    } // end loop over h2_pairs

    h2_pairs = {
        {h2_jetphi_vs_cent_new, h2_jetphi_vs_cent_old},
        {h2_jeteta_vs_cent_new, h2_jeteta_vs_cent_old},
        {h2_jetrawCaloCemcFrac_vs_cent_new, h2_jetrawCaloCemcFrac_vs_cent_old},
        {h2_jetrawCaloHcalinFrac_vs_cent_new, h2_jetrawCaloHcalinFrac_vs_cent_old},
        {h2_jetrawCaloHcaloutFrac_vs_cent_new, h2_jetrawCaloHcaloutFrac_vs_cent_old},
        {h2_jetSubCaloCemcFrac_vs_cent_new, h2_jetSubCaloCemcFrac_vs_cent_old},
        {h2_jetSubCaloHcalinFrac_vs_cent_new, h2_jetSubCaloHcalinFrac_vs_cent_old},
        {h2_jetSubCaloHcaloutFrac_vs_cent_new, h2_jetSubCaloHcaloutFrac_vs_cent_old}
    };
    xlabs = {
        "#phi",
        "#eta",
        "(E_{CEMC} / E_{jet})^{raw}",
        "(E_{HCALin} / E_{jet})^{raw}",
        "(E_{HCALout} / E_{jet})^{raw}",
        "(E_{CEMC} / E_{jet})",
        "(E_{HCALin} / E_{jet}",
        "(E_{HCALout} / E_{jet})"
    };
    outnames = {
        "jetphi",
        "jeteta",
        "jetrawCaloCemcFrac",
        "jetrawCaloHcalinFrac",
        "jetrawCaloHcaloutFrac",
        "jetSubCaloCemcFrac",
        "jetSubCaloHcalinFrac",
        "jetSubCaloHcaloutFrac"
    };
    std::cout << "Starting h2 pairs loop, n pairs = " << h2_pairs.size() << std::endl;
    for ( size_t i=0; i<h2_pairs.size(); ++i ) 
    {
        auto h1_olds = getXSlices2D(h2_pairs[i].second);
        auto h1_news = getXSlices2D(h2_pairs[i].first);
        for ( size_t j=0; j<h1_olds.size() && j<h1_news.size(); ++j )
        {
            c = new TCanvas(Form("c_%s_cent%d", outnames[i].c_str(), (int)j), "", 1400,1200);
            c->cd();
            gPad->SetLeftMargin(0.15);
            gPad->SetBottomMargin(0.15);
            gPad->SetTopMargin(0.05);
            gPad->SetRightMargin(0.05);

            leg = new TLegend(0.6, 0.8, 0.8, 0.9);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->SetTextFont(42);
            leg->SetTextSize(0.04);
            leg->SetNColumns(1);

            h1_olds[j]->Scale(1.0 / h1_olds[j]->Integral(), "width");
            h1_news[j]->Scale(1.0 / h1_news[j]->Integral(), "width");
            h1_olds[j]->GetYaxis()->SetTitle("Probability Density");
            h1_news[j]->GetYaxis()->SetTitle("Probability Density");
            h1_olds[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_news[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_olds[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_news[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_olds[j]->SetMarkerSize(MARKER_SIZE);
            h1_news[j]->SetMarkerSize(MARKER_SIZE);
            h1_olds[j]->SetLineWidth(LINE_WIDTH);
            h1_news[j]->SetLineWidth(LINE_WIDTH);
            h1_olds[j]->SetMarkerStyle(MARKERS[j]);
            h1_news[j]->SetMarkerStyle(OPEN_MARKERS[j]);
            h1_olds[j]->SetMarkerColor(COLORS[j]);
            h1_news[j]->SetMarkerColor(COLORS[j]);
            h1_olds[j]->SetLineColor(COLORS[j]);
            h1_news[j]->SetLineColor(COLORS[j]);

            float max =  std::max(h1_olds[j]->GetMaximum(), h1_news[j]->GetMaximum());
            h1_olds[j]->GetYaxis()->SetRangeUser(0, 1.5 * max);
            
            h1_olds[j]->Draw("PE");
            h1_news[j]->Draw("PE SAME");
            leg->AddEntry(h1_olds[j], Form("%s %s", cent_labels[j].c_str(), oldlabel.c_str()), "lp");
            leg->AddEntry(h1_news[j], Form("%s %s", cent_labels[j].c_str(), newlabel.c_str()), "lp");
    
            leg->Draw("SAME");
            tex = new TLatex();
            tex->SetNDC();
            tex->SetTextFont(42);
            tex->SetTextSize(0.04);
            tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
            tex->DrawLatex(0.2, 0.83, DataType_Tag.c_str());
            tex->DrawLatex(0.2, 0.78, cent_labels[j].c_str());
            std::string outname = Form("%s/%s_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);

            c->SaveAs(outname.c_str());
            delete c;
            delete leg;
            delete tex;
        }
    } // end loop over h2_pairs

    std::vector< std::pair<TH3D * , TH3D *> > h3_pairs = {
        {h3_seed_raw_eta_phi_vs_cent_new, h3_seed_raw_eta_phi_vs_cent_old},
        {h3_seed_sub_eta_phi_vs_cent_new, h3_seed_sub_eta_phi_vs_cent_old},
    };
    outnames = {
        "seed_raw_eta_phi",
        "seed_sub_eta_phi"
    };
    // std::cout << "Starting h3 pairs loop, n pairs = " << h3_pairs.size() << std::endl;
    // for ( size_t i=0; i<h3_pairs.size(); ++i ) 
    // {
    //     auto h2_olds = getCentSlices3D(h3_pairs[i].second);
    //     auto h2_news = getCentSlices3D(h3_pairs[i].first);
    //     for ( size_t j=0; j<h2_olds.size() && j<h2_news.size(); ++j )
    //     {
    //         c = new TCanvas(Form("c_%s_cent%d", outnames[i].c_str(), (int)j), "", 800*2, 800);
    //         gPad->SetLeftMargin(0.15);
    //         gPad->SetBottomMargin(0.15);
    //         gPad->SetTopMargin(0.05);
    //         gPad->SetRightMargin(0.2);

           
    //         h2_olds[j]->GetYaxis()->SetTitleOffset(1.5);
    //         h2_news[j]->GetYaxis()->SetTitleOffset(1.5);
    //         h2_olds[j]->GetXaxis()->SetTitle("#eta");
    //         h2_news[j]->GetXaxis()->SetTitle("#eta");
    //         h2_olds[j]->GetZaxis()->SetTitle("#phi");
    //         h2_news[j]->GetZaxis()->SetTitle("#phi");

    //         c->cd(1);
    //         gPad->SetLeftMargin(0.15);
    //         gPad->SetBottomMargin(0.15);
    //         gPad->SetTopMargin(0.05);
    //         gPad->SetRightMargin(0.2);

    //         h2_olds[j]->Draw("COLZ");
    //         tex = new TLatex();
    //         tex->SetNDC();
    //         tex->SetTextFont(42);
    //         tex->SetTextSize(0.04);
    //         tex->DrawLatex(0.2, 0.88, oldlabel.c_str());

    //         c->cd(2);
    //         gPad->SetLeftMargin(0.15);
    //         gPad->SetBottomMargin(0.15);
    //         gPad->SetTopMargin(0.05);
    //         gPad->SetRightMargin(0.05);
    //         h2_news[j]->Draw("COLZ");
    //         tex->DrawLatex(0.2, 0.88, newlabel.c_str());
    //         std::string outname = Form("%s/%s_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
    //         c->SaveAs(outname.c_str());

    //         delete c;
    //         delete tex;
    //     }

    //     for ( size_t j=0; j<h2_olds.size() && j<h2_news.size(); ++j )
    //     {
    //         auto h1_oldprojX = (TH1D*)h2_olds[j]->ProjectionX(Form("h1_%s_cent%d_old_projX", outnames[i].c_str(), (int)j));
    //         auto h1_newprojX = (TH1D*)h2_news[j]->ProjectionX(Form("h1_%s_cent%d_new_projX", outnames[i].c_str(), (int)j));
    //         c = new TCanvas(Form("c_%s_profX_cent%d", outnames[i].c_str(), (int)j), "", 1200,1200);
    //         c->cd();
    //         gPad->SetLeftMargin(0.15);
    //         gPad->SetBottomMargin(0.15);
    //         gPad->SetTopMargin(0.05);
    //         gPad->SetRightMargin(0.05);

    //         h1_newprojX->Scale(1.0 / h1_newprojX->Integral(), "width");
    //         h1_oldprojX->Scale(1.0 / h1_oldprojX->Integral(), "width");
    //         float maxy = std::max(h1_newprojX->GetMaximum(), h1_oldprojX->GetMaximum());
    //         h1_newprojX->GetYaxis()->SetRangeUser(0, 1.5 * maxy);
    //         h1_newprojX->GetXaxis()->SetTitle("#eta");
    //         h1_newprojX->GetYaxis()->SetTitle("Probability Density");
    //         h1_newprojX->GetYaxis()->SetTitleOffset(1.5);
    //         h1_newprojX->SetLineColor(COLORS[1]);
    //         h1_newprojX->SetMarkerColor(COLORS[1]);
    //         h1_newprojX->SetMarkerStyle(MARKERS[1]);
    //         h1_newprojX->SetMarkerSize(MARKER_SIZE);
    //         h1_newprojX->SetLineWidth(LINE_WIDTH);
    //         h1_newprojX->Draw("PE");
    //         h1_oldprojX->SetLineColor(COLORS[0]);
    //         h1_oldprojX->SetMarkerColor(COLORS[0]);
    //         h1_oldprojX->SetMarkerStyle(MARKERS[0]);
    //         h1_oldprojX->SetMarkerSize(MARKER_SIZE);
    //         h1_oldprojX->SetLineWidth(LINE_WIDTH);
    //         h1_oldprojX->Draw("PE SAME");
    //         leg = new TLegend(0.6, 0.8, 0.8, 0.9);
    //         leg->SetBorderSize(0);
    //         leg->SetFillStyle(0);
    //         leg->AddEntry(h1_oldprojX, oldlabel.c_str(), "lp");
    //         leg->AddEntry(h1_newprojX, newlabel.c_str(), "lp");
    //         leg->Draw("SAME");
    //         tex = new TLatex();
    //         tex->SetNDC();
    //         tex->SetTextFont(42);
    //         tex->SetTextSize(0.04);
    //         tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
    //         tex->DrawLatex(0.2, 0.83   , DataType_Tag.c_str());
    //         tex->DrawLatex(0.2, 0.78, cent_labels[j].c_str());
    //         std::string outname = Form("%s/%s_profX_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
    //         c->SaveAs(outname.c_str());
    //         delete c;
    //         delete leg;
    //         delete tex; 
           
    //     }

    //     for ( size_t j=0; j<h2_olds.size() && j<h2_news.size(); ++j )
    //     {
    //         auto h1_oldprojX = (TH1D*)h2_olds[j]->ProjectionY(Form("h1_%s_cent%d_old_projY", outnames[i].c_str(), (int)j));
    //         auto h1_newprojX = (TH1D*)h2_news[j]->ProjectionX(Form("h1_%s_cent%d_new_projY", outnames[i].c_str(), (int)j));
    //         c = new TCanvas(Form("c_%s_profX_cent%d", outnames[i].c_str(), (int)j), "", 1200,1200);
    //         c->cd();
    //         gPad->SetLeftMargin(0.15);
    //         gPad->SetBottomMargin(0.15);
    //         gPad->SetTopMargin(0.05);
    //         gPad->SetRightMargin(0.05);

    //         h1_newprojX->Scale(1.0 / h1_newprojX->Integral(), "width");
    //         h1_oldprojX->Scale(1.0 / h1_oldprojX->Integral(), "width");
    //         float maxy = std::max(h1_newprojX->GetMaximum(), h1_oldprojX->GetMaximum());
    //         h1_newprojX->GetYaxis()->SetRangeUser(0, 1.5 * maxy);
    //         h1_newprojX->GetXaxis()->SetTitle("#phi");
    //         h1_newprojX->GetYaxis()->SetTitle("Probability Density");
    //         h1_newprojX->GetYaxis()->SetTitleOffset(1.5);
    //         h1_newprojX->SetLineColor(COLORS[1]);
    //         h1_newprojX->SetMarkerColor(COLORS[1]);
    //         h1_newprojX->SetMarkerStyle(MARKERS[1]);
    //         h1_newprojX->SetMarkerSize(MARKER_SIZE);
    //         h1_newprojX->SetLineWidth(LINE_WIDTH);
    //         h1_newprojX->Draw("PE");
    //         h1_oldprojX->SetLineColor(COLORS[0]);
    //         h1_oldprojX->SetMarkerColor(COLORS[0]);
    //         h1_oldprojX->SetMarkerStyle(MARKERS[0]);
    //         h1_oldprojX->SetMarkerSize(MARKER_SIZE);
    //         h1_oldprojX->SetLineWidth(LINE_WIDTH);
    //         h1_oldprojX->Draw("PE SAME");
    //         leg = new TLegend(0.6, 0.8, 0.8, 0.9);
    //         leg->SetBorderSize(0);
    //         leg->SetFillStyle(0);
    //         leg->AddEntry(h1_oldprojX, oldlabel.c_str(), "lp");
    //         leg->AddEntry(h1_newprojX, newlabel.c_str(), "lp");
    //         leg->Draw("SAME");
    //         tex = new TLatex();
    //         tex->SetNDC();
    //         tex->SetTextFont(42);
    //         tex->SetTextSize(0.04);
    //         tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
    //         tex->DrawLatex(0.2, 0.83   , DataType_Tag.c_str());
    //         tex->DrawLatex(0.2, 0.78, cent_labels[j].c_str());
    //         std::string outname = Form("%s/%s_profY_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
    //         c->SaveAs(outname.c_str());
    //         delete c;
    //         delete leg;
    //         delete tex; 
           
    //     }
    // } // end loop over h3_pairs

    h3_pairs = {
        {h3_sub1UEcemc_eta_cent_new, h3_sub1UEcemc_eta_cent_old},
        {h3_sub1UEhcalin_eta_cent_new, h3_sub1UEhcalin_eta_cent_old},
        {h3_sub1UEhcalout_eta_cent_new, h3_sub1UEhcalout_eta_cent_old},
        {h3_sub2UEcemc_eta_cent_new, h3_sub2UEcemc_eta_cent_old},
        {h3_sub2UEhcalin_eta_cent_new, h3_sub2UEhcalin_eta_cent_old},
        {h3_sub2UEhcalout_eta_cent_new, h3_sub2UEhcalout_eta_cent_old}
    };
    outnames = {
        "sub1UEcemc_eta_cent",
        "sub1UEhcalin_eta_cent",
        "sub1UEhcalout_eta_cent",
        "sub2UEcemc_eta_cent",
        "sub2UEhcalin_eta_cent",
        "sub2UEhcalout_eta_cent"
    };
    xlabs = {
        "i#eta",
        "i#eta",
        "i#eta",
        "i#eta",
        "i#eta",
        "i#eta"
    };
    std::vector<std::string> ylabs = {
        "#LT UE(#eta)^{CEMC} #GT_{sub1} [GeV]",
        "#LT UE(#eta)^{HCALin} #GT_{sub1} [GeV]",
        "#LT UE(#eta)^{HCALout} #GT_{sub1} [GeV]",
        "#LT UE(#eta)^{CEMC} #GT_{sub2} [GeV]",
        "#LT UE(#eta)^{HCALin} #GT_{sub2} [GeV]",
        "#LT UE(#eta)^{HCALout} #GT_{sub2} [GeV]"
    };
    std::cout << "Starting UE vs eta plots" << std::endl;
    for ( size_t i=0; i<h3_pairs.size(); ++i ) 
    {
        auto h2_olds = getCentSlices3D(h3_pairs[i].second);
        auto h2_news = getCentSlices3D(h3_pairs[i].first);
        for ( size_t j=0; j<h2_olds.size() && j<h2_news.size(); ++j )
        {
            auto h1_oldprojX = getProfX(h2_olds[j]);
            auto h1_newprojX = getProfX(h2_news[j]);
            h1_oldprojX->GetXaxis()->SetRangeUser(-0.5, 23.5);  
            h1_newprojX->GetXaxis()->SetRangeUser(-0.5, 23.5);
            c = new TCanvas(Form("c_%s_profX_cent%d", outnames[i].c_str(), (int)j), "", 1200,1200);
            c->cd();
            gPad->SetLeftMargin(0.15);
            gPad->SetBottomMargin(0.15);
            gPad->SetTopMargin(0.05);
            gPad->SetRightMargin(0.05);
            float maxy = std::max(h1_newprojX->GetMaximum(), h1_oldprojX->GetMaximum());
            h1_newprojX->GetYaxis()->SetRangeUser(0, 1.5 * maxy);
            h1_newprojX->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_newprojX->GetYaxis()->SetTitle(ylabs[i].c_str());
            h1_newprojX->GetYaxis()->SetTitleOffset(1.5);
            h1_newprojX->SetLineColor(COLORS[1]);
            h1_newprojX->SetMarkerColor(COLORS[1]);
            h1_newprojX->SetMarkerStyle(MARKERS[1]);
            h1_newprojX->SetMarkerSize(MARKER_SIZE);
            h1_newprojX->SetLineWidth(LINE_WIDTH);
            h1_newprojX->Draw("PE");
            h1_oldprojX->SetLineColor(COLORS[0]);
            h1_oldprojX->SetMarkerColor(COLORS[0]);
            h1_oldprojX->SetMarkerStyle(MARKERS[0]);
            h1_oldprojX->SetMarkerSize(MARKER_SIZE);
            h1_oldprojX->SetLineWidth(LINE_WIDTH);
            h1_oldprojX->Draw("PE SAME");
            leg = new TLegend(0.6, 0.8, 0.8, 0.9);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->AddEntry(h1_oldprojX, oldlabel.c_str(), "lp");
            leg->AddEntry(h1_newprojX, newlabel.c_str(), "lp");
            leg->Draw("SAME");
            tex = new TLatex();
            tex->SetNDC();
            tex->SetTextFont(42);
            tex->SetTextSize(0.04);
            tex->DrawLatex(0.2, 0.88 , sPHENIX_Tag.c_str());
            tex->DrawLatex(0.2, 0.83 , DataType_Tag.c_str());
            tex->DrawLatex(0.2, 0.78 , cent_labels[j].c_str());
            std::string outname = Form("%s/%s_profX_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
            c->SaveAs(outname.c_str());
            delete c;
            delete leg;
            delete tex; 
        }
    } // end loop over h3_pairs

    h2_pairs = {
        {h2_rcSubE_vs_cent_new, h2_rcSubE_vs_cent_old},
        {h2_rcRawE_vs_cent_new, h2_rcRawE_vs_cent_old}
    };
    xlabs = {
        "#delta E",
        "E_{raw}^{cone}"
    };
    outnames = {
        "rcSubE",
        "rcRawE"
    };
    std::cout << "Starting delta E and Eraw plots" << std::endl;
    for ( size_t i=0; i<h2_pairs.size(); ++i ) 
    {
        auto h1_olds = getXSlices2D(h2_pairs[i].second);
        auto h1_news = getXSlices2D(h2_pairs[i].first);
        TGraphErrors *g_old_means = new TGraphErrors(h1_olds.size());
        TGraphErrors *g_new_means = new TGraphErrors(h1_news.size());
        TGraphErrors *g_old_rms = new TGraphErrors(h1_olds.size());
        TGraphErrors *g_new_rms = new TGraphErrors(h1_news.size());
        for ( size_t j=0; j<h1_olds.size() && j<h1_news.size(); ++j )
        {
            float mean_old = h1_olds[j]->GetMean();
            float mean_new = h1_news[j]->GetMean();
            float rms_old = h1_olds[j]->GetRMS();
            float rms_new = h1_news[j]->GetRMS();
            float mean_old_err = h1_olds[j]->GetMeanError();
            float mean_new_err = h1_news[j]->GetMeanError();
            float rms_old_err = rms_old / sqrt(2 * h1_olds[j]->GetEntries());
            float rms_new_err = rms_new / sqrt(2 * h1_news[j]->GetEntries());
            float cent = 0.5 * (h2_pairs[i].second->GetXaxis()->GetBinLowEdge(j+1) + h2_pairs[i].second->GetXaxis()->GetBinUpEdge(j+1));
            g_old_means->SetPoint(j, cent, mean_old);
            g_old_means->SetPointError(j, h2_pairs[i].second->GetXaxis()->GetBinWidth(j+1)/2.0, mean_old_err);
            g_new_means->SetPoint(j, cent, mean_new);
            g_new_means->SetPointError(j, 0, mean_new_err);
            g_old_rms->SetPoint(j, cent, rms_old);  
            g_old_rms->SetPointError(j, h2_pairs[i].second->GetXaxis()->GetBinWidth(j+1)/2.0, rms_old_err);
            g_new_rms->SetPoint(j, cent, rms_new);
            g_new_rms->SetPointError(j, h2_pairs[i].second->GetXaxis()->GetBinWidth(j+1)/2.0, rms_new_err);

            c = new TCanvas(Form("c_%s_means_cent%d", outnames[i].c_str(), (int)j), "", 1200,1200);
            c->cd();
            gPad->SetLeftMargin(0.15);
            gPad->SetBottomMargin(0.15);
            gPad->SetTopMargin(0.05);
            gPad->SetRightMargin(0.05);
            gPad->SetLogy();
            h1_news[j]->Scale(1.0 / h1_news[j]->Integral(), "width");
            h1_olds[j]->Scale(1.0 / h1_olds[j]->Integral(), "width");

            float maxy = std::max(h1_news[j]->GetMaximum(), h1_olds[j]->GetMaximum());
            h1_news[j]->GetYaxis()->SetRangeUser(1e-6, 15 * maxy);
            h1_news[j]->GetXaxis()->SetTitle(xlabs[i].c_str());
            h1_news[j]->GetYaxis()->SetTitle("Probability Density");
            h1_news[j]->GetYaxis()->SetTitleOffset(1.5);
            h1_news[j]->SetLineColor(COLORS[1]);
            h1_news[j]->SetMarkerColor(COLORS[1]);
            h1_news[j]->SetMarkerStyle(MARKERS[1]);
            h1_news[j]->SetMarkerSize(MARKER_SIZE);
            h1_news[j]->SetLineWidth(LINE_WIDTH);
            h1_news[j]->GetXaxis()->SetRangeUser(-50, 50);
            h1_news[j]->Draw("PE");
            leg = new TLegend(0.6, 0.8, 0.8, 0.9);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->AddEntry(h1_olds[j], oldlabel.c_str(), "lp");
            leg->AddEntry(h1_news[j], newlabel.c_str(), "lp");
            h1_olds[j]->Draw("PE SAME");
            leg->Draw("SAME");
            tex = new TLatex();
            tex->SetNDC();
            tex->SetTextFont(42);
            tex->SetTextSize(0.04);
            tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
            tex->DrawLatex(0.2, 0.83   , DataType_Tag.c_str());
            tex->DrawLatex(0.2, 0.78, cent_labels[j].c_str());
            std::string outname = Form("%s/%s_cent%d.png", output_dir.c_str(), outnames[i].c_str(), (int)j);
            c->SaveAs(outname.c_str());
            delete c;
            delete leg;
            delete tex;
        }

        // now make the means and rms plots
        c = new TCanvas(Form("c_%s_means", outnames[i].c_str()), "", 800, 800);
        c->cd();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);
        gPad->SetRightMargin(0.05);
        g_old_means->SetMarkerColor(COLORS[0]);
        g_old_means->SetLineColor(COLORS[0]);
        g_old_means->SetMarkerStyle(MARKERS[0]);
        g_old_means->SetMarkerSize(MARKER_SIZE);
        g_old_means->SetLineWidth(LINE_WIDTH);
        g_old_means->GetXaxis()->SetTitle("Centrality [%]");
        g_old_means->GetYaxis()->SetTitle(Form("#LT %s #GT", xlabs[i].c_str()));
        g_old_means->GetYaxis()->SetTitleOffset(1.5);
        float maxy = std::max(g_new_means->GetMaximum(), g_old_means->GetMaximum());
        float miny = std::min(g_new_means->GetMinimum(), g_old_means->GetMinimum());
        g_old_means->GetYaxis()->SetRangeUser(0,6);
        g_old_means->GetXaxis()->SetRangeUser(0, 100);
        g_old_means->Draw("AP");
        g_new_means->SetMarkerColor(COLORS[1]);
        g_new_means->SetLineColor(COLORS[1]);
        g_new_means->SetMarkerStyle(MARKERS[1]);
        g_new_means->SetMarkerSize(MARKER_SIZE);
        g_new_means->SetLineWidth(LINE_WIDTH);
        g_new_means->Draw("P SAME");
        leg = new TLegend(0.6, 0.8, 0.8, 0.9);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(g_old_means, oldlabel.c_str(), "lp");
        leg->AddEntry(g_new_means, newlabel.c_str(), "lp");
        leg->Draw("SAME");
        tex = new TLatex();
        tex->SetNDC();
        tex->SetTextFont(42);
        tex->SetTextSize(0.04);
        tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
        tex->DrawLatex(0.2, 0.83   , DataType_Tag.c_str());
        std::string outname = Form("%s/%s_means.png", output_dir.c_str(), outnames[i].c_str());
        c->SaveAs(outname.c_str());
        delete c;
        delete leg;
        delete tex;

        c = new TCanvas(Form("c_%s_rms", outnames[i].c_str()), "", 800, 800);
        c->cd();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);
        gPad->SetRightMargin(0.05);
        g_old_rms->SetMarkerColor(COLORS[0]);
        g_old_rms->SetLineColor(COLORS[0]);
        g_old_rms->SetMarkerStyle(MARKERS[0]);
        g_old_rms->SetMarkerSize(MARKER_SIZE);
        g_old_rms->SetLineWidth(LINE_WIDTH);
        g_old_rms->GetXaxis()->SetTitle("Centrality [%]");
        g_old_rms->GetYaxis()->SetTitle(Form("#sigma(%s)", xlabs[i].c_str()));
        g_old_rms->GetYaxis()->SetTitleOffset(1.5);
        maxy = std::max(g_new_rms->GetMaximum(), g_old_rms->GetMaximum());
        miny = std::min(g_new_rms->GetMinimum(), g_old_rms->GetMinimum());
        // g_old_rms->GetYaxis()->SetRangeUser(0.8 * miny, 1.2 * maxy);
        g_old_rms->GetYaxis()->SetRangeUser(0,6);
        g_old_rms->GetXaxis()->SetRangeUser(0, 100);
        g_old_rms->Draw("AP");
        g_new_rms->SetMarkerColor(COLORS[1]);
        g_new_rms->SetLineColor(COLORS[1]);
        g_new_rms->SetMarkerStyle(MARKERS[1]);
        g_new_rms->SetMarkerSize(MARKER_SIZE);
        g_new_rms->SetLineWidth(LINE_WIDTH);
        g_new_rms->Draw("P SAME");
        leg = new TLegend(0.6, 0.8, 0.8, 0.9);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(g_old_rms, oldlabel.c_str(), "lp");   
        leg->AddEntry(g_new_rms, newlabel.c_str(), "lp");
        leg->Draw("SAME");
        tex = new TLatex();
        tex->SetNDC();
        tex->SetTextFont(42);
        tex->SetTextSize(0.04);
        tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
        tex->DrawLatex(0.2, 0.83   , DataType_Tag.c_str());
        outname = Form("%s/%s_rms.png", output_dir.c_str(), outnames[i].c_str());
        c->SaveAs(outname.c_str());
        delete c;
        delete leg;
        delete tex;

        TGraphErrors *g_ratio = new TGraphErrors(g_old_rms->GetN());
        TGraphErrors *g_ratio_means = new TGraphErrors(g_old_means->GetN());
        for ( int ip=0; ip<g_old_rms->GetN(); ++ip )
        {
            double x, y;
            g_old_rms->GetPoint(ip, x, y);
            double ynew;
            g_new_rms->GetPoint(ip, x, ynew);
            double xerr = g_old_rms->GetErrorX(ip);
            double yerr = g_old_rms->GetErrorY(ip);
            double ynewerr = g_new_rms->GetErrorY(ip);
            double ratio = ynew / y;
            double ratio_err = ratio * sqrt( (yerr*yerr)/(y*y) +    (ynewerr*ynewerr)/(ynew*ynew) );
            g_ratio->SetPoint(ip, x, ratio);
            g_ratio->SetPointError(ip, xerr, ratio_err);
            g_old_means->GetPoint(ip, x, y);
            g_new_means->GetPoint(ip, x, ynew);
            double mean_ratio = ynew / y;
            double mean_ratio_err = mean_ratio * sqrt( (yerr*yerr)/(y*y) +    (ynewerr*ynewerr)/(ynew*ynew) );
            g_ratio_means->SetPoint(ip, x, mean_ratio);
            g_ratio_means->SetPointError(ip, xerr, mean_ratio_err);
        }
        c = new TCanvas(Form("c_%s_rms_ratio", outnames[i].c_str()), "", 800, 800);
        c->cd();
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);
        gPad->SetRightMargin(0.05);
        g_ratio->SetMarkerColor(COLORS[2]);
        g_ratio->SetLineColor(COLORS[2]);
        g_ratio->SetMarkerStyle(MARKERS[2]);
        g_ratio->SetMarkerSize(MARKER_SIZE);
        g_ratio->SetLineWidth(LINE_WIDTH);
        g_ratio->GetXaxis()->SetTitle("Centrality [%]");
        g_ratio->GetYaxis()->SetTitle(Form("#sigma_{new}( %s )/ #sigma_{old}( %s )", xlabs[i].c_str(), xlabs[i].c_str()));
        g_ratio->GetYaxis()->SetTitleOffset(1.5);
        g_ratio->GetYaxis()->SetRangeUser(0.88, 1.2);
        g_ratio->GetXaxis()->SetRangeUser(0, 100);
        g_ratio->Draw("APE");
        g_ratio_means->SetMarkerColor(COLORS[3]);
        g_ratio_means->SetLineColor(COLORS[3]);
        g_ratio_means->SetMarkerStyle(MARKERS[3]);
        g_ratio_means->SetMarkerSize(MARKER_SIZE);
        g_ratio_means->SetLineWidth(LINE_WIDTH);
        g_ratio_means->Draw("PE SAME");


        leg = new TLegend(0.6, 0.8, 0.8, 0.9);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(g_ratio, "RMS Ratio", "lp");
        leg->AddEntry(g_ratio_means, "Mean Ratio", "lp");
        leg->Draw("SAME");
        tex = new TLatex();
        tex->SetNDC();
        tex->SetTextFont(42);
        tex->SetTextSize(0.04);
        tex->DrawLatex(0.2, 0.88, sPHENIX_Tag.c_str());
        tex->DrawLatex(0.2, 0.83   , DataType_Tag.c_str());
        outname = Form("%s/%s_rms_ratio.png", output_dir.c_str(), outnames[i].c_str());
        c->SaveAs(outname.c_str());
        delete c;
        delete leg;
        delete tex;


    }

    // clean up
    fin_new->Close();
    fin_old->Close();


    return 0;
}