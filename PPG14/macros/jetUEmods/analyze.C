#include <vector>
#include <iostream>

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
const float PT2_THRES = 8.0;

void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

void analyze(
  int NEVT = 100000,
  const std::string & infile = "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/calibs/calib_run2auau_preIS_2025_grl.root",
  const std::string & outdir = "plot"
) 
{

  SetsPhenixStyle();
  gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );

  TFile *f = new TFile( infile.c_str(), "READ" );
  if ( !f || f->IsZombie() ) {
    std::cerr << " failed to open file " << infile << std::endl;
    return;
  }
  auto t = (TTree*) f->Get("T");
  if ( !t ) {
    std::cerr << " failed to get TTree T from file " << infile << std::endl;
    return;
  }
  
  int cent;
  float sum_eT_all = 0;
  std::vector<float> *jet_pT = 0;
  std::vector<float> *jet_unsub_pT = 0;
  std::vector<float> *jet_E = 0;
  std::vector<float> *jet_phi = 0;
  std::vector<float> *jet_eta = 0;

  {
    t->SetBranchStatus("*",0);
    t->SetBranchStatus("cent",1);
    t->SetBranchAddress("cent",&cent);
    bool is_sim = (t ->GetBranch("rj_pt") != nullptr);
    if (is_sim) 
    {
      t->SetBranchStatus("rj_pt",1);
      t->SetBranchStatus("rj_unsub_pt",1);
      t->SetBranchStatus("rj_e",1);
      t->SetBranchStatus("rj_phi",1);
      t->SetBranchStatus("rj_eta",1);
      t->SetBranchAddress("rj_pt",&jet_pT);
      t->SetBranchAddress("rj_unsub_pt",&jet_unsub_pT);
      t->SetBranchAddress("rj_e",&jet_E);
      t->SetBranchAddress("rj_phi",&jet_phi);
      t->SetBranchAddress("rj_eta",&jet_eta);
    }
    else 
    {
      t->SetBranchStatus("sum_eT_all",1);
      t->SetBranchStatus("area_jet_pT",1);
      t->SetBranchStatus("jet_unsub_pT",1);
      t->SetBranchStatus("area_jet_E",1);
      t->SetBranchStatus("area_jet_phi",1);
      t->SetBranchStatus("area_jet_eta",1);
      t->SetBranchAddress("sum_eT_all",&sum_eT_all);
      t->SetBranchAddress("area_jet_pT",&jet_pT);
      t->SetBranchAddress("jet_unsub_pT",&jet_unsub_pT);
      t->SetBranchAddress("area_jet_E",&jet_E);
      t->SetBranchAddress("area_jet_phi",&jet_phi);
      t->SetBranchAddress("area_jet_eta",&jet_eta);
    }
  }
    
  const double cent_bins[] = { 0, 10, 30, 50, 100 };
  const int n_cent_bins = sizeof(cent_bins) / sizeof(double) - 1;

  TH2D * h2_cent_sumet = new TH2D("h2_cent_sumet",";Au+Au Centrality [%];Calo #Sigma #it{E}_{T} [GeV]",  101,-0.5,100.5, 210,-100,2000);
  TH1D * h1_cent = new TH1D("h1_cent",";Au+Au Centrality [%];Counts", n_cent_bins, cent_bins); // helper

  TH1D * h1_dphi_cent[n_cent_bins];
  TH1D * h1_dphi_cent_nassoc1[n_cent_bins];
  TH1D * h1_dphi_cent_nassoc2[n_cent_bins];
  TH1D * h1_dphi_cent_nassoc2_near[n_cent_bins];

  TH1D * h1_dR_cent[n_cent_bins];
  TH1D * h1_dR_cent_nassoc1[n_cent_bins];
  TH1D * h1_dR_cent_nassoc2[n_cent_bins];
  TH1D * h1_dR_cent_nassoc2_near[n_cent_bins];

  TH1D * h1_dphi_cent_deta[n_cent_bins];
  TH1D * h1_dphi_cent_excl[n_cent_bins];
  TH1D * h1_dR_cent_deta[n_cent_bins];
  TH1D * h1_dR_cent_excl[n_cent_bins];

  TH2D * h2_dphi_cent[n_cent_bins];
  TH2D * h2_dphi_cent_near[n_cent_bins];

  TH2D * h2_eta_phi_cent[n_cent_bins];
  TH2D * h2_eta_phi_cent_near[n_cent_bins];

  TH2D * h2_dphi_sub_cent[n_cent_bins];


  for ( int icent = 0; icent < n_cent_bins; icent++ ) 
  {

    h1_dphi_cent[icent] = new TH1D( Form("h1_dphi_cent%d",icent), ";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    h1_dphi_cent_nassoc1[icent] = new TH1D( Form("h1_dphi_cent%d_nassoc1",icent), ";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    h1_dphi_cent_nassoc2[icent] = new TH1D( Form("h1_dphi_cent%d_nassoc2",icent), ";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    h1_dphi_cent_nassoc2_near[icent] = new TH1D( Form("h1_dphi_cent%d_nassoc2_near",icent), ";#Delta#phi;Counts", 32, 0, TMath::Pi() );

    h1_dR_cent[icent] = new TH1D( Form("h1_dR_cent%d",icent), ";#Delta#it{R};Counts", 64, 0, 3.2 );
    h1_dR_cent_nassoc1[icent] = new TH1D( Form("h1_dR_cent%d_nassoc1",icent), ";#Delta#it{R};Counts", 64, 0, 3.2 );
    h1_dR_cent_nassoc2[icent] = new TH1D( Form("h1_dR_cent%d_nassoc2",icent), ";#Delta#it{R};Counts", 64, 0, 3.2 );
    h1_dR_cent_nassoc2_near[icent] = new TH1D( Form("h1_dR_cent%d_nassoc2_near",icent), ";#Delta#it{R};Counts", 64, 0, 3.2 );

    h1_dphi_cent_deta[icent] = new TH1D( Form("h1_dphi_cent%d_deta",icent), ";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    h1_dphi_cent_excl[icent] = new TH1D( Form("h1_dphi_cent%d_excl",icent), ";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    h1_dR_cent_deta[icent] = new TH1D( Form("h1_dR_cent%d_deta",icent), ";#Delta#it{R};Counts", 64, 0, 3.2 );
    h1_dR_cent_excl[icent] = new TH1D( Form("h1_dR_cent%d_excl",icent), ";#Delta#it{R};Counts", 64, 0, 3.2 );

    h2_dphi_cent[icent] = new TH2D( Form("h2_dphi_cent%d",icent), ";#Delta#phi;#Delta#eta", 32, 0, TMath::Pi(), 20, 0, 2 );
    h2_dphi_cent_near[icent] = new TH2D( Form("h2_dphi_cent%d_near",icent), ";(signed) #Delta#phi;(signed) #Delta#eta", 64, -TMath::Pi(), TMath::Pi(), 40, -2, 2 );

    h2_eta_phi_cent[icent] = new TH2D( Form("h2_eta_phi_cent%d",icent), ";#eta^{lead};#phi^{lead}", 24, -1.2, +1.2, 32, -TMath::Pi(), TMath::Pi() );
    h2_eta_phi_cent_near[icent] = new TH2D( Form("h2_eta_phi_cent%d_near",icent), ";#eta^{lead};#phi^{lead}", 24, -1.2, +1.2, 32, -TMath::Pi(), TMath::Pi() );


    h2_dphi_sub_cent[icent] = new TH2D( Form("h2_dphi_sub_cent%d",icent), ";#Delta#phi;Subleading jet (#it{p}_{T}^{reco,unsub} - #it{p}_{T}^{reco,sub})", 32, 0, TMath::Pi(), 100, -50, 50 );
  }

  if ( NEVT < 0 ){ NEVT = t->GetEntries();}
  std::cout << " running over " << NEVT << " events " << std::endl;
  
  for (int e = 0 ; e < NEVT ; e++ ) 
  {

    if ( ( e % ( NEVT / 10 ) ) == 0 ){ std::cout << e << std::endl; }
    
    t->GetEntry( e );

    
    float lead_pt = -1;
    int lead_index = -1;
    for (unsigned int j = 0 ; j < jet_pT->size(); j++) 
    {

      if ( jet_E->at( j ) < 0 ) 
      {
        continue;
      }

      if ( jet_pT->at( j ) > lead_pt )
      {
        lead_pt = jet_pT->at( j );
        lead_index = j;
      }

    }
    
    if ( lead_pt < PT1_THRES )
    {
      continue;
    }

    h2_cent_sumet->Fill( cent , sum_eT_all );
    int centbin = h1_cent->FindBin( cent ) - 1;
    if ( centbin < 0 || centbin >= n_cent_bins ) continue;
    h1_cent->Fill( cent );

    float sublead_pt = -1;
    int sublead_index = -1;
    for (unsigned int j = 0 ; j < jet_pT->size(); j++) 
    {
      if ( j == lead_index ) continue;
      if ( jet_E->at( j ) < 0 ) continue;
      if ( jet_pT->at( j ) < PT2_THRES ) continue;

      if ( jet_pT->at( j ) > sublead_pt )
      {
        sublead_pt = jet_pT->at( j );
        sublead_index = j;
      }
    }

    if ( sublead_index >= 0 ) 
    {
      float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( sublead_index ) );
      float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( sublead_index ), jet_phi->at( sublead_index ) );
      h1_dphi_cent_excl[ centbin ] -> Fill( dphi );
      h1_dR_cent_excl[ centbin ] -> Fill( dr );
    }

    int nassoc = 0;
    int nassoc_near = 0;
    h2_eta_phi_cent[ centbin ] -> Fill( jet_eta->at( lead_index ) , jet_phi->at( lead_index ) );

    for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) 
    {

      if ( j2 == lead_index ) continue;
      if ( jet_E->at( j2 ) < 0 ) continue;
      if ( jet_pT->at( j2 ) < PT2_THRES ) continue;

      nassoc++;
      
      float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( j2 ) );
      float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( j2 ), jet_phi->at( j2 ) );
      float deta = AnaUtils::deta_abs( jet_eta->at( lead_index ), jet_eta->at( j2 ) );

      h1_dphi_cent[ centbin ] -> Fill( dphi );
      h1_dR_cent[ centbin ] -> Fill( dr );
      h2_dphi_cent[ centbin ] -> Fill( dphi , deta );

      // h2_dphi_sub_cent[ centbin ] -> Fill( dphi , jet_unsub_pT->at( j2 ) - jet_pT->at( j2 ) );

      if ( dphi < 0.8 )
      {
        nassoc_near++;
        h2_eta_phi_cent_near[ centbin ] -> Fill( jet_eta->at( lead_index ) , jet_phi->at( lead_index ) );
      }
      if ( deta > 0.8 ) 
      {
        h1_dphi_cent_deta[ centbin ] -> Fill( dphi );
        h1_dR_cent_deta[ centbin ] -> Fill( dr );
      }
    } // first nassoc loop
    // second loop to fill with nassoc selection
    for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) 
    {
      if ( j2 == lead_index ) continue;
      if ( jet_E->at( j2 ) < 0 ) continue;
      if ( jet_pT->at( j2 ) < PT2_THRES ) continue;

      float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( j2 ) );
      float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( j2 ), jet_phi->at( j2 ) );
      float deta = jet_eta->at( lead_index ) - jet_eta->at( j2 ); // signed quantity

      if (nassoc == 1) {
        h1_dphi_cent_nassoc1[ centbin ] -> Fill( dphi );
        h1_dR_cent_nassoc1[ centbin ] -> Fill( dr );
      }
      if (nassoc >= 2) {
        h1_dphi_cent_nassoc2[ centbin ] -> Fill( dphi );
        h1_dR_cent_nassoc2[ centbin ] -> Fill( dr );
      }
      if (nassoc_near >= 2) {
        h1_dphi_cent_nassoc2_near[ centbin ] -> Fill( dphi );
        h1_dR_cent_nassoc2_near[ centbin ] -> Fill( dr );
      }
      if (dphi < 0.8 ) {
        h2_dphi_cent_near[ centbin ] -> Fill( dphi , deta );
      }

      
    } // second nassoc loop
    
    // all done
  }

  std::cout << " selected events = " << h2_cent_sumet->Integral() << std::endl;
  
  
  auto fout = new TFile( Form("%s/analyze_output.root", outdir.c_str()), "RECREATE" );
  fout->cd();
  h2_cent_sumet->Write();
  h1_cent->Write();
  for ( int icent = 0; icent < n_cent_bins; icent++ ) 
  {
    h1_dphi_cent[icent]->Write();
    h1_dphi_cent_nassoc1[icent]->Write();
    h1_dphi_cent_nassoc2[icent]->Write();
    h1_dphi_cent_nassoc2_near[icent]->Write();

    h1_dR_cent[icent]->Write();
    h1_dR_cent_nassoc1[icent]->Write();
    h1_dR_cent_nassoc2[icent]->Write();
    h1_dR_cent_nassoc2_near[icent]->Write();

    h1_dphi_cent_deta[icent]->Write();
    h1_dphi_cent_excl[icent]->Write();
    h1_dR_cent_deta[icent]->Write();
    h1_dR_cent_excl[icent]->Write();

    h2_dphi_cent[icent]->Write();
    h2_dphi_cent_near[icent]->Write();

    h2_eta_phi_cent[icent]->Write();
    h2_eta_phi_cent_near[icent]->Write();

    h2_dphi_sub_cent[icent]->Write();
  }
  fout->Close();

  std::cout << " done " << std::endl;

  f->Close();
  return;

}

