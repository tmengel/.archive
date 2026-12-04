#include <vector>
#include <iostream>

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const int CENT_I = 0;
const int CENT_F = 10;
const float RECO_PT_THRES = 25.0;

void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}



void analyze(int NEVT =-1) {

  TFile *f = new TFile("/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles/full_run31_jet20_matched.root","READ");

  TTree *t = (TTree*) f->Get("T");
  
  //f->ls();
  //t->Print("ALL");

  int cent;
  float sum_eT_all = 0;

  std::vector<float> *jet_pT = 0;
  std::vector<float> *jet_unsub_pT = 0;
  std::vector<float> *jet_E = 0;
  std::vector<float> *jet_phi = 0;
  std::vector<float> *jet_eta = 0;

  t->SetBranchStatus("*",0);
  
  t->SetBranchStatus("cent",1);
  // t->SetBranchStatus("sum_eT_all",1);
  t->SetBranchStatus("rj_pt",1);
  t->SetBranchStatus("rj_unsub_pt",1);
  t->SetBranchStatus("rj_e",1);
  t->SetBranchStatus("rj_phi",1);
  t->SetBranchStatus("rj_eta",1);

  t->SetBranchAddress("cent",&cent);
  // t->SetBranchAddress("sum_eT_all",&sum_eT_all);
  t->SetBranchAddress("rj_pt",&jet_pT);
  t->SetBranchAddress("rj_unsub_pt",&jet_unsub_pT);
  t->SetBranchAddress("rj_e",&jet_E);
  t->SetBranchAddress("rj_phi",&jet_phi);
  t->SetBranchAddress("rj_eta",&jet_eta);

  TH2D *h2_cent_sumet = new TH2D("h2_cent_sumet",";Au+Au Centrality [%];Calo #Sigma #it{E}_{T} [GeV]",101,-0.5,100.5,210,-100,2000);

  TH1D *h1_dphi_cent0 = new TH1D("h1_dphi_cent0",";#Delta#phi;Counts",32,0,3.14159);
  TH1D *h1_dphi_cent1 = new TH1D("h1_dphi_cent1",";#Delta#phi;Counts",32,0,3.14159);

  TH1D *h1_dphi_cent0_nassoc1 = new TH1D("h1_dphi_cent0_nassoc1",";#Delta#phi;Counts",32,0,3.14159);
  TH1D *h1_dphi_cent0_nassoc2 = new TH1D("h1_dphi_cent0_nassoc2",";#Delta#phi;Counts",32,0,3.14159);
  TH1D *h1_dphi_cent0_nassoc2_near = new TH1D("h1_dphi_cent0_nassoc2_near",";#Delta#phi;Counts",32,0,3.14159);

  TH1D *h1_dR_cent0 = new TH1D("h1_dR_cent0",";#Delta#it{R};Counts",64,0,3.2);
  TH1D *h1_dR_cent1 = new TH1D("h1_dR_cent1",";#Delta#it{R};Counts",64,0,3.2);

  TH1D *h1_dR_cent0_nassoc1 = new TH1D("h1_dR_cent0_nassoc1",";#Delta#it{R};Counts",64,0,3.2);
  TH1D *h1_dR_cent0_nassoc2 = new TH1D("h1_dR_cent0_nassoc2",";#Delta#it{R};Counts",64,0,3.2);
  TH1D *h1_dR_cent0_nassoc2_near = new TH1D("h1_dR_cent0_nassoc2_near",";#Delta#it{R};Counts",64,0,3.2);

  TH1D *h1_dphi_cent1_nassoc1 = new TH1D("h1_dphi_cent1_nassoc1",";#Delta#phi;Counts",32,0,3.14159);
  TH1D *h1_dphi_cent1_nassoc2 = new TH1D("h1_dphi_cent1_nassoc2",";#Delta#phi;Counts",32,0,3.14159);
  TH1D *h1_dphi_cent1_nassoc2_near = new TH1D("h1_dphi_cent1_nassoc2_near",";#Delta#phi;Counts",32,0,3.14159);

  //

  TH2D *h2_dphi_cent0 = new TH2D("h2_dphi_cent0",";#Delta#phi;#Delta#eta",32,0,3.14159,20,0,2);
  TH2D *h2_dphi_cent1 = new TH2D("h2_dphi_cent1",";#Delta#phi;#Delta#eta",32,0,3.14159,20,0,2);

  // now do signed Delta phi here 
  TH2D *h2_dphi_cent0_near = new TH2D("h2_dphi_cent0",";(signed) #Delta#phi;(signed) #Delta#eta",64,-3.14159,3.14159,40,-2,2);
  
  TH2D *h2_eta_phi_cent0 = new TH2D("h2_eta_phi_cent0",";#eta^{lead};#phi^{lead}",24,-1.2,+1.2,32,-3.14159,3.14159);
  TH2D *h2_eta_phi_cent0_near = new TH2D("h2_eta_phi_cent0_near",";#eta^{lead};#phi^{lead}",24,-1.2,+1.2,32,-3.14159,3.14159);
  TH2D *h2_eta_phi_cent1 = new TH2D("h2_eta_phi_cent1",";#eta^{lead};#phi^{lead}",24,-1.2,+1.2,32,-3.14159,3.14159);
  TH2D *h2_eta_phi_cent1_near = new TH2D("h2_eta_phi_cent1_near",";#eta^{lead};#phi^{lead}",24,-1.2,+1.2,32,-3.14159,3.14159);

  TH2D *h2_dphi_sub_cent0 = new TH2D("h2_dphi_sub_cent0",";#Delta#phi;Subleading jet (#it{p}_{T}^{reco,unsub} - #it{p}_{T}^{reco,sub})",32,0,3.14159,50,0,50);
  TH2D *h2_dphi_sub_cent1 = new TH2D("h2_dphi_sub_cent1",";#Delta#phi;#it{p}_{T}^{reco,unsub} - #it{p}_{T}^{reco,sub}",32,0,3.14159,35,0,35);

  if ( NEVT < 0 ) NEVT = t->GetEntries();

  std::cout << " running over " << NEVT << " events " << std::endl;
  
  for (int e = 0 ; e < NEVT ; e++ ) {
    //for (int e = 0 ; e < T->GetEntries() ; e++ ) {

    if ( ( e % ( NEVT / 10 ) ) == 0 ) std::cout << e << std::endl;
    
    t->GetEntry( e );

    bool has_25_trigger = false;
    
    for (unsigned int j = 0 ; j < jet_pT->size(); j++) {

      if ( jet_pT->at( j ) < 25 ) continue;
      
      if ( jet_E->at( j ) < 0 ) continue;

      has_25_trigger = true;
      //std::cout << e << " jet " << j << " , pT / E / eta = " << jet_pT->at( j ) << " / " << jet_E->at( j ) << " / " << jet_phi->at( j ) << std::endl;
    }

    if ( !has_25_trigger ) continue;
    
    h2_cent_sumet->Fill( cent , sum_eT_all );

    //

    unsigned int lead_index = -1;
    float lead_pt = 0;

    for (unsigned int j = 0 ; j < jet_pT->size(); j++) {
      if ( jet_E->at( j ) < 0 ) continue;

      if ( jet_pT->at( j ) > lead_pt ) {
	lead_pt = jet_pT->at( j );
	lead_index = j;
      }      
    }

    int nassoc = 0;
    int nassoc_near = 0;
    
    // do correlations
    for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) {

      if ( j2 == lead_index ) continue;
      
      if ( jet_E->at( j2 ) < 0 ) continue;
      if ( jet_pT->at( j2 ) < 10.1 ) continue;

      nassoc++;
      
      float dphi = jet_phi->at( lead_index ) - jet_phi->at( j2 );
      if ( dphi > 3.14159 ) dphi -= 2 * 3.14159;
      if ( dphi < -3.14159 ) dphi += 2 * 3.14159;
      dphi = fabs( dphi );

      float deta = jet_eta->at( lead_index ) - jet_eta->at( j2 );
      deta = fabs( deta );

      float dR = sqrt( deta * deta + dphi * dphi );
      
      if ( dphi < 0.8 ) nassoc_near++;
      
      if ( cent <= 10 ) {
	h1_dphi_cent0->Fill( dphi );
	h1_dR_cent0->Fill( dR );
	h2_dphi_cent0->Fill( dphi , deta );

	h2_eta_phi_cent0->Fill( jet_eta->at( lead_index ) , jet_phi->at( lead_index ) );
	if ( dphi < 0.8 )
	  h2_eta_phi_cent0_near->Fill( jet_eta->at( lead_index ) , jet_phi->at( lead_index ) );

	h2_dphi_sub_cent0->Fill( dphi , jet_unsub_pT->at( j2 ) - jet_pT->at( j2 ) );
      }
      else if ( cent <= 30 ) {
	h1_dphi_cent1->Fill( dphi );
	h2_dphi_cent1->Fill( dphi , deta );

      	h2_eta_phi_cent1->Fill( jet_eta->at( lead_index ) , jet_phi->at( lead_index ) );
	if ( dphi < 0.8 )
	  h2_eta_phi_cent1_near->Fill( jet_eta->at( lead_index ) , jet_phi->at( lead_index ) );

      	h2_dphi_sub_cent1->Fill( dphi , jet_unsub_pT->at( j2 ) - jet_pT->at( j2 ) );
      }

      /*
      if ( dphi < 0.7 ) {
	// dump event
	std::cout << " DEBUG cent / SumET = " << cent << " / " << sum_eT_all << std::endl;
	std::cout << " -> leading jet pT / eta / phi = " << jet_pT->at( lead_index ) << " / " << jet_eta->at( lead_index ) << " / " << jet_phi->at( lead_index ) << std::endl;
	std::cout << " -> subleading jet pT / eta / phi = " << jet_pT->at( j2 ) << " / " << jet_eta->at( j2 ) << " / " << jet_phi->at( j2 ) << std::endl;
	}*/
      
      
    }

    // again, selecting on nassoc
    
    for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) {

      if ( j2 == lead_index ) continue;
      
      if ( jet_E->at( j2 ) < 0 ) continue;
      if ( jet_pT->at( j2 ) < 10.1 ) continue;

      float dphi = jet_phi->at( lead_index ) - jet_phi->at( j2 );
      if ( dphi > 3.14159 ) dphi -= 2 * 3.14159;
      if ( dphi < -3.14159 ) dphi += 2 * 3.14159;
      float dphi_signed = dphi;
      dphi = fabs( dphi );

      // signed quantity
      float deta = jet_eta->at( lead_index ) - jet_eta->at( j2 );

      float dR = sqrt( deta * deta + dphi * dphi );
      
      if ( cent <= 10 ) {
	if (nassoc == 1) {
	  h1_dphi_cent0_nassoc1->Fill( dphi );
	  h1_dR_cent0_nassoc1->Fill( dR );
	}
	if (nassoc >= 2) {
	  h1_dphi_cent0_nassoc2->Fill( dphi );
	  h1_dR_cent0_nassoc2->Fill( dR );
	}
	if (nassoc_near >= 2) {
	  h1_dphi_cent0_nassoc2_near->Fill( dphi );
	  h1_dR_cent0_nassoc2_near->Fill( dR );
	  h2_dphi_cent0_near->Fill( dphi_signed , deta );
	}

      }      
      else if ( cent <= 30 ) {
	if (nassoc == 1) h1_dphi_cent1_nassoc1->Fill( dphi );
	if (nassoc >= 2) h1_dphi_cent1_nassoc2->Fill( dphi );
	if (nassoc_near >= 2) h1_dphi_cent1_nassoc2_near->Fill( dphi );
      }      
    }


    
  }

  std::cout << " selected events = " << h2_cent_sumet->Integral() << std::endl;
  
  TCanvas *tc = new TCanvas();

  gPad->SetRightMargin(0.12);
  h2_cent_sumet->Draw("colz");
 
  myText( 0.6, 0.88, kBlack, "Run24 Au+Au");
  myText( 0.6, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
 
  tc->Print("plot/h2_cent_sumet.pdf");

  gPad->SetRightMargin(0.05);

  h1_dphi_cent0->GetYaxis()->SetRangeUser( 0, 400 );
  h1_dphi_cent0->Draw();

  myText( 0.4, 0.88, kBlack, "Run24 Au+Au, 0-10%");
  myText( 0.4, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.4, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");

  tc->Print("plot/h1_dphi_cent0.pdf");

  h1_dphi_cent0_nassoc1->SetLineColor(kRed);
  h1_dphi_cent0_nassoc2->SetLineColor(kBlue);
  h1_dphi_cent0_nassoc2_near->SetLineColor(kGreen+2);

  h1_dphi_cent0->Draw();
  h1_dphi_cent0_nassoc1->Draw("same");
  h1_dphi_cent0_nassoc2->Draw("same");
  h1_dphi_cent0_nassoc2_near->Draw("same");

  myText( 0.35, 0.88, kBlack, "Run24 Au+Au, 0-10%");
  myText( 0.35, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.35, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");
  myText( 0.4, 0.70, kRed, "evts w/ #it{N}_{assoc} = 1");
  myText( 0.4, 0.64, kBlue, "evts w/ #it{N}_{assoc} >= 2");
  myText( 0.4, 0.58, kGreen+2, "evts w/ #it{N}_{assoc} >= 2 in #Delta#phi < 0.8");

  tc->Print("plot/h1_dphi_cent0_nassoc.pdf");  

  // dR

  h1_dR_cent0_nassoc1->SetLineColor(kRed);
  h1_dR_cent0_nassoc2->SetLineColor(kBlue);
  h1_dR_cent0_nassoc2_near->SetLineColor(kGreen+2);

  h1_dR_cent0->Draw();
  h1_dR_cent0_nassoc1->Draw("same");
  h1_dR_cent0_nassoc2->Draw("same");
  h1_dR_cent0_nassoc2_near->Draw("same");

  myText( 0.35, 0.88, kBlack, "Run24 Au+Au, 0-10%");
  myText( 0.35, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.35, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");
  myText( 0.4, 0.70, kRed, "evts w/ #it{N}_{assoc} = 1");
  myText( 0.4, 0.64, kBlue, "evts w/ #it{N}_{assoc} >= 2");
  myText( 0.4, 0.58, kGreen+2, "evts w/ #it{N}_{assoc} >= 2 in #Delta#phi < 0.8");

  tc->Print("plot/h1_dR_cent0_nassoc.pdf");  

  //
  
  h1_dphi_cent1->GetYaxis()->SetRangeUser( 0, 200 );
  h1_dphi_cent1->Draw();
  
  myText( 0.5, 0.88, kBlack, "Run24 Au+Au, 10-30%");
  myText( 0.5, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.5, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");

  tc->Print("plot/h1_dphi_cent1.pdf");

  h1_dphi_cent1_nassoc1->SetLineColor(kRed);
  h1_dphi_cent1_nassoc2->SetLineColor(kBlue);
  h1_dphi_cent1_nassoc2_near->SetLineColor(kGreen+2);

  h1_dphi_cent1->Draw();
  h1_dphi_cent1_nassoc1->Draw("same");
  h1_dphi_cent1_nassoc2->Draw("same");
  h1_dphi_cent1_nassoc2_near->Draw("same");

  myText( 0.35, 0.88, kBlack, "Run24 Au+Au, 10-30%");
  myText( 0.35, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.35, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");
  myText( 0.4, 0.70, kRed, "evts w/ #it{N}_{assoc} = 1");
  myText( 0.4, 0.64, kBlue, "evts w/ #it{N}_{assoc} >= 2");
  myText( 0.4, 0.58, kGreen+2, "evts w/ #it{N}_{assoc} >= 2 in #Delta#phi < 0.8");
  
  tc->Print("plot/h1_dphi_cent1_nassoc.pdf");  

  gPad->SetRightMargin(0.12);

  h2_dphi_cent0->Draw("colz");

  myText( 0.35, 0.88, kBlack, "Run24 Au+Au, 10-30%");
  myText( 0.35, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.35, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");

  tc->Print("plot/h2_dphi_cent0.pdf");


  h2_dphi_cent0_near->Draw("colz");

  tc->Print("plot/h2_dphi_cent0_near.pdf");
  
  h2_dphi_cent1->Draw("colz");
  
  tc->Print("plot/h2_dphi_cent1.pdf");

  h2_eta_phi_cent0->Draw("colz");

  tc->Print("plot/h2_eta_phi_cent0.pdf");

  h2_eta_phi_cent0_near->Draw("colz");

  myText( 0.2, 0.88, kBlack, "Run24 Au+Au, 10-30%");
  myText( 0.2, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.2, 0.76, kBlack, "lead jets w/ >10.1 GeV sublead w/in #Delta#phi < 0.8");

  tc->Print("plot/h2_eta_phi_cent0_near.pdf");
  
  h2_eta_phi_cent1->Draw("colz");

  tc->Print("plot/h2_eta_phi_cent1.pdf");

  h2_eta_phi_cent1_near->Draw("colz");

  tc->Print("plot/h2_eta_phi_cent1_near.pdf");

  h2_dphi_sub_cent0->Draw("colz");
  h2_dphi_sub_cent0->ProfileX()->Draw("same");
  
  myText( 0.35, 0.88, kBlack, "Run24 Au+Au, 10-30%");
  myText( 0.35, 0.82, kBlack, "#it{p}_{T}^{lead} > 25 GeV");
  myText( 0.35, 0.76, kBlack, "inclusive #it{p}_{T}^{sublead} > 10.1 GeV");
  
  tc->Print("plot/h2_dphi_sub_cent0.pdf");

  h2_dphi_sub_cent1->Draw("colz");
  h2_dphi_sub_cent1->ProfileX()->Draw("same");

  tc->Print("plot/h2_dphi_sub_cent1.pdf");

}
