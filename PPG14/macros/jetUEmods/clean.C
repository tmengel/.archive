#include <vector>
#include <iostream>

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
const float PT2_THRES = 8.0;



void clean(
  const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v3.root",
  const std::string & outfile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root"
) 
{

  SetsPhenixStyle();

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
  float zvrtx;
  float sum_eT_all = 0;
  std::vector<float> *jet_pT = 0;
  std::vector<float> *jet_unsub_pT = 0;
  std::vector<float> *jet_unsub_E = 0;
  std::vector<float> *jet_E = 0;
  std::vector<float> *jet_phi = 0;
  std::vector<float> *jet_eta = 0;

  t->SetBranchStatus("*",0);
  t->SetBranchStatus("cent",1);
  t->SetBranchAddress("cent",&cent);
  t->SetBranchStatus("zvrtx",1);
  t->SetBranchAddress("zvrtx",&zvrtx);
  t->SetBranchStatus("sum_eT_all",1);
  t->SetBranchStatus("jet_pT",1);
  t->SetBranchStatus("jet_unsub_pT",1);
  t->SetBranchStatus("jet_unsub_E",1);
  t->SetBranchStatus("jet_E",1);
  t->SetBranchStatus("jet_phi",1);
  t->SetBranchStatus("jet_eta",1);
  t->SetBranchAddress("sum_eT_all",&sum_eT_all);
  t->SetBranchAddress("jet_pT",&jet_pT);
  t->SetBranchAddress("jet_unsub_pT",&jet_unsub_pT);
  t->SetBranchAddress("jet_unsub_E",&jet_unsub_E);
  t->SetBranchAddress("jet_E",&jet_E);
  t->SetBranchAddress("jet_phi",&jet_phi);
  t->SetBranchAddress("jet_eta",&jet_eta);
  int NEVT = t->GetEntries();

  auto p_sumeT_cent = new TProfile("p_sumeT_cent",";Au+Au Centrality [%];#LT#Sigma #it{E}_{T}#GT", 100, 0, 100, "s" );
  // first pass
  for ( int e = 0 ; e < NEVT ; e++ ) 
  {
    if ( ( e % ( NEVT / 10 ) ) == 0 ){ std::cout << e << std::endl; }
    t->GetEntry( e );
    p_sumeT_cent -> Fill( cent, sum_eT_all );
  }

  auto fout = new TFile( outfile.c_str(), "RECREATE" );

  auto tout = new TTree("T","T");
  tout -> Branch( "cent", &cent, "cent/I" );
  tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
  tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
  tout -> Branch( "jet_pT", &jet_pT );
  tout -> Branch( "jet_unsub_pT", &jet_unsub_pT );
  tout -> Branch( "jet_unsub_E", &jet_unsub_E );
  tout -> Branch( "jet_E", &jet_E );
  tout -> Branch( "jet_phi", &jet_phi );
  tout -> Branch( "jet_eta", &jet_eta );


 int n_accepted = 0;
  for (int e = 0 ; e < NEVT ; e++ ) 
  {

    if ( ( e % ( NEVT / 10 ) ) == 0 ){ std::cout << e << std::endl; }
    
    t->GetEntry( e );

    int centbin = p_sumeT_cent -> FindBin( cent );
    if ( centbin < 1 || centbin > p_sumeT_cent->GetNbinsX() ) continue;
    float mu = p_sumeT_cent -> GetBinContent( centbin );
    float sigma = p_sumeT_cent -> GetBinError( centbin );
    if ( sum_eT_all < mu - 3.5*sigma || sum_eT_all > mu + 3.5*sigma ) continue;
    tout -> Fill();
    n_accepted++;
  }

  std::cout << " selected events = " << n_accepted << std::endl;
  std::cout << " total events = " << NEVT << std::endl;
  std::cout << " efficiency = " << (float)n_accepted / (float)NEVT << std::endl;

  fout -> cd();
  p_sumeT_cent -> Write();
  tout -> Write();
  fout -> Close();
  f -> Close();
  std::cout << " done " << std::endl;
  return;

}

