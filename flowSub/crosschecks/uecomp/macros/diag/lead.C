#include <TChain.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TFile.h>
#include <TMath.h>
#include <vector>
#include <cstdio>
// peripheral (50-80%) MB: OHCal rho seeds -> per tower: times it is the seed's leading constituent, constituent E sum, phi
void lead(const char* pat, const char* out){
  TChain T("T"); T.Add(pat); T.SetBranchStatus("*",0);
  for (auto b: {"centile","rho_con_seed","rho_con_layer","rho_con_ieta","rho_con_iphi","rho_con_e","rho_con_phi","rho_con_eta"}) T.SetBranchStatus(b,1);
  float cent; std::vector<int> *s=0,*L=0,*ie=0,*ip=0; std::vector<float> *e=0,*ph=0,*et=0;
  T.SetBranchAddress("centile",&cent); T.SetBranchAddress("rho_con_seed",&s); T.SetBranchAddress("rho_con_layer",&L);
  T.SetBranchAddress("rho_con_ieta",&ie); T.SetBranchAddress("rho_con_iphi",&ip); T.SetBranchAddress("rho_con_e",&e);
  T.SetBranchAddress("rho_con_phi",&ph); T.SetBranchAddress("rho_con_eta",&et);
  TH2D hl("hlead","",24,0,24,64,0,64), hn("hcon","",24,0,24,64,0,64), he("hE","",24,0,24,64,0,64), hph("hphi","",24,0,24,64,0,64);
  TH1D hfrac("hfrac","leading tower E / seed E",50,0,1); long nev=0;
  for(Long64_t i=0;i<T.GetEntries();i++){ T.GetEntry(i); if(cent<50||cent>80) continue; nev++;
    std::vector<int> best(64,-1); std::vector<double> sumE(64,0);
    for(size_t k=0;k<L->size();k++){ if((*L)[k]!=2) continue; int q=(*s)[k]; if(q<0||q>=64) continue;
      hn.Fill((*ie)[k],(*ip)[k]); he.Fill((*ie)[k],(*ip)[k],(*e)[k]); hph.Fill((*ie)[k],(*ip)[k],(*ph)[k]); sumE[q]+=(*e)[k];
      if(best[q]<0||(*e)[k]>(*e)[best[q]]) best[q]=k; }
    for(int q=0;q<64;q++) if(best[q]>=0){ hl.Fill((*ie)[best[q]],(*ip)[best[q]]); if(sumE[q]>0) hfrac.Fill((*e)[best[q]]/sumE[q]); } }
  TFile o(out,"RECREATE"); hl.Write(); hn.Write(); he.Write(); hph.Write(); hfrac.Write(); printf("events 50-80%%: %ld\n",nev);
}
