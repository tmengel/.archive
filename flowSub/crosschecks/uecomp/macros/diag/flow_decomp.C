// Decompose the flow residual: particle truth -> calorimeter tower v2 (all towers, truth plane) -> method
#include <TChain.h>
#include <TFile.h>
#include <TTree.h>
#include <TProfile.h>
#include <TH2D.h>
#include <cmath>
#include <cstdio>
void decomp(int first, int nseg){
  const char* C="/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/v001_10092026/mb";
  const char* D="/sphenix/tg/tg01/jets/tmengel/ppg14/towerdump/v001_10092026/mb";
  // 8 centrality classes; quantities: truth ET, truth N, tower E-weighted, tower ET-weighted, tower E>0 only, cf, iter
  const int nq=7; const char* qn[nq]={"truth ET","truth N","tower E","tower ET","tower E>0","CaloFlow","iterative"};
  TProfile* mean[nq]; TProfile* rmsd[nq]; TProfile* rmsdt[nq]; TProfile* cov[nq];
  for(int q=0;q<nq;q++){ mean[q]=new TProfile(Form("m%d",q),"",8,0,80); rmsd[q]=new TProfile(Form("r%d",q),"",8,0,80); rmsdt[q]=new TProfile(Form("t%d",q),"",8,0,80); }
  TProfile sumE("sumE","",8,0,80), noise("noise","",8,0,80);
  float geta[72],gphi[192],grad[3]; bool geo=false;
  for(int s=first;s<first+nseg;s++){
    TFile fc(Form("%s/TREE_UECOMP_mb-%05d.root",C,s)); auto*t=(TTree*)fc.Get("T"); TFile fd(Form("%s/TREE_TOWERDUMP_mb-%05d.root",D,s)); auto*d=(TTree*)fd.Get("T");
    if(!t||!d||t->GetEntries()!=d->GetEntries()) continue;
    if(!geo){auto*g=(TTree*)fd.Get("G"); g->SetBranchAddress("eta",geta); g->SetBranchAddress("phi",gphi); g->SetBranchAddress("radius",grad); g->GetEntry(0); geo=true;}
    float e[4608],zv,cent,psi[6],tE[4],tN[4],cfv[4],itv,csum[3]; int mbf,cff,itf;
    t->SetBranchStatus("*",0); for(auto b:{"centile","is_minbias","zvtx","psi_rp","hij_surf_v2_ET","hij_surf_v2_N","cf_v2_rp","cf_failure","iter_v2_rp","iter_failure","calo_sumET"}) t->SetBranchStatus(b,1);
    t->SetBranchAddress("centile",&cent); t->SetBranchAddress("is_minbias",&mbf); t->SetBranchAddress("zvtx",&zv); t->SetBranchAddress("psi_rp",psi); t->SetBranchAddress("hij_surf_v2_ET",tE); t->SetBranchAddress("hij_surf_v2_N",tN);
    t->SetBranchAddress("cf_v2_rp",cfv); t->SetBranchAddress("cf_failure",&cff); t->SetBranchAddress("iter_v2_rp",&itv); t->SetBranchAddress("iter_failure",&itf); t->SetBranchAddress("calo_sumET",csum);
    d->SetBranchAddress("e",e);
    for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); d->GetEntry(i); if(mbf!=1||!(fabs(zv)<60)||!std::isfinite(cent)) continue; const float c=100*cent; if(c>=80) continue;
      double sE=0,cE=0,sT=0,cT=0,sP=0,cP=0,n2=0; 
      for(int l=0;l<3;l++) for(int ie=0;ie<24;ie++){ const float r=grad[l]; const double etac=asinh((sinh(geta[l*24+ie])*r-zv)/r); const double ic=1/cosh(etac);
        for(int ip=0;ip<64;ip++){ float x=e[l*1536+ie*64+ip]; if(!std::isfinite(x)) continue; const double c2=cos(2*(gphi[l*64+ip]-psi[1]));
          sE+=x; cE+=x*c2; sT+=x*ic; cT+=x*ic*c2; if(x>0){sP+=x; cP+=x*c2;} if(x<0) n2+=x*x; } }
      double tw=0,tET=0,tNN=0; for(int l=0;l<3;l++) if(std::isfinite(tE[l+1])&&csum[l]>0){tw+=csum[l]; tET+=csum[l]*tE[l+1]; tNN+=csum[l]*tN[l+1];}
      if(tw<=0||sE<=0) continue; const double truth=tET/tw;
      const double v[nq]={truth,tNN/tw,cE/sE,cT/sT,cP/sP,cff?NAN:cfv[3],itf?NAN:itv};
      for(int q=0;q<nq;q++){ if(!std::isfinite(v[q])) continue; mean[q]->Fill(c,v[q]); rmsd[q]->Fill(c,(v[q]-v[2])*(v[q]-v[2])); rmsdt[q]->Fill(c,(v[q]-truth)*(v[q]-truth)); }
      sumE.Fill(c,sE); }
  }
  printf("MB, %d segments. Per 10%% class: mean v2 wrt Psi_RP | RMS of (x - tower E v2) | RMS of (x - particle truth ET)\n",nseg);
  for(int b=1;b<=8;b++){ printf("== %d-%d%%  (sum E all towers %.0f GeV)\n",10*(b-1),10*b,sumE.GetBinContent(b));
    for(int q=0;q<nq;q++) printf("   %-10s mean %.4f | vs tower %.4f | vs truth %.4f\n",qn[q],mean[q]->GetBinContent(b),sqrt(rmsd[q]->GetBinContent(b)),sqrt(rmsdt[q]->GetBinContent(b))); }
}
