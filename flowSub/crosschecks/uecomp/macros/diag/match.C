R__LOAD_LIBRARY(libcalo_io.so)
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfo.h>
// same segment: tree constituent E of OHCal tower (a,b) vs DST TOWERINFO_CALIB_HCALOUT E, event by event
void match(const char* tree, const char* dst){
  TFile ft(tree); auto*T=(TTree*)ft.Get("T"); int evt; float cent; std::vector<int> *L=0,*ie=0,*ip=0; std::vector<float> *e=0;
  T->SetBranchStatus("*",0); for(auto b:{"evt","centile","rho_con_layer","rho_con_ieta","rho_con_iphi","rho_con_e"}) T->SetBranchStatus(b,1);
  T->SetBranchAddress("evt",&evt); T->SetBranchAddress("centile",&cent); T->SetBranchAddress("rho_con_layer",&L); T->SetBranchAddress("rho_con_ieta",&ie); T->SetBranchAddress("rho_con_iphi",&ip); T->SetBranchAddress("rho_con_e",&e);
  TFile fd(dst); auto*D=(TTree*)fd.Get("T"); TowerInfoContainer*c=nullptr; D->SetBranchStatus("*",0); D->SetBranchStatus("DST#HCALOUT#TOWERINFO_CALIB_HCALOUT*",1); D->SetBranchAddress("DST#HCALOUT#TOWERINFO_CALIB_HCALOUT",&c);
  printf("tree %lld entries, dst %lld\n",T->GetEntries(),D->GetEntries());
  int nshow=0, nmatch=0, nmis=0;
  for(Long64_t i=0;i<T->GetEntries() && i<D->GetEntries();i++){ T->GetEntry(i); D->GetEntry(i);
    std::map<std::pair<int,int>,double> dE; for(unsigned k=0;k<c->size();k++){unsigned key=c->encode_key(k); dE[{(int)c->getTowerEtaBin(key),(int)c->getTowerPhiBin(key)}]=c->get_tower_at_channel(k)->get_energy();}
    for(size_t k=0;k<L->size();k++) if((*L)[k]==2){ double d=dE[{(*ie)[k],(*ip)[k]}]; if(fabs(d-(*e)[k])<1e-4) nmatch++; else { nmis++; if(nshow<12){ printf("entry %lld evt %d (%d,%d) tree %.4f dst %.4f\n",i,evt,(*ie)[k],(*ip)[k],(*e)[k],d); nshow++; } } }
  }
  printf("constituents matching DST by entry index: %d, mismatching %d\n",nmatch,nmis);
}
