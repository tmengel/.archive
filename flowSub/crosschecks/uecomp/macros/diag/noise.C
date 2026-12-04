R__LOAD_LIBRARY(libcalo_io.so)
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfo.h>
// noise width per OHCal tower from its negative-energy side: sigma = sqrt(<E^2 | E<0>)
void noise(const char* pat){
  TChain t("T"); t.Add(pat); TowerInfoContainer *c=nullptr; t.SetBranchStatus("*",0); t.SetBranchStatus("DST#HCALOUT#TOWERINFO_CALIB_HCALOUT*",1);
  t.SetBranchAddress("DST#HCALOUT#TOWERINFO_CALIB_HCALOUT",&c);
  static double nn[24][64],s2[24][64],ntot[24][64],nz[24][64];
  for(Long64_t i=0;i<t.GetEntries();i++){ t.GetEntry(i);
    for(unsigned k=0;k<c->size();k++){ unsigned key=c->encode_key(k); int ip=c->getTowerPhiBin(key), ie=c->getTowerEtaBin(key); double e=c->get_tower_at_channel(k)->get_energy();
      ntot[ie][ip]++; if(e==0) nz[ie][ip]++; if(e<0){ nn[ie][ip]++; s2[ie][ip]+=e*e; } } }
  TFile o("noise.root","RECREATE"); TH2D h("sig","",24,0,24,64,0,64), z("zero","",24,0,24,64,0,64);
  for(int a=0;a<24;a++) for(int b=0;b<64;b++){ h.SetBinContent(a+1,b+1, nn[a][b]>0?sqrt(s2[a][b]/nn[a][b]):0); z.SetBinContent(a+1,b+1,nz[a][b]/ntot[a][b]); }
  h.Write(); z.Write();
  double all=0; int na=0; for(int a=4;a<20;a++) for(int b=0;b<64;b++){all+=h.GetBinContent(a+1,b+1); na++;} all/=na;
  printf("mean noise sigma (ieta 4-19) %.4f GeV over %lld events\n",all,t.GetEntries());
  printf("per iphi (ieta 4-19 avg), rel:"); for(int b=0;b<64;b++){ double s=0; for(int a=4;a<20;a++) s+=h.GetBinContent(a+1,b+1)/16; printf(" %d:%.2f",b,s/all);} printf("\n");
  for(auto [a,b] : std::vector<std::pair<int,int>>{{8,20},{8,21},{7,44},{13,21},{14,20},{9,45},{7,45},{7,40},{11,18}}) printf("tower (%d,%d): sigma %.4f = %.2fx, zero frac %.3f\n",a,b,h.GetBinContent(a+1,b+1),h.GetBinContent(a+1,b+1)/all,z.GetBinContent(a+1,b+1));
  std::vector<std::tuple<double,int,int>> v; for(int a=4;a<20;a++) for(int b=0;b<64;b++) v.push_back({h.GetBinContent(a+1,b+1)/all,a,b});
  std::sort(v.rbegin(),v.rend()); printf("widest:"); for(int k=0;k<15;k++) printf(" (%d,%d)%.2f",std::get<1>(v[k]),std::get<2>(v[k]),std::get<0>(v[k])); printf("\n");
}
