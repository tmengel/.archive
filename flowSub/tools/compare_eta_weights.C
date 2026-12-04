// compare_eta_weights.C -- how well each rho eta-weight mode reproduces the truth-proxy UE.
//
// Reads RhoSubDebug histogram files (one per configuration, e.g. eta_weights = file / flat /
// strip / regional) and prints, per calorimeter layer and eta ring:
//   truth   <E_tower> of towers farther than dR = 1 from every truth jet (p_truthue_vs_ieta)
//   ratio   <removed by path 1> / truth                              (p_rmMULT / p_truthue)
//   spread  event-by-event RMS of (removed - truth), in units of truth (p_dMULT, option "s")
// and a per-layer summary: overall ratio (sum over rings), RMS over rings of (ratio - 1), and
// the mean spread. The spread includes the truth proxy's own noise, which is the same for every
// file run on the same events, so compare it between files rather than reading it absolutely.
// For an iterative file, add ":sub1" after the file name to use path B (p_rmSUB1 / p_dSUB1).
//
//   root -b -q 'tools/compare_eta_weights.C("a.root:file,b.root:strip,c.root:regional,d.root:iter:sub1")'
#include <TFile.h>
#include <TNamed.h>
#include <TProfile.h>
#include <TString.h>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

void compare_eta_weights(const char *spec)
{
  struct Entry { std::string file, label; bool pathB; TFile *f; };
  std::vector<Entry> in;
  TString s(spec);
  auto *toks = s.Tokenize(",");
  for (int i = 0; i < toks->GetEntries(); ++i)
  {
    TString t = static_cast<TNamed *>(toks->At(i))->GetName();
    auto *parts = t.Tokenize(":");
    Entry e{parts->At(0)->GetName(), parts->GetEntries() > 1 ? parts->At(1)->GetName() : parts->At(0)->GetName(),
            parts->GetEntries() > 2 && TString(parts->At(2)->GetName()) == "sub1", nullptr};
    e.f = TFile::Open(e.file.c_str());
    if (!e.f || e.f->IsZombie()) { std::cout << "cannot open " << e.file << std::endl; return; }
    in.push_back(e);
  }

  const char *lay[3] = {"emcal", "ihcal", "ohcal"};
  for (int l = 0; l < 3; ++l)
  {
    std::cout << "\n==== " << lay[l] << " ====  ratio = removed / truth-proxy UE, spread = RMS(removed - truth) / truth\n";
    printf("%5s %9s", "ieta", "truth");
    for (auto &e : in) { printf(" | %-15.15s", e.label.c_str()); }
    printf("\n");
    std::vector<double> sum_rm(in.size(), 0), sum_t(in.size(), 0), ss_dev(in.size(), 0), sum_spread(in.size(), 0);
    std::vector<int> nring(in.size(), 0);
    for (int b = 1; b <= 24; ++b)
    {
      auto *t0 = static_cast<TProfile *>(in[0].f->Get(Form("p_truthue_vs_ieta_%s", lay[l])));
      printf("%5d %9.4f", b - 1, t0 ? t0->GetBinContent(b) : 0.0);
      for (size_t k = 0; k < in.size(); ++k)
      {
        auto *t = static_cast<TProfile *>(in[k].f->Get(Form("p_truthue_vs_ieta_%s", lay[l])));
        auto *r = static_cast<TProfile *>(in[k].f->Get(Form(in[k].pathB ? "p_rmSUB1_vs_ieta_%s" : "p_rmMULT_vs_ieta_%s", lay[l])));
        auto *d = static_cast<TProfile *>(in[k].f->Get(Form(in[k].pathB ? "p_dSUB1_vs_ieta_%s" : "p_dMULT_vs_ieta_%s", lay[l])));
        if (!t || !r || !d || t->GetBinEntries(b) == 0 || t->GetBinContent(b) == 0)
        {
          printf(" | %15s", "-");
          continue;
        }
        const double tv = t->GetBinContent(b);
        const double ratio = r->GetBinContent(b) / tv;
        const double spread = d->GetBinError(b) / std::abs(tv);
        printf(" | %6.3f  s=%5.2f", ratio, spread);
        sum_rm[k] += r->GetBinContent(b);
        sum_t[k] += tv;
        ss_dev[k] += (ratio - 1) * (ratio - 1);
        sum_spread[k] += spread;
        nring[k]++;
      }
      printf("\n");
    }
    printf("%15s", "overall ratio");
    for (size_t k = 0; k < in.size(); ++k) { printf(" | %15.3f", sum_t[k] > 0 ? sum_rm[k] / sum_t[k] : 0.0); }
    printf("\n%15s", "RMS(ratio-1)");
    for (size_t k = 0; k < in.size(); ++k) { printf(" | %15.3f", nring[k] ? std::sqrt(ss_dev[k] / nring[k]) : 0.0); }
    printf("\n%15s", "mean spread");
    for (size_t k = 0; k < in.size(); ++k) { printf(" | %15.3f", nring[k] ? sum_spread[k] / nring[k] : 0.0); }
    printf("\n");
  }
  for (auto &e : in)
  {
    auto *n = dynamic_cast<TNamed *>(e.f->Get("eta_weights"));
    std::cout << e.label << ": eta_weights = \"" << (n ? n->GetTitle() : "?") << "\""
              << (e.pathB ? " (path B)" : "") << "  " << e.file << "\n";
  }
}
