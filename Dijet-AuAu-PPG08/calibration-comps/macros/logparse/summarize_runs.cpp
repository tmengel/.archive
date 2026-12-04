// summarize_runs.cc
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

struct Totals {
  int run = -1;
  long long n_entries = 0;
  long long n_success = 0;
  long long sum_summary = 0;
  long long sum_trigger = 0;
  long long sum_leadjet = 0;
  long long sum_missingseb = 0;
  long long sum_minbias = 0;
  long long sum_zvertex = 0;
  long long sum_nEvents = 0; // denominator aggregated
  long long sum_nGood   = 0; // numerator aggregated
  long long n_failed = 0;
  long long n_summary_failed = 0;
};

static void accumulate_file(const std::string& path,
                            std::unordered_map<int, Totals>& by_run,
                            std::vector<std::string>& good_files,
                            std::vector<std::string>& bad_files)
{
  TFile f(path.c_str(), "READ");
  if (f.IsZombie()) {
    std::cerr << "WARN: cannot open " << path << "\n";
    bad_files.push_back(path);
    return;
  }
  TTree* t = static_cast<TTree*>(f.Get("logs_filtered"));
  if (!t) {
    std::cerr << "WARN: tree 'logs_filtered' not found in " << path << "\n";
    bad_files.push_back(path);
    return;
  }

  // Branch buffers
  std::string* filename = nullptr;
  std::string* input = nullptr;
  std::string* output = nullptr;
  int run = -1, segment = -1;
  int pass_summary = -1, pass_trigger = -1, pass_leadjet = -1;
  int pass_missingseb = -1, pass_minbias = -1, pass_zvertex = -1;
  bool jobsuccess = false;
  Long64_t nEvents = -1, nGood = -1;

  t->SetBranchAddress("filename", &filename);
  t->SetBranchAddress("input", &input);
  t->SetBranchAddress("output", &output);
  t->SetBranchAddress("run", &run);
  t->SetBranchAddress("segment", &segment);
  t->SetBranchAddress("pass_summary", &pass_summary);
  t->SetBranchAddress("pass_trigger", &pass_trigger);
  t->SetBranchAddress("pass_leadjet", &pass_leadjet);
  t->SetBranchAddress("pass_missingseb", &pass_missingseb);
  t->SetBranchAddress("pass_minbias", &pass_minbias);
  t->SetBranchAddress("pass_zvertex", &pass_zvertex);
  t->SetBranchAddress("jobsuccess", &jobsuccess);
  // newly added in per-run writer:
  if (t->GetBranch("nEvents")) t->SetBranchAddress("nEvents", &nEvents);
  if (t->GetBranch("nGood"))   t->SetBranchAddress("nGood",   &nGood);

  const Long64_t N = t->GetEntries();
  for (Long64_t i = 0; i < N; ++i) {
    t->GetEntry(i);

    Totals& tot = by_run[run];
    if (tot.run < 0) tot.run = run;

    tot.n_entries += 1;
    if (jobsuccess) {
      tot.n_success += 1;
      if (output) good_files.push_back(*output);
    } else {
      if (input) bad_files.push_back(*input);
      
    }
    if (!jobsuccess) {
      tot.n_failed += 1;
      if (pass_summary >= 0)
      {
        tot.n_summary_failed += pass_summary;
      }
    }
    else  {
      if (pass_summary    >= 0) tot.sum_summary    += pass_summary;
      if (pass_trigger    >= 0) tot.sum_trigger    += pass_trigger;
      if (pass_leadjet    >= 0) tot.sum_leadjet    += pass_leadjet;
      if (pass_missingseb >= 0) tot.sum_missingseb += pass_missingseb;
      if (pass_minbias    >= 0) tot.sum_minbias    += pass_minbias;
      if (pass_zvertex    >= 0) tot.sum_zvertex    += pass_zvertex;

      if (nEvents >= 0) tot.sum_nEvents += nEvents;
      if (nGood   >= 0) tot.sum_nGood   += nGood;
    }

  }
}

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr <<
      "Usage:\n  " << argv[0] << " OUTDIR SUMMARY_ROOT\n"
      "Example:\n  " << argv[0] << " runs runs/run_totals.root\n";
    return 1;
  }

  const std::string outdir  = argv[1];
  const std::string outroot = argv[2];

  if (!fs::exists(outdir) || !fs::is_directory(outdir)) {
    std::cerr << "ERROR: not a directory: " << outdir << "\n";
    return 2;
  }

  std::unordered_map<int, Totals> by_run;
  std::vector<std::string> good_files;
  std::vector<std::string> bad_files;

  size_t n_files = 0;
  for (const auto& de : fs::directory_iterator(outdir)) {
    if (!de.is_regular_file()) continue;
    if (de.path().extension() == ".root") {
      accumulate_file(de.path().string(), by_run, good_files, bad_files);
      ++n_files;
    }
  }
  if (n_files == 0) {
    std::cerr << "ERROR: no .root files in " << outdir << "\n";
    return 3;
  }

  // Write summary ROOT
  TFile fout(outroot.c_str(), "RECREATE");
  if (fout.IsZombie()) {
    std::cerr << "ERROR: cannot create " << outroot << "\n";
    return 4;
  }

  // Branch buffers for per-run totals
  int   b_run = -1;
  long long b_n_entries = 0, b_n_success = 0;
  long long b_sum_summary = 0, b_sum_trigger = 0, b_sum_leadjet = 0;
  long long b_sum_missingseb = 0, b_sum_minbias = 0, b_sum_zvertex = 0;
  long long b_sum_nEvents = 0, b_sum_nGood = 0;
  long long b_n_failed = 0, b_n_summary_failed = 0;

  TTree* tt = new TTree("run_totals", "Aggregated totals per run");
  tt->Branch("run", &b_run, "run/I");
  tt->Branch("n_entries", &b_n_entries, "n_entries/L");
  tt->Branch("n_success", &b_n_success, "n_success/L");
  tt->Branch("n_failed", &b_n_failed, "n_failed/L");
  tt->Branch("n_summary_failed", &b_n_summary_failed, "n_summary_failed/L");
  tt->Branch("sum_summary", &b_sum_summary, "sum_summary/L");
  tt->Branch("sum_trigger", &b_sum_trigger, "sum_trigger/L");
  tt->Branch("sum_leadjet", &b_sum_leadjet, "sum_leadjet/L");
  tt->Branch("sum_missingseb", &b_sum_missingseb, "sum_missingseb/L");
  tt->Branch("sum_minbias", &b_sum_minbias, "sum_minbias/L");
  tt->Branch("sum_zvertex", &b_sum_zvertex, "sum_zvertex/L");
  tt->Branch("sum_nEvents", &b_sum_nEvents, "sum_nEvents/L");
  tt->Branch("sum_nGood",   &b_sum_nGood,   "sum_nGood/L");


  // Grand totals as TNamed
  long long grand_nEntries = 0, grand_nSuccess = 0, grand_nEvents = 0, grand_nGood = 0;
  long long grand_total_missingseb = 0; // just to suppress unused variable warning
  long long grand_total_minbias = 0;
  long long grand_total_zvertex = 0;
  long long grand_total_leadjet = 0;
  long long grand_total_trigger = 0;
  long long grand_total_summary = 0;
  long long grand_n_failed = 0;
  long long grand_n_summary_failed = 0;
  // print run-wise summary to txt file
  std::ofstream summary_txt("run_summary.txt");
  summary_txt << "Run Summary\n";
  summary_txt << "====================\n";
  
  for (auto& kv : by_run) {
    const Totals& t = kv.second;


    b_run           = t.run;
    
    b_n_entries     = t.n_entries;
    b_n_success     = t.n_success;
    b_sum_summary   = t.sum_summary;
    b_sum_trigger   = t.sum_trigger;
    b_sum_leadjet   = t.sum_leadjet;
    b_sum_missingseb= t.sum_missingseb;
    b_sum_minbias   = t.sum_minbias;
    b_sum_zvertex   = t.sum_zvertex;
    b_sum_nEvents   = t.sum_nEvents;
    b_sum_nGood     = t.sum_nGood;
    tt->Fill();

    grand_nEntries += t.n_entries;
    grand_nSuccess += t.n_success;
    grand_nEvents  += t.sum_nEvents;
    grand_nGood    += t.sum_nGood;
    grand_total_summary    += t.sum_summary;
    grand_total_trigger    += t.sum_trigger;
    grand_total_leadjet    += t.sum_leadjet;
    grand_total_missingseb += t.sum_missingseb;
    grand_total_minbias    += t.sum_minbias;
    grand_total_zvertex    += t.sum_zvertex;
    grand_n_failed += t.n_failed;
    grand_n_summary_failed += t.n_summary_failed;

    summary_txt << "Run : " << t.run << "\n";
    summary_txt << "  Segments processed (success, failed, frac) : "
                << t.n_success << ", " << t.n_failed << ", "
                << (t.n_entries > 0 ? (double)t.n_success / t.n_entries : 0.0) << "\n";
    summary_txt << "  Events processed (success, failed, frac) : "
                << t.sum_nGood << ", " << (t.sum_nEvents - t.sum_nGood) << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_nGood / t.sum_nEvents : 0.0) << "\n";
    summary_txt << "  Events accepted (total , frac )   : "
                << t.sum_nGood << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_nGood / t.sum_nEvents : 0.0) << "\n";
    summary_txt << "  Cut flow (summary, trigger, leadjet, missingseb, minbias, zvertex) : "
                << t.sum_summary << ", "
                << t.sum_trigger << ", "
                << t.sum_leadjet << ", "
                << t.sum_missingseb << ", "
                << t.sum_minbias << ", "
                << t.sum_zvertex << "\n";
    summary_txt << "  Cut flow fractions (summary, trigger, leadjet, missingseb, minbias, zvertex) : "
                << (t.sum_nEvents > 0 ? (double)t.sum_summary / t.sum_nEvents : 0.0) << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_trigger / t.sum_nEvents : 0.0) << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_leadjet / t.sum_nEvents : 0.0) << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_missingseb / t.sum_nEvents : 0.0) << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_minbias / t.sum_nEvents : 0.0) << ", "
                << (t.sum_nEvents > 0 ? (double)t.sum_zvertex / t.sum_nEvents : 0.0) << "\n";
    summary_txt << "--------------------\n";


    // std::cerr << "Run " << t.run
    //           << ": segments=" << t.n_entries
    //           << ", success=" << t.n_success
    //           << ", failed=" << t.n_failed

    //           << ", Events_failed=" << t.n_summary_failed
    //           << ", Events_proc=" << t.sum_nEvents
    //           << ", Events_passed=" << t.sum_nGood
    //           << " (Summary=" << t.sum_summary
    //           << ", Trigger=" << t.sum_trigger
    //           << ", LeadJet=" << t.sum_leadjet
    //           << ", MissingSEB=" << t.sum_missingseb
    //           << ", MinBias=" << t.sum_minbias
    //           << ", ZVertex=" << t.sum_zvertex
    //           << ")"
    //           << "\n";
  }

  // Write grand totals as metadata
  TNamed("grand_nEntries", std::to_string(grand_nEntries).c_str()).Write();
  TNamed("grand_nSuccess", std::to_string(grand_nSuccess).c_str()).Write();
  TNamed("grand_nEvents",  std::to_string(grand_nEvents).c_str()).Write();
  TNamed("grand_nGood",    std::to_string(grand_nGood).c_str()).Write();

  fout.Write();
  fout.Close();

  summary_txt << "====================\n";
  summary_txt << "Grand totals:\n";
  summary_txt << "  Segments processed (total, success, failed, frac) : "
                << grand_nEntries << ", "
                << grand_nSuccess << ", "
                << grand_n_failed << ", "
                << (grand_nEntries > 0 ? (double)grand_nSuccess / grand_nEntries : 0.0) << "\n";
  summary_txt << "  Events processed (total, success, failed, frac) : "
                << grand_nEvents << ", "
                << grand_nGood << ", "
                << (grand_n_summary_failed) << ", " 
                << (grand_nEvents > 0 ? (double)grand_nGood / (grand_nEvents + grand_n_summary_failed) : 0.0) << "\n";
  summary_txt << "  Events accepted (total , frac )   : "
                << grand_total_summary << ", "
                << (grand_nEvents > 0 ? (double)grand_nGood / grand_nEvents : 0.0) << "\n";
  summary_txt << "  Cut flow (summary, trigger, leadjet, missingseb, minbias, zvertex) : "
                << grand_total_summary << ", "
                << grand_total_trigger << ", "
                << grand_total_leadjet << ", "    
                << grand_total_missingseb << ", "
                << grand_total_minbias << ", "
                << grand_total_zvertex << "\n";
  summary_txt << "  Cut flow fractions (summary, trigger, leadjet, missingseb minbias, zvertex) : "
                << (grand_nEvents > 0 ? (double)grand_total_summary / grand_nEvents : 0.0) << ", "
                << (grand_nEvents > 0 ? (double)grand_total_trigger / grand_nEvents : 0.0) << ", "
                << (grand_nEvents > 0 ? (double)grand_total_leadjet / grand_nEvents : 0.0) << ", "
                << (grand_nEvents > 0 ? (double)grand_total_missingseb / grand_nEvents : 0.0) << ", "
                << (grand_nEvents > 0 ? (double)grand_total_minbias / grand_nEvents : 0.0) << ", "
                << (grand_nEvents > 0 ? (double)grand_total_zvertex / grand_nEvents : 0.0) << "\n";
  summary_txt << "====================\n";


  
  // std::cerr << "Grand totals: "
  //           << "Entries=" << grand_nEntries
  //           << ", Success=" << grand_nSuccess
  //           << ", Failed=" << grand_n_failed
  //           << ", Events_proc=" << grand_nEvents
  //           << ", Events_passed=" << grand_nGood
  //           << " (Summary=" << grand_total_summary
  //           << ", Trigger=" << grand_total_trigger
  //           << ", LeadJet=" << grand_total_leadjet
  //           << ", MissingSEB=" << grand_total_missingseb
  //           << ", MinBias=" << grand_total_minbias
  //           << ", ZVertex=" << grand_total_zvertex
  //           << ")\n";

  // Good/bad lists next to the ROOT
  const std::string good_dst = std::string(outroot).substr(0, outroot.size()-5) + ".good.txt";
  const std::string bad_dst  = std::string(outroot).substr(0, outroot.size()-5) + ".bad.txt";
  {
    std::ofstream good(good_dst);
    for (auto& g : good_files) good << g << "\n";
  }
  {
    std::ofstream bad(bad_dst);
    for (auto& b : bad_files) bad << b << "\n";
  }

  std::cerr << "Summarized " << by_run.size() << " runs from " << n_files
            << " files -> " << outroot << "\n"
            << "Good outputs: " << good_dst << "\n"
            << "Bad inputs:   " << bad_dst  << "\n";
  return 0;
}
