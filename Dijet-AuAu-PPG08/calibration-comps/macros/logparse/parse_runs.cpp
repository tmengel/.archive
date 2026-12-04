#include <TFile.h>
#include <TTree.h>

#include <fstream>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

struct Record {
  std::string filename;
  std::string input;
  std::string output;
  long nEvents = -1;   // denominator
  long nGood   = -1;   // numerator
  int run = -1;
  int segment = -1;
  int pass_summary = -1;
  int pass_trigger = -1;
  int pass_leadjet = -1;
  int pass_missingseb = -1;
  int pass_minbias = -1;
  int pass_zvertex = -1;
  bool jobsuccess = false;
};

// static std::vector<Record> parse_logs(const std::vector<std::string>& files) {
//   std::vector<Record> recs;
//   std::regex re_input(R"(Input\s+file:\s+(\S+))");
//   std::regex re_output(R"(Output\s+file:\s+(\S+))");
//   std::regex re_runseg(R"(runnumber\s*=\s*(\d+),\s*segment\s*=\s*(\d+))");
//   std::regex re_summary(R"(Events\s+Summary:\s+(\d+)\s*/\s*(\d+)\s*\()");
//   std::regex re_trigger(R"(Trigger\s+pass\s*=\s*(\d+))");
//   std::regex re_leadjet(R"(LeadJet\s+pass\s*=\s*(\d+))");
//   std::regex re_missingseb(R"(MissingSEB\s+pass\s*=\s*(\d+))");
//   std::regex re_minbias(R"(MinBias\s+pass\s*=\s*(\d+))");
//   std::regex re_zvertex(R"(ZVertex\s+pass\s*=\s*(\d+))");
//   std::regex re_success(R"(ROOT macro executed successfully)");

//   for (const auto& f : files) {
//     std::ifstream in(f);
//     if (!in.is_open()) continue;
//     Record r;
//     r.filename = f;
//     std::string line;
//     std::smatch m;
//     while (std::getline(in, line)) {
//       if (std::regex_search(line, m, re_input)) r.input = m[1];
//       else if (std::regex_search(line, m, re_output)) r.output = m[1];
//       else if (std::regex_search(line, m, re_runseg)) {
//         r.run = std::stoi(m[1].str());
//         r.segment = std::stoi(m[2].str());
//       } else if (std::regex_search(line, m, re_summary)) {
//         r.pass_summary = std::stoi(m[1].str());
//         r.nGood   = std::stol(m[1].str());
//         r.nEvents = std::stol(m[2].str());
//       } else if (std::regex_search(line, m, re_trigger)) {
//         r.pass_trigger = std::stoi(m[1].str());
//       } else if (std::regex_search(line, m, re_leadjet)) {
//         r.pass_leadjet = std::stoi(m[1].str());
//       } else if (std::regex_search(line, m, re_missingseb)) {
//         r.pass_missingseb = std::stoi(m[1].str());
//       } else if (std::regex_search(line, m, re_minbias)) {
//         r.pass_minbias = std::stoi(m[1].str());
//       } else if (std::regex_search(line, m, re_zvertex)) {
//         r.pass_zvertex = std::stoi(m[1].str());
//       } else if (std::regex_search(line, m, re_success)) {
//         r.jobsuccess = true;
//       }
//     }
//     recs.push_back(r);
//   }
//   return recs;
// }

static std::vector<Record> parse_logs(const std::vector<std::string>& files) {
  std::vector<Record> recs;

  // Correct patterns for THESE logs
  const std::regex re_processing(
      R"(Processing\s+Fun4All_AuAuJets_Skimmer\.C\([^)]*?,\s*\"([^\"]+)\",\s*\"([^\"]+)\"[^)]*\)\.\.\.)");
  const std::regex re_runseg(R"(-(\d{5,})-(\d{5,})\.root$)");
  const std::regex re_summary(R"(Events\s+Summary:\s+(\d+)\s*/\s*(\d+)\s*\()");

  const std::regex re_cut(R"(Cut:\s+([A-Za-z0-9_]+))");
  const std::regex re_pass(R"(Events\s+Passed:\s+(\d+)\s*/\s*\d+\s*\()");

  const std::regex re_success(R"(ROOT macro executed successfully\.)");

  for (const auto& f : files) {
    std::ifstream in(f);
    if (!in.is_open()) continue;

    Record r;
    r.filename = f;

    std::string line, last_nonempty, current_cut;
    std::smatch m;

    while (std::getline(in, line)) {
      std::string s = line;
      // trim:
      auto l = s.find_first_not_of(" \t\r\n");
      auto rtrim = s.find_last_not_of(" \t\r\n");
      if (l == std::string::npos) s.clear();
      else s = s.substr(l, rtrim - l + 1);
      if (!s.empty()) last_nonempty = s;

      // input/output from Processing(...) line
      if ((r.input.empty() || r.output.empty()) && std::regex_search(line, m, re_processing)) {
        r.input  = m[1].str();
        r.output = m[2].str();
        // parse run/segment from input filename tail
        if (std::regex_search(r.input, m, re_runseg)) {
          r.run     = std::stoi(m[1].str());
          r.segment = std::stoi(m[2].str());
        }
        continue;
      }

      // Events Summary: numerator/denominator
      if (r.pass_summary < 0 && std::regex_search(line, m, re_summary)) {
        r.pass_summary = std::stoi(m[1].str());
        r.nGood        = std::stol(m[1].str());
        r.nEvents      = std::stol(m[2].str());
        continue;
      }

      // Enter a cut block
      if (std::regex_search(line, m, re_cut)) {
        current_cut = m[1].str(); // e.g., TriggerSelect, LeadJetCut, …
        continue;
      }

      // Events Passed inside current cut
      if (!current_cut.empty() && std::regex_search(line, m, re_pass)) {
        int v = std::stoi(m[1].str());
        if (current_cut == "TriggerSelect")         r.pass_trigger    = v;
        else if (current_cut == "LeadJetCut")       r.pass_leadjet    = v;   // <- this is your 656
        else if (current_cut == "MissingSebFilter") r.pass_missingseb = v;
        else if (current_cut == "MinBiasCut")       r.pass_minbias    = v;
        else if (current_cut == "ZVertexCut")       r.pass_zvertex    = v;
        continue;
      }
    }

    // job success from last non-empty line
    r.jobsuccess = (last_nonempty == "ROOT macro executed successfully.");
    recs.push_back(std::move(r));
  }
  return recs;
}


int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0]
              << " <outdir> <runlist> [--prefix P] [--suffix S] <logfiles...>\n";
    return 1;
  }

  std::string outdir   = argv[1];
  std::string runlistf = argv[2];
  std::string prefix = "";
  std::string suffix = ".root";
  std::vector<std::string> logfiles;
  for (int i = 3; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--prefix" && i+1 < argc) prefix = argv[++i];
    else if (a == "--suffix" && i+1 < argc) suffix = argv[++i];
    else logfiles.push_back(a);
  }

  auto records = parse_logs(logfiles);

  std::ifstream runin(runlistf);
  if (!runin.is_open()) {
    std::cerr << "Failed to open runlist " << runlistf << "\n";
    return 1;
  }

  int runnum;
  while (runin >> runnum) {
    if (runnum <= 0) continue;
    std::string outfile = outdir + "/" + prefix + std::to_string(runnum) + suffix;
    TFile fout(outfile.c_str(), "RECREATE");

    // branch buffers
    std::string b_filename, b_input, b_output;
    int b_run = -1, b_segment = -1, b_pass_summary = -1, b_pass_trigger = -1, b_pass_leadjet = -1;
    int b_pass_missingseb = -1, b_pass_minbias = -1, b_pass_zvertex = -1;
    bool b_jobsuccess = false;
    Long64_t b_nEvents = -1, b_nGood = -1;

    TTree* t = new TTree("logs_filtered", "Logs for this run");
    t->Branch("filename", &b_filename);
    t->Branch("input",    &b_input);
    t->Branch("output",   &b_output);
    t->Branch("run",             &b_run, "run/I");
    t->Branch("segment",         &b_segment, "segment/I");
    t->Branch("pass_summary",    &b_pass_summary, "pass_summary/I");
    t->Branch("pass_trigger",    &b_pass_trigger, "pass_trigger/I");
    t->Branch("pass_leadjet",    &b_pass_leadjet, "pass_leadjet/I");
    t->Branch("pass_missingseb", &b_pass_missingseb, "pass_missingseb/I");
    t->Branch("pass_minbias",    &b_pass_minbias, "pass_minbias/I");
    t->Branch("pass_zvertex",    &b_pass_zvertex, "pass_zvertex/I");
    t->Branch("jobsuccess",      &b_jobsuccess, "jobsuccess/O");
    t->Branch("nEvents",         &b_nEvents, "nEvents/L");
    t->Branch("nGood",           &b_nGood,   "nGood/L");

    long long this_run_nEvents = 0, this_run_nGood = 0;
    for (const auto& r : records) {
      if (r.run != runnum) continue;
      b_filename = r.filename;
      b_input    = r.input;
      b_output   = r.output;
      b_run      = r.run;
      b_segment  = r.segment;
      b_pass_summary    = r.pass_summary;
      b_pass_trigger    = r.pass_trigger;
      b_pass_leadjet    = r.pass_leadjet;
      b_pass_missingseb = r.pass_missingseb;
      b_pass_minbias    = r.pass_minbias;
      b_pass_zvertex    = r.pass_zvertex;
      b_jobsuccess      = r.jobsuccess;
      b_nEvents         = r.nEvents;
      b_nGood           = r.nGood;
      this_run_nEvents += r.nEvents;
      this_run_nGood   += r.nGood;
      t->Fill();
    }

    fout.Write();
    fout.Close();
  }
  return 0;
}
