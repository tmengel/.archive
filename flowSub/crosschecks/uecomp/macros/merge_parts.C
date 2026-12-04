// Merge the part files of the distributed stitching (run_stitch_chain.sh) into one file.
//
//   root -l -b -q 'merge_parts.C("<out.root>", "<dir with part_*.root>", "<xsec.txt>")'
//
// The trees are fast-merged (baskets copied, no recompression), with the maximum tree size raised so the
// > 100 GB result stays one file. "stitch_info" is rewritten: the combined cross sections plus, per sample,
// the summed kept / below / above counts and sum of weights of the parts.
#include <TFile.h>
#include <TFileMerger.h>
#include <TKey.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TString.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TTree.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

void merge_parts(const char *outfile, const char *partdir, const char *xsecfile)
{
  TTree::SetMaxTreeSize(2000000000000LL);

  std::vector<std::string> parts;
  TSystemDirectory dir("parts", partdir);
  if (TList *files = dir.GetListOfFiles())
  {
    for (TObject *o : *files)
    {
      const std::string n = o->GetName();
      if (n.rfind("part_", 0) == 0 && n.size() > 5 && n.substr(n.size() - 5) == ".root")
      {
        parts.push_back(std::string(partdir) + "/" + n);
      }
    }
  }
  std::sort(parts.begin(), parts.end());
  if (parts.empty())
  {
    std::cout << "merge_parts: no part_*.root in " << partdir << std::endl;
    return;
  }

  // per-sample counts from the parts' stitch_info lines "jetN: ... kept K, below B, above A, sum of weights W pb"
  std::map<std::string, std::vector<double>> counts;  // kept, below, above, sumw
  for (const auto &p : parts)
  {
    TFile f(p.c_str());
    auto *meta = dynamic_cast<TNamed *>(f.Get("stitch_info"));
    if (!meta)
    {
      continue;
    }
    std::istringstream in(meta->GetTitle());
    std::string line;
    while (std::getline(in, line))
    {
      if (line.rfind("jet", 0) != 0)
      {
        continue;
      }
      const std::string name = line.substr(0, line.find(':'));
      auto grab = [&line](const std::string &key)
      {
        const size_t i = line.find(key);
        return i == std::string::npos ? 0.0 : std::stod(line.substr(i + key.size()));
      };
      auto &c = counts[name];
      c.resize(4, 0);
      c[0] += grab("kept ");
      c[1] += grab("below ");
      c[2] += grab("above ");
      c[3] += grab("sum of weights ");
    }
  }

  TFileMerger merger(false, false);
  merger.SetFastMethod(true);
  merger.SetPrintLevel(0);
  if (!merger.OutputFile(outfile, "RECREATE"))
  {
    std::cout << "merge_parts: cannot open " << outfile << std::endl;
    return;
  }
  for (const auto &p : parts)
  {
    merger.AddFile(p.c_str(), false);
  }
  if (!merger.Merge())
  {
    std::cout << "merge_parts: merging failed" << std::endl;
    return;
  }

  std::ostringstream info;
  info << "distributed stitching: " << parts.size() << " parts\n";
  {
    std::ifstream xin(xsecfile);
    std::string line;
    while (std::getline(xin, line))
    {
      info << "  xsec: " << line << "\n";
    }
  }
  for (const auto &[name, c] : counts)
  {
    info << name << ": kept " << static_cast<long long>(c[0]) << ", below " << static_cast<long long>(c[1]) << ", above "
         << static_cast<long long>(c[2]) << ", sum of weights " << c[3] << " pb\n";
  }
  TFile out(outfile, "UPDATE");
  TNamed meta("stitch_info", info.str().c_str());
  meta.Write("stitch_info", TObject::kOverwrite);
  auto *t = dynamic_cast<TTree *>(out.Get("T"));
  std::cout << info.str() << "merge_parts: wrote " << outfile << " with " << (t ? t->GetEntries() : 0) << " events" << std::endl;
  out.Close();
}
