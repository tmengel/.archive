#ifndef __RECO_C__
#define __RECO_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <TFile.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include <atomic>
#include <mutex>

R__LOAD_LIBRARY( libmyana.so )

using RVecF = ROOT::RVec<float>;
using RVecI = ROOT::RVec<int>;

inline const double get_weight( const int pthat ) {
    const std::vector< double > k_weights  = { 3.997e+06, 64964.1, 2668.8 };
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    return ( k_weights.at(pthat_idx) / 3000000.0 );
}

inline const std::pair<double, double> get_pt_cuts( const int jetR, const int pthat ) {
    int jetr_idx = jetR - 2;
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    const std::vector< std::vector< double > > k_ptbounds = { { 10, 20.0136, 30.1734, 60 }, { 10, 20.95, 31.5259, 60 }, { 10, 21.0217, 32.1504, 60 } };
    return std::make_pair( k_ptbounds.at(jetr_idx).at(pthat_idx), k_ptbounds.at(jetr_idx).at(pthat_idx + 1) );
}

static void attach_progress(
    ROOT::RDF::RResultPtr<ULong64_t>& counter,
    const std::string& label,
    ULong64_t every = 1000000
) {
    auto n_seen = std::make_shared<std::atomic<ULong64_t>>(0);
    auto mtx    = std::make_shared<std::mutex>();

    counter.OnPartialResultSlot(every, [n_seen, mtx, label, every](unsigned int, ULong64_t&) {
        const auto n = n_seen->fetch_add(every) + every;

        std::lock_guard<std::mutex> lock(*mtx);
        std::cout << "\r[" << label << "] processed ~" << n << " events" << std::flush;
    });
}

struct JetSelection {
    RVecF pt;
    RVecF eta;
    RVecF phi;
    RVecF e;
    RVecF pt_un;
    RVecF e_un;
    RVecI old_idx;
};

static JetSelection select_jets(
    const RVecF& pt,
    const RVecF& eta,
    const RVecF& phi,
    const RVecF& e,
    const RVecF& pt_un,
    const RVecF& e_un,
    float zvrtx,
    int jetr,
    float min_pt,
    bool require_positive_e
) {
    std::vector<std::pair<int, float>> acc;

    const float R = 0.1f * jetr;
    const bool has_e     = !e.empty();
    const bool has_pt_un = !pt_un.empty();
    const bool has_e_un  = !e_un.empty();

    for (int i = 0; i < static_cast<int>(pt.size()); ++i) {
        if (pt[i] < min_pt) continue;
        if (require_positive_e && has_e && e[i] <= 0.0f) continue;
        if (!AnaUtils::accept_jet_eta(eta[i], zvrtx, R)) continue;

        acc.emplace_back(i, pt[i]);
    }

    std::sort(
        acc.begin(),
        acc.end(),
        [](const auto& a, const auto& b) {
            return a.second > b.second;
        }
    );

    JetSelection out;
    out.pt.reserve(acc.size());
    out.eta.reserve(acc.size());
    out.phi.reserve(acc.size());
    out.e.reserve(acc.size());
    out.pt_un.reserve(acc.size());
    out.e_un.reserve(acc.size());
    out.old_idx.reserve(acc.size());

    for (const auto& [i, _] : acc) {
        out.pt.push_back(pt[i]);
        out.eta.push_back(eta[i]);
        out.phi.push_back(phi[i]);

        if (has_e)     out.e.push_back(e[i]);
        if (has_pt_un) out.pt_un.push_back(pt_un[i]);
        if (has_e_un)  out.e_un.push_back(e_un[i]);

        out.old_idx.push_back(i);
    }

    return out;
}

static JetSelection select_reco_jets(
    const RVecF& pt,
    const RVecF& eta,
    const RVecF& phi,
    const RVecF& e,
    const RVecF& pt_un,
    const RVecF& e_un,
    float zvrtx,
    int jetr
) {
    return select_jets(
        pt, eta, phi,
        e, pt_un, e_un,
        zvrtx, jetr,
        8.0f,
        true
    );
}

static JetSelection select_truth_jets(
    const RVecF& pt,
    const RVecF& eta,
    const RVecF& phi,
    float zvrtx,
    int jetr
) {
    static const RVecF empty;

    return select_jets(
        pt, eta, phi,
        empty, empty, empty,
        zvrtx, jetr,
        1.0f,
        false
    );
}

static float calc_sum_eT_omit2(
    float sum_eT_all,
    const RVecF& r_e,
    const RVecF& r_eta
) {
    float out = sum_eT_all;

    if (r_e.size() > 0) {
        out -= r_e[0] / std::cosh(r_eta[0]);
    }

    if (r_e.size() > 1) {
        out -= r_e[1] / std::cosh(r_eta[1]);
    }

    return out;
}

static RVecI match_nearest_dr(
    const RVecF& src_eta,
    const RVecF& src_phi,
    const RVecF& dst_eta,
    const RVecF& dst_phi,
    const RVecI& dst_old_idx,
    int jetr
) {
    RVecI out;
    out.reserve(src_eta.size());

    const float dr_cut = 0.75f * 0.1f * jetr;

    for (std::size_t isrc = 0; isrc < src_eta.size(); ++isrc) {
        int best_match = -1;
        float best_dr = dr_cut;

        for (std::size_t idst = 0; idst < dst_eta.size(); ++idst) {
            const float dr = AnaUtils::calc_dr(
                src_eta[isrc], src_phi[isrc],
                dst_eta[idst], dst_phi[idst]
            );

            if (dr < best_dr) {
                best_dr = dr;
                best_match = dst_old_idx[idst];
            }
        }

        out.push_back(best_match);
    }

    return out;
}

static ROOT::RNode process_df(
    ROOT::RNode df,
    bool has_truth_info
) {
    if (has_truth_info) {
        return df
                .Filter([](float z) {
                    return std::abs(z) <= 60.0f;
                }, {"zvrtx"}, "abs(zvrtx) <= 60")
                .Define("weight", [](int pthat) {
                    return get_weight(pthat);
                }, {"pthat"})
                .Define("pt_sample", [](int pthat) {
                    return pthat;
                }, {"pthat"})
                .Define("rsel", select_reco_jets,
                    {
                        "rj_pt",
                        "rj_eta",
                        "rj_phi",
                        "rj_e",
                        "rj_raw_pt",
                        "rj_raw_e",
                        "zvrtx",
                        "jetR"
                    }
                )
                .Define("tsel", select_truth_jets,
                    {
                        "tj_pt",
                        "tj_eta",
                        "tj_phi",
                        "zvrtx",
                        "jetR"
                    }
                )
                .Filter([](const JetSelection& rsel) {
                    return !rsel.pt.empty();
                }, {"rsel"}, "at least one reco jet")
                .Filter([](const JetSelection& tsel) {
                    return !tsel.pt.empty();
                }, {"tsel"}, "at least one truth jet")
                .Filter([](const JetSelection& tsel, int jetr, int pthat) {
                    const auto cuts = get_pt_cuts(jetr, pthat);
                    return tsel.pt[0] >= cuts.first && tsel.pt[0] < cuts.second;
                }, {"tsel", "jetR", "pthat"}, "leading truth jet within pthat-dependent cut");
                .Define("r_pt",      [](const JetSelection& s) { return s.pt; },      {"rsel"})
                .Define("r_eta",     [](const JetSelection& s) { return s.eta; },     {"rsel"})
                .Define("r_phi",     [](const JetSelection& s) { return s.phi; },     {"rsel"})
                .Define("r_e",       [](const JetSelection& s) { return s.e; },       {"rsel"})
                .Define("r_pt_un",   [](const JetSelection& s) { return s.pt_un; },   {"rsel"})
                .Define("r_e_un",    [](const JetSelection& s) { return s.e_un; },    {"rsel"})
                .Define("r_old_idx", [](const JetSelection& s) { return s.old_idx; }, {"rsel"})
                .Define("t_pt",      [](const JetSelection& s) { return s.pt; },      {"tsel"})
                .Define("t_eta",     [](const JetSelection& s) { return s.eta; },     {"tsel"})
                .Define("t_phi",     [](const JetSelection& s) { return s.phi; },     {"tsel"})
                .Define("t_old_idx", [](const JetSelection& s) { return s.old_idx; }, {"tsel"})
                .Define("sum_eT_omit2", calc_sum_eT_omit2,
                    {
                        "sum_eT_all",
                        "r_e",
                        "r_eta"
                    }
                )
                .Define("tr_match_idx", match_nearest_dr,
                    {
                        "t_eta",
                        "t_phi",
                        "r_eta",
                        "r_phi",
                        "r_old_idx",
                        "jetR"
                    }
                )
                .Define("rt_match_idx", match_nearest_dr,
                    {
                        "r_eta",
                        "r_phi",
                        "t_eta",
                        "t_phi",
                        "t_old_idx",
                        "jetR"
                    }
                );
    } else {
        return df
                .Filter([](float z) {
                    return std::abs(z) <= 60.0f;
                }, {"zvrtx"}, "abs(zvrtx) <= 60")
                .Define("weight", []() {
                    return 1.0;
                })
                .Define("pt_sample", []() {
                    return 0;
                })
                .Define("jetR_fixed", []() {
                    return 3;
                })
                .Define("rsel", select_reco_jets,
                    {
                        "jet_pT",
                        "jet_eta",
                        "jet_phi",
                        "jet_E",
                        "jet_unsub_pT",
                        "jet_unsub_E",
                        "zvrtx",
                        "jetR_fixed"
                    }
                )
                .Filter([](const JetSelection& rsel) {
                    return !rsel.pt.empty();
                }, {"rsel"}, "at least one reco jet")
                .Define("r_pt",      [](const JetSelection& s) { return s.pt; },      {"rsel"})
                .Define("r_eta",     [](const JetSelection& s) { return s.eta; },     {"rsel"})
                .Define("r_phi",     [](const JetSelection& s) { return s.phi; },     {"rsel"})
                .Define("r_e",       [](const JetSelection& s) { return s.e; },       {"rsel"})
                .Define("r_pt_un",   [](const JetSelection& s) { return s.pt_un; },   {"rsel"})
                .Define("r_e_un",    [](const JetSelection& s) { return s.e_un; },    {"rsel"})
                .Define("sum_eT_omit2", calc_sum_eT_omit2,
                    {
                        "sum_eT_all",
                        "r_e",
                        "r_eta"
                    }
                );
    } 
    return df;
}

int run_dmc(const std::string& infile, const std::string& outfile)
{
    ROOT::EnableImplicitMT();

    ROOT::RDataFrame df0("T", infile);

    auto cols = df0.GetColumnNames();
    bool has_truth_info = std::find(cols.begin(), cols.end(), "tj_pt") != cols.end();

    for (const auto& c : cols) {
        std::cout << c << "\n";
    }

    std::cout << "has_truth_info: " << has_truth_info << std::endl;

    std::vector<std::string> cols_out = {
        "weight",
        "pt_sample",
        "cent",
        "zvrtx",
        "sum_eT_all",
        "sum_eT_omit2",
        "r_pt",
        "r_eta",
        "r_phi",
        "r_e",
        "r_pt_un",
        "r_e_un"
    };

    if (has_truth_info) {
        cols_out.insert(cols_out.end(), {
            "psi2",
            "rt_match_idx",
            "t_pt",
            "t_eta",
            "t_phi",
            "tr_match_idx"
        });
    }

    auto df_proc = process_df(df0, has_truth_info);

    auto report_proc = df_proc.Report();

    auto n_profile_pass = df_proc.Count();
    attach_progress(n_profile_pass, "profile pass");

    auto p_sum_eT_all_vs_cent = df_proc.Profile1D(
        ROOT::RDF::TProfile1DModel(
            "p_sum_eT_all_vs_cent",
            "sum_eT_omit2 vs cent;cent;<sum_eT_omit2>",
            50,
            0.0,
            100.0,
            "s"
        ),
        "cent",
        "sum_eT_omit2",
        "weight"
    );

    // Trigger first event loop: process_df cuts + profile.
    p_sum_eT_all_vs_cent.GetValue();

    std::cout << "\n\nCut-flow summary before sum_eT cut:\n";
    report_proc->Print();

    std::cout << "\nProfile pass entries: " << n_profile_pass.GetValue() << "\n";

    for (int i = 1; i <= p_sum_eT_all_vs_cent->GetNbinsX(); ++i) {
        const double cent  = p_sum_eT_all_vs_cent->GetBinCenter(i);
        const double mean  = p_sum_eT_all_vs_cent->GetBinContent(i);
        const double sigma = p_sum_eT_all_vs_cent->GetBinError(i);

        std::cout << "Cent: " << cent
                << ", <sum_eT_omit2>: " << mean
                << ", sigma: " << sigma
                << ", cut: ["
                << mean - 3.5 * sigma
                << ", "
                << mean + 3.5 * sigma
                << "]\n";
    }

    auto pass_sum_eT_cut =
        [prof = p_sum_eT_all_vs_cent.GetPtr()](
            int cent,
            float sum_eT
        ) {
            const int bin = prof->FindBin(cent);

            const double mean  = prof->GetBinContent(bin);
            const double sigma = prof->GetBinError(bin);

            if (sigma <= 0.0) return true;

            constexpr double cut_factor = 3.5;

            return sum_eT > mean - cut_factor * sigma &&
                sum_eT < mean + cut_factor * sigma;
        };

    auto df_cut = df_proc.Filter(
        pass_sum_eT_cut,
        {"cent", "sum_eT_omit2"},
        "sum_eT_all within cent-dependent 3.5 sigma cut"
    );

    auto report_final = df_cut.Report();

    auto n_snapshot_pass = df_cut.Count();
    attach_progress(n_snapshot_pass, "snapshot pass");

    ROOT::RDF::RSnapshotOptions snap_opts;
    snap_opts.fMode = "RECREATE";

    auto snap = df_cut.Snapshot("T", outfile, cols_out, snap_opts);

    // Trigger second event loop: process_df cuts + sum_eT cut + snapshot.
    snap.GetValue();

    std::cout << "\n\nCut-flow summary after sum_eT cut:\n";
    report_final->Print();

    std::cout << "\nSnapshot entries: " << n_snapshot_pass.GetValue() << "\n";

    TFile fout(outfile.c_str(), "UPDATE");
    p_sum_eT_all_vs_cent->Write("", TObject::kOverwrite);
    fout.Close();

    return 0;
}





int run( const std::string outdir = "output" ) {
    
    if ( !outdir.empty() ) gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    
    std::string infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root";
    auto basename = cppBash::basename( infile , true );
    std::string outfile;
    if ( !outdir.empty() ) outfile = Form("%s.root", basename.c_str() );
    else outfile = Form("%s/%s.root", outdir.c_str(), basename.c_str() );
    run_dmc( infile, outfile );

    infile = "/sphenix/user/tmengel/JetBackgroundSub/calov2/merged_samps/run31_flow0_R03.root";
    basename = cppBash::basename( infile , true );
    if ( !outdir.empty() ) outfile = Form("%s.root", basename.c_str() );
    else outfile = Form("%s/%s.root", outdir.c_str(), basename.c_str() );
    run_dmc( infile, outfile );

    return 0;
}

#endif
