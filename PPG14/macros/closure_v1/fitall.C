#ifndef __DPHI_C__
#define __DPHI_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>
#include <iostream>

#include <algorithm>
#include <iostream>
#include <vector>

R__LOAD_LIBRARY( libmyana.so )


const double CENT_BINS[]  = { 0, 10 , 30 , 50 , 100 };
const double PT_BINS[]    = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
const int    NCENT_BINS   = sizeof(CENT_BINS) / sizeof(double) - 1;
const int    NPT_BINS     = sizeof(PT_BINS) / sizeof(double) - 1;

const double PT1_START = 17.4; 
const double PT2_START = 8.4; 

const int    NDPHI_BINS  = 16;
const std::pair<double, double> DPHI_RANGE = { 0.0, TMath::Pi() };
const std::pair<double, double> ZYAM_RANGE = { 0.8, 2.5 };
const std::pair<double, double> FIT_RANGE = { 0.0, 2.5 };
const std::pair<double, double> SIG_RANGE = { (7.0/8.0)*TMath::Pi(), TMath::Pi() };

const double FIT_WIDTH        = FIT_RANGE.second - FIT_RANGE.first;
const double SIG_WIDTH        = SIG_RANGE.second - SIG_RANGE.first;
const double ZYAM_WIDTH       = ZYAM_RANGE.second - ZYAM_RANGE.first;
const double DPHI_WIDTH       = DPHI_RANGE.second - DPHI_RANGE.first;

const double BIN_WIDTH        = DPHI_WIDTH / NDPHI_BINS;
const double BINS_IN_FIT      = FIT_WIDTH / BIN_WIDTH;
const double BINS_IN_SIG      = SIG_WIDTH / BIN_WIDTH;
const double BINS_IN_ZYAM     = ZYAM_WIDTH / BIN_WIDTH;
const double BINS_IN_DPHI     = DPHI_WIDTH / BIN_WIDTH;

struct Yield {
    int nbins;
    double yield;
    double error;
};
struct Yields {
    Yield fit  {0, 0, 0};
    Yield zyam {0, 0, 0};
    Yield sig  {0, 0, 0};
    Yield full {0, 0, 0};
};
inline Yield getYield( TH1D* h, double y1, double y2) {
    const int bin1 = std::max(1, h->FindBin(std::min(y1, y2)));
    const int bin2 = std::min(h->GetNbinsX(), h->FindBin(std::max(y1, y2)));
    double err = 0;
    const double y = h->IntegralAndError(bin1, bin2, err);
    return {bin2 - bin1 + 1, y, err};
}
inline Yields getAllYields( TH1D* h) {
    return {
        getYield(h, FIT_RANGE.first, FIT_RANGE.second),
        getYield(h, ZYAM_RANGE.first, ZYAM_RANGE.second),
        getYield(h, SIG_RANGE.first, SIG_RANGE.second),
        getYield(h, DPHI_RANGE.first, DPHI_RANGE.second)
    };
}
double flowFunc(double* x, double* par) {
    const double phi = x[0];
    const double N   = par[0];
    const double v2  = par[1];
    const double v3  = par[2];
    return N * (1 + 2*v2*cos(2*phi) + 2*v3*cos(3*phi));
}
TF1* initFitFunc(const char* name, bool constant_only, double n0) {
    auto* f = new TF1(name, flowFunc, 0, TMath::Pi(), 3);
    f->SetParNames("N", "v2", "v3");
    f->SetParLimits(1, 0.0, 0.5);
    f->SetParLimits(2, 0.0, 0.5);
    f->SetParameters( 1.0, 0.01, 0.01);

    if (constant_only) {
        f->FixParameter(1, 0.0);
        f->FixParameter(2, 0.0);
    }
    return f;
}
inline TH1D* safeGetClone(TFile* f, const std::string& name, const std::string& newname) {
    auto* obj = f->Get(name.c_str());
    if (!obj) {
        std::cerr << "Missing histogram: " << name << std::endl;
        return nullptr;
    }
    return (TH1D*)obj->Clone(newname.c_str());
}

inline std::string cent_pt1_pt2_str(int icent, int ipt1, int jpt2)
{
    const int i  = std::clamp(icent, 0, (int)NCENT_BINS - 2);
    const int ip = std::clamp(ipt1, 0, (int)NPT_BINS - 2);
    const int jp = std::clamp(jpt2, 0, (int)NPT_BINS - 2);

    return Form("cent_%d-%d_pt1_%d-%d_pt2_%d-%d",
        (int)CENT_BINS[i],  (int)CENT_BINS[i+1],
        (int)PT_BINS[ip],   (int)PT_BINS[ip+1],
        (int)PT_BINS[jp],   (int)PT_BINS[jp+1]
    );
}
inline std::string get_sumet( const std::string & histbase, int icent, int ipt1 )
{
    const int i = std::clamp(icent, 0, (int)NCENT_BINS - 2);
    const int ip = std::clamp(ipt1, 0, (int)NPT_BINS - 2);
    std::string centstr = Form("cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
    std::string ptstr = Form("pt_%d-%dMeV", (int)PT_BINS[ip], (int)PT_BINS[ip+1] );
    return Form("%s_%s_%s", histbase.c_str(), centstr.c_str(), ptstr.c_str() );
}
inline std::string get_dphiname( const std::string & histbase, int icent, int ipt1, int jpt2 , const std::string & suffix = "all" )
{
    std::string centstr = Form("cent_%d-%d", (int)CENT_BINS[ icent ], (int)CENT_BINS[ icent + 1 ] );
    std::string  ptstr  = Form("pt_%d-%dMeV", (int)PT_BINS[ ipt1 ], (int)PT_BINS[ ipt1 + 1 ] );
    return Form("%s_pt2bin%d_%s_%s_%s", histbase.c_str(), jpt2, suffix.c_str(), centstr.c_str(), ptstr.c_str() );
}
inline std::string cent_tag( int icent )
{
    return Form("%d-%d%%", (int)CENT_BINS[icent], (int)CENT_BINS[icent+1] );
}
inline std::string pt_tag( int ipt1 , int n = 0 )
{
    if (n == 0) return Form("%.1f #leq p_{T} < %.1f GeV", PT_BINS[ipt1], PT_BINS[ipt1+1] );
    
    return Form("%.1f #leq p_{T,%d} < %.1f GeV", PT_BINS[ipt1], n, PT_BINS[ipt1+1] );
}
inline std::string dat_tag( bool isMC )
{
    return isMC ? "HIJING + PYTHIA-8" : "Au+Au #sqrt{#it{s_{_{NN}}}} = 200 GeV";
}
inline std::string sphenix_tag( )
{
    return "#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
}

inline void fillSymmetric(TH2D* h, 
    const int ix, const int iy,
    const double value, double error = 0.0) 
{
    h->SetBinContent(ix, iy, value);
    h->SetBinError(ix, iy, error);
    h->SetBinContent(iy, ix, value);
    h->SetBinError(iy, ix, error);
}
inline void myText( const double x, const double y, const int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

inline int proc_file( const std::string & infile , const std::string & outfile , const bool isMC = false , const bool draw_result = true )
{

    std::string outdir = isMC ? "fits_mc" : "fits";
    std::string failed_dir = outdir + "/bad";
    std::string good_dir = outdir + "/good";
    std::string zyam_dir = outdir + "/zyam";
    std::string const_dir = outdir + "/const";
    std::string all_dir = outdir + "/all";
    std::string twod_dir = outdir + "/2D";

    if (draw_result) {
        gSystem -> Exec(Form("rm -rf %s", outdir.c_str()));
        gSystem -> Exec(Form("mkdir -p %s", outdir.c_str()));
        for (const auto& dir : {failed_dir, good_dir, zyam_dir, const_dir, all_dir, twod_dir}) {
            gSystem->Exec(Form("mkdir -p %s", dir.c_str()));
        }
    }

    auto* fin  = TFile::Open( infile.c_str(), "READ" );
    auto* fout = TFile::Open( outfile.c_str(), "RECREATE" );

    auto * fin_debug = TFile::Open( "/sphenix/user/tmengel/PPG14/macros/closure_v1/quality_check_signal_yield_ratios.root", "READ" );
    std::cout << "Opened input file." << std::endl;
  
    auto * cf = new TCanvas();
    cf -> cd();
    
    for (int i = 0; i < NCENT_BINS; ++i) {
        std::cout << "Processing centrality bin " << i << " (" << cent_tag(i) << ")" << std::endl;
        
        auto* h2_sig  = new TH2D(Form("h2_sig_cent%d", i),  ";pT1;pT2;Signal", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_bkg  = new TH2D(Form("h2_bkg_cent%d", i),  ";pT1;pT2;Bkg",    NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_stat = new TH2D(Form("h2_stat_cent%d", i), ";pT1;pT2;Status", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_lead = new TH2D(Form("h2_lead_cent%d", i), ";pT1;pT2;N_lead", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_chi2ndf = new TH2D(Form("h2_chi2ndf_cent%d", i), ";pT1;pT2;Chi2/NDF", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_try  = new TH2D(Form("h2_try_cent%d", i), ";pT1;pT2;Fit Try", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_truth_sig = new TH2D(Form("h2_truth_sig_cent%d", i),  ";pT1;pT2;Signal", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);
        auto* h2_ratio = new TH2D(Form("h2_ratio_cent%d", i), ";pT1;pT2;Ratio", NPT_BINS, PT_BINS, NPT_BINS, PT_BINS);

        TH1D * h1_ratio[NPT_BINS];
        TH1D * h1_ratio_debug[NPT_BINS];
        for (int ipt1 = 0; ipt1 < NPT_BINS; ++ipt1) {

            auto* h_et = safeGetClone(fin, get_sumet("h1_sumeT", i, ipt1), Form("h_et_c%d_pt%d", i, ipt1));
            if ( !h_et ){
                std::cerr << "Missing sumET histogram for cent bin " << i << " and pt1 bin " << ipt1 << ". Skipping all pt2 bins for this combination." << std::endl;
                continue;
            }

            const double n_leads = h_et->Integral();
            if ( n_leads == 0 )
            {
                std::cerr << "No leading jets found for cent bin " << i << " and pt1 bin " << ipt1 << ". Skipping all pt2 bins for this combination." << std::endl;
                continue;
            }

            h1_ratio[ipt1] = new TH1D(Form("h1_ratio_cent%d_pt%d", i, ipt1), ";pT2;Ratio", NPT_BINS, PT_BINS);
            h1_ratio_debug[ipt1] = new TH1D(Form("h1_ratio_debug_cent%d_pt%d", i, ipt1), ";pT2;Ratio Debug", NPT_BINS, PT_BINS);

            for (int jpt2 = 0; jpt2 <= ipt1; ++jpt2) {


                const auto tag = cent_pt1_pt2_str(i, ipt1, jpt2);

                auto* h_deta = (TH1D*)safeGetClone(fin,  
                    get_dphiname("h1_dphi_deta", i, ipt1, jpt2, "all"), 
                    Form("h_deta_%s", tag.c_str())); // inclusive delta eta

                auto* h_excl = (TH1D*)safeGetClone(fin,
                    get_dphiname("h1_dphi_excl", i, ipt1, jpt2, "all"),
                    Form("h_excl_%s", tag.c_str()));
              
                if ( !h_deta || !h_excl ){
                    std::cerr << "Missing histograms for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Skipping this combination." << std::endl;
                    continue;
                }

                const auto deta_yields = getAllYields(h_deta);
                const auto excl_yields = getAllYields(h_excl);
                const double n_pairs = excl_yields.full.yield;
                if ( n_pairs == 0 ) {
                    std::cerr << "No pairs found for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Skipping this combination." << std::endl;
                    continue;
                }
                
                bool do_const = ( deta_yields.fit.yield < deta_yields.fit.nbins );
                bool dont_fit = ( deta_yields.fit.yield == 0 );
                if ( dont_fit ) {
                    std::cerr << "No counts in fit range for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Skipping fitting for this combination." << std::endl;
                }

                auto * f1 = initFitFunc("f1", do_const, deta_yields.fit.yield);
                TFitResultPtr r = h_deta -> Fit(f1, "RNlQS", "", FIT_RANGE.first, FIT_RANGE.second);
                int res = r -> Status();
               
                double chi2ndf = -1;
                if ( res == 0 && f1 -> GetNDF() > 0 ) chi2ndf = r->Chi2() / r->Ndf();
                if ( chi2ndf > 10 ) { res = -1; }
               
                fillSymmetric( h2_chi2ndf, ipt1+1, jpt2+1, chi2ndf );
                bool did_fit = (res == 0);

                Yield excl_bkg{ excl_yields.sig.nbins, 0, 0 };
                Yield excl_sub{ excl_yields.sig.nbins, excl_yields.sig.yield, excl_yields.sig.error };

                auto * h_sub = (TH1D*)h_excl->Clone(Form("h1_dphi_sub_%s", tag.c_str()));
                
                TH1D * h_truth = nullptr;
                Yields truth_yields{};
                if ( isMC ) {
                    h_truth = (TH1D*)safeGetClone(fin,
                        get_dphiname("h1_dphi_excl", i, ipt1, jpt2, "matched"),
                        Form("h_truth_%s", tag.c_str()));
                    if ( h_truth ) truth_yields = getAllYields(h_truth);
                }
                
                if ( did_fit ) {
                    
                    const double zyam = excl_yields.zyam.yield / excl_yields.zyam.nbins;
                    const double f1_int = f1->Integral(ZYAM_RANGE.first, ZYAM_RANGE.second) / ZYAM_WIDTH;
                    const double int_diff = zyam - f1_int;
                    f1->SetParameter(0, f1->GetParameter(0) + int_diff);
                    
                    const double bkg_est = BINS_IN_SIG * f1->Integral(SIG_RANGE.first, SIG_RANGE.second) / SIG_WIDTH;
                    const double bkg_est_err = BINS_IN_SIG * f1->IntegralError(SIG_RANGE.first, SIG_RANGE.second,  r->GetParams(), r->GetCovarianceMatrix().GetMatrixArray()
                    ) / SIG_WIDTH;
                    
                    excl_bkg = { excl_yields.sig.nbins, bkg_est, bkg_est_err };

                    for (int b = 1; b <= h_sub->GetNbinsX(); ++b) {
                        double c = h_sub->Integral(b, b);
                        double s = (h_sub->GetXaxis()->GetBinWidth(b) / BIN_WIDTH) * f1->Integral(
                            h_sub->GetXaxis()->GetBinLowEdge(b), h_sub->GetXaxis()->GetBinUpEdge(b)) / (h_sub->GetXaxis()->GetBinUpEdge(b) - h_sub->GetXaxis()->GetBinLowEdge(b));
                        double sub = c - s;
                        h_sub->SetBinContent(b, sub);
                        double e = h_sub->GetBinError(b);
                        double ef = (h_sub->GetXaxis()->GetBinWidth(b) / BIN_WIDTH) * f1->IntegralError(
                            h_sub->GetXaxis()->GetBinLowEdge(b), h_sub->GetXaxis()->GetBinUpEdge(b),
                            r->GetParams(), r->GetCovarianceMatrix().GetMatrixArray()
                        ) / (h_sub->GetXaxis()->GetBinUpEdge(b) - h_sub->GetXaxis()->GetBinLowEdge(b));
                        double sub_err = std::sqrt(e * e + ef * ef);
                        h_sub->SetBinError(b, sub_err);
                    }
                 
                    double sig = std::max(excl_yields.sig.yield - excl_bkg.yield, 0.0);
                    double sig_err = sig == 0.0 ? 0.0 : std::sqrt(excl_yields.sig.error * excl_yields.sig.error + excl_bkg.error * excl_bkg.error);
                    excl_sub = { excl_yields.sig.nbins, sig, sig_err };   
                }

                auto h_scaled = (TH1D*)h_deta->Clone(Form("h1_dphi_deta_scaled_%s", tag.c_str()));
                h_scaled -> Scale( excl_yields.zyam.yield / deta_yields.zyam.yield );

                double ratio = 0.0 , ratio_err = 0.0;
                if ( isMC && h_truth ) {
    
                    fillSymmetric( h2_truth_sig, ipt1+1, jpt2+1, truth_yields.sig.yield, truth_yields.sig.error );
                    ratio = (truth_yields.sig.yield > 0) ? excl_sub.yield / truth_yields.sig.yield : 0.0;
                    ratio_err = (truth_yields.sig.yield > 0) ? ratio * std::sqrt( std::pow(excl_sub.error / excl_sub.yield, 2) + std::pow(truth_yields.sig.error / truth_yields.sig.yield, 2) ) : 0.0;  
                    
                    fillSymmetric( h2_ratio, ipt1+1, jpt2+1, ratio, ratio_err );
                   
                    double old_ratio = 0, old_ratio_err = 0;
                    auto * hrat_old = (TH1D*)safeGetClone(fin_debug, 
                        Form("h1_rat_%d_%d", i, ipt1),
                        Form("h_rat_old_%s", tag.c_str()));

                    if (PT_BINS[jpt2] >= PT2_START ) {
                        h1_ratio_debug[ipt1] -> SetBinContent(jpt2+1, hrat_old->GetBinContent(jpt2+1) );
                        h1_ratio_debug[ipt1] -> SetBinError(jpt2+1, hrat_old->GetBinError(jpt2+1) );
                    }
                    if ( PT_BINS[jpt2] >= PT2_START ) 
                    {
                        h1_ratio[ipt1] -> SetBinContent(jpt2+1, ratio);
                        h1_ratio[ipt1] -> SetBinError(jpt2+1, ratio_err);
                    }
                } 
                
                fillSymmetric( h2_sig, ipt1+1, jpt2+1, excl_sub.yield, excl_sub.error );
                fillSymmetric( h2_lead, ipt1+1, jpt2+1, n_leads, std::sqrt(n_leads) );
                fillSymmetric( h2_bkg, ipt1+1, jpt2+1, excl_bkg.yield, excl_bkg.error );
               
                int status = 0;
                if ( do_const ) status += 1;
                if ( res != 0 ) status = -1;

                fillSymmetric( h2_stat, ipt1+1, jpt2+1, status );

                fout -> cd();
                h_deta -> Write( Form("h1_dphi_deta_%s", tag.c_str()) );
                h_excl -> Write( Form("h1_dphi_excl_%s", tag.c_str()) );
                h_sub -> Write( Form("h1_dphi_sub_%s", tag.c_str()) );
                h_scaled -> Write( Form("h1_dphi_deta_scaled_%s", tag.c_str()) );
                if (f1) f1 -> Write( Form("f1_%s", tag.c_str()) );
                if (isMC && h_truth) h_truth->Write( Form("h1_dphi_excl_matched_%s", tag.c_str()) );
               
                bool is_empty = false;
                if (h_deta->Integral() == 0 || h_excl->Integral() == 0 || h_sub->Integral() == 0 || (isMC && h_truth && h_truth->Integral() == 0) || h_scaled->Integral() == 0) {
                    std::cout << "WARNING: Empty histogram for " << tag << ". Skipping drawing." << std::endl;
                    is_empty = true;
                }

                if ( draw_result && !is_empty )
                {
                    cf -> cd();

                    gPad -> SetRightMargin(0.05);
                    std::vector< TH1D *> to_draw = {  h_excl, h_scaled, h_sub };
                    if (isMC && h_truth) to_draw.push_back(h_truth);
                    
                    std::vector< int > _colors = { kBlack, kRed+2, kAzure -2, kMagenta + 1 };
                    std::vector< int > _markers = { kFullCircle, kFullSquare, kFullCircle, kFullDiamond };
                    std::vector< std::string > _labs = { "Unsubracted", "Inclusive |#Delta#eta|<0.8 (scaled)", "Subtracted" };
                    if (isMC && h_truth) _labs.push_back("Truth");

                    std::vector< std::string > _draw_opts = { "E1", "SAME E1", "E1 SAME" };
                    if (isMC && h_truth) _draw_opts.push_back("HIST SAME");

                    double _minv = 1e9, _maxv = -1e9;
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                        if (! to_draw[idx]) continue;
                        to_draw[idx]->SetLineColor(_colors[idx]);
                        to_draw[idx]->SetMarkerColor(_colors[idx]);
                        to_draw[idx]->SetMarkerStyle(_markers[idx]);
                        to_draw[idx]->SetMarkerSize(1.2);
                        to_draw[idx]->SetLineWidth(2);
                        to_draw[idx]->SetTitle(Form("%s;#Delta#phi;Counts", tag.c_str()));
                        for (int b = 1; b <= to_draw[idx]->GetNbinsX(); ++b) {
                            double c = to_draw[idx]->GetBinContent(b);
                            double e = to_draw[idx]->GetBinError(b);
                            if (c - e < _minv) _minv = c - e;
                            if (c + e > _maxv) _maxv = c + e;
                        }
                    }
                    // for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                    //     if (!to_draw[idx])  continue;
                    //     to_draw[idx]->GetYaxis()->SetRangeUser(_minv * 0.8, _maxv * 1.2);
                    // }
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                        if (!to_draw[idx]) continue;
                        to_draw[idx]->Draw(_draw_opts[idx].c_str());
                    }
                    if (f1)  {
                        auto * ff = (TF1*)f1->Clone(Form("ff_%s", tag.c_str()));
                        ff -> SetRange(FIT_RANGE.first, FIT_RANGE.second);
                        ff -> SetLineColor(kRed);
                        ff -> SetLineWidth(1);
                        ff -> SetLineStyle(1);
                        auto * fff = (TF1*)f1->Clone(Form("fff_%s", tag.c_str()));
                        fff -> SetRange(FIT_RANGE.second, DPHI_RANGE.second);
                        fff -> SetLineColor(kRed);
                        fff -> SetLineWidth(2);
                        fff -> SetLineStyle(2);
                        ff -> Draw("SAME");
                        fff -> Draw("SAME");                    
                    }

                    double xx = 0.2, yy = 0.88, text_size = 0.04;
                    std::vector<std::string> _tags = {
                        sphenix_tag(), dat_tag(isMC),
                        cent_tag(i), pt_tag(ipt1, 1), pt_tag(jpt2, 2)
                    };    
                    double yy_i = yy; 
                    for (const auto& t : _tags) {
                        myText(xx, yy, kBlack, t.c_str(), text_size);
                        yy -= text_size * 1.2;
                    }
                    yy = yy_i;
                    xx = 0.5;
                    
                    for (size_t idx = 0; idx < _labs.size(); ++idx) {
                    myText(xx, yy, _colors[idx], _labs[idx].c_str(), text_size);
                    yy -= text_size * 1.2;
                    }
                    if (did_fit) {
                        myText(xx, yy, kRed, Form("v_{2,2} = %.3f #pm %.3f, v_{2} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", f1->GetParameter(1), f1->GetParError(1), f1->GetParameter(2), f1->GetParError(2), chi2ndf), text_size);
                        yy -= text_size * 1.2;
                        if (isMC) {
                            myText(xx, yy, kRed, Form("Ratio (Sub/Truth) = %.2f #pm %.2f", ratio, ratio_err), text_size);
                        }
                    }
                
                    std::vector<std::string> _fit_tags = {
                        "all", 
                        Form("all/pT1_%d-%d", (int)PT_BINS[ipt1], (int)PT_BINS[ipt1+1]),
                        Form("all/cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]),
                    };
                    if ( did_fit ) _fit_tags.push_back("good");
                    else _fit_tags.push_back("bad");
                    if ( do_const ) _fit_tags.push_back("const");
                    // if ( did_zyam ) _fit_tags.push_back("zyam");
                    for (const auto& ft : _fit_tags) {
                        fout->cd();
                        gSystem -> Exec(Form("mkdir -p %s/%s", outdir.c_str(), ft.c_str()));
                        cf -> SaveAs(Form("%s/%s/fit_result_%s.pdf", outdir.c_str(), ft.c_str(), tag.c_str()) );
                    }
                    // cf -> SaveAs(Form("%s/fit_result_%s.pdf", outdir.c_str(), tag.c_str()));
                }
                

            }
            fout->cd();
            h_et->Write( Form("h1_sumeT_cent%d_pt%d", i, ipt1) );
        }//end pt1 


        if ( draw_result && isMC ) {
            cf->cd();
            gSystem -> Exec(Form("mkdir -p %s/ratio", outdir.c_str()));
            for (int ipt1 = 0; ipt1 < NPT_BINS; ++ipt1) {
                if ( PT_BINS[ipt1] < 25.0 ) continue;

                h1_ratio[ipt1]->SetTitle(";p_{T,2} (GeV); Ratio (Sub/Truth)");
                h1_ratio[ipt1]->SetMarkerStyle(kFullCircle);
                h1_ratio[ipt1]->SetMarkerColor(kBlack);
                h1_ratio[ipt1]->SetLineColor(kBlack);
                h1_ratio[ipt1]->SetMarkerSize(1.2);
                h1_ratio[ipt1]->Draw("E1");
                h1_ratio[ipt1]->GetYaxis()->SetRangeUser(0.5, 1.5 );
                h1_ratio[ipt1]->GetXaxis()->SetRangeUser(PT_BINS[0], PT_BINS[NPT_BINS]);

                // zero
                auto * line = new TLine(PT_BINS[0], 1.0, PT_BINS[NPT_BINS], 1.0);
                line -> SetLineColor(kGray+2);
                line -> SetLineStyle(2);
                line -> Draw("SAME");
                
                auto fit = new TF1("fit", "pol0", PT2_START, PT_BINS[NPT_BINS]);
                h1_ratio[ipt1]->Fit(fit, "RNQ", "", PT2_START, PT_BINS[NPT_BINS]);
                fit->SetLineColor(kRed);
                fit->SetLineStyle(2);
                fit->SetLineWidth(2);
                fit->Draw("SAME");
                // draw debug too 
                // h1_ratio_debug[ipt1]->SetMarkerStyle(kOpenCircle);
                // h1_ratio_debug[ipt1]->SetMarkerColor(kBlue);
                // h1_ratio_debug[ipt1]->SetLineColor(kBlue);
                // make alpha
                h1_ratio_debug[ipt1]->SetFillColorAlpha(kBlue, 0.3);
                h1_ratio_debug[ipt1]->SetLineColorAlpha(kBlue, 0.3);
                h1_ratio_debug[ipt1]->SetMarkerColorAlpha(kBlue, 0.3);
                h1_ratio_debug[ipt1]->SetMarkerStyle(kFullCircle);
                h1_ratio_debug[ipt1]->Draw("E1 SAME");

                myText(0.5, 0.88, kBlack, Form("%s",sphenix_tag().c_str()), 0.04);
                myText(0.5, 0.82, kBlack, Form("%s  %s", dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
                myText(0.5, 0.76, kBlack, Form("%s", pt_tag(ipt1, 1).c_str()), 0.04);
                myText(0.5, 0.70, kRed, Form("Fit: y = %.2f #pm %.2f", fit->GetParameter(0), fit->GetParError(0)), 0.04);
                // myText(0.2, 0.70, kRed, Form("y = %.2f #pm %.2f + (%.2f #pm %.2f) x", fit->GetParameter(0), fit->GetParError(0), fit->GetParameter(1), fit->GetParError(1)), 0.04);
                cf->SaveAs(Form("%s/ratio/ratio_cent%d_pt1_%d.pdf", outdir.c_str(), i, ipt1));
                delete line;
                delete fit;
            }
        }

        fout->cd();
        h2_sig->Write();
        h2_bkg->Write();
        h2_stat->Write();
        h2_lead->Write();
        h2_stat->Write();
        h2_chi2ndf->Write();
        if (isMC) {
            h2_truth_sig->Write();
            h2_ratio->Write();
        }
        
        
        if (draw_result) {
            cf->cd();
            gPad->SetRightMargin(0.15);
            h2_sig->SetTitle(Form("Signal; p_{T,1} (GeV); p_{T,2} (GeV)"));
            myText(0.2, 0.88, kBlack, Form("%s; %s; %s", sphenix_tag().c_str(), dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
            h2_sig->Draw("COLZ");
            cf->SaveAs(Form("%s/2D/signal_cent%d.pdf", outdir.c_str(), i));
            h2_bkg->SetTitle(Form("Background; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_bkg->Draw("COLZ");
            cf->SaveAs(Form("%s/2D/background_cent%d.pdf", outdir.c_str(), i));
            h2_stat->SetTitle(Form("Fit Status; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_stat->Draw("COLZ TEXT");
            cf->SaveAs(Form("%s/2D/fit_status_cent%d.pdf", outdir.c_str(), i));
            h2_lead->SetTitle(Form("N_{lead}; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_lead->Draw("COLZ");
            cf->SaveAs(Form("%s/2D/n_lead_cent%d.pdf", outdir.c_str(), i));
            h2_chi2ndf->SetTitle(Form("Chi2/NDF; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_chi2ndf->Draw("COLZ");
            cf->SaveAs(Form("%s/2D/chi2ndf_cent%d.pdf", outdir.c_str(), i));
            h2_try->SetTitle(Form("Fit Try; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_try->Draw("COLZ");
            cf->SaveAs(Form("%s/2D/fit_try_cent%d.pdf", outdir.c_str(), i));
            if (isMC) {
                h2_truth_sig->SetTitle(Form("Truth Signal; p_{T,1} (GeV); p_{T,2} (GeV)"));
                h2_truth_sig->Draw("COLZ");
                cf->SaveAs(Form("%s/2D/truth_signal_cent%d.pdf", outdir.c_str(), i));
                h2_ratio->SetTitle(Form("Ratio (Sub/Truth); p_{T,1} (GeV); p_{T,2} (GeV)"));
                h2_ratio->Draw("COLZ");
                cf->SaveAs(Form("%s/2D/ratio_cent%d.pdf", outdir.c_str(), i));
                // draw text version of ratio
                cf->cd();
                h2_ratio->SetTitle(Form("Ratio (Sub/Truth); p_{T,1} (GeV); p_{T,2} (GeV)"));
                h2_ratio->Draw("TEXT COLZ");
                cf->SaveAs(Form("%s/2D/ratio_text_cent%d.pdf", outdir.c_str(), i));
            }


        }

        delete h2_sig;
        delete h2_bkg;
        delete h2_stat;
        delete h2_lead;
        delete h2_chi2ndf;
                
    }
   
    std::cout << "Finished processing all jobs." << std::endl;
    fout->cd();
   
    fout->Close();

    fin->Close();


    std::cout << "Done\n";
    return 0;
}

int fitall()
{
    SetsPhenixStyle();
    gErrorIgnoreLevel = kWarning;
    // proc_file("/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi_v6/dr_04_grl_v4_pTmin8GeV_dphi.root", "data.root", false , true );
    proc_file("/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi_v6/run31_scaled_march24_flow0_matched_pTmin8GeV_dphi_gr.root", "sim.root", true , true );
    return 0;   
}

#endif