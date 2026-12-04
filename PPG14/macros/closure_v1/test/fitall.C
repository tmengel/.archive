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
const double PT1_START = 25.0; 
const double PT2_START = 8.4; 

const int NDPHI_BINS  = 16;
const std::pair<double, double> DPHI_RANGE = { 0.0, TMath::Pi() };
const std::pair<double, double> ZYAM_RANGE = { 0.8, 2.5 };
const std::pair<double, double> FIT_RANGE  = { 0.0, 2.5 };
const std::pair<double, double> SIG_RANGE  = { (7.0/8.0)*TMath::Pi(), TMath::Pi() };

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
    f->SetParLimits(0, 0.0, 1e5);
    f->SetParLimits(1, 0.0, 0.5);
    f->SetParLimits(2, 0.0, 0.5);
    f->SetParameters( n0, 0.1, 0.1);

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
inline void fillSymmetric(TH2D* h, const int ix, const int iy, const double value, double error = 0.0) {
    h->SetBinContent(ix, iy, value);
    h->SetBinError(ix, iy, error);
    h->SetBinContent(iy, ix, value);
    h->SetBinError(iy, ix, error);
}
inline std::string cent_pt1_pt2_str(int icent, int ipt1, int jpt2)
{
    const int i  = std::clamp(icent, 0, (int)NCENT_BINS - 1);
    const int ip = std::clamp(ipt1, 0, (int)NPT_BINS - 1);
    const int jp = std::clamp(jpt2, 0, (int)NPT_BINS - 1);

    return Form("cent_%d-%d_pt1_%d-%d_pt2_%d-%d",
        (int)CENT_BINS[i],  (int)CENT_BINS[i+1],
        (int)PT_BINS[ip],   (int)PT_BINS[ip+1],
        (int)PT_BINS[jp],   (int)PT_BINS[jp+1]
    );
}
inline std::string get_sumet( const std::string & histbase, int icent, int ipt1 )
{
    const int i = std::clamp(icent, 0, (int)NCENT_BINS - 1);
    const int ip = std::clamp(ipt1, 0, (int)NPT_BINS - 1);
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

    std::string outdir = isMC ? "fits_mc_v4" : "fits_data_v4";
    std::string all_dir = outdir + "/all";
    std::string twod_dir = outdir + "/2D";
    std::string bad_fit_dir = outdir + "/bad_fits";

    if (draw_result) {
        gSystem -> Exec(Form("rm -rf %s", outdir.c_str()));
        gSystem -> Exec(Form("mkdir -p %s", outdir.c_str()));
        for (const auto& dir : {all_dir, twod_dir, bad_fit_dir}) {
            gSystem->Exec(Form("mkdir -p %s", dir.c_str()));
        }
    }

    auto* fin  = TFile::Open( infile.c_str(), "READ" );
    auto* fout = TFile::Open( outfile.c_str(), "RECREATE" );

    auto * cf = new TCanvas();
    cf -> cd();
    
   
    double NLEADS_ARR[NCENT_BINS][NPT_BINS];
    double NPAIRS_ARR[NCENT_BINS][NPT_BINS][NPT_BINS];

    bool IS_ZERO_YIELD[NCENT_BINS][NPT_BINS][NPT_BINS];
    bool IS_CONST_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double FIT_YEILD_ARR[NCENT_BINS][NPT_BINS][NPT_BINS];

    int FIT_RES_ARR[NCENT_BINS][NPT_BINS][NPT_BINS];
    int SUB_STATUS_ARR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double CHI2NDF_ARR[NCENT_BINS][NPT_BINS][NPT_BINS];

    double PAR_PARERR_ARR[NCENT_BINS][NPT_BINS][NPT_BINS][3][2]; // [cent][pt1][pt2][par][0:val, 1:err]

    double RATIO_RATIO_ERR_ARR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // [cent][pt1][pt2][0:ratio, 1:err]

    memset( NLEADS_ARR, 0, sizeof(NLEADS_ARR) );
    memset( NPAIRS_ARR, 0, sizeof(NPAIRS_ARR) );
    memset( IS_ZERO_YIELD, false, sizeof(IS_ZERO_YIELD) );
    memset( IS_CONST_FIT, false, sizeof(IS_CONST_FIT) );
    memset( FIT_YEILD_ARR, 0, sizeof(FIT_YEILD_ARR) );
    memset( SUB_STATUS_ARR, 0, sizeof(SUB_STATUS_ARR) );
    memset( FIT_RES_ARR, 0, sizeof(FIT_RES_ARR) );
    memset( CHI2NDF_ARR, 0, sizeof(CHI2NDF_ARR) );
    memset( PAR_PARERR_ARR, 0, sizeof(PAR_PARERR_ARR) );
    memset( RATIO_RATIO_ERR_ARR, 0, sizeof(RATIO_RATIO_ERR_ARR) );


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
        TH1D * h1_sig[NPT_BINS];
        TH1D * h1_sub[NPT_BINS];
        TH1D * h1_raw[NPT_BINS];
        TH1D * h1_chi2[NPT_BINS];
       
        for (int ipt1 = 0; ipt1 < NPT_BINS; ++ipt1) {
            if ( PT_BINS[ipt1] < PT1_START ) continue;

            auto* h_et = safeGetClone(fin, get_sumet("h1_sumeT", i, ipt1), Form("h_et_c%d_pt%d", i, ipt1));
            if ( !h_et ){
                std::cerr << "Missing sumET histogram for cent bin " << i << " and pt1 bin " << ipt1 << ". Skipping all pt2 bins for this combination." << std::endl;
                continue;
            }

            const double n_leads = h_et->Integral();
            if ( n_leads == 0 ) {
                std::cerr << "No leading jets found for cent bin " << i << " and pt1 bin " << ipt1 << ". Skipping all pt2 bins for this combination." << std::endl;
                continue;
            }

            NLEADS_ARR[i][ipt1] = n_leads;

            h1_ratio[ipt1] = new TH1D(Form("h1_ratio_cent%d_pt%d", i, ipt1), ";pT2;Ratio", NPT_BINS, PT_BINS);
            h1_sig[ipt1] = new TH1D(Form("h1_sig_cent%d_pt%d", i, ipt1), ";pT2;Signal", NPT_BINS, PT_BINS);
            h1_sub[ipt1] = new TH1D(Form("h1_sub_cent%d_pt%d", i, ipt1), ";pT2;Subtracted", NPT_BINS, PT_BINS);
            h1_raw[ipt1] = new TH1D(Form("h1_raw_cent%d_pt%d", i, ipt1), ";pT2;Raw", NPT_BINS, PT_BINS);
            h1_chi2[ipt1] = new TH1D(Form("h1_chi2_cent%d_pt%d", i, ipt1), ";pT2;Chi2/NDF", NPT_BINS, PT_BINS);

            for (int jpt2 = 0; jpt2 <= ipt1; ++jpt2) {
                if ( PT_BINS[jpt2] < PT2_START ) continue;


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
                // const int counts_deta_yield = deta_yields.fit.yield;
                const auto excl_yields = getAllYields(h_excl);
                const double n_pairs = excl_yields.full.yield;
                Yield excl_bkg{ excl_yields.sig.nbins, 0, 0 };
                Yield excl_sub{ excl_yields.sig.nbins, excl_yields.sig.yield, excl_yields.sig.error };
                
                if ( n_pairs == 0 ) {
                    // std::cerr << "No pairs found for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Skipping this combination." << std::endl;
                    continue;
                }
                NPAIRS_ARR[i][ipt1][jpt2] = n_pairs;

                
                TH1D * h_truth = nullptr;
                TH1D * h_fake = nullptr;
                Yields truth_yields{};
                Yields fake_yields{};
                if ( isMC ) {
                    // TH1D * h_truth_matched_matched = (TH1D*)safeGetClone(fin,
                    //     get_dphiname("h1_dphi_excl_pt1_matched", i, ipt1, jpt2, "matched"),
                    //     Form("h_truth_matched_%s", tag.c_str()));
                    
                    // TH1D * h_truth_unmatched = (TH1D*)safeGetClone(fin,
                    //     get_dphiname("h1_dphi_excl_pt1_matched", i, ipt1, jpt2, "unmatched"),
                    //     Form("h_truth_unmatched_%s", tag.c_str()));
                    // TH1D * h_fake_matched = (TH1D*)safeGetClone(fin,
                    //     get_dphiname("h1_dphi_excl_pt1_unmatched", i, ipt1, jpt2, "matched"),
                    //     Form("h_fake_matched_%s", tag.c_str()));
                   

                    h_truth = (TH1D*)safeGetClone(fin,
                        get_dphiname("h1_dphi_excl", i, ipt1, jpt2, "matched"),
                        Form("h_truth_%s", tag.c_str()));
                    // h_truth ->Add(h_fake_matched);

                    if ( h_truth ) truth_yields = getAllYields(h_truth);
                    else {
                        std::cerr << "Missing truth histogram for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Cannot calculate truth yields for this combination." << std::endl;
                    }
                    // h_fake = (TH1D*)safeGetClone(fin,
                    //     get_dphiname("h1_dphi_excl", i, ipt1, jpt2, "unmatched"),
                    //     Form("h_fake_%s", tag.c_str()));
                    h_fake = (TH1D*)safeGetClone(fin,
                        get_dphiname("h1_dphi_excl", i, ipt1, jpt2, "unmatched"),
                        Form("h_fake_%s", tag.c_str()));
                    // h_fake->Add(h_fake_matched);
                    // h_fake->Add(h_truth_unmatched);
                    if ( h_fake ) fake_yields = getAllYields(h_fake);
                    else {
                        std::cerr << "Missing fake histogram for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Cannot calculate fake yields for this combination." << std::endl;
                    }
                }

                auto * h_sub = (TH1D*)h_excl->Clone(Form("h1_dphi_sub_%s", tag.c_str()));
                auto * h_scaled = (TH1D*)h_deta->Clone(Form("h1_dphi_deta_scaled_%s", tag.c_str()));
                auto * h_unscaled_org = (TH1D*)h_deta->Clone(Form("h1_dphi_deta_unscaled_%s", tag.c_str()));
                
                bool do_const_fit      = false;//( deta_yields.fit.yield < deta_yields.fit.nbins  );
                IS_CONST_FIT[i][ipt1][jpt2] = do_const_fit;
                FIT_YEILD_ARR[i][ipt1][jpt2] = deta_yields.fit.yield;

                bool zero_deta_yield   = ( deta_yields.fit.yield == 0.0 );
                if ( zero_deta_yield ) {
                    IS_ZERO_YIELD[i][ipt1][jpt2] = true;
                }


                int fit_res = -1;
                double chi2ndf = -1;
                bool did_fit = false, bad_chi2 = false, bad_fit = false;
                TFitResultPtr r = nullptr;
                TF1 * f1 = initFitFunc("f1", do_const_fit, deta_yields.fit.yield > 0 ? deta_yields.fit.yield : 1.0);
                TF1 * f1_org = nullptr;
                if ( !zero_deta_yield )
                {
                    // std::cout << "\t\t\tFitting with " << (do_const_fit ? "constant" : "flow") << " function for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    r = h_deta -> Fit(f1, "R0QLS", "", FIT_RANGE.first, FIT_RANGE.second);
                    
                    fit_res = r -> Status();
                    
                    did_fit = true;
                    if ( fit_res == 0 )
                    {
                        if (f1 -> GetNDF() != 0) chi2ndf = r->Chi2() / r->Ndf();
                        if ( chi2ndf > 10 ) {
                            // std::cerr << "\n\t\t\tBad fit (chi2/ndf = " << chi2ndf << ") for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                            bad_chi2 = true;
                        }
                    }
                    else {
                        // std::cout<< "Yield in fit range: " << deta_yields.fit.yield << " with " << deta_yields.fit.nbins << " bins for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                        // std::cout << "\t\t\tFit failed (status = " << fit_res << ") for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                        // std::cerr << "\n\t\t\tFit failed (status = " << fit_res << ") for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                        bad_fit = true;
                        did_fit = false;
                    }
                    
                }
                FIT_RES_ARR[i][ipt1][jpt2] = fit_res;
                CHI2NDF_ARR[i][ipt1][jpt2] = chi2ndf;

                if (r) {
                    for (int p = 0; p < 3; ++p) {
                        PAR_PARERR_ARR[i][ipt1][jpt2][p][0] = f1->GetParameter(p);
                        PAR_PARERR_ARR[i][ipt1][jpt2][p][1] = f1->GetParError(p);
                    }
                }

               
                double zyam_sig = 0;
                if ( did_fit ) {

                    const double zyam = excl_yields.zyam.yield / excl_yields.zyam.nbins; // N in ZYAM range
                    const double f1_int =  f1->Integral(ZYAM_RANGE.first, ZYAM_RANGE.second) / ZYAM_WIDTH; // Average value of fit function in ZYAM range
                    const double int_diff = zyam - f1_int;

                    f1_org = initFitFunc("f1", do_const_fit, deta_yields.fit.yield > 0 ? deta_yields.fit.yield : 1.0);
                    f1_org -> SetParameter(0, f1->GetParameter(0) + int_diff );
                    f1_org -> SetParameter(1, f1->GetParameter(1) );
                    f1_org -> SetParameter(2, f1->GetParameter(2) );

                    std::cout << "\t\t\tp0 =" << f1->GetParameter(0) << " +/- " << f1->GetParError(0) << ",scaled = " << f1->GetParameter(0)* (zyam / f1_int)  << " for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    f1->SetParameter(0, f1->GetParameter(0) * (zyam / f1_int) ) ;
                    
                    
                    const double bkg_est = BINS_IN_SIG * f1->Integral(SIG_RANGE.first, SIG_RANGE.second) / SIG_WIDTH;
                    const double bkg_est_err = BINS_IN_SIG * f1->IntegralError(SIG_RANGE.first, SIG_RANGE.second,  r->GetParams(), r->GetCovarianceMatrix().GetMatrixArray()
                    ) / SIG_WIDTH;
                    const double flat_bkg_est = zyam*BINS_IN_SIG;
                    excl_bkg = { excl_yields.sig.nbins, bkg_est, bkg_est_err };

                    for (int b = 1; b <= h_sub->GetNbinsX(); ++b) {
                    
                        double blow = h_sub->GetXaxis()->GetBinLowEdge(b);
                        double bup = h_sub->GetXaxis()->GetBinUpEdge(b);
                        double bwidth = h_sub->GetXaxis()->GetBinWidth(b);
                        double c = h_sub->GetBinContent(b);//h_sub->Integral(b, b);
                        double e = h_sub->GetBinError(b);
                        double s = ( bwidth / BIN_WIDTH) * f1->Integral(blow, bup) / (bup - blow);
                        double sub = c - s;
                        h_sub->SetBinContent(b, sub);

                        double ef = (bwidth / BIN_WIDTH) * f1->IntegralError(blow, bup, r->GetParams(), r->GetCovarianceMatrix().GetMatrixArray()) / (bup - blow);

                        double sub_err = std::sqrt(e * e);
                        // double sub_err = sub*std::sqrt( std::pow(e / c, 2) + std::pow(ef / s, 2) + 2 * (r->GetCovarianceMatrix().GetMatrixArray()[0] + r->GetCovarianceMatrix().GetMatrixArray()[1] * cos(2*blow) + r->GetCovarianceMatrix().GetMatrixArray()[2] * cos(3*blow) ) / f1->GetParameter(0) );
                        h_sub->SetBinError(b, sub_err);
                    }

                    // for (int b = 1; b <= h_sub->GetNbinsX(); ++b) {
                    //     double phi = h_sub->GetXaxis()->GetBinCenter(b);
                    //     double fit_val = f1->Eval(phi);
                    //     double c = h_sub->GetBinContent(b);
                    //     double e = h_sub->GetBinError(b);
                    //     double sub = c - fit_val;
                    //     h_sub->SetBinContent(b, sub);

                    //     double ef = f1->EvalError(phi, r->GetParams(), r->GetCovarianceMatrix().GetMatrixArray());

                    //     double sub_err = std::sqrt(e * e + ef * ef);
                    //     h_sub->SetBinError(b, sub_err);
                    // }
                 
                    double sig = std::max(excl_yields.sig.yield - excl_bkg.yield, 0.0);
                    double sig_err = sig == 0.0 ? 0.0 : std::sqrt(excl_yields.sig.error * excl_yields.sig.error + excl_bkg.error * excl_bkg.error);
                    excl_sub = { excl_yields.sig.nbins, sig, sig_err };   

                    zyam_sig = std::max(excl_yields.sig.yield - zyam*BINS_IN_SIG, 0.0);
                    std::cout << "\t\t\tSignal yield = " << excl_sub.yield << " +/- " << excl_sub.error << " for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    std::cout << "\t\t\tSignal yield (ZYAM) = " << zyam_sig << " for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    std::cout << "\t\t\tBackground yield = " << excl_bkg.yield << " +/- " << excl_bkg.error << " for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    std::cout << "\t\t\tBackground yield (flat) = " << flat_bkg_est << " for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    std::cout << "\t\t\tZYAM yield = " << zyam << " for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << std::endl;
                    Yield subbed_yield = getYield(h_sub, SIG_RANGE.first, SIG_RANGE.second);
                    for (int b = 1; b <= h_scaled->GetNbinsX(); ++b) {
                        double c = h_scaled->GetBinContent(b);
                        double e = h_scaled->GetBinError(b);
                        double scaled = c * (zyam / f1_int);
                        h_scaled->SetBinContent(b, scaled);
                        // h_scaled->SetBinError(b, e * (zyam / f1_int) );
                        if ( h_unscaled_org ->GetBinContent(b) > 0 ) {
                            h_unscaled_org ->SetBinContent( b , h_unscaled_org->GetBinContent(b) + int_diff);
                        }
                    }
                    // h_scaled -> Scale (  zyam / f1_int );
                    h_scaled -> Fit(f1_org, "R0QLS", "", FIT_RANGE.first, FIT_RANGE.second);
                
                    
                    
                }
                
                
                h1_raw[ipt1] -> SetBinContent(jpt2+1, excl_yields.sig.yield);
                h1_raw[ipt1] -> SetBinError(jpt2+1, excl_yields.sig.error);
                h1_chi2[ipt1] -> SetBinContent(jpt2+1, chi2ndf);
                h1_chi2[ipt1] -> SetBinError(jpt2+1, 0);
                h1_sub[ipt1] -> SetBinContent(jpt2+1, excl_sub.yield);
                h1_sub[ipt1] -> SetBinError(jpt2+1, excl_sub.error);
                fillSymmetric( h2_sig, ipt1+1, jpt2+1, excl_sub.yield, excl_sub.error );
                fillSymmetric( h2_chi2ndf, ipt1+1, jpt2+1, chi2ndf );
                fillSymmetric( h2_lead, ipt1+1, jpt2+1, n_leads, std::sqrt(n_leads) );
                fillSymmetric( h2_bkg, ipt1+1, jpt2+1, excl_bkg.yield, excl_bkg.error );

                double ratio = 0.0 , ratio_err = 0.0;
                if ( h_truth ) {
                    // ratio = (truth_yields.sig.yield > 0) ? excl_sub.yield / truth_yields.sig.yield : 0.0;
                    ratio = (zyam_sig > 0) ? excl_sub.yield / zyam_sig : 0.0;

                    ratio_err = (truth_yields.sig.yield > 0) ? ratio * std::sqrt( std::pow(excl_sub.error / excl_sub.yield, 2) ) : 0.0; //+ std::pow(truth_yields.sig.error / truth_yields.sig.yield, 2) ) : 0.0;
                    ratio_err = 0;
                    fillSymmetric( h2_truth_sig, ipt1+1, jpt2+1, truth_yields.sig.yield, truth_yields.sig.error );
                    fillSymmetric( h2_ratio, ipt1+1, jpt2+1, ratio, ratio_err );
                    h1_ratio[ipt1] -> SetBinContent(jpt2+1, ratio);
                    h1_ratio[ipt1] -> SetBinError(jpt2+1, ratio_err);
                    h1_sig[ipt1] -> SetBinContent(jpt2+1, truth_yields.sig.yield);
                    h1_sig[ipt1] -> SetBinError(jpt2+1, truth_yields.sig.error);
                    RATIO_RATIO_ERR_ARR[i][ipt1][jpt2][0] = ratio;
                    RATIO_RATIO_ERR_ARR[i][ipt1][jpt2][1] = ratio_err;
                }
                
            
                int status = 0;
                if ( zero_deta_yield ) status = -1000;
                else {
                    if ( do_const_fit ) status += 2000;
                    else status += 1000;

                    if ( bad_chi2 ) status += 100;
                    if ( bad_fit ) status += 200;
                    status += fit_res;
                }
                SUB_STATUS_ARR[i][ipt1][jpt2] = status;
                fillSymmetric( h2_stat, ipt1+1, jpt2+1, status );

                fout -> cd();
                h_deta -> Write( Form("h1_dphi_deta_%s", tag.c_str()) );
                h_excl -> Write( Form("h1_dphi_excl_%s", tag.c_str()) );
                h_sub -> Write( Form("h1_dphi_sub_%s", tag.c_str()) );
                h_scaled -> Write( Form("h1_dphi_deta_scaled_%s", tag.c_str()) );
                if (f1) f1 -> Write( Form("f1_%s", tag.c_str()) );
                if (h_truth) h_truth->Write( Form("h1_dphi_excl_matched_%s", tag.c_str()) );
               
                bool draw_sub = true;
                bool draw_truth = true;
                bool draw_unscaled = false;
                bool draw_zero = true;
                if ( draw_result ) {
                    
                    cf -> cd();
                    gPad -> SetRightMargin(0.05);
                    gPad -> SetLeftMargin(0.12);
                    
                    std::vector< TH1D *> to_draw = {};
                    std::vector< std::string > _labs = {};
                    std::vector< int > _colors = {};
                    std::vector< int > _markers = {};
                    std::vector< std::string > _draw_opts = {};
                    if ( h_excl -> Integral() > 0 ) {
                        to_draw.push_back(h_excl);
                        _labs.push_back("Unsubtracted Excl.");
                        _colors.push_back(kBlack);
                        _markers.push_back(kFullCircle);
                        _draw_opts.push_back("E1");
                    }
                    if ( h_scaled -> Integral() > 0 && did_fit && !do_const_fit ) {
                        to_draw.push_back(h_scaled);
                        _labs.push_back("Inclusive |#Delta#eta| > 0.8 (scaled)");
                        _colors.push_back(kRed);
                        _markers.push_back(kFullSquare);
                        _draw_opts.push_back("E1");
                    }
                    if ( h_sub -> Integral() != 0 && did_fit ) {
                        to_draw.push_back(h_sub);
                        _labs.push_back("Subtracted Excl.");
                        _colors.push_back(kAzure-2);
                        _markers.push_back(kFullCircle);
                        _draw_opts.push_back("E1");
                    }
                    if ( h_truth && h_truth->Integral() > 0  ) {
                        to_draw.push_back(h_truth);
                        _labs.push_back("Truth-Matched Excl.");
                        _colors.push_back(kMagenta+1);
                        _markers.push_back(kFullDiamond);
                        _draw_opts.push_back("HIST");
                    }
                    if ( h_unscaled_org -> Integral() > 0 && draw_unscaled ) {
                        to_draw.push_back(h_unscaled_org);
                        _labs.push_back("Inclusive |#Delta#eta| > 0.8");
                        _colors.push_back(kGreen+2);
                        _markers.push_back(kFullSquare);
                        _draw_opts.push_back("E1");
                    }
                    if ( _draw_opts.empty() ) {
                        std::cerr << "No histograms to draw for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Skipping drawing." << std::endl;
                        continue;
                    }
            
                    double _minv = 1e9, _maxv = -1e9;
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                       
                        to_draw[idx]->SetLineColor(_colors[idx]);
                        to_draw[idx]->SetMarkerColor(_colors[idx]);
                        to_draw[idx]->SetMarkerStyle(_markers[idx]);
                        to_draw[idx]->SetMarkerSize(1.2);
                        to_draw[idx]->SetLineWidth(2);
                        to_draw[idx]->GetYaxis()->SetTitleOffset(1.2);

                        to_draw[idx]->SetTitle(Form("%s;#Delta#phi;Counts", tag.c_str()));
                        for (int b = 1; b <= to_draw[idx]->GetNbinsX(); ++b) {
                            double c = to_draw[idx]->GetBinContent(b);
                            double e = to_draw[idx]->GetBinError(b);
                            if (c - e < _minv) _minv = c;
                            if (c + e > _maxv) _maxv = c;
                        }
                    }
                    _minv = std::min(_minv, 0.0);
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                        to_draw[idx]->GetYaxis()->SetRangeUser(-2 , _maxv * 1.5);
                    }
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                        if (idx == 0) to_draw[idx]->Draw(_draw_opts[idx].c_str());
                        else to_draw[idx]->Draw(Form("SAME %s", _draw_opts[idx].c_str()));
                    }

                    if (f1 && did_fit) {
                        auto * ff = (TF1*)f1->Clone(Form("ff_%s", tag.c_str()));
                        ff -> SetRange(FIT_RANGE.first, FIT_RANGE.second);
                        ff -> SetLineColor(kRed);
                        ff -> SetLineWidth(2);
                        ff -> SetLineStyle(1);
                        auto * fff = (TF1*)f1->Clone(Form("fff_%s", tag.c_str()));
                        fff -> SetRange(FIT_RANGE.second, DPHI_RANGE.second);
                        fff -> SetLineColor(kRed);
                        fff -> SetLineWidth(2);
                        fff -> SetLineStyle(2);
                        ff -> Draw("SAME");
                        fff -> Draw("SAME");     
                        _colors.push_back(kRed);
                        if ( do_const_fit ) _labs.push_back( Form("n_{0}= %.3f #pm %.3f, #chi^{2}/NDF = %.2f", f1->GetParameter(0), f1->GetParError(0), chi2ndf) );
                        // else _labs.push_back( Form("v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", f1->GetParameter(1), f1->GetParError(1), f1->GetParameter(2), f1->GetParError(2), chi2ndf) ); 
                        else _labs.push_back( Form("n_{0}= %.3f #pm %.3f, v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", f1->GetParameter(0), f1->GetParError(0), f1->GetParameter(1), f1->GetParError(1), f1->GetParameter(2), f1->GetParError(2), chi2ndf) );
                    }
                    else {
                        _colors.push_back(kRed);
                        _labs.push_back(Form("Fit failed: status = %d, %d", fit_res, status));
                    }
                    if ( f1_org && draw_unscaled ) {
                        f1_org -> SetLineColor(kGreen+2);
                        f1_org -> SetLineWidth(2);
                        f1_org -> SetLineStyle(2);
                        f1_org -> Draw("SAME");
                        _colors.push_back(kGreen+2);
                        if ( do_const_fit ) _labs.push_back( Form("Original n_{0}= %.3f #pm %.3f", f1_org->GetParameter(0), f1_org->GetParError(0)) );
                        // else _labs.push_back( Form("Original v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f", f1_org->GetParameter(1), f1_org->GetParError(1), f1_org->GetParameter(2), f1_org->GetParError(2)) ); 
                        else _labs.push_back( Form("n_{0}= %.3f #pm %.3f, v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f", f1_org->GetParameter(0), f1_org->GetParError(0), f1_org->GetParameter(1), f1_org->GetParError(1), f1_org->GetParameter(2), f1_org->GetParError(2)) );
                    }
                    if (draw_zero)
                    {
                        TLine * l0 = new TLine(DPHI_RANGE.first, 0, DPHI_RANGE.second, 0);
                        l0 -> SetLineColor(kBlack);
                        l0 -> SetLineWidth(1);
                        l0 -> SetLineStyle(2);
                        l0 -> Draw("SAME");
                    }
                    if (isMC && h_truth) {
                        _colors.push_back(kBlack);
                        _labs.push_back( Form("Ratio (Modulated/Zyam) = %.2f #pm %.2f", ratio, ratio_err) );
                    }

                    double xx = 0.15, yy = 0.88, text_size = 0.025;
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
                    xx = 0.35;
                    for (size_t idx = 0; idx < _labs.size(); ++idx) {
                        myText(xx, yy, _colors[idx], _labs[idx].c_str(), text_size);
                        yy -= text_size * 1.2;
                    }
                  
                
                    std::vector<std::string> _fit_tags = {
                        "all", 
                        Form("all/pT1_%d-%d", (int)PT_BINS[ipt1], (int)PT_BINS[ipt1+1]),
                        Form("all/cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]),
                    };
                    for (const auto& ft : _fit_tags) {
                        fout->cd();
                        gSystem -> Exec(Form("mkdir -p %s/%s", outdir.c_str(), ft.c_str()));
                        cf -> SaveAs(Form("%s/%s/fit_result_%s.pdf", outdir.c_str(), ft.c_str(), tag.c_str()) );
                        // cf -> SaveAs(Form("%s/%s/fit_result_%s", outdir.c_str(), ft.c_str(), tag.c_str()) );
                    }
                }
                if ( draw_result ) {
                    
                    cf -> cd();
                    gPad -> SetRightMargin(0.05);
                    gPad -> SetLeftMargin(0.12);
                    
                    std::vector< TH1D *> to_draw = {};
                    std::vector< std::string > _labs = {};
                    std::vector< int > _colors = {};
                    std::vector< int > _markers = {};
                    std::vector< std::string > _draw_opts = {};
                    if ( h_excl -> Integral() > 0 ) {
                        to_draw.push_back(h_excl);
                        _labs.push_back("Unsubtracted Excl.");
                        _colors.push_back(kBlack);
                        _markers.push_back(kFullCircle);
                        _draw_opts.push_back("E1");
                    }
                    if ( h_sub -> Integral() > 0 && did_fit ) {
                        to_draw.push_back(h_sub);
                        _labs.push_back("Reco. Excl.");
                        _colors.push_back(kAzure-2);
                        _markers.push_back(kFullCircle);
                        _draw_opts.push_back("E1");
                    }
                    if ( h_truth && h_truth->Integral() > 0 ) {
                        to_draw.push_back(h_truth);
                        _labs.push_back("Truth-Matched Excl.");
                        _colors.push_back(kMagenta+1);
                        _markers.push_back(kFullDiamond);
                        _draw_opts.push_back("HIST");
                    }
                    if ( h_fake && h_fake->Integral() > 0 ) {
                        to_draw.push_back(h_fake);
                        _labs.push_back("Truth-Unmatched Excl.");
                        _colors.push_back(kGreen+2);
                        _markers.push_back(kFullTriangleUp);
                        _draw_opts.push_back("HIST");
                    }
                    if ( h_scaled -> Integral() > 0 && did_fit && !do_const_fit ) {
                        to_draw.push_back(h_scaled);
                        _labs.push_back("Incl. |#Delta#eta| > 0.8 (scaled)");
                        _colors.push_back(kRed);
                        _markers.push_back(kFullSquare);
                        _draw_opts.push_back("E1");
                    }
                    if ( _draw_opts.empty() ) {
                        std::cerr << "No histograms to draw for cent bin " << i << ", pt1 bin " << ipt1 << ", pt2 bin " << jpt2 << ". Skipping drawing." << std::endl;
                        continue;
                    }
            
                    double _minv = 1e9, _maxv = -1e9;
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                       
                        to_draw[idx]->SetLineColor(_colors[idx]);
                        to_draw[idx]->SetMarkerColor(_colors[idx]);
                        to_draw[idx]->SetMarkerStyle(_markers[idx]);
                        to_draw[idx]->SetMarkerSize(1.2);
                        to_draw[idx]->SetLineWidth(2);
                        to_draw[idx]->SetTitle(Form("%s;#Delta#phi;Counts", tag.c_str()));
                        to_draw[idx]->GetYaxis()->SetTitleOffset(1.2);
                        for (int b = 1; b <= to_draw[idx]->GetNbinsX(); ++b) {
                            double c = to_draw[idx]->GetBinContent(b);
                            double e = to_draw[idx]->GetBinError(b);
                            if (c - e < _minv) _minv = c;
                            if (c + e > _maxv) _maxv = c;
                        }
                    }
                    // if ( do_const_fit ) {
                    //     // _maxv *= 0.5;
                    // }
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                        to_draw[idx]->GetYaxis()->SetRangeUser(_minv, 1.5*_maxv);
                    }
                    for (size_t idx = 0; idx < to_draw.size(); ++idx) {
                        if (idx == 0) to_draw[idx]->Draw(_draw_opts[idx].c_str());
                        else to_draw[idx]->Draw(Form("SAME %s", _draw_opts[idx].c_str()));
                    }

                    if (f1) {
                        auto * ff = (TF1*)f1->Clone(Form("ff_%s", tag.c_str()));
                        ff -> SetRange(FIT_RANGE.first, FIT_RANGE.second);
                        ff -> SetLineColor(kRed);
                        ff -> SetLineWidth(2);
                        ff -> SetLineStyle(1);
                        auto * fff = (TF1*)f1->Clone(Form("fff_%s", tag.c_str()));
                        fff -> SetRange(FIT_RANGE.second, DPHI_RANGE.second);
                        fff -> SetLineColor(kRed);
                        fff -> SetLineWidth(2);
                        fff -> SetLineStyle(2);
                        ff -> Draw("SAME");
                        fff -> Draw("SAME");     
                        _colors.push_back(kRed);
                        // if ( do_const_fit ) _labs.push_back( Form("Constant fit: v_{2,2} = 0 (fixed), v_{3,3} = 0 (fixed), #chi^{2}/NDF = %.2f", chi2ndf) );
                        if ( do_const_fit ) _labs.push_back( Form("Constant fit: n_{0} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", f1->GetParameter(0), f1->GetParError(0), chi2ndf) );
                        else _labs.push_back( Form("v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", f1->GetParameter(1), f1->GetParError(1), f1->GetParameter(2), f1->GetParError(2), chi2ndf) ); 
                    }
                    else {
                        _colors.push_back(kRed);
                        _labs.push_back(Form("Fit failed: status = %d, %d", fit_res, status));
                    }

                    std::vector<std::string> _tags = {
                        sphenix_tag(), dat_tag(isMC),
                        cent_tag(i), pt_tag(ipt1, 1), pt_tag(jpt2, 2)
                    };

                    if (isMC && h_truth) {
                        _colors.push_back(kBlack);
                        _labs.push_back( Form("Ratio (Sub/Truth) = %.2f #pm %.2f", ratio, ratio_err) );
                        // _tags.push_back( Form("Ratio (Sub/Truth) = %.2f #pm %.2f", ratio, ratio_err) );
                    }

                    double xx = 0.15, yy = 0.88, text_size = 0.035;
                        
                    double yy_i = yy; 
                    for (const auto& t : _tags) {
                        myText(xx, yy, kBlack, t.c_str(), text_size);
                        yy -= text_size * 1.2;
                    }
                    yy = yy_i;
                    xx = 0.43;
                    text_size = 0.03;
                    for (size_t idx = 0; idx < _labs.size(); ++idx) {
                        if ( idx == _labs.size() - 2 ) text_size = 0.025;
                        myText(xx, yy, _colors[idx], _labs[idx].c_str(), text_size);
                        yy -= text_size * 1.2;
                    }
                  
                
                    std::vector<std::string> _fit_tags = {
                        "fake", 
                        Form("fake/pT1_%d-%d", (int)PT_BINS[ipt1], (int)PT_BINS[ipt1+1]),
                        Form("fake/cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]),
                    };
                    if ( bad_fit || bad_chi2 ) {
                        _fit_tags.push_back( Form("bad_fit_chi2/pT1_%d-%d", (int)PT_BINS[ipt1], (int)PT_BINS[ipt1+1]) );
                        _fit_tags.push_back( Form("bad_fit_chi2/cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) );
                    }
                    if ( std::abs(ratio - 1.0) > 0.05 )
                    {
                        _fit_tags.push_back( Form("bad_ratio/pT1_%d-%d", (int)PT_BINS[ipt1], (int)PT_BINS[ipt1+1]) );
                        _fit_tags.push_back( Form("bad_ratio/cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) );
                    }
                    for (const auto& ft : _fit_tags) {
                        fout->cd();
                        gSystem -> Exec(Form("mkdir -p %s/%s", outdir.c_str(), ft.c_str()));
                        cf -> SaveAs(Form("%s/%s/fit_result_%s.pdf", outdir.c_str(), ft.c_str(), tag.c_str()) );
                        // cf -> SaveAs(Form("%s/%s/fit_result_%s.png", outdir.c_str(), ft.c_str(), tag.c_str()) );
                    }
                }
           

               
            }

            fout->cd();
            h_et->Write( Form("h1_sumeT_cent%d_pt%d", i, ipt1) );
        }//end pt1 


        if ( draw_result && isMC ) {
            cf->cd();
            gSystem -> Exec(Form("mkdir -p %s/ratio", outdir.c_str()));
            for (int ipt1 = 0; ipt1 < NPT_BINS; ++ipt1) {
                if ( PT_BINS[ipt1] < PT1_START ) continue;
                h1_ratio[ipt1]->SetTitle(";p_{T,2} (GeV); Ratio (Sub/Truth)");
                h1_ratio[ipt1]->SetMarkerStyle(kFullCircle);
                h1_ratio[ipt1]->SetMarkerColor(kBlack);
                h1_ratio[ipt1]->SetLineColor(kBlack);
                h1_ratio[ipt1]->SetMarkerSize(1.2);
                h1_ratio[ipt1]->Draw("E1");
                h1_ratio[ipt1]->GetYaxis()->SetRangeUser(0.5, 1.5 );
                h1_ratio[ipt1]->GetXaxis()->SetRangeUser(PT_BINS[0], PT_BINS[NPT_BINS]);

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
                

                myText(0.5, 0.88, kBlack, Form("%s",sphenix_tag().c_str()), 0.04);
                myText(0.5, 0.82, kBlack, Form("%s  %s", dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
                myText(0.5, 0.76, kBlack, Form("%s", pt_tag(ipt1, 1).c_str()), 0.04);
                myText(0.5, 0.70, kRed, Form("Fit: y = %.2f #pm %.2f", fit->GetParameter(0), fit->GetParError(0)), 0.04);
                cf->SaveAs(Form("%s/ratio/ratio_cent%d_pt1_%d.pdf", outdir.c_str(), i, ipt1));
                delete line;
                delete fit;
            }

            int rat_colors[] = {kBlack, kRed, kBlue, kGreen+2, kMagenta, kCyan};
            bool first_drawn = false;
            int idx =0;
            for (int ipt1 = 0; ipt1 < NPT_BINS - 1; ++ipt1) 
            {
                
                if ( PT_BINS[ipt1] < PT1_START ) continue;
                h1_ratio[ipt1]->SetTitle(";p_{T,2} (GeV); Modulated/Zyam");
                h1_ratio[ipt1]->SetMarkerStyle(kFullCircle);
                h1_ratio[ipt1]->SetMarkerColor(rat_colors[ipt1 % 6]);
                h1_ratio[ipt1]->SetLineColor(rat_colors[ipt1 % 6]);
                h1_ratio[ipt1]->SetMarkerSize(1.2);
                // h1_ratio[ipt1]->Draw("E1");
                if ( !first_drawn ) {
                    h1_ratio[ipt1]->Draw("E1");
                    auto * line = new TLine(PT_BINS[0], 1.0, 21.0, 1.0);
                line -> SetLineColor(kGray+2);
                line -> SetLineStyle(2);
                line -> Draw("SAME");
                    first_drawn = true;
                } else {
                    h1_ratio[ipt1]->Draw("E1 SAME");
                }

                h1_ratio[ipt1]->GetYaxis()->SetRangeUser( 0.5, 1.5 );
                h1_ratio[ipt1]->GetXaxis()->SetRangeUser(PT_BINS[0], 21.0);

              
                
                // auto fit = new TF1("fit", "pol0", PT2_START, PT_BINS[NPT_BINS]);
                // h1_ratio[ipt1]->Fit(fit, "RNQ", "", PT2_START, PT_BINS[NPT_BINS]);
                // fit->SetLineColor(kRed);
                // fit->SetLineStyle(2);
                // fit->SetLineWidth(2);
                // fit->Draw("SAME");
                

                myText(0.5, 0.88, kBlack, Form("%s",sphenix_tag().c_str()), 0.04);
                myText(0.5, 0.82, kBlack, Form("%s  %s", dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
                // myText(0.5, 0.76, kBlack, Form("%s", pt_tag(ipt1, 1).c_str()), 0.04);
                myText(0.5, 0.76 - idx * 0.06, rat_colors[ipt1 % 6], Form("%s", pt_tag(ipt1, 1).c_str()), 0.04);
                idx++;
                // myText(0.5, 0.70, kRed, Form("Fit: y = %.2f #pm %.2f", fit->GetParameter(0), fit->GetParError(0)), 0.04);
                // cf->SaveAs(Form("%s/ratio/ratio_cent%d_pt1_%d.pdf", outdir.c_str(), i, ipt1));
                // delete line;
                // delete fit;
            }
            cf->SaveAs(Form("%s/ratio/ratio_cent%d.pdf", outdir.c_str(), i));
            gSystem -> Exec(Form("mkdir -p %s/sigcomp", outdir.c_str()));
            
      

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
            gPad->SetRightMargin(0.2);
            gPad->SetLeftMargin(0.15);
            h2_sig->SetTitle(Form("Signal; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_sig->Draw("COLZ");
            myText(0.2, 0.96, kBlack, Form("%s %s %s", sphenix_tag().c_str(), dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
            cf->SaveAs(Form("%s/2D/signal_cent%d.pdf", outdir.c_str(), i));

            h2_bkg->SetTitle(Form("Background; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_bkg->Draw("COLZ");
            myText(0.2, 0.96, kBlack, Form("%s %s %s", sphenix_tag().c_str(), dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
            cf->SaveAs(Form("%s/2D/background_cent%d.pdf", outdir.c_str(), i));

            h2_stat->SetTitle(Form("Fit Status; p_{T,1} (GeV); p_{T,2} (GeV)"));
            gStyle->SetPaintTextFormat("4.0f");
            h2_stat->Draw("COLZ TEXT");
            myText(0.2, 0.96, kBlack, Form("%s %s %s", sphenix_tag().c_str(), dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
            cf->SaveAs(Form("%s/2D/fit_status_cent%d.pdf", outdir.c_str(), i));

            h2_chi2ndf->SetTitle(Form("Chi2/NDF; p_{T,1} (GeV); p_{T,2} (GeV)"));
            h2_chi2ndf->Draw("COLZ");
            myText(0.2, 0.96, kBlack, Form("%s %s %s", sphenix_tag().c_str(), dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
            cf->SaveAs(Form("%s/2D/chi2ndf_cent%d.pdf", outdir.c_str(), i));
       
            if (isMC) 
            {
                h2_truth_sig->SetTitle(Form("Truth Signal; p_{T,1} (GeV); p_{T,2} (GeV)"));
                h2_truth_sig->Draw("COLZ");
                cf->SaveAs(Form("%s/2D/truth_signal_cent%d.pdf", outdir.c_str(), i));
                h2_ratio->SetTitle(Form("Ratio (Sub/Truth); p_{T,1} (GeV); p_{T,2} (GeV)"));
                h2_ratio->Draw("COLZ");
                cf->SaveAs(Form("%s/2D/ratio_cent%d.pdf", outdir.c_str(), i));
                // draw text version of ratio
                cf->cd();
                h2_ratio->SetTitle(Form("Ratio (Sub/Truth); p_{T,1} (GeV); p_{T,2} (GeV)"));
                gStyle->SetPaintTextFormat("4.2f");
                h2_ratio->SetMarkerSize(1.2);
                h2_ratio->Draw("TEXT COLZ");
                myText(0.2, 0.96, kBlack, Form("%s %s %s", sphenix_tag().c_str(), dat_tag(isMC).c_str(), cent_tag(i).c_str()), 0.04);
                cf->SaveAs(Form("%s/2D/ratio_text_cent%d.pdf", outdir.c_str(), i));
            }


        }

        delete h2_sig;
        delete h2_bkg;
        delete h2_stat;
        delete h2_lead;
        delete h2_chi2ndf;
                
    }



    if ( false ) {
        std::printf(
            "%-4s %-6s %-6s %-10s %-10s %-10s %-10s %-8s %-8s %-8s %-10s %-10s %-10s %-10s %-12s %-10s\n",
            "Cent","pt1","pt2","ZeroYld","ConstFit","Yield","FitRes",
            "p0","p1","p2","p0_err","p1_err","p2_err","chi2/ndf","Ratio","RatioErr"
            );

        for (int i = 0; i < NCENT_BINS; ++i) {
            for (int ipt1 = 0; ipt1 < NPT_BINS; ++ipt1) {
                for (int jpt2 = 0; jpt2 < NPT_BINS; ++jpt2) {
                    if (PT_BINS[ipt1] < PT1_START || PT_BINS[jpt2] < PT2_START) continue;
                    std::printf(
                        "%-4d %-6d %-6d %-10d %-10d %-10.0f %-10d "
                        "%-8.3f %-8.3f %-8.3f %-10.3f %-10.3f %-10.3f "
                        "%-10.3f %-12.3f %-10.3f\n",
                        i, ipt1, jpt2,
                        IS_ZERO_YIELD[i][ipt1][jpt2],
                        IS_CONST_FIT[i][ipt1][jpt2],
                        FIT_YEILD_ARR[i][ipt1][jpt2],
                        FIT_RES_ARR[i][ipt1][jpt2],
                        PAR_PARERR_ARR[i][ipt1][jpt2][0][0],
                        PAR_PARERR_ARR[i][ipt1][jpt2][1][0],
                        PAR_PARERR_ARR[i][ipt1][jpt2][2][0],
                        PAR_PARERR_ARR[i][ipt1][jpt2][0][1],
                        PAR_PARERR_ARR[i][ipt1][jpt2][1][1],
                        PAR_PARERR_ARR[i][ipt1][jpt2][2][1],
                        CHI2NDF_ARR[i][ipt1][jpt2],
                        RATIO_RATIO_ERR_ARR[i][ipt1][jpt2][0],
                        RATIO_RATIO_ERR_ARR[i][ipt1][jpt2][1]
                    );
                }
            }
        }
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
    // proc_file("/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi_v9/dr_04_grl_v4_pTmin8GeV_dphi.root", "data.root", false , true );
    proc_file("/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi_v9/run31_march24_flow0_matched_pTmin8GeV_dphi_gr.root", "sim.root", true  );
    // proc_file("rootfiles/dphi_output.root", "simv2.root", true );
    return 0;   
}

#endif
