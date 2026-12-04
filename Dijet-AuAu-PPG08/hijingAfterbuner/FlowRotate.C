// // Make ROOT/cling find headers & libs regardless of env
// #ifdef __CLING__
// R__ADD_INCLUDE_PATH(/usr/local/include)
// R__ADD_LIBRARY_PATH(/usr/local/lib)
// R__LOAD_LIBRARY(/usr/local/lib/libfastjet.so)
// R__LOAD_LIBRARY(/usr/local/lib/libfastjettools.so)
// R__LOAD_LIBRARY(/usr/local/lib/libfastjetplugins.so)
// R__LOAD_LIBRARY(/usr/local/lib/libsiscone.so)
// R__LOAD_LIBRARY(/usr/local/lib/libsiscone_spherical.so)
// R__LOAD_LIBRARY(/usr/local/lib/libpythia8.so)
// R__LOAD_LIBRARY(/usr/local/lib/libCLHEP.so)
// #endif

// gSystem->AddIncludePath("-I/usr/local/include");
// gSystem->AddDynamicPath("/usr/local/lib");
// gSystem->Load("/usr/local/lib/libfastjet.so");
// gSystem->Load("/usr/local/lib/libfastjettools.so");
// gSystem->Load("/usr/local/lib/libfastjetplugins.so");
// gSystem->Load("/usr/local/lib/libsiscone.so");
// gSystem->Load("/usr/local/lib/libsiscone_spherical.so");
// gSystem->Load("/usr/local/lib/libpythia8.so");
// gSystem->Load("/usr/local/lib/libCLHEP.so");

#include <TFile.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TLorentzVector.h>
#include <TVector2.h>
#include <TMath.h>
#include <TString.h>

#include <vector>
#include <cmath>
#include <limits>
#include <iostream>
#include <string>
#include <cstdio>

#include <fastjet/ClusterSequence.hh>
#include <Pythia8/Pythia.h>
#include <fastjet/PseudoJet.hh>
#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/Selector.hh>
#include <fastjet/config.h>
#include <fastjet/JetDefinition.hh>
#include <fastjet/tools/JetMedianBackgroundEstimator.hh>

#include <flowAfterburner/flowAfterburner.h>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_roots.h>

#include <CLHEP/Vector/LorentzVector.h>

R__LOAD_LIBRARY(libfastjet.so)
R__LOAD_LIBRARY(libfastjettools.so)
R__LOAD_LIBRARY(libpythia8.so)
R__LOAD_LIBRARY(libCLHEP.so)
R__LOAD_LIBRARY(libjetbase.so)

const float radius_EM = 93.5;
const float minz_EM = -130.23;
const float maxz_EM = 130.23;

const float radius_IH = 127.503;
const float minz_IH = -170.299;
const float maxz_IH = 170.299;

const float radius_OH = 225.87;
const float minz_OH = -301.683;
const float maxz_OH = 301.683;

// const float avg_radius = (radius_OH + radius_EM)/2.0;

float get_emcal_mineta_zcorrected( float zvertex ) 
{
    float z = minz_EM - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_EM);
    return eta_zcorrected;
}

float get_emcal_maxeta_zcorrected(float zvertex) 
{
    float z = maxz_EM - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_EM);
    return eta_zcorrected;
}

float get_ihcal_mineta_zcorrected(float zvertex) 
{
    float z = minz_IH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_IH);
    return eta_zcorrected;
}

float get_ihcal_maxeta_zcorrected(float zvertex) 
{
    float z = maxz_IH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_IH);
    return eta_zcorrected;
}

float get_ohcal_mineta_zcorrected(float zvertex) 
{
    float z = minz_OH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_OH);
    return eta_zcorrected;
}

float get_ohcal_maxeta_zcorrected(float zvertex) 
{
    float z = maxz_OH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_OH);
    return eta_zcorrected;
}

bool is_bad_jet_eta(float jet_eta, float zertex, float jet_radius) 
{
    float emcal_mineta = get_emcal_mineta_zcorrected(zertex);
    float emcal_maxeta = get_emcal_maxeta_zcorrected(zertex);
    float ihcal_mineta = get_ihcal_mineta_zcorrected(zertex);
    float ihcal_maxeta = get_ihcal_maxeta_zcorrected(zertex);
    float ohcal_mineta = get_ohcal_mineta_zcorrected(zertex);
    float ohcal_maxeta = get_ohcal_maxeta_zcorrected(zertex);
    float minlimit = emcal_mineta;
    if (ihcal_mineta > minlimit) { minlimit = ihcal_mineta; }
    if (ohcal_mineta > minlimit) { minlimit = ohcal_mineta; }
    float maxlimit = emcal_maxeta;
    if (ihcal_maxeta < maxlimit) { maxlimit = ihcal_maxeta; }
    if (ohcal_maxeta < maxlimit) { maxlimit = ohcal_maxeta; }
    minlimit += jet_radius;
    maxlimit -= jet_radius;
    return (jet_eta < minlimit || jet_eta > maxlimit);
}

static inline double pid_mass_GeV(int pid_abs)
{
    switch (pid_abs) {
        case 22:   return 0.0;
        case 11:   return 0.000510998;
        case 13:   return 0.105658;
        case 211:  return 0.13957;
        case 321:  return 0.493677;
        case 2212: return 0.938272;
        case 2112: return 0.939565;
        default:   return 0.0;
    }
}


float calc_v2(double b, double eta, double pt)
{   
    float a1;
    float a2;
    float a3;
    float a4;
    a1 = 0.4397 * exp(-(b - 4.526) * (b - 4.526) / 72.0) + 0.636;
    a2 = 1.916 / (b + 2) + 0.1;
    a3 = 4.79 * 0.0001 * (b - 0.621) * (b - 10.172) * (b - 23) + 1.2;  
    a4 = 0.135 * exp(-0.5 * (b - 10.855) * (b - 10.855) / 4.607 / 4.607) + 0.0120;

    float temp1 = pow(pt, a1) / (1 + exp((pt - 3.0) / a3));
    float temp2 = pow(pt + 0.1, -a2) / (1 + exp(-(pt - 4.5) / a3));
    float temp3 = 0.01 / (1 + exp(-(pt - 4.5) / a3));


    float v2 = (a4 * (temp1 + temp2) + temp3) * exp(-0.5 * eta * eta / 3.43 / 3.43);

    return v2;
}

void set_vn(double b, double eta, double pt,
            float &v1, float &v2, float &v3, float &v4, float &v5, float &v6)
{
    v2 = calc_v2(b, eta, pt);

    float fb = 0.97 + (1.06 * exp(-0.5 * b * b / 3.2 / 3.2));
    v3 = pow(fb * sqrt(v2), 3);

    float gb = 1.096 + (1.36 * exp(-0.5 * b * b / 3.0 / 3.0));
    gb = gb * sqrt(v2);
    v4 = pow(gb, 4);
    v5 = pow(gb, 5);
    v6 = pow(gb, 6);
    v1 = 0;
    return;
}



std::vector< fastjet::PseudoJet *> GetHijingParticles(
    std::vector<float> &pt,
    std::vector<float> &eta,
    std::vector<float> &phi,
    std::vector<int>   &pid,
    const std::vector<int> accepted_pids = {211, 321, 2212}, // pions, kaons, protons
    double pt_min = 0.15, double abs_eta = 1.1
)
{
    std::vector<fastjet::PseudoJet *> hijing_particles = {};
    for (size_t i = 0; i < pt.size(); ++i) 
    {
        if (pt[i] < pt_min){ continue; }
        if (std::abs(eta[i]) > abs_eta) { continue; }
        if (std::find(accepted_pids.begin(), accepted_pids.end(), std::abs(pid[i])) == accepted_pids.end()) {
            continue;
        }
        double px = pt[i] * std::cos(phi[i]);
        double py = pt[i] * std::sin(phi[i]);
        double pz = pt[i] * std::sinh(eta[i]);
        double m = pid_mass_GeV(std::abs(pid[i]));
        double E = std::sqrt(px*px + py*py + pz*pz + m*m);

        auto *pj = new fastjet::PseudoJet(px, py, pz, E);
        pj->set_user_index(pid[i]);
        hijing_particles.push_back(pj);
    }

    return hijing_particles;
}

std::vector< fastjet::PseudoJet *> GetPythiaParticles(
    Pythia8::Pythia &pythia,
    const std::vector<int> accepted_pids = {211, 321, 2212}, // pions, kaons, protons
    double pt_min = 0.15, double abs_eta = 1.1
)
{
    std::vector<fastjet::PseudoJet *> pythia_particles = {};
    for (int i = 0; i < pythia.event.size(); ++i)
    {
        const Pythia8::Particle &p = pythia.event[i];
        if (!p.isFinal())
        {
            continue; // Only consider final state particles
        }
        if (p.pT() < pt_min)
        {
            continue; // Skip particles below pt_min
        }
        if (std::abs(p.eta()) > abs_eta)
        {
            continue; // Skip particles outside the eta range
        }
        if (std::find(accepted_pids.begin(), accepted_pids.end(), std::abs(p.id())) == accepted_pids.end())
        {
            continue; // Skip particles not in the accepted PIDs
        }
        auto pj = new fastjet::PseudoJet(p.px(), p.py(), p.pz(), p.e());
        pj->set_user_index(p.id());
        pythia_particles.push_back(pj);
    }
    return pythia_particles;
}

float GetPsi2(float psi)
{
    // psi is defined in a 2pi/harmonic range centered around 0
    return std::atan(sin(psi * 2.0) / cos(psi * 2.0)) / 2.0;
}

float NormPhi( float _phi )
{
    // Normalize phi to the range [-pi, pi]
    float phi = _phi;
    if (phi < -TMath::Pi()) {
        phi += 2.0 * TMath::Pi();
    }
    if (phi > TMath::Pi()) {
        phi -= 2.0 * TMath::Pi();
    }
    return phi;
}

double vn_func(double x, void *params)
{
    float *par_float = (float *) params;
    float phi_0 = par_float[0];
    float *vn = par_float + 1;
    float *psi_n = vn + 6;
    double val = x + (2 * (
                  vn[0] * sin(1 * (x - psi_n[0])) / 1.0 +
                  vn[1] * sin(2 * (x - psi_n[1])) / 2.0 +
                  vn[2] * sin(3 * (x - psi_n[2])) / 3.0 +
                  vn[3] * sin(4 * (x - psi_n[3])) / 4.0 +
                  vn[4] * sin(5 * (x - psi_n[4])) / 5.0 +
                  vn[5] * sin(6 * (x - psi_n[5])) / 6.0)
                );
    return val - phi_0;
}

void FlowRotate(const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/HIJING_PYTHIA/jet20_flow.root",
                const std::string &output_file = "output_flow.root",
                float scale_factor = 1.0)
{
    std::cout << "Skimmer: Starting with input file: " << input_file << std::endl;
    TFile *fin = TFile::Open(input_file.c_str(), "READ");
    if (!fin || !fin->IsOpen()) {
        std::cerr << "Error: Could not open input file: " << input_file << std::endl;
        return;
    }

    TTree * t = (TTree*)fin->Get("T");
    if (!t) {
        std::cerr << "Error: Could not find TTree 'T' in the input file." << std::endl;
        return;
    }

    int   global_event_id = -1;
    float zvrtx = 0.0;
    float truth_zvtx = 0;
    int   centrality = -1;
    float impact_parameter = -1;
    float event_plane_angle = -999;
    float psi2_NS_shifted = -999, psi3_NS_shifted = -999;
    float psi2_truth = -999, psi3_truth = -999;
    float psi2_truth_forward = -999, psi3_truth_forward = -999;

    std::vector<float> *g4_truth_pt  = 0;
    std::vector<float> *g4_truth_eta = 0;
    std::vector<float> *g4_truth_phi = 0;
    std::vector<int>   *g4_truth_pid = 0;
    std::vector<int>   *g4_is_embedded = 0;

    t->SetBranchAddress("event_id", &global_event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("truth_zvtx", &truth_zvtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("impact_parameter", &impact_parameter);
    t->SetBranchAddress("event_plane_angle", &event_plane_angle);
    t->SetBranchAddress("psi2_truth", &psi2_truth);
    t->SetBranchAddress("psi3_truth", &psi3_truth);
    t->SetBranchAddress("psi2_truth_forward", &psi2_truth_forward);
    t->SetBranchAddress("psi3_truth_forward", &psi3_truth_forward);
    t->SetBranchAddress("psi2_NS_shifted", &psi2_NS_shifted);
    t->SetBranchAddress("psi3_NS_shifted", &psi3_NS_shifted);
    t->SetBranchAddress("g4_truth_pt", &g4_truth_pt);
    t->SetBranchAddress("g4_truth_eta", &g4_truth_eta);
    t->SetBranchAddress("g4_truth_phi", &g4_truth_phi);
    t->SetBranchAddress("g4_truth_pid", &g4_truth_pid);
    t->SetBranchAddress("g4_is_embedded", &g4_is_embedded);

    const int nentries = t->GetEntries();
    std::cout << "Number of entries in T: " << nentries << std::endl;

    // ---------- Output ----------
    TFile *fout = TFile::Open(output_file.c_str(), "RECREATE");
    if (!fout || !fout->IsOpen()) {
        std::cerr << "Error: Could not open output file: " << output_file << std::endl;
        return;
    }

    // Binning constants (define BEFORE use)
    const double BINS_IMP_PARM[] = {0.5, 1.5, 5.5, 6.5, 9.5, 10.0};
    const int    N_IMP_PARM_BINS = int(sizeof(BINS_IMP_PARM)/sizeof(double)) - 1;

    const double BINS_PT[] = {0.15, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0};
    const int    N_PT = int(sizeof(BINS_PT)/sizeof(double)) - 1;

    const double CENT_BINS[] = {0, 10, 20, 50, 90};
    const int    N_CENT_BINS = int(sizeof(CENT_BINS)/sizeof(double)) - 1;

    std::vector<TProfile*> prof_v2pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
    std::vector<TProfile*> prof_v3pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
    std::vector<TProfile*> prof_v4pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
    std::vector<TProfile*> prof_v5pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
    std::vector<TProfile*> prof_v6pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
    for (int i = 0; i < N_IMP_PARM_BINS; ++i) 
    {
        prof_v2pt_afterburner[i] = new TProfile(Form("prof_v2pt_afterburner_imp%d", i), Form("prof_v2pt_afterburner_imp%d", i), 20, 0.15, 10.0, "s");
        prof_v3pt_afterburner[i] = new TProfile(Form("prof_v3pt_afterburner_imp%d", i), Form("prof_v3pt_afterburner_imp%d", i), 20, 0.15, 10.0, "s");
        prof_v4pt_afterburner[i] = new TProfile(Form("prof_v4pt_afterburner_imp%d", i), Form("prof_v4pt_afterburner_imp%d", i), 20, 0.15, 10.0, "s");
        prof_v5pt_afterburner[i] = new TProfile(Form("prof_v5pt_afterburner_imp%d", i), Form("prof_v5pt_afterburner_imp%d", i), 20, 0.15, 10.0, "s");
        prof_v6pt_afterburner[i] = new TProfile(Form("prof_v6pt_afterburner_imp%d", i), Form("prof_v6pt_afterburner_imp%d", i), 20, 0.15, 10.0, "s");
    }

    const int N_DPHI_BINS = 32;
    const double DPHI_MIN = 0;
    const double DPHI_MAX = TMath::Pi();
    double BINS_DPHI[N_DPHI_BINS + 1];
    for (int i = 0; i <= N_DPHI_BINS; ++i) {
        BINS_DPHI[i] = DPHI_MIN + i * (DPHI_MAX - DPHI_MIN) / N_DPHI_BINS;
    }


    TH1F *h1_dphi_incl[N_CENT_BINS];
    TH1F *h1_dphi_excl[N_CENT_BINS];
    for (int ic = 0; ic < N_CENT_BINS; ++ic) {
        h1_dphi_incl[ic] = new TH1F(Form("h1_dphi_incl_c%d", ic), Form("h1_dphi_incl_c%d", ic),  N_DPHI_BINS, BINS_DPHI);
        h1_dphi_excl[ic] = new TH1F(Form("h1_dphi_excl_c%d", ic), Form("h1_dphi_excl_c%d", ic),  N_DPHI_BINS, BINS_DPHI);
    }
    
    TH1F * impact_par_bins = new TH1F("impact_par_bins", "impact_par_bins", N_IMP_PARM_BINS, BINS_IMP_PARM);
    TH1F * cent_bins = new TH1F("cent_bins", "cent_bins", N_CENT_BINS, CENT_BINS);


    auto tout = new TTree("T", "T");
    tout -> Branch("event_id", &global_event_id, "event_id/I");
    tout -> Branch("zvrtx", &truth_zvtx, "zvrtx/F");
    tout -> Branch("centrality", &centrality, "centrality/I");
    tout -> Branch("impact_parameter", &impact_parameter, "impact_parameter/F");
    tout -> Branch("event_plane_angle", &event_plane_angle, "event_plane_angle/F");
    float psi_n[6], v1, v2, v3, v4, v5, v6;
    tout -> Branch("scale_factor", &scale_factor, "scale_factor/F");
    tout -> Branch("psi1", &psi_n[0], "psi1/F");
    tout -> Branch("psi2", &psi_n[1], "psi2/F");
    tout -> Branch("psi3", &psi_n[2], "psi3/F");
    tout -> Branch("psi4", &psi_n[3], "psi4/F");
    tout -> Branch("psi5", &psi_n[4], "psi5/F");
    tout -> Branch("psi6", &psi_n[5], "psi6/F");
    tout -> Branch("v1", &v1, "v1/F");
    tout -> Branch("v2", &v2, "v2/F");
    tout -> Branch("v3", &v3, "v3/F");
    tout -> Branch("v4", &v4, "v4/F");
    tout -> Branch("v5", &v5, "v5/F");
    tout -> Branch("v6", &v6, "v6/F");
    std::vector<float> jetpt{};
    std::vector<float> jeteta{};
    std::vector<float> jetphi{};
    std::vector<float> frac_pT_pythia{};
    tout -> Branch("jetpt", &jetpt);
    tout -> Branch("jeteta", &jeteta);
    tout -> Branch("jetphi", &jetphi);
    tout -> Branch("frac_pT_pythia", &frac_pT_pythia);


    // ---------- Event loop ----------
    int nAcceptedEvents = 0;
    const float LEAD_PT_MIN   = 20.0; // GeV
    const float LEAD_PT_MAX   = 35.0; // GeV
    const float SUBLEAD_PT_MIN= 10.0;
    const float JET_R = 0.3;

    // initialize Pythia8
    Pythia8::Pythia pythia;
    Pythia8::Settings& settings = pythia.settings;
    const Pythia8::Info& info = pythia.info;
    Pythia8::Event& event = pythia.event;
    pythia.readFile("pythiaconf.cfg");
    settings.parm("Main:numberOfEvents", nentries);   
    pythia.init();

    fastjet::JetDefinition jet_def_antikt(fastjet::antikt_algorithm, JET_R, fastjet::E_scheme, fastjet::Best);
    fastjet::JetDefinition jet_def_kt(fastjet::kt_algorithm, JET_R, fastjet::E_scheme, fastjet::Best);
    fastjet::AreaDefinition area_def( fastjet::active_area_explicit_ghosts, fastjet::GhostedAreaSpec(1.1, 1, 0.01));
    fastjet::ClusterSequenceArea * m_cluseqarea = nullptr;
    fastjet::Selector rhoEstSelector = fastjet::SelectorAbsEtaMax(1.1 - JET_R) * (!fastjet::SelectorNHardest(2));
    fastjet::JetMedianBackgroundEstimator bge {rhoEstSelector, jet_def_kt, area_def};

    auto rand = new TRandom3(42); // Random number generator for embedding
    int nFails = 100;

    for (int ievent = 0; ievent < nentries; ++ievent) 
    {
    
        t->GetEntry(ievent);
        if( !pythia.next() )
        {
            nFails--;
            if (nFails <= 0) 
            {
                std::cerr << "Pythia failed to generate an event after multiple attempts. Exiting." << std::endl;
                break;
            }
            std::cerr << "Warning: Pythia failed to generate an event. Retrying... (" << nFails << " attempts left)" << std::endl;
            continue;
        }

        if (ievent % 10000 == 0) 
        {
            std::cout << "Processing entry " << ievent << " of " << nentries << std::endl;
        }

        int imp_bin = impact_par_bins->FindBin(impact_parameter) - 1; // FindBin returns 1-based index
        if (imp_bin < 0 || imp_bin >= N_IMP_PARM_BINS)
        {
            continue; // Skip events with out-of-bounds impact parameter
        }
        int cent_bin = cent_bins->FindBin(centrality) - 1;
        if (cent_bin < 0 || cent_bin >= N_CENT_BINS) continue;

        auto hijing_particles = GetHijingParticles(
            *g4_truth_pt, *g4_truth_eta, *g4_truth_phi, *g4_truth_pid,
            {211, 321, 2212}, 0.15, 1.1
        );
        
        if (hijing_particles.empty()) {
            std::cout << "No valid Hijing particles found in event " << ievent << std::endl;
            continue;
        }

        auto pythia_particles = GetPythiaParticles(
            pythia,
            {211, 321, 2212}, 0.15, 1.1
        );

        if (pythia_particles.empty()) {
            std::cout << "No valid Pythia particles found in event " << ievent << std::endl;
            continue;
        }

        float psi_n[6], v1, v2, v3, v4, v5, v6;
        for (int i = 0; i < 6; ++i) {
            psi_n[i] = (rand->Uniform() - 0.5) * 2 * TMath::Pi() / (i + 1);
        }
        psi_n[1] = GetPsi2(event_plane_angle);

        std::vector<fastjet::PseudoJet> particles{};
        
        // fake calo binning
        // TH2F * h2_energy_density_calobinned_emcal = new TH2F("h2_energy_density_calobinned_emcal", "h2_energy_density_calobinned_emcal", 24, -1.1, 1.1, 64, -TMath::Pi(), TMath::Pi());

        for (auto &ppj : pythia_particles)
        {
            fastjet::PseudoJet p(ppj->px(), ppj->py(), ppj->pz(), ppj->e());
            p.set_user_index(1); // Set user index to 1 for Pythia particles
            particles.push_back(p);
        }

        for ( auto &pj : hijing_particles) 
        {
            // zero out flow angles
            v1 = 0, v2 = 0, v3 = 0, v4 = 0, v5 = 0, v6 = 0;
            float phi_0 = NormPhi(pj->phi());
            float pt = pj->perp();
            float eta = pj->eta();

            set_vn(impact_parameter, eta, pt, v1, v2, v3, v4, v5, v6);
            // scale vn
            v1 *= scale_factor;
            v2 *= scale_factor;
            v3 *= scale_factor;
            v4 *= scale_factor;
            v5 *= scale_factor;
            v6 *= scale_factor;

            double phishift = 0;
            const gsl_root_fsolver_type * T = gsl_root_fsolver_brent;
            gsl_root_fsolver *s = gsl_root_fsolver_alloc(T);
            float params[13] = { phi_0, v1, v2, v3, v4, v5, v6,
                                psi_n[0], psi_n[1], psi_n[2], psi_n[3], psi_n[4], psi_n[5] };
            gsl_function F;
            F.function = &vn_func;
            F.params = &params;
            double x_lo = -2.0 * TMath::Pi(), x_hi = 2.0 * TMath::Pi();
            gsl_root_fsolver_set(s, &F, x_lo, x_hi);
            int iter = 0;
            int status;
            double phi;
            while (true) {
                iter++;
                gsl_root_fsolver_iterate(s);
                status = gsl_root_fsolver_iterate(s);
                phi = gsl_root_fsolver_root(s);
                x_lo = gsl_root_fsolver_x_lower(s);
                x_hi = gsl_root_fsolver_x_upper(s);
                status = gsl_root_test_interval(x_lo, x_hi, 0, 0.00001);
                if (status == GSL_SUCCESS || status == GSL_FAILURE || iter > 1000) {
                    break;
                }
            }
            gsl_root_fsolver_free(s);
            phishift = phi - phi_0;
            if (iter >= 1000 )
            {
                phishift = 0; // If we didn't converge, don't apply any shift
            } 
            
            
            CLHEP::HepLorentzVector momentum(pj->px(), pj->py(), pj->pz(), pj->e());
            if (fabs(phishift) > 1e-7)
            {
                momentum.rotateZ(phishift);  // DPM check units * Gaudi::Units::rad);
            }

            fastjet::PseudoJet p(momentum.px(), momentum.py(), momentum.pz(), momentum.e());
            p.set_user_index(0); // Set user index to 0 for Hijing particles
            particles.push_back(p);
            
            // Fill the profiles with the shifted particle
            prof_v2pt_afterburner[imp_bin]->Fill(pt, v2);
            prof_v3pt_afterburner[imp_bin]->Fill(pt, v3);
            prof_v4pt_afterburner[imp_bin]->Fill(pt, v4);
            prof_v5pt_afterburner[imp_bin]->Fill(pt, v5);
            prof_v6pt_afterburner[imp_bin]->Fill(pt, v6);



        }
        

        bge.set_particles(particles);
        double rho = bge.rho();

        fastjet::ClusterSequenceArea clust_seq_pythia(particles, jet_def_antikt, area_def);
        std::vector<fastjet::PseudoJet> jets = sorted_by_pt(clust_seq_pythia.inclusive_jets(SUBLEAD_PT_MIN));

        if (jets.empty()) {
            // std::cout << "No jets found in event " << ievent << std::endl;
            continue;
        }

        // clear jet vectors
        jetpt.clear();
        jeteta.clear();
        jetphi.clear();
        frac_pT_pythia.clear();
        
        for (const auto &j : jets) 
        {
            
            if (!j.has_area()){
                continue; // Skip jets without area information
            }
            
            float jpt_raw = j.pt();
            float jarea = j.area();
            float jpt = jpt_raw - rho * jarea;
            float jeta = j.eta();
            if ( is_bad_jet_eta(jeta, truth_zvtx, JET_R) || jpt < SUBLEAD_PT_MIN ) {
                continue; // Skip jets in bad eta regions or below sublead threshold
            }
            
            jetpt.push_back(jpt);
            jeteta.push_back(jeta);
            jetphi.push_back(NormPhi(j.phi()));

            float px_py = 0, py_py , pz_pz = 0, E_E = 0;
            float px_raw = 0, py_raw = 0, pz_raw = 0, E_raw = 0;
            for (const auto &constituent : j.constituents()) 
            {
                if (constituent.user_index() == 1) // Pythia particle
                {
                    px_py += constituent.px();
                    py_py += constituent.py();
                    pz_pz += constituent.pz();
                    E_E  += constituent.e();

                    px_raw += constituent.px();
                    py_raw += constituent.py();
                    pz_raw += constituent.pz();
                    E_raw  += constituent.e();
                }
                else if (constituent.user_index() == 0) // Hijing particle
                {
                    px_raw += constituent.px();
                    py_raw += constituent.py();
                    pz_raw += constituent.pz();
                    E_raw  += constituent.e();
                }
            }
            fastjet::PseudoJet j_pythia(px_py, py_py, pz_pz, E_E);
            fastjet::PseudoJet j_raw(px_raw, py_raw, pz_raw, E_raw);
            float sum_pT_pythia = j_pythia.pt();
            float sum_pT_total  = j_raw.pt();
            float frac = (sum_pT_total > 0) ? (sum_pT_pythia / sum_pT_total) : 0.0;
            frac_pT_pythia.push_back(frac);
        } // end for jets

        for ( unsigned int i = 1; i < jetpt.size(); ++i ){
            float dphi = NormPhi(jetphi[0] - jetphi[i]);
            dphi = fabs(dphi);
            h1_dphi_incl[cent_bin]->Fill(dphi);
            if ( i == 1 ) {h1_dphi_excl[cent_bin]->Fill(dphi);}
        }


        // clean up
        for (auto pj : pythia_particles) { delete pj; }
        for (auto pj : hijing_particles) { delete pj; }

        nAcceptedEvents++;
        impact_par_bins->Fill(impact_parameter);
        cent_bins->Fill(centrality);

        // Fill the output tree
        tout->Fill();


    }

    std::cout << "Total accepted events: " << nAcceptedEvents << std::endl;

    // ---------- Write & close ----------
    fout->cd();
    tout->Write();
    
    for (int i = 0; i < N_IMP_PARM_BINS; ++i)
    {
        prof_v2pt_afterburner[i]->Write();
        prof_v3pt_afterburner[i]->Write();
        prof_v4pt_afterburner[i]->Write();
        prof_v5pt_afterburner[i]->Write();
        prof_v6pt_afterburner[i]->Write();
    }
    for (int ic = 0; ic < N_CENT_BINS; ++ic) {
        h1_dphi_incl[ic]->Write();
        h1_dphi_excl[ic]->Write();
    }
    impact_par_bins->Write();
    cent_bins->Write();

    fout->Close();

    fin->Close();
    std::cout << "Output written to: " << output_file << std::endl;
}
