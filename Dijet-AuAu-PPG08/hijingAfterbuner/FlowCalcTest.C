#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

#include <flowAfterburner/flowAfterburner.h>


double calc_v2(double b, double eta, double pt)
{
    double a1;
    double a2;
    double a3;
    double a4;
    a1 = 0.4397 * exp(-(b - 4.526) * (b - 4.526) / 72.0) + 0.636;
    a2 = 1.916 / (b + 2) + 0.1;
    a3 = 4.79 * 0.0001 * (b - 0.621) * (b - 10.172) * (b - 23) + 1.2;  // this is >0 for b>0
    a4 = 0.135 * exp(-0.5 * (b - 10.855) * (b - 10.855) / 4.607 / 4.607) + 0.0120;

    double temp1 = pow(pt, a1) / (1 + exp((pt - 3.0) / a3));
    double temp2 = pow(pt + 0.1, -a2) / (1 + exp(-(pt - 4.5) / a3));
    double temp3 = 0.01 / (1 + exp(-(pt - 4.5) / a3));

    double v2t = (a4 * (temp1 + temp2) + temp3) * exp(-0.5 * eta * eta / 3.43 / 3.43);

    return v2t;
}

void jjia_minbias_new(double b,  double pt , double eta, double & v2, double & v3)
{
    v2 = calc_v2(b, eta, pt);
    double fb = 0.97 + (1.06 * exp(-0.5 * b * b / 3.2 / 3.2));
    v3 = pow(fb * sqrt(v2), 3);
    return;
}

void FlowCalcTest( 
    const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/HIJING_PYTHIA/jet10_flow.root",
    const std:: string &output_file = "output_skimmer.root"
) 
{
    
    // OPEN and init -------------------------------------------
        std::cout << "Skimmer: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) 
        {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }
        
    // OPEN and init done -------------------------------------------

    // TTree Init ------------------------------------------------

        auto t = (TTree*)fin->Get("T");     
        if (!t)
        {
            std::cerr << "Error: Could not find TTree in the input file." << std::endl;
            exit(1);
        }   

        int global_event_id = -1;
        float zvrtx = 0.0;
        float m_truth_zvtx = 0;
        int centrality = -1.0;
        float impact_parameter = -1;
        float event_plane_angle = -1;
        float psi2_NS_shifted = -999, psi3_NS_shifted = -999;
        float psi2_truth = -999, psi3_truth = -999;
        float psi2_truth_forward = -999, psi3_truth_forward = -999;
        std::vector<float> * g4_truth_pt = 0;
        std::vector<float> * g4_truth_eta = 0;
        std::vector<float> * g4_truth_phi = 0;
        std::vector<int> * g4_truth_pid = 0;
        std::vector<int> * g4_is_embedded = 0;
        t->SetBranchAddress("event_id", &global_event_id);
        t->SetBranchAddress("zvrtx", &zvrtx);
        t->SetBranchAddress("truth_zvtx", &m_truth_zvtx);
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
        int nentries = t->GetEntries();
        std::cout << "Number of entries in T: " << nentries << std::endl;
      
        

    // TTree Init done ------------------------------------------------

    // Output and init -------------------------------------------
        auto fout = TFile::Open(output_file.c_str(), "RECREATE");

        // bin definitions
        const double BINS_IMP_PARM[] = {0.5, 1.5, 5.5, 6.5, 9.5, 10.5, 15.5, 16.5};
        const int N_IMP_PARM_BINS = sizeof(BINS_IMP_PARM) / sizeof(BINS_IMP_PARM[0]) - 1; 
        const double BINS_PT[] = {0.15, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0,  10.0};
        const int N_PT = sizeof(BINS_PT) / sizeof(BINS_PT[0]) - 1; 

        // convenience constants
        TH1F * impact_par_bins = new TH1F("impact_par_bins", "Impact Parameter Bins", N_IMP_PARM_BINS, BINS_IMP_PARM);
        TH1F * pt_bins = new TH1F("pt_bins", "Pt Bins", N_PT, BINS_PT);
        
        TProfile * prof_v2pt[N_IMP_PARM_BINS];
        TProfile * prof_v3pt[N_IMP_PARM_BINS];
        TH2D * v2pt_crosscheck = new TH2D("v2pt_crosscheck", "v2pt_crosscheck", N_IMP_PARM_BINS, BINS_IMP_PARM, N_PT, BINS_PT);
        TH2D * v3pt_crosscheck = new TH2D("v3pt_crosscheck", "v3pt_crosscheck", N_IMP_PARM_BINS, BINS_IMP_PARM, N_PT, BINS_PT);
        TProfile * v2_crosscheck = new TProfile("v2_crosscheck", "v2_crosscheck", N_IMP_PARM_BINS, BINS_IMP_PARM);
        TProfile * v3_crosscheck = new TProfile("v3_crosscheck", "v3_crosscheck", N_IMP_PARM_BINS, BINS_IMP_PARM);
        // TProfile * prof_v2pt_afterburner[N_IMP_PARM_BINS];
        // TProfile * prof_v3pt_afterburner[N_IMP_PARM_BINS];
        std::vector<TProfile*> prof_v2pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
        std::vector<TProfile*> prof_v3pt_afterburner  = std::vector<TProfile*>(N_IMP_PARM_BINS, nullptr);
        for (int i = 0; i <N_IMP_PARM_BINS; ++i) 
        {
            prof_v2pt[i] = new TProfile(Form("prof_v2pt_imp%d", i), Form("prof_v2pt_imp%d", i), N_PT, BINS_PT);
            prof_v3pt[i] = new TProfile(Form("prof_v3pt_imp%d", i), Form("prof_v3pt_imp%d", i), N_PT, BINS_PT);
            prof_v2pt_afterburner[i] = new TProfile(Form("prof_v2pt_afterburner_imp%d", i), Form("prof_v2pt_afterburner_imp%d", i), N_PT, BINS_PT);
            prof_v3pt_afterburner[i] = new TProfile(Form("prof_v3pt_afterburner_imp%d", i), Form("prof_v3pt_afterburner_imp%d", i), N_PT, BINS_PT);
        }

        std::vector<double> ref_v2_num = std::vector<double>(N_IMP_PARM_BINS, 0.0);
        std::vector<double> ref_v3_num = std::vector<double>(N_IMP_PARM_BINS, 0.0);
        std::vector<double> ref_w2_num = std::vector<double>(N_IMP_PARM_BINS, 0.0);
        std::vector<double> ref_w3_num = std::vector<double>(N_IMP_PARM_BINS, 0.0);
        std::vector< std::vector<double>> diff_v2_num = std::vector< std::vector<double>>(N_IMP_PARM_BINS, std::vector<double>(N_PT, 0.0));
        std::vector< std::vector<double>> diff_v3_num = std::vector< std::vector<double>>(N_IMP_PARM_BINS, std::vector<double>(N_PT, 0.0));
        std::vector< std::vector<double>> diff_w2_num = std::vector< std::vector<double>>(N_IMP_PARM_BINS, std::vector<double>(N_PT, 0.0));
        std::vector< std::vector<double>> diff_w3_num = std::vector< std::vector<double>>(N_IMP_PARM_BINS, std::vector<double>(N_PT, 0.0));

    // Output and init done -------------------------------------------

    // TTree processing -------------------------------------
      
        std::cout << "Starting event loop..." << std::endl;
        int nAcceptedEvents = 0;

        // Initialize diff cum arrays
        std::vector<double> mp = std::vector<double>(N_PT, 0.0); // POI
        std::vector<double> mq = std::vector<double>(N_PT, 0.0); // POI & RFP
        for (int ievent = 0; ievent < nentries; ++ievent) 
        {

            t->GetEntry(ievent);
            if (ievent % 1 == 0) 
            {
                std::cout << "Processing entry " << ievent << " of " << nentries << std::endl;
            }
            if (ievent == 200000)
            {
                break;
            }

            int imp_bin = impact_par_bins->FindBin(impact_parameter) - 1;
            if (imp_bin < 0 || imp_bin > N_IMP_PARM_BINS) 
            {
                continue;
            }
            impact_par_bins->Fill(impact_parameter);
            std::cout << "Processing event " << global_event_id << " with impact parameter " << impact_parameter << " in bin " << imp_bin << std::endl;

            TComplex Q2(0.0, 0.0); // POI
            TComplex Q3(0.0, 0.0);
            double M = 0.0; // RFP
            std::vector< TComplex > p2 = std::vector< TComplex >(N_PT, TComplex(0.0, 0.0)); // POI
            std::vector< TComplex > p3 = std::vector< TComplex >(N_PT, TComplex(0.0, 0.0));
            std::vector<double> mp = std::vector<double>(N_PT, 0.0); // POI
            std::vector<double> mq = std::vector<double>(N_PT, 0.0); // POI & RFP

            for (size_t ipart = 0; ipart < g4_truth_pt->size(); ++ipart) 
            {
                double pt = g4_truth_pt->at(ipart);
                double eta = g4_truth_eta->at(ipart);
                double phi = g4_truth_phi->at(ipart);
                int pid = g4_truth_pid->at(ipart);
                
                int ptbin = pt_bins->FindBin(pt) - 1;
                if (ptbin < 0 || ptbin > N_PT) 
                {
                    continue; // skip if pt is out of bounds
                }
                pt_bins->Fill(pt);

                // RFP
                if (std::abs(pid) == 211 ) 
                { // pion
                    Q2 += TComplex(TMath::Cos(2.0 * phi), TMath::Sin(2.0 * phi));
                    Q3 += TComplex(TMath::Cos(3.0 * phi), TMath::Sin(3.0 * phi));
                    M += 1.0;
                    mq.at(ptbin) += 1.0; // RFP & POI
                }

                mp.at(ptbin) += 1.0; // POI
                p2.at(ptbin) += TComplex(TMath::Cos(2.0 * phi), TMath::Sin(2.0 * phi));
                p3.at(ptbin) += TComplex(TMath::Cos(3.0 * phi), TMath::Sin(3.0 * phi));

                // afterburner
                double v2_ab, v3_ab;
                jjia_minbias_new(impact_parameter, pt, eta, v2_ab, v3_ab);
                std::cout << "Event " << global_event_id << ": Afterburner v2 = " << v2_ab << ", v3 = " << v3_ab << " for pt = " << pt << std::endl;
                // prof_v2pt_afterburner[imp_bin]->Fill(pt, v2_ab);
                // prof_v3pt_afterburner[imp_bin]->Fill(pt, v3_ab);
                
            }
            std::cout << "Event " << global_event_id << ": Q2 = " << Q2 << ", Q3 = " << Q3 << ", M = " << M << std::endl;
            ref_v2_num.at(imp_bin) += ( static_cast<double>(Q2.Rho2()) - M );
            ref_v3_num.at(imp_bin) += ( static_cast<double>(Q3.Rho2()) - M );
            ref_w2_num.at(imp_bin) += M * (M - 1.0);
            ref_w3_num.at(imp_bin) += M * (M - 1.0);

            for (int ipt = 0; ipt < N_PT; ++ipt)
            {
                if (mp.at(ipt) > 0)
                {
                    // TComplex p2_Q2star = p2.at(ipt) * (TComplex::Conjugate(Q2));
                    // TComplex p3_Q3star = p3.at(ipt) * (TComplex::Conjugate(Q3));
                    TComplex Q2star = TComplex::Conjugate(Q2);
                    TComplex Q3star = TComplex::Conjugate(Q3);
                    TComplex p2_Q2star = p2.at(ipt) * Q2star;
                    TComplex p3_Q3star = p3.at(ipt) * Q3star;

                    std::cout << "Event " << global_event_id << ": p2_Q2star = " << p2_Q2star << ", p3_Q3star = " << p3_Q3star << std::endl;
                    
                    diff_v2_num.at(imp_bin).at(ipt) += (static_cast<double>(p2_Q2star.Re()) - mq.at(ipt));
                    diff_w2_num.at(imp_bin).at(ipt) += (mp.at(ipt) * M - mq.at(ipt));
                    diff_v3_num.at(imp_bin).at(ipt) += (static_cast<double>(p3_Q3star.Re()) - mq.at(ipt));
                    diff_w3_num.at(imp_bin).at(ipt) += (mp.at(ipt) * M - mq.at(ipt));

                }
            } // end of pt bin loop for diff flow

            std::cout << "Test " << global_event_id << ": ref_v2_num = " << ref_v2_num.at(imp_bin) << ", ref_w2_num = " << ref_w2_num.at(imp_bin) << std::endl;
            nAcceptedEvents++;
            p2.clear();
            p3.clear();
            mp.clear();
            mq.clear();
        } // End of event loop

        for (int imp = 0; imp < N_IMP_PARM_BINS; ++imp)
        {
            if ( ref_w2_num.at(imp) != 0.0 )
            {
                double this_v2 = TMath::Sqrt(ref_v2_num.at(imp)/ ref_w2_num.at(imp));
                if ( !std::isnan(this_v2) || !std::isinf(this_v2) || this_v2 != 0.0 )
                {
                    v2_crosscheck->Fill(impact_par_bins->GetBinCenter(imp + 1), this_v2);
                    for (int ipt = 0; ipt < N_PT; ++ipt)
                    {
                        if (diff_w2_num.at(imp).at(ipt) != 0.0) 
                        {
                            float this_diff_v2 = diff_v2_num.at(imp).at(ipt) / diff_w2_num.at(imp).at(ipt);
                            this_diff_v2 /= this_v2; // normalize by v2

                            double ptval = pt_bins->GetBinCenter(ipt + 1);
                            prof_v2pt[imp]->Fill(ptval, this_diff_v2);
                            v2pt_crosscheck->Fill(impact_par_bins->GetBinCenter(imp + 1), ptval, this_diff_v2);

                        } // end of diff w2 check
                       
                    } // end of pt loop for diff v2
                } // end of v2 check
            } // end of ref w2 check

            if ( ref_w3_num.at(imp) != 0.0 )
            {
                double this_v3 = TMath::Sqrt(ref_v3_num.at(imp)/ ref_w3_num.at(imp));
                if ( !std::isnan(this_v3) || !std::isinf(this_v3) || this_v3 != 0.0 )
                {
                    v3_crosscheck->Fill(impact_par_bins->GetBinCenter(imp + 1), this_v3);
                    for (int ipt = 0; ipt < N_PT; ++ipt)
                    {
                        if (diff_w3_num.at(imp).at(ipt) != 0.0) 
                        {
                            float this_diff_v3 = diff_v3_num.at(imp).at(ipt) / diff_w3_num.at(imp).at(ipt);
                            this_diff_v3 /= this_v3; // normalize by v3

                            double ptval = pt_bins->GetBinCenter(ipt + 1);
                            prof_v3pt[imp]->Fill(ptval, this_diff_v3);
                            v3pt_crosscheck->Fill(impact_par_bins->GetBinCenter(imp + 1), ptval, this_diff_v3);

                        } // end of diff w3 check
                       
                    } // end of pt loop for diff v3
                } // end of v3 check
            } // end of ref w3 check

        }

        std::cout << "Finished processing " << nentries << " entries." << std::endl;

    // END of TTree processing -------------------------------------
        fout->cd();
        for (int i = 0; i < N_IMP_PARM_BINS; ++i) {
            prof_v2pt[i]->Write();
            prof_v3pt[i]->Write();
            prof_v2pt_afterburner[i]->Write();
            prof_v3pt_afterburner[i]->Write();
        }
        v2_crosscheck->Write();
        v3_crosscheck->Write();
        v2pt_crosscheck->Write();
        v3pt_crosscheck->Write();
        impact_par_bins->Write();
        pt_bins->Write();
        fout->Write();
        fout->Close();

    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------

}
