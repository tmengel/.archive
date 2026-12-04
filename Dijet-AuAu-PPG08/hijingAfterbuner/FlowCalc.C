#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

#include <flowAfterburner/flowAfterburner.h>


float calc_v2(double b, double eta, double pt)
{
    float a1;
    float a2;
    float a3;
    float a4;
    a1 = 0.4397 * exp(-(b - 4.526) * (b - 4.526) / 72.0) + 0.636;
    a2 = 1.916 / (b + 2) + 0.1;
    a3 = 4.79 * 0.0001 * (b - 0.621) * (b - 10.172) * (b - 23) + 1.2;  // this is >0 for b>0
    a4 = 0.135 * exp(-0.5 * (b - 10.855) * (b - 10.855) / 4.607 / 4.607) + 0.0120;

    float temp1 = pow(pt, a1) / (1 + exp((pt - 3.0) / a3));
    float temp2 = pow(pt + 0.1, -a2) / (1 + exp(-(pt - 4.5) / a3));
    float temp3 = 0.01 / (1 + exp(-(pt - 4.5) / a3));

    float v2t = (a4 * (temp1 + temp2) + temp3) * exp(-0.5 * eta * eta / 3.43 / 3.43);

    return v2t;
}

void jjia_minbias_new(double b,  double pt , double eta, float & v2, float & v3)
{
    v2 = calc_v2(b, eta, pt);
    float fb = 0.97 + (1.06 * exp(-0.5 * b * b / 3.2 / 3.2));
    v3 = pow(fb * sqrt(v2), 3);
    return;
}

void FlowCalc( 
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
        const double BINS_IMP_PARM[] = {0.5, 1.5, 5.5, 6.5, 9.5, 10.5}; 
        const int N_IMP_PARM_BINS = sizeof(BINS_IMP_PARM) / sizeof(BINS_IMP_PARM[0]) - 1; 
        const double BINS_PT[] = {0.15, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};
        const int N_PT = sizeof(BINS_PT) / sizeof(BINS_PT[0]) - 1; 
        
        TProfile * prof_v2pt[N_IMP_PARM_BINS];
        TProfile * prof_v3pt[N_IMP_PARM_BINS];
        TProfile * prof_v2pt_afterburner[N_IMP_PARM_BINS];
        TProfile * prof_v3pt_afterburner[N_IMP_PARM_BINS];
        for (int i = 0; i < N_IMP_PARM_BINS; ++i) 
        {
            prof_v2pt[i] = new TProfile(Form("prof_v2pt_imp%d", i), Form("prof_v2pt_imp%d", i), N_PT, BINS_PT);
            prof_v3pt[i] = new TProfile(Form("prof_v3pt_imp%d", i), Form("prof_v3pt_imp%d", i), N_PT, BINS_PT);
            prof_v2pt_afterburner[i] = new TProfile(Form("prof_v2pt_afterburner_imp%d", i), Form("prof_v2pt_afterburner_imp%d", i), N_PT, BINS_PT);
            prof_v3pt_afterburner[i] = new TProfile(Form("prof_v3pt_afterburner_imp%d", i), Form("prof_v3pt_afterburner_imp%d", i), N_PT, BINS_PT);
        }
        
    // Output and init done -------------------------------------------

    // TTree processing -------------------------------------
        // std::cout << "Starting event loop..." << std::endl;
        // int nAcceptedEvents = 0;
        // for (int i = 0; i < nentries; ++i) 
        // {

        //     t->GetEntry(i);
        //     if (i % 10000 == 0) 
        //     {
        //         std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        //     }
        //     // if (i==100000)
        //     // {
        //     //     break;
        //     // }

        //     int imp_bin = -1;
        //     for (int b = 0; b < N_IMP_PARM_BINS; ++b)
        //     {
        //         if (impact_parameter >= BINS_IMP_PARM[b] && impact_parameter < BINS_IMP_PARM[b + 1])
        //         {
        //             imp_bin = b;
        //             break;
        //         }
        //     }
        //     if (imp_bin == -1)
        //     {
        //         // std::cout << "Warning: Impact parameter out of range: " << impact_parameter << std::endl;
        //         continue;
        //     }


        
        
        //     float sumPtBinned[N_PT] = {0.0};
        //     float v2ptBinned[N_PT] = {0.0};
        //     float v3ptBinned[N_PT] = {0.0};
        //     float sumPtBinned_v3[N_PT] = {0.0};
        //     for (size_t j = 0; j < g4_truth_pt->size(); ++j) 
        //     {   
        //         float pt = g4_truth_pt->at(j);
        //         float eta = g4_truth_eta->at(j);
        //         float phi = g4_truth_phi->at(j);
        //         int is_embedded = g4_is_embedded->at(j);

        //         int ptbin = -1;
        //         for (int b = 0; b < N_PT; ++b)
        //         {
        //             if (pt >= BINS_PT[b] && pt < BINS_PT[b + 1])
        //             {
        //                 ptbin = b;
        //                 break;
        //             }
        //         }
        //         if (ptbin == -1)
        //         {
        //             continue;
        //         }

        //         v2ptBinned[ptbin] += pt * std::cos(2 * (phi - event_plane_angle));
        //         v3ptBinned[ptbin] += pt * std::cos(3 * (phi - psi3_truth_forward));
        //         sumPtBinned[ptbin] += pt;
        //         sumPtBinned_v3[ptbin] += pt;
        //     } // loop over particles
        
        //     for (int b = 0; b < N_PT; ++b)
        //     {
        //         if (sumPtBinned[b] > 0)
        //         {
        //             v2ptBinned[b] /= sumPtBinned[b];
        //             // v3ptBinned[b] /= sumPtBinned_v3[b];
        //             float ptbin = (BINS_PT[b] + BINS_PT[b + 1]) / 2.0;
        //             prof_v2pt[imp_bin]->Fill(ptbin, v2ptBinned[b]);
        //             // prof_v3pt[imp_bin]->Fill(ptbin, v3ptBinned[b]);
        //         }
        //         if (sumPtBinned_v3[b] > 0)
        //         {
        //             v3ptBinned[b] /= sumPtBinned_v3[b];
        //             float ptbin = (BINS_PT[b] + BINS_PT[b + 1]) / 2.0;
        //             prof_v3pt[imp_bin]->Fill(ptbin, v3ptBinned[b]);
        //         }
        //     } // end of pt bin loop
            
        // } // End of event loop

        std::cout << "Starting event loop..." << std::endl;
        int nAcceptedEvents = 0;

        const int N_SUBS = 2;
        float ref_v2[N_IMP_PARM_BINS] = {0.0};
        float ref_v3[N_IMP_PARM_BINS] = {0.0};
        float ref_w2[N_IMP_PARM_BINS] = {0.0};
        float ref_w3[N_IMP_PARM_BINS] = {0.0};
        float diffcum2[N_IMP_PARM_BINS][N_SUBS][N_PT] = {0.0};
        float diffcum2_W2[N_IMP_PARM_BINS][N_SUBS][N_PT] = {0.0};
        float diffcum3[N_IMP_PARM_BINS][N_SUBS][N_PT] = {0.0};
        float diffcum3_W3[N_IMP_PARM_BINS][N_SUBS][N_PT] = {0.0};

        for (int i = 0; i < nentries; ++i) 
        {

            t->GetEntry(i);
            if (i % 10000 == 0) 
            {
                std::cout << "Processing entry " << i << " of " << nentries << std::endl;
            }

            int nsub = i % N_SUBS;

            int imp_bin = -1;
            for (int b = 0; b < N_IMP_PARM_BINS; ++b)
            {
                if (impact_parameter >= BINS_IMP_PARM[b] && impact_parameter < BINS_IMP_PARM[b + 1])
                {
                    imp_bin = b;
                    break;
                }
            }
            if (imp_bin == -1)
            {
                continue;
            }

            float Q2_real = 0.0;
            float Q2_imag = 0.0;
            float Q3_real = 0.0;
            float Q3_imag = 0.0;
            float M = 0.0;
            
            float p2_real[N_PT] = {0.0};
            float p2_imag[N_PT] = {0.0};
            float p3_real[N_PT] = {0.0};
            float p3_imag[N_PT] = {0.0};
            float mp[N_PT] = {0.0};
            float mq[N_PT] = {0.0};


            for (size_t j = 0; j < g4_truth_pt->size(); ++j) 
            {
                float pt = g4_truth_pt->at(j);
                float eta = g4_truth_eta->at(j);
                float phi = g4_truth_phi->at(j);

                Q2_real += TMath::Cos(2.0*phi);
                Q2_imag += TMath::Sin(2.0*phi);
                Q3_real += TMath::Cos(3.0*phi);
                Q3_imag += TMath::Sin(3.0*phi);
                M+=1.0;

                int ptbin = -1;
                for (int b = 0; b < N_PT; ++b)
                {
                    if (pt >= BINS_PT[b] && pt < BINS_PT[b + 1])
                    {
                        ptbin = b;
                        break;
                    }
                }
                if (ptbin == -1)
                {
                    continue;
                }

                p2_real[ptbin] += TMath::Cos(2.0*phi);
                p2_imag[ptbin] += TMath::Sin(2.0*phi);
                p3_real[ptbin] += TMath::Cos(3.0*phi);
                p3_imag[ptbin] += TMath::Sin(3.0*phi);
                mp[ptbin] += 1.0;
                mq[ptbin] += 1.0;

                float v2_ab, v3_ab;
                jjia_minbias_new(impact_parameter, pt, eta, v2_ab, v3_ab);
                prof_v2pt_afterburner[imp_bin]->Fill(pt, v2_ab);
                prof_v3pt_afterburner[imp_bin]->Fill(pt, v3_ab);
            } 

            float MagQ2_Sqr = Q2_real * Q2_real + Q2_imag * Q2_imag;
            float MagQ3_Sqr = Q3_real * Q3_real + Q3_imag * Q3_imag;
            
            ref_v2[imp_bin]+= (MagQ2_Sqr - M)/(M*(M - 1.0));
            ref_v3[imp_bin]+= (MagQ3_Sqr - M)/(M*(M - 1.0));
            ref_w2[imp_bin]+= M*(M - 1.0);
            ref_w3[imp_bin]+= M*(M - 1.0);
            
            for (int b = 0; b < N_PT; ++b)
            {
                if (mp[b] > 0)
                {
                    diffcum2[imp_bin][nsub][b] += ( (p2_real[b] * Q2_real + p2_imag[b] * Q2_imag) - mq[b] )/( (mp[b]*M) - mq[b]);
                    diffcum2_W2[imp_bin][nsub][b] += ((mp[b]*M) - mq[b]);
                    diffcum3[imp_bin][nsub][b] += ( (p3_real[b] * Q3_real + p3_imag[b] * Q3_imag) - mq[b] )/( (mp[b]*M) - mq[b]);
                    diffcum3_W3[imp_bin][nsub][b] += ((mp[b]*M) - mq[b]);
                }
            } // end of pt bin loop for diff cum
        
        } // End of event loop

        for (int b = 0; b < N_IMP_PARM_BINS; ++b)
        {
            if (ref_v2[b] != 0)
            {
                ref_v2[b] /= ref_w2[b];
            }
            if (ref_v3[b] != 0)
            {
                ref_v3[b] /= ref_w3[b];
            }
        
            if (ref_v2[b] != 0)
            {
                for (int p = 0; p < N_PT; ++p)
                {
                    for (int n = 0; n < N_SUBS; ++n)
                        if (diffcum2_W2[b][n][p] != 0)
                        {
                            diffcum2[b][n][p] /= diffcum2_W2[b][n][p];
                            float ptbin = (BINS_PT[p] + BINS_PT[p + 1]) / 2.0;
                            prof_v2pt[b]->Fill(ptbin, diffcum2[b][n][p] / TMath::Sqrt(ref_v2[b]));
                        }
                } // end of pt bin loop for diff cum
            }
            if (ref_v3[b] != 0)
            {
                for (int p = 0; p < N_PT; ++p)
                {
                    for (int n = 0; n < N_SUBS; ++n)
                        if (diffcum3_W3[b][n][p] != 0)
                        {
                            diffcum3[b][n][p] /= diffcum3_W3[b][n][p];
                            float ptbin = (BINS_PT[p] + BINS_PT[p + 1]) / 2.0;
                            prof_v3pt[b]->Fill(ptbin, diffcum3[b][n][p] / TMath::Sqrt(ref_v3[b]));
                        }
                } // end of pt bin loop for diff cum
            }
        } // end of imp bin loop



        std::cout << "Finished processing " << nentries << " entries." << std::endl;

    // END of TTree processing -------------------------------------
        fout->cd();
        for (int i = 0; i < N_IMP_PARM_BINS; ++i) {
            prof_v2pt[i]->Write();
            prof_v3pt[i]->Write();
            prof_v2pt_afterburner[i]->Write();
            prof_v3pt_afterburner[i]->Write();
        }
        fout->Write();
        fout->Close();

    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------

}
