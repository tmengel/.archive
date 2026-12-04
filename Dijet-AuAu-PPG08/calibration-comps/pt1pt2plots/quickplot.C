#include "plottingDefs.h"

doEtaCut = true;
doNegEnergyCut = true;
jetParameter = 0.3;

int quickplot()
{
    const std::string & infile_old = "pT1pT2_old.root";
    const std::string & infile_new_old = "pT1pT2_old_scaled.root";
    const std::string & infile_new = "pT1pT2_new.root";
    const std::string & outfile = "compare_pt1pt2.root";


    // silence warnings
    setStyle();

    auto fin_new = TFile::Open(infile_new.c_str(), "READ");
    auto fin_new_old = TFile::Open(infile_new_old.c_str(), "READ");
    auto fin_old = TFile::Open(infile_old.c_str(), "READ");
    if ( !fin_new || !fin_new->IsOpen() || !fin_old || !fin_old->IsOpen() || !fin_new_old || !fin_new_old->IsOpen() ) 
    {
        std::cerr << "Error: Could not open one or more input files." << std::endl;
        return -1;
    }   

    auto h1_cent_new = (TH1F*)fin_new->Get("h1_cent");
    auto h2_cent_pt1_new = (TH2F*)fin_new->Get("h2_cent_pt1");
    auto h2_cent_pt2_new = (TH2F*)fin_new->Get("h2_cent_pt2");
    auto h2_cent_pt_new = (TH2F*)fin_new->Get("h2_cent_pt");
    auto h1_nleads_new = (TH1F*)fin_new->Get("h1_nleads");
    auto h1_nexclusive_new = (TH1F*)fin_new->Get("h1_nexclusive");
    auto h1_ninclusive_new = (TH1F*)fin_new->Get("h1_ninclusive");
    auto h1_njets_new = (TH1F*)fin_new->Get("h1_njets");
    auto h1_nevents_new = (TH1F*)fin_new->Get("h1_nevents");
    auto h1_energyscale_new = (TH1F*)fin_new->Get("h1_energyscale");
    if ( !h1_cent_new || !h2_cent_pt1_new || !h2_cent_pt2_new || !h2_cent_pt_new || !h1_nleads_new || !h1_nexclusive_new || !h1_ninclusive_new || !h1_njets_new || !h1_nevents_new || !h1_energyscale_new ) 
    {
        std::cerr << "Error: Could not retrieve one or more histograms from new file." << std::endl;
        return -1;
    }
    h1_cent_new->SetName("h1_cent_new");
    h2_cent_pt1_new->SetName("h2_cent_pt1_new");
    h2_cent_pt2_new->SetName("h2_cent_pt2_new");
    h2_cent_pt_new->SetName("h2_cent_pt_new");
    h1_nleads_new->SetName("h1_nleads_new");
    h1_nexclusive_new->SetName("h1_nexclusive_new");
    h1_ninclusive_new->SetName("h1_ninclusive_new");
    h1_njets_new->SetName("h1_njets_new");
    h1_nevents_new->SetName("h1_nevents_new");
    h1_energyscale_new->SetName("h1_energyscale_new");

    auto h1_cent_old = (TH1F*)fin_old->Get("h1_cent");
    auto h2_cent_pt1_old = (TH2F*)fin_old->Get("h2_cent_pt1");
    auto h2_cent_pt2_old = (TH2F*)fin_old->Get("h2_cent_pt2");
    auto h2_cent_pt_old = (TH2F*)fin_old->Get("h2_cent_pt");
    auto h1_nleads_old = (TH1F*)fin_old->Get("h1_nleads");
    auto h1_nexclusive_old = (TH1F*)fin_old->Get("h1_nexclusive");
    auto h1_ninclusive_old = (TH1F*)fin_old->Get("h1_ninclusive");
    auto h1_njets_old = (TH1F*)fin_old->Get("h1_njets");
    auto h1_nevents_old = (TH1F*)fin_old->Get("h1_nevents");
    auto h1_energyscale_old = (TH1F*)fin_old->Get("h1_energyscale");
    if ( !h1_cent_old || !h2_cent_pt1_old || !h2_cent_pt2_old || !h2_cent_pt_old || !h1_nleads_old || !h1_nexclusive_old || !h1_ninclusive_old || !h1_njets_old || !h1_nevents_old || !h1_energyscale_old ) 
    {
        std::cerr << "Error: Could not retrieve one or more histograms from old file." << std::endl;
        return -1;
    }
    h1_cent_old->SetName("h1_cent_old");
    h2_cent_pt1_old->SetName("h2_cent_pt1_old");
    h2_cent_pt2_old->SetName("h2_cent_pt2_old");
    h2_cent_pt_old->SetName("h2_cent_pt_old");
    h1_nleads_old->SetName("h1_nleads_old");
    h1_nexclusive_old->SetName("h1_nexclusive_old");
    h1_ninclusive_old->SetName("h1_ninclusive_old");
    h1_njets_old->SetName("h1_njets_old");
    h1_nevents_old->SetName("h1_nevents_old");
    h1_energyscale_old->SetName("h1_energyscale_old");

    auto h1_cent_new_old = (TH1F*)fin_new_old->Get("h1_cent");
    auto h2_cent_pt1_new_old = (TH2F*)fin_new_old->Get("h2_cent_pt1");
    auto h2_cent_pt2_new_old = (TH2F*)fin_new_old->Get("h2_cent_pt2");
    auto h2_cent_pt_new_old = (TH2F*)fin_new_old->Get("h2_cent_pt");
    auto h1_nleads_new_old = (TH1F*)fin_new_old->Get("h1_nleads");
    auto h1_nexclusive_new_old = (TH1F*)fin_new_old->Get("h1_nexclusive");
    auto h1_ninclusive_new_old = (TH1F*)fin_new_old->Get("h1_ninclusive");
    auto h1_njets_new_old = (TH1F*)fin_new_old->Get("h1_njets");
    auto h1_nevents_new_old = (TH1F*)fin_new_old->Get("h1_nevents");
    auto h1_energyscale_new_old = (TH1F*)fin_new_old->Get("h1_energyscale");
    if ( !h1_cent_new_old || !h2_cent_pt1_new_old || !h2_cent_pt2_new_old || !h2_cent_pt_new_old || !h1_nleads_new_old || !h1_nexclusive_new_old || !h1_ninclusive_new_old || !h1_njets_new_old || !h1_nevents_new_old || !h1_energyscale_new_old ) 
    {
        std::cerr << "Error: Could not retrieve one or more histograms from old scaled file." << std::endl;
        return -1;
    }
    h1_cent_new_old->SetName("h1_cent_new_old");
    h2_cent_pt1_new_old->SetName("h2_cent_pt1_new_old");
    h2_cent_pt2_new_old->SetName("h2_cent_pt2_new_old");
    h2_cent_pt_new_old->SetName("h2_cent_pt_new_old");
    h1_nleads_new_old->SetName("h1_nleads_new_old");
    h1_nexclusive_new_old->SetName("h1_nexclusive_new_old");
    h1_ninclusive_new_old->SetName("h1_ninclusive_new_old");
    h1_njets_new_old->SetName("h1_njets_new_old");
    h1_nevents_new_old->SetName("h1_nevents_new_old");
    h1_energyscale_new_old->SetName("h1_energyscale_new_old");


    const double nom_textsize = 0.04;
    TCanvas * c;
    TLegend * leg;
    TLatex * tex;
    std::vector<std::string> tags = {sPHENIX_Tag, DataType_Tag};

    std::vector< TH1F* > hpt1_new_vec = getXSlices(h2_cent_pt1_new);
    std::vector< TH1F* > hpt1_new_old_vec = getXSlices(h2_cent_pt1_new_old);
    std::vector< TH1F* > hpt1_old_vec = getXSlices(h2_cent_pt1_old);
    std::vector< TH1F* > hpt2_new_vec = getXSlices(h2_cent_pt2_new);
    std::vector< TH1F* > hpt2_new_old_vec = getXSlices(h2_cent_pt2_new_old);
    std::vector< TH1F* > hpt2_old_vec = getXSlices(h2_cent_pt2_old);
    // std::vector< TH1F* > hpt_new_vec = getXSlices(h2_cent_pt_new);
    // std::vector< TH1F* > hpt_new_old_vec = getXSlices(h2_cent_pt_new_old);
    // std::vector< TH1F* > hpt_old_vec = getXSlices(h2_cent_pt_old);

    auto fout = TFile::Open(outfile.c_str(), "RECREATE");
    fout->cd();
    for (int icent = 0; icent < nCentBins; ++icent)
    {
     
        c = new TCanvas("c","c", 1200, 800);
        gPad->SetLogy();
        // TPad * pad1 = new TPad("pad1", "pad1", 0.0, 0.3, 1.0, 1.0);
        // pad1->SetBottomMargin(0.0);
        // pad1->SetLeftMargin(0.15);
        // pad1->SetRightMargin(0.05);
        // pad1->SetTopMargin(0.05);
        // pad1->SetLogy();
        // pad1->Draw();

        // TPad * pad2 = new TPad("pad2", "pad2", 0.0, 0.0, 1.0, 0.3);
        // pad2->SetTopMargin(0.0);
        // pad2->SetLeftMargin(0.15);
        // pad2->SetRightMargin(0.05);
        // pad2->SetBottomMargin(0.2);
        // pad2->Draw();

        double scale = 1.0;
       
        leg = new TLegend(0.65, 0.7, 0.85, 0.93);
        leg->SetFillStyle(0);
        leg->SetFillColor(0);
        leg->SetBorderSize(0);
        leg->SetTextSize(nom_textsize*scale);

        tex = new TLatex();
        tex->SetTextSize(nom_textsize*scale);
        tex->SetNDC();

        float nevents_old = h1_nleads_old->GetBinContent(icent+1);
        float nevents_new_old = h1_nleads_new_old->GetBinContent(icent+1);
        float nevents_new = h1_nleads_new->GetBinContent(icent+1);
        std::cout << "Centrality bin " << icent << " (" << CentBins[icent] << "-" << CentBins[icent+1] << "%): "
                  << "nEvents old = " << nevents_old
                  << ", nEvents old scaled = " << nevents_new_old
                  << ", nEvents new = " << nevents_new
                  << std::endl;

        std::vector< TH1F* > hs = {
            hpt1_old_vec[icent], hpt1_new_old_vec[icent], hpt1_new_vec[icent],
            hpt2_old_vec[icent], hpt2_new_old_vec[icent], hpt2_new_vec[icent],
            // hpt_old_vec[icent], hpt_new_old_vec[icent], hpt_new_vec[icent]
        };
        std::vector< std::string > labs = {
            "p_{T,1}, old calib",
            "p_{T,1}, old calib x (0.944)",
            "p_{T,1}, new calib",
            "p_{T,2}, old calib",
            "p_{T,2}, old calib x (0.944)",
            "p_{T,2}, new calib",
            // "p_{T}, old calib",
            // "p_{T}, old calib x (0.9)",
            // "p_{T}, new calib"
        };

        // for ( auto & h : hs ) 
        // {
        //     fout->cd();
        //     h->Write();
        // }
        
        std::string xaxislab = "p_{T} [GeV]";
        std::string yaxislab = "Counts";
        std::string yaxislab_ratio = "Ratio";

        std::vector< int > colors = {kRed+1, kBlack, kAzure-2, kRed+1, kBlack, kAzure-2, kRed+1, kBlack, kAzure-2};
        std::vector< int > markers = { kFullCircle, kFullCircle, kFullCircle, kOpenCircle, kOpenCircle, kOpenCircle, kFullSquare, kFullSquare, kFullSquare};
        float markersize = MARKER_SIZE;
        float linewidth = LINE_WIDTH;

        std::string cent_tag  = Form("%d - %d%%", (int)(CentBins[icent]), (int)(CentBins[icent+1]));
        
        std::vector< float > norm_factors = {
            nevents_old, nevents_new_old, nevents_new,
            nevents_old, nevents_new_old, nevents_new,
            // nevents_old, nevents_new_old, nevents_new
        };
        float max_y = 0;
        // pad1->cd();
        for (size_t i = 0; i < hs.size(); ++i)
        {
            auto h = hs[i];
            h->SetLineColor(colors[i]);
            h->SetMarkerColor(colors[i]);
            h->SetMarkerStyle(markers[i]);
            h->SetMarkerSize(markersize*scale);
            h->SetLineWidth(linewidth*scale);
            h->GetXaxis()->SetTitle(xaxislab.c_str());
            h->GetXaxis()->SetNdivisions(505);
            
            h->GetYaxis()->SetTitle(yaxislab.c_str());
            h->GetYaxis()->SetTitleOffset(1.5);
            h->GetYaxis()->SetTitleSize(nom_textsize*scale);
            h->GetYaxis()->SetLabelSize(nom_textsize*scale);
            h->GetXaxis()->SetTitleSize(nom_textsize*scale);
            h->GetXaxis()->SetLabelSize(nom_textsize*scale);
            // h->Scale( 1.0 / norm_factors[i] );
            if (i == 0) {
                h->Draw("PE");
                leg->AddEntry(h, labs[i].c_str(), "lp");

            } else {
                h->Draw("PE same");
                leg->AddEntry(h, labs[i].c_str(), "lp");
            }
            fout->cd();
            h->Write();
        
            // h->GetYaxis()->SetRangeUser(1e-6, 1e2);
            // if (h->GetMaximum() > max_y) max_y = h->GetMaximum();
        }
        // for (size_t i = 0; i < hs.size(); ++i)
        // {
        //     auto h = hs[i];
        //     // h->GetYaxis()->SetRangeUser(1e-3, 1e9);
        // }

        // for ( auto & h : hs ) 
        // {
        //     fout->cd();
        //     h->Write();
        // }
        
        // for (size_t i = 0; i < hs.size(); ++i)
        // {
        //     auto h = hs[i];
        //     if (i == 0) {
        //         h->Draw("PE");
        //         leg->AddEntry(h, labs[i].c_str(), "lp");

        //     } else {
        //         h->Draw("PE same");
        //         leg->AddEntry(h, labs[i].c_str(), "lp");

        //     }
        // }
        leg->Draw("same");

        float tx = 0.20;
        float ty = 0.3;
        for (const auto & tag : tags)
        {
            tex->DrawLatex(tx, ty, tag.c_str());
            ty -= 0.05;
        }
        tex->DrawLatex(tx, ty, cent_tag.c_str());


        // pad2->cd();
        // scale = 1/0.6;

        // std::vector< TH1F* > hratios_num = {
        //     hpt1_new_old_vec[icent], hpt1_new_vec[icent],
        //     hpt2_new_old_vec[icent], hpt2_new_vec[icent],
        //     hpt_new_old_vec[icent], hpt_new_vec[icent]
        // };
        // colors = {kBlack, kAzure-2, kBlack, kAzure-2, kBlack, kAzure-2};
        // markers = {kFullCircle, kFullCircle, kOpenCircle, kOpenCircle, kFullSquare, kFullSquare};
        // std::vector< TH1F * > hratios_denom = {
        //     hpt1_old_vec[icent], hpt1_old_vec[icent],
        //     hpt2_old_vec[icent], hpt2_old_vec[icent],
        //     hpt_old_vec[icent], hpt_old_vec[icent]
        // };
        // for (size_t i = 0; i < hratios_num.size(); ++i)
        // {

        //     auto h = hratios_num[i];
        //     h->Divide(hratios_denom[i]);


        //     h->SetLineColor(colors[i]);
        //     h->SetMarkerColor(colors[i]);
        //     h->SetMarkerStyle(markers[i]);
        //     h->SetMarkerSize(markersize*scale);
        //     h->SetLineWidth(linewidth*scale);
        //     h->GetXaxis()->SetTitle(xaxislab.c_str());
        //     h->GetXaxis()->SetRangeUser(PtBins[0]-3, PtBins[nPtBins]+3);
        //     h->GetXaxis()->SetNdivisions(505);
            
        //     h->GetYaxis()->SetTitle(yaxislab.c_str());
        //     h->GetYaxis()->SetTitleOffset(1.5);
        //     h->GetYaxis()->SetTitleSize(nom_textsize*scale);
        //     h->GetYaxis()->SetLabelSize(nom_textsize*scale);
        //     h->GetXaxis()->SetTitleSize(nom_textsize*scale);
        //     h->GetXaxis()->SetLabelSize(nom_textsize*scale);
        //     h->GetYaxis()->SetTitle(yaxislab_ratio.c_str());
        //     h->GetYaxis()->SetRangeUser(0.5, 1.5);
        //     if (i == 0) {
        //         h->Draw("PE");
        //     } else {
        //         h->Draw("PE same");
        //     }
        // }

        // TLine * line = new TLine(PtBins[0]-3, 1.0, PtBins[nPtBins]+3, 1.0);
        // line->SetLineColor(kBlack);
        // line->SetLineStyle(2);
        // line->SetLineWidth(2);
        // line->Draw("same");
    
        c->Update();
        c->SaveAs(Form("ptcomp_cent%d.png", icent));

        delete c;
        delete leg;
        delete tex;
        // delete line;
    }

    fout->Close();
    fin_new->Close();
    fin_old->Close();
    fin_new_old->Close();

    return 0;
    
}