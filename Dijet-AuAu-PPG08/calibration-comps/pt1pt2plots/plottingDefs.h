#ifndef PLOTTINGDEFS_H
#define PLOTTINGDEFS_H

#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

const int COLORS[] = {kBlack, kMagenta+2 , kAzure-2, kRed,  kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.5;
const float LINE_WIDTH = 3.5;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";

void setStyle(const std::string & status = "Internal", const std::string & data = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV")
{
    sPHENIX_Tag = Form("#it{#bf{sPHENIX}} %s", status.c_str());
    DataType_Tag = data;
    std::cout << "Set plot style with tags:" << std::endl;
    std::cout << "sPHENIX_Tag: " << sPHENIX_Tag
                << "\nDataType_Tag: " << DataType_Tag << std::endl;
    // silence warnings
    gErrorIgnoreLevel = kWarning;
    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);

}

std::vector< TH1F* > getXSlices(TH2F * h2)
{   
    if (!h2) {
        std::cerr << "Error: Null histogram pointer passed to getXSlices." << std::endl;
        return {};
    }
    std::vector<TH1F*> slices {};
    int nxbins = h2->GetNbinsX();
    for (int ix = 1; ix <= nxbins; ++ix)
    {
        h2->GetXaxis()->SetRange(ix, ix);
        auto hslice = (TH1F*)h2->ProjectionY(Form("%s_cent%d", h2->GetName(), ix-1));
        if ( hslice ) {
            slices.push_back(hslice);
        }
    }
    return slices;

}



bool doEtaCut = false;   
bool doNegEnergyCut = false;
float jetParameter = 0.3;

const float CentBins[] = {0, 10, 30, 50, 90};
const int nCentBins = sizeof(CentBins) / sizeof(CentBins[0]) - 1;

const float PtBins[] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 }; 
const int nPtBins = sizeof(PtBins) / sizeof(PtBins[0]) - 1;

const std::pair<float, float>  pT1_range = std::make_pair(20.9, 51.8);
const std::pair<float, float>  pT2_range = std::make_pair(8.4, 51.8);

const float radius_EM = 93.5;
const float minz_EM = -130.23;
const float maxz_EM = 130.23;

const float radius_IH = 127.503;
const float minz_IH = -170.299;
const float maxz_IH = 170.299;

const float radius_OH = 225.87;
const float minz_OH = -301.683;
const float maxz_OH = 301.683;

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

bool is_bad_jet_eta(float jet_eta, float zertex) 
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
    minlimit += jetParameter;
    maxlimit -= jetParameter;
    return (jet_eta < minlimit || jet_eta > maxlimit);
}


bool accept_jet(
    float jet_eta, 
    float zertex, 
    float jet_pT,
    float jet_energy
)
{
    if ( doNegEnergyCut && jet_energy < 0.0 ) 
    { // Skip jets with negative energy
        return false;
    }

    if ( jet_pT < PtBins[0]  || jet_pT >= PtBins[nPtBins] )
    { // Skip jets below the minimum pT cut
        return false;
    }
            
    if ( doEtaCut && is_bad_jet_eta( jet_eta, zertex ) ) 
    {  // Apply eta cut
        return false; 
    } 

    return true;
}



#endif // PLOTTINGDEFS_H