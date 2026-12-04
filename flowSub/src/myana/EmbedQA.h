#ifndef MYANA_EMBEDQA_H
#define MYANA_EMBEDQA_H

//===========================================================
/// \file EmbedQA.h
/// \brief Histogram QA of the embedding DSTs of Fun4All_EmbedCalo.C: event counts, vertex and centrality, the
///        embedded minus HIJING-only tower energy per layer (maps, spectra, tower counts), the PYTHIA energy in
///        cones around the truth jets (response and position of the embedded event), truth-jet spectra, sEPD planes
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <string>

class PHCompositeNode;
class TH1;
class TH2;
class TProfile;
class TProfile2D;

/// All histograms are written to the output file (hadd-able over jobs). Layers: 0 = EMCal, 1 = IHCal, 2 = OHCal.
/// dE = embedded - HIJING-only tower energy (good towers in both containers), i.e. the PYTHIA event plus the
/// difference of the two waveform-sim draws.
class EmbedQA : public SubsysReco
{
 public:
  explicit EmbedQA(const std::string &outputfile = "EMBED_QA.root");
  ~EmbedQA() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }
  void set_truth_jet_node(const std::string &node) { m_truth_jet_node = node; }

 private:
  std::string m_outputfile;
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};
  std::string m_truth_jet_node{"AntiKt_Truth_r04"};

  // event
  TH1 *m_h_nevt{nullptr};  ///< 1 all, 2 towers ok, 3 min. bias, 4 |z| < 60, 5 min. bias and |z| < 60, 6 with a truth jet > 10
  TH1 *m_h_evt{nullptr};   ///< event sequence number (1-200 within the HIJING segment)
  TH1 *m_h_zvtx{nullptr};
  TH1 *m_h_centile{nullptr};
  TH2 *m_h2_cent_zvtx{nullptr};
  TH1 *m_h_sepd_psi2[3]{nullptr, nullptr, nullptr};
  TProfile *m_p_cos_sepd_rp{nullptr};  ///< cos 2(Psi_sEPD - Psi_RP) vs centrality per sEPD side
  // towers per layer
  TProfile2D *m_p2_dE_map[3]{nullptr, nullptr, nullptr};   ///< <dE> (ieta, iphi)
  TProfile2D *m_p2_hij_map[3]{nullptr, nullptr, nullptr};  ///< <E_HIJ> (ieta, iphi)
  TH2 *m_h2_bad_map[3]{nullptr, nullptr, nullptr};         ///< towers not good (ieta, iphi)
  TH1 *m_h_dE_tower[3]{nullptr, nullptr, nullptr};         ///< dE per tower
  TH1 *m_h_ndiff[3]{nullptr, nullptr, nullptr};            ///< towers with |dE| > 0.5 GeV per event
  TH2 *m_h2_sumdE_lead[3]{nullptr, nullptr, nullptr};      ///< sum dE vs leading truth pT
  TH2 *m_h2_sumE_hij_cent[3]{nullptr, nullptr, nullptr};   ///< sum E_HIJ vs centrality
  TH2 *m_h2_sumE_emb_cent[3]{nullptr, nullptr, nullptr};   ///< sum E_emb vs centrality
  // leading truth jet (R = 0.4, |eta| < 0.7): PYTHIA energy in the R = 0.4 cone
  TH2 *m_h2_resp_all{nullptr};  ///< sum_cone dE_T / pT vs pT, three layers
  TH2 *m_h2_resp_emc{nullptr};  ///< EMCal only
  TH2 *m_h2_deta{nullptr};      ///< dE-weighted centroid - truth axis, eta, vs pT
  TH2 *m_h2_dphi{nullptr};      ///< phi
  TH2 *m_h2_dE_eta_phi{nullptr};  ///< dE of all towers relative to the leading jet axis (pT > 20)
  // truth jets
  TH1 *m_h_jetpt{nullptr};
  TH1 *m_h_leadpt{nullptr};
  TH2 *m_h2_jet_eta_phi{nullptr};
  TH1 *m_h_njet{nullptr};
};

#endif
