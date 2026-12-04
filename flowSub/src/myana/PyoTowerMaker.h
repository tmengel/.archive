#ifndef MYANA_PYOTOWERMAKER_H
#define MYANA_PYOTOWERMAKER_H

//===========================================================
/// \file PyoTowerMaker.h
/// \brief PYTHIA-only towers of the embedding DSTs (Fun4All_EmbedCalo.C): embedded minus HIJING-only tower energy,
///        written as <out prefix>_<det> TowerInfo containers that the standard jet chain (RetowerCEMC,
///        TowerJetInput) can read with that prefix
//===========================================================

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;

/// Per channel: energy = E(emb) - E(HIJ) if both towers are good and |E(emb) - E(HIJ)| >= threshold, else 0; the
/// status (good, masked, ...) is the embedded tower's. The threshold removes the noise-level differences between the
/// two waveform-sim draws away from the jets (the pedestal waveforms are shared, the photon statistics and timing
/// draws are not).
class PyoTowerMaker : public SubsysReco
{
 public:
  explicit PyoTowerMaker(const std::string &name = "PyoTowerMaker");
  ~PyoTowerMaker() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  void set_threshold(float e) { m_threshold = e; }
  void set_emb_prefix(const std::string &p) { m_emb_prefix = p; }
  void set_hij_prefix(const std::string &p) { m_hij_prefix = p; }
  void set_out_prefix(const std::string &p) { m_out_prefix = p; }

 private:
  float m_threshold{0.03};
  std::string m_emb_prefix{"TOWERINFO_CALIB"};
  std::string m_hij_prefix{"TOWERINFO_CALIB_HIJ"};
  std::string m_out_prefix{"TOWERINFO_CALIB_PYO"};
  long m_nevt{0};
  long m_nkept[3]{0, 0, 0};
};

#endif
