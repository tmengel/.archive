#ifndef MYANA_JESTREE_H
#define MYANA_JESTREE_H

//===========================================================
/// \file JesTree.h
/// \brief Per-event tree for the jet energy scale / resolution with the embedding DSTs: event info, truth jets and the
///        jets of any registered reco containers (e.g. the PYTHIA-only tower jets of PyoTowerMaker)
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;
class TTree;

/// Tree "T", one entry per event: evt (EventHeader sequence), cent (centile 0-1, MBD N+S), is_minbias, zvtx (MBD),
/// mbd_q (N + S charge); per jet set <label>: <label>_pt / _eta / _phi / _e (vectors, pT > min pT, |eta| < 1.5).
class JesTree : public SubsysReco
{
 public:
  explicit JesTree(const std::string &outputfile = "JES_TREE.root");
  ~JesTree() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void add_jets(const std::string &label, const std::string &node, float minpt) { m_sets.push_back({label, node, minpt, {}, {}, {}, {}}); }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }

 private:
  struct Set
  {
    std::string label, node;
    float minpt;
    std::vector<float> pt, eta, phi, e;
  };
  std::string m_outputfile;
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};
  TTree *m_tree{nullptr};
  std::vector<Set> m_sets;
  int m_evt{-1};
  int m_is_minbias{0};
  float m_cent{-1};
  float m_zvtx{0};
  float m_mbd_q{0};
};

#endif
