#ifndef MYANA_TOWERINFOCOPY_H
#define MYANA_TOWERINFOCOPY_H

//===========================================================
/// \file TowerInfoCopy.h
/// \brief Copies TowerInfoContainer nodes to new DST nodes (e.g. the HIJING-only towers before PYTHIA is embedded)
//===========================================================

#include <fun4all/SubsysReco.h>

#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;

/// For every (source, destination) pair, the destination node holds a clone of the source container; its towers are
/// copied every event (copy_tower). Registered between the HIJING-only tower chain and PHG4Reco, this keeps the
/// HIJING-only towers while the same chain later overwrites the source nodes with the embedded event.
class TowerInfoCopy : public SubsysReco
{
 public:
  explicit TowerInfoCopy(const std::string &name = "TowerInfoCopy");
  ~TowerInfoCopy() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  void add_copy(const std::string &source, const std::string &destination);

 private:
  std::vector<std::pair<std::string, std::string>> m_pairs;
  bool m_created{false};
};

#endif
