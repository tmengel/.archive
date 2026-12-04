#ifndef MYANA_NODESIZEPRINT_H
#define MYANA_NODESIZEPRINT_H

#include <fun4all/SubsysReco.h>

#include <string>
#include <vector>

class PHCompositeNode;

/// Prints the number of entries of PHG4HitContainer and TowerInfoContainer nodes (debugging of module ordering)
class NodeSizePrint : public SubsysReco
{
 public:
  explicit NodeSizePrint(const std::string &name = "NodeSizePrint");
  int process_event(PHCompositeNode *topNode) override;
  void add_node(const std::string &node);
  void set_max_events(int n) { m_max_events = n; }

 private:
  std::vector<std::string> m_nodes;
  int m_max_events{5};
  int m_count{0};
};

#endif
