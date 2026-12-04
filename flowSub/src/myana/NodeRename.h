#ifndef MYANA_NODERENAME_H
#define MYANA_NODERENAME_H

#include <fun4all/SubsysReco.h>

#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;

/// Renames DST nodes at InitRun (in registration order). Used to run the same calorimeter tower chain twice in one
/// job: the first chain's output nodes are renamed before the second chain's InitRun creates its own. The first
/// chain's modules keep their containers by pointer; its later modules must be configured with the new names.
class NodeRename : public SubsysReco
{
 public:
  explicit NodeRename(const std::string &name = "NodeRename");
  int InitRun(PHCompositeNode *topNode) override;
  void add_rename(const std::string &from, const std::string &to);

 private:
  std::vector<std::pair<std::string, std::string>> m_pairs;
};

#endif
