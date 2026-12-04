#ifndef CaloManipFromTree_CaloManipFromTree_H
#define CaloManipFromTree_CaloManipFromTree_H

#include <fun4all/SubsysReco.h>

#include <string>
#include <vector>
#include <limits>

class TFile;
class TTree;

class PHCompositeNode;
class TRandom3;
class TowerInfoContainer;

class CaloManipFromTree : public SubsysReco {
 
 public:

  CaloManipFromTree( const std::string & name = "CaloManipFromTree" ) : SubsysReco(name) {}
  ~CaloManipFromTree() override {}

  int Init( PHCompositeNode * /*topNode*/ ) override;
  int InitRun( PHCompositeNode * topNode ) override;
  int process_event( PHCompositeNode * topNode ) override;

  void setNodeInput ( const std::string & name ) 
  { m_input_node = name; }

  void setTreeInput ( const std::string & name , const std::string & calo )
  { 
    m_ttree_path = name; 
    m_calo_type  = calo;
  }

  void scaleE ( const float factor ) 
  { m_scale_factor = factor; }

  void setMinE( const float min_e ) 
  { m_min_energy = min_e; }
  
  void setMaxE( const float max_e ) 
  { m_max_energy = max_e; }

  void copyOriginal( const bool b = true, const std::string & name = "" ) 
  { m_save_original_towers = b; m_copy_node = name; }

 private:


  std::string m_input_node { "" };
  std::string m_ttree_path { "" };
  std::string m_calo_type { "" };

  std::string m_eventhead_node = "EventHeader";
  
  float m_b { 0.0 };
  float m_ep_angle { 0.0 };
  float m_psi1 { 0.0 };
  float m_psi2 { 0.0 };
  float m_psi3 { 0.0 };
  float m_psi4 { 0.0 };
  float m_psi5 { 0.0 };
  float m_psi6 { 0.0 };
  int GetEventHeaderInfo( PHCompositeNode *topNode );
  void ResetEventHeader()
  {
    m_b = -999;
    m_ep_angle = -999;
    m_psi1 = -999;
    m_psi2 = -999;
    m_psi3 = -999;
    m_psi4 = -999;
    m_psi5 = -999;
    m_psi6 = -999;
  }

  TFile *m_tfile {nullptr};
  TTree *m_ttree {nullptr};
  int m_eventid { -1 };
  int m_nentries_in_tree { -1 };
  int m_ttree_eventid { -1 };
  float m_ttree_b { 0.0 };
  float m_ttree_ep_angle { 0.0 };
  float m_ttree_psi2 { 0.0 };
  float m_ttree_psi3 { 0.0 };
  float m_ttree_psi4 { 0.0 };
  float m_ttree_psi5 { 0.0 };
  float m_ttree_psi6 { 0.0 };
  static const int k_ieta = 24;
  static const int k_iphi = 64;
  float m_ttree_tower_E[k_ieta][k_iphi] {};
  float m_ttree_tower_isgood[k_ieta][k_iphi] {};
  
  float m_scale_factor { 1.0 };
  float m_min_energy { -std::numeric_limits<float>::max() };
  float m_max_energy {  std::numeric_limits<float>::max() };
  
  bool m_save_original_towers { false };
  std::string m_copy_node { "" };

  TowerInfoContainer* m_srcti { nullptr };
  TowerInfoContainer* m_copyti { nullptr} ;

  int m_ntowers { -1 };
  std::vector< unsigned int  > m_unmasked_keys {};
  std::vector< unsigned int  > m_masked_keys {};
  
  int CreateNode( PHCompositeNode * topNode );
  int LoadNodes( PHCompositeNode * topNode );
  bool EventIsMatch( PHCompositeNode * topNode );

  inline TowerInfoContainer * getTowerInfo( 
    PHCompositeNode * topNode, 
    const std::string & node_name , 
    bool abort_on_missing = true );

  
};

#endif  // CaloManipFromTree_CaloManipFromTree_H
