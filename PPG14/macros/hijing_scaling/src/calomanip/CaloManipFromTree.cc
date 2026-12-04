#include "CaloManipFromTree.h"

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h> // for PHWHERE

#include <ffaobjects/EventHeader.h>
#include <ffaobjects/EventHeaderv1.h>


#include <calobase/TowerInfo.h> 
#include <calobase/TowerInfoContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <iostream>
#include <algorithm>
#include <cstdlib>

#include <TFile.h>
#include <TTree.h>


int CaloManipFromTree::Init(PHCompositeNode * /*topNode*/)
{
  

  m_tfile = TFile::Open(m_ttree_path.c_str(), "READ");
  if (!m_tfile || m_tfile->IsZombie())
  {
    std::cout << PHWHERE << "Error opening input tree file " << m_ttree_path << std::endl;
    exit(1);
  }

  m_ttree = dynamic_cast<TTree*>(m_tfile->Get("T"));
  if (!m_ttree)
  {
    std::cout << "CaloManipFromTree: ERROR - cannot find emb input tree in file "
              << m_ttree_path << std::endl;
    exit(1);
  }

  if (Verbosity() > 0) m_ttree->Show(0);

  m_ttree->SetBranchStatus("*", false);
  m_ttree->SetBranchStatus("event_id", true);
  m_ttree->SetBranchStatus("b", true);
  m_ttree->SetBranchStatus("ep_angle", true);
  m_ttree->SetBranchStatus("psi1", true);
  m_ttree->SetBranchStatus("psi2", true);
  m_ttree->SetBranchStatus("psi3", true);
  m_ttree->SetBranchStatus("psi4", true);
  m_ttree->SetBranchStatus("psi5", true);
  m_ttree->SetBranchStatus("psi6", true);
  // m_ttree->SetBranchStatus("%s_E", true); // where %s is calo type, e.g. "cemc_E"
  // m_ttree->SetBranchStatus("%s_isgood", true); // where %s is calo type, e.g. "cemc_isgood"
  m_ttree->SetBranchStatus(Form("%s_E", m_calo_type.c_str()), true);
  m_ttree->SetBranchStatus(Form("%s_isgood", m_calo_type.c_str()), true);
  m_ttree->SetBranchAddress("event_id", &m_ttree_eventid);
  m_ttree->SetBranchAddress("b", &m_ttree_b);
  m_ttree->SetBranchAddress("ep_angle", &m_ttree_ep_angle);
  m_ttree->SetBranchAddress("psi2", &m_ttree_psi2);
  m_ttree->SetBranchAddress("psi3", &m_ttree_psi3);
  m_ttree->SetBranchAddress("psi4", &m_ttree_psi4);
  m_ttree->SetBranchAddress("psi5", &m_ttree_psi5);
  m_ttree->SetBranchAddress("psi6", &m_ttree_psi6);
  m_ttree->SetBranchAddress(Form("%s_E", m_calo_type.c_str()), m_ttree_tower_E);
  m_ttree->SetBranchAddress(Form("%s_isgood", m_calo_type.c_str()), m_ttree_tower_isgood);

  m_eventid = -1;
  m_nentries_in_tree = m_ttree->GetEntries();
  std::cout << "CaloManipFromTree: opened input tree file " << m_ttree_path << " with " << m_nentries_in_tree << " entries" << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;

}
int CaloManipFromTree::InitRun( PHCompositeNode * topNode )
{

  if ( Verbosity( ) > 0 ) 
  {
    std::cout << PHWHERE << " Initialized CaloManipFromTree with input node: " << m_input_node 
        << " scale factor: " << m_scale_factor 
        << " min energy: " << m_min_energy 
        << " max energy: " << m_max_energy 
        << " output node: " << m_copy_node 
        << " save original towers: " << m_save_original_towers 
      << std::endl;
  }

  return CreateNode( topNode );

}

int CaloManipFromTree::process_event( PHCompositeNode * topNode )
{

  m_eventid++; 
  if ( Verbosity( ) > 1 )
  {
    std::cout << PHWHERE << " Processing event in CaloManipFromTree" << std::endl;
  }


  // load nodes
  int ret = LoadNodes( topNode );
  if ( ret != Fun4AllReturnCodes::EVENT_OK )
  {
    std::cout << PHWHERE << " Failed to load nodes in CaloManipFromTree" << std::endl;  
    return ret;
  }

  if ( !EventIsMatch(topNode) )
  {
    std::cout << PHWHERE << " Event ID " << m_eventid << " does not match tree event ID " << m_ttree_eventid << ", skipping. " << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  auto manip_towerinfo = m_srcti; // towers to be manipulated

  // apply remainder of manipulations
  for ( auto ich = 0; ich < m_ntowers; ich++ )
  {
    auto t = manip_towerinfo -> get_tower_at_channel( ich );
    if ( !t )
    {
      if ( Verbosity( ) > 0 )
      {
        std::cout << PHWHERE << " Tower at channel " << ich << " not found, skipping. " << std::endl;
      }
      continue;
    } 
    if ( !t -> get_isGood() || std::isnan( t -> get_energy() ) )
    { 
      // tower is masked, skip
      continue;
    }

    unsigned int towerkey = manip_towerinfo -> encode_key( ich );
    int ieta = manip_towerinfo -> getTowerEtaBin( towerkey );
    int iphi = manip_towerinfo -> getTowerPhiBin( towerkey );
    
    // now load the energy stored in the tree
    float tree_energy = m_ttree_tower_E[ieta][iphi];
    float tree_isgood = m_ttree_tower_isgood[ieta][iphi];
    if ( tree_isgood != 1 )
    {
      // tower is masked in tree, skip
      continue;
    }
    
    float this_E = t -> get_energy(); // embedded

    // float pythia_only_approx = this_E - tree_energy; // this is an approximation of the pythia-only energy, since the original embedded tower energy may not be exactly the same as the tree energy due to manipulations after the tree was made.
    // tree_energy *= m_scale_factor; // apply energy scale to tree energy (UE)
    
    float new_E = this_E +  (tree_energy * ( m_scale_factor - 1.0 )); // apply energy scale to tree energy (UE) and add to embedded energy

    if ( Verbosity() > 3 )
    {
      std::cout << PHWHERE << " Tower channel " << ich 
        << " new energy: " << new_E 
        << " ( original energy: " << t -> get_energy() << " ) " 
        << std::endl;
    }
    t -> set_energy( new_E );
  } // end loop over channels

  return Fun4AllReturnCodes::EVENT_OK;
}

int CaloManipFromTree::CreateNode( PHCompositeNode * topNode )
{
  
  std::cout << PHWHERE << " Creating nodes in CaloManipFromTree" << std::endl;
  auto src_towerinfo = getTowerInfo( topNode, m_input_node );

  if ( m_save_original_towers )
  {
    if ( m_copy_node.empty() )  // this is the default behavior
    {
      m_copy_node = m_input_node + "_ORIGINAL";
      if ( Verbosity() > 0 ) 
      {
        std::cout << PHWHERE \
          <<  " Copy node name not set, using default name: " << m_copy_node \
          << std::endl;
      }
    }

    std::cout << PHWHERE \
      <<  " Saving original towers from input node " << m_input_node \
      <<  " to copy node " << m_copy_node \
      << std::endl;
    
    auto m_copy_towerinfo = getTowerInfo( topNode, m_copy_node, false ); // don't abort on missing
    if ( !m_copy_towerinfo )
    {
      std::cout << PHWHERE \
        <<  " Creating copy node " << m_copy_node << " of input node " << m_input_node \
        << std::endl;

      PHNodeIterator iter(topNode);
      // auto dstNode = dynamic_cast< PHCompositeNode * >( iter.findFirst( "PHCompositeNode", "DST" ) );
      // if ( !dstNode ) 
      // {
      //   std::cout << PHWHERE << "DST Node missing, doing nothing." << std::endl;
      //   return Fun4AllReturnCodes::ABORTRUN;
      // }

      // PHNodeIterator dstiter( dstNode );
      auto src_node = dynamic_cast< PHNode* > (iter.findFirst( "PHIODataNode", m_input_node ) );
      if ( !src_node ) 
      { 
        std::cout << PHWHERE << m_input_node << " Node missing, doing nothing." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }

      auto parentNode = dynamic_cast< PHCompositeNode * >( src_node->getParent() );
      if (! parentNode ) 
      {
        std::cout << PHWHERE << "parentNode is missing, doing nothing." << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }

      m_copy_towerinfo = dynamic_cast< TowerInfoContainer* >( src_towerinfo->CloneMe() );
      auto newNode = new PHIODataNode< PHObject >( m_copy_towerinfo, m_copy_node, "PHObject" );
      parentNode->addNode( newNode );

    }// end of create copy node

    // make sure it exists now
    m_copy_towerinfo = getTowerInfo( topNode, m_copy_node, true ); // abort on missing
    
    if ( Verbosity() > 0 ) 
    {
      std::cout << PHWHERE \
        <<  " Copy node " << m_copy_node << " exists." \
        << std::endl;
      m_copy_towerinfo->identify();
      std::cout << std::endl;
      std::cout << PHWHERE \
        <<  " Input node " << m_input_node << " exists." \
        << std::endl;
      src_towerinfo->identify();
      std::cout << std::endl;
    }

  } // end of m_save_original_towers
  
  return Fun4AllReturnCodes::EVENT_OK;
} 

int CaloManipFromTree::LoadNodes( PHCompositeNode * topNode )
{
  if ( Verbosity( ) > 0 )
  {
    std::cout << PHWHERE << " Loading nodes in CaloManipFromTree" << std::endl;
  }

  m_srcti = getTowerInfo( topNode, m_input_node );
  if ( m_save_original_towers )
  {
    m_copyti = getTowerInfo( topNode, m_copy_node );
  }
  else
  {
    m_copyti = (TowerInfoContainer *) m_srcti -> CloneMe();
  }  
  m_copyti -> Reset();

  m_ntowers = m_srcti -> size( );
  m_unmasked_keys.clear();
  m_masked_keys.clear();
  for ( auto ich = 0; ich < m_ntowers; ich++ )
  {
    auto st = m_srcti -> get_tower_at_channel( ich );
    auto ct = m_copyti -> get_tower_at_channel( ich );
    ct -> copy_tower( st ); // copy original tower info
    
    if ( ! ( st -> get_isHot() 
        || st -> get_isNoCalib() 
        || st -> get_isNotInstr() 
        || st -> get_isBadChi2() 
        || std::isnan( st -> get_energy() ) ) )
    {
      m_unmasked_keys.push_back( ich );
    }
    else 
    {
      m_masked_keys.push_back( ich );
    }
  } // end loop over channels

  if ( Verbosity( ) > 1 )
  {
    std::cout << PHWHERE << " Loaded nodes in CaloManipFromTree" << std::endl;
    std::cout << "Source TowerInfoContainer: " << std::endl;
    m_srcti -> identify();
    std::cout << "Copy TowerInfoContainer: " << std::endl;
    m_copyti -> identify();
    
    
    // individual tower info (alot of output)
    if ( Verbosity( ) > 4 )
    {
      std::cout << "(E_org, E_copy), (t_org, t_copy) for all towers: " << std::endl;
      for ( auto ich = 0; ich < m_ntowers; ich++ )
      {
        auto st = m_srcti -> get_tower_at_channel( ich );
        auto ct = m_copyti -> get_tower_at_channel( ich );
        std::cout << "Channel " << ich << ": ( " \
          << st -> get_energy() << ", " \
          << ct -> get_energy() << " ), (" \
          << st -> get_time() << ", " \
          << ct -> get_time() << " ) " \
          << std::endl;
      } // end loop over channels
      std::cout << std::endl;
    } // end Verbosity > 3



  } // end Verbosity > 0

  return Fun4AllReturnCodes::EVENT_OK;
}

inline TowerInfoContainer * CaloManipFromTree::getTowerInfo( PHCompositeNode * topNode, 
  const std::string & node_name , bool abort_on_missing 
)
{
  auto towerinfo = findNode::getClass<TowerInfoContainer>( topNode, node_name );
  if ( ! towerinfo )
  {
    if ( abort_on_missing )
    {
      std::cout << PHWHERE \
        <<  " Input node " << node_name << " missing, aborting." \
        << std::endl;
      exit(1);
    }
    else
    {
      std::cout << PHWHERE \
        <<  " Input node " << node_name << " missing, returning nullptr." \
        << std::endl;
      return nullptr;
    }
  }
  return towerinfo;
}

int CaloManipFromTree::GetEventHeaderInfo( PHCompositeNode *topNode )
{
  // get event header info
  ResetEventHeader();
  auto eventhead = findNode::getClass<EventHeader>( topNode, m_eventhead_node );
  if ( !eventhead ) 
  {
    std::cout << PHWHERE << " Input node " << m_eventhead_node << " Node missing, doing nothing." << std::endl;
    exit(-1);
  }

  m_b = eventhead->get_ImpactParameter();
  m_ep_angle = eventhead->get_EventPlaneAngle();
  m_psi1 = eventhead->get_FlowPsiN(1);
  m_psi2 = eventhead->get_FlowPsiN(2);
  m_psi3 = eventhead->get_FlowPsiN(3);
  m_psi4 = eventhead->get_FlowPsiN(4);
  m_psi5 = eventhead->get_FlowPsiN(5);
  m_psi6 = eventhead->get_FlowPsiN(6);
  if ( Verbosity() > 1 ) 
  {
    std::cout << PHWHERE << " - b = " << m_b << ", ep_angle = " << m_ep_angle << ", psi1 = " << m_psi1 << ", psi2 = " << m_psi2 << ", psi3 = " << m_psi3 << ", psi4 = " << m_psi4 << ", psi5 = " << m_psi5 << ", psi6 = " << m_psi6 << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

bool CaloManipFromTree::EventIsMatch( PHCompositeNode *topNode )
{
  // load info from this run (fun4all)
  int ret = GetEventHeaderInfo( topNode );
  if ( ret != Fun4AllReturnCodes::EVENT_OK )
  {
    std::cout << PHWHERE << " Failed to get event header info in CaloManipFromTree" << std::endl;  
    return false;
  }

  m_ttree -> GetEntry( m_eventid );

  if ( Verbosity() > 2 )
  {
    std::cout << PHWHERE << " Comparing event header info to tree for event ID " << m_eventid << ": " << std::endl;
    std::cout << "b: " << m_b << " vs. " << m_ttree_b << std::endl;
    std::cout << "ep_angle: " << m_ep_angle << " vs. " << m_ttree_ep_angle << std::endl;
    std::cout << "psi2: " << m_psi2 << " vs. " << m_ttree_psi2 << std::endl;
    std::cout << "psi3: " << m_psi3 << " vs. " << m_ttree_psi3 << std::endl;
    std::cout << "psi4: " << m_psi4 << " vs. " << m_ttree_psi4 << std::endl;
    std::cout << "psi5: " << m_psi5 << " vs. " << m_ttree_psi5 << std::endl;
    std::cout << "psi6: " << m_psi6 << " vs. " << m_ttree_psi6 << std::endl;
  }

  if ( m_ttree_b == m_b 
    && m_ttree_ep_angle == m_ep_angle 
    && m_ttree_psi2 == m_psi2 
    && m_ttree_psi3 == m_psi3 
    && m_ttree_psi4 == m_psi4 
    && m_ttree_psi5 == m_psi5 
    && m_ttree_psi6 == m_psi6 
  ) 
  {
    
    return true;
  }
  else 
  {
    return false;
  }
}