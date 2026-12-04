#include "DetermineTowerBackgroundv1.h"

#include "RhoUEProfile.h"
#include "TowerBackground.h"
#include "TowerBackgroundv1.h"

#include <calobase/RawTower.h>
#include <calobase/RawTowerContainer.h>
#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <ffaobjects/EventHeader.h>
#include <ffaobjects/EventHeaderv1.h>

#include "TowerRhov1.h"  // local header, not a previously installed copy

#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>

#include <globalvertex/GlobalVertexv3.h>
#include <globalvertex/GlobalVertexMapv1.h>

#include <centrality/CentralityInfo.h>

#include <mbd/MbdOutV2.h>

#include <ffamodules/CDBInterface.h>
#include <cdbobjects/CDBTTree.h>

#include <jetbase/Jetv2.h>
#include <jetbase/JetContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TString.h>

#include <cmath>
#include <iostream>
#include <algorithm>
#include <map>
#include <utility>
#include <vector>
#include <set>
#include <string>
#include <cassert>

const std::vector<std::string> DetermineTowerBackgroundv1::m_calib_layer_names = {"w_cemc", "w_hcalin", "w_hcalout"};

DetermineTowerBackgroundv1::DetermineTowerBackgroundv1(const std::string &name)
  : SubsysReco(name)
{}

DetermineTowerBackgroundv1::~DetermineTowerBackgroundv1()
{
  delete m_calib_tree;
}

int DetermineTowerBackgroundv1::InitRun(PHCompositeNode *topNode)
{
  if (m_flow_mode == 2)
  {
    if (Verbosity())
	  {
	    std::cout << "Loading the average calo v2" << std::endl;
	  }
    if ( LoadCalibrations() )
	  {
	    std::cout << "Load calibrations failed." << std::endl;
	    return Fun4AllReturnCodes::ABORTRUN;
	  }

  }

  auto etacalib_res = LoadEtaCalib();
  if ( etacalib_res != Fun4AllReturnCodes::EVENT_OK )
  {
    return etacalib_res;
  }

  std::cout << "USING LOCAL BUILD\n\n";
  return CreateNode(topNode);
}

int DetermineTowerBackgroundv1::find_bin( const float val, const std::vector<float> & edges )
{
  if ( edges.size() < 2 || std::isnan(val) || val < edges.front() || val >= edges.back() )
  {
    return -1;
  }
  // edges.size() is small (O(10-20)) -- linear search is fine
  for ( size_t i = 0; i + 1 < edges.size(); ++i )
  {
    if ( val >= edges[i] && val < edges[i + 1] )
    {
      return static_cast<int>(i);
    }
  }
  return -1;
}

int DetermineTowerBackgroundv1::LoadEtaCalib()
{
  if ( m_use_event_eta_weights )
  {
    if ( m_use_etaCalib )
    {
      std::cout << "DetermineTowerBackgroundv1::LoadEtaCalib - event-by-event eta weights from the TowerRho"
                << " nodes requested: the calibration file is ignored" << std::endl;
    }
    m_use_etaCalib = false;
    return Fun4AllReturnCodes::EVENT_OK;
  }
  if ( !m_use_etaCalib )
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  std::string calibpath = m_calib_direct_path;
  if ( calibpath.empty() && !m_calib_cdb_tag.empty() )
  {
    calibpath = CDBInterface::instance()->getUrl( m_calib_cdb_tag );
  }

  if ( calibpath.empty() )
  {
    std::cout << PHWHERE << "DetermineTowerBackgroundv1::LoadEtaCalib - no calibration path resolved "
              << "(direct path and CDB tag both empty/unresolved). Falling back to flat rho "
              << "(w === 1 everywhere)." << std::endl;
    m_use_etaCalib = false;
    return Fun4AllReturnCodes::EVENT_OK;
  }

  m_calib_tree = new CDBTTree( calibpath );
  m_calib_tree->LoadCalibrations();

  const int n_eta = m_calib_tree->GetSingleIntValue( "n_eta" );
  const int n_z = m_calib_tree->GetSingleIntValue( "n_zvtx_bins" );
  const int n_mbd = m_calib_tree->GetSingleIntValue( "n_mbdQ_bins" );
  if ( n_eta != m_calib_n_eta_expected || n_z <= 0 || n_mbd <= 0 )
  {
    std::cout << PHWHERE << "DetermineTowerBackgroundv1::LoadEtaCalib - calibration file " << calibpath
              << " looks invalid (n_eta=" << n_eta << ", n_zvtx_bins=" << n_z
              << ", n_mbdQ_bins=" << n_mbd << "). Disabling eta-shape calibration." << std::endl;
    delete m_calib_tree;
    m_calib_tree = nullptr;
    m_use_etaCalib = false;
    return Fun4AllReturnCodes::EVENT_OK;
  }

  m_calib_zvtx_edges.resize( n_z + 1 );
  for ( int i = 0; i <= n_z; ++i )
  {
    m_calib_zvtx_edges[i] = m_calib_tree->GetSingleFloatValue( Form( "zvtx_edge_%d", i ) );
  }
  m_calib_mbdQ_edges.resize( n_mbd + 1 );
  for ( int i = 0; i <= n_mbd; ++i )
  {
    m_calib_mbdQ_edges[i] = m_calib_tree->GetSingleFloatValue( Form( "mbdQ_edge_%d", i ) );
  }

  m_etaCalib_loaded = true;
  if ( Verbosity() > 0 )
  {
    std::cout << "DetermineTowerBackgroundv1::LoadEtaCalib - loaded eta-shape calibration from " << calibpath
              << " (n_zvtx_bins=" << n_z << ", n_mbdQ_bins=" << n_mbd << ")" << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

float DetermineTowerBackgroundv1::get_etaWeight( const int layer_index, const int ieta, bool * is_calibrated ) const
{
  // every early return below is a *fallback*: no calibrated weight was available,
  // so w defaults to 1. Callers distinguish this from a calibrated weight that
  // happens to equal 1.0 via is_calibrated -- never by comparing w to 1.0.
  if ( is_calibrated )
  {
    *is_calibrated = false;
  }

  if ( !m_use_etaCalib || !m_etaCalib_loaded || !m_calib_tree )
  {
    return 1.0f;
  }
  if ( layer_index < 0 || layer_index >= static_cast<int>(m_calib_layer_names.size()) )
  {
    return 1.0f;
  }
  if ( m_calib_izbin < 0 || m_calib_imbd < 0 )
  {
    return 1.0f;  // event's (zvertex,mbdQ) falls outside the calibrated range
  }
  if ( ieta < 0 || ieta >= m_calib_n_eta_expected )
  {
    return 1.0f;
  }

  const int n_mbd_bins = static_cast<int>(m_calib_mbdQ_edges.size()) - 1;
  const int channel = encode_channel( ieta, m_calib_izbin, m_calib_imbd, n_mbd_bins );
  const float w = m_calib_tree->GetFloatValue( channel, m_calib_layer_names.at( layer_index ) );
  if ( !(w > 0) || std::isnan(w) )
  {
    return 1.0f;
  }

  if ( is_calibrated )
  {
    *is_calibrated = true;
  }
  return w;
}

int DetermineTowerBackgroundv1::grab_mbdQ( PHCompositeNode *topNode )
{
  m_mbdQ = 0;
  auto * mbd_node = findNode::getClass<MbdOutV2>( topNode, m_mbd_node );
  if ( !mbd_node )
  {
    static bool once = true;
    if ( once )
    {
      once = false;
      std::cout << PHWHERE << "DetermineTowerBackgroundv1::grab_mbdQ - WARNING - MBD node " << m_mbd_node
                << " not found, continuing with mbdQ = 0 (further warnings will be suppressed)." << std::endl;
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }

  m_mbdQ = mbd_node->get_q(0) + mbd_node->get_q(1);
  if ( std::isnan(m_mbdQ) )
  {
    m_mbdQ = 0;
  }

  if (Verbosity() > 1)
  {
    std::cout << "DetermineTowerBackgroundv1::grab_mbdQ - finished grab_mbdQ with m_mbdQ = " << m_mbdQ << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::LoadCalibrations()
{
  
  CDBTTree * cdbtree_calo_v2 = nullptr;

  std::string calibdir = CDBInterface::instance()->getUrl(m_calib_name);
  if (!m_overwrite_average_calo_v2_path.empty())
  {
    calibdir = m_overwrite_average_calo_v2_path;
  }

  if (calibdir.empty())
  {
    std::cout << "Could not find filename for calo average v2, exiting" << std::endl;
    exit(-1);
  }

  cdbtree_calo_v2 = new CDBTTree(calibdir);
  
    
  cdbtree_calo_v2->LoadCalibrations();

  m_cent_avg_v2.assign(100,0);

  for (int icent = 0; icent < 100; icent++)
  {
    m_cent_avg_v2[icent] = cdbtree_calo_v2->GetFloatValue(icent, "jet_calo_v2");
  }
      
  delete cdbtree_calo_v2;

  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::get_zvrtx(PHCompositeNode *topNode)
{
  m_vtxz = 0;  // default to 0
  GlobalVertex *vtx = nullptr;
  auto * vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if ( !vertexmap )
  {
    std::cout << "DetermineTowerBackgroundv1::get_zvrtx - Fatal Error - GlobalVertexMap node is missing. Please turn on the do_global flag in the main macro in order to reconstruct the global vertex." << std::endl;
    exit(1);
  }

  if ( vertexmap->empty() )
  {
    if (Verbosity() > 0)
    {
      std::cout << "DetermineTowerBackgroundv1::get_zvrtx - empty vertex map, continuing as if zvtx = 0" << std::endl;
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }

  auto vertices = vertexmap -> get_gvtxs_with_type( m_vertex_type );
  if( !vertices.empty() )
  {
    vtx = vertices.at(0);
  }
  else 
  {
    vtx = vertexmap->begin()->second;
  }

  if (vtx)
  {
    m_vtxz = vtx->get_z();
  }

  if ( std::isnan(m_vtxz) || std::abs(m_vtxz) > 1e3 )
  {
    static bool once = true;
    if ( once )
    {
      once = false;
      std::cout << "DetermineTowerBackgroundv1::get_zvrtx - WARNING - vertex is NAN. Continue with zvtx = 0 (further vertex warning will be suppressed)." << std::endl;
    }
    m_vtxz = 0;
  }

  if (Verbosity() > 1)
  {
    std::cout << "DetermineTowerBackgroundv1::get_zvrtx - zvtx = " << m_vtxz << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;

}

TowerInfoContainer * DetermineTowerBackgroundv1::LoadTowerInfoContainer(PHCompositeNode *topNode, const std::string &tower_node_name)
{
  auto * tic = findNode::getClass<TowerInfoContainer>(topNode, tower_node_name.c_str());
  if (!tic)
  {
    std::cout << "DetermineTowerBackgroundv1::LoadTowerInfoContainer - cannot find " << tower_node_name << ", exiting" << std::endl;
    exit(1);
  }
  return tic;
}

RawTowerGeomContainer * DetermineTowerBackgroundv1::LoadTowerGeomContainer(PHCompositeNode *topNode, const std::string &tower_geom_node_name)
{
  auto * tg = findNode::getClass<RawTowerGeomContainer>(topNode, tower_geom_node_name.c_str());
  if (!tg)
  {
    std::cout << "DetermineTowerBackgroundv1::LoadTowerGeomContainer - cannot find " << tower_geom_node_name << ", exiting" << std::endl;
    exit(1);
  }
  return tg;
}

int DetermineTowerBackgroundv1::fill_energy_vectors(PHCompositeNode *topNode, Jet::SRC src)
{

  double tower_r = 0.0;
  m_towerinfos = nullptr;
  m_towergeom = nullptr;
  m_caloid = RawTowerDefs::CalorimeterId::NONE;
  if ( src == Jet::SRC::HCALIN_TOWERINFO )
  {
    m_towerinfos = LoadTowerInfoContainer(topNode, m_ihcal_towerinfo_node);
    m_towergeom  = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
    m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
    tower_r = m_ihcal_r;
  }
  else if ( src == Jet::SRC::HCALOUT_TOWERINFO )
  {
    m_towerinfos  = LoadTowerInfoContainer(topNode, m_ohcal_towerinfo_node);
    m_towergeom   = LoadTowerGeomContainer(topNode, m_ohcal_geom_node);
    m_caloid      = RawTowerDefs::CalorimeterId::HCALOUT;
    tower_r = m_ohcal_r;
  }
  else if ( src == Jet::SRC::CEMC_TOWERINFO_RETOWER  )
  {
    m_towerinfos = LoadTowerInfoContainer(topNode, m_cemc_retowerinfo_node);
    m_towergeom  = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
    m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
    tower_r = m_emcal_r;
  }
  else if ( src == Jet::SRC::CEMC_TOWERINFO  )
  {
    m_towerinfos = LoadTowerInfoContainer(topNode, m_cemc_towerinfo_node);
    m_towergeom  = LoadTowerGeomContainer(topNode, m_cemc_geom_node);
    m_caloid     = RawTowerDefs::CalorimeterId::CEMC;
    tower_r = m_emcal_r;
  }


  int ntowers = m_towerinfos -> size();
  for ( int ich = 0; ich < ntowers; ich++ )
  {
    auto * ti = m_towerinfos -> get_tower_at_channel(ich);
    assert(ti);

    const bool is_bad = !ti -> get_isGood();

    auto tkey             = m_towerinfos -> encode_key( ich );
    int comp_ieta         = m_towerinfos -> getTowerEtaBin( tkey );
    int comp_iphi         = m_towerinfos -> getTowerPhiBin( tkey );
    const auto key        = RawTowerDefs::encode_towerid( m_caloid, comp_ieta, comp_iphi );
    
    auto * tg             = m_towergeom -> get_tower_geometry( key );
    assert(tg);
   
    double comp_phi   = std::atan2( tg -> get_center_y(), tg -> get_center_x() );
    double comp_eta   = tg -> get_eta();
    double comp_E     = ti -> get_energy();

    double comp_z0     = std::sinh( comp_eta ) * tower_r;
    double comp_z      = comp_z0 - m_vtxz;
    double comp_eta_corr = std::asinh( comp_z / tower_r );
    

    const int jeta = m_ihcal_geom -> get_etabin( comp_eta );
    const int jphi = m_ihcal_geom -> get_phibin( comp_phi );
    
    if (jeta < 0 || jphi < 0)
    {
      if (Verbosity() > 3)
      {
        std::cout << "DetermineTowerBackgroundv1::fill_energy_vectors - tower with eta/phi = " << comp_eta << " / " << comp_phi << " is out of bounds, skipping" << std::endl;
      }
      continue;
    }

    if ( src == Jet::SRC::HCALIN_TOWERINFO )
    {
      if ( is_bad || comp_E <= 0.0 )
      {
        m_ihcal_mask.at(jeta).at(jphi) = true;
      }
      m_ihcal_energy.at(jeta).at(jphi) += comp_E;
      m_ihcal_tower_eta.at(jeta) = comp_eta_corr;
    }
    if ( src == Jet::SRC::HCALOUT_TOWERINFO )
    {
      if ( is_bad || comp_E <= 0.0 )
      {
        m_ohcal_mask.at(jeta).at(jphi) = true;
      } 
      m_ohcal_energy.at(jeta).at(jphi) += comp_E;
      m_ohcal_tower_eta.at(jeta) = comp_eta_corr;
    } 
    if ( src == Jet::SRC::CEMC_TOWERINFO  || src == Jet::SRC::CEMC_TOWERINFO_RETOWER )
    {
      if ( is_bad || comp_E <= 0.0 )
      {
        m_emcal_mask.at(jeta).at(jphi) = true;
      }
      m_emcal_energy.at(jeta).at(jphi) += comp_E;
      m_emcal_tower_eta.at(jeta) = comp_eta_corr;
    }
  }

  if (Verbosity() > 2)
  {
    std::cout << "DetermineTowerBackgroundv1::fill_energy_vectors - finished filling energy vectors for src = " << static_cast<int>(src) << std::endl;
    
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::get_psi2(PHCompositeNode *topNode)
{
  m_psi2 = 0.0;

  if ( m_psi2_mode == 0 )
  {
    // no flow, psi2 = 0
    m_psi2 = 0.0;
  }
  else if ( m_psi2_mode == 1 )
  {
    // calo psi2 extraction
    double calo_cosine_sum = 0.0;
    double calo_sine_sum   = 0.0;
    
    for ( int iphi = 0; iphi < m_num_phi_ihcal; iphi++ )
    {
      double en_emcal = 0.0;
      double en_ihcal = 0.0;
      double en_ohcal = 0.0;
      int n_emcal_towers = 0;
      int n_ihcal_towers = 0;
      int n_ohcal_towers = 0;
      // check the flow mask in this case 
      for ( int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
      {
        if ( !m_emcal_flow_mask[ieta][iphi] )
        {
          double w = 1.0;
          if ( m_renormalize_eta_strip )
          {
            w = m_ue_density.at(0).at(ieta);
          }
          if ( w == 0 )
          { 
            // skip bad energies
            continue;
          }
          en_emcal += m_emcal_energy[ieta][iphi] / w;
          n_emcal_towers++;
        }
        if ( !m_ihcal_flow_mask[ieta][iphi] )
        {
          double w = 1.0;
          if ( m_renormalize_eta_strip )
          {
            w = m_ue_density.at(1).at(ieta);
          }
          if ( w == 0 )
          { 
            // skip bad energies
            continue;
          }
          en_ihcal += m_ihcal_energy[ieta][iphi] / w;
          n_ihcal_towers++;
        }
        if ( !m_ohcal_flow_mask[ieta][iphi] )
        {
          double w = 1.0;
          if ( m_renormalize_eta_strip )
          {
            w = m_ue_density.at(2).at(ieta);
          }
          if ( w == 0 )
          { 
            // skip bad energies
            continue;
          }
          en_ohcal += m_ohcal_energy[ieta][iphi] / w;
          n_ohcal_towers++;
        }
      }

      if ( n_emcal_towers > 0 )
      {
        en_emcal /= n_emcal_towers;
      }
      if ( n_ihcal_towers > 0 )
      {
        en_ihcal /= n_ihcal_towers;
      }
      if ( n_ohcal_towers > 0 )
      {
        en_ohcal /= n_ohcal_towers;
      }

      double en = en_emcal + en_ihcal + en_ohcal;

      double phi = m_ihcal_geom -> get_phicenter( iphi );
     
      calo_cosine_sum += en * cos( 2.0 * phi );
      calo_sine_sum   += en * sin( 2.0 * phi );
    }

    m_psi2 = 0.5 * std::atan2( calo_sine_sum, calo_cosine_sum );
    
    if ( Verbosity() > 0 )
    {
      std::cout << "DetermineTowerBackgroundv1::GetPsi: flow extracted from tower map, setting Psi2 = " << m_psi2 << " ( " << m_psi2 / M_PI << " * pi ) " << std::endl;
    }
  }
  else if ( m_psi2_mode == 2 )
  { 
    // truth information extraction
    auto * eventhead = findNode::getClass<EventHeader>( topNode, "EventHeader" );
    if ( !eventhead ) 
    {
      std::cout << PHWHERE << " Input node EventHeader not found on node tree " << std::endl;
      exit(1);
    }

    m_psi2 = eventhead -> get_FlowPsiN(2);
    if ( Verbosity() > 0 )
    {
      std::cout << "DetermineTowerBackgroundv1::GetPsi: flow extracted from EventHeader, setting Psi2 = " << m_psi2 << " ( " << m_psi2 / M_PI << " * pi ) " << std::endl;
    }

  }
  else if ( m_psi2_mode == 3 )
  { 
    // sEPD event plane extraction
    auto * epmap = findNode::getClass<EventplaneinfoMap>(topNode, "EventplaneinfoMap");
    if (!epmap)
    {
      std::cout << PHWHERE << " Input node EventplaneinfoMap not found on node tree " << std::endl;
      exit(-1);
    }
    if ( !epmap->empty() )
    {
      auto *psin_shifted = epmap->get(EventplaneinfoMap::sEPDNS);
      m_psi2 = psin_shifted->get_shifted_psi(2);
    }
    if (Verbosity() > 0)
    {
      std::cout << "DetermineTowerBackgroundv1::process_event: flow extracted from sEPD, setting Psi2 = " << m_psi2 << " ( " << m_psi2 / M_PI << " * pi ) " << std::endl;
    }

  }
  else
  {
    // this should never happen since we check the validity of m_psi2_mode in the Init function, but just in case
    std::cout << "DetermineTowerBackgroundv1::GetPsi - invalid psi2_mode = " << m_psi2_mode << ", exiting" << std::endl;
    exit(1);
  }
  
  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::get_v2(PHCompositeNode *topNode)
{

  // get v2
  m_v2 = 0.0; // default to 0

  if ( m_flow_mode == 0 )
  {
    // no flow, v2 = 0
    m_v2 = 0.0;
  }
  else if ( m_flow_mode == 1)
  {
    if (Verbosity() > 1)
    {
      std::cout << "DetermineTowerBackground::Getv2: flow enabled, calculating flow..." << std::endl;
    }

    double v2_cosine_sum = 0.0;
    double weight_sum   = 0.0; 
    for ( int iphi = 0; iphi < m_num_phi_ihcal; iphi++ )
    {
      double en_emcal = 0.0;
      double en_ihcal = 0.0;
      double en_ohcal = 0.0;
      int n_emcal_towers = 0;
      int n_ihcal_towers = 0;
      int n_ohcal_towers = 0;
      // check the flow mask in this case 
      for ( int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
      {
        if ( !m_emcal_flow_mask[ieta][iphi] )
        {
          double w = 1.0;
          if ( m_renormalize_eta_strip )
          {
            w = m_ue_density.at(0).at(ieta);
          }
          if ( w == 0 )
          { 
            // skip bad energies
            continue;
          }
          en_emcal += m_emcal_energy[ieta][iphi] / w;
          n_emcal_towers++;
        }
        if ( !m_ihcal_flow_mask[ieta][iphi] )
        {
          double w = 1.0;
          if ( m_renormalize_eta_strip )
          {
            w = m_ue_density.at(1).at(ieta);
          }
          if ( w == 0 )
          { 
            // skip bad energies
            continue;
          }
          en_ihcal += m_ihcal_energy[ieta][iphi] / w;
          n_ihcal_towers++;
        }
        if ( !m_ohcal_flow_mask[ieta][iphi] )
        {
          double w = 1.0;
          if ( m_renormalize_eta_strip )
          {
            w = m_ue_density.at(2).at(ieta);
          }
          if ( w == 0 )
          { 
            // skip bad energies
            continue;
          }
          en_ohcal += m_ohcal_energy[ieta][iphi] / w;
          n_ohcal_towers++;
        }
      }

      if ( n_emcal_towers > 0 )
      {
        en_emcal /= n_emcal_towers;
      }
      if ( n_ihcal_towers > 0 )
      {
        en_ihcal /= n_ihcal_towers;
      }
      if ( n_ohcal_towers > 0 )
      {
        en_ohcal /= n_ohcal_towers;
      }

      double en = en_emcal + en_ihcal + en_ohcal;

      double phi = m_ihcal_geom -> get_phicenter( iphi );
     
      v2_cosine_sum += en * cos( 2.0 * (phi - m_psi2) );
      weight_sum += en;
    }
   
    if ( weight_sum != 0.0 )
    {
      m_v2 = v2_cosine_sum / weight_sum;
    }

    if ( Verbosity() > 0 )    
    {
      std::cout << "DetermineTowerBackgroundv1::Getv2: flow calculated from tower map with event plane correction, setting v2 = " << m_v2 << std::endl;
    }

  }  // if do flow
  else if ( m_flow_mode == 2 )
  {
    auto * centinfo = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");
    if (!centinfo)
    {
      std::cout << "DetermineTowerBackground::process_event: FATAL, CentralityInfo does not exist, cannot extract centrality with do_flow = " << m_flow_mode << std::endl;
      exit(-1);
    }

    int centrality_bin = centinfo->get_centrality_bin(CentralityInfo::PROP::mbd_NS);  
    if (centrality_bin > 0 && centrality_bin < 95) 
    {
	    m_v2 = m_cent_avg_v2[centrality_bin];
	  }
    
    if ( Verbosity() > 0 )
    {
      std::cout << "DetermineTowerBackgroundv1::Getv2: flow extracted from centrality with event plane correction, setting v2 = " << m_v2 << std::endl;
    }
  
  }
  else 
  {
    std::cout << "DetermineTowerBackgroundv1::Getv2 - invalid flow_mode = " << m_flow_mode << ", exiting" << std::endl;
    exit(1);
  }

  if ( Verbosity() > 1 )
  {
    std::cout << "DetermineTowerBackgroundv1::Getv2 - finished calculating v2, v2 = " << m_v2 << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::init_event(PHCompositeNode *topNode)
{
  if ( first )
  {
    if (Verbosity() > 0)
    {
      std::cout << "DetermineTowerBackgroundv1::init_event - first event, initializing energy vectors and binning" << std::endl;
    }

    auto * rtgc_ihcal = findNode::getClass<RawTowerGeomContainer>(topNode, m_ihcal_geom_node.c_str());
    auto * rtgc_ohcal = findNode::getClass<RawTowerGeomContainer>(topNode, m_ohcal_geom_node.c_str());
    auto * rtgc_cemc  = findNode::getClass<RawTowerGeomContainer>(topNode, m_cemc_geom_node.c_str());

    m_num_eta_ihcal = rtgc_ihcal -> get_etabins();
    m_num_phi_ihcal = rtgc_ihcal -> get_phibins();


    const auto dummy_emcal_key = RawTowerDefs::encode_towerid( RawTowerDefs::CalorimeterId::CEMC, 0,0 );
    const auto dummy_ihcal_key = RawTowerDefs::encode_towerid( RawTowerDefs::CalorimeterId::HCALIN, 0,0 );
    const auto dummy_ohcal_key = RawTowerDefs::encode_towerid( RawTowerDefs::CalorimeterId::HCALOUT, 0,0 );

    auto * emcal_dummy_geom = rtgc_cemc -> get_tower_geometry( dummy_emcal_key );
    assert( emcal_dummy_geom );

    auto * ihcal_dummy_geom = rtgc_ihcal -> get_tower_geometry( dummy_ihcal_key );
    assert( ihcal_dummy_geom );

    auto * ohcal_dummy_geom = rtgc_ohcal -> get_tower_geometry( dummy_ohcal_key );
    assert( ohcal_dummy_geom );

    m_ihcal_r = ihcal_dummy_geom -> get_center_radius();
    m_emcal_r = emcal_dummy_geom -> get_center_radius();
    m_ohcal_r = ohcal_dummy_geom -> get_center_radius();
    
   
    m_emcal_energy.resize(m_num_eta_ihcal, std::vector<float>(m_num_phi_ihcal, 0));
    m_ihcal_energy.resize(m_num_eta_ihcal, std::vector<float>(m_num_phi_ihcal, 0));
    m_ohcal_energy.resize(m_num_eta_ihcal, std::vector<float>(m_num_phi_ihcal, 0));

    m_emcal_mask.resize(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
    m_ihcal_mask.resize(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
    m_ohcal_mask.resize(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));

    m_emcal_flow_mask.resize(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
    m_ihcal_flow_mask.resize(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
    m_ohcal_flow_mask.resize(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));

    m_emcal_tower_eta.resize(m_num_eta_ihcal, 0);
    m_ihcal_tower_eta.resize(m_num_eta_ihcal, 0);
    m_ohcal_tower_eta.resize(m_num_eta_ihcal, 0);

    m_ue_density.resize(3, std::vector<float>(m_num_eta_ihcal, 0));

    first = false;
  }

  m_ue_density.assign(3, std::vector<float>(m_num_eta_ihcal, 0));

  m_emcal_energy.assign(m_num_eta_ihcal, std::vector<float>(m_num_phi_ihcal, 0));
  m_ihcal_energy.assign(m_num_eta_ihcal, std::vector<float>(m_num_phi_ihcal, 0));
  m_ohcal_energy.assign(m_num_eta_ihcal, std::vector<float>(m_num_phi_ihcal, 0));

  m_emcal_mask.assign(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
  m_ihcal_mask.assign(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
  m_ohcal_mask.assign(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));

  m_emcal_flow_mask.assign(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
  m_ihcal_flow_mask.assign(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
  m_ohcal_flow_mask.assign(m_num_eta_ihcal, std::vector<bool>(m_num_phi_ihcal, false));
  
  m_emcal_tower_eta.assign(m_num_eta_ihcal, 0);
  m_ihcal_tower_eta.assign(m_num_eta_ihcal, 0);
  m_ohcal_tower_eta.assign(m_num_eta_ihcal, 0);

  m_is_flow_failure = false;
  m_psi2 = 0.0;
  m_v2 = 0.0;
  m_vtxz = 0.0;

  m_towerinfos = nullptr; 
  m_towergeom  = nullptr;
  m_caloid = RawTowerDefs::CalorimeterId::NONE;

  get_zvrtx(topNode);

  // resolve the (zvertex,mbdQ) calibration bin once per event -- ieta-independent
  m_calib_izbin = -1;
  m_calib_imbd = -1;
  if ( m_use_etaCalib && m_etaCalib_loaded )
  {
    grab_mbdQ( topNode );
    m_calib_izbin = find_bin( m_vtxz, m_calib_zvtx_edges );
    m_calib_imbd = find_bin( m_mbdQ, m_calib_mbdQ_edges );
    if (Verbosity() > 1)
    {
      std::cout << "DetermineTowerBackgroundv1::init_event - eta-shape calibration bin: zvtx=" << m_vtxz
                << " -> izbin=" << m_calib_izbin << ", mbdQ=" << m_mbdQ << " -> imbd=" << m_calib_imbd << std::endl;
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::process_event(PHCompositeNode *topNode)
{
  if ( Verbosity() > 1 )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event - starting process_event" << std::endl;
  }
 
  init_event(topNode);
  
  // target geometry
  m_ihcal_geom = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);

  auto * ktjets = findNode::getClass<JetContainer>(topNode, m_seed_jet_name.c_str() );
  if ( !ktjets )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event - cannot find " << m_seed_jet_name << ", exiting" << std::endl;
    exit(1);
  }

  // get indices for jet properties
  m_idx_seedD    = ktjets -> property_index(Jet::PROPERTY::prop_SeedD);
  m_idx_seed_itr = ktjets -> property_index(Jet::PROPERTY::prop_SeedItr);

  // if m_n_omit_seeds < 0 then default to accepting seeds above a given threshold
  // threshold could be D, Dmax, pT (seed = 0), or pT (seed = 1)
  std::vector< std::pair< size_t , double > > seed_val_pairs {};

  TowerInfoContainer * ihcal_towerinfos = LoadTowerInfoContainer(topNode, m_ihcal_towerinfo_node);
  TowerInfoContainer * ohcal_towerinfos = LoadTowerInfoContainer(topNode, m_ohcal_towerinfo_node);
  TowerInfoContainer * cemc_towerinfos  = LoadTowerInfoContainer(topNode, m_cemc_towerinfo_node);
  TowerInfoContainer * cemc_retowerinfos  = LoadTowerInfoContainer(topNode, m_cemc_retowerinfo_node);

  RawTowerGeomContainer * ihcal_towergeom = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
  RawTowerGeomContainer * ohcal_towergeom = LoadTowerGeomContainer(topNode, m_ohcal_geom_node);
  RawTowerGeomContainer * cemc_towergeom  = LoadTowerGeomContainer(topNode, m_cemc_geom_node);

  for ( size_t i = 0; i < ktjets -> size(); i++ )
  {

    auto this_jet = ktjets -> get_jet(i);
    if ( !this_jet )
    {
      continue;
    }

    this_jet -> set_property( m_idx_seed_itr, 0);
    this_jet -> set_property( m_idx_seedD, 0);

    double seed_pt = 0.0;
    // auto this_pt  = this_jet -> get_pt();
    double fj_px = 0, fj_py = 0, fj_pz = 0, fj_e = 0;
    
    for ( const auto & comp : this_jet -> get_comp_vec() )
    {

      double tower_r = 0.0;
      m_towerinfos = nullptr;
      m_towergeom = nullptr;
      m_caloid = RawTowerDefs::CalorimeterId::NONE;
      if ( comp.first == Jet::SRC::HCALIN_TOWERINFO )
      {
        // m_towerinfos = LoadTowerInfoContainer(topNode, m_ihcal_towerinfo_node);
        // m_towergeom  = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
        m_towerinfos = ihcal_towerinfos;
        m_towergeom  = ihcal_towergeom;
        m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
        tower_r     = m_ihcal_r;
      }
      if ( comp.first == Jet::SRC::HCALOUT_TOWERINFO )
      {
        // m_towerinfos  = LoadTowerInfoContainer(topNode, m_ohcal_towerinfo_node);
        // m_towergeom   = LoadTowerGeomContainer(topNode, m_ohcal_geom_node);
        m_towerinfos  = ohcal_towerinfos;
        m_towergeom   = ohcal_towergeom;
        m_caloid      = RawTowerDefs::CalorimeterId::HCALOUT;
        tower_r       = m_ohcal_r;
      }
      if ( comp.first == Jet::SRC::CEMC_TOWERINFO_RETOWER  )
      {
        m_towerinfos = cemc_retowerinfos;
        m_towergeom  = ihcal_towergeom;
        // m_towerinfos = LoadTowerInfoContainer(topNode, m_cemc_retowerinfo_node);
        // m_towergeom  = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
        m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
        tower_r      = m_emcal_r;
      }
      if ( comp.first == Jet::SRC::CEMC_TOWERINFO  )
      {
        // m_towerinfos = LoadTowerInfoContainer(topNode, m_cemc_towerinfo_node);
        // m_towergeom  = LoadTowerGeomContainer(topNode, m_cemc_geom_node);
        m_towerinfos = cemc_towerinfos;
        m_towergeom  = cemc_towergeom;
        m_caloid     = RawTowerDefs::CalorimeterId::CEMC;
        tower_r      = m_emcal_r;
      }

      auto * ti = m_towerinfos -> get_tower_at_channel( comp.second );
      assert(ti);
      if ( !ti -> get_isGood() )
      {
        continue;
      }

      auto tkey       = m_towerinfos -> encode_key( comp.second );
      int comp_ieta   = m_towerinfos -> getTowerEtaBin( tkey );
      int comp_iphi   = m_towerinfos -> getTowerPhiBin( tkey );
      const auto key  = RawTowerDefs::encode_towerid( m_caloid, comp_ieta, comp_iphi );
      
      auto * tg       = m_towergeom -> get_tower_geometry( key );
      assert(tg);

      double tower_z0   = sinh( tg -> get_eta() ) * tower_r;
      double comp_z     = tower_z0 - m_vtxz;
      double comp_eta   =  asinh( comp_z / tower_r ); 
      double comp_phi   = atan2( tg -> get_center_y(), tg -> get_center_x() );
      double comp_eT    = ti -> get_energy() / cosh( comp_eta );
      
      if ( Verbosity() > 4 )
      {
        std::cout << "DetermineTowerBackgroundv1::process_event: --> --> constituent in layer " << comp.first << " at ieta / iphi = " << comp_ieta << " / " << comp_iphi << ", filling map with key = " << key << " and ET = " << comp_eT << std::endl;
      }

      double comp_e = ti -> get_energy();
      double comp_px = comp_eT * std::cos( comp_phi );
      double comp_py = comp_eT * std::sin( comp_phi );
      double comp_pz = comp_eT * std::sinh( comp_eta );
      if ( comp_e < 0 )
      {  
        // make energy = +1 MeV for purposes of clustering
        const double e_ratio = 0.001 / comp_e;
        comp_e*= e_ratio;
        comp_px*= e_ratio;
        comp_py*= e_ratio;
        comp_pz*= e_ratio;
      }
      
      fj_px += comp_px;
      fj_py += comp_py;
      fj_pz += comp_pz;
      fj_e  += comp_e;
    }

    auto * fj_jet = new Jetv2();
    fj_jet -> set_px( fj_px );
    fj_jet -> set_py( fj_py );
    fj_jet -> set_pz( fj_pz );
    fj_jet -> set_e( fj_e );

    seed_pt = fj_jet -> get_pt();

    this_jet -> set_property( m_idx_seedD, seed_pt );
   
    if ( Verbosity() > 2 )
    {
      std::cout << "DetermineTowerBackgroundv1::process_event: --> jet has value = " << seed_pt << std::endl;
    }

    seed_val_pairs.push_back( std::make_pair(i, seed_pt) );
  
  }

  // accepted seeds
  std::vector<size_t> accepted_seed_indices {};
  
  std::sort( seed_val_pairs.begin(), seed_val_pairs.end(), 
    []( const std::pair<size_t, double> & a, const std::pair<size_t, double> & b ) 
    { 
      return a.second > b.second; 
    } 
  );

  for ( size_t i = 0; i < (size_t)m_n_omit_seeds; i++ )
  {
    if ( i >= seed_val_pairs.size() )
    {
      continue;
    }
    accepted_seed_indices.push_back( seed_val_pairs.at(i).first );
  }

  // reloop back over accepted seeds to update masks
  int n_accepted_seeds = 0;
  for ( const auto & i : accepted_seed_indices )
  {
    auto this_jet = ktjets -> get_jet( i );
    assert(this_jet);

    // double val = 0; 
    // for ( const auto & pair : seed_val_pairs )
    // {
    //   if ( pair.first == i )
    //   {
    //     val = pair.second;
    //     break;
    //   }
    // }
    n_accepted_seeds++;
    
    this_jet -> set_property( m_idx_seed_itr, 1.0 );
    if ( Verbosity() > 1 )
    {
      std::cout << "DetermineTowerBackgroundv1::process_event: --> accepted seed jet with pt / eta / phi = " << this_jet -> get_pt() << " / " << this_jet -> get_eta() << " / " << this_jet -> get_phi() << " and value = " << i << "( nAcc/nOmitted = " << n_accepted_seeds << " / " << m_n_omit_seeds << " )" << std::endl;
    }

    // this means that DR exclusion is disabled, 
    // in this case we only want to mark the towers that are constituents of the seed jets as masked, and not any additional towers within a given DR
    if ( Verbosity() > 2 )
    {
      std::cout << "DetermineTowerBackgroundv1::process_event: --> DR exclusion disabled, only marking towers that are direct constituents of seed jets as masked" << std::endl;
    }
      // loop over constituents of this jet and mark them as masked
    for ( const auto & comp : this_jet -> get_comp_vec() )
    {

      if ( comp.first == Jet::SRC::HCALIN_TOWERINFO )
      {
        // m_towerinfos = LoadTowerInfoContainer(topNode, m_ihcal_towerinfo_node);
        // m_towergeom  = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
        m_towerinfos = ihcal_towerinfos;
        m_towergeom  = ihcal_towergeom;
        m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
      }
      if ( comp.first == Jet::SRC::HCALOUT_TOWERINFO )
      {
        // m_towerinfos  = LoadTowerInfoContainer(topNode, m_ohcal_towerinfo_node);
        // m_towergeom   = LoadTowerGeomContainer(topNode, m_ohcal_geom_node);
        m_towerinfos  = ohcal_towerinfos;
        m_towergeom   = ohcal_towergeom;
        m_caloid      = RawTowerDefs::CalorimeterId::HCALOUT;
      }
      if ( comp.first == Jet::SRC::CEMC_TOWERINFO_RETOWER  )
      {
        // m_towerinfos = LoadTowerInfoContainer(topNode, m_cemc_retowerinfo_node);
        // m_towergeom  = LoadTowerGeomContainer(topNode, m_ihcal_geom_node);
        m_towerinfos = cemc_retowerinfos;
        m_towergeom  = ihcal_towergeom;
        m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
      }
      if ( comp.first == Jet::SRC::CEMC_TOWERINFO  )
      {
        // m_towerinfos = LoadTowerInfoContainer(topNode, m_cemc_towerinfo_node);
        // m_towergeom  = LoadTowerGeomContainer(topNode, m_cemc_geom_node);
        m_towerinfos = cemc_towerinfos;
        m_towergeom  = cemc_towergeom;
        m_caloid     = RawTowerDefs::CalorimeterId::CEMC;
      }
    

      auto * ti = m_towerinfos -> get_tower_at_channel( comp.second );
      assert(ti);
      
      auto tkey       = m_towerinfos -> encode_key( comp.second );
      int comp_ieta   = m_towerinfos -> getTowerEtaBin( tkey );
      int comp_iphi   = m_towerinfos -> getTowerPhiBin( tkey );
      const auto key  = RawTowerDefs::encode_towerid( m_caloid, comp_ieta, comp_iphi );
      auto * tg       = m_towergeom -> get_tower_geometry( key );
      assert(tg);

      // no need to worry about geom correction since we are in tower geom 
      int jeta = m_ihcal_geom -> get_etabin( tg -> get_eta() );
      int jphi = m_ihcal_geom -> get_phibin( atan2( tg -> get_center_y(), tg -> get_center_x() ) );
      
      if ( comp.first == Jet::SRC::HCALIN_TOWERINFO )
      {
        m_ihcal_mask[jeta][jphi] = true;
      }
      if ( comp.first == Jet::SRC::HCALOUT_TOWERINFO )
      {
        m_ohcal_mask[jeta][jphi] = true;
      }
      if ( comp.first == Jet::SRC::CEMC_TOWERINFO_RETOWER || comp.first == Jet::SRC::CEMC_TOWERINFO )
      {
        m_emcal_mask[jeta][jphi] = true;
      }
      if ( Verbosity() > 4 )
      {
        std::cout << "DetermineTowerBackgroundv1::process_event: --> --> marking tower in layer " << comp.first << " at ieta / iphi = " << comp_ieta << " / " << comp_iphi << " ( jeta / jphi = " << jeta << " / " << jphi << " ) as masked since it is a constituent of an accepted seed jet" << std::endl;
      }
    
    }


  } // now seeds are excluded

  
  // fill tower vectors for each jet src
  // also set non-flow mask
  // if !do_reweight then eta strips with bad towers are fully masked
  // keep track of which eta strips need to be fully masked in this case so that we can skip them in the flow later
  std::set<int> eta_strips_to_be_fully_masked{};
  for ( const auto & src : m_jetsrcs )
  {
    m_towerinfos = nullptr;
    m_towergeom = nullptr;
    m_caloid = RawTowerDefs::CalorimeterId::NONE;
    double tower_r = 0.0;
    if ( src == Jet::SRC::HCALIN_TOWERINFO )
    {
      m_towerinfos = ihcal_towerinfos;
      m_towergeom  = ihcal_towergeom;
      m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
      tower_r      = m_ihcal_r;
    }
    else if ( src == Jet::SRC::HCALOUT_TOWERINFO )
    {
      m_towerinfos  = ohcal_towerinfos;
      m_towergeom   = ohcal_towergeom;
      m_caloid      = RawTowerDefs::CalorimeterId::HCALOUT;
      tower_r       = m_ohcal_r;
    }
    else if ( src == Jet::SRC::CEMC_TOWERINFO_RETOWER  )
    {
      m_towerinfos = cemc_retowerinfos;
      m_towergeom  = ihcal_towergeom;
      m_caloid     = RawTowerDefs::CalorimeterId::HCALIN;
      tower_r      = m_emcal_r;
    }
    else if ( src == Jet::SRC::CEMC_TOWERINFO  )
    {
      m_towerinfos = cemc_towerinfos;
      m_towergeom  = cemc_towergeom;
      m_caloid     = RawTowerDefs::CalorimeterId::CEMC;
      tower_r      = m_emcal_r;
    }
    
    int ntowers = m_towerinfos -> size();
    for ( int ich = 0; ich < ntowers; ich++ )
    {
      auto * ti = m_towerinfos -> get_tower_at_channel(ich);
      assert(ti);

      const bool is_bad = !ti -> get_isGood();

      auto tkey             = m_towerinfos -> encode_key( ich );
      int comp_ieta         = m_towerinfos -> getTowerEtaBin( tkey );
      int comp_iphi         = m_towerinfos -> getTowerPhiBin( tkey );
      const auto key        = RawTowerDefs::encode_towerid( m_caloid, comp_ieta, comp_iphi );
      
      auto * tg             = m_towergeom -> get_tower_geometry( key );
      assert(tg);
    
      double comp_phi   = std::atan2( tg -> get_center_y(), tg -> get_center_x() );
      double comp_eta   = tg -> get_eta();
      double comp_E     = ti -> get_energy();

      const int jeta = m_ihcal_geom -> get_etabin( comp_eta );
      const int jphi = m_ihcal_geom -> get_phibin( comp_phi );

      // vertex-corrected eta, via the arithmetic shared with SubtractTowersRhov1
      const float comp_eta_corr = RhoUEProfile::corrected_eta( comp_eta, static_cast<float>( tower_r ), m_vtxz );
      
      bool mask_tower = false;
      if ( is_bad )
      {
        mask_tower = true;
      }

      if ( mask_tower )
      {
        eta_strips_to_be_fully_masked.insert(jeta);
      }
      if ( src == Jet::SRC::HCALIN_TOWERINFO )
      {
        m_ihcal_mask.at(jeta).at(jphi) = mask_tower;
        m_ihcal_energy.at(jeta).at(jphi) += comp_E;
        m_ihcal_flow_mask.at(jeta).at(jphi) = mask_tower;
        m_ihcal_tower_eta.at(jeta) = comp_eta_corr;
      }
      if ( src == Jet::SRC::HCALOUT_TOWERINFO )
      {
        m_ohcal_mask.at(jeta).at(jphi) = mask_tower;
        m_ohcal_energy.at(jeta).at(jphi) += comp_E;
        m_ohcal_flow_mask.at(jeta).at(jphi) = mask_tower;
        m_ohcal_tower_eta.at(jeta) = comp_eta_corr;
      }
      if ( src == Jet::SRC::CEMC_TOWERINFO  || src == Jet::SRC::CEMC_TOWERINFO_RETOWER )
      {
        m_emcal_mask.at(jeta).at(jphi) = mask_tower;
        m_emcal_energy.at(jeta).at(jphi) += comp_E;
        m_emcal_flow_mask.at(jeta).at(jphi) = mask_tower;
        m_emcal_tower_eta.at(jeta) = comp_eta_corr;
      }
    } // end of tower loop

  } // end of src loop
  
  // if do_reweight is not on then we also mark all the eta strips that have
  /// a single bad tower as fully masked 
  if ( !m_do_reweight )
  {
    for ( const auto & ieta : eta_strips_to_be_fully_masked )
    {
      // this only applies to the flow mask
      for ( int iphi = 0; iphi < m_num_phi_ihcal; iphi++ )
      {
        m_ihcal_flow_mask.at(ieta).at(iphi) = true;
        m_emcal_flow_mask.at(ieta).at(iphi) = true;
        m_ohcal_flow_mask.at(ieta).at(iphi) = true;
      }
      if ( Verbosity() > 2 )
      {
        std::cout << "DetermineTowerBackgroundv1::process_event: --> marking full eta strip at ieta = " << ieta << " as masked since it contains at least one bad tower and do_reweight is false" << std::endl;
      }
    }
  }
  // At this point the seed masks are fully set
  // bad mask: all bad towers + all seed exclusion towers 
  // flow mask if exclude full eta && do_reweight : all eta strips with seeds + all bad towers
  // flow mask if exclude full eta && !do_reweight : all eta strips with seeds + all eta strips with bad towers
  // flow mask if !exclude full eta && do_reweight : same as bad mask
  // flow mask if !exclude full eta && !do_reweight : all towers in eta strips with bad towers + all seed exclusion towers

  // set energy density averages
  std::vector<int> n_emcal_towers_eta(m_num_eta_ihcal, 0);
  std::vector<int> n_ihcal_towers_eta(m_num_eta_ihcal, 0);
  std::vector<int> n_ohcal_towers_eta(m_num_eta_ihcal, 0);
  for (int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
  {
    float avg_emcal_energy = 0.0;
    float avg_ihcal_energy = 0.0;
    float avg_ohcal_energy = 0.0;
    int n_emcal_towers = 0;
    int n_ihcal_towers = 0;
    int n_ohcal_towers = 0;
    for ( int iphi = 0; iphi < m_num_phi_ihcal; iphi++ )
    {
      if ( !m_emcal_mask[ieta][iphi] )
      {
        avg_emcal_energy += m_emcal_energy[ieta][iphi];
        n_emcal_towers++;
      }
      if ( !m_ihcal_mask[ieta][iphi] )
      {
        avg_ihcal_energy += m_ihcal_energy[ieta][iphi];
        n_ihcal_towers++;
      }
      if ( !m_ohcal_mask[ieta][iphi] )
      {
        avg_ohcal_energy += m_ohcal_energy[ieta][iphi];
        n_ohcal_towers++;
      }
    }
    if ( n_emcal_towers > 0 )
    {
      avg_emcal_energy /= n_emcal_towers;
    }
    if ( n_ihcal_towers > 0 )
    {
      avg_ihcal_energy /= n_ihcal_towers;
    }
    if ( n_ohcal_towers > 0 )
    {
      avg_ohcal_energy /= n_ohcal_towers;
    }

    if ( Verbosity() > 2 )
    {
      std::cout << "DetermineTowerBackgroundv1::process_event: for eta bin " << ieta << ", avg energy in emcal / ihcal / ohcal is " << avg_emcal_energy << " / " << avg_ihcal_energy << " / " << avg_ohcal_energy << " calculated from " << n_emcal_towers << " / " << n_ihcal_towers << " / " << n_ohcal_towers << " towers" << std::endl;
    }

    m_ue_density.at(0).at(ieta) = avg_emcal_energy;
    m_ue_density.at(1).at(ieta) = avg_ihcal_energy;
    m_ue_density.at(2).at(ieta) = avg_ohcal_energy;

    n_emcal_towers_eta.at(ieta) = n_emcal_towers;
    n_ihcal_towers_eta.at(ieta) = n_ihcal_towers;
    n_ohcal_towers_eta.at(ieta) = n_ohcal_towers;
  }

  // average the per-eta-strip averages into a single detector-wide average, used below to
  // normalize the eta-dependent shape of the UE relative to rho. An eta strip is included
  // here whenever it had at least one unmasked tower, regardless of whether its average energy
  // came out positive or negative (calibrated, pedestal-subtracted tower energies routinely
  // fluctuate slightly negative in low-occupancy events, so filtering on sign discarded valid
  // strips and could zero out the denominator entirely, producing +/-inf below).
  float avg_avg_emcal_energy = 0.0;
  float avg_avg_ihcal_energy = 0.0;
  float avg_avg_ohcal_energy = 0.0;
  int n_eta_emcal = 0, n_eta_ihcal = 0, n_eta_ohcal = 0;
  for (int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
  {
    if ( n_emcal_towers_eta.at(ieta) > 0 )
    {
      avg_avg_emcal_energy += m_ue_density.at(0).at(ieta);
      n_eta_emcal++;
    }
    if ( n_ihcal_towers_eta.at(ieta) > 0 )
    {
      avg_avg_ihcal_energy += m_ue_density.at(1).at(ieta);
      n_eta_ihcal++;
    }
    if ( n_ohcal_towers_eta.at(ieta) > 0 )
    {
      avg_avg_ohcal_energy += m_ue_density.at(2).at(ieta);
      n_eta_ohcal++;
    }
  }

  if ( n_eta_emcal > 0 )
  {
    avg_avg_emcal_energy /= n_eta_emcal;
  }
  if ( n_eta_ihcal > 0 )
  {
    avg_avg_ihcal_energy /= n_eta_ihcal;
  }
  if ( n_eta_ohcal > 0 )
  {
    avg_avg_ohcal_energy /= n_eta_ohcal;
  }

  // Do flow modulation 
  // Get psi2
  get_psi2(topNode);
  // check psi2 has physical bounds
  if ( !std::isfinite(m_psi2) || std::abs(m_psi2) > M_PI/2.0 )
  {
    if (Verbosity() > 0)
    {
      std::cout << "DetermineTowerBackgroundv1::GetPsi - WARNING Psi2 is non-finite (NaN or Inf), setting Psi2 = 0." << std::endl;
    }
    m_is_flow_failure = true;
    m_psi2 = 0.0;
    m_v2 = 0.0;
  }
  // Get v2
  if ( !m_is_flow_failure )
  {
    // only attempt if we have a valid psi2 otherwiseits a waste of time
    get_v2(topNode);
  }
  // check v2 has physical bounds
  if ( !std::isfinite(m_v2) || std::abs(m_v2) > 0.5 )
  {
    if (Verbosity() > 0)
    {
      std::cout << "DetermineTowerBackgroundv1::Getv2 - WARNING v2 is non-finite (NaN or Inf), setting v2 = 0 and flow failure flag to true." << std::endl;
    }
    m_is_flow_failure = true;
    m_v2 = 0.0;
    m_psi2 = 0.0;
  }
  // this is redundant but fuck it
  if ( m_is_flow_failure )
  {
    m_v2 = 0.0;
    m_psi2 = 0.0;
    if ( Verbosity() > 0 )
    {
      std::cout << "DetermineTowerBackgroundv1::process_event: flow failure detected, setting v2 to 0 and proceeding with background calculation without flow modulation" << std::endl;
    }
  }


  // get rho values
  double rho_emcal = 0.0, rho_ihcal = 0.0, rho_ohcal = 0.0;
  auto * tr_cemc = findNode::getClass<TowerRhov1>(topNode, m_cemc_rho_node);
  if ( !tr_cemc )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event: WARNING: cannot find " << m_cemc_rho_node << ", setting rho_emcal = 0" << std::endl;
    exit(-1);
  }
  else
  {
    rho_emcal = tr_cemc -> get_rho();
  }
  auto * tr_ihcal = findNode::getClass<TowerRhov1>(topNode, m_ihcal_rho_node);
  if ( !tr_ihcal )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event: WARNING: cannot find " << m_ihcal_rho_node << ", setting rho_ihcal = 0" << std::endl;
    exit(-1);
  }
  else
  {
    rho_ihcal = tr_ihcal -> get_rho();
  }
  auto * tr_ohcal = findNode::getClass<TowerRhov1>(topNode, m_ohcal_rho_node);
  if ( !tr_ohcal )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event: WARNING: cannot find " << m_ohcal_rho_node << ", setting rho_ohcal = 0" << std::endl;
    exit(-1);
  }
  else
  {
    rho_ohcal = tr_ohcal -> get_rho();
  }

  // reset the UE density
  for (int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
  {
    double ue_emcal = m_ue_density.at(0).at(ieta);
    double ue_ihcal = m_ue_density.at(1).at(ieta);
    double ue_ohcal = m_ue_density.at(2).at(ieta);

    bool emcal_is_calib = false;
    bool ihcal_is_calib = false;
    bool ohcal_is_calib = false;
    double w_emcal = 1.0;
    double w_ihcal = 1.0;
    double w_ohcal = 1.0;
    if ( m_use_event_eta_weights )
    {
      // the same floats SubtractTowersRhov1 reads; w = 1 where none is stored
      w_emcal = tr_cemc -> get_eta_weight( ieta );
      w_ihcal = tr_ihcal -> get_eta_weight( ieta );
      w_ohcal = tr_ohcal -> get_eta_weight( ieta );
      emcal_is_calib = ihcal_is_calib = ohcal_is_calib = true;
    }
    else
    {
      w_emcal = get_etaWeight( 0, ieta, &emcal_is_calib );
      w_ihcal = get_etaWeight( 1, ieta, &ihcal_is_calib );
      w_ohcal = get_etaWeight( 2, ieta, &ohcal_is_calib );
    }

    // UE via the arithmetic shared with SubtractTowersRhov1 -- see RhoUEProfile.h
    double ue_emcal_rho = RhoUEProfile::ue( static_cast<float>( rho_emcal ), m_emcal_tower_eta.at(ieta), static_cast<float>( w_emcal ) );
    double ue_ihcal_rho = RhoUEProfile::ue( static_cast<float>( rho_ihcal ), m_ihcal_tower_eta.at(ieta), static_cast<float>( w_ihcal ) );
    double ue_ohcal_rho = RhoUEProfile::ue( static_cast<float>( rho_ohcal ), m_ohcal_tower_eta.at(ieta), static_cast<float>( w_ohcal ) );

    m_ue_density.at(0).at(ieta) = ue_emcal_rho;
    m_ue_density.at(1).at(ieta) = ue_ihcal_rho;
    m_ue_density.at(2).at(ieta) = ue_ohcal_rho;
    // Where no calibrated eta-shape weight was available, fall back to the shape
    // measured in this event (the per-strip average relative to the detector-wide
    // average). This is keyed off is_calibrated, NOT off w == 1.0: a calibration
    // that genuinely returns w = 1.0 for a bin is a calibrated answer and must be
    // used as-is, otherwise this silently diverges from SubtractTowersRhov1.
    // Guard against a zero (or vanishingly small) detector-wide average, which would
    // otherwise send the ratio to +/-inf; there we keep the flat rho*cosh(eta) profile.
    if ( !emcal_is_calib )
    {
      m_ue_density.at(0).at(ieta) = ( avg_avg_emcal_energy != 0.0 ) ? ue_emcal_rho * ( ue_emcal / avg_avg_emcal_energy ) : ue_emcal_rho;
    }
    if ( !ihcal_is_calib )
    {
      m_ue_density.at(1).at(ieta) = ( avg_avg_ihcal_energy != 0.0 ) ? ue_ihcal_rho * ( ue_ihcal / avg_avg_ihcal_energy ) : ue_ihcal_rho;
    }
    if ( !ohcal_is_calib )
    {
      m_ue_density.at(2).at(ieta) = ( avg_avg_ohcal_energy != 0.0 ) ? ue_ohcal_rho * ( ue_ohcal / avg_avg_ohcal_energy ) : ue_ohcal_rho;
    }
  }


  if ( Verbosity() > 0 )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event: done calculating background, EMCal UE density = [ ";
    for (int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
    {
      std::cout << m_ue_density.at(0).at(ieta) << " ";
    }
    std::cout << "],\n IHCAL UE density = [ ";
    for (int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
    {
      std::cout << m_ue_density.at(1).at(ieta) << " ";
    }
    std::cout << "],\n OHCAL UE density = [ ";
    for (int ieta = 0; ieta < m_num_eta_ihcal; ieta++ )
    {
      std::cout << m_ue_density.at(2).at(ieta) << " ";
    }
    std::cout << "]" << std::endl;
  }
  // thank god its over
  FillNode( topNode , m_background_node );

  if ( Verbosity() > 0 )
  {
    std::cout << "DetermineTowerBackgroundv1::process_event: filled TowerBackground node with background information" << std::endl;
  }


  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerBackgroundv1::CreateNode(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);

  // Looking for the DST node
  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << "DST Node missing, doing nothing." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // store the jet background stuff under a sub-node directory
  PHCompositeNode *bkgNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "JETBACKGROUND"));
  if (!bkgNode)
  {
    bkgNode = new PHCompositeNode("JETBACKGROUND");
    dstNode->addNode(bkgNode);
  }

  // create the TowerBackground node...
  TowerBackground *towerbackground = findNode::getClass<TowerBackground>(topNode, m_background_node);
  if (!towerbackground)
  {
    towerbackground = new TowerBackgroundv1();
    PHIODataNode<PHObject> *bkgDataNode = new PHIODataNode<PHObject>(towerbackground, m_background_node, "PHObject");
    bkgNode->addNode(bkgDataNode);
  }
  else
  {
    std::cout << PHWHERE << "::ERROR - " << m_background_node << " pre-exists, but should not" << std::endl;
    // exit(-1);
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void DetermineTowerBackgroundv1::FillNode(PHCompositeNode *topNode , const std::string & name)
{
  auto * towerbackground = findNode::getClass<TowerBackground>(topNode, name);
  if (!towerbackground)
  {
    std::cout << " ERROR -- can't find TowerBackground node after it should have been created" << std::endl;
    return;
  }

  towerbackground->set_UE(0, m_ue_density.at(0) );
  towerbackground->set_UE(1, m_ue_density.at(1) );
  towerbackground->set_UE(2, m_ue_density.at(2) );

  towerbackground->set_v2(m_v2);

  towerbackground->set_Psi2(m_psi2);

  towerbackground->set_nStripsUsedForFlow(m_nstrips);

  towerbackground->set_nTowersUsedForBkg(m_ntowers);

  towerbackground->set_flow_failure_flag(m_is_flow_failure);

  return;
}





