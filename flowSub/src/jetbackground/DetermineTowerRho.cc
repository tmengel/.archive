#include "DetermineTowerRho.h"

#include "TowerRhov1.h"

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>
#include <jetbase/JetContainerv1.h>
#include <jetbase/JetInput.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>  // for PHNode
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <calobase/TowerInfoDefs.h>

// fastjet includes
#include <fastjet/AreaDefinition.hh>
#include <fastjet/ClusterSequence.hh>
#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/GhostedAreaSpec.hh>  // for GhostedAreaSpec
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>
#include <fastjet/Selector.hh>

// standard includes
#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
#include <cstdlib>
#include <iostream>
#include <sstream>  // for basic_ostringstream
#include <string>
#include <vector>

DetermineTowerRho::DetermineTowerRho(const std::string &name)
  : SubsysReco(name)
{
  // silence output from fastjet
  fastjet::ClusterSequence const clusseq;
  if (Verbosity() > 0)
  {
    fastjet::ClusterSequence::print_banner();
  }
  else
  {
    std::ostringstream nullstream;
    fastjet::ClusterSequence::set_fastjet_banner_stream(&nullstream);
    fastjet::ClusterSequence::print_banner();
    fastjet::ClusterSequence::set_fastjet_banner_stream(&std::cout);
  }
}

DetermineTowerRho::~DetermineTowerRho()
{
  // clean up memory
  for (auto &input : m_inputs)
  {
    delete input;
  }
  m_inputs.clear();
  m_output_nodes.clear();
  m_jet_output_nodes.clear();
  m_rho_methods.clear();
}

int DetermineTowerRho::InitRun(PHCompositeNode *topNode)
{
  // No eta cut unless one was set explicitly (set_abs_eta / set_jet_abs_eta). The
  // jet cut used to default to tower_abs_eta - R = 0.7 here; that is gone so that
  // the jets and seeds are exactly those of the external JetReco kT pass.
  if (Verbosity() > 0)
  {
    print_settings();
  }

  return CreateNodes(topNode);
}

int DetermineTowerRho::process_event(PHCompositeNode *topNode)
{
  if (Verbosity() > 1)
  {
    std::cout << "DetermineTowerRho::process_event -- entered" << std::endl;
  }

  std::vector<Jet *> particles{};
  for (auto &input : m_inputs)
  {
    std::vector<Jet *> const parts = input->get_input(topNode);
    for (const auto &part : parts)
    {
      particles.push_back(part);
      particles.back()->set_id(particles.size() - 1);  // unique ids ensured
    }
  }

  std::vector<fastjet::PseudoJet> calo_pseudojets{};
  double max_abs_eta = 0;  // ghost extent for the AREA method when there is no tower cut
  for (unsigned int ipart = 0; ipart < particles.size(); ++ipart)
  {
    float this_e = particles[ipart]->get_e();
    if (this_e == 0.)
    {
      continue;
    }  // skip zero energy particles
    float this_px = particles[ipart]->get_px();
    float this_py = particles[ipart]->get_py();
    float this_pz = particles[ipart]->get_pz();

    if (this_e < 0)
    {  // make energy = +1 MeV for purposes of clustering
      float const e_ratio = 0.001 / this_e;
      this_e = this_e * e_ratio;
      this_px = this_px * e_ratio;
      this_py = this_py * e_ratio;
      this_pz = this_pz * e_ratio;
    }

    fastjet::PseudoJet pseudojet(this_px, this_py, this_pz, this_e);
    // optional tower eta cut, on the vertex-corrected eta
    if (has_tower_eta_cut() && std::abs(pseudojet.eta()) > m_abs_input_eta_range)
    {
      continue;
    }
    max_abs_eta = std::max(max_abs_eta, std::abs(pseudojet.eta()));

    pseudojet.set_user_index(ipart);
    calo_pseudojets.push_back(pseudojet);

  }  // end of loop over particles

  fastjet::JetDefinition *m_jet_def = nullptr;
  if (m_bkgd_jet_algo == Jet::ALGO::ANTIKT)
  {
    m_jet_def = new fastjet::JetDefinition(fastjet::antikt_algorithm, m_par, fastjet::E_scheme, fastjet::Best);
  }
  else if (m_bkgd_jet_algo == Jet::ALGO::KT)
  {
    m_jet_def = new fastjet::JetDefinition(fastjet::kt_algorithm, m_par, fastjet::E_scheme, fastjet::Best);
  }
  else if (m_bkgd_jet_algo == Jet::ALGO::CAMBRIDGE)
  {
    m_jet_def = new fastjet::JetDefinition(fastjet::cambridge_algorithm, m_par, fastjet::E_scheme, fastjet::Best);
  }
  else
  {
    std::cout << PHWHERE << " jet algorithm not recognized, using default (kt)." << std::endl;
    m_jet_def = new fastjet::JetDefinition(fastjet::kt_algorithm, m_par, fastjet::E_scheme, fastjet::Best);
  }
  for (unsigned int ipos = 0; ipos < m_rho_methods.size(); ipos++)
  {
    float rho = 0;
    float sigma = 0;
    auto rho_method = m_rho_methods.at(ipos);

    // background jets actually used by this method, kept only when the caller
    // asked for them via add_method(..., jet_node)
    const std::string &jet_node = m_jet_output_nodes.at(ipos);
    const bool save_jets = !jet_node.empty();
    const std::string &seed_node = m_seed_output_nodes.at(ipos);
    std::vector<fastjet::PseudoJet> used_jets{};
    std::vector<float> used_areas{};
    // jets excluded as seeds, and the eta weights stored with rho (both filled below)
    std::vector<fastjet::PseudoJet> seed_jets{};
    std::vector<float> seed_areas{};
    std::vector<float> eta_weights{};
    bool has_ghosts = false;

    auto *m_eventbackground = findNode::getClass<TowerRho>(topNode, m_output_nodes.at(ipos));
    if (!m_eventbackground)
    {
      std::cout << PHWHERE << " TowerRho node " << m_output_nodes.at(ipos) << " not found" << std::endl;
      continue;
    }

    if (!m_jet_def)
    {
      std::cerr << PHWHERE << " jet definition not set" << std::endl;
      exit(1);
    }

    if (rho_method == TowerRho::Method::AREA)
    {
      // ghosts must cover every tower: the tower cut when there is one, else the
      // largest tower |eta| this event plus half a tower
      const double ghost_maxrap = has_tower_eta_cut() ? m_abs_input_eta_range
                                                      : (calo_pseudojets.empty() ? 1.1 : max_abs_eta + 0.05);
      fastjet::AreaDefinition const area_def(fastjet::active_area_explicit_ghosts,
                                             fastjet::GhostedAreaSpec(ghost_maxrap, 1, m_ghost_area));
      auto *m_cluseq = new fastjet::ClusterSequenceArea(calo_pseudojets, *m_jet_def, area_def);
      has_ghosts = true;
      std::vector<fastjet::PseudoJet> fastjets{};
      select_jets(m_cluseq->inclusive_jets(), particles, rho_method, has_ghosts, fastjets, seed_jets);

      std::vector<float> pT_over_X{};
      float total_X = 0;
      float njets_used = 0.0;
      float empty_X = 0;
      float const njets_total = static_cast<float>(fastjets.size());

      for (auto &fastjet : fastjets)
      {
        float const this_X = fastjet.area();
        // if (this_X <= 0 || this_X != this_X || fastjet.is_pure_ghost())
        if (this_X <= 0 || this_X != this_X)
        {
          if (Verbosity() > 2)
          {
            std::cout << PHWHERE << " ::WARNING: Discarding jet with zero area. Zero-area jets may be due to (i) too large a ghost area (ii) a jet being outside the ghost range (iii) the computation not being done using an appropriate algorithm (kt;C/A)." << std::endl;
          }
          if (!std::isnan(this_X))
          {
            empty_X += this_X;
          }
          continue;  // skip this jet
        }  // end of check on X

        // add back the truth comp pT
        float px_sum = 0;
        float py_sum = 0;
        for (auto &comp : fastjet.constituents())
        {
          if (comp.is_pure_ghost())
          {  // skip pure ghosts
            continue;
          }

          auto *p = particles[comp.user_index()];  // get original particle
          px_sum += p->get_px();
          py_sum += p->get_py();

        }  // end of loop over fastjet comps

        // calculate pT and pT/X
        float const this_pT_over_X = std::sqrt((px_sum * px_sum) + (py_sum * py_sum)) / this_X;
        pT_over_X.push_back(this_pT_over_X);
        total_X += this_X;
        njets_used += 1.0;

        if (save_jets)
        {
          used_jets.push_back(fastjet);
          used_areas.push_back(this_X);
        }
      }  // end of loop over fastjets

      if (empty_X != 0.0)
      {
        if (Verbosity() > 0)
        {
          std::cerr << PHWHERE << " ::WARNING: Found " << empty_X << " empty jets with zero area. This may be due to (i) too large a ghost area (ii) a jet being outside the ghost range (iii) the computation not being done using an appropriate algorithm (kt;C/A)." << std::endl;
        }
        total_X += empty_X;
      }

      float const n_empty_jets = njets_total - njets_used;
      float mean_X = (1.0 * total_X) / (njets_total);
      if (mean_X < 0)
      {
        std::cerr << PHWHERE << " mean_N < 0 , setting to 0" << std::endl;
        mean_X = 0;
      }

      float tmp_med;
      float tmp_std;
      CalcMedianStd(pT_over_X, n_empty_jets, tmp_med, tmp_std);

      sigma = std::sqrt(mean_X) * tmp_std;
      rho = tmp_med;

      eta_weights = CalcEtaWeightsForMethod(particles, fastjets, seed_jets, rho_method, has_ghosts, rho);

      if (save_jets)
      {
        // ghosts are present here: these jets came from a ClusterSequenceArea
        FillJetContainer(topNode, jet_node, used_jets, used_areas, particles, true, rho);
      }
      if (!seed_node.empty())
      {
        for (auto &sj : seed_jets)
        {
          seed_areas.push_back(sj.area());
        }
        FillJetContainer(topNode, seed_node, seed_jets, seed_areas, particles, true, rho);
      }

      // clean up
      fastjets.clear();
      pT_over_X.clear();
      delete m_cluseq;
    }
    else if (rho_method == TowerRho::Method::MULT)
    {
      // reconstruct the background jets
      auto *m_cluseq = new fastjet::ClusterSequence(calo_pseudojets, *m_jet_def);
      std::vector<fastjet::PseudoJet> fastjets{};
      select_jets(m_cluseq->inclusive_jets(), particles, rho_method, has_ghosts, fastjets, seed_jets);

      std::vector<float> pt_over_nconst{};
      int total_constituents = 0;

      for (auto &fastjet : fastjets)
      {
        auto comps = fastjet.constituents();
        if (!comps.empty())
        {
          float total_px = 0;
          float total_py = 0;
          for (auto &comp : comps)
          {
            auto *particle = particles[comp.user_index()];
            total_px += particle->get_px();
            total_py += particle->get_py();
            total_constituents++;
          }  // end of loop over constituents
          float const jet_avg_pt = (std::sqrt((total_px * total_px) + (total_py * total_py)) / (1.0 * comps.size()));
          pt_over_nconst.push_back(jet_avg_pt);

          if (save_jets)
          {
            used_jets.push_back(fastjet);
          }
        }  // end of if comps.size() > 0
      }  // end of loop over fastjets

      // {
      //   // auto comps = fastjets[ijet].constituents();
      //   if (comps.size() > 0)
      //   {
      //     float total_px = 0;
      //     float total_py = 0;
      //     for (auto &comp : comps)
      //     {
      //       auto particle = particles[comp.user_index()];
      //       total_px += particle->get_px();
      //       total_py += particle->get_py();
      //       total_constituents++;
      //     }  // end of loop over constituents
      //     float jet_avg_pt = (std::sqrt((total_px * total_px) + (total_py * total_py)) / (1.0 * comps.size()));
      //     pt_over_nconst.push_back(jet_avg_pt);

      //   }  // end of if comps.size() > 0
      // }    // end of loop over fastjets

      float const n_empty_jets = 1.0 * (fastjets.size() - pt_over_nconst.size());
      float mean_N = (1.0 * total_constituents) / (1.0 * fastjets.size());
      if (mean_N < 0)
      {
        std::cerr << PHWHERE << " mean_N < 0 , setting to 0" << std::endl;
        mean_N = 0;
      }

      float tmp_med;
      float tmp_std;
      CalcMedianStd(pt_over_nconst, 1.0 * n_empty_jets, tmp_med, tmp_std);

      sigma = std::sqrt(mean_N) * tmp_std;
      rho = tmp_med;

      eta_weights = CalcEtaWeightsForMethod(particles, fastjets, seed_jets, rho_method, has_ghosts, rho);

      if (save_jets)
      {
        // plain ClusterSequence: no area information, so no ghosts to skip
        FillJetContainer(topNode, jet_node, used_jets, used_areas, particles, false, rho);
      }
      if (!seed_node.empty())
      {
        FillJetContainer(topNode, seed_node, seed_jets, seed_areas, particles, false, rho);
      }

      // clean up
      fastjets.clear();
      pt_over_nconst.clear();
      delete m_cluseq;
    }
    else
    {
      std::cout << PHWHERE << " rho method not recognized" << std::endl;
    }

    if (Verbosity() > 1)
    {
      std::cout << "DetermineTowerRho::process_event - Filling node "
                << m_output_nodes.at(ipos) << " with rho = " << rho
                << " and sigma = " << sigma << std::endl;
    }

    m_eventbackground->set_rho(rho);
    m_eventbackground->set_sigma(sigma);
    m_eventbackground->set_method(rho_method);
    // an empty vector (profile off, or not determinable this event) means flat, w = 1
    m_eventbackground->set_eta_weights(eta_weights.empty() ? TowerRho::EtaProfile::ETA_FLAT : m_eta_profile,
                                       eta_weights);

  }  // end of loop over rho methods

  delete m_jet_def;
  // clean up input vectors
  for (auto &part : particles)
  {
    delete part;
  }
  particles.clear();
  calo_pseudojets.clear();

  return Fun4AllReturnCodes::EVENT_OK;
}

void DetermineTowerRho::add_method(TowerRho::Method rho_method, std::string output_node,
                                   std::string jet_node, std::string seed_node)
{
  // get method name ( also checks if method is valid )
  std::string const method_name = TowerRhov1::get_method_string(rho_method);

  // check if method already exists
  if (std::find(m_rho_methods.begin(), m_rho_methods.end(), rho_method) != m_rho_methods.end())
  {
    std::cout << PHWHERE << " method " << method_name << " already exists, skipping" << std::endl;
    return;
  }

  m_rho_methods.push_back(rho_method);

  // if no output name is specified, use default
  if (output_node.empty())
  {
    output_node = "TowerRho_" + method_name;
  }
  m_output_nodes.push_back(output_node);
  m_jet_output_nodes.push_back(jet_node);    // empty = do not save the background jets
  m_seed_output_nodes.push_back(seed_node);  // empty = do not save the seeds
  return;
}

int DetermineTowerRho::CreateNodes(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);  // Looking for the DST node
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << "DST Node missing, doing nothing." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  auto *bkgNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "JETBACKGROUND"));
  if (!bkgNode)
  {  // create the node if it does not exist
    bkgNode = new PHCompositeNode("JETBACKGROUND");
    dstNode->addNode(bkgNode);
  }

  // create the TowerRho nodes
  for (auto &output : m_output_nodes)
  {
    auto *rho = findNode::getClass<TowerRho>(topNode, output);
    if (!rho)
    {
      rho = new TowerRhov1();
      auto *rhoDataNode = new PHIODataNode<PHObject>(rho, output, "PHObject");
      bkgNode->addNode(rhoDataNode);
    }  // end of if TowerRho
  }  // end of loop over output nodes

  // optionally create a JetContainer per method, holding the background jets
  // that method used
  for (unsigned int ipos = 0; ipos < m_jet_output_nodes.size(); ipos++)
  {
    const std::string &jet_node = m_jet_output_nodes.at(ipos);
    if (jet_node.empty())
    {
      continue;
    }

    auto *jetcont = findNode::getClass<JetContainer>(topNode, jet_node);
    if (!jetcont)
    {
      jetcont = new JetContainerv1();
      auto *jetDataNode = new PHIODataNode<PHObject>(jetcont, jet_node, "PHObject");
      bkgNode->addNode(jetDataNode);
    }
    else
    {
      std::cout << PHWHERE << " JetContainer node " << jet_node
                << " pre-exists, will be overwritten each event" << std::endl;
    }

    jetcont->set_algo(m_bkgd_jet_algo);
    jetcont->set_jetpar_R(m_par);
    if (m_rho_methods.at(ipos) == TowerRho::Method::AREA)
    {
      jetcont->add_property(Jet::PROPERTY::prop_area);
    }
  }

  // optionally a JetContainer per method holding the jets excluded as seeds
  for (unsigned int ipos = 0; ipos < m_seed_output_nodes.size(); ipos++)
  {
    const std::string &seed_node = m_seed_output_nodes.at(ipos);
    if (seed_node.empty())
    {
      continue;
    }
    auto *jetcont = findNode::getClass<JetContainer>(topNode, seed_node);
    if (!jetcont)
    {
      jetcont = new JetContainerv1();
      auto *jetDataNode = new PHIODataNode<PHObject>(jetcont, seed_node, "PHObject");
      bkgNode->addNode(jetDataNode);
    }
    jetcont->set_algo(m_bkgd_jet_algo);
    jetcont->set_jetpar_R(m_par);
    if (m_rho_methods.at(ipos) == TowerRho::Method::AREA)
    {
      jetcont->add_property(Jet::PROPERTY::prop_area);
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void DetermineTowerRho::FillJetContainer(PHCompositeNode *topNode, const std::string &node_name,
                                         const std::vector<fastjet::PseudoJet> &fastjets,
                                         const std::vector<float> &areas,
                                         const std::vector<Jet *> &particles,
                                         const bool has_ghosts, const float rho)
{
  auto *jetcont = findNode::getClass<JetContainer>(topNode, node_name);
  if (!jetcont)
  {
    std::cout << PHWHERE << " JetContainer node " << node_name << " not found, not saving jets"
              << std::endl;
    return;
  }

  jetcont->Reset();
  jetcont->set_algo(m_bkgd_jet_algo);
  jetcont->set_jetpar_R(m_par);
  jetcont->set_rho_median(rho);
  for (auto &input : m_inputs)
  {
    jetcont->insert_src(input->get_src());
  }

  const bool do_area = !areas.empty();
  Jet::PROPERTY area_idx = Jet::PROPERTY::no_property;
  if (do_area)
  {
    area_idx = jetcont->property_index(Jet::PROPERTY::prop_area);
  }

  for (unsigned int ijet = 0; ijet < fastjets.size(); ijet++)
  {
    const auto &fj = fastjets.at(ijet);
    auto *jet = jetcont->add_jet();

    // sum the ORIGINAL, unflipped constituent momenta -- the negative-energy
    // rescaling above is a clustering device only and must not leak into the
    // stored kinematics (this mirrors FastJetAlgoSub)
    float total_px = 0;
    float total_py = 0;
    float total_pz = 0;
    float total_e = 0;
    for (auto &comp : fj.constituents())
    {
      // is_pure_ghost() requires area information, so only ask when we have it
      if (has_ghosts && comp.is_pure_ghost())
      {
        continue;
      }
      auto *particle = particles.at(comp.user_index());
      total_px += particle->get_px();
      total_py += particle->get_py();
      total_pz += particle->get_pz();
      total_e += particle->get_e();
      jet->insert_comp(particle->get_comp_vec(), true);
    }
    jet->set_comp_sort_flag();

    if (m_save_fastjet_axis)
    {
      jet->set_px(fj.px());
      jet->set_py(fj.py());
      jet->set_pz(fj.pz());
      jet->set_e(fj.e());
    }
    else
    {
      jet->set_px(total_px);
      jet->set_py(total_py);
      jet->set_pz(total_pz);
      jet->set_e(total_e);
    }
    jet->set_id(ijet);

    if (do_area)
    {
      jet->set_property(area_idx, areas.at(ijet));
    }
  }

  if (Verbosity() > 1)
  {
    std::cout << "DetermineTowerRho::FillJetContainer - wrote " << jetcont->size()
              << " background jets to " << node_name << " (rho = " << rho << ")" << std::endl;
  }
}

float DetermineTowerRho::CalcPercentile(const std::vector<float> &sorted_vec, const float percentile, const float nempty)
{
  float result = 0;
  if (!sorted_vec.empty())
  {
    int const njets = sorted_vec.size();
    float const total_njets = njets + nempty;
    float perc_pos = ((total_njets) *percentile) - nempty - 0.5;

    if (perc_pos >= 0 && njets > 1)
    {
      int pindex = int(perc_pos);
      if (pindex + 1 > njets - 1)
      {  // avoid out of range
        pindex = njets - 2;
        perc_pos = njets - 1;
      }
      result = sorted_vec.at(pindex) * (pindex + 1 - perc_pos) + sorted_vec.at(pindex + 1) * (perc_pos - pindex);
    }
    else if (perc_pos > -0.5 && njets >= 1)
    {
      result = sorted_vec.at(0);
    }
    else
    {
      result = 0;
    }  // end of if criteria

  }  // end of if sorted_vec.size() > 0

  return result;
}

void DetermineTowerRho::CalcMedianStd(const std::vector<float> &vec, float n_empty_jets, float &median, float &std_dev)
{
  median = 0;
  std_dev = 0;
  if (!vec.empty())
  {
    // sort the vector
    std::vector<float> sorted_vec = vec;
    std::sort(sorted_vec.begin(), sorted_vec.end());

    int const njets = sorted_vec.size();
    if (n_empty_jets > njets / 4.0)
    {
      std::cout << "WARNING: n_empty_jets = " << n_empty_jets << " is too large, setting to " << njets / 4.0 << std::endl;
      n_empty_jets = njets / 4.0;
    }

    float const posn[2] = {0.5, (1.0 - 0.6827) / 2.0};
    float res[2] = {0, 0};
    for (int i = 0; i < 2; i++)
    {
      res[i] = CalcPercentile(sorted_vec, posn[i], n_empty_jets);
    }

    median = res[0];
    std_dev = res[0] - res[1];
    sorted_vec.clear();
  }  // end of if vec.size() > 0

  return;
}

fastjet::Selector DetermineTowerRho::get_jet_selector() const
{
  // fastjet's operator* applies its RIGHT operand first: the eta cut (if any) comes
  // first and the N hardest are dropped from what survives it
  fastjet::Selector sel = has_jet_eta_cut()
                              ? (!fastjet::SelectorNHardest(m_omit_nhardest)) * fastjet::SelectorAbsEtaMax(m_abs_jet_eta_range)
                              : !fastjet::SelectorNHardest(m_omit_nhardest);
  if (m_jet_min_pT != VOID_CUT)
  {
    sel = sel && fastjet::SelectorPtMin(m_jet_min_pT);
  }
  return sel;
}

fastjet::Selector DetermineTowerRho::get_seed_selector() const
{
  return has_jet_eta_cut()
             ? fastjet::SelectorNHardest(m_omit_nhardest) * fastjet::SelectorAbsEtaMax(m_abs_jet_eta_range)
             : fastjet::SelectorNHardest(m_omit_nhardest);
}

int DetermineTowerRho::get_ring(Jet *particle, int &nrings)
{
  nrings = 0;
  const auto &comps = particle->get_comp_vec();
  if (comps.empty())
  {
    return -1;
  }
  const unsigned int channel = comps.front().second;
  switch (comps.front().first)
  {
  // full-granularity EMCal: 96 x 256
  case Jet::SRC::CEMC_TOWERINFO:
  case Jet::SRC::CEMC_TOWERINFO_EMBED:
  case Jet::SRC::CEMC_TOWERINFO_SIM:
    nrings = 96;
    return static_cast<int>(TowerInfoDefs::getCaloTowerEtaBin(TowerInfoDefs::encode_emcal(channel)));
  // HCal-type 24 x 64 (the retowered EMCal included)
  case Jet::SRC::CEMC_TOWERINFO_RETOWER:
  case Jet::SRC::CEMC_TOWERINFO_SUB1:
  case Jet::SRC::HCALIN_TOWERINFO:
  case Jet::SRC::HCALIN_TOWERINFO_SUB1:
  case Jet::SRC::HCALIN_TOWERINFO_EMBED:
  case Jet::SRC::HCALIN_TOWERINFO_SIM:
  case Jet::SRC::HCALOUT_TOWERINFO:
  case Jet::SRC::HCALOUT_TOWERINFO_SUB1:
  case Jet::SRC::HCALOUT_TOWERINFO_EMBED:
  case Jet::SRC::HCALOUT_TOWERINFO_SIM:
    nrings = 24;
    return static_cast<int>(TowerInfoDefs::getCaloTowerEtaBin(TowerInfoDefs::encode_hcal(channel)));
  default:
    return -1;
  }
}

bool DetermineTowerRho::jet_value(const fastjet::PseudoJet &fj, const std::vector<Jet *> &particles,
                                  const TowerRho::Method method, const bool has_ghosts, float &value)
{
  float px = 0;
  float py = 0;
  int n = 0;
  for (const auto &comp : fj.constituents())
  {
    if (has_ghosts && comp.is_pure_ghost())
    {
      continue;
    }
    auto *p = particles[comp.user_index()];
    px += p->get_px();
    py += p->get_py();
    n++;
  }
  const float pt = std::sqrt((px * px) + (py * py));
  if (method == TowerRho::Method::AREA)
  {
    const double area = has_ghosts ? fj.area() : 0.0;
    if (!(area > 0))
    {
      return false;
    }
    value = pt / area;
    return true;
  }
  if (n == 0)
  {
    return false;
  }
  value = pt / static_cast<float>(n);
  return true;
}

void DetermineTowerRho::select_jets(const std::vector<fastjet::PseudoJet> &all_jets,
                                    const std::vector<Jet *> &particles,
                                    const TowerRho::Method method, const bool has_ghosts,
                                    std::vector<fastjet::PseudoJet> &used,
                                    std::vector<fastjet::PseudoJet> &seeds) const
{
  if (!m_seed_flattening)
  {
    used = get_jet_selector()(all_jets);
    seeds = get_seed_selector()(all_jets);
    return;
  }

  // candidates: the jets inside the jet acceptance
  const std::vector<fastjet::PseudoJet> in_acc =
      has_jet_eta_cut() ? fastjet::SelectorAbsEtaMax(m_abs_jet_eta_range)(all_jets) : all_jets;

  // pre-seed regional profile from all candidates (the median is robust against the
  // few hard jets still in the sample)
  std::vector<float> etas{};
  std::vector<float> vals{};
  for (const auto &fj : in_acc)
  {
    float v = 0;
    if (jet_value(fj, particles, method, has_ghosts, v))
    {
      etas.push_back(fj.eta());
      vals.push_back(v);
    }
  }
  float med = 0;
  float sd = 0;
  CalcMedianStd(vals, 0, med, sd);
  const std::vector<float> shape = CalcRegionalWeights(particles, etas, vals, med);

  // flattened pT of each candidate, from the flipped constituent momenta
  std::vector<std::pair<double, size_t>> order{};
  for (size_t ij = 0; ij < in_acc.size(); ++ij)
  {
    double fpx = 0;
    double fpy = 0;
    for (const auto &comp : in_acc[ij].constituents())
    {
      if (has_ghosts && comp.is_pure_ghost())
      {
        continue;
      }
      int nrings = 0;
      const int ring = get_ring(particles[comp.user_index()], nrings);
      double f = 1.0;
      if (ring >= 0 && ring < static_cast<int>(shape.size()) && shape[ring] > 0)
      {
        f = shape[ring];
      }
      fpx += comp.px() / f;
      fpy += comp.py() / f;
    }
    order.emplace_back(std::sqrt((fpx * fpx) + (fpy * fpy)), ij);
  }
  std::stable_sort(order.begin(), order.end(),
                   [](const std::pair<double, size_t> &a, const std::pair<double, size_t> &b)
                   { return a.first > b.first; });
  std::vector<bool> is_seed(in_acc.size(), false);
  for (size_t k = 0; k < order.size() && k < m_omit_nhardest; ++k)
  {
    is_seed[order[k].second] = true;
  }

  std::vector<fastjet::PseudoJet> rest{};
  for (size_t ij = 0; ij < in_acc.size(); ++ij)
  {
    if (is_seed[ij])
    {
      seeds.push_back(in_acc[ij]);
    }
    else
    {
      rest.push_back(in_acc[ij]);
    }
  }
  used = (m_jet_min_pT != VOID_CUT) ? fastjet::SelectorPtMin(m_jet_min_pT)(rest) : rest;
}

std::vector<float> DetermineTowerRho::CalcStripWeights(const std::vector<Jet *> &particles,
                                                       const std::vector<fastjet::PseudoJet> &seeds,
                                                       const bool has_ghosts) const
{
  std::set<int> masked{};
  for (const auto &sj : seeds)
  {
    for (const auto &comp : sj.constituents())
    {
      if (has_ghosts && comp.is_pure_ghost())
      {
        continue;
      }
      masked.insert(comp.user_index());
    }
  }

  int nrings_all = -1;
  std::vector<double> sum_et{};
  std::vector<int> ntow{};
  for (unsigned int ip = 0; ip < particles.size(); ++ip)
  {
    int nrings = 0;
    const int ring = get_ring(particles[ip], nrings);
    if (ring < 0 || nrings <= 0)
    {
      continue;
    }
    if (nrings_all < 0)
    {
      nrings_all = nrings;
      sum_et.assign(nrings, 0.0);
      ntow.assign(nrings, 0);
    }
    else if (nrings != nrings_all)
    {
      static bool once = true;
      if (once)
      {
        once = false;
        std::cout << PHWHERE << " inputs with different eta segmentations: no ETA_STRIP weights" << std::endl;
      }
      return {};
    }
    if (ring >= nrings_all || masked.count(static_cast<int>(ip)))
    {
      continue;
    }
    // signed E_T: a negative-energy tower keeps its negative contribution
    const double e = particles[ip]->get_e();
    const double pt = std::sqrt((particles[ip]->get_px() * particles[ip]->get_px()) +
                                (particles[ip]->get_py() * particles[ip]->get_py()));
    sum_et[ring] += (e < 0) ? -pt : pt;
    ntow[ring]++;
  }
  if (nrings_all <= 0)
  {
    return {};
  }

  const double total = std::accumulate(sum_et.begin(), sum_et.end(), 0.0);
  const int ntotal = std::accumulate(ntow.begin(), ntow.end(), 0);
  if (ntotal == 0 || !(total > 0))
  {
    return {};  // nothing to take a shape from (e.g. an empty or net-negative layer)
  }
  const double mean_all = total / ntotal;
  std::vector<float> w(nrings_all, 1.0F);
  float wmax = 0;
  for (int r = 0; r < nrings_all; ++r)
  {
    if (ntow[r] > 0)
    {
      w[r] = static_cast<float>((sum_et[r] / ntow[r]) / mean_all);
      wmax = std::max(wmax, std::abs(w[r]));
    }
  }
  if (Verbosity() > 0 && wmax > 5)
  {
    // diagnostic: what drives a large strip weight
    double min_et = 1e9;
    double max_et = -1e9;
    double sum_abs = 0;
    for (auto *p : particles)
    {
      const double pt = std::sqrt((p->get_px() * p->get_px()) + (p->get_py() * p->get_py()));
      const double et = (p->get_e() < 0) ? -pt : pt;
      min_et = std::min(min_et, et);
      max_et = std::max(max_et, et);
      sum_abs += std::abs(et);
    }
    std::cout << "DetermineTowerRho[" << Name() << "] STRIP |w|max = " << wmax << ": layer <E_T> = " << mean_all
              << " GeV over " << ntotal << " unmasked towers (sum " << total << ", sum|E_T| " << sum_abs
              << "), tower E_T range [" << min_et << ", " << max_et << "], " << masked.size() << " masked" << std::endl;
    std::cout << "   ring <E_T>:";
    for (int r = 0; r < nrings_all; ++r)
    {
      std::cout << " " << (ntow[r] > 0 ? sum_et[r] / ntow[r] : 0.0);
    }
    std::cout << std::endl;
  }
  return w;
}

std::vector<float> DetermineTowerRho::CalcRegionalWeights(const std::vector<Jet *> &particles,
                                                          const std::vector<float> &jet_eta,
                                                          const std::vector<float> &jet_val,
                                                          const float rho) const
{
  if (!(rho > 0))
  {
    return {};
  }
  // eta of each ring: the mean vertex-corrected eta of its towers. A negative-energy
  // tower's momentum points backwards, so its direction is reversed first.
  int nrings_all = -1;
  std::vector<double> sum_eta{};
  std::vector<int> neta{};
  for (auto *p : particles)
  {
    int nrings = 0;
    const int ring = get_ring(p, nrings);
    if (ring < 0 || nrings <= 0)
    {
      continue;
    }
    if (nrings_all < 0)
    {
      nrings_all = nrings;
      sum_eta.assign(nrings, 0.0);
      neta.assign(nrings, 0);
    }
    else if (nrings != nrings_all)
    {
      return {};
    }
    const double pt = std::sqrt((p->get_px() * p->get_px()) + (p->get_py() * p->get_py()));
    if (ring >= nrings_all || !(pt > 0))
    {
      continue;
    }
    const double pz = (p->get_e() < 0) ? -p->get_pz() : p->get_pz();
    sum_eta[ring] += std::asinh(pz / pt);
    neta[ring]++;
  }
  if (nrings_all <= 0)
  {
    return {};
  }

  std::vector<float> w(nrings_all, 1.0F);
  for (int r = 0; r < nrings_all; ++r)
  {
    if (neta[r] == 0)
    {
      continue;
    }
    const double ring_eta = sum_eta[r] / neta[r];
    std::vector<float> vals{};
    for (size_t ij = 0; ij < jet_eta.size(); ++ij)
    {
      if (std::abs(jet_eta[ij] - ring_eta) < m_regional_half_width)
      {
        vals.push_back(jet_val[ij]);
      }
    }
    if (vals.size() < m_regional_min_jets)
    {
      continue;  // too few jets nearby: stay flat for this ring
    }
    float med = 0;
    float sd = 0;
    CalcMedianStd(vals, 0, med, sd);
    w[r] = med / rho;
  }
  return w;
}

std::vector<float> DetermineTowerRho::CalcEtaWeightsForMethod(const std::vector<Jet *> &particles,
                                                              const std::vector<fastjet::PseudoJet> &used,
                                                              const std::vector<fastjet::PseudoJet> &seeds,
                                                              const TowerRho::Method method,
                                                              const bool has_ghosts, const float rho) const
{
  if (m_eta_profile == TowerRho::EtaProfile::ETA_STRIP)
  {
    return CalcStripWeights(particles, seeds, has_ghosts);
  }
  if (m_eta_profile == TowerRho::EtaProfile::ETA_REGIONAL)
  {
    std::vector<float> etas{};
    std::vector<float> vals{};
    for (const auto &fj : used)
    {
      float v = 0;
      if (jet_value(fj, particles, method, has_ghosts, v))
      {
        etas.push_back(fj.eta());
        vals.push_back(v);
      }
    }
    return CalcRegionalWeights(particles, etas, vals, rho);
  }
  return {};
}

void DetermineTowerRho::print_settings(std::ostream &os)
{
  os << PHWHERE << "-----------------------------------" << std::endl;
  os << "Methods: ";
  for (auto rho_method : m_rho_methods)
  {
    os << TowerRhov1::get_method_string(rho_method) << ", ";
  }
  os << std::endl;

  os << "Inputs:";
  for (auto &input : m_inputs)
  {
    input->identify();
  }

  os << "Outputs: ";
  for (const auto &output : m_output_nodes)
  {
    os << output << ", ";
  }
  os << std::endl;

  os << "Saved background jet nodes: ";
  bool any_jets = false;
  for (const auto &jet_node : m_jet_output_nodes)
  {
    if (!jet_node.empty())
    {
      os << jet_node << ", ";
      any_jets = true;
    }
  }
  if (!any_jets)
  {
    os << "(none)";
  }
  else
  {
    os << " [axis = " << (m_save_fastjet_axis ? "fastjet (flipped)" : "original constituents")
       << "]";
  }
  os << std::endl;

  os << "Using jet algo: ";
  if (m_bkgd_jet_algo == Jet::ALGO::ANTIKT)
  {
    os << "ANTIKT r=" << m_par;
  }
  else if (m_bkgd_jet_algo == Jet::ALGO::KT)
  {
    os << "KT r=" << m_par;
  }
  else if (m_bkgd_jet_algo == Jet::ALGO::CAMBRIDGE)
  {
    os << "CAMBRIDGE r=" << m_par;
  }
  os << std::endl;

  if (has_tower_eta_cut())
  {
    os << "Tower eta range (vertex-corrected): " << m_abs_input_eta_range << std::endl;
  }
  else
  {
    os << "Tower eta range: no cut" << std::endl;
  }
  if (has_jet_eta_cut())
  {
    os << "Jet eta range: " << m_abs_jet_eta_range << std::endl;
  }
  else
  {
    os << "Jet eta range: no cut" << std::endl;
  }
  os << "Ghost area: " << m_ghost_area << std::endl;
  os << "Omit n hardest: " << m_omit_nhardest
     << (m_seed_flattening ? " (ranked by eta-flattened pT)" : " (ranked by pT)") << std::endl;
  os << "Eta profile stored with rho: "
     << (m_eta_profile == TowerRho::EtaProfile::ETA_STRIP ? "STRIP"
         : m_eta_profile == TowerRho::EtaProfile::ETA_REGIONAL ? "REGIONAL" : "FLAT (none)");
  if (m_eta_profile == TowerRho::EtaProfile::ETA_REGIONAL || m_seed_flattening)
  {
    os << "; regional half-width " << m_regional_half_width << ", min jets " << m_regional_min_jets;
  }
  os << std::endl;
  if (m_jet_min_pT != VOID_CUT)
  {
    os << "Jet min pT: " << m_jet_min_pT << std::endl;
  }
  os << "-----------------------------------" << std::endl;
  return;
}
