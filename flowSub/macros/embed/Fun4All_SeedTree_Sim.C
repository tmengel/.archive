// Seeds of the iterative and the (jstg03, jstgtf03) rho UE subtraction on one embedding DST (DST_EMBEDCALO), for the
// seed checks (crosschecks/uecomp README section 3 with the new rho method). Runs in the jstg03 environment
// (source /sphenix/user/tmengel/jstg03/setup.sh; ROOT_INCLUDE_PATH with jstg03/src/macros/common), with the HIJetReco
// settings of jstg03/macros/rho_calib/Fun4All_JetPerf_Sim.C as condor/kin.sh calls it for the embedded samples
// (iterative without flow; rho: affine, s-map seeds, eta-window seed jets, mb_hijing31_std_v1 payloads; the DST's
// MinimumBiasInfo; MinBiasFilter), and the rho seeds of the HIJING-only towers.
//
//   root -l -b -q 'Fun4All_SeedTree_Sim.C(0, "<DST_EMBEDCALO>", "<out.root>", "<ue payload>", "<smap payload>")'
//
// Tree "T", one entry per min.-bias event: evt, cent (centile 0-1), zvtx (MBD), psi_rp (HIJING reaction plane, n = 2);
// truth_pt/eta/phi (AntiKt_Truth_r04, pT > 5); it1_* (iterative 1st-iteration seeds: AntiKt_TowerInfo_HIRecoSeedsRaw_r02,
// prop_SeedItr == 1), it2_* (2nd iteration: AntiKt_TowerInfo_HIRecoSeedsSub_r02, prop_SeedItr == 2), rho_* (rho seeds:
// TowerRho_<layer>_MULT_SeedJets, prop_SeedItr == 1, rho_layer 0 = EMCal retowered, 1 = IHCal, 2 = OHCal), rhohij_*
// (the same for the HIJING-only towers); pt/eta/phi per seed.

#include <GlobalVariables.C>
#include <HIJetReco.C>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <ffaobjects/EventHeader.h>

#include <centrality/CentralityInfo.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <phool/getClass.h>
#include <phool/recoConsts.h>

#include <rhocalib/MinBiasFilter.h>

#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(librhocalib.so)

class SeedTreeSim : public SubsysReco
{
 public:
  explicit SeedTreeSim(const std::string &out)
    : SubsysReco("SeedTreeSim")
    , m_out(out)
  {
  }
  int Init(PHCompositeNode * /*topNode*/) override
  {
    m_file = new TFile(m_out.c_str(), "RECREATE");
    m_tree = new TTree("T", "seeds of the iterative and the rho UE subtraction");
    m_tree->Branch("evt", &m_evt, "evt/I");
    m_tree->Branch("cent", &m_cent, "cent/F");
    m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
    m_tree->Branch("psi_rp", &m_psi, "psi_rp/F");
    for (auto *s : {&m_truth, &m_it1, &m_it2, &m_rho, &m_rhohij})
    {
      m_tree->Branch((s->name + "_pt").c_str(), &s->pt);
      m_tree->Branch((s->name + "_eta").c_str(), &s->eta);
      m_tree->Branch((s->name + "_phi").c_str(), &s->phi);
      if (s == &m_rho || s == &m_rhohij)
      {
        m_tree->Branch((s->name + "_layer").c_str(), &s->layer);
      }
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int process_event(PHCompositeNode *topNode) override
  {
    m_evt = -1;
    m_psi = NAN;
    if (auto *hdr = findNode::getClass<EventHeader>(topNode, "EventHeader"))
    {
      m_evt = hdr->get_EvtSequence();
      m_psi = hdr->get_FlowPsiN(2);
    }
    m_cent = -1;
    if (auto *c = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo"))
    {
      m_cent = c->get_centile(CentralityInfo::PROP::mbd_NS);
    }
    m_zvtx = NAN;
    if (auto *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"))
    {
      auto v = vmap->get_gvtxs_with_type({GlobalVertex::MBD});
      if (!v.empty() && v.front())
      {
        m_zvtx = v.front()->get_z();
      }
    }
    for (auto *s : {&m_truth, &m_it1, &m_it2, &m_rho, &m_rhohij})
    {
      s->clear();
    }
    fill(topNode, "AntiKt_Truth_r04", -1, 5, m_truth, -1);
    fill(topNode, "AntiKt_TowerInfo_HIRecoSeedsRaw_r02", 1, -1, m_it1, -1);
    fill(topNode, "AntiKt_TowerInfo_HIRecoSeedsSub_r02", 2, -1, m_it2, -1);
    const char *lay[3] = {"CEMC", "HCALIN", "HCALOUT"};
    for (int l = 0; l < 3; ++l)
    {
      fill(topNode, std::string("TowerRho_") + lay[l] + "_MULT_SeedJets", 1, -1e9, m_rho, l);
      fill(topNode, std::string("TowerRho_") + lay[l] + "_MULT_HIJ_SeedJets", 1, -1e9, m_rhohij, l);
    }
    m_tree->Fill();
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode * /*topNode*/) override
  {
    m_file->cd();
    m_tree->Write();
    m_file->Close();
    std::cout << Name() << ": " << m_nmissing << " missing seed containers" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  struct Set
  {
    std::string name;
    std::vector<float> pt, eta, phi;
    std::vector<int> layer;
    void clear()
    {
      pt.clear();
      eta.clear();
      phi.clear();
      layer.clear();
    }
  };
  // jets of a container with prop_SeedItr == itr (every jet if itr < 0) and pT > minpt
  void fill(PHCompositeNode *topNode, const std::string &node, int itr, float minpt, Set &s, int layer)
  {
    auto *jc = findNode::getClass<JetContainer>(topNode, node);
    if (!jc)
    {
      ++m_nmissing;
      return;
    }
    Jet::PROPERTY idx = Jet::PROPERTY::prop_SeedItr;
    if (itr >= 0)
    {
      if (!jc->has_property(Jet::PROPERTY::prop_SeedItr))
      {
        return;
      }
      idx = jc->property_index(Jet::PROPERTY::prop_SeedItr);
    }
    for (auto *j : *jc)
    {
      if (!j) continue;
      if (itr >= 0 && std::lround(j->get_property(idx)) != itr) continue;
      if (!(j->get_pt() > minpt)) continue;
      s.pt.push_back(j->get_pt());
      s.eta.push_back(j->get_eta());
      s.phi.push_back(j->get_phi());
      if (layer >= 0) s.layer.push_back(layer);
    }
  }
  std::string m_out;
  TFile *m_file{nullptr};
  TTree *m_tree{nullptr};
  int m_evt{-1};
  float m_cent{-1}, m_zvtx{0}, m_psi{0};
  long m_nmissing{0};
  Set m_truth{"truth", {}, {}, {}, {}}, m_it1{"it1", {}, {}, {}, {}}, m_it2{"it2", {}, {}, {}, {}}, m_rho{"rho", {}, {}, {}, {}}, m_rhohij{"rhohij", {}, {}, {}, {}};
};

void Fun4All_SeedTree_Sim(const int nEvents = 0, const std::string &infile = "DST_EMBEDCALO_Jet20_sHijing_0_20fm-0000000031-000000-0.root", const std::string &outfile = "TREE_SEEDS.root",
                          const std::string &ue_payload = "rho_ue_payload.root", const std::string &smap_payload = "smap_payload.root",
                          const std::string &hij_prefix = "TOWERINFO_CALIB_HIJ")
{
  Enable::VERBOSITY = 0;
  auto *se = Fun4AllServer::instance();
  se->Verbosity(0);
  auto *rc = recoConsts::instance();
  rc->set_StringFlag("CDB_GLOBALTAG", "MDC2");
  rc->set_uint64Flag("TIMESTAMP", 31);
  CDBInterface::instance()->Verbosity(0);
  se->registerSubsystem(new FlagHandler());

  auto *in = new Fun4AllDstInputManager("DSTINPUT");
  in->AddFile(infile);
  se->registerInputManager(in);
  auto *ingeom = new Fun4AllRunNodeInputManager("DST_GEO");
  ingeom->AddFile(CDBInterface::instance()->getUrl("calo_geo"));
  se->registerInputManager(ingeom);

  // the DST's MinimumBiasInfo (DST_EMBEDCALO has no MBD PMTs), as kin.sh emb
  se->registerSubsystem(new MinBiasFilter());

  // as Fun4All_JetPerf_Sim.C (qa_jets: the flow variant and the raw jets are not needed for the seeds)
  Enable::HIJETS = true;
  Enable::HIJETS_MC = true;
  Enable::HIJETS_TRUTH = false;
  Enable::HIJETS_TOWER = true;
  HIJETS::is_pp = false;
  HIJETS::do_flow = 0;
  HIJETS::do_flow_variant = false;
  HIJETS::do_raw_jets = false;
  HIJETS::tower_prefix = "TOWERINFO_CALIB";
  HIJETS::do_rho_sub = true;
  HIJETS::rho_sub_model = HIJETS::RhoSubModel::AFFINE;
  HIJETS::rho_sub_eta_calib_path = ue_payload;
  HIJETS::rho_sub_tower_shape = !smap_payload.empty();
  HIJETS::rho_sub_tower_shape_path = smap_payload;
  HIJETS::rho_sub_seed_abs_eta = -1;
  HIJetReco();

  // rho of the HIJING-only towers with the same seed settings
  auto *rcemc = new RetowerCEMC("RetowerCEMC_HIJ");
  rcemc->set_towerinfo(true);
  rcemc->set_frac_cut(1);
  rcemc->set_do_rescale(false);
  rcemc->set_towerNodePrefix(hij_prefix);
  se->registerSubsystem(rcemc);
  const std::vector<std::pair<Jet::SRC, std::string>> layers = {{Jet::CEMC_TOWERINFO_RETOWER, "CEMC"}, {Jet::HCALIN_TOWERINFO, "HCALIN"}, {Jet::HCALOUT_TOWERINFO, "HCALOUT"}};
  for (const auto &[src, layer] : layers)
  {
    auto *rho = new DetermineTowerRho("DetermineTowerRho_HIJ_" + layer);
    rho->add_method(TowerRho::Method::MULT, "TowerRho_" + layer + "_MULT_HIJ");
    auto *rin = new TowerJetInput(src, hij_prefix);
    rin->set_GlobalVertexType(GlobalVertex::MBD);
    rho->add_input(rin);
    if (!smap_payload.empty())
    {
      rho->set_tower_shape_path(smap_payload);
    }
    rho->set_vertex_type(GlobalVertex::MBD);
    se->registerSubsystem(rho);
  }

  se->registerSubsystem(new SeedTreeSim(outfile));
  se->run(nEvents);
  se->End();
  delete se;
  std::cout << "Done4All" << std::endl;
  gSystem->Exit(0);
}
