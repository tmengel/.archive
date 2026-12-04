// Rho UE subtraction with the EMCal flow modulation (flowSub/src/rhoflow) next to the jstg03 subtractions, on one
// embedding DST (DST_EMBEDCALO). The jstg03 chain is run as condor/kin.sh emb runs Fun4All_JetPerf_Sim.C (qa_jets:
// iterative without flow Sub1, iterative with calo flow Sub1Flow, rho RhoSub with the mb_hijing31_std_v1 payloads,
// the HIJING-only rho and towers; DST MinimumBiasInfo; same random-cone seed for the same input path), and adds:
//   TowerRhoFlowToBackground: the RhoSub UE (same rho nodes and payloads) + the EMCal flow estimator (ring fit
//     n = 1-4, seeds > 8 GeV, mask R = 0.2, one iteration) -> TowerInfoBackground_RhoFlow (v2, Psi2 of q_2),
//     TowerFlowQn_Rho (q_1 .. q_4)
//   SubtractTowersFlowN harmonics {2}       -> TOWERINFO_RHOFLOW2_*_SUB1, AntiKt_Tower_r0X_RhoFlow2
//   SubtractTowersFlowN harmonics {1,2,3,4} -> TOWERINFO_RHOFLOW_*_SUB1,  AntiKt_Tower_r0X_RhoFlow
// JetPerfTreeMaker tree as Fun4All_JetPerf_Sim.C with the rhoflow / rhoflow2 jets, random cones and background;
// a second file <outfile without .root>_qn.root, tree "Q": zvtx, psi_rp (HIJING, n = 2), q_n of the estimator (n = 1-4),
// seeds, masked fraction, rings, and the iterative calo-flow v2 / Psi2.
// Environment: source /sphenix/user/tmengel/jstg03/setup.sh; source $OPT_SPHENIX/bin/setup_local.sh
// /sphenix/user/tmengel/flowSub/install_rhoflow; ROOT_INCLUDE_PATH with jstg03/src/macros/common.
//   root -l -b -q 'Fun4All_RhoFlow_Sim.C(0, "<DST_EMBEDCALO>", "<out.root>", "<ue payload>", "<smap payload>", <seed>)'

#include <GlobalVariables.C>
#include <HIJetReco.C>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <ffaobjects/EventHeader.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbackground/TowerBackground.h>

#include <phool/getClass.h>
#include <phool/recoConsts.h>

#include <rhocalib/JetPerfTreeMaker.h>
#include <rhocalib/MinBiasFilter.h>

#include <rhoflow/SubtractTowersFlowN.h>
#include <rhoflow/TowerFlowQn.h>
#include <rhoflow/TowerRhoFlowToBackground.h>

#include <TFile.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

R__LOAD_LIBRARY(libfun4all.so)
R__LOAD_LIBRARY(libffamodules.so)
R__LOAD_LIBRARY(libcalotrigger.so)
R__LOAD_LIBRARY(librhocalib.so)
R__LOAD_LIBRARY(librhoflow.so)

class FlowQnTree : public SubsysReco
{
 public:
  explicit FlowQnTree(const std::string &out)
    : SubsysReco("FlowQnTree")
    , m_out(out)
  {
  }
  int Init(PHCompositeNode * /*topNode*/) override
  {
    m_file = new TFile(m_out.c_str(), "RECREATE");
    m_tree = new TTree("Q", "EMCal flow estimator of the rho+flow subtraction");
    m_tree->Branch("evt", &m_evt, "evt/I");
    m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
    m_tree->Branch("psi_rp", &m_psi, "psi_rp/F");
    m_tree->Branch("valid", &m_valid, "valid/I");
    m_tree->Branch("qx", m_qx, "qx[4]/F");
    m_tree->Branch("qy", m_qy, "qy[4]/F");
    m_tree->Branch("nseed", &m_nseed, "nseed/I");
    m_tree->Branch("nrings", &m_nrings, "nrings/I");
    m_tree->Branch("masked", &m_masked, "masked/F");
    m_tree->Branch("it_v2", &m_it_v2, "it_v2/F");
    m_tree->Branch("it_psi2", &m_it_psi2, "it_psi2/F");
    m_tree->Branch("it_fail", &m_it_fail, "it_fail/I");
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
    m_zvtx = NAN;
    if (auto *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"))
    {
      auto v = vmap->get_gvtxs_with_type({GlobalVertex::MBD});
      if (!v.empty() && v.front())
      {
        m_zvtx = v.front()->get_z();
      }
    }
    auto *q = findNode::getClass<TowerFlowQn>(topNode, "TowerFlowQn_Rho");
    m_valid = q && q->is_valid() ? 1 : 0;
    for (int n = 1; n <= 4; ++n)
    {
      m_qx[n - 1] = q ? q->get_qx(n) : 0;
      m_qy[n - 1] = q ? q->get_qy(n) : 0;
    }
    m_nseed = q ? q->get_nseed() : -1;
    m_nrings = q ? q->get_nrings() : -1;
    m_masked = q ? q->get_masked_fraction() : NAN;
    auto *it = findNode::getClass<TowerBackground>(topNode, "TowerInfoBackground_Sub2Flow");
    m_it_v2 = it ? it->get_v2() : NAN;
    m_it_psi2 = it ? it->get_Psi2() : NAN;
    m_it_fail = it ? (it->get_flow_failure_flag() ? 1 : 0) : -1;
    m_tree->Fill();
    return Fun4AllReturnCodes::EVENT_OK;
  }
  int End(PHCompositeNode * /*topNode*/) override
  {
    m_file->cd();
    m_tree->Write();
    m_file->Close();
    return Fun4AllReturnCodes::EVENT_OK;
  }

 private:
  std::string m_out;
  TFile *m_file{nullptr};
  TTree *m_tree{nullptr};
  int m_evt{-1}, m_valid{0}, m_nseed{0}, m_nrings{0}, m_it_fail{0};
  float m_zvtx{0}, m_psi{0}, m_qx[4]{}, m_qy[4]{}, m_masked{0}, m_it_v2{0}, m_it_psi2{0};
};

void Fun4All_RhoFlow_Sim(const int nEvents = 0, const std::string &infile = "DST_EMBEDCALO_Jet20_sHijing_0_20fm-0000000031-000000-0.root",
                         const std::string &outfile = "rhoflow_perf.root", const std::string &ue_payload = "rho_ue_payload.root",
                         const std::string &smap_payload = "smap_payload.root", const unsigned int seed = 0,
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

  // as Fun4All_JetPerf_Sim.C with qa_jets
  Enable::HIJETS = true;
  Enable::HIJETS_MC = true;
  Enable::HIJETS_TRUTH = false;
  Enable::HIJETS_TOWER = true;
  HIJETS::is_pp = false;
  HIJETS::do_flow = 0;
  HIJETS::do_flow_variant = true;
  HIJETS::flow_variant_mode = 1;
  HIJETS::do_raw_jets = true;
  HIJETS::tower_prefix = "TOWERINFO_CALIB";
  HIJETS::do_rho_sub = true;
  HIJETS::rho_sub_model = HIJETS::RhoSubModel::AFFINE;
  HIJETS::rho_sub_eta_calib_path = ue_payload;
  HIJETS::rho_sub_tower_shape = !smap_payload.empty();
  HIJETS::rho_sub_tower_shape_path = smap_payload;
  HIJETS::rho_sub_seed_abs_eta = -1;
  HIJetReco();

  // rho of the HIJING-only towers, as Fun4All_JetPerf_Sim.C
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

  // ---- rho + EMCal flow: the RhoSub UE (as MakeHIRhoSubTowerJets' TowerRhoToBackground) with the flow estimator
  auto *rho2bkg = new TowerRhoFlowToBackground();
  rho2bkg->set_emcal_rho_node("TowerRho_CEMC_MULT");
  rho2bkg->set_ihcal_rho_node("TowerRho_HCALIN_MULT");
  rho2bkg->set_ohcal_rho_node("TowerRho_HCALOUT_MULT");
  rho2bkg->set_background_node("TowerInfoBackground_RhoFlow");
  rho2bkg->set_vertex_type(GlobalVertex::MBD);
  rho2bkg->set_eta_calib_path(ue_payload);
  rho2bkg->set_calib_model(TowerRhoToBackground::CalibModel::AFFINE);
  rho2bkg->set_flow_node("TowerFlowQn_Rho");
  rho2bkg->set_emcal_tower_node("TOWERINFO_CALIB_CEMC");
  rho2bkg->set_max_harmonic(4);
  rho2bkg->set_seed_threshold(8);
  rho2bkg->set_seed_window(0.2);
  rho2bkg->set_mask_radius(0.2);
  rho2bkg->set_iterations(1);
  se->registerSubsystem(rho2bkg);

  const std::vector<std::pair<std::string, std::vector<int>>> variants = {{"RhoFlow2", {2}}, {"RhoFlow", {1, 2, 3, 4}}};
  for (const auto &[tag, harmonics] : variants)
  {
    std::string upper = tag;
    std::transform(upper.begin(), upper.end(), upper.begin(), ::toupper);
    const std::string prefix = "TOWERINFO_" + upper;
    auto *st = new SubtractTowersFlowN("SubtractTowers_" + tag);
    st->set_towerNodePrefix("TOWERINFO_CALIB");
    st->set_output_prefix(prefix);
    st->set_inputTowerBackgroundNode("TowerInfoBackground_RhoFlow");
    st->set_flow_node("TowerFlowQn_Rho");
    st->set_harmonics(harmonics);
    se->registerSubsystem(st);

    auto *jr = new JetReco("TowerJetReco_" + tag);
    for (const Jet::SRC src : {Jet::CEMC_TOWERINFO_SUB1, Jet::HCALIN_TOWERINFO_SUB1, Jet::HCALOUT_TOWERINFO_SUB1})
    {
      auto *ti = new TowerJetInput(src, prefix);
      ti->set_GlobalVertexType(GlobalVertex::MBD);
      jr->add_input(ti);
    }
    for (const auto &[r, rtag] : std::vector<std::pair<float, std::string>>{{0.2, "r02"}, {0.3, "r03"}, {0.4, "r04"}})
    {
      jr->add_algo(HIJETS::GetFJAlgo(r), "AntiKt_Tower_" + rtag + "_" + tag);
    }
    jr->set_algo_node(HIJETS::jet_node);
    jr->set_input_node("TOWER");
    se->registerSubsystem(jr);
  }

  // ---- trees: JetPerfTreeMaker as Fun4All_JetPerf_Sim.C (qa_jets, hij_prefix) plus the rho+flow sets
  auto *perf = new JetPerfTreeMaker(outfile);
  perf->set_vertex_type(GlobalVertex::MBD);
  perf->set_seed(seed);
  perf->set_truth_jets("AntiKt_Truth_r04", 5);
  perf->add_truth_jets("r02", "AntiKt_Truth_r02");
  for (const char *r : {"r02", "r03", "r04"})
  {
    perf->add_reco_jets(std::string("raw_") + r, std::string("AntiKt_Tower_") + r + "_Raw", 5);
    perf->add_reco_jets(std::string("sub1_") + r, std::string("AntiKt_Tower_") + r + "_Sub1");
    perf->add_reco_jets(std::string("sub1flow_") + r, std::string("AntiKt_Tower_") + r + "_Sub1Flow");
    perf->add_reco_jets(std::string("rhosub_") + r, std::string("AntiKt_Tower_") + r + "_RhoSub");
    perf->add_reco_jets(std::string("rhoflow2_") + r, std::string("AntiKt_Tower_") + r + "_RhoFlow2");
    perf->add_reco_jets(std::string("rhoflow_") + r, std::string("AntiKt_Tower_") + r + "_RhoFlow");
  }
  perf->add_background("flow", "TowerInfoBackground_Sub2Flow");
  perf->add_background("rhoflow", "TowerInfoBackground_RhoFlow");
  perf->set_rho_nodes("TowerRho_CEMC_MULT", "TowerRho_HCALIN_MULT", "TowerRho_HCALOUT_MULT");
  perf->add_tower_set("raw", "TOWERINFO_CALIB_CEMC_RETOWER", "TOWERINFO_CALIB_HCALIN", "TOWERINFO_CALIB_HCALOUT");
  perf->add_tower_set("sub1", "TOWERINFO_CALIB_CEMC_RETOWER_SUB1", "TOWERINFO_CALIB_HCALIN_SUB1", "TOWERINFO_CALIB_HCALOUT_SUB1");
  perf->add_tower_set("rhosub", "TOWERINFO_RHOSUB_CEMC_RETOWER_SUB1", "TOWERINFO_RHOSUB_HCALIN_SUB1", "TOWERINFO_RHOSUB_HCALOUT_SUB1");
  perf->add_tower_set("sub1flow", "TOWERINFO_FLOW_CEMC_RETOWER_SUB1", "TOWERINFO_FLOW_HCALIN_SUB1", "TOWERINFO_FLOW_HCALOUT_SUB1");
  perf->add_tower_set("rhoflow2", "TOWERINFO_RHOFLOW2_CEMC_RETOWER_SUB1", "TOWERINFO_RHOFLOW2_HCALIN_SUB1", "TOWERINFO_RHOFLOW2_HCALOUT_SUB1");
  perf->add_tower_set("rhoflow", "TOWERINFO_RHOFLOW_CEMC_RETOWER_SUB1", "TOWERINFO_RHOFLOW_HCALIN_SUB1", "TOWERINFO_RHOFLOW_HCALOUT_SUB1");
  perf->add_rho_set("hij", "TowerRho_CEMC_MULT_HIJ", "TowerRho_HCALIN_MULT_HIJ", "TowerRho_HCALOUT_MULT_HIJ");
  perf->add_tower_set("hij", hij_prefix + "_CEMC_RETOWER", hij_prefix + "_HCALIN", hij_prefix + "_HCALOUT");
  se->registerSubsystem(perf);

  std::string qnout = outfile;
  if (qnout.size() > 5 && qnout.compare(qnout.size() - 5, 5, ".root") == 0)
  {
    qnout.resize(qnout.size() - 5);
  }
  se->registerSubsystem(new FlowQnTree(qnout + "_qn.root"));

  se->run(nEvents);
  se->End();
  delete se;
  std::cout << "Done4All" << std::endl;
  gSystem->Exit(0);
}
