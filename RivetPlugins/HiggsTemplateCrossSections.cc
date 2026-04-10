#ifndef TRUTHRIVETTOOLS_HIGGSTEMPLATECROSSSECTIONS_CC
#define TRUTHRIVETTOOLS_HIGGSTEMPLATECROSSSECTIONS_CC

// -*- C++ -*-
#include "HepMC/GenParticle.h"
#include "Rivet/Analysis.hh"
#include "Rivet/Particle.hh"
#include "Rivet/Projections/FastJets.hh"

#include <fstream>
using std::ofstream;
using std::endl;

// Definition of the StatusCode and Category enums
#include "HiggsTemplateCrossSections.h"

using HepMC::GenParticle;
using HepMC::GenVertex;

namespace Rivet {

/// @class HiggsTemplateCrossSections
///
/// @brief  Rivet routine for classifying MC events according to the Higgs template cross section categories
///
/// @author Jim Lacey (DESY) <james.lacey@cern.ch,jlacey@desy.de>
/// @author Dag Gillberg (Carleton University) <dag.gillberg@cern.ch>
/// @author Oleh Kivernyk (LAPP) <oleh.kivernyk@cern.ch>

class HiggsTemplateCrossSections : public Analysis {

 public:
  // Constructor
  HiggsTemplateCrossSections() : Analysis("HiggsTemplateCrossSections"), m_HiggsProdMode(STXS::UNKNOWN) {}

 public:

  void setProdMode(const string& mode_str) {
      if (mode_str == "GGF")
        m_HiggsProdMode = STXS::GGF;
      else if (mode_str == "VBF")
        m_HiggsProdMode = STXS::VBF;
      else if (mode_str == "WH")
        m_HiggsProdMode = STXS::WH;
      else if (mode_str == "ZH")
        m_HiggsProdMode = STXS::QQ2ZH;
      else if (mode_str == "QQ2ZH")
        m_HiggsProdMode = STXS::QQ2ZH;
      else if (mode_str == "GG2ZH")
        m_HiggsProdMode = STXS::GG2ZH;
      else if (mode_str == "TTH")
        m_HiggsProdMode = STXS::TTH;
      else if (mode_str == "BBH")
        m_HiggsProdMode = STXS::BBH;
      else if (mode_str == "TH")
        m_HiggsProdMode = STXS::TH;
      else {
        MSG_WARNING("Unknown Higgs production mode specification '" << mode_str << "'.");
      }
  }

  /// @name Utility methods
  /// Methods to identify the Higgs boson and
  /// associated vector boson and to build jets
  /// @{

  /// follow a "propagating" particle and return its last instance
  Particle getLastInstance(Particle ptcl) {
    if (ptcl.genParticle()->end_vertex()) {
      if (!hasChild(ptcl.genParticle(), ptcl.pid()))
        return ptcl;
      else
        return getLastInstance(ptcl.children()[0]);
    }
    return ptcl;
  }

  /// @brief Whether particle p originate from any of the ptcls
  bool originateFrom(const Particle &p, const Particles &ptcls) {
    const GenVertex *prodVtx = p.genParticle()->production_vertex();
    if (prodVtx == nullptr) return false;
    // for each ancestor, check if it matches any of the input particles
    for (auto ancestor : Rivet::HepMCUtils::particles(prodVtx, HepMC::ancestors)) {
      for (auto part : ptcls)
        if (ancestor == part.genParticle()) return true;
    }
    // if we get here, no ancetor matched any input particle
    return false;
  }

  /// @brief Whether particle p originates from p2
  bool originateFrom(const Particle &p, const Particle &p2) {
    Particles ptcls = {p2};
    return originateFrom(p, ptcls);
  }

  /// @brief Checks whether the input particle has a child with a given PDGID
  bool hasChild(const GenParticle *ptcl, int pdgID) {
    for (auto child : Particle(*ptcl).children())
      if (child.pid() == pdgID) return true;
    return false;
  }

  /// @brief Checks whether the input particle has a parent with a given PDGID
  bool hasParent(const GenParticle *ptcl, int pdgID) {
    for (auto parent : Rivet::HepMCUtils::particles(ptcl->production_vertex(), HepMC::parents))
      if (parent->pdg_id() == pdgID) return true;
    return false;
  }

  /// @brief Return true if particle decays to quarks
  bool quarkDecay(const Particle &p) {
    for (auto child : p.children())
      if (PID::isQuark(child.pid())) return true;
    return false;
  }

  /// @brief Return true if particle decays to charged leptons.
  bool ChLeptonDecay(const Particle &p) {
    for (auto child : p.children())
      if (PID::isChLepton(child.pid())) return true;
    return false;
  }

  /// @brief Returns the classification object with the error code set.
  ///        Prints an warning message, and keeps track of number of errors
  HiggsClassification error(HiggsClassification &cat, STXS::ErrorCode err, std::string msg = "",
                            int NmaxWarnings = 20) {
    // Set the error, and keep statistics
    cat.errorCode = err;
    ++m_errorCount[err];

    // Print warning message to the screen/log
    static int Nwarnings = 0;
    if (msg != "" && ++Nwarnings < NmaxWarnings) MSG_WARNING(msg);

    return cat;
  }
  /// @}

  /// @brief Main classificaion method.
  HiggsClassification classifyEvent(const Event &event, const STXS::HiggsProdMode prodMode) {
    if (m_HiggsProdMode == STXS::UNKNOWN) m_HiggsProdMode = prodMode;

    // the classification object
    HiggsClassification cat;
    cat.prodMode = prodMode;
    cat.errorCode = STXS::UNDEFINED;
    cat.stage0_cat = STXS::Stage0::UNKNOWN;
    cat.stage1_2_cat_pTjet25GeV = STXS::Stage1_2::UNKNOWN;
    cat.stage1_2_cat_pTjet30GeV = STXS::Stage1_2::UNKNOWN;
    cat.stage1_2_fine_cat_pTjet25GeV = STXS::Stage1_2_Fine::UNKNOWN;
    cat.stage1_2_fine_cat_pTjet30GeV = STXS::Stage1_2_Fine::UNKNOWN;
    cat.stage1_3_cat_pTjet25GeV = STXS::Stage1_3::UNKNOWN;
    cat.stage1_3_cat_pTjet30GeV = STXS::Stage1_3::UNKNOWN;
    cat.stage1_3_fine_cat_pTjet25GeV = STXS::Stage1_3_Fine::UNKNOWN;
    cat.stage1_3_fine_cat_pTjet30GeV = STXS::Stage1_3_Fine::UNKNOWN;


    if (prodMode == STXS::UNKNOWN)
      return error(cat, STXS::PRODMODE_DEFINED,
                   "Unkown Higgs production mechanism. Cannot classify event."
                   " Classification for all events will most likely fail.");

    /*****
     * Step 1.
     *  Idenfify the Higgs boson and the hard scatter vertex
     *  There should be only one of each.
     */

    // GenVertex *HSvtx = event.genEvent()->signal_process_vertex();
    GenVertex *HSvtx = NULL;
    int Nhiggs = 0;
    for (const GenParticle *ptcl : Rivet::HepMCUtils::particles(event.genEvent())) {
      // a) Reject all non-Higgs particles
      if (!PID::isHiggs(ptcl->pdg_id())) continue;
      // b) select only the final Higgs boson copy, prior to decay
      if (ptcl->end_vertex() && !hasChild(ptcl, PID::HIGGS)) {
        cat.higgs = Particle(ptcl);
        ++Nhiggs;
      }
      // c) if HepMC::signal_proces_vertex is missing
      //    set hard-scatter vertex based on first Higgs boson
      if (HSvtx == nullptr && ptcl->production_vertex() && !hasParent(ptcl, PID::HIGGS))
        HSvtx = ptcl->production_vertex();
    }

    // Make sure things are in order so far
    if (Nhiggs != 1)
      return error(cat, STXS::HIGGS_IDENTIFICATION,
                   "Current event has " + std::to_string(Nhiggs) + " Higgs bosons. There must be only one.");
    if (cat.higgs.children().size() < 2)
      return error(cat, STXS::HIGGS_DECAY_IDENTIFICATION, "Could not identify Higgs boson decay products.");

    if (HSvtx == nullptr)
      return error(cat, STXS::HS_VTX_IDENTIFICATION, "Cannot find hard-scatter vertex of current event.");

    /*****
     * Step 2.
     *   Identify associated vector bosons
     */

    // Find associated vector bosons
    bool is_uncatdV = false;
    Particles uncatV_decays;
    FourMomentum uncatV_p4(0, 0, 0, 0);
    FourVector uncatV_v4(0, 0, 0, 0);
    int nWs = 0, nZs = 0, nTop = 0;
    int nLep = 0;

    if (isVH(prodMode)) {
      for (auto ptcl : Rivet::HepMCUtils::particles(HSvtx, HepMC::children)) {
        if (PID::isW(ptcl->pdg_id())) {
          ++nWs;
          cat.V = Particle(ptcl);
        } else if (PID::isZ(ptcl->pdg_id())) {
          ++nZs;
          cat.V = Particle(ptcl);
        } else if (fabs(ptcl->pdg_id()) == 11 || fabs(ptcl->pdg_id()) == 12 || fabs(ptcl->pdg_id()) == 13 ||
                   fabs(ptcl->pdg_id()) == 14)
          nLep++;
      }
      if (nWs + nZs > 0)
        cat.V = getLastInstance(cat.V);
      else {
        for (auto ptcl : Rivet::HepMCUtils::particles(HSvtx, HepMC::children)) {
          if (!PID::isHiggs(ptcl->pdg_id())) {
            uncatV_decays += Particle(ptcl);
            uncatV_p4 += Particle(ptcl).momentum();
            uncatV_v4 += Particle(ptcl).origin();
          }
        }
        cat.V = Particle(24, uncatV_p4, uncatV_v4);

        // consider event as categorised if exactly 2 leptons produced with Higgs;
        // pretend they come from a V-decay (practicle reason only, do not consider contact interaction separately)
        if (nLep == 2 && uncatV_decays.size() == 2) {
          if (prodMode == STXS::WH)
            nWs++;
          else if (prodMode == STXS::QQ2ZH || prodMode == STXS::GG2ZH)
            nZs++;
        } else
          is_uncatdV = true;
      }
    }

    if (!is_uncatdV) {
      if (isVH(prodMode) && cat.V.genParticle() != nullptr)
        if (cat.V.children().size() < 2)
          return error(cat, STXS::VH_DECAY_IDENTIFICATION, "Vector boson does not decay!");

      if ((prodMode == STXS::WH && (nZs > 0 || nWs != 1)) ||
          ((prodMode == STXS::QQ2ZH || prodMode == STXS::GG2ZH) && (nZs != 1 || nWs > 0)))
        return error(cat, STXS::VH_IDENTIFICATION,
                     "Found " + std::to_string(nWs) + " W-bosons and " + std::to_string(nZs) +
                         " Z-bosons. Inconsitent with VH expectation.");
    }

    // Find and store the W-bosons from ttH->WbWbH
    Particles Ws;
    if (prodMode == STXS::TTH || prodMode == STXS::TH) {
      // loop over particles produced in hard-scatter vertex
      for (auto ptcl : Rivet::HepMCUtils::particles(HSvtx, HepMC::children)) {
        if (!PID::isTop(ptcl->pdg_id())) continue;
        ++nTop;
        Particle top = getLastInstance(Particle(ptcl));
        if (top.genParticle()->end_vertex())
          for (auto child : top.children())
            if (PID::isW(child.pid())) Ws += getLastInstance(child);
      }
    }

    // Make sure result make sense
    if ((prodMode == STXS::TTH && Ws.size() < 2) || (prodMode == STXS::TH && Ws.size() < 1))
      return error(cat, STXS::TOP_W_IDENTIFICATION, "Failed to identify W-boson(s) from t-decay!");

    /*****
     * Step 3.
     *   Build jets
     *   Make sure all stable particles are present
     */

    // Create a list of the vector bosons that decay leptonically
    // Either the vector boson produced in association with the Higgs boson,
    // or the ones produced from decays of top quarks produced with the Higgs
    Particles leptonicVs;
    if (!is_uncatdV) {
      if (isVH(prodMode) && !quarkDecay(cat.V)) leptonicVs += cat.V;
    } else
      leptonicVs = uncatV_decays;
    for (auto W : Ws)
      if (W.genParticle()->end_vertex() && !quarkDecay(W)) leptonicVs += W;

    // Obtain all stable, final-state particles
    const Particles FS = applyProjection<FinalState>(event, "FS").particles();
    Particles hadrons;
    FourMomentum sum(0, 0, 0, 0), vSum(0, 0, 0, 0), hSum(0, 0, 0, 0);
    for (const Particle &p : FS) {
      // Add up the four momenta of all stable particles as a cross check
      sum += p.momentum();
      // ignore particles from the Higgs boson
      if (originateFrom(p, cat.higgs)) {
        hSum += p.momentum();
        continue;
      }
      // Cross-check the V decay products for VH
      if (isVH(prodMode) && !is_uncatdV && originateFrom(p, Ws)) vSum += p.momentum();
      // ignore final state particles from leptonic V decays
      if (leptonicVs.size() && originateFrom(p, leptonicVs)) continue;
      // All particles reaching here are considered hadrons and will be used to build jets
      hadrons += p;
    }

    cat.p4decay_higgs = hSum;
    cat.p4decay_V = vSum;

    FinalState fps_temp;
    FastJets jets(fps_temp, FastJets::ANTIKT, 0.4);
    jets.calc(hadrons);

    cat.jets25 = jets.jetsByPt(Cuts::pT > 25.0);
    cat.jets30 = jets.jetsByPt(Cuts::pT > 30.0);

    // check that four mometum sum of all stable particles satisfies momentum consevation
    if (sum.pt() > 0.1)
      return error(cat, STXS::MOMENTUM_CONSERVATION,
                   "Four vector sum does not amount to pT=0, m=E=sqrt(s), but pT=" + std::to_string(sum.pt()) +
                       " GeV and m = " + std::to_string(sum.mass()) + " GeV");

    // check if V-boson was not included in the event record but decay particles were
    // EFT contact interaction: return UNKNOWN for category but set all event/particle kinematics
    if (is_uncatdV) return error(cat, STXS::VH_IDENTIFICATION, "Failed to identify associated V-boson!");

    /*****
     * Step 4.
     *   Classify and save output
     */

    // Apply the categorization categorization
    cat.isZ2vvDecay = false;
    if ((prodMode == STXS::GG2ZH || prodMode == STXS::QQ2ZH) && !quarkDecay(cat.V) && !ChLeptonDecay(cat.V))
      cat.isZ2vvDecay = true;
    cat.stage0_cat = getStage0Category(prodMode, cat.higgs, cat.V);
    cat.stage1_2_cat_pTjet25GeV = getStage1_2_Category(prodMode, cat.higgs, cat.jets25, cat.V);
    cat.stage1_2_cat_pTjet30GeV = getStage1_2_Category(prodMode, cat.higgs, cat.jets30, cat.V);
    cat.stage1_2_fine_cat_pTjet25GeV = getStage1_2_Fine_Category(prodMode, cat.higgs, cat.jets25, cat.V);
    cat.stage1_2_fine_cat_pTjet30GeV = getStage1_2_Fine_Category(prodMode, cat.higgs, cat.jets30, cat.V);
    cat.stage1_3_cat_pTjet25GeV = getStage1_3_Category(prodMode, cat.higgs, cat.jets25, cat.V);
    cat.stage1_3_cat_pTjet30GeV = getStage1_3_Category(prodMode, cat.higgs, cat.jets30, cat.V);
    cat.stage1_3_fine_cat_pTjet25GeV = getStage1_3_Fine_Category(prodMode, cat.higgs, cat.jets25, cat.V);
    cat.stage1_3_fine_cat_pTjet30GeV = getStage1_3_Fine_Category(prodMode, cat.higgs, cat.jets30, cat.V);

    cat.errorCode = STXS::SUCCESS;
    ++m_errorCount[STXS::SUCCESS];

    return cat;
  }

  /// @name Categorization methods
  /// Methods to assign the truth category based
  /// on the identified Higgs boson and associated
  /// vector bosons and/or reconstructed jets
  /// @{

  /// @brief Return bin index of x given the provided bin edges. 0=first bin, -1=underflow bin.
  int getBin(double x, std::vector<double> bins) {
    if (bins.size() == 0 || x < bins[0]) return -1;  // should not happen!
    for (size_t i = 1; i < bins.size(); ++i)
      if (x < bins[i]) return i - 1;
    return bins.size() - 1;
  }

  /// @brief VBF topology selection
  /// 0 = fail loose selection: m_jj > 350 GeV
  /// 1 pass loose, but fail additional cut pT(Hjj)<25. 2 pass pT(Hjj)>25 selection
  /// 3 pass tight (m_jj>700 GeV), but fail additional cut pT(Hjj)<25. 4 pass pT(Hjj)>25 selection
  int vbfTopology(const Jets &jets, const Particle &higgs) {
    if (jets.size() < 2) return 0;
    const FourMomentum &j1 = jets[0].momentum(), &j2 = jets[1].momentum();
    double mjj = (j1 + j2).mass();
    if (mjj > 350 && mjj <= 700)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 1 : 2;
    else if (mjj > 700)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 3 : 4;
    else
      return 0;
  }
  /// @brief VBF topology selection for Stage1_2
  /// 0 = fail loose selection: m_jj > 350 GeV
  /// 1 pass loose, but fail additional cut pT(Hjj)<25. 2 pass pT(Hjj)>25 selection
  /// 3 pass 700<m_jj<1000 GeV, but fail additional cut pT(Hjj)<25. 4 pass pT(Hjj)>25 selection
  /// 5 pass 1000<m_jj<1500 GeV, but fail additional cut pT(Hjj)<25. 6 pass pT(Hjj)>25 selection
  /// 7 pass m_jj>1500 GeV, but fail additional cut pT(Hjj)<25. 8 pass pT(Hjj)>25 selection
  int vbfTopology_Stage1_2_Fine(const Jets &jets, const Particle &higgs) {
    if (jets.size() < 2) return 0;
    const FourMomentum &j1 = jets[0].momentum(), &j2 = jets[1].momentum();
    double mjj = (j1 + j2).mass();
    if (mjj > 350 && mjj <= 700)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 1 : 2;
    else if (mjj > 700 && mjj <= 1000)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 3 : 4;
    else if (mjj > 1000 && mjj <= 1500)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 5 : 6;
    else if (mjj > 1500)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 7 : 8;
    else
      return 0;
  }
  // TODO: Add updated VBF topology
  /// @brief VBF topology selection for Stage1_3
  /// 0 = fail loose selection: m_jj > 350 GeV
  /// 1 pass loose, but fail additional cut pT(Hjj)<25. 2 pass pT(Hjj)>25 selection
  /// 3 pass 700<m_jj<1000 GeV, but fail additional cut pT(Hjj)<25. 4 pass pT(Hjj)>25 selection
  /// 5 pass 1000<m_jj<1500 GeV, but fail additional cut pT(Hjj)<25. 6 pass pT(Hjj)>25 selection
  /// 7 pass m_jj>1500 GeV, but fail additional cut pT(Hjj)<25. 8 pass pT(Hjj)>25 selection
  int vbfTopology_Stage1_3_Fine(const Jets &jets, const Particle &higgs) {
    if (jets.size() < 2) return 0;
    const FourMomentum &j1 = jets[0].momentum(), &j2 = jets[1].momentum();
    double mjj = (j1 + j2).mass();
    if (mjj > 350 && mjj <= 700)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 1 : 2;
    else if (mjj > 700 && mjj <= 1000)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 3 : 4;
    else if (mjj > 1000 && mjj <= 1500)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 5 : 6;
    else if (mjj > 1500)
      return (j1 + j2 + higgs.momentum()).pt() < 25 ? 7 : 8;
    else
      return 0;
  }

  /// @brief Whether the Higgs is produced in association with a vector boson (VH)
  bool isVH(STXS::HiggsProdMode p) { return p == STXS::WH || p == STXS::QQ2ZH || p == STXS::GG2ZH; }

  /// @brief Stage-0 STXS categorization
  STXS::Stage0::Category getStage0Category(const STXS::HiggsProdMode prodMode, const Particle &higgs,
                                           const Particle &V) {
    using namespace STXS::Stage0;
    int ctrlHiggs = std::abs(higgs.rapidity()) < 2.5;
    // Special cases first, qq→Hqq
    if ((prodMode == STXS::WH || prodMode == STXS::QQ2ZH) && quarkDecay(V)) {
      return ctrlHiggs ? VH2HQQ : VH2HQQ_FWDH;
    } else if (prodMode == STXS::GG2ZH && quarkDecay(V)) {
      return Category(STXS::GGF * 10 + ctrlHiggs);
    }
    // General case after
    return Category(prodMode * 10 + ctrlHiggs);
  }

  /// @brief Stage-1.2 categorization
  STXS::Stage1_2::Category getStage1_2_Category(const STXS::HiggsProdMode prodMode, const Particle &higgs,
                                                const Jets &jets, const Particle &V) {
    using namespace STXS::Stage1_2;
    int Njets = jets.size(), ctrlHiggs = std::abs(higgs.rapidity()) < 2.5, fwdHiggs = !ctrlHiggs;
    int vbfTopo = vbfTopology(jets, higgs);

    // 1. GGF Stage 1 categories
    //    Following YR4 write-up: XXXXX
    if (prodMode == STXS::GGF || (prodMode == STXS::GG2ZH && quarkDecay(V))) {
      if (fwdHiggs) return GG2H_FWDH;
      if (higgs.pt() > 200) return Category(GG2H_PTH_200_300 + getBin(higgs.pt(), {200, 300, 450, 650}));
      if (Njets == 0) return higgs.pt() < 10 ? GG2H_0J_PTH_0_10 : GG2H_0J_PTH_GT10;
      if (Njets == 1) return Category(GG2H_1J_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200}));
      if (Njets > 1) {
        // VBF topology
        if (vbfTopo) return Category(GG2H_GE2J_MJJ_350_700_PTH_0_200_PTHJJ_0_25 + vbfTopo - 1);
        // Njets >= 2jets without VBF topology (mjj<350)
        return Category(GG2H_GE2J_MJJ_0_350_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200}));
      }
    }

    // 2. Electroweak qq->Hqq Stage 1.2 categories
    else if (prodMode == STXS::VBF || (isVH(prodMode) && quarkDecay(V))) {
      if (std::abs(higgs.rapidity()) > 2.5) return QQ2HQQ_FWDH;
      int Njets = jets.size();
      if (Njets == 0)
        return QQ2HQQ_0J;
      else if (Njets == 1)
        return QQ2HQQ_1J;
      else if (Njets >= 2) {
        double mjj = (jets[0].mom() + jets[1].mom()).mass();
        if (mjj < 60)
          return QQ2HQQ_GE2J_MJJ_0_60;
        else if (60 < mjj && mjj < 120)
          return QQ2HQQ_GE2J_MJJ_60_120;
        else if (120 < mjj && mjj < 350)
          return QQ2HQQ_GE2J_MJJ_120_350;
        else if (mjj > 350) {
          if (higgs.pt() > 200) return QQ2HQQ_GE2J_MJJ_GT350_PTH_GT200;
          if (vbfTopo) return Category(QQ2HQQ_GE2J_MJJ_GT350_PTH_GT200 + vbfTopo);
        }
      }
    }
    // 3. WH->Hlv categories
    else if (prodMode == STXS::WH) {
      if (fwdHiggs)
        return QQ2HLNU_FWDH;
      else if (V.pt() < 75)
        return QQ2HLNU_PTV_0_75;
      else if (V.pt() < 150)
        return QQ2HLNU_PTV_75_150;
      else if (V.pt() > 250)
        return QQ2HLNU_PTV_GT250;
      // 150 < pTV/GeV < 250
      return jets.size() == 0 ? QQ2HLNU_PTV_150_250_0J : QQ2HLNU_PTV_150_250_GE1J;
    }
    // 4. qq->ZH->llH categories
    else if (prodMode == STXS::QQ2ZH) {
      if (fwdHiggs)
        return QQ2HLL_FWDH;
      else if (V.pt() < 75)
        return QQ2HLL_PTV_0_75;
      else if (V.pt() < 150)
        return QQ2HLL_PTV_75_150;
      else if (V.pt() > 250)
        return QQ2HLL_PTV_GT250;
      // 150 < pTV/GeV < 250
      return jets.size() == 0 ? QQ2HLL_PTV_150_250_0J : QQ2HLL_PTV_150_250_GE1J;
    }
    // 5. gg->ZH->llH categories
    else if (prodMode == STXS::GG2ZH) {
      if (fwdHiggs)
        return GG2HLL_FWDH;
      else if (V.pt() < 75)
        return GG2HLL_PTV_0_75;
      else if (V.pt() < 150)
        return GG2HLL_PTV_75_150;
      else if (V.pt() > 250)
        return GG2HLL_PTV_GT250;
      return jets.size() == 0 ? GG2HLL_PTV_150_250_0J : GG2HLL_PTV_150_250_GE1J;
    }
    // 6.ttH,bbH,tH categories
    else if (prodMode == STXS::TTH) {
      if (fwdHiggs)
        return TTH_FWDH;
      else
        return Category(TTH_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200, 300}));
    } else if (prodMode == STXS::BBH)
      return Category(BBH_FWDH + ctrlHiggs);
    else if (prodMode == STXS::TH)
      return Category(TH_FWDH + ctrlHiggs);
    return UNKNOWN;
  }

  /// @brief Stage-1.2 Fine categorization
  STXS::Stage1_2_Fine::Category getStage1_2_Fine_Category(const STXS::HiggsProdMode prodMode, const Particle &higgs,
                                                          const Jets &jets, const Particle &V) {
    using namespace STXS::Stage1_2_Fine;
    int Njets = jets.size(), ctrlHiggs = std::abs(higgs.rapidity()) < 2.5, fwdHiggs = !ctrlHiggs;
    int vbfTopo = vbfTopology_Stage1_2_Fine(jets, higgs);

    // 1. GGF Stage 1.2 categories
    //    Following YR4 write-up: XXXXX
    if (prodMode == STXS::GGF || (prodMode == STXS::GG2ZH && quarkDecay(V))) {
      if (fwdHiggs) return GG2H_FWDH;
      if (higgs.pt() > 200) {
        if (Njets > 0) {
          double pTHj = (jets[0].momentum() + higgs.momentum()).pt();
          if (pTHj / higgs.pt() > 0.15)
            return Category(GG2H_PTH_200_300_PTHJoverPTH_GT15 + getBin(higgs.pt(), {200, 300, 450, 650}));
          else
            return Category(GG2H_PTH_200_300_PTHJoverPTH_0_15 + getBin(higgs.pt(), {200, 300, 450, 650}));
        } else
          return Category(GG2H_PTH_200_300_PTHJoverPTH_0_15 + getBin(higgs.pt(), {200, 300, 450, 650}));
      }
      if (Njets == 0) return higgs.pt() < 10 ? GG2H_0J_PTH_0_10 : GG2H_0J_PTH_GT10;
      if (Njets == 1) return Category(GG2H_1J_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200}));
      if (Njets > 1) {
        // double mjj = (jets[0].mom()+jets[1].mom()).mass();
        double pTHjj = (jets[0].momentum() + jets[1].momentum() + higgs.momentum()).pt();
        // VBF topology
        if (vbfTopo) return Category(GG2H_GE2J_MJJ_350_700_PTH_0_200_PTHJJ_0_25 + vbfTopo - 1);
        // Njets >= 2jets without VBF topology (mjj<350)
        if (pTHjj < 25)
          return Category(GG2H_GE2J_MJJ_0_350_PTH_0_60_PTHJJ_0_25 + getBin(higgs.pt(), {0, 60, 120, 200}));
        else
          return Category(GG2H_GE2J_MJJ_0_350_PTH_0_60_PTHJJ_GT25 + getBin(higgs.pt(), {0, 60, 120, 200}));
      }
    }

    // 2. Electroweak qq->Hqq Stage 1.2 categories
    else if (prodMode == STXS::VBF || (isVH(prodMode) && quarkDecay(V))) {
      if (std::abs(higgs.rapidity()) > 2.5) return QQ2HQQ_FWDH;
      int Njets = jets.size();
      if (Njets == 0)
        return QQ2HQQ_0J;
      else if (Njets == 1)
        return QQ2HQQ_1J;
      else if (Njets >= 2) {
        double mjj = (jets[0].mom() + jets[1].mom()).mass();
        double pTHjj = (jets[0].momentum() + jets[1].momentum() + higgs.momentum()).pt();
        if (mjj < 350) {
          if (pTHjj < 25)
            return Category(QQ2HQQ_GE2J_MJJ_0_60_PTHJJ_0_25 + getBin(mjj, {0, 60, 120, 350}));
          else
            return Category(QQ2HQQ_GE2J_MJJ_0_60_PTHJJ_GT25 + getBin(mjj, {0, 60, 120, 350}));
        } else {  // mjj>350 GeV
          if (higgs.pt() < 200) {
            return Category(QQ2HQQ_GE2J_MJJ_350_700_PTH_0_200_PTHJJ_0_25 + vbfTopo - 1);
          } else {
            return Category(QQ2HQQ_GE2J_MJJ_350_700_PTH_GT200_PTHJJ_0_25 + vbfTopo - 1);
          }
        }
      }
    }
    // 3. WH->Hlv categories
    else if (prodMode == STXS::WH) {
      if (fwdHiggs) return QQ2HLNU_FWDH;
      int Njets = jets.size();
      if (Njets == 0) return Category(QQ2HLNU_PTV_0_75_0J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      if (Njets == 1) return Category(QQ2HLNU_PTV_0_75_1J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      return Category(QQ2HLNU_PTV_0_75_GE2J + getBin(V.pt(), {0, 75, 150, 250, 400}));
    }
    // 4. qq->ZH->llH categories
    else if (prodMode == STXS::QQ2ZH) {
      if (fwdHiggs) return QQ2HLL_FWDH;
      int Njets = jets.size();
      if (Njets == 0) return Category(QQ2HLL_PTV_0_75_0J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      if (Njets == 1) return Category(QQ2HLL_PTV_0_75_1J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      return Category(QQ2HLL_PTV_0_75_GE2J + getBin(V.pt(), {0, 75, 150, 250, 400}));
    }
    // 5. gg->ZH->llH categories
    else if (prodMode == STXS::GG2ZH) {
      if (fwdHiggs) return GG2HLL_FWDH;
      int Njets = jets.size();
      if (Njets == 0) return Category(GG2HLL_PTV_0_75_0J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      if (Njets == 1) return Category(GG2HLL_PTV_0_75_1J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      return Category(GG2HLL_PTV_0_75_GE2J + getBin(V.pt(), {0, 75, 150, 250, 400}));
    }
    // 6.ttH,bbH,tH categories
    else if (prodMode == STXS::TTH) {
      if (fwdHiggs)
        return TTH_FWDH;
      else
        return Category(TTH_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200, 300, 450}));
    } else if (prodMode == STXS::BBH)
      return Category(BBH_FWDH + ctrlHiggs);
    else if (prodMode == STXS::TH)
      return Category(TH_FWDH + ctrlHiggs);
    return UNKNOWN;
  }

  /// @brief Stage-1.3 categorization
  STXS::Stage1_3::Category getStage1_3_Category(const STXS::HiggsProdMode prodMode, const Particle &higgs,
                                                const Jets &jets, const Particle &V) {
    using namespace STXS::Stage1_3;
    int Njets = jets.size(), ctrlHiggs = std::abs(higgs.rapidity()) < 2.5, fwdHiggs = !ctrlHiggs;
    int vbfTopo = vbfTopology(jets, higgs);

    // 1. GGF Stage 1 categories
    //    Following YR4 write-up: XXXXX
    if (prodMode == STXS::GGF || (prodMode == STXS::GG2ZH && quarkDecay(V))) {
      if (fwdHiggs) return GG2H_FWDH;
      if (higgs.pt() > 200) return Category(GG2H_PTH_200_300 + getBin(higgs.pt(), {200, 300, 450, 650}));
      if (Njets == 0) return higgs.pt() < 10 ? GG2H_0J_PTH_0_5 : GG2H_0J_PTH_5_10;
      if (Njets == 1) return Category(GG2H_1J_PTH_0_30 + getBin(higgs.pt(), {0, 60, 120, 200}));
      if (Njets > 1) {
        // VBF topology
        if (vbfTopo) return Category(GG2H_GE2J_MJJ_350_700_PTH_0_200_PTHJJ_0_25 + vbfTopo - 1);
        // Njets >= 2jets without VBF topology (mjj<350)
        return Category(GG2H_GE2J_MJJ_0_350_PTH_0_30 + getBin(higgs.pt(), {0, 60, 120, 200}));
      }
    }

    // 2. Electroweak qq->Hqq Stage 1.2 categories
    else if (prodMode == STXS::VBF || (isVH(prodMode) && quarkDecay(V))) {
      if (std::abs(higgs.rapidity()) > 2.5) return QQ2HQQ_FWDH;
      int Njets = jets.size();
      if (Njets == 0)
        return QQ2HQQ_0J;
      else if (Njets == 1)
        return QQ2HQQ_1J;
      else if (Njets >= 2) {
        double mjj = (jets[0].mom() + jets[1].mom()).mass();
        if (mjj < 60)
          return QQ2HQQ_GE2J_MJJ_0_60_PTH_0_200;
        else if (60 < mjj && mjj < 120)
          return QQ2HQQ_GE2J_MJJ_60_120_PTH_0_200;
        else if (120 < mjj && mjj < 350)
          return QQ2HQQ_GE2J_MJJ_120_350_PTH_0_200;
        else if (mjj > 350) {
          if (higgs.pt() > 200) return QQ2HQQ_GE2J_MJJ_GT350_PTH_200_450;
          if (vbfTopo) return Category(QQ2HQQ_GE2J_MJJ_GT350_PTH_200_450 + vbfTopo);
        }
      }
    }
    // 3. WH->Hlv categories
    else if (prodMode == STXS::WH) {
      if (fwdHiggs)
        return QQ2HLNU_FWDH;
      else if (V.pt() < 75)
        return QQ2HLNU_PTV_0_75;
      else if (V.pt() < 150)
        return QQ2HLNU_PTV_75_150;
      else if (V.pt() > 250)
        return QQ2HLNU_PTV_400_600;
      // 150 < pTV/GeV < 250
      return jets.size() == 0 ? QQ2HLNU_PTV_150_250_0J : QQ2HLNU_PTV_150_250_GE1J;
    }
    // 4. qq->ZH->llH categories
    else if (prodMode == STXS::QQ2ZH) {
      if (fwdHiggs)
        return QQ2HLL_FWDH;
      else if (V.pt() < 75)
        return QQ2HLL_PTV_0_75;
      else if (V.pt() < 150)
        return QQ2HLL_PTV_75_150;
      else if (V.pt() > 250)
        return QQ2HLL_PTV_400_600;
      // 150 < pTV/GeV < 250
      return jets.size() == 0 ? QQ2HLL_PTV_150_250_0J : QQ2HLL_PTV_150_250_GE1J;
    }
    // 5. gg->ZH->llH categories
    else if (prodMode == STXS::GG2ZH) {
      if (fwdHiggs)
        return GG2HLL_FWDH;
      else if (V.pt() < 75)
        return GG2HLL_PTV_0_75;
      else if (V.pt() < 150)
        return GG2HLL_PTV_75_150;
      else if (V.pt() > 250)
        return GG2HLL_PTV_400_600;
      return jets.size() == 0 ? GG2HLL_PTV_150_250_0J : GG2HLL_PTV_150_250_GE1J;
    }
    // 6.ttH,bbH,tH categories
    else if (prodMode == STXS::TTH) {
      if (fwdHiggs)
        return TTH_FWDH;
      else
        return Category(TTH_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200, 300}));
    } else if (prodMode == STXS::BBH)
      return Category(BBH_FWDH + ctrlHiggs);
    else if (prodMode == STXS::TH)
      return Category(TH_FWDH + ctrlHiggs);
    return UNKNOWN;
  }

  /// @brief Stage-1.3 Fine categorization
  STXS::Stage1_3_Fine::Category getStage1_3_Fine_Category(const STXS::HiggsProdMode prodMode, const Particle &higgs,
                                                          const Jets &jets, const Particle &V) {
    using namespace STXS::Stage1_3_Fine;
    int Njets = jets.size(), ctrlHiggs = std::abs(higgs.rapidity()) < 2.5, fwdHiggs = !ctrlHiggs;
    int vbfTopo = vbfTopology_Stage1_3_Fine(jets, higgs);

    // 1. GGF Stage 1.2 categories
    //    Following YR4 write-up: XXXXX
    if (prodMode == STXS::GGF || (prodMode == STXS::GG2ZH && quarkDecay(V))) {
      if (fwdHiggs) return GG2H_FWDH;
      if (higgs.pt() > 200) {
        if (Njets > 0) {
          double pTHj = (jets[0].momentum() + higgs.momentum()).pt();
          if (pTHj / higgs.pt() > 0.15)
            return Category(GG2H_PTH_200_300_PTHJoverPTH_GT15 + getBin(higgs.pt(), {200, 300, 450, 650}));
          else
            return Category(GG2H_PTH_200_300_PTHJoverPTH_0_15 + getBin(higgs.pt(), {200, 300, 450, 650}));
        } else
          return Category(GG2H_PTH_200_300_PTHJoverPTH_0_15 + getBin(higgs.pt(), {200, 300, 450, 650}));
      }
      if (Njets == 0) return higgs.pt() < 10 ? GG2H_0J_PTH_0_5 : GG2H_0J_PTH_5_10;
      if (Njets == 1) return Category(GG2H_1J_PTH_0_30 + getBin(higgs.pt(), {0, 60, 120, 200}));
      if (Njets > 1) {
        // double mjj = (jets[0].mom()+jets[1].mom()).mass();
        double pTHjj = (jets[0].momentum() + jets[1].momentum() + higgs.momentum()).pt();
        // VBF topology
        if (vbfTopo) return Category(GG2H_GE2J_MJJ_350_700_PTH_0_200_PTHJJ_0_25_DPHIJJ_0_PIO2 + vbfTopo - 1);
        // Njets >= 2jets without VBF topology (mjj<350)
        if (pTHjj < 25)
          return Category(GG2H_GE2J_MJJ_0_350_PTH_0_30_PTHJJ_0_25 + getBin(higgs.pt(), {0, 60, 120, 200}));
        else
          return Category(GG2H_GE2J_MJJ_0_350_PTH_0_30_PTHJJ_GT25 + getBin(higgs.pt(), {0, 60, 120, 200}));
      }
    }

    // 2. Electroweak qq->Hqq Stage 1.2 categories
    else if (prodMode == STXS::VBF || (isVH(prodMode) && quarkDecay(V))) {
      if (std::abs(higgs.rapidity()) > 2.5) return QQ2HQQ_FWDH;
      int Njets = jets.size();
      if (Njets == 0)
        return QQ2HQQ_0J;
      else if (Njets == 1)
        return QQ2HQQ_1J_PTH_0_200;
      else if (Njets >= 2) {
        double mjj = (jets[0].mom() + jets[1].mom()).mass();
        double pTHjj = (jets[0].momentum() + jets[1].momentum() + higgs.momentum()).pt();
        if (mjj < 350) {
          if (pTHjj < 25)
            return Category(QQ2HQQ_GE2J_MJJ_0_60_PTH_0_200_PTHJJ_0_25 + getBin(mjj, {0, 60, 120, 350}));
          else
            return Category(QQ2HQQ_GE2J_MJJ_0_60_PTH_0_200_PTHJJ_GT25 + getBin(mjj, {0, 60, 120, 350}));
        } else {  // mjj>350 GeV
          if (higgs.pt() < 200) {
            return Category(QQ2HQQ_GE2J_MJJ_350_700_PTH_0_200_PTHJJ_0_25_DPHIJJ_0_PIO2 + vbfTopo - 1);
          } else {
            return Category(QQ2HQQ_GE2J_MJJ_350_700_PTH_GT450 + vbfTopo - 1);
          }
        }
      }
    }
    // 3. WH->Hlv categories
    else if (prodMode == STXS::WH) {
      if (fwdHiggs) return QQ2HLNU_FWDH;
      int Njets = jets.size();
      if (Njets == 0) return Category(QQ2HLNU_PTV_0_75_0J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      if (Njets == 1) return Category(QQ2HLNU_PTV_0_75_1J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      return Category(QQ2HLNU_PTV_0_75_GE2J + getBin(V.pt(), {0, 75, 150, 250, 400}));
    }
    // 4. qq->ZH->llH categories
    else if (prodMode == STXS::QQ2ZH) {
      if (fwdHiggs) return QQ2HLL_FWDH;
      int Njets = jets.size();
      if (Njets == 0) return Category(QQ2HLL_PTV_0_75_0J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      if (Njets == 1) return Category(QQ2HLL_PTV_0_75_1J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      return Category(QQ2HLL_PTV_0_75_GE2J + getBin(V.pt(), {0, 75, 150, 250, 400}));
    }
    // 5. gg->ZH->llH categories
    else if (prodMode == STXS::GG2ZH) {
      if (fwdHiggs) return GG2HLL_FWDH;
      int Njets = jets.size();
      if (Njets == 0) return Category(GG2HLL_PTV_0_75_0J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      if (Njets == 1) return Category(GG2HLL_PTV_0_75_1J + getBin(V.pt(), {0, 75, 150, 250, 400}));
      return Category(GG2HLL_PTV_0_75_GE2J + getBin(V.pt(), {0, 75, 150, 250, 400}));
    }
    // 6.ttH,bbH,tH categories
    else if (prodMode == STXS::TTH) {
      if (fwdHiggs)
        return TTH_FWDH;
      else
        return Category(TTH_PTH_0_60 + getBin(higgs.pt(), {0, 60, 120, 200, 300, 450}));
    } else if (prodMode == STXS::BBH)
      return Category(BBH_FWDH + ctrlHiggs);
    else if (prodMode == STXS::TH)
      return Category(TH_FWDH + ctrlHiggs);
    return UNKNOWN;
  }


  /// @}

  /// @name Default Rivet analysis methods and steering methods
  /// @{

  /// @brief Sets the Higgs production mode
  void setHiggsProdMode(STXS::HiggsProdMode prodMode) { m_HiggsProdMode = prodMode; }

  /// @brief default Rivet Analysis::init method
  /// Booking of histograms, initializing Rivet projection
  /// Extracts Higgs production mode from shell variable if not set manually using setHiggsProdMode
  void init() {
    MSG_INFO("==============================================================");
    MSG_INFO("========  HiggsTemplateCrossSections Initialization  =========");
    MSG_INFO("==============================================================");
    if (getOption("HiggsProdMode") != "") {
       setProdMode(getOption("HiggsProdMode"));
    }
    // if running in standalone Rivet the production mode is set through an env variable
    if (m_HiggsProdMode == STXS::UNKNOWN) {
      char *pm_env = getenv("HIGGSPRODMODE");
      setProdMode(string(pm_env == nullptr ? "" : pm_env));
    }
    if (m_HiggsProdMode == STXS::UNKNOWN) {
      MSG_WARNING("No production mode configuration found. Needed when running Rivet stand-alone.");
    }

    // Projections for final state particles
    const FinalState FS;
    declareProjection(FS, "FS");

    if (getOption("TupleFile") != "") {
      m_ntuple.open(getOption("TupleFile"));
      MSG_INFO("Opening output YAML file " << getOption("TupleFile"));
    }
    // initialize the histograms with for each of the stages
    initializeHistos();
    m_sumw = 0.0;
    MSG_INFO("==============================================================");
    MSG_INFO("========             Higgs prod mode " << m_HiggsProdMode << "    =========");
    MSG_INFO("========          Sucessful Initialization           =========");
    MSG_INFO("==============================================================");
  }

  // Perform the per-event analysis
  void analyze(const Event &event) {
    // get the classification
    HiggsClassification cat = classifyEvent(event, m_HiggsProdMode);

    // Fill histograms: categorization --> linerize the categories
    const double weight = event.weights()[0];
    m_sumw += weight;

    int F = cat.stage0_cat % 10, P = cat.stage1_2_cat_pTjet30GeV / 100;
    hist_stage0->fill(cat.stage0_cat / 10 * 2 + F);

    // Stage 1 (old) enum offsets for each production mode: GGF=12, VBF=6, WH= 5, QQ2ZH=5, GG2ZH=4, TTH=2, BBH=2, TH=2
    // static vector<int> offset({0,1,13,19,24,29,33,35,37,39});
    // Stage 1_2 enum offsets for each production mode: GGF=17, VBF=11, WH= 6, QQ2ZH=6, GG2ZH=6, TTH=6, BBH=2, TH=2
    static vector<int> offset1_2({0, 1, 18, 29, 35, 41, 47, 53, 55, 57});
    int off1_2 = offset1_2[P];
    // Stage 1_2 Fine enum offsets for each production mode: GGF=28, VBF=25, WH= 16, QQ2ZH=16, GG2ZH=16, TTH=7, BBH=2,
    // TH=2
    static vector<int> offset1_2_fine({0, 1, 29, 54, 70, 86, 102, 109, 111, 113});
    int off1_2_fine = offset1_2_fine[P];

    // Stage 1_3 enum offsets for each production mode: GGF=25, VBF=15, WH= 9, QQ2ZH=9, GG2ZH=9, TTH=8, BBH=2, TH=2
    static vector<int> offset1_3({0, 1, 26, 41, 50, 59, 68, 76, 78, 80});
    int off1_3 = offset1_3[P];
    // Stage 1_3 Fine enum offsets for each production mode: GGF=62, VBF=86, WH= 19, QQ2ZH=19, GG2ZH=19, TTH=8, BBH=2,
    // TH=3
    static vector<int> offset1_3_fine({0, 1, 63, 149, 168, 187, 206, 214, 216, 219});
    int off1_3_fine = offset1_3_fine[P];

    hist_stage1_2_pTjet25->fill(cat.stage1_2_cat_pTjet25GeV % 100 + off1_2);
    hist_stage1_2_pTjet30->fill(cat.stage1_2_cat_pTjet30GeV % 100 + off1_2);
    hist_stage1_2_fine_pTjet25->fill(cat.stage1_2_fine_cat_pTjet25GeV % 100 + off1_2_fine);
    hist_stage1_2_fine_pTjet30->fill(cat.stage1_2_fine_cat_pTjet30GeV % 100 + off1_2_fine);
    hist_stage1_3_pTjet25->fill(cat.stage1_3_cat_pTjet25GeV % 100 + off1_3);
    hist_stage1_3_pTjet30->fill(cat.stage1_3_cat_pTjet30GeV % 100 + off1_3);
    hist_stage1_3_fine_pTjet25->fill(cat.stage1_3_fine_cat_pTjet25GeV % 100 + off1_3_fine);
    hist_stage1_3_fine_pTjet30->fill(cat.stage1_3_fine_cat_pTjet30GeV % 100 + off1_3_fine);


    // Fill histograms: variables used in the categorization
    hist_pT_Higgs->fill(cat.higgs.pT());
    hist_y_Higgs->fill(cat.higgs.rapidity());
    hist_pT_V->fill(cat.V.pT());

    hist_Njets25->fill(cat.jets25.size());
    hist_Njets30->fill(cat.jets30.size());

    hist_isZ2vv->fill(cat.isZ2vvDecay);

    // Jet variables. Use jet collection with pT threshold at 30 GeV
    if (cat.jets30.size()) hist_pT_jet1->fill(cat.jets30[0].pt());
    if (cat.jets30.size() >= 2) {
      const FourMomentum &j1 = cat.jets30[0].momentum(), &j2 = cat.jets30[1].momentum();
      hist_deltay_jj->fill(std::abs(j1.rapidity() - j2.rapidity()));
      hist_dijet_mass->fill((j1 + j2).mass());
      hist_pT_Hjj->fill((j1 + j2 + cat.higgs.momentum()).pt());
      // TODO: fix dPhijj wraparound
      hist_deltaphi_jj->fill(cat.jets30[1].momentum().phi() - cat.jets30[0].momentum().phi());
    }

    if (getOption("TupleFile") != "") {
      double delta_phi_jj = -9;
      if (cat.jets30.size() >= 2) delta_phi_jj = cat.jets30[1].momentum().phi() - cat.jets30[0].momentum().phi();
      m_ntuple << "- event : " << event.genEvent()->event_number() << endl;
      m_ntuple << "  stage12_pt30 : " << (cat.stage1_2_cat_pTjet30GeV % 100 + off1_2) << endl;
      m_ntuple << "  pTH : " << cat.higgs.pT() << endl;
      m_ntuple << "  delta_phi_jj : " << delta_phi_jj << endl;
    }
  }

  void printClassificationSummary() {
    MSG_INFO(" ====================================================== ");
    MSG_INFO("      Higgs Template X-Sec Categorization Tool          ");
    MSG_INFO("                Status Code Summary                     ");
    MSG_INFO(" ====================================================== ");
    bool allSuccess = (numEvents() == m_errorCount[STXS::SUCCESS]);
    if (allSuccess)
      MSG_INFO("     >>>> All " << m_errorCount[STXS::SUCCESS] << " events successfully categorized!");
    else {
      MSG_INFO("     >>>> " << m_errorCount[STXS::SUCCESS] << " events successfully categorized");
      MSG_INFO("     >>>> --> the following errors occured:");
      MSG_INFO("     >>>> " << m_errorCount[STXS::PRODMODE_DEFINED] << " had an undefined Higgs production mode.");
      MSG_INFO("     >>>> " << m_errorCount[STXS::MOMENTUM_CONSERVATION] << " failed momentum conservation.");
      MSG_INFO("     >>>> " << m_errorCount[STXS::HIGGS_IDENTIFICATION] << " failed to identify a valid Higgs boson.");
      MSG_INFO("     >>>> " << m_errorCount[STXS::HS_VTX_IDENTIFICATION]
                            << " failed to identify the hard scatter vertex.");
      MSG_INFO("     >>>> " << m_errorCount[STXS::VH_IDENTIFICATION] << " VH: to identify a valid V-boson.");
      MSG_INFO("     >>>> " << m_errorCount[STXS::TOP_W_IDENTIFICATION]
                            << " failed to identify valid Ws from top decay.");
    }
    MSG_INFO(" ====================================================== ");
    MSG_INFO(" ====================================================== ");
  }

  void finalize() {
    printClassificationSummary();
    std::cout << "crossSection()  " << crossSection() << std::endl;
    std::cout << "sumOfWeights()  " << sumOfWeights() << std::endl;
    std::cout << "numEvents()     " << numEvents() << std::endl;

    if (getOption("NTUPLE") != "")
      m_ntuple.close();

    double sf = 1.0 / (numEvents() * 1.0);
    for (auto hist : {hist_stage0, hist_stage1_2_pTjet25, hist_stage1_2_pTjet30, hist_stage1_2_fine_pTjet25,
                      hist_stage1_2_fine_pTjet30, hist_stage1_3_pTjet25, hist_stage1_3_pTjet30, hist_stage1_3_fine_pTjet25,
                      hist_stage1_3_fine_pTjet30, hist_Njets25, hist_Njets30, hist_pT_Higgs, hist_y_Higgs, hist_pT_V,
                      hist_pT_jet1, hist_deltay_jj, hist_dijet_mass, hist_pT_Hjj, hist_deltaphi_jj, hist_isZ2vv}) {
      scale(hist, sf);
      // Analysis::normalize(hist, Analysis::crossSection());
    }
  }

  /*
   *  initialize histograms
   */

  void initializeHistos() {
    book(hist_stage0, "STXS_stage0", 20, 0, 20);
    book(hist_stage1_2_pTjet25, "STXS_stage1_2_pTjet25", 57, 0, 57);
    book(hist_stage1_2_pTjet30, "STXS_stage1_2_pTjet30", 57, 0, 57);
    book(hist_stage1_2_fine_pTjet25, "STXS_stage1_2_fine_pTjet25", 113, 0, 113);
    book(hist_stage1_2_fine_pTjet30, "STXS_stage1_2_fine_pTjet30", 113, 0, 113);
    book(hist_stage1_3_pTjet25, "STXS_stage1_3_pTjet25", 80, 0, 80);
    book(hist_stage1_3_pTjet30, "STXS_stage1_3_pTjet30", 80, 0, 80);
    book(hist_stage1_3_fine_pTjet25, "STXS_stage1_3_fine_pTjet25", 219, 0, 219);
    book(hist_stage1_3_fine_pTjet30, "STXS_stage1_3_fine_pTjet30", 219, 0, 219);
    book(hist_pT_Higgs, "pT_Higgs", 80, 0, 400);
    book(hist_y_Higgs, "y_Higgs", 80, -4, 4);
    book(hist_pT_V, "pT_V", 80, 0, 400);
    book(hist_pT_jet1, "pT_jet1", 80, 0, 400);
    book(hist_deltay_jj, "deltay_jj", 50, 0, 10);
    book(hist_dijet_mass, "m_jj", 50, 0, 2000);
    book(hist_pT_Hjj, "pT_Hjj", 50, 0, 250);
    //TODO: fix range when wraparound is sorted
    book(hist_deltaphi_jj, "deltaphi_jj", 50, -7, 7);
    book(hist_Njets25, "Njets25", 10, 0, 10);
    book(hist_Njets30, "Njets30", 10, 0, 10);
    book(hist_isZ2vv, "isZ2vv", 2, 0, 2);
  }
  /// @}

  /*
   *    initialize private members used in the classification procedure
   */

 private:
  double m_sumw;
  STXS::HiggsProdMode m_HiggsProdMode;
  std::map<STXS::ErrorCode, size_t> m_errorCount;
  Histo1DPtr hist_stage0;
  Histo1DPtr hist_stage1_2_pTjet25, hist_stage1_2_pTjet30;
  Histo1DPtr hist_stage1_2_fine_pTjet25, hist_stage1_2_fine_pTjet30;
  Histo1DPtr hist_stage1_3_pTjet25, hist_stage1_3_pTjet30;
  Histo1DPtr hist_stage1_3_fine_pTjet25, hist_stage1_3_fine_pTjet30;
  Histo1DPtr hist_pT_Higgs, hist_y_Higgs;
  Histo1DPtr hist_pT_V, hist_pT_jet1;
  Histo1DPtr hist_deltay_jj, hist_dijet_mass, hist_pT_Hjj, hist_deltaphi_jj;
  Histo1DPtr hist_Njets25, hist_Njets30;
  Histo1DPtr hist_isZ2vv;
  ofstream m_ntuple;
};

// the PLUGIN only needs to be decleared when running standalone Rivet
// and causes compilation / linking issues if included in Athena / RootCore
// check for Rivet environment variable RIVET_ANALYSIS_PATH
//#ifdef RIVET_ANALYSIS_PATH
// The hook for the plugin system
DECLARE_RIVET_PLUGIN(HiggsTemplateCrossSections);
//#endif

}  // namespace Rivet

#endif

