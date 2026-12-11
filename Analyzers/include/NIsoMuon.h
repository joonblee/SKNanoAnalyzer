#ifndef NIsoMuon_h
#define NIsoMuon_h

#include "AnalyzerCore.h"
#include "correction.h"

#include <array>
#include <memory>

class NIsoMuon : public AnalyzerCore {
public:
    NIsoMuon();
    ~NIsoMuon();

    void initializeAnalyzer();
    void executeEvent();
    // Filled from parent-sample metadata for both skimmed and unskimmed data.
    TString run3DataReconstruction;

private:
    // NIsoMuon efficiency modes patch 20260819_v2
    enum class AnalysisMode {
        NIsoDimuon,
        MuonIDEfficiency,
        TriggerEfficiency
    };

    enum class Category {
        BJet,
        LightJet
    };

    enum class DileptonSign {
        OS,
        SS
    };

    enum class ExperimentalSyst {
        Central,
        JetResUp,
        JetResDown,
        JetEnUp,
        JetEnDown,
        MuonEnUp,
        MuonEnDown,
        MuonIDSFUp,
        MuonIDSFDown,
        MuonTriggerSFUp,
        MuonTriggerSFDown,
        PUUp,
        PUDown,
        BTagUp,
        BTagDown
    };

    AnalysisMode analysisMode;
    bool runSyst;
    bool runXSecSyst;
    bool runCutflow = false;
    bool runJetVetoStudy = false;
    bool runJMEReview = false;
    bool runJetFractionStudy = false;
    bool runNoiseFilterEfficiency = false;
    bool checkJESTotal = false;
    int checkedStoredEcalTree = -1;
    bool PassNIsoRun3NoiseFilters();
    void FillJetFractions(const TString &prefix, const Jet &jet, double weight);
    void FillReviewCandidate(const TString &region, const TString &state,
                             const Jet &dimuon, const Jet *tag, double weight, bool probe);

    RVec<TString> highPtMuonTriggers;
    RVec<TString> triggerSFCoveredPaths;
    RVec<TString> highPtEfficiencyTriggers;
    RVec<TString> isolatedMuonTriggers;
    bool fiducialEvent = false;
    float truthDimuonPt = 0.f;
    float truthDimuonJetDR = -1.f;

    void FillRecoCutflow(int step);
    void FillFiducialTruth(const RVec<Gen> &particles, const RVec<GenJet> &jets);
    void FillFiducialReco(float dimuonMass, float weight, float lumi);
    void FillTruthMap(const TString &name, float weight);

    TString run2TriggerSFKey;
    std::unique_ptr<correction::CorrectionSet> run3MuonZCorrections; //!
    std::unique_ptr<correction::CorrectionSet> run3HighPtMuonCorrections; //!
    float deepJetMediumWP;
    float deepJetLooseWP;

    void ConfigureTriggers();
    void ConfigureMuonScaleFactors();
    void AddTriggerIfAvailable(const TString &name, bool coveredByTriggerSF);

    void RunVariation(
        const Event &ev,
        const RVec<Muon> &allMuons,
        const RVec<Jet> &allJets,
        const RVec<GenJet> &allGenJets,
        ExperimentalSyst syst,
        const TString &systSuffix,
        float theoryWeight = 1.0,
        const TString &jesSource = "total"
    );

    bool FindCandidate(
        Category category,
        DileptonSign sign,
        const RVec<Muon> &muons,
        const RVec<Jet> &allJets,
        const RVec<Jet> &tagJets,
        Muon &leadingMuon,
        Muon &subleadingMuon,
        Jet &dimuonJet,
        Jet &tagJet
    ) const;

    bool PassDileptonSign(
        DileptonSign sign,
        const Muon &muon1,
        const Muon &muon2
    ) const;

    float CalculateWeight(
        const Event &ev,
        Category category,
        ExperimentalSyst syst,
        const RVec<Muon> &selectedMuons,
        const RVec<Jet> &eligibleJets,
        const Jet &tagJet,
        float theoryWeight
    );

    float CalculateMuonIDSF(
        const RVec<Muon> &muons,
        ExperimentalSyst syst
    ) const;

    float CalculateMuonTriggerSF(
        const Event &ev,
        const Muon &leadingMuon,
        ExperimentalSyst syst
    ) const;

    float CalculateBTagWeight(
        const RVec<Jet> &jets,
        JetTagging::JetFlavTaggerWP workingPoint,
        ExperimentalSyst syst
    );

    float CalculateEfficiencyWeight(const Event &ev);

    bool MatchMuonToTriggerBit(
        const Muon &muon,
        const RVec<TrigObj> &triggerObjects,
        int bit,
        float minimumObjectPt
    ) const;

    bool MatchMuonToIsolatedTriggerObject(
        const Muon &muon,
        const RVec<TrigObj> &triggerObjects
    ) const;

    bool MatchMuonToHighPtTriggerObject(
        const Muon &muon,
        const RVec<TrigObj> &triggerObjects
    ) const;

    float IsolatedTagPtThreshold() const;
    TString EfficiencyBinTag(const Muon &probe) const;

    void RunMuonIDEfficiency(
        const Event &ev,
        const RVec<Muon> &allMuons,
        const RVec<Jet> &allJets,
        const RVec<TrigObj> &triggerObjects
    );

    void RunTriggerEfficiency(
        const Event &ev,
        const RVec<Muon> &allMuons,
        const RVec<Jet> &allJets,
        const RVec<TrigObj> &triggerObjects
    );

    float ReadTheoryWeight(const TString &kind, int index) const;

    static TString CategoryName(Category category);
    static TString SignName(DileptonSign sign);
};

#endif
