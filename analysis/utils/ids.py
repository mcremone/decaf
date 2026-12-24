import numpy as np
from coffea.util import save
import awkward as ak
import os

######
## Electron
## Electron_cutBased in NanoAODv15: cut-based ID RunIII Winter22 V1
## (0:fail, 1:veto, 2:loose, 3:medium, 4:tight)
## https://egammapog.docs.cern.ch/Run3/Run3_ElecutBasedID/
## https://twiki.cern.ch/twiki/bin/view/CMS/CutBasedElectronIdentificationRun3
## The impact parameter cuts are not part of the ID. EGM recommends the baseline
## values used below (barrel: d0 < 0.05, dz < 0.10; endcap: d0 < 0.10, dz < 0.20)
## and notes that the ID scale factors do not include them.
## Working points and thresholds follow the Run 3 mono-jet analysis (AN-2023/206):
## veto ID with pT > 10 GeV to reject events, tight ID with pT > 40 GeV for control regions.
######


def isLooseElectron(e):
    
    mask = (
        (e.pt > 10)
        & (abs(e.eta+e.deltaEtaSC) < 1.4442)
        & (abs(e.dxy) < 0.05)
        & (abs(e.dz) < 0.1)
        & (e.cutBased >= 1)
    ) | (
        (e.pt > 10)
        & (abs(e.eta+e.deltaEtaSC) > 1.5660)
        & (abs(e.eta+e.deltaEtaSC) < 2.5)
        & (abs(e.dxy) < 0.1)
        & (abs(e.dz) < 0.2)
        & (e.cutBased >= 1)
    )
    
    return mask


def isTightElectron(e):
    
    mask = (
        (e.pt > 40)
        & (abs(e.eta+e.deltaEtaSC) < 1.4442)
        & (abs(e.dxy) < 0.05)
        & (abs(e.dz) < 0.1)
        & (e.cutBased == 4)
    ) | (
        (e.pt > 40)
        & (abs(e.eta+e.deltaEtaSC) > 1.5660)
        & (abs(e.eta+e.deltaEtaSC) < 2.5)
        & (abs(e.dxy) < 0.1)
        & (abs(e.dz) < 0.2)
        & (e.cutBased == 4)
    )
    
    return mask


#######
## Muon
## ID and isolation working points (unchanged between Run 2 UL and Run 3):
## https://muon-wiki.docs.cern.ch/guidelines/recommendations/
## PF isolation (dR = 0.4, delta-beta corrected): Loose < 0.25, Tight < 0.15.
## The tight ID loses efficiency above pT ~ 200 GeV, where MUO recommends the
## high-pT ID instead.
## Thresholds follow the Run 3 mono-jet analysis (AN-2023/206):
## loose muons with pT > 10 GeV to reject events, tight muons with pT > 20 GeV for control regions.
#######


def isLooseMuon(mu):
    
    mask = (mu.pt > 10) & (abs(mu.eta) < 2.4) & mu.looseId & (mu.pfRelIso04_all < 0.25)
    
    return mask


def isTightMuon(mu):
    
    mask = (mu.pt > 20) & (abs(mu.eta) < 2.4) & mu.tightId & (mu.pfRelIso04_all < 0.15)
    
    return mask


def isSoftMuon(mu):
    
    mask = (mu.pt > 5) & (abs(mu.eta) < 2.4) & mu.tightId & (mu.pfRelIso04_all > 0.15)
    
    return mask


######
## Tau
## https://tau-wiki.docs.cern.ch/Corrections/
## https://twiki.cern.ch/twiki/bin/viewauth/CMS/TauIDRecommendationForRun3
## Recommended: DeepTau2018v2p5, pT > 20 GeV, |eta| < 2.5, |dz| < 0.2,
## decayModeFindingNewDMs with decay modes 5 and 6 rejected.
##
## From 2024 the NanoAOD Tau collection is the unified one (HPS taus plus taus
## seeded by CHS and PUPPI jets), so decayModeFindingNewDMs is no longer
## guaranteed by the NanoAOD preselection and is required here.
##
## In NanoAODv15 the working points are stored as counters, not bit masks:
## Tau_idDeepTau2018v2p5VSjet and Tau_idDeepTau2018v2p5VSe:
## 1 = VVVLoose, 2 = VVLoose, 3 = VLoose, 4 = Loose,
## 5 = Medium, 6 = Tight, 7 = VTight, 8 = VVTight
## Tau_idDeepTau2018v2p5VSmu:
## 1 = VLoose, 2 = Loose, 3 = Medium, 4 = Tight
## The Loose VSjet working point is used, as in the Run 3 mono-jet analysis (AN-2023/206).
######


def isLooseTau(tau):

    mask = (
        (tau.pt > 20)
        & (abs(tau.eta) < 2.5)
        & (abs(tau.dz) < 0.2)
        & tau.idDecayModeNewDMs
        & ~(tau.decayMode == 5)
        & ~(tau.decayMode == 6)
        #& (tau.idDeepTau2018v2p5VSe >= 2)
        & (tau.idDeepTau2018v2p5VSjet >= 4)
        #& (tau.idDeepTau2018v2p5VSmu >= 1)
    )

    return mask


######
## Photon
## https://egammapog.docs.cern.ch/Run3/Run3_phoCutBasedID/
## Photon_cutBased in NanoAODv15: cut-based ID RunIII Winter22 V1
## (0:fail, 1:loose, 2:medium, 3:tight)
## Note: Photon IDs are integers, not bit masks
## EGM asks for dedicated efficiency and scale factor studies when the
## standard ID is used for photons with pT > 200 GeV.
######


def isLoosePhoton(pho):
    
    mask = (
        (pho.pt > 20)
        & ~((abs(pho.eta) > 1.4442) & (abs(pho.eta) < 1.5660))
        & (abs(pho.eta) < 2.5)
        & (pho.cutBased >= 1)
    )
    
    return mask&(pho.electronVeto)


def isTightPhoton(pho):
    
    mask = (pho.pt > 230) & (pho.cutBased == 3)
    
    return mask&(pho.isScEtaEB)&(pho.electronVeto) #tight photons are barrel only


######
## Fatjet
## https://twiki.cern.ch/twiki/bin/view/CMS/JetID13TeVUL
## Tight working point including lepton veto (TightLepVeto)
######


def isGoodAK15(fj):
    
    mask = (fj.pt > 160) & (abs(fj.eta) < 2.4) & ((fj.jetId & 2) == 2)
    
    return mask


######
## Jet
## https://twiki.cern.ch/twiki/bin/view/CMS/JetID13TeVUL
## Tight working point including lepton veto (TightLepVeto)
##
## For Jet ID flags, bit1 is Loose (always false in 2017 since it does not
## exist), bit2 is Tight, bit3 is TightLepVeto. The POG recommendation is to
## use Tight Jet ID as the standard Jet ID.
######
## PileupJetID
## https://twiki.cern.ch/twiki/bin/view/CMS/PileupJetIDUL
## Using Loose Pileup ID
##
## Note: There is a bug in 2016 UL in which bit values for Loose and Tight Jet
## Pileup IDs are accidentally flipped relative to 2017 UL and 2018 UL.
##
## For 2016 UL,
## Jet_puId = (passtightID*4 + passmediumID*2 + passlooseID*1).
##
## For 2017 UL and 2018 UL,
## Jet_puId = (passlooseID*4 + passmediumID*2 + passtightID*1).
######


def passJetID(jets, key, year='2024'):
    """
    Jet ID for NanoAODv15, where Jet_jetId and FatJet_jetId are no longer stored.
    Evaluated from the JME correctionlib file, as recommended in
    https://cms-jme-jmar.docs.cern.ch/recommendations/jet-identification/
    key: AK4PUPPI_Tight, AK4PUPPI_TightLeptonVeto, AK8PUPPI_Tight, AK8PUPPI_TightLeptonVeto
    """
    import awkward as ak
    import numpy as np
    import correctionlib

    files = {
        '2024': '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15/latest/jetid.json.gz',
    }
    jet_id = correctionlib.CorrectionSet.from_file(files[year])[key]

    counts = ak.num(jets, axis=1)
    def flat(x, dtype):
        return np.asarray(ak.flatten(x, axis=1)).astype(dtype)
    variables = {
        "eta": flat(jets.eta, np.float64),
        "chHEF": flat(jets.chHEF, np.float64),
        "neHEF": flat(jets.neHEF, np.float64),
        "chEmEF": flat(jets.chEmEF, np.float64),
        "neEmEF": flat(jets.neEmEF, np.float64),
        "muEF": flat(jets.muEF, np.float64),
        "chMultiplicity": flat(jets.chMultiplicity, np.float64),
        "neMultiplicity": flat(jets.neMultiplicity, np.float64),
        "multiplicity": flat(jets.chMultiplicity, np.float64) + flat(jets.neMultiplicity, np.float64),
    }
    passed = jet_id.evaluate(*(variables[input_.name] for input_ in jet_id.inputs))
    return ak.unflatten(np.asarray(passed) > 0.5, counts)


def isGoodAK8(fj, year='2024'):

    # Object-level threshold only; the 450 GeV requirement of the boosted
    # category belongs to the event selection.
    mask = (fj.pt > 200) & (abs(fj.eta) < 2.4) & passJetID(fj, 'AK8PUPPI_Tight', year)

    return mask


def isGoodAK4(j, year):

    # NanoAODv15: AK4 jets are PUPPI jets, so no pileup jet ID is applied.
    # Acceptance, jet ID and the two energy-fraction requirements follow the
    # Run 3 mono-jet analysis (AN-2023/206); the pT threshold is our own.
    mask = (
        (j.pt > 30)
        & (abs(j.eta) < 2.5)
        & passJetID(j, 'AK4PUPPI_Tight', year)
        & (j.muEF < 0.1)
        & (j.chEmEF < 0.4)
        )

    return mask


def isCleanLeadingAK4(j):

    # Requirements on the leading AK4 jet against non-collision backgrounds,
    # as in the Run 3 mono-jet analysis (AN-2023/206).
    mask = (j.chHEF > 0.1) & (j.neHEF < 0.8)

    return mask


def isVetoMapJet(j, mu, year='2024'):
    """
    Jets inside the regions of the JME jet veto map. Events with at least one
    such jet are to be rejected, in data and simulation.
    https://cms-jerc.web.cern.ch/Recommendations/#jet-veto-maps
    Jet selection as in the Run 3 mono-jet analysis (AN-2023/206): pT > 15 GeV,
    tight jet ID, (neEmEF + chEmEF) < 0.9, no PF muon within dR < 0.2.
    """
    import awkward as ak
    import numpy as np
    import correctionlib

    files = {
        '2024': '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15/latest/jetvetomaps.json.gz',
    }
    maps = {
        '2024': 'Summer24Prompt24_RunBCDEFGHI_V1',
    }
    vetomap = correctionlib.CorrectionSet.from_file(files[year])[maps[year]]

    counts = ak.num(j, axis=1)
    # The map is defined for |eta| < 5.191 and |phi| < pi.
    eta = np.clip(np.asarray(ak.flatten(j.eta, axis=1)).astype(np.float64), -5.19, 5.19)
    phi = np.clip(np.asarray(ak.flatten(j.phi, axis=1)).astype(np.float64), -3.1415, 3.1415)
    inmap = ak.unflatten(np.asarray(vetomap.evaluate('jetvetomap', eta, phi)) > 0, counts)

    pfmu = mu[mu.isPFcand]
    mask = (
        (j.pt > 15)
        & passJetID(j, 'AK4PUPPI_Tight', year)
        & ((j.neEmEF + j.chEmEF) < 0.9)
        & ak.all(j.metric_table(pfmu) > 0.2, axis=2)
        & inmap
        )

    return mask

def isSoftAK4(j, year):

    def puId_cut_low_pt(jet_pt):
        puId = (0.85-0.7)*(jet_pt-30)/(30-8) + 0.85
        return puId

    mask = (
        (j.pt > 15) 
        & (abs(j.eta) < 2.4) 
        & ((j.jetId & 2) == 2)
        & (j.puIdDisc > puId_cut_low_pt(j.pt))
        )

    return (mask&~(j.pt > 30))|isGoodAK4(j, year)


######
## HEM
######


def isHEMJet(j):

    mask = (j.pt > 30) & (j.eta > -3.0) & (j.eta < -1.3) & (j.phi > -1.57) & (j.phi < -0.87)
    return mask


ids = {}
ids["isLooseElectron"] = isLooseElectron
ids["isTightElectron"] = isTightElectron
ids["isLooseMuon"] = isLooseMuon
ids["isTightMuon"] = isTightMuon
ids["isSoftMuon"] = isSoftMuon
ids["isLooseTau"] = isLooseTau
ids["isLoosePhoton"] = isLoosePhoton
ids["isTightPhoton"] = isTightPhoton
ids["isGoodAK4"] = isGoodAK4
ids["isCleanLeadingAK4"] = isCleanLeadingAK4
ids["isVetoMapJet"] = isVetoMapJet
ids["isSoftAK4"] = isSoftAK4
ids["isGoodAK15"] = isGoodAK15
ids["isGoodAK8"] = isGoodAK8
ids["passJetID"] = passJetID
ids["isHEMJet"] = isHEMJet
path = "decaf/analysis/data/" if "srv" in os.getcwd() else "data/"   ### to make it run with coffea4bees
save(ids, f"{path}/ids.coffea")
