from coffea.util import save
import numpy as np
import os
import correctionlib

def sigmoid(x,a,b,c,d):
    """
    Sigmoid function for trigger turn-on fits.
    f(x) = c + (d-c) / (1 + np.exp(-a * (x-b)))
    """
    return c + (d-c) / (1 + np.exp(-a * (x-b)))


#########
## Jet veto map
## https://cms-jerc.web.cern.ch/Recommendations/#jet-veto-maps
## Event selection: events with at least one jet inside a vetoed region are
## rejected, in data and simulation. To be called on jets with the final energy
## corrections applied.
## Jet selection as in the Run 3 mono-jet analysis (AN-2023/206): pT > 15 GeV,
## tight jet ID, (neEmEF + chEmEF) < 0.9, no PF muon within dR < 0.2.

## The file is read here, once, when this script is executed: the map is stored inside
## common.coffea with the function, and nothing is read when the processor runs.

jetvetomaps = {
    '2024': correctionlib.CorrectionSet.from_file(
        '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15/latest/jetvetomaps.json.gz'
    )['Summer24Prompt24_RunBCDEFGHI_V1'],
}

def passJetVetoMap(j, mu, tightid, year='2024'):
    """
    j: AK4 jets, mu: muons, tightid: per-jet mask of the tight jet ID.
    Returns one boolean per event, True if the event passes the veto.
    """
    import awkward as ak
    import numpy as np

    vetomap = jetvetomaps[year]

    counts = ak.num(j, axis=1)
    # The map is defined for |eta| < 5.191 and |phi| < pi.
    eta = np.clip(np.asarray(ak.flatten(j.eta, axis=1)).astype(np.float64), -5.19, 5.19)
    phi = np.clip(np.asarray(ak.flatten(j.phi, axis=1)).astype(np.float64), -3.1415, 3.1415)
    inmap = ak.unflatten(np.asarray(vetomap.evaluate('jetvetomap', eta, phi)) > 0, counts)

    pfmu = mu[mu.isPFcand]
    vetojet = (
        (j.pt > 15)
        & tightid
        & ((j.neEmEF + j.chEmEF) < 0.9)
        & ak.all(j.metric_table(pfmu) > 0.2, axis=2)
        & inmap
        )

    return ~ak.any(vetojet, axis=1)


#########
## Pileup jet ID
## https://cms-jme-jmar.docs.cern.ch/recommendations/pileup/pileup_jet_id/
## Run 3 (AK4 PUPPI): Jet_puIdDisc in NanoAODv15 stores the 133X Winter24
## PuppiV18 discriminator, but working points and scale factors are still in
## progress and the Run 2 CHS prescription must not be used.
## When available: apply to JEC-corrected AK4 jets with pT < 50 GeV only, with
## the same working point in data and simulation.
## To be called in the processor, on jets with the final energy corrections applied.


def passPileupJetID(j, year='2024'):

    # PLACEHOLDER: no working point is available for 2024, so every jet passes.
    # Set the threshold on Jet_puIdDisc here once JME provides it.
    wp = {
        '2024': None,
    }
    if wp[year] is None:
        return (j.pt > -1)

    return (j.pt >= 50) | (j.puIdDisc > wp[year])


#########
## BTag wp
## 2024 (Summer24): only the UParTAK4 tagger is supported by BTV.
## https://btv-wiki.docs.cern.ch/ScaleFactors/Run3Summer24/
## Applied to Jet_btagUParTAK4B in NanoAODv15.

upartak4WPs = {
    '2024': {
        'loose'  : 0.0246,
        'medium' : 0.1272,
        'tight'  : 0.4648,
        'xtight' : 0.6298,
        'xxtight': 0.9739
    },
}

btagWPs = {
    'upartak4': upartak4WPs
}


#########
## Top tagging wp
## 2024 (Summer24): GloParT (v3) working points from JME, read from toptagging.json.gz
## (in the folder add-GloParT3-WPs, not in latest), correction globalParT3_TopvsQCD_wp_values.
## Mass-decorrelated discriminant, to be computed from NanoAODv15 as
## (FatJet_globalParT3_TopbWqq + FatJet_globalParT3_TopbWq) / (FatJet_globalParT3_TopbWqq + FatJet_globalParT3_TopbWq + FatJet_globalParT3_QCD)
## Defined at fixed QCD mistag rate in simulation (Pythia pT-binned QCD), for AK8 PUPPI
## jets with 400 < pT < 600 GeV and 90 < mSD < 250 GeV:
##   loose  (L_wp2): 5% mistag,   88.6% efficiency for fully and semi-merged top quarks (Powheg ttbar)
##   medium (M_wp2): 1% mistag,   64.9% efficiency
##   tight  (T_wp2): 0.1% mistag, 29.9% efficiency

## The file is read here, once, when this script is executed: the values are stored inside
## common.coffea as plain numbers, and nothing is read when the processor runs.

glopart3_wp_values = {
    '2024': correctionlib.CorrectionSet.from_file(
        '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15/add-GloParT3-WPs/toptagging.json.gz'
    )['globalParT3_TopvsQCD_wp_values'],
}

glopart3WPs = {
    year: {
        'loose'  : values.evaluate('L_wp2'),
        'medium' : values.evaluate('M_wp2'),
        'tight'  : values.evaluate('T_wp2')
    } for year, values in glopart3_wp_values.items()
}

toptagWPs = {
    'glopart3': glopart3WPs
}

common = {}
common['sigmoid'] = sigmoid
common['passJetVetoMap'] = passJetVetoMap
common['passPileupJetID'] = passPileupJetID
common['btagWPs'] = btagWPs
common['toptagWPs'] = toptagWPs
path = "decaf/analysis/data/" if "srv" in os.getcwd() else "data/"   ### to make it run with coffea4bees
save(common, f'{path}/common.coffea')
