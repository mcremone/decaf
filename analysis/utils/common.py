from coffea.util import save
import numpy as np
import os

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

def passJetVetoMap(j, mu, tightid, year='2024'):
    """
    j: AK4 jets, mu: muons, tightid: per-jet mask of the tight jet ID.
    Returns one boolean per event, True if the event passes the veto.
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
## Soft-drop mass
## https://cms-jme-jmar.docs.cern.ch/recommendations/jet-mass/
## JME recommendation, all eras: apply the AK4 energy scale and resolution
## corrections to both soft-drop subjets, then take the invariant mass of their
## sum. No further mass scale or resolution correction is needed. The mass
## follows the energy scale and resolution variations when it is recomputed from
## the varied subjets. Residual uncertainties (not applied here): 1% on the mass
## scale and 2% on the mass resolution; provisional for 2024.
## Validated for 50 <= mSD < 300 GeV and AK8 pT >= 100 GeV.
## To be called in the processor, with subjets that carry the final corrections.

def getSoftDropMass(fj, subjets):
    """
    fj: AK8 jets, subjets: the SubJet collection of the same events.
    Returns the soft-drop mass per AK8 jet (0 if the jet has no subjets).
    """
    import awkward as ak
    import numpy as np

    nsub = ak.num(subjets, axis=1)
    px, py, pz, energy = 0., 0., 0., 0.
    for idx in [fj.subJetIdx1, fj.subJetIdx2]:
        idx = ak.values_astype(idx, np.int64)
        # A negative or out-of-range index means that the subjet is not available
        sj = subjets[ak.mask(idx, (idx >= 0) & (idx < nsub))]
        p = sj.pt*np.cosh(sj.eta)
        px = px + ak.fill_none(sj.pt*np.cos(sj.phi), 0.)
        py = py + ak.fill_none(sj.pt*np.sin(sj.phi), 0.)
        pz = pz + ak.fill_none(sj.pt*np.sinh(sj.eta), 0.)
        energy = energy + ak.fill_none(np.sqrt(sj.mass**2 + p**2), 0.)

    return np.sqrt(np.maximum(energy**2 - px**2 - py**2 - pz**2, 0.))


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
    
common = {}
common['sigmoid'] = sigmoid
common['passJetVetoMap'] = passJetVetoMap
common['passPileupJetID'] = passPileupJetID
common['getSoftDropMass'] = getSoftDropMass
common['btagWPs'] = btagWPs
path = "decaf/analysis/data/" if "srv" in os.getcwd() else "data/"   ### to make it run with coffea4bees
save(common, f'{path}/common.coffea')
