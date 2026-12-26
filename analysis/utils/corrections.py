#! /usr/bin/env python
import correctionlib
import os
import awkward as ak

import numpy as np
from coffea.jetmet_tools import CorrectionLibJECStack, CorrectedJetsFactory, CorrectedMETFactory
from coffea.jetmet_tools.correctionlib_adapters import CorrectionLibJEC, CorrectionLibJUNC, CorrectionLibJER

from coffea.util import save, load
import json

import hist

path = "decaf/analysis/data/" if "srv" in os.getcwd() else "data/"   ### to make it run with coffea4bees

###
# Central POG corrections (correctionlib JSON) on CVMFS:
# https://cms-analysis-corrections.docs.cern.ch/
###

pog_campaign = {
    '2024': 'Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15',
}
# Label of the data-taking period inside the EGM files
egm_year = {
    '2024': '2024Prompt',
}

def pog_file(pog, year, filename, version='latest'):
    return f'/cvmfs/cms-griddata.cern.ch/cat/metadata/{pog}/{pog_campaign[year]}/{version}/{filename}'

###
# Every input file is read here, once, when this script is executed. The functions below only use
# the objects loaded at that point, which are stored with them inside corrections.coffea: nothing
# is read from CVMFS or from this repository when the processor runs.
# Consequence: corrections.coffea has to be produced again whenever one of the input files changes.
# The only exception are the b-tagging efficiency maps, which are produced by the processor itself
# and are read when the processor is created (see BTagCorrector).
###

def flat(x):
    return np.asarray(ak.flatten(x)).astype(np.float64), ak.num(x)

###
# MET trigger scale factor
# Triggers: PFMETNoMu120_PFMHTNoMu120_IDTight (with and without PFHT60).
# Measured by the Run 3 mono-jet analysis (AN-2023/206) as a function of the missing
# transverse momentum computed without muons (the recoil in the muon control regions),
# from 160 to 600 GeV. Source and version: data/jsons/README.md
###

met_trig_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(f"{path}/jsons/METNoMu_trigger_sf_2024.json"),
}

def get_met_trig_weight(year, met, variation="central"):
    met = np.asarray(ak.fill_none(met, 0.)).astype(np.float64)

    return met_trig_evaluator[year]["sf"].evaluate(year, variation, met)

####
# Electron ID scale factor
# https://egammapog.docs.cern.ch/Run3/Run3_ID/
# electron.json.gz, correction "Electron-ID-SF"; eta is the supercluster eta, pt >= 10 GeV.
# Working points: Veto, Loose, Medium, Tight (cut-based RunIII Winter22 V1).
# "Loose" electrons in this analysis are the ones used to reject events: Veto working point.
# The impact-parameter cuts applied in ids.py are not covered by these scale factors (EGM).
####

# electron.json.gz is used for the ID and for the reconstruction scale factors
ele_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(pog_file('EGM', '2024', 'electron.json.gz')),
}

def get_ele_id_sf(year, wp, eta, pt, valtype="sf"):
    evaluator = ele_evaluator[year]

    flateta, counts = flat(eta)
    flatpt, _ = flat(ak.where((pt<10.), ak.full_like(pt,10.), pt))

    weight = evaluator["Electron-ID-SF"].evaluate(egm_year[year], valtype, wp, flateta, flatpt)

    return ak.unflatten(weight, counts=counts)

def get_ele_loose_id_sf (year, eta, pt):
    return get_ele_id_sf(year, "Veto", eta, pt)

def get_ele_tight_id_sf (year, eta, pt):
    return get_ele_id_sf(year, "Tight", eta, pt)


####
# Electron Trigger weight
# Triggers: Ele32_WPTight_Gsf OR Ele115_CaloIdVT_GsfTrkIdT OR Photon200.
# EGM provides central scale factors only for Ele30_WPTight_Gsf, so the ones measured by
# the Run 3 mono-jet analysis (AN-2023/206) for this trigger combination are used:
# binned in electron pT (40-1000 GeV) and supercluster eta, with the barrel-endcap gap set to 1.
# Source and version: data/jsons/README.md
####

ele_trig_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(f"{path}/jsons/electron_trigger_sf_2024.json"),
}

def get_ele_trig_weight(year, eta, pt, variation="central"):
    eta = np.asarray(ak.fill_none(eta, 0.)).astype(np.float64)
    pt = np.asarray(ak.fill_none(pt, 40.)).astype(np.float64)

    return ele_trig_evaluator[year]["sf"].evaluate(year, variation, pt, eta)


####
# Electron Reco scale factor
# electron.json.gz, correction "Electron-ID-SF", working points
# RecoBelow20 (10-20 GeV), Reco20to75 (20-75 GeV) and RecoAbove75 (> 75 GeV).
# eta is the supercluster eta.
####

def get_ele_reco_sf_below20(year, eta, pt):
    evaluator = ele_evaluator[year]

    flateta, counts = flat(eta)
    pt = ak.where((pt<10.), ak.full_like(pt,10.), pt)
    pt = ak.where((pt>19.99), ak.full_like(pt,19.99), pt)
    flatpt, _ = flat(pt)

    weight = evaluator["Electron-ID-SF"].evaluate(egm_year[year], "sf", "RecoBelow20", flateta, flatpt)
    return ak.unflatten(weight, counts=counts)


def get_ele_reco_sf_above20(year, eta, pt):
    evaluator = ele_evaluator[year]

    flateta, counts = flat(eta)
    pt = ak.where((pt<20.), ak.full_like(pt,20.), pt)
    flatpt, _ = flat(pt)

    mid  = evaluator["Electron-ID-SF"].evaluate(egm_year[year], "sf", "Reco20to75", flateta, np.clip(flatpt, 20., 74.99))
    high = evaluator["Electron-ID-SF"].evaluate(egm_year[year], "sf", "RecoAbove75", flateta, np.clip(flatpt, 75., None))
    weight = np.where(flatpt<75., mid, high)
    return ak.unflatten(weight, counts=counts)



####
# Muon ID scale factor
# https://muon-wiki.docs.cern.ch/guidelines/corrections/
# muon_Z.json.gz (medium-pT measurements on Z events), inputs: eta in [-2.4, 2.4], pt >= 10 GeV.
# MUO: systematic uncertainties correlated among data-taking periods, statistical ones uncorrelated.
####

mu_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(pog_file('MUO', '2024', 'muon_Z.json.gz')),
}

def get_mu_sf(year, key, eta, pt, valtype="nominal"):
    evaluator = mu_evaluator[year]

    flateta, counts = flat(eta)
    flateta = np.clip(flateta, -2.399, 2.399)
    flatpt, _ = flat(ak.where((pt<10.),ak.full_like(pt,10.),pt))

    weight = evaluator[key].evaluate(flateta, flatpt, valtype)

    return ak.unflatten(weight, counts=counts)

def get_mu_loose_id_sf (year, eta, pt):
    return get_mu_sf(year, "NUM_LooseID_DEN_TrackerMuons", eta, pt)

def get_mu_tight_id_sf (year, eta, pt):
    return get_mu_sf(year, "NUM_TightID_DEN_TrackerMuons", eta, pt)


####
# Muon Iso scale factor
# muon_Z.json.gz. Measured on Drell-Yan events: MUO notes they may not be representative
# of high jet multiplicity or boosted topologies.
####

def get_mu_loose_iso_sf (year, eta, pt):
    return get_mu_sf(year, "NUM_LoosePFIso_DEN_LooseID", eta, pt)

def get_mu_tight_iso_sf (year, eta, pt):
    return get_mu_sf(year, "NUM_TightPFIso_DEN_TightID", eta, pt)

###
# Muon momentum scale and resolution (Muon POG, Run 3)
# https://muon-wiki.docs.cern.ch/guidelines/corrections/ and https://muon-wiki.docs.cern.ch/code/ptcorr/
# get_mu_pt_sf returns what the processor needs to correct the muon pT: the Muon POG module
# (libs/MuonScaRe.py, copied unchanged from https://gitlab.cern.ch/cms-muonPOG/muonscarekit,
# scripts/MuonScaRe.py, commit 4d4bd9fd, 2026-06-22) and the correction set of the year.
# The module provides pt_scale (data and simulation), pt_resol (simulation), and their
# variations pt_scale_var and pt_resol_var; see scripts/apply_corrections_coffea.py there.
# Derived for tight-ID, isolated muons with 26 < pT < 200 GeV: the module leaves muons outside
# this range uncorrected. Not included: the separate high-pT (> 200 GeV) scale correction
# recommended for Run 3, and the high-pT resolution, which is work in progress for 2024.
###

# libs/ is found through PYTHONPATH, set by env.sh.
# The module is stored inside corrections.coffea, so that the processor does not need libs/ in its path.
import cloudpickle
from libs import MuonScaRe
cloudpickle.register_pickle_by_value(MuonScaRe)

mu_pt_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(pog_file('MUO', '2024', 'muon_scalesmearing.json.gz')),
}

def get_mu_pt_sf(year):
    return MuonScaRe, mu_pt_evaluator[year]


####
# PU weight
# https://twiki.cern.ch/twiki/bin/view/CMS/LumiRecommendationsRun3
# puWeights_BCDEFGHI.json.gz: derived for the full 2024 golden JSON (eras B-I)
# with the recommended 69.2 mb inelastic cross section.
####
#trueint = events.Pileup.nTrueInt
pu_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(pog_file('LUM', '2024', 'puWeights_BCDEFGHI.json.gz')),
}

def get_pu_weight(year, trueint, variation='nominal'):
    correction = {'2024': 'Collisions24_BCDEFGHI_goldenJSON'}
    weight = pu_evaluator[year][correction[year]].evaluate(np.asarray(trueint).astype(np.float64), variation)

    return weight


###
# V+jets NLO electroweak corrections
# Applied to the V+jets samples generated at NLO in QCD, as a function of the
# generator-level boson pT (150-1250 GeV). Taken from the Run 3 mono-jet analysis
# (AN-2023/206, "Higher-order reweighting for V+jets"), which uses the corrections of
# Lindert et al. (arXiv:1705.04664) and states they remain valid at 13.6 TeV.
# Source and version: data/jsons/README.md
###

nlo_ewk_evaluator = correctionlib.CorrectionSet.from_file(f"{path}/jsons/nlo_kfactor_13p6.json")

def get_nlo_ewk_weight(process, boson_pt, variation="central"):
    correction = {
        'dy': 'nlo_kfactor_ewk_ptv_zjets',
        'w':  'nlo_kfactor_ewk_ptv_wjets',
        'z':  'nlo_kfactor_ewk_ptv_zjets',
        'a':  'nlo_kfactor_ewk_ptv_gjets',
    }

    boson_pt = np.asarray(ak.fill_none(boson_pt, 0.)).astype(np.float64)

    return nlo_ewk_evaluator[correction[process]].evaluate("13p6", variation, boson_pt)



###
# b-tagging event weight (BTV POG, fixed working point scale factors, "Method 1a")
# https://btv-wiki.docs.cern.ch/PerformanceCalibration/fixedWPSFRecommendations/
# correctionlib_keys below, and the methods validate_efficiency_map and compute_btag_event_weight_multi_wp of
# BTagCorrector, are copied from the BTV example lib/btag_sf.py
# (https://gitlab.cern.ch/cms-analysis-corrections/BTV/examples, branch latest, commit 80c3d9ae, 2026-04-14),
# unchanged except for two lines, marked CHANGED.
###

# Dictionary mapping NanoAOD btag algorithm names to the corresponding keys in the correctionlib CorrectionSet
correctionlib_keys = {
    "btagUParTAK4B" : "UParTAK4",
    "btagPNetB" : "particleNet",
    "btagRobustParTAK4B" : "robustParticleTransformer",
    "btagDeepFlavB" : "deepJet"
}

# https://btv-wiki.docs.cern.ch/ScaleFactors/Run3Summer24/
# btagging.json.gz, fixed working point scale factors for UParTAK4 (the only tagger supported in Summer24):
#   UParTAK4_light  : light (udsg) jets
#   UParTAK4_mujets : b and c jets, from muon-enriched QCD events
#   UParTAK4_comb   : b and c jets, mujets combined with ttbar events. BTV: not to be used by
#                     measurements overlapping with its ttbar phase space (e-mu >= 2 jets, e/mu == 4 jets).
# The single-lepton control regions of this analysis overlap with that phase space,
# so the mujets scale factors are used for b and c jets.
# Uncertainties: up/down_correlated (systematic) and up/down_uncorrelated (statistical)
# are to be correlated/decorrelated between data-taking years.
btag_sf_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(pog_file('BTV', '2024', 'btagging.json.gz')),
}

class BTagCorrector:

    # To be created once, when the processor is created (not for every chunk of events): __init__ reads
    # the file with the b-tagging efficiency maps, which then travel inside the pickled processor.
    def __init__(self, tagger, year, workingpoint):
        self._year = year

        wp = {}
        wp['loose'] = 'L'
        wp['medium'] = 'M'
        wp['tight'] = 'T'
        wp['xtight'] = 'XT'
        wp['xxtight'] = 'XXT'
        self.wp = wp[workingpoint]

        # NanoAOD discriminator of each tagger
        self.algo = {'upartak4': 'btagUParTAK4B'}[tagger]

        # Scale factors, loaded above
        self.sf = btag_sf_evaluator[year]

        # b-tagging efficiencies in simulation: one map per dataset, produced by running the analysis
        # processor in 'btag' mode, so that they are derived in the phase space of the analysis (BTV).
        # That mode fills the signal regions only; if there are several, they are added together here.
        # The maps of all the datasets in the file are loaded. They are stored in the format of the BTV
        # example: one correction per dataset, named as the dataset, with inputs working point (L, M, ...),
        # hadron flavour (0, 4, 5), |eta| and pT. Empty bins get efficiency 0.
        files = {
            '2024': 'btageff2024.merged',
        }
        self._filename = f'{path}/../hists/'+files[year]
        btag_file = load(self._filename)['btageff']
        maps = []
        for dataset in btag_file:
            btag = btag_file[dataset][{'region': sum}]
            pt_edges = [float(x) for x in btag.axes['pt'].edges]
            abseta_edges = [float(x) for x in btag.axes['abseta'].edges]
            wp_content = []
            for name in btag.axes['wp']:
                flav_content = []
                for flav in [0, 4, 5]:
                    passed = btag[{'wp': name, 'btag': 'pass', 'flavor': hist.loc(flav)}].values()
                    total = btag[{'wp': name, 'btag': sum, 'flavor': hist.loc(flav)}].values()
                    eff = np.where(total > 0, passed/np.maximum(total, 1e-12), 0.)   # axes: pt, abseta
                    abseta_content = [
                        {"nodetype": "binning", "input": "pt", "edges": pt_edges, "flow": "clamp",
                         "content": [float(eff[ipt, ieta]) for ipt in range(len(pt_edges)-1)]}
                        for ieta in range(len(abseta_edges)-1)
                    ]
                    flav_content.append({"key": flav, "value": {
                        "nodetype": "binning", "input": "abseta", "edges": abseta_edges, "flow": "clamp",
                        "content": abseta_content}})
                wp_content.append({"key": wp[name], "value": {"nodetype": "category", "input": "flav", "content": flav_content}})
            maps.append({
                "version": 1,
                "name": dataset,
                "inputs": [
                    {"name": "wp", "type": "string"},
                    {"name": "flav", "type": "int"},
                    {"name": "abseta", "type": "real"},
                    {"name": "pt", "type": "real"},
                ],
                "output": {"name": "efficiency", "type": "real"},
                "data": {"nodetype": "category", "input": "wp", "content": wp_content},
            })
        evaluator = correctionlib.CorrectionSet.from_string(json.dumps({
            "schema_version": 2,
            "description": "MC b-tagging efficiency maps, one per dataset",
            "corrections": maps,
        }))
        self._eff = {dataset: evaluator[dataset] for dataset in btag_file}

    # Efficiency map of one dataset, to hand to compute_btag_event_weight_multi_wp
    def eff(self, dataset):
        if dataset not in self._eff:
            raise KeyError(f"No b-tagging efficiency map for dataset '{dataset}' in {self._filename}: run the processor in 'btag' mode on it, then create the processor again")
        return self._eff[dataset]

    # The two methods below are copied from the BTV example (see the header above), indented to live in this
    # class and with two lines changed, marked CHANGED. Call, with the attributes set in __init__:
    #   btag.compute_btag_event_weight_multi_wp(jets, btag.algo, btag.sf, btag.eff(dataset), [btag.wp], variation_heavy, variation_light)
    # jets: the jets whose b-tag decision is used in the analysis. Returns one weight per event.

    @staticmethod
    def validate_efficiency_map(efficiency_map : correctionlib.Correction) -> None:
        '''
        Validates that efficiency_map is compatible with the expected call signature:
            efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt)
        where wp is a string, jetflav is an int, and jetabseta and jetpt are floats (reals).

        Args:
            efficiency_map: object to validate, expected to be a correctionlib.Correction
                with inputs [string, int, real, real].

        Raises:
            TypeError: if efficiency_map has no callable evaluate() method or no inputs attribute.
            ValueError: if the number or types of inputs are incompatible with the expected signature.
        '''
        if not callable(getattr(efficiency_map, "evaluate", None)):
            raise TypeError(
                "efficiency_map must have a callable 'evaluate' method. "
                f"Got object of type {type(efficiency_map).__name__!r} with no such method."
            )

        inputs = getattr(efficiency_map, "inputs", None)
        if inputs is None:
            raise TypeError(
                "efficiency_map has no 'inputs' attribute. "
                "Expected a correctionlib.Correction object."
            )

        expected_types = ["string", "int", "real", "real"]
        expected_names = ["wp", "flav", "abseta", "pt"]

        if len(inputs) != len(expected_types):
            name = getattr(efficiency_map, "name", "<unknown>")
            raise ValueError(
                f"efficiency_map '{name}' has {len(inputs)} input(s), "
                f"expected {len(expected_types)}. "
                f"Required signature: evaluate(wp: string, flav: int, abseta: real, pt: real)."
            )

        for i, (inp, exp_type, exp_name) in enumerate(zip(inputs, expected_types, expected_names)):
            if inp.type != exp_type:
                name = getattr(efficiency_map, "name", "<unknown>")
                raise ValueError(
                    f"efficiency_map '{name}': input #{i} ('{inp.name}') "
                    f"has type '{inp.type}', expected '{exp_type}' "
                    f"(for positional argument '{exp_name}')."
                )

    @staticmethod
    def compute_btag_event_weight_multi_wp(
            jets : ak.Array,
            btag_algo : str,
            sf_corr_set : correctionlib.CorrectionSet,
            efficiency_map : correctionlib.Correction,
            working_points : list,
            variation_heavy : str,
            variation_light : str,
            ignore_warnings : bool = False
        ) -> ak.Array:
        '''
        Core function: computes the per-event btag SF weight for an arbitrary number of working points.
        See BTV POG twiki: https://btv-wiki.docs.cern.ch/PerformanceCalibration/fixedWPSFRecommendations/#scale-factor-recommendations-for-event-reweighting

        The WPs must be ordered from loosest to tightest, e.g. ["L", "M", "T"] or ["L", "M", "T", "XT", "XXT"].
        The per-event weight is the product of per-jet factors, where each jet falls into one of N+1 bins:
          - Fails loosest WP:           factor = (1 - eps_0)
          - Passes WP[k] but fails WP[k+1] (intermediate bins k=0..N-2): factor = (eps_k - eps_{k+1})
          - Passes tightest WP:         factor = eps_{N-1}
        The SF weight is the ratio of the DATA product to the MC product.

        Args:
            jets: awkward array of jet collection
            btag_algo: str, NanoAOD branch name for the btag discriminator, e.g. "btagUParTAK4B"
            sf_corr_set: correctionlib.CorrectionSet containing the SF corrections.
                The heavy-flavor SF is extracted with key f"{btag_algo}_comb",
                the light-flavor SF with key f"{btag_algo}_light",
                and the WP threshold values with key f"{btag_algo}_wp_values".
            efficiency_map: correctionlib.Correction for MC btag efficiency.
                Call efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt) directly.
            working_points: list of WP names ordered loosest to tightest, e.g. ["L", "M", "T"]
            variation_heavy: str, name of the heavy-flavor variation
            variation_light: str, name of the light-flavor variation
            ignore_warnings: bool, if True, ignore warnings about zero or negative efficiencies and SFs (for testing purposes)

        Returns:
            per-event btag SF weight array
        '''

        # Extract SF corrections and WP values from the CorrectionSet
        btag_algo_key = correctionlib_keys.get(btag_algo, None)
        if btag_algo_key is None:
            raise ValueError(f"Btag algorithm {btag_algo} not recognized! Available algorithms: {list(correctionlib_keys.keys())}")
        # CHANGED with respect to the BTV example, which uses f"{btag_algo_key}_comb": this analysis takes the
        # mujets scale factors for b and c jets (see BTagCorrector below).
        sf_heavy = sf_corr_set[f"{btag_algo_key}_mujets"]
        sf_light = sf_corr_set[f"{btag_algo_key}_light"]
        wp_values_corr = sf_corr_set[f"{btag_algo_key}_wp_values"]
        wp_values = {wp: wp_values_corr.evaluate(wp) for wp in working_points}
        # Sort wp_values and working_points by increasing WP threshold (loosest to tightest)
        wp_values = dict(sorted(wp_values.items(), key=lambda item: item[1]))
        working_points = list(wp_values.keys())

        # Flatten jet kinematics
        jetpt = ak.flatten(jets["pt"])
        jetabseta = abs(ak.flatten(jets["eta"]))
        jetflav = ak.flatten(jets["hadronFlavour"])
        jetcounts = ak.num(jets["pt"])

        # Separate heavy and light flavors
        heavy_mask = jets["hadronFlavour"] > 3
        light_mask = jets["hadronFlavour"] < 4

        jetpt_heavy = ak.flatten(jets["pt"][heavy_mask])
        jetabseta_heavy = abs(ak.flatten(jets["eta"][heavy_mask]))
        jetflav_heavy = ak.flatten(jets["hadronFlavour"][heavy_mask])

        jetpt_light = ak.flatten(jets["pt"][light_mask])
        jetabseta_light = abs(ak.flatten(jets["eta"][light_mask]))
        jetflav_light = ak.flatten(jets["hadronFlavour"][light_mask])

        # Per-WP: compute MC efficiency, SF, DATA efficiency
        effi_MC = {}
        effi_DATA = {}

        # Validate that the efficiency_map has the expected signature
        # CHANGED with respect to the BTV example: the function is now a method of this class.
        BTagCorrector.validate_efficiency_map(efficiency_map)

        for i, wp in enumerate(working_points):
            effi_MC[wp] = ak.unflatten(
                efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt),
                counts=jetcounts
            )

            sf_light_flat = sf_light.evaluate(
                variation_light, wp, jetflav_light, jetabseta_light, jetpt_light
            )
            sf_heavy_flat = sf_heavy.evaluate(
                variation_heavy, wp, jetflav_heavy, jetabseta_heavy, jetpt_heavy
            )
            sf_flat = ak.to_numpy(ak.copy(jetpt))
            sf_flat[jetflav > 3] = sf_heavy_flat
            sf_flat[jetflav < 4] = sf_light_flat
            sf_DATA_MC = ak.unflatten(sf_flat, jetcounts)

            effi_DATA[wp] = sf_DATA_MC * effi_MC[wp]

        # Build per-jet factors for MC and DATA, then compute per-event product.
        # For N WPs ordered loosest (working_points[0]) to tightest (working_points[-1]):
        #   - Jets failing loosest WP:             factor = (1 - eps_0)
        #   - Jets in intermediate bin k (k=0..N-2),
        #     i.e. passing wp[k] but failing wp[k+1]: factor = (eps_k - eps_{k+1})
        #   - Jets passing tightest WP:            factor = eps_{N-1}

        disc = jets[btag_algo]
        pass_wp = {wp: disc > wp_values[wp] for wp in working_points}

        # Collect per-jet factors as list of jagged arrays, then concatenate
        p_MC_terms = []
        p_DATA_terms = []

        # 1) Jets passing the tightest WP
        tightest = working_points[-1]
        mask_tightest = pass_wp[tightest]
        p_MC_terms.append(effi_MC[tightest][mask_tightest])
        p_DATA_terms.append(effi_DATA[tightest][mask_tightest])

        # 2) Jets failing the loosest WP
        loosest = working_points[0]
        mask_fail_loosest = ~pass_wp[loosest]
        p_MC_terms.append((1 - effi_MC[loosest])[mask_fail_loosest])
        p_DATA_terms.append((1 - effi_DATA[loosest])[mask_fail_loosest])

        # 3) Intermediate bins: jets passing wp[k] but failing wp[k+1]
        for k in range(len(working_points) - 1):
            wp_lo = working_points[k]
            wp_hi = working_points[k + 1]
            in_bin = pass_wp[wp_lo] & ~pass_wp[wp_hi]
            p_MC_terms.append((effi_MC[wp_lo] - effi_MC[wp_hi])[in_bin])
            p_DATA_terms.append((effi_DATA[wp_lo] - effi_DATA[wp_hi])[in_bin])

        # 4) Concatenate all jet factors and extract numerator and denominator
        p_MC = ak.concatenate(p_MC_terms, axis=1)
        p_DATA = ak.concatenate(p_DATA_terms, axis=1)
        p_MC = ak.prod(p_MC, axis=-1)
        p_DATA = ak.prod(p_DATA, axis=-1)

        # 5) Compute SF as ratio of DATA product to MC product
        btag_sf = np.divide(p_DATA, p_MC)

        # Check if the numerator or the denominator are negative
        if not ignore_warnings:
            assert(ak.all(p_MC >= 0)), "Negative MC efficiency product encountered in multiple WP computation! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light)
            assert(ak.all(p_DATA >= 0)), "Negative DATA efficiency product encountered in multiple WP computation! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light)

        ##################################################################################################
        # Here we can add custom code to handle the case of vanishing or negative event weights, e.g. by replacing them with 1 (no correction).
        # For now we just raise an exception if that happens, to catch potential issues with the SFs and efficiencies.
        ##################################################################################################

        # Replace inf or NaN with 1
        finite_mask = np.isfinite(ak.to_numpy(btag_sf))
        btag_sf = ak.where(finite_mask, btag_sf, 1)

        # Check if the event weight is negative
        if not ignore_warnings:
            assert(ak.all(btag_sf >= 0)), "Negative btag SF encountered in multiple WP computation! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light)

        return btag_sf

###
# Jet energy scale and resolution (JME POG, correctionlib), through coffea's built-in tools.
# Recommendations: https://cms-jme-jerc.docs.cern.ch/recommendations/
# The soft-drop subjets take the AK4 corrections (JME jet-mass recommendation).
# jet_factory (AK4 jets and subjets), fatjet_factory (AK8 jets) and met_factory are built below with
# coffea's CorrectedJetsFactory and CorrectedMETFactory; the processor calls their build method:
#   jets = jet_factory[year]['mc'].build(jets)      # or ['data']
#   met  = met_factory.build(met, jets)
# Data: energy scale only (run dependent). Simulation: energy scale, its uncertainty
# sources, and the resolution smearing with its up/down variations.
###

jec_tag = {
    '2024': 'Summer24Prompt24_V5',
}
jer_tag = {
    '2024': 'Summer24Prompt24_JRV2',
}
jerc_file = {
    'AK4PFPuppi': 'jet_jerc.json.gz',
    'AK8PFPuppi': 'fatJet_jerc.json.gz',
}

# One file per jet collection, with the energy scale, its uncertainty sources and the resolution
jerc_evaluator = {
    '2024': {
        jet_type: correctionlib.CorrectionSet.from_file(pog_file('JME', '2024', filename))
        for jet_type, filename in jerc_file.items()
    },
}

class JERScaleFactor:
    # The 2024 files store the resolution scale factor and its fractional uncertainty as
    # two corrections (ScaleFactor, SFUncertainty), while coffea's own adapter expects a
    # single correction with a nom/up/down input. This class returns what coffea needs:
    # one row per jet with (nominal, up, down), where up/down = SF * (1 +/- SFUncertainty).
    def __init__(self, evaluator, tag, jet_type):
        self._sf = evaluator[f'{tag}_MC_ScaleFactor_{jet_type}']
        self._unc = evaluator[f'{tag}_MC_SFUncertainty_{jet_type}']
        self.signature = [i.name for i in self._sf.inputs]

    def getScaleFactor(self, **kwargs):
        args = tuple(kwargs[name] for name in self.signature)
        sf = self._sf.evaluate(*args)
        unc = self._unc.evaluate(*args)
        return ak.concatenate(
            [sf[:, np.newaxis], (sf*(1+unc))[:, np.newaxis], (sf*(1-unc))[:, np.newaxis]],
            axis=1,
        )

def get_jec_stack(year, jet_type='AK4PFPuppi', isData=False, unc_sources=('Total',)):
    # Same as coffea's CorrectionLibJECStack.from_file, which opens the file every time it is called,
    # but starting from the file loaded above; the resolution scale factor goes through JERScaleFactor.
    evaluator = jerc_evaluator[year][jet_type]
    data_type = 'DATA' if isData else 'MC'
    jec = CorrectionLibJEC(evaluator.compound[f'{jec_tag[year]}_{data_type}_L1L2L3Res_{jet_type}'])
    if isData:
        return CorrectionLibJECStack(jec=jec)
    return CorrectionLibJECStack(
        jec=jec,
        junc=CorrectionLibJUNC([
            (source, evaluator[f'{jec_tag[year]}_MC_{source}_{jet_type}']) for source in unc_sources
        ]),
        jer=CorrectionLibJER(evaluator[f'{jer_tag[year]}_MC_PtResolution_{jet_type}']),
        jersf=JERScaleFactor(evaluator, jer_tag[year], jet_type),
    )

# Jet energy scale uncertainty sources: the reduced set of 11 sources, the JME default
# (https://cms-jme-jerc.docs.cern.ch/faq/) and the choice of the Run 3 mono-jet analysis
# (AN-2023/206, appendix "Jec variations"). Six are correlated across years, five are per year.
# Each source adds two passes over the simulated events in the processor (on top of the nominal
# pass, the resolution and the unclustered energy).
jes_sources = {
    year: [
        'Regrouped_Absolute',
        'Regrouped_RelativeBal',
        'Regrouped_BBEC1',
        'Regrouped_EC2',
        'Regrouped_HF',
        'Regrouped_FlavorQCD',
        f'Regrouped_Absolute_{year}',
        f'Regrouped_RelativeSample_{year}',
        f'Regrouped_BBEC1_{year}',
        f'Regrouped_EC2_{year}',
        f'Regrouped_HF_{year}',
    ]
    for year in jec_tag
}

def get_jet_factory(year, jet_type, isData):
    # Names of the jet fields read by coffea; the processor adds pt_raw, mass_raw, event_rho,
    # run (data) and pt_gen (simulation) before calling build.
    stack = get_jec_stack(year, jet_type, isData, jes_sources[year])
    name_map = dict(stack.blank_name_map)
    name_map.update({
        'JetPt': 'pt',
        'JetMass': 'mass',
        'JetEta': 'eta',
        'JetPhi': 'phi',
        'JetA': 'area',
        'ptRaw': 'pt_raw',
        'massRaw': 'mass_raw',
        'Rho': 'event_rho',
    })
    if isData:
        name_map['run'] = 'run'
    else:
        name_map['ptGenJet'] = 'pt_gen'
    return CorrectedJetsFactory(name_map, stack)

jet_factory = {
    year: {
        'data': get_jet_factory(year, 'AK4PFPuppi', True),
        'mc':   get_jet_factory(year, 'AK4PFPuppi', False),
    }
    for year in jec_tag
}
fatjet_factory = {
    year: {
        'data': get_jet_factory(year, 'AK8PFPuppi', True),
        'mc':   get_jet_factory(year, 'AK8PFPuppi', False),
    }
    for year in jec_tag
}

# Propagation of the jet corrections to PuppiMET; the processor adds the two unclustered-energy fields
met_factory = CorrectedMETFactory({
    'METpt': 'pt',
    'METphi': 'phi',
    'JetPt': 'pt',
    'JetPhi': 'phi',
    'ptRaw': 'pt_raw',
    'UnClusteredEnergyDeltaX': 'MetUnclustEnUpDeltaX',
    'UnClusteredEnergyDeltaY': 'MetUnclustEnUpDeltaY',
})


####
# Top tagging scale factors
# SKELETON, not used in the processor: JME has not released scale factors for the
# mass-decorrelated GloParT discriminant used by this analysis (globalParT3_TopvsQCD, working
# points in common.py) for 2024. Until then the function reads the ones of the version of the
# discriminant that uses the jet mass, FatJet_globalParT3_withMassTopvsQCD:
# toptagging.json.gz (in the folder add-W-Top-SF, not in latest), correction globalParT3_withMassTopvsQCD_sf.
#   working points: L (cut 0.692, 1% QCD mistag rate), M (0.871, 0.5%), T (0.985, 0.1%).
#                   They are NOT the working points stored in common.py.
#   preliminary; tag-and-probe in single-muon ttbar events, fit to the soft-drop mass (50 < mSD < 220 GeV)
#   binned in jet pT from 300 to 1200 GeV; the file gives an error outside this range,
#   so the pT is clipped to it: jets above 1200 GeV get the scale factor of the last bin.
#   variations: up/down, total uncertainty.
####

top_tag_evaluator = {
    '2024': correctionlib.CorrectionSet.from_file(pog_file('JME', '2024', 'toptagging.json.gz', version='add-W-Top-SF')),
}

def get_top_tag_sf(year, wp, pt, variation='central'):
    """
    wp: loose, medium or tight; pt: AK8 jet pT; variation: central, up or down.
    Returns one scale factor per jet.
    """
    evaluator = top_tag_evaluator[year]['globalParT3_withMassTopvsQCD_sf']

    flatpt, counts = flat(pt)
    flatpt = np.clip(flatpt, 300., 1199.999)

    sf = evaluator.evaluate(variation, {'loose': 'L', 'medium': 'M', 'tight': 'T'}[wp], flatpt)

    return ak.unflatten(sf, counts=counts)


corrections = {}
corrections = {
    'get_met_trig_weight':      get_met_trig_weight,
    'get_ele_loose_id_sf':      get_ele_loose_id_sf,
    'get_ele_tight_id_sf':      get_ele_tight_id_sf,
    'get_ele_trig_weight':      get_ele_trig_weight,
    'get_ele_reco_sf_below20':  get_ele_reco_sf_below20,
    #'get_ele_reco_err_below20': get_ele_reco_err_below20,
    'get_ele_reco_sf_above20':  get_ele_reco_sf_above20,
    #'get_ele_reco_err_above20': get_ele_reco_err_above20,
    'get_mu_loose_id_sf':       get_mu_loose_id_sf,
    'get_mu_tight_id_sf':       get_mu_tight_id_sf,
    'get_mu_loose_iso_sf':      get_mu_loose_iso_sf,
    'get_mu_tight_iso_sf':      get_mu_tight_iso_sf,
    'get_pu_weight':            get_pu_weight,
    'get_nlo_ewk_weight':       get_nlo_ewk_weight,
    'get_btag_weight':          BTagCorrector,
    'jes_sources':              jes_sources,
    'jet_factory':              jet_factory,
    'fatjet_factory':           fatjet_factory,
    'met_factory':              met_factory,
    'get_mu_pt_sf':             get_mu_pt_sf,
    'get_top_tag_sf':           get_top_tag_sf,
}


save(corrections, f'{path}/corrections.coffea')
