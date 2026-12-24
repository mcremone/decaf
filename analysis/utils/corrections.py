#! /usr/bin/env python
import correctionlib
from correctionlib import convert
import os
import awkward as ak

import numpy as np
from coffea import lookup_tools, jetmet_tools, util
from coffea.lookup_tools import extractor, dense_lookup
from coffea.jetmet_tools import JECStack, CorrectedJetsFactory, CorrectedMETFactory

import uproot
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

def pog_file(pog, year, filename):
    return f'/cvmfs/cms-griddata.cern.ch/cat/metadata/{pog}/{pog_campaign[year]}/latest/{filename}'

def flat(x):
    return np.asarray(ak.flatten(x)).astype(np.float64), ak.num(x)

###
# MET trigger efficiency SFs, 2017/18 from monojet. Depends on recoil.
###

def get_met_trig_weight(year, met):
    met_trig_hists = {
        '2016postVFP': f"{path}/trigger_eff/metTriggerEfficiency_recoil_monojet_TH1F.root:hden_monojet_recoil_clone_passed",
        '2016preVFP': f"{path}/trigger_eff/metTriggerEfficiency_recoil_monojet_TH1F.root:hden_monojet_recoil_clone_passed",
        '2017': f"{path}/trigger_eff/met_trigger_sf.root:120pfht_hltmu_1m_2017",
        '2018': f"{path}/trigger_eff/met_trigger_sf.root:120pfht_hltmu_1m_2018"
    }
    corr = convert.from_uproot_THx(met_trig_hists[year])
    evaluator = corr.to_evaluator()

    met  = ak.fill_none(met, 0.)
    met  = ak.where((met>950.), ak.full_like(met,950.), met)

    weight = ak.where(
        ~np.isnan(ak.fill_none(met, np.nan)),
        evaluator.evaluate(met),
        ak.zeros_like(met)
    )
    return weight

####
# Electron ID scale factor
# https://egammapog.docs.cern.ch/Run3/Run3_ID/
# electron.json.gz, correction "Electron-ID-SF"; eta is the supercluster eta, pt >= 10 GeV.
# Working points: Veto, Loose, Medium, Tight (cut-based RunIII Winter22 V1).
# "Loose" electrons in this analysis are the ones used to reject events: Veto working point.
# The impact-parameter cuts applied in ids.py are not covered by these scale factors (EGM).
####

def get_ele_id_sf(year, wp, eta, pt, valtype="sf"):
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('EGM', year, 'electron.json.gz'))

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
# electronHlt.json.gz, correction "Electron-HLT-SF"; eta is the supercluster eta, pt >= 25 GeV.
# CAVEAT: the central scale factors exist only for HLT_Ele30_WPTight_Gsf (with the
# Loose/Medium/Tight/MVA offline IDs). The analysis triggers on
# Ele32_WPTight_Gsf OR Ele115_CaloIdVT_GsfTrkIdT OR Photon200, for which no central
# scale factor is provided: the Ele30 + Tight ID one is used as the closest available.
####

def get_ele_trig_weight(year, eta, pt):
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('EGM', year, 'electronHlt.json.gz'))

    eta = ak.fill_none(eta, 0.)
    pt = ak.fill_none(pt, 40.)
    pt = ak.where((pt<25.), ak.full_like(pt,25.), pt)

    weight = evaluator["Electron-HLT-SF"].evaluate(egm_year[year], "sf", "HLT_SF_Ele30_TightID", np.asarray(eta).astype(np.float64), np.asarray(pt).astype(np.float64))
    return weight



def get_mu_trig_weight(year, eta, pt):
    # muon_Z.json.gz: single-muon trigger scale factors for tight ID + tight PF isolation muons.
    # Not used by the analysis as long as the muon control regions are triggered with JetMET.
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('MUO', year, 'muon_Z.json.gz'))

    pt = ak.where(pt < 26, 26, pt)

    trigger_keys = {'2024': 'NUM_IsoMu24_DEN_CutBasedIdTight_and_PFIsoTight'}

    weight = evaluator[trigger_keys[year]].evaluate(eta, pt, "nominal")
    return weight


####
# Electron Reco scale factor
# electron.json.gz, correction "Electron-ID-SF", working points
# RecoBelow20 (10-20 GeV), Reco20to75 (20-75 GeV) and RecoAbove75 (> 75 GeV).
# eta is the supercluster eta.
####

def get_ele_reco_sf_below20(year, eta, pt):
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('EGM', year, 'electron.json.gz'))

    flateta, counts = flat(eta)
    pt = ak.where((pt<10.), ak.full_like(pt,10.), pt)
    pt = ak.where((pt>19.99), ak.full_like(pt,19.99), pt)
    flatpt, _ = flat(pt)

    weight = evaluator["Electron-ID-SF"].evaluate(egm_year[year], "sf", "RecoBelow20", flateta, flatpt)
    return ak.unflatten(weight, counts=counts)


def get_ele_reco_sf_above20(year, eta, pt):
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('EGM', year, 'electron.json.gz'))

    flateta, counts = flat(eta)
    pt = ak.where((pt<20.), ak.full_like(pt,20.), pt)
    flatpt, _ = flat(pt)

    mid  = evaluator["Electron-ID-SF"].evaluate(egm_year[year], "sf", "Reco20to75", flateta, np.clip(flatpt, 20., 74.99))
    high = evaluator["Electron-ID-SF"].evaluate(egm_year[year], "sf", "RecoAbove75", flateta, np.clip(flatpt, 75., None))
    weight = np.where(flatpt<75., mid, high)
    return ak.unflatten(weight, counts=counts)



####
# Photon ID scale factor
# https://egammapog.docs.cern.ch/Run3/Run3_phoCutBasedID/
# photon.json.gz, correction "Photon-ID-SF" (cut-based RunIII Winter22 V1), pt >= 20 GeV.
# EGM asks for dedicated studies when the standard ID is used above 200 GeV.
####

def get_pho_id_sf(year, wp, eta, pt, valtype="sf"):
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('EGM', year, 'photon.json.gz'))

    flateta, counts = flat(eta)
    flatpt, _ = flat(ak.where((pt<20.),ak.full_like(pt,20.),pt))

    weight = evaluator["Photon-ID-SF"].evaluate(egm_year[year], valtype, wp, flateta, flatpt)

    return ak.unflatten(weight, counts=counts)

def get_pho_tight_id_sf(year, eta, pt):
    return get_pho_id_sf(year, "Tight", eta, pt)

def get_pho_loose_id_sf(year, eta, pt):
    return get_pho_id_sf(year, "Loose", eta, pt)


#### 
# Photon CSEV sf 
# https://twiki.cern.ch/twiki/bin/viewauth/CMS/EgammaSFJSON
# https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/tree/master/POG/EGM
# 

#def get_pho_csev_sf(year, eta, pt):
#    evaluator = correctionlib.CorrectionSet.from_file(f'{path}/EGammaSF/'+year+'_UL/photon.json.gz')
#
#    flateta, counts = ak.flatten(eta), ak.num(eta)
#    flatpt = ak.flatten(pt)
#    weight = evaluator["UL-Photon-CSEV-SF"].evaluate(year, "sf", "Tight", flateta, flatpt)
#
#    return ak.unflatten(weight, counts=counts)


####
# Photon Trigger weight
# Copy from previous decaf version
####

def get_pho_trig_weight(year, pt):
    pho_trig_files = {
        '2016postVFP': f"{path}/trigger_eff/photonTriggerEfficiency_photon_TH1F.root:hden_photonpt_clone_passed",
        '2016preVFP': f"{path}/trigger_eff/photonTriggerEfficiency_photon_TH1F.root:hden_photonpt_clone_passed",
        "2017": f"{path}/trigger_eff/photonTriggerEfficiency_photon_TH1F.root:hden_photonpt_clone_passed",
        "2018": f"{path}/trigger_eff/photonTriggerEfficiency_photon_TH1F.root:hden_photonpt_clone_passed"
    }

    corr = convert.from_uproot_THx(pho_trig_files[year])
    evaluator = corr.to_evaluator()

    return evaluator.evaluate(eta, pt)



# https://gitlab.cern.ch/cms-muonPOG/muonefficiencies/-/tree/master/Run2/UL

####
# Muon ID scale factor
# https://muon-wiki.docs.cern.ch/guidelines/corrections/
# muon_Z.json.gz (medium-pT measurements on Z events), inputs: eta in [-2.4, 2.4], pt >= 10 GeV.
# MUO: systematic uncertainties correlated among data-taking periods, statistical ones uncorrelated.
####

def get_mu_sf(year, key, eta, pt, valtype="nominal"):
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('MUO', year, 'muon_Z.json.gz'))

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
# Muon scale and resolution (i.e. Rochester)
# https://twiki.cern.ch/twiki/bin/view/CMS/RochcorMuon
###

tag = 'roccor.Run2.v5'
get_mu_rochester_sf = {}
for year in ['2016postVFP', '2016preVFP', '2017','2018']:
    if '2016postVFP' in year: 
        fname = f'{path}/{tag}/RoccoR2016bUL.txt'
    elif '2016preVFP' in year:  
        fname = f'{path}/{tag}/RoccoR2016aUL.txt'
    else:
        fname = f'{path}/{tag}/RoccoR{year}UL.txt'
    sfs = lookup_tools.txt_converters.convert_rochester_file(fname,loaduncs=True)
    get_mu_rochester_sf[year] = lookup_tools.rochester_lookup.rochester_lookup(sfs)


####
# PU weight
# https://twiki.cern.ch/twiki/bin/view/CMS/LumiRecommendationsRun3
# puWeights_BCDEFGHI.json.gz: derived for the full 2024 golden JSON (eras B-I)
# with the recommended 69.2 mb inelastic cross section.
####
#trueint = events.Pileup.nTrueInt
def get_pu_weight(year, trueint, variation='nominal'):
    files = {'2024': 'puWeights_BCDEFGHI.json.gz'}
    correction = {'2024': 'Collisions24_BCDEFGHI_goldenJSON'}
    evaluator = correctionlib.CorrectionSet.from_file(pog_file('LUM', year, files[year]))
    weight = evaluator[correction[year]].evaluate(np.asarray(trueint).astype(np.float64), variation)

    return weight


####
# XY MET Correction
# https://cms-jme-jmar.docs.cern.ch/recommendations/met/corrections/
# No xy correction is provided for 2024: the inputs are returned unchanged.
####

def XY_MET_Correction(year, npv, run, pt, phi, isData):

    return pt, phi


####
# Jet
# https://gitlab.cern.ch/cms-nanoAOD/jsonpog-integration/-/tree/master/POG/JME
####


###
# V+jets NLO k-factors
# Only use nlo ewk sf
###

def get_nlo_ewk_weight(process, boson_pt):
    nlo_ewk_hists = {
        'dy': f"{path}/vjets_SFs/merged_kfactors_zjets.root:kfactor_monojet_ewk",
        'w': f"{path}/vjets_SFs/merged_kfactors_wjets.root:kfactor_monojet_ewk",
        'z': f"{path}/vjets_SFs/merged_kfactors_zjets.root:kfactor_monojet_ewk",
        'a': f"{path}/vjets_SFs/merged_kfactors_gjets.root:kfactor_monojet_ewk"
    }
    boson_pt = ak.fill_none(boson_pt, 0.)
    boson_pt = ak.where((boson_pt<150.01), ak.full_like(boson_pt,150.01), boson_pt)
    boson_pt = ak.where((boson_pt>1249.99), ak.full_like(boson_pt,1249.99), boson_pt)
    corr = convert.from_uproot_THx(nlo_ewk_hists[process])
    evaluator = corr.to_evaluator()
    weight = evaluator.evaluate(boson_pt)
    return weight

###
# V+jets NNLO weights
# The schema is process_NNLO_NLO_QCD1QCD2QCD3_EW1EW2EW3_MIX, where 'n' stands for 'nominal', 'u' for 'up', and 'd' for 'down'
###

def get_nnlo_nlo_weight(year, process, boson_pt):
    histname={
        'dy': 'eej_NNLO_NLO_',
        'w':  'evj_NNLO_NLO_',
        'z': 'vvj_NNLO_NLO_',
        'a': 'aj_NNLO_NLO_'
    }
    correlated_variations = {
        'cen':    'nnn_nnn_n',
        'qcd1up': 'unn_nnn_n',
        'qcd1do': 'dnn_nnn_n',
        'qcd2up': 'nun_nnn_n',
        'qcd2do': 'ndn_nnn_n',
        'qcd3up': 'nnu_nnn_n',
        'qcd3do': 'nnd_nnn_n',
        'ew1up' : 'nnn_unn_n',
        'ew1do' : 'nnn_dnn_n',
        'mixup' : 'nnn_nnn_u',
        'mixdo' : 'nnn_nnn_d',
        'muFup' : 'nnn_nnn_n_Weight_scale_variation_muR_1p0_muF_2p0',
        'muFdo' : 'nnn_nnn_n_Weight_scale_variation_muR_1p0_muF_0p5',
        'muRup' : 'nnn_nnn_n_Weight_scale_variation_muR_2p0_muF_1p0',
        'muRdo' : 'nnn_nnn_n_Weight_scale_variation_muR_0p5_muF_1p0'
    }
    uncorrelated_variations = {
        'dy': {
            'ew2Gup': 'nnn_nnn_n',
            'ew2Gdo': 'nnn_nnn_n',
            'ew2Wup': 'nnn_nnn_n',
            'ew2Wdo': 'nnn_nnn_n',
            'ew2Zup': 'nnn_nun_n',
            'ew2Zdo': 'nnn_ndn_n',
            'ew3Gup': 'nnn_nnn_n',
            'ew3Gdo': 'nnn_nnn_n',
            'ew3Wup': 'nnn_nnn_n',
            'ew3Wdo': 'nnn_nnn_n',
            'ew3Zup': 'nnn_nnu_n',
            'ew3Zdo': 'nnn_nnd_n'
        },
        'w': {
            'ew2Gup': 'nnn_nnn_n',
            'ew2Gdo': 'nnn_nnn_n',
            'ew2Wup': 'nnn_nun_n',
            'ew2Wdo': 'nnn_ndn_n',
            'ew2Zup': 'nnn_nnn_n',
            'ew2Zdo': 'nnn_nnn_n',
            'ew3Gup': 'nnn_nnn_n',
            'ew3Gdo': 'nnn_nnn_n',
            'ew3Wup': 'nnn_nnu_n',
            'ew3Wdo': 'nnn_nnd_n',
            'ew3Zup': 'nnn_nnn_n',
            'ew3Zdo': 'nnn_nnn_n'
        },
        'z': {
            'ew2Gup': 'nnn_nnn_n',
            'ew2Gdo': 'nnn_nnn_n',
            'ew2Wup': 'nnn_nnn_n',
            'ew2Wdo': 'nnn_nnn_n',
            'ew2Zup': 'nnn_nun_n',
            'ew2Zdo': 'nnn_ndn_n',
            'ew3Gup': 'nnn_nnn_n',
            'ew3Gdo': 'nnn_nnn_n',
            'ew3Wup': 'nnn_nnn_n',
            'ew3Wdo': 'nnn_nnn_n',
            'ew3Zup': 'nnn_nnu_n',
            'ew3Zdo': 'nnn_nnd_n'
        },
        'a': {
            'ew2Gup': 'nnn_nun_n',
            'ew2Gdo': 'nnn_ndn_n',
            'ew2Wup': 'nnn_nnn_n',
            'ew2Wdo': 'nnn_nnn_n',
            'ew2Zup': 'nnn_nnn_n',
            'ew2Zdo': 'nnn_nnn_n',
            'ew3Gup': 'nnn_nnu_n',
            'ew3Gdo': 'nnn_nnd_n',
            'ew3Wup': 'nnn_nnn_n',
            'ew3Wdo': 'nnn_nnn_n',
            'ew3Zup': 'nnn_nnn_n',
            'ew3Zdo': 'nnn_nnn_n'
        }
    }
    for year in ['2016postVFP', '2016preVFP', '2017','2018']:
        if '2016' in year:
            nnlo_file = {
                'dy': f"{path}/Vboson_Pt_Reweighting/2016/TheoryXS_eej_madgraph_2016.root",
                'w': f"{path}/Vboson_Pt_Reweighting/2016/TheoryXS_evj_madgraph_2016.root",
                'z': f"{path}/Vboson_Pt_Reweighting/2016/TheoryXS_vvj_madgraph_2016.root",
                'a': f"{path}/Vboson_Pt_Reweighting/2016/TheoryXS_aj_madgraph_2016.root"
            }
        else:
            nlo_file = {
                'dy': f"{path}/Vboson_Pt_Reweighting/"+year+"/TheoryXS_eej_madgraph_"+year+".root",
                'w': f"{path}/Vboson_Pt_Reweighting/"+year+"/TheoryXS_evj_madgraph_"+year+".root",
                'z': f"{path}/Vboson_Pt_Reweighting/"+year+"/TheoryXS_vvj_madgraph_"+year+".root",
                'a': f"{path}/Vboson_Pt_Reweighting/"+year+"/TheoryXS_aj_madgraph_"+year+".root"
            }

    boson_pt = ak.fill_none(boson_pt, 0.)
    boson_pt = ak.where((boson_pt<100.01), ak.full_like(boson_pt,100.01), boson_pt)
    boson_pt = ak.where((boson_pt>1249.99), ak.full_like(boson_pt,1249.99), boson_pt)
    weight = {}
    for variation in correlated_variations:
        histo=nnlo_file[process]+":"+histname[process]+correlated_variations[variation]
        corr = convert.from_uproot_THx(histo)
        evaluator = corr.to_evaluator()
        weight[variation] = evaluator.evaluate(boson_pt)
    for variation in uncorrelated_variations[process]:
        histo=nnlo_file[process]+":"+histname[process]+uncorrelated_variations[process][variation]
        corr = convert.from_uproot_THx(histo)
        evaluator = corr.to_evaluator()
        weight[variation] = evaluator.evaluate(boson_pt)

    return weight



def get_ttbar_weight(pt):
    return np.exp(0.0615 - 0.0005 * np.clip(pt, 0, 800))


# Soft drop mass correction updated for UL. Copied from:
# https://github.com/jennetd/hbb-coffea/blob/master/boostedhiggs/corrections.py
# Renamed copy of corrected_msoftdrop() function

msdcorr = correctionlib.CorrectionSet.from_file(f'{path}/msdcorr.json')

def get_msd_corr(fatjets):
    msdraw = np.sqrt(
        np.maximum(
            0.0,
            (fatjets.subjets * (1 - fatjets.subjets.rawFactor)).sum().mass2,
        )
    )
    msdfjcorr = msdraw / (1 - fatjets.rawFactor)

    corr = msdcorr["msdfjcorr"].evaluate(
        np.array(ak.flatten(msdfjcorr / fatjets.pt)),
        np.array(ak.flatten(np.log(fatjets.pt))),
        np.array(ak.flatten(fatjets.eta)),
    )
    corr = ak.unflatten(corr, ak.num(fatjets))
    corrected_mass = msdfjcorr * corr

    return corrected_mass

from coffea.lookup_tools.correctionlib_wrapper import correctionlib_wrapper
from coffea.lookup_tools.dense_lookup import dense_lookup

class BTagCorrector:

    def __init__(self, tagger, year, workingpoint):
        self._year = year

        wp = {}
        wp['loose'] = 'L'
        wp['medium'] = 'M'
        wp['tight'] = 'T'
        wp['xtight'] = 'XT'
        wp['xxtight'] = 'XXT'
        self._wp = wp[workingpoint]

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
        btvfile = correctionlib.CorrectionSet.from_file(pog_file('BTV', year, 'btagging.json.gz'))
        btvjson = {}
        btvjson['upartak4'] = {
            'incl': btvfile["UParTAK4_light"],
            'comb': btvfile["UParTAK4_mujets"],
        }
        self.sf = btvjson[tagger]

        # b-tagging efficiencies in simulation, to be produced with the btageff processor on the 2024 samples.
        files = {
            '2024': 'btageff2024.merged',
        }
        filename = f'{path}/../hists/'+files[year]
        btag_file = load(filename)
        for k in btag_file[tagger]:
            try:
                btag += btag_file[tagger][k]
            except:
                btag = btag_file[tagger][k]
        bpass = btag[{"wp": workingpoint, "btag": "pass"}].view()
        ball = btag[{"wp": workingpoint, "btag": sum}].view()
        ball[ball<=0.]=1.
        ratio = bpass / np.maximum(ball, 1.)
        nom = hist.Hist(*btag.axes[2:], data=ratio)
        nom.name = "ratios"  
        nom.label = "out"
        self.eff = convert.from_histogram(nom).to_evaluator()

    def btag_weight(self, pt, eta, flavor, istag):

        abseta = abs(eta)
        flateta, counts = ak.fill_none(ak.flatten(abseta), 0.), ak.num(abseta)

        pt = ak.where((pt>999.99), ak.full_like(pt,999.99), pt)
        #pt = ak.where((pt<30.), ak.full_like(pt,30.), pt)
        flatpt =  ak.fill_none(ak.flatten(pt), 30.)

        flatflavor = ak.fill_none(ak.flatten(flavor), 0)
        
        #https://twiki.cern.ch/twiki/bin/viewauth/CMS/BTagSFMethods#1b_Event_reweighting_using_scale
        def P(eff):
            weight = ak.where(istag, eff, 1-eff)
            return ak.prod(weight, axis=1)

        '''
        Correction deepJet_comb has 5 inputs
        Input systematic (string): 
        Input working_point (string): L/M/T
        Input flavor (int): hadron flavor definition: 5=b, 4=c, 0=udsg
        Input abseta (real):
        Input pt (real):
        '''

        eff = ak.where(
            ~np.isnan(ak.fill_none(pt, np.nan)),
            ak.unflatten(self.eff.evaluate(flatflavor, flatpt, flateta), counts=counts),
            ak.zeros_like(pt)
        )
        sf_nom = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('central',self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_bc_up_correlated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('central',self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('up_correlated', self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('up_correlated', self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_bc_down_correlated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('central',self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('down_correlated', self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('down_correlated', self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_bc_up_uncorrelated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('central',self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('up_uncorrelated', self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('up_uncorrelated', self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_bc_down_uncorrelated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('central',self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('down_uncorrelated',self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('down_uncorrelated',self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)        
            )
        )
        sf_light_up_correlated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('up_correlated', self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_light_down_correlated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('down_correlated', self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_light_up_uncorrelated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('up_uncorrelated', self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        sf_light_down_uncorrelated = ak.where(
            (flavor==0),
            ak.unflatten(self.sf['incl'].evaluate('down_uncorrelated', self._wp, ak.full_like(flatflavor, 0.), flateta, flatpt), counts=counts),
            ak.where(
                (flavor==4),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 4.), flateta, flatpt), counts=counts),
                ak.unflatten(self.sf['comb'].evaluate('central',self._wp, ak.full_like(flatflavor, 5.), flateta, flatpt), counts=counts)
            )
        )
        
        eff_data_nom  = ak.where(
            (sf_nom*eff>1.), 
            ak.ones_like(eff), 
            sf_nom*eff
        )
        eff_data_bc_up_correlated   = ak.where(
            (sf_bc_up_correlated*eff>1.), 
            ak.ones_like(eff), 
            sf_bc_up_correlated*eff
        )
        eff_data_bc_down_correlated = ak.where(
            (sf_bc_down_correlated*eff>1.), 
            ak.ones_like(eff), 
            sf_bc_down_correlated*eff
        )
        eff_data_bc_up_uncorrelated = ak.where(
            (sf_bc_up_uncorrelated*eff>1.), 
            ak.ones_like(eff), 
            sf_bc_up_uncorrelated*eff
        )
        eff_data_bc_down_uncorrelated = ak.where(
            (sf_bc_down_uncorrelated*eff>1.), 
            ak.ones_like(eff), 
            sf_bc_down_uncorrelated*eff
        )
        eff_data_light_up_correlated   = ak.where(
            (sf_light_up_correlated*eff>1.), 
            ak.ones_like(eff), 
            sf_light_up_correlated*eff
        )
        eff_data_light_down_correlated = ak.where(
            (sf_light_down_correlated*eff>1.), 
            ak.ones_like(eff), 
            sf_light_down_correlated*eff
        )
        eff_data_light_up_uncorrelated = ak.where(
            (sf_light_up_uncorrelated*eff>1.), 
            ak.ones_like(eff), 
            sf_light_up_uncorrelated*eff
        )
        eff_data_light_down_uncorrelated = ak.where(
            (sf_light_down_uncorrelated*eff>1.), 
            ak.ones_like(eff), 
            sf_light_down_uncorrelated*eff
        )
       
        nom = P(eff_data_nom)/P(eff)
        bc_up_correlated = P(eff_data_bc_up_correlated)/P(eff)
        bc_down_correlated = P(eff_data_bc_down_correlated)/P(eff)
        bc_up_uncorrelated = P(eff_data_bc_up_uncorrelated)/P(eff)
        bc_down_uncorrelated = P(eff_data_bc_down_uncorrelated)/P(eff)
        light_up_correlated = P(eff_data_light_up_correlated)/P(eff)
        light_down_correlated = P(eff_data_light_down_correlated)/P(eff)
        light_up_uncorrelated = P(eff_data_light_up_uncorrelated)/P(eff)
        light_down_uncorrelated = P(eff_data_light_down_uncorrelated)/P(eff)
        
        return np.nan_to_num(nom, nan=1.), \
        np.nan_to_num(bc_up_correlated, nan=1.), \
        np.nan_to_num(bc_down_correlated, nan=1.), \
        np.nan_to_num(bc_up_uncorrelated, nan=1.), \
        np.nan_to_num(bc_down_uncorrelated, nan=1.), \
        np.nan_to_num(light_up_correlated, nan=1.), \
        np.nan_to_num(light_down_correlated, nan=1.), \
        np.nan_to_num(light_up_uncorrelated, nan=1.), \
        np.nan_to_num(light_down_uncorrelated, nan=1.)

jec_name_map = {
    'JetPt': 'pt',
    'JetMass': 'mass',
    'JetEta': 'eta',
    'JetA': 'area',
    'ptGenJet': 'pt_gen',
    'ptRaw': 'pt_raw',
    'massRaw': 'mass_raw',
    'Rho': 'event_rho',
    'METpt': 'pt',
    'METphi': 'phi',
    'JetPhi': 'phi',
    'UnClusteredEnergyDeltaX': 'MetUnclustEnUpDeltaX',
    'UnClusteredEnergyDeltaY': 'MetUnclustEnUpDeltaY',
}

def jet_factory_factory(files):
    ext = extractor()
    directory=f'{path}/jerc'
    for filename in files:
        ext.add_weight_sets([f"* * {directory+'/'+filename}"])
    ext.finalize()
    jec_stack = JECStack(ext.make_evaluator())
    return CorrectedJetsFactory(jec_name_map, jec_stack)

jet_factory = {
    "2016preVFPmc": jet_factory_factory(
        files=[
            "Summer19UL16APV_V7_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL16APV_V7_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL16APV_V7_MC_UncertaintySources_AK4PFchs.junc.txt",
            "Summer19UL16APV_V7_MC_Uncertainty_AK4PFchs.junc.txt",
            "Summer20UL16APV_JRV3_MC_PtResolution_AK4PFchs.jr.txt",
            "Summer20UL16APV_JRV3_MC_SF_AK4PFchs.jersf.txt",
        ]
    ),
    "2016preVFPmcNOJER": jet_factory_factory(
        files=[
            "Summer19UL16APV_V7_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL16APV_V7_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL16APV_V7_MC_Uncertainty_AK4PFchs.junc.txt",
        ]
    ),
    "2016postVFPmc": jet_factory_factory(
        files=[
            "Summer19UL16_V7_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL16_V7_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL16_V7_MC_UncertaintySources_AK4PFchs.junc.txt",
            "Summer19UL16_V7_MC_Uncertainty_AK4PFchs.junc.txt",
            "Summer20UL16_JRV3_MC_PtResolution_AK4PFchs.jr.txt",
            "Summer20UL16_JRV3_MC_SF_AK4PFchs.jersf.txt",
        ]
    ),
    "2016postVFPmcNOJER": jet_factory_factory(
        files=[
            "Summer19UL16_V7_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL16_V7_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL16_V7_MC_Uncertainty_AK4PFchs.junc.txt",
        ]
    ),
    "2017mc": jet_factory_factory(
        files=[
            "Summer19UL17_V5_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL17_V5_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL17_V5_MC_UncertaintySources_AK4PFchs.junc.txt",
            "Summer19UL17_V5_MC_Uncertainty_AK4PFchs.junc.txt",
            "Summer19UL17_JRV3_MC_PtResolution_AK4PFchs.jr.txt",
            "Summer19UL17_JRV3_MC_SF_AK4PFchs.jersf.txt",
        ]
    ),
    "2017mcNOJER": jet_factory_factory(
        files=[
            "Summer19UL17_V5_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL17_V5_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL17_V5_MC_Uncertainty_AK4PFchs.junc.txt",
        ]
    ),
    "2018mc": jet_factory_factory(
        files=[
            "Summer19UL18_V5_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL18_V5_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL18_V5_MC_UncertaintySources_AK4PFchs.junc.txt",
            "Summer19UL18_V5_MC_Uncertainty_AK4PFchs.junc.txt",
            "Summer19UL18_JRV2_MC_PtResolution_AK4PFchs.jr.txt",
            "Summer19UL18_JRV2_MC_SF_AK4PFchs.jersf.txt",
        ]
    ),
    "2018mcNOJER": jet_factory_factory(
        files=[
            "Summer19UL18_V5_MC_L1FastJet_AK4PFchs.jec.txt",
            "Summer19UL18_V5_MC_L2Relative_AK4PFchs.jec.txt",
            "Summer19UL18_V5_MC_Uncertainty_AK4PFchs.junc.txt",
        ]
    ),
}

subjet_factory = {
    "2016preVFPmc": jet_factory_factory(
        files=[
            "Summer19UL16APV_V7_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_UncertaintySources_AK4PFPuppi.junc.txt",
            "Summer19UL16APV_V7_MC_Uncertainty_AK4PFPuppi.junc.txt",
            "Summer20UL16APV_JRV3_MC_PtResolution_AK4PFPuppi.jr.txt",
            "Summer20UL16APV_JRV3_MC_SF_AK4PFPuppi.jersf.txt",
        ]
    ),
    "2016preVFPmcNOJER": jet_factory_factory(
        files=[
            "Summer19UL16APV_V7_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_Uncertainty_AK4PFPuppi.junc.txt",
        ]
    ),
    "2016postVFPmc": jet_factory_factory(
        files=[
            "Summer19UL16_V7_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_UncertaintySources_AK4PFPuppi.junc.txt",
            "Summer19UL16_V7_MC_Uncertainty_AK4PFPuppi.junc.txt",
            "Summer20UL16_JRV3_MC_PtResolution_AK4PFPuppi.jr.txt",
            "Summer20UL16_JRV3_MC_SF_AK4PFPuppi.jersf.txt",
        ]
    ),
    "2016postVFPmcNOJER": jet_factory_factory(
        files=[
            "Summer19UL16_V7_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_Uncertainty_AK4PFPuppi.junc.txt",
        ]
    ),
    "2017mc": jet_factory_factory(
        files=[
            "Summer19UL17_V5_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_UncertaintySources_AK4PFPuppi.junc.txt",
            "Summer19UL17_V5_MC_Uncertainty_AK4PFPuppi.junc.txt",
            "Summer19UL17_JRV3_MC_PtResolution_AK4PFPuppi.jr.txt",
            "Summer19UL17_JRV3_MC_SF_AK4PFPuppi.jersf.txt",
        ]
    ),
    "2017mcNOJER": jet_factory_factory(
        files=[
            "Summer19UL17_V5_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_Uncertainty_AK4PFPuppi.junc.txt",
        ]
    ),
    "2018mc": jet_factory_factory(
        files=[
            "Summer19UL18_V5_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_UncertaintySources_AK4PFPuppi.junc.txt",
            "Summer19UL18_V5_MC_Uncertainty_AK4PFPuppi.junc.txt",
            "Summer19UL18_JRV2_MC_PtResolution_AK4PFPuppi.jr.txt",
            "Summer19UL18_JRV2_MC_SF_AK4PFPuppi.jersf.txt",
        ]
    ),
    "2018mcNOJER": jet_factory_factory(
        files=[
            "Summer19UL18_V5_MC_L1FastJet_AK4PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_L2Relative_AK4PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_Uncertainty_AK4PFPuppi.junc.txt",
        ]
    ),
}

fatjet_factory = {
    "2016preVFPmc": jet_factory_factory(
        files=[
            "Summer19UL16APV_V7_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_UncertaintySources_AK8PFPuppi.junc.txt",
            "Summer19UL16APV_V7_MC_Uncertainty_AK8PFPuppi.junc.txt",
            "Summer20UL16APV_JRV3_MC_PtResolution_AK8PFPuppi.jr.txt",
            "Summer20UL16APV_JRV3_MC_SF_AK8PFPuppi.jersf.txt",
        ]
    ),
    "2016preVFPmcNOJER": jet_factory_factory(
        files=[
            "Summer19UL16APV_V7_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL16APV_V7_MC_Uncertainty_AK8PFPuppi.junc.txt",
        ]
    ),
    "2016postVFPmc": jet_factory_factory(
        files=[
            "Summer19UL16_V7_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_UncertaintySources_AK8PFPuppi.junc.txt",
            "Summer19UL16_V7_MC_Uncertainty_AK8PFPuppi.junc.txt",
            "Summer20UL16_JRV3_MC_PtResolution_AK8PFPuppi.jr.txt",
            "Summer20UL16_JRV3_MC_SF_AK8PFPuppi.jersf.txt",
        ]
    ),
    "2016postVFPmcNOJER": jet_factory_factory(
        files=[
            "Summer19UL16_V7_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL16_V7_MC_Uncertainty_AK8PFPuppi.junc.txt",
        ]
    ),
    "2017mc": jet_factory_factory(
        files=[
            "Summer19UL17_V5_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_UncertaintySources_AK8PFPuppi.junc.txt",
            "Summer19UL17_V5_MC_Uncertainty_AK8PFPuppi.junc.txt",
            "Summer19UL17_JRV3_MC_PtResolution_AK8PFPuppi.jr.txt",
            "Summer19UL17_JRV3_MC_SF_AK8PFPuppi.jersf.txt",
        ]
    ),
    "2017mcNOJER": jet_factory_factory(
        files=[
            "Summer19UL17_V5_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL17_V5_MC_Uncertainty_AK8PFPuppi.junc.txt",
        ]
    ),
    "2018mc": jet_factory_factory(
        files=[
            "Summer19UL18_V5_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_UncertaintySources_AK8PFPuppi.junc.txt",
            "Summer19UL18_V5_MC_Uncertainty_AK8PFPuppi.junc.txt",
            "Summer19UL18_JRV2_MC_PtResolution_AK8PFPuppi.jr.txt",
            "Summer19UL18_JRV2_MC_SF_AK8PFPuppi.jersf.txt",
        ]
    ),
    "2018mcNOJER": jet_factory_factory(
        files=[
            "Summer19UL18_V5_MC_L1FastJet_AK8PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_L2Relative_AK8PFPuppi.jec.txt",
            "Summer19UL18_V5_MC_Uncertainty_AK8PFPuppi.junc.txt",
        ]
    ),
}
met_factory = CorrectedMETFactory(jec_name_map)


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
    'get_pho_loose_id_sf':      get_pho_loose_id_sf,
    'get_pho_tight_id_sf':      get_pho_tight_id_sf,
    'get_pho_trig_weight':      get_pho_trig_weight,
    'get_mu_loose_id_sf':       get_mu_loose_id_sf,
    'get_mu_tight_id_sf':       get_mu_tight_id_sf,
    'get_mu_loose_iso_sf':      get_mu_loose_iso_sf,
    'get_mu_tight_iso_sf':      get_mu_tight_iso_sf,
    'get_mu_trig_weight':       get_mu_trig_weight,
    'get_met_xy_correction':    XY_MET_Correction,
    'get_pu_weight':            get_pu_weight,
    'get_nlo_ewk_weight':       get_nlo_ewk_weight,
    'get_nnlo_nlo_weight':      get_nnlo_nlo_weight,
    'get_ttbar_weight':         get_ttbar_weight,
    'get_msd_corr':             get_msd_corr,
    'get_btag_weight':          BTagCorrector,
    'get_mu_rochester_sf':      get_mu_rochester_sf,
    'jet_factory':              jet_factory,
    'subjet_factory':           subjet_factory,
    'fatjet_factory':           fatjet_factory,
    'met_factory':              met_factory
}


save(corrections, f'{path}/corrections.coffea')
