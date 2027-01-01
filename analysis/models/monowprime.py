from __future__ import print_function, division
from optparse import OptionParser
from collections import defaultdict, OrderedDict
import concurrent.futures
import sys
import os
import rhalphalib as rl
import numpy as np
import pickle
import gzip
import json
import uncertainties as unc  
import uncertainties.unumpy as unumpy 
from coffea.util import load, save
from scipy import stats

rl.ParametericSample.PreferRooParametricHist = False

#For Claude: mass and recoil binning need updating. Based in the plots you made we need separate mass binning for boosted and resolved
mass_binning = [150., 200., 250., 300., 350., 400., 450., 500., 550., 600., 650., 700., 750., 800., 850., 900., 950., 1000., 1250., 1500., 1750., 2000., 2250., 2500., 2750., 3000., 3250.]
recoil_binning = [250., 310., 370., 3000.]

#For Claude: to check if the category map is correct
category_map = {"boosted": 1, "resolved": 0}

#For Claude: the `template` function needs updating. This one used to work with old coffea histograms. That being said the functionality should stay the same
def template(dictionary, process, systematic, recoil, region, category, mass, min_value=1e-5, read_sumw2=False):
    histogram = dictionary[region][process]
    nominal = histogram[{"systematic": "nominal"}].values().copy()
    sumw2 = histogram[{"systematic": "nominal"}].variances().copy()
    nominal=nominal[recoil, :, category_map[category]]
    sumw2=sumw2[recoil, :, category_map[category]]
    zerobins = nominal <= 0.
    output = nominal
    if "data" not in systematic:
        output[zerobins] = min_value
        sumw2[zerobins] = 0.
    if "nominal" not in systematic and "data" not in systematic:
        output = histogram[{"systematic": systematic}].values().copy()[recoil, :, category_map[category]]
        output[zerobins] = 1.
        output[~zerobins] /= nominal[~zerobins]
        output[~zerobins] = np.maximum(output[~zerobins], 1e-5)
        output[np.isnan(output)] = 1.
    binning = histogram.axes["mWprime"].edges
    if read_sumw2:
        return (output, binning, 'mWprime'+mass, sumw2)
    return (output, binning, 'mWprime'+mass)

# Smoothing of a shape variation, as in the Run 3 mono-jet analysis (Gaussian smoothing of the ratio of the
# varied template to the nominal one, for bins of different widths). Not used by default: to be applied to the
# first element of what template() returns for a variation, if the variation fluctuates from bin to bin.
#   ratio:   varied over nominal, one value per mWprime bin
#   binning: edges of the mWprime bins
#   sigma:   width of the Gaussian, in points of the fine grid (fine_factor points per bin on average)
def smooth(ratio, binning, sigma=5, fine_factor=10):
    from scipy.interpolate import interp1d
    from scipy.ndimage import gaussian_filter1d
    nbins = len(ratio)
    centers = (binning[:-1] + binning[1:]) / 2
    # The ratio on a fine grid of equal steps: each point takes the value of the nearest bin centre
    fine_x = np.linspace(binning[0], binning[-1], nbins * fine_factor)
    # Beyond the last bin centre: 20% of the last bin and 80% of the third from last, against fluctuations of the last bins
    fill_last = 0.2 * ratio[-1] + 0.8 * ratio[-3]
    interpolator = interp1d(centers, ratio, kind="nearest", bounds_error=False, fill_value=(ratio[0], fill_last))
    fine_ratio = interpolator(fine_x)
    # Gaussian smoothing on the fine grid
    smoothed_fine = gaussian_filter1d(fine_ratio, sigma=sigma)
    # Back to the bins: mean of the smoothed points inside each bin
    smoothed = np.array(ratio, dtype=float)
    for i in range(nbins):
        inside = (fine_x >= binning[i]) & (fine_x < binning[i + 1])
        if np.any(inside):
            smoothed[i] = np.mean(smoothed_fine[inside])
    return smoothed

def remap_histograms(hists):
    data_hists = {}
    bkg_hists = {}
    signal_hists = {}

    # For Claude: the mapping needs updating
    # The datasets are already grouped into processes by macros/scale.py:
    # background: Z+jets (Z to nu nu), W+jets, TT, ST, WW, WZ, ZZ, QCD; data: JetMET, EGamma; one process per signal mass point
    for key in hists["data"].keys():
        bkg_hists[key] = dict(hists["bkg"][key])
        signal_hists[key] = dict(hists["sig"][key])
        data_hists[key] = dict(hists["data"][key])

    # Diboson: sum of WW, WZ and ZZ
    bkg_hists["template"]["VV"] = bkg_hists["template"]["WW"] + bkg_hists["template"]["WZ"] + bkg_hists["template"]["ZZ"]

    hists = {"bkg": bkg_hists, "sig": signal_hists, "data": data_hists}

    return hists

def makeTF(num, den):

    tf = num.getExpectation()/den.getExpectation()
    num=unumpy.uarray( num._nominal, np.minimum(np.sqrt(num._sumw2),num._nominal) )
    den=unumpy.uarray( den._nominal, np.minimum(np.sqrt(den._sumw2),den._nominal) )
    ratio=num/den
    unc = unumpy.std_devs(ratio)/unumpy.nominal_values(ratio)
    
    return tf, unc


def addBBLiteSyst(channel, epsilon=1e-5, effect_threshold=0.01, threshold=0, include_signal=0, channel_name=None):
    """
    Barlow-Beeston-lite method i.e. single stats parameter for all processes per bin.
    Same general algorithm as described in
    https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/part2/bin-wise-stats/
    but *without the analytic minimisation*.
    `include_signal` only refers to whether signal stats are included in the *decision* to use bb-lite or not.
    """
    if not len(channel._samples):
        raise RuntimeError("Channel %r has no samples for which to run autoMCStats" % (channel))
    
    name = channel._name if channel_name is None else channel_name
    
    first_sample = channel._samples[list(channel._samples.keys())[0]]

    ntot_bb, etot2_bb = np.zeros_like(first_sample._nominal), np.zeros_like(first_sample._sumw2)
    ntot, etot2 = np.zeros_like(first_sample._nominal), np.zeros_like(first_sample._sumw2)
    
    for sample in channel._samples.values():
        if isinstance(sample, rl.TransferFactorSample):
            ntot += sample._nominal_values
            etot2 += (sample._stat_unc*sample._nominal_values)**2
        elif isinstance(sample, rl.TemplateSample):
            ntot += sample._nominal
            etot2 += sample._sumw2
            if not include_signal and sample._sampletype == rl.Sample.SIGNAL:
                continue
            ntot_bb += sample._nominal
            etot2_bb += sample._sumw2
        else:
            continue

    for sample in channel._samples.values():
        if not isinstance(sample, rl.TransferFactorSample):
            continue
        channel._samples[sample.name] = rl.TransferFactorSample(sample.name, 
                                                             rl.Sample.BACKGROUND, 
                                                             sample.transferfactor, 
                                                             sample.dependentsample, 
                                                             nominal_values=sample.nominal_values, 
                                                             stat_unc=np.sqrt(etot2)/ntot, 
                                                             channel_name=name)
        
    for i in range(first_sample.observable.nbins):
        if etot2[i] <= 0.0:
            continue
        elif etot2_bb[i] <= 0:
            # this means there is signal but no background, so create stats unc. for signal only
            for sample in channel._samples.values():
                if sample._sampletype == rl.Sample.SIGNAL:
                    sample_name = None if channel_name is None else channel_name + "_" + sample._name[sample._name.find("_") + 1 :]
                    sample.autoMCStats(epsilon=epsilon, sample_name=sample_name, bini=i)
    
            continue

        neff_bb = ntot_bb[i]**2 / etot2_bb[i]
        if neff_bb <= threshold:
            for sample in channel._samples.values():
                sample_name = None if channel_name is None else channel_name + "_" + sample._name[sample._name.find("_") + 1 :]
                sample.autoMCStats(epsilon=epsilon, sample_name=sample_name, bini=i)
        else:
            effect_up = np.ones_like(first_sample._nominal)
            effect_down = np.ones_like(first_sample._nominal)

            effect = np.sqrt(etot2[i])/ntot[i]
            if effect < effect_threshold:
                continue
            effect_up[i] = 1.0 + min(1.0, effect)
            effect_down[i] = max(epsilon, 1.0 - min(1.0, effect))
    
            param = rl.NuisanceParameter(name + "_mcstat_bin%i" % i, combinePrior="shape")
    
            for sample in channel._samples.values():
                if not isinstance(sample, rl.TemplateSample):
                    continue
                if sample._nominal[i] <= 1e-5:
                    continue
                #print(sample._name, i, effect, name + "_mcstat_bin%i" % i)
                sample.setParamEffect(param, effect_up, effect_down)
                

#For Claude: this used to work for multiple year. We don't want to get rid of this though, we will most likely run multiple years soon
def addBtagSyst(dictionary, recoil, process, region, templ, category, mass):
    # One year: the processor stores the total up and down variations
    btagUp = template(dictionary, process, "btagSFbcUp", recoil, region, category, mass)[0]
    btagDown = template(dictionary, process, "btagSFbcDown", recoil, region, category, mass)[0]
    templ.setParamEffect(btagSFbc, btagUp, btagDown)
    btagUp = template(dictionary, process, "btagSFlightUp", recoil, region, category, mass)[0]
    btagDown = template(dictionary, process, "btagSFlightDown", recoil, region, category, mass)[0]
    templ.setParamEffect(btagSFlight, btagUp, btagDown)
    # Several years: parts correlated and uncorrelated among the years (not stored by the processor yet)
    #btagUp = template(dictionary, process, "btagSFbc_correlatedUp", recoil, region, category, mass)[0]
    #btagDown = template(dictionary, process, "btagSFbc_correlatedDown", recoil, region, category, mass)[0]
    #templ.setParamEffect(btagSFbc_correlated, btagUp, btagDown)
    #btagUp = template(dictionary, process, "btagSFbc_uncorrelatedUp", recoil, region, category, mass)[0]
    #btagDown = template(dictionary, process, "btagSFbc_uncorrelatedDown", recoil, region, category, mass)[0]
    #templ.setParamEffect(btagSFbc, btagUp, btagDown)
    #btagUp = template(dictionary, process, "btagSFlight_correlatedUp", recoil, region, category, mass)[0]
    #btagDown = template(dictionary, process, "btagSFlight_correlatedDown", recoil, region, category, mass)[0]
    #templ.setParamEffect(btagSFlight_correlated, btagUp, btagDown)
    #btagUp = template(dictionary, process, "btagSFlight_uncorrelatedUp", recoil, region, category, mass)[0]
    #btagDown = template(dictionary, process, "btagSFlight_uncorrelatedDown", recoil, region, category, mass)[0]
    #templ.setParamEffect(btagSFlight, btagUp, btagDown)

#For Claude: this is just a placeholder for the moment
def addTopTagSyst(dictionary, recoil, process, region, templ, category, mass):
    toptagUp = template(dictionary, process, 'toptagUp', recoil, region, category, mass)[0]
    toptagDown = template(dictionary, process, 'toptagDown', recoil, region, category, mass)[0]
    templ.setParamEffect(toptag, toptagUp, toptagDown)

#For Claude: this must change to adapt to the new V+jets uncertainties
def addVJetsSyst(dictionary, recoil, process, region, templ, category):
    def addSyst(dictionary, recoil, process, region, templ, category, syst, string):
        histogram = dictionary[region][process]
        nominal=histogram[{"systematic": "nominal"}].values()[recoil, :, category_map[category]]
        up=histogram[{"systematic": string+"Up"}].values()[recoil, :, category_map[category]]
        down=histogram[{"systematic": string+"Down"}].values()[recoil, :, category_map[category]]
        systUp = np.array( up.sum() / nominal.sum() )
        systUp[np.isnan(systUp)] = 1.
        systUp = systUp.sum()
        templ.setParamEffect(syst, systUp)
    addSyst(dictionary, recoil, process, region, templ, category, nlo_ewk, "nlo_ewk")
    #addSyst(dictionary, recoil, process, region, templ, category, ew1, "ew1")
    #addSyst(dictionary, recoil, process, region, templ, category, ew2W, "ew2W")
    #addSyst(dictionary, recoil, process, region, templ, category, ew2Z, "ew2Z")
    #addSyst(dictionary, recoil, process, region, templ, category, ew3W, "ew3W")
    #addSyst(dictionary, recoil, process, region, templ, category, ew3Z, "ew3Z")
    #addSyst(dictionary, recoil, process, region, templ, category, mix, "mix")
    #addSyst(dictionary, recoil, process, region, templ, category, qcd1, "qcd1")
    #addSyst(dictionary, recoil, process, region, templ, category, qcd2, "qcd2")
    #addSyst(dictionary, recoil, process, region, templ, category, qcd3, "qcd3")
    #addSyst(dictionary, recoil, process, region, templ, category, muF, "muF")
    #addSyst(dictionary, recoil, process, region, templ, category, muR, "muR")

# Luminosity: one lnN per year.
# 2024: 1.6%, preliminary (CMS-DP-2026-003). 2025: 5%, preliminary, uncorrelated with the previous years.
# From https://twiki.cern.ch/twiki/bin/view/CMS/LumiRecommendationsRun3 (2024: December 2025, 2025: February 2026).
# With several years, the part correlated among 2022, 2023 and 2024 is given there as (lnN):
#   2022+2023+2024: lumi_1 1.0138 / 1.0017 / 1.0020, lumi_2 - / 1.0127 / 1.0068, lumi_3 - / - / 1.0144
#   2023+2024:      lumi_1 1.0115 / -, lumi_2 1.0056 / 1.0161
def addLumiSyst(templ, year):
    vlumi={
        '2016': 1.01,
        '2017': 1.02,
        '2018': 1.015,
        '2024': 1.016,
        '2025': 1.05,
    }
    vlumi_corr={
        '2016': 1.006,
        '2017': 1.009,
        '2018': 1.02,
    }
    vlumi_1718={
        '2017': 1.006,
        '2018': 1.002,
    }
    templ.setParamEffect(lumi, vlumi[year])
    if year in vlumi_corr: templ.setParamEffect(lumi_corr, vlumi_corr[year])
    if year in vlumi_1718: templ.setParamEffect(lumi_1718, vlumi_1718[year])

def addPileupSyst(templ):
    templ.setParamEffect(pu, 1.01)

# Jet energy scale (total), jet energy resolution and unclustered energy: shape variations from the templates.
# Each moves the jets and the missing transverse momentum together in the processor, so there is no separate
# uncertainty for the missing transverse momentum.
def addJESSyst(dictionary, recoil, process, region, templ, category, mass):
    jesUp = template(dictionary, process, "JES_TotalUp", recoil, region, category, mass)[0]
    jesDown = template(dictionary, process, "JES_TotalDown", recoil, region, category, mass)[0]
    templ.setParamEffect(jes, jesUp, jesDown)
    jerUp = template(dictionary, process, "JERUp", recoil, region, category, mass)[0]
    jerDown = template(dictionary, process, "JERDown", recoil, region, category, mass)[0]
    templ.setParamEffect(jer, jerUp, jerDown)
    uesUp = template(dictionary, process, "UESUp", recoil, region, category, mass)[0]
    uesDown = template(dictionary, process, "UESDown", recoil, region, category, mass)[0]
    templ.setParamEffect(ues, uesUp, uesDown)

# Theory variations: shape variations from the templates. Each varied template is normalised by macros/scale.py
# with the sum of the generator weights of that variation: the effect on the total cross section is not included
# (it is in the normalisation uncertainties), the effect on acceptance and shape is.
# The nuisance is an argument of each function: the calls for the processes taken from simulation all pass the same
# one, which correlates them, and the calls for the signal pass a different one. The nuisances are defined once,
# with their names, where all the others are (rhalphalib writes one datacard line per nuisance object, not per name).
# Not every sample has every variation: diboson, generated with Pythia alone, has no scale and PDF weights, and
# the privately produced signal has no PDF variation. The functions are called only where the variation exists.

# Renormalisation and factorisation scales
def addScaleSyst(dictionary, recoil, process, region, templ, category, mass, nuisance):
    scaleUp = template(dictionary, process, "scaleUp", recoil, region, category, mass)[0]
    scaleDown = template(dictionary, process, "scaleDown", recoil, region, category, mass)[0]
    templ.setParamEffect(nuisance, scaleUp, scaleDown)

# Parton shower: initial- and final-state radiation
def addPartonShowerSyst(dictionary, recoil, process, region, templ, category, mass, nuisance_isr, nuisance_fsr):
    isrUp = template(dictionary, process, "ISRUp", recoil, region, category, mass)[0]
    isrDown = template(dictionary, process, "ISRDown", recoil, region, category, mass)[0]
    templ.setParamEffect(nuisance_isr, isrUp, isrDown)
    fsrUp = template(dictionary, process, "FSRUp", recoil, region, category, mass)[0]
    fsrDown = template(dictionary, process, "FSRDown", recoil, region, category, mass)[0]
    templ.setParamEffect(nuisance_fsr, fsrUp, fsrDown)

# PDF and alpha_S
def addPDFSyst(dictionary, recoil, process, region, templ, category, mass, nuisance):
    pdfUp = template(dictionary, process, "pdfUp", recoil, region, category, mass)[0]
    pdfDown = template(dictionary, process, "pdfDown", recoil, region, category, mass)[0]
    templ.setParamEffect(nuisance, pdfUp, pdfDown)

#For Claude: all the 'Norm' uncertainties are uncertainties in the cross sections. Let's update using mono-jet numbers.
def addSingleTopNormSyst(templ):
    templ.setParamEffect(st_norm, 1.1)

def addTTbarNormSyst(templ):
    templ.setParamEffect(ttMC_norm, 1.1)

def addDibosonNormSyst(templ):
    templ.setParamEffect(vv_norm, 1.2)

def addDrellYanNormSyst(templ):
    templ.setParamEffect(zjets_norm, 1.2)

def addWjetsNormSyst(templ):
    templ.setParamEffect(wjets_norm, 1.4)

#For Claude: I believe that we can add these ones at the bottom together with other lnN uncertainties, but we need to check
def addMETTrigSyst(templ, year):
    if '2016' in year:
        templ.setParamEffect(trig_met, 1.02)
    else:
        templ.setParamEffect(trig_met, 1.01)

def addEleIDSyst(templ, year):
    if '2016' in year:
        templ.setParamEffect(id_e, 1.02)
    else:
        templ.setParamEffect(id_e, 1.03)


    
def model(year, mass, recoil, category):

    model_id = year + category + "mass" + mass+ "recoil" + str(recoil)
    #print(model_id)
    model = rl.Model(model_id)

    ###
    ###
    # Signal region
    ###
    ###

    ch_name = "sr" + model_id
    sr = rl.Channel(ch_name)
    model.addChannel(sr)

    ###
    # Add data distribution to the channel
    ###

    #For Claude: let's use fake data for all categories (i.e. "boosted" and "resolved")
    if options.fakedata:
        dataTemplate = template(data, "FakeData", "data", recoil, "sr", category, mass)
    else:
        dataTemplate = template(data, "JetMET", "data", recoil, "sr", category, mass)
    sr.setObservation(dataTemplate)

    ###
    # MC-driven processes
    ###

    if isttMC: 
        sr_ttTemplate = template(background, "TT", "nominal", recoil, "sr", category, mass, read_sumw2=True)
        sr_tt = rl.TemplateSample("sr" + model_id + "_ttMC",rl.Sample.BACKGROUND,sr_ttTemplate)
        addLumiSyst(sr_tt, year)
        addPileupSyst(sr_tt)
        addJESSyst(background, recoil, "TT", "sr", sr_tt, category, mass)
        addScaleSyst(background, recoil, "TT", "sr", sr_tt, category, mass, scale)
        addPartonShowerSyst(background, recoil, "TT", "sr", sr_tt, category, mass, isr, fsr)
        addPDFSyst(background, recoil, "TT", "sr", sr_tt, category, mass, pdf)
        addMETTrigSyst(sr_tt, year)
        sr_tt.setParamEffect(veto_tau, nveto_tau)
        addTTbarNormSyst(sr_tt)
        addBtagSyst(background, recoil, "TT", "sr", sr_tt, category, mass)
        sr.addSample(sr_tt)
        
    sr_wjetsTemplate = template(background, "W+jets", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_wjets = rl.TemplateSample( "sr" + model_id + "_wjetsMC", rl.Sample.BACKGROUND, sr_wjetsTemplate)
    addLumiSyst(sr_wjets, year)
    addPileupSyst(sr_wjets)
    addJESSyst(background, recoil, "W+jets", "sr", sr_wjets, category, mass)
    addScaleSyst(background, recoil, "W+jets", "sr", sr_wjets, category, mass, scale)
    addPartonShowerSyst(background, recoil, "W+jets", "sr", sr_wjets, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "W+jets", "sr", sr_wjets, category, mass, pdf)
    addMETTrigSyst(sr_wjets, year)
    sr_wjets.setParamEffect(veto_tau, nveto_tau)
    addWjetsNormSyst(sr_wjets)
    addBtagSyst(background, recoil, "W+jets", "sr", sr_wjets, category, mass)
    addVJetsSyst(background, recoil, "W+jets", "sr", sr_wjets, category)
    sr.addSample(sr_wjets)

    sr_zjetsTemplate = template(background, "Z+jets", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_zjets = rl.TemplateSample(ch_name + "_zjetsMC", rl.Sample.BACKGROUND, sr_zjetsTemplate)
    addLumiSyst(sr_zjets, year)
    addPileupSyst(sr_zjets)
    addJESSyst(background, recoil, "Z+jets", "sr", sr_zjets, category, mass)
    addScaleSyst(background, recoil, "Z+jets", "sr", sr_zjets, category, mass, scale)
    addPartonShowerSyst(background, recoil, "Z+jets", "sr", sr_zjets, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "Z+jets", "sr", sr_zjets, category, mass, pdf)
    addMETTrigSyst(sr_zjets, year)
    sr_zjets.setParamEffect(veto_tau, nveto_tau)
    addDrellYanNormSyst(sr_zjets)
    addBtagSyst(background, recoil, "Z+jets", "sr", sr_zjets, category, mass)
    addVJetsSyst(background, recoil, "Z+jets", "sr", sr_zjets, category)
    sr.addSample(sr_zjets)

    sr_stTemplate = template(background, "ST", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_st = rl.TemplateSample(ch_name + "_stMC", rl.Sample.BACKGROUND, sr_stTemplate)
    addLumiSyst(sr_st, year)
    addPileupSyst(sr_st)
    addJESSyst(background, recoil, "ST", "sr", sr_st, category, mass)
    addScaleSyst(background, recoil, "ST", "sr", sr_st, category, mass, scale)
    addPartonShowerSyst(background, recoil, "ST", "sr", sr_st, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "ST", "sr", sr_st, category, mass, pdf)
    addMETTrigSyst(sr_st, year)
    sr_st.setParamEffect(veto_tau, nveto_tau)
    addSingleTopNormSyst(sr_st)
    addBtagSyst(background, recoil, "ST", "sr", sr_st, category, mass)
    sr.addSample(sr_st)

    sr_vvTemplate = template(background, "VV", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_vv = rl.TemplateSample(ch_name + "_vvMC", rl.Sample.BACKGROUND, sr_vvTemplate)
    addLumiSyst(sr_vv, year)
    addPileupSyst(sr_vv)
    addJESSyst(background, recoil, "VV", "sr", sr_vv, category, mass)
    addPartonShowerSyst(background, recoil, "VV", "sr", sr_vv, category, mass, isr, fsr)
    addMETTrigSyst(sr_vv, year)
    sr_vv.setParamEffect(veto_tau, nveto_tau)
    addDibosonNormSyst(sr_vv)
    addBtagSyst(background, recoil, "VV", "sr", sr_vv, category, mass)
    sr.addSample(sr_vv)

    sr_qcdTemplate = template(background, "QCD", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_qcd = rl.TemplateSample(ch_name + "_qcdMC", rl.Sample.BACKGROUND, sr_qcdTemplate)
    addLumiSyst(sr_qcd, year)
    addPileupSyst(sr_qcd)
    addJESSyst(background, recoil, "QCD", "sr", sr_qcd, category, mass)
    addScaleSyst(background, recoil, "QCD", "sr", sr_qcd, category, mass, scale)
    addPartonShowerSyst(background, recoil, "QCD", "sr", sr_qcd, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "QCD", "sr", sr_qcd, category, mass, pdf)
    addMETTrigSyst(sr_qcd, year)
    sr_qcd.setParamEffect(veto_tau, nveto_tau)
    sr_qcd.setParamEffect(qcdsig_norm, nqcd_norm)
    addBtagSyst(background, recoil, "QCD", "sr", sr_qcd, category, mass)
    sr.addSample(sr_qcd)

    ###
    # Add BB-lite
    ###

    addBBLiteSyst(sr)

    ###
    # top-antitop data-driven model
    ###

    if not isttMC:
        sr_ttTemplate = template(background, "TT", "nominal", recoil, "sr", category, mass, min_value=1., read_sumw2=True)
        sr_ttMC = rl.TemplateSample("sr" + model_id + "_ttMC",rl.Sample.BACKGROUND,sr_ttTemplate)
        addMETTrigSyst(sr_ttMC, year)
        
        sr_ttObservable = rl.Observable("mWprime"+mass, sr_ttTemplate[1])
        sr_ttBinYields = np.array([rl.IndependentParameter(ch_name + "_tt_mu"+str(b), sr_ttTemplate[0][b], 1e-5, sr_ttTemplate[0].max()*2) for b in range(len(sr_ttTemplate[0]))])
        sr_tt = rl.ParametericSample(ch_name + "_tt", rl.Sample.BACKGROUND, sr_ttObservable, sr_ttBinYields)
        sr.addSample(sr_tt)

    ###
    # Signal
    ###

    
    for s in signal["sr"]:
        sr_signalTemplate = template(signal, s, "nominal", recoil, "sr", category, mass, read_sumw2=True)
        sr_signal = rl.TemplateSample(ch_name + "_" + str(s), rl.Sample.SIGNAL, sr_signalTemplate)
        addLumiSyst(sr_signal, year)
        addPileupSyst(sr_signal)
        addJESSyst(signal, recoil, str(s), "sr", sr_signal, category, mass)
        addScaleSyst(signal, recoil, str(s), "sr", sr_signal, category, mass, scale_signal)
        addPartonShowerSyst(signal, recoil, str(s), "sr", sr_signal, category, mass, isr_signal, fsr_signal)
        addMETTrigSyst(sr_signal, year)
        sr_signal.setParamEffect(veto_tau, nveto_tau)
        addBtagSyst(signal, recoil, str(s), "sr", sr_signal, category, mass)
        sr.addSample(sr_signal)

    ###
    # End of SR
    ###

    ###
    ##
    # Single muon top control region
    ##
    ###

    ch_name = "tmcr" + model_id
    tmcr = rl.Channel(ch_name)
    model.addChannel(tmcr)

    ###
    # Add data distribution to the channel
    ###

    dataTemplate = template(data, "JetMET", "data", recoil, "tmcr", category, mass)
    tmcr.setObservation(dataTemplate)
    
    ###
    # MC-driven processes
    ###

    if isttMC:
        tmcr_ttTemplate = template(background, "TT", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
        tmcr_tt = rl.TemplateSample("tmcr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tmcr_ttTemplate)
        addLumiSyst(tmcr_tt, year)
        addPileupSyst(tmcr_tt)
        addJESSyst(background, recoil, "TT", "tmcr", tmcr_tt, category, mass)
        addScaleSyst(background, recoil, "TT", "tmcr", tmcr_tt, category, mass, scale)
        addPartonShowerSyst(background, recoil, "TT", "tmcr", tmcr_tt, category, mass, isr, fsr)
        addPDFSyst(background, recoil, "TT", "tmcr", tmcr_tt, category, mass, pdf)
        addMETTrigSyst(tmcr_tt, year)
        tmcr_tt.setParamEffect(veto_tau, nveto_tau)
        addTTbarNormSyst(tmcr_tt)
        tmcr_tt.setParamEffect(id_mu, nlepton)
        tmcr_tt.setParamEffect(iso_mu, nlepton)
        addBtagSyst(background, recoil, "TT", "tmcr", tmcr_tt, category, mass)
        tmcr.addSample(tmcr_tt)

    tmcr_wjetsTemplate = template(background, "W+jets", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_wjets = rl.TemplateSample(ch_name + "_wjetsMC", rl.Sample.BACKGROUND, tmcr_wjetsTemplate)
    addLumiSyst(tmcr_wjets, year)
    addPileupSyst(tmcr_wjets)
    addJESSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category, mass)
    addScaleSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category, mass, scale)
    addPartonShowerSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category, mass, pdf)
    addMETTrigSyst(tmcr_wjets, year)
    tmcr_wjets.setParamEffect(veto_tau, nveto_tau)
    addWjetsNormSyst(tmcr_wjets)
    tmcr_wjets.setParamEffect(id_mu, nlepton)
    tmcr_wjets.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category, mass)
    addVJetsSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category)
    tmcr.addSample(tmcr_wjets)

    tmcr_stTemplate = template(background, "ST", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_st = rl.TemplateSample(ch_name + "_stMC", rl.Sample.BACKGROUND, tmcr_stTemplate)
    addLumiSyst(tmcr_st, year)
    addPileupSyst(tmcr_st)
    addJESSyst(background, recoil, "ST", "tmcr", tmcr_st, category, mass)
    addScaleSyst(background, recoil, "ST", "tmcr", tmcr_st, category, mass, scale)
    addPartonShowerSyst(background, recoil, "ST", "tmcr", tmcr_st, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "ST", "tmcr", tmcr_st, category, mass, pdf)
    addMETTrigSyst(tmcr_st, year)
    tmcr_st.setParamEffect(veto_tau, nveto_tau)
    addSingleTopNormSyst(tmcr_st)
    tmcr_st.setParamEffect(id_mu, nlepton)
    tmcr_st.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoil, "ST", "tmcr", tmcr_st, category, mass)
    tmcr.addSample(tmcr_st)

    tmcr_vvTemplate = template(background, "VV", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_vv = rl.TemplateSample(ch_name + "_vvMC", rl.Sample.BACKGROUND, tmcr_vvTemplate)
    addLumiSyst(tmcr_vv, year)
    addPileupSyst(tmcr_vv)
    addJESSyst(background, recoil, "VV", "tmcr", tmcr_vv, category, mass)
    addPartonShowerSyst(background, recoil, "VV", "tmcr", tmcr_vv, category, mass, isr, fsr)
    addMETTrigSyst(tmcr_vv, year)
    tmcr_vv.setParamEffect(veto_tau, nveto_tau)
    addDibosonNormSyst(tmcr_vv)
    tmcr_vv.setParamEffect(id_mu, nlepton)
    tmcr_vv.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoil, "VV", "tmcr", tmcr_vv, category, mass)
    tmcr.addSample(tmcr_vv)

    tmcr_qcdTemplate = template(background, "QCD", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_qcd = rl.TemplateSample(ch_name + "_qcdMC", rl.Sample.BACKGROUND, tmcr_qcdTemplate)
    addLumiSyst(tmcr_qcd, year)
    addPileupSyst(tmcr_qcd)
    addJESSyst(background, recoil, "QCD", "tmcr", tmcr_qcd, category, mass)
    addScaleSyst(background, recoil, "QCD", "tmcr", tmcr_qcd, category, mass, scale)
    addPartonShowerSyst(background, recoil, "QCD", "tmcr", tmcr_qcd, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "QCD", "tmcr", tmcr_qcd, category, mass, pdf)
    addMETTrigSyst(tmcr_qcd, year)
    tmcr_qcd.setParamEffect(veto_tau, nveto_tau)
    tmcr_qcd.setParamEffect(qcdmu_norm, nqcd_norm)
    tmcr_qcd.setParamEffect(id_mu, nlepton)
    tmcr_qcd.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoil, "QCD", "tmcr", tmcr_qcd, category, mass)
    tmcr.addSample(tmcr_qcd)

    ###
    # top-antitop data-driven model
    ###

    if not isttMC:
        tmcr_ttTemplate = template(background, "TT", "nominal", recoil, "tmcr", category, mass, min_value=1., read_sumw2=True)
        tmcr_ttMC = rl.TemplateSample("tmcr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tmcr_ttTemplate)
        addMETTrigSyst(tmcr_ttMC, year)
        tmcr_ttMC.setParamEffect(id_mu, nlepton)
        tmcr_ttMC.setParamEffect(iso_mu, nlepton)
        
        tf, unc = makeTF(tmcr_ttMC, sr_ttMC)
        tmcr_tt = rl.TransferFactorSample(ch_name + "_tt", rl.Sample.BACKGROUND, tf, sr._samples[sr_tt.name], nominal_values=tmcr_ttMC._nominal, stat_unc=unc)
        tmcr.addSample(tmcr_tt)

    ###
    # Add BB-lite
    ###

    addBBLiteSyst(tmcr)

    

    ###
    # End of single muon top control region
    ###

    ###
    ###
    # Single electron top control region
    ###
    ###

    ch_name = "tecr" + model_id
    tecr = rl.Channel(ch_name)
    model.addChannel(tecr)

    ###
    # Add data distribution to the channel
    ###

    #For Claude: there is no different dataset name per year anymore
    dataTemplate = template(data, "EGamma", "data", recoil, "tecr", category, mass)
    tecr.setObservation(dataTemplate)
    
    ###
    # MC-driven processes
    ###

    if isttMC:
        tecr_ttTemplate = template(background, "TT", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
        tecr_tt = rl.TemplateSample("tecr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tecr_ttTemplate)
        addLumiSyst(tecr_tt, year)
        addPileupSyst(tecr_tt)
        addJESSyst(background, recoil, "TT", "tecr", tecr_tt, category, mass)
        addScaleSyst(background, recoil, "TT", "tecr", tecr_tt, category, mass, scale)
        addPartonShowerSyst(background, recoil, "TT", "tecr", tecr_tt, category, mass, isr, fsr)
        addPDFSyst(background, recoil, "TT", "tecr", tecr_tt, category, mass, pdf)
        tecr_tt.setParamEffect(trig_e, ntrig_e)
        tecr_tt.setParamEffect(veto_tau, nveto_tau)
        addTTbarNormSyst(tecr_tt)
        addEleIDSyst(tecr_tt, year)
        tecr_tt.setParamEffect(reco_e, nlepton)
        addBtagSyst(background, recoil, "TT", "tecr", tecr_tt, category, mass)
        tecr.addSample(tecr_tt)
        
    tecr_wjetsTemplate = template(background, "W+jets", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_wjets = rl.TemplateSample(ch_name + "_wjetsMC", rl.Sample.BACKGROUND, tecr_wjetsTemplate)
    addLumiSyst(tecr_wjets, year)
    addPileupSyst(tecr_wjets)
    addJESSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category, mass)
    addScaleSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category, mass, scale)
    addPartonShowerSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category, mass, pdf)
    tecr_wjets.setParamEffect(trig_e, ntrig_e)
    tecr_wjets.setParamEffect(veto_tau, nveto_tau)
    addWjetsNormSyst(tecr_wjets)
    addEleIDSyst(tecr_wjets, year)
    tecr_wjets.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category, mass)
    addVJetsSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category)
    tecr.addSample(tecr_wjets)

    tecr_stTemplate = template(background, "ST", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_st = rl.TemplateSample(ch_name + "_stMC", rl.Sample.BACKGROUND, tecr_stTemplate)
    addLumiSyst(tecr_st, year)
    addPileupSyst(tecr_st)
    addJESSyst(background, recoil, "ST", "tecr", tecr_st, category, mass)
    addScaleSyst(background, recoil, "ST", "tecr", tecr_st, category, mass, scale)
    addPartonShowerSyst(background, recoil, "ST", "tecr", tecr_st, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "ST", "tecr", tecr_st, category, mass, pdf)
    tecr_st.setParamEffect(trig_e, ntrig_e)
    tecr_st.setParamEffect(veto_tau, nveto_tau)
    addSingleTopNormSyst(tecr_st)
    addEleIDSyst(tecr_st, year)
    tecr_st.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoil, "ST", "tecr", tecr_st, category, mass)
    tecr.addSample(tecr_st)

    tecr_vvTemplate = template(background, "VV", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_vv = rl.TemplateSample(ch_name + "_vvMC", rl.Sample.BACKGROUND, tecr_vvTemplate)
    addLumiSyst(tecr_vv, year)
    addPileupSyst(tecr_vv)
    addJESSyst(background, recoil, "VV", "tecr", tecr_vv, category, mass)
    addPartonShowerSyst(background, recoil, "VV", "tecr", tecr_vv, category, mass, isr, fsr)
    tecr_vv.setParamEffect(trig_e, ntrig_e)
    tecr_vv.setParamEffect(veto_tau, nveto_tau)
    addDibosonNormSyst(tecr_vv)
    addEleIDSyst(tecr_vv, year)
    tecr_vv.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoil, "VV", "tecr", tecr_vv, category, mass)
    tecr.addSample(tecr_vv)

    tecr_qcdTemplate = template(background, "QCD", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_qcd = rl.TemplateSample(ch_name + "_qcdMC", rl.Sample.BACKGROUND, tecr_qcdTemplate)
    addLumiSyst(tecr_qcd, year)
    addPileupSyst(tecr_qcd)
    addJESSyst(background, recoil, "QCD", "tecr", tecr_qcd, category, mass)
    addScaleSyst(background, recoil, "QCD", "tecr", tecr_qcd, category, mass, scale)
    addPartonShowerSyst(background, recoil, "QCD", "tecr", tecr_qcd, category, mass, isr, fsr)
    addPDFSyst(background, recoil, "QCD", "tecr", tecr_qcd, category, mass, pdf)
    tecr_qcd.setParamEffect(trig_e, ntrig_e)
    tecr_qcd.setParamEffect(veto_tau, nveto_tau)
    tecr_qcd.setParamEffect(qcde_norm, nqcd_norm)
    addEleIDSyst(tecr_qcd, year)
    tecr_qcd.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoil, "QCD", "tecr", tecr_qcd, category, mass)
    tecr.addSample(tecr_qcd)

    ###
    # top-antitop data-driven model
    ###

    if not isttMC:
        tecr_ttTemplate = template(background, "TT", "nominal", recoil, "tecr", category, mass, min_value=1., read_sumw2=True)
        tecr_ttMC = rl.TemplateSample("tecr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tecr_ttTemplate)
        tecr_ttMC.setParamEffect(trig_e, ntrig_e)
        addEleIDSyst(tecr_ttMC, year)
        tecr_ttMC.setParamEffect(reco_e, nlepton)
    
        tf, unc = makeTF(tecr_ttMC, sr_ttMC)
        tecr_tt = rl.TransferFactorSample(ch_name + "_tt", rl.Sample.BACKGROUND, tf, sr._samples[sr_tt.name], nominal_values=tecr_ttMC._nominal, stat_unc=unc)
        tecr.addSample(tecr_tt)

    ###
    # Add BB-lite
    ###

    addBBLiteSyst(tecr)

    ###
    # End of single electron top control region
    ###

    return model


if __name__ == "__main__":
    if not os.path.exists("datacards"):
        os.mkdir("datacards")
    if not os.path.exists("data/models"):
        os.mkdir("data/models")
    parser = OptionParser()
    parser.add_option("-y", "--year", help="year", dest="year", default="2024")
    parser.add_option("-m", "--mass", help="mass", dest="mass", default="150to3250")
    parser.add_option("-f", "--fakedata", help="replace data to sum of backgrounds", action="store_true", dest="fakedata")
    (options, args) = parser.parse_args()
    year = options.year
    mass = options.mass
    
   
    ###
    ###
    # Prepare histograms for the fit
    ###
    ###
    
    ###
    # Split mass range
    # For Claude: we will most likely do not need this. It is indended to split the mass range in two, one half has the data-driven ttbar, 
    # one half it MC-driven. This is done because in bins where ttbar is small or zero, the tranfer factor technique fails.
    ###
        
    if '150to' in mass:
        cut = mass.split('150to')[1]
        index = mass_binning.index(int(cut))
        mass_binning = mass_binning[:(index+1)]
        nmass = len(mass_binning) - 1
    if 'to3250' in mass:
        nmass = len(mass_binning) - 1
        cut = mass.split('to3250')[0]
        index = mass_binning.index(int(cut))
        mass_binning = mass_binning[index:]
        nmass = nmass - (len(mass_binning) - 1)
        
    ###
    # Reload and remap histograms 
    ###

    hists = load("hists/monowprime" + year + ".scaled")
    hists = remap_histograms(hists)

    ###
    # Manipulate histograms to be fed to the model
    ###

    # One dictionary per region, with one histogram per process (axes: systematic, recoil, mWprime, ntoptaggable).
    # A process is not in the dictionary of a region it has no events in.
    signal_hists = hists["sig"]
    signal = {}
    for r in ["sr", "tmcr", "tecr"]:
        signal[r] = {}
        for process in signal_hists["template"]:
            if r not in signal_hists["template"][process].axes["region"]: continue
            signal[r][process] = signal_hists["template"][process][{"region": r}]
        
    bkg_hists = hists["bkg"]
    background = {}
    for r in ["sr", "tmcr", "tecr"]:
        background[r] = {}
        for process in bkg_hists["template"]:
            if r not in bkg_hists["template"][process].axes["region"]: continue
            background[r][process] = bkg_hists["template"][process][{"region": r}]

    data_hists = hists["data"]
    data = {}
    for r in ["sr", "tmcr", "tecr"]:
        data[r] = {}
        for process in data_hists["template"]:
            if r not in data_hists["template"][process].axes["region"]: continue
            data[r][process] = data_hists["template"][process][{"region": r}]
        # Fake data: sum of the backgrounds (WW, WZ and ZZ are already in VV)
        data[r]["FakeData"] = sum(background[r][process][{"systematic": ["nominal"]}] for process in background[r] if process not in ["WW", "WZ", "ZZ"])

    ###
    ###
    # Set up other systematics
    # For Claude: these numbers must be updated and we need to add comments with references where the new numbers come from
    ###
    ###
    
    lumi = rl.NuisanceParameter("lumi" + year, "lnN")
    lumi_corr = rl.NuisanceParameter("lumi_corr", "lnN")
    lumi_1718 = rl.NuisanceParameter("lumi_1718", "lnN")
    pu = rl.NuisanceParameter("pu" + year, "lnN")
    id_e = rl.NuisanceParameter("id_e" + year, "lnN")
    id_mu = rl.NuisanceParameter("id_mu" + year, "lnN")
    id_pho = rl.NuisanceParameter("id_pho" + year, "lnN")
    reco_e = rl.NuisanceParameter("reco_e" + year, "lnN")
    iso_mu = rl.NuisanceParameter("iso_mu" + year, "lnN")
    trig_e = rl.NuisanceParameter("trig_e" + year, "lnN")
    trig_met = rl.NuisanceParameter("trig_met" + year, "lnN")
    trig_pho = rl.NuisanceParameter("trig_pho" + year, "lnN")
    veto_tau = rl.NuisanceParameter("veto_tau" + year, "lnN")
    jes = rl.NuisanceParameter("jes" + year, "shape")
    jer = rl.NuisanceParameter("jer" + year, "shape")
    ues = rl.NuisanceParameter("ues" + year, "shape")
    # Theory variations: correlated among the processes taken from simulation and among the years; separate for the signal
    scale = rl.NuisanceParameter("scale", "shape")
    isr = rl.NuisanceParameter("isr", "shape")
    fsr = rl.NuisanceParameter("fsr", "shape")
    pdf = rl.NuisanceParameter("pdf", "shape")
    scale_signal = rl.NuisanceParameter("scale_signal", "shape")
    isr_signal = rl.NuisanceParameter("isr_signal", "shape")
    fsr_signal = rl.NuisanceParameter("fsr_signal", "shape")
    btagSFbc_correlated = rl.NuisanceParameter("btagSFbc_correlated", "shape")  # AK4 btag
    btagSFbc = rl.NuisanceParameter("btagSFbc_" + year, "shape")  # AK4 btag
    btagSFlight_correlated = rl.NuisanceParameter("btagSFlight_correlated", "shape")  # AK4 btag
    btagSFlight = rl.NuisanceParameter("btagSFlight_" + year, "shape")  # AK4 btag 
    nlo_ewk = rl.NuisanceParameter("nlo_ewk", "lnN")
    ew1 = rl.NuisanceParameter("ew1", "lnN")
    #ew2G = rl.NuisanceParameter("ew2G", "lnN")
    ew2W = rl.NuisanceParameter("ew2W", "lnN")
    ew2Z = rl.NuisanceParameter("ew2Z", "lnN")
    #ew3G = rl.NuisanceParameter("ew3G", "lnN")
    ew3W = rl.NuisanceParameter("ew3W", "lnN")
    ew3Z = rl.NuisanceParameter("ew3Z", "lnN")
    mix = rl.NuisanceParameter("mix", "lnN")
    #muF = rl.NuisanceParameter("muF", "lnN")
    #muR = rl.NuisanceParameter("muR", "lnN")
    qcd1 = rl.NuisanceParameter("qcd1", "lnN")
    qcd2 = rl.NuisanceParameter("qcd2", "lnN")
    qcd3 = rl.NuisanceParameter("qcd3", "lnN")
    toptag = rl.NuisanceParameter("toptag_" + year, "shape") # For Claude: here we are waiting for the scale factor from JME. Is it AK8 pT dependent? If not this becomes a lnN
        
    ###
    # Set lnN numbers
    ###

    ntrig_e = 1.01
    nveto_tau = 1.03
    nlepton = 1.01 ## id_mu, iso_mu, reco_e
    nqcd_norm = 2.0 ## qcdsig_norm, qcde_norm, qcdmu_norm

    ###
    ###
    # End of systematics setup
    ###
    ###

    model_dict = {}
    nrecoil = len(recoil_binning) - 1

    # Cross section uncertainties: one parameter per process, the same in the boosted and resolved categories and in every year
    qcdpho_norm = rl.NuisanceParameter("qcdpho_norm", "lnN")
    qcde_norm = rl.NuisanceParameter("qcde_norm", "lnN")
    qcdmu_norm = rl.NuisanceParameter("qcdmu_norm", "lnN")
    qcdsig_norm = rl.NuisanceParameter("qcdsig_norm", "lnN")
    st_norm = rl.NuisanceParameter("st_norm", "lnN")
    ttMC_norm = rl.NuisanceParameter("tt_norm", "lnN")
    vv_norm = rl.NuisanceParameter("vv_norm", "lnN")
    wjets_norm = rl.NuisanceParameter("wjets_norm", "lnN")
    zjets_norm = rl.NuisanceParameter("zjets_norm", "lnN")

    for recoilbin in range(nrecoil):
             
        for category in ["boosted", "resolved"]:

            # For Claude: if we want to keep the mass splitting option we should update the conditions
            isttMC = ('150to' in mass and not 'to3250' in mass)
            
            with open(
                    "data/models/"
                    + "monowprime"
                    + "-"
                    + year
                    + "-"
                    + category
                    + "-mass"
                    + mass
                    + "-recoil"
                    + str(recoilbin)
                    + ".model",
                    "wb",
            ) as fout:
                pickle.dump(model(year, mass, recoilbin, category), fout, protocol=2)
