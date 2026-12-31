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
from coffea import hist, processor
from coffea.util import load, save
from scipy import stats
import ROOT

rl.util.install_roofit_helpers()
rl.ParametericSample.PreferRooParametricHist = False

#For Claude: mass and recoil binning need updating. Based in the plots you made we need separate mass binning for boosted and resolved
mass_binning = [40., 50., 60., 70., 80., 90., 100., 120., 150., 180., 240., 300.,]
recoil_binning = [250., 310., 370., 470., 590., 3000.]

#For Claude: to check if the category map is correct
category_map = {"boosted": 1, "resolved": 0}

#For Claude: the `template` function needs updating. This one used to work with old coffea histograms. That being said the functionality should stay the same
def template(dictionary, process, systematic, recoil, region, category, mass, min_value=1e-5, read_sumw2=False):
    histogram = dictionary[region].integrate("process", process)
    nominal, sumw2 = histogram.integrate("systematic", "nominal").values(sumw2=True)[()]
    nominal=nominal[recoil, :, category_map[category]]
    sumw2=sumw2[recoil, :, category_map[category]]
    zerobins = nominal <= 0.
    output = nominal
    if "data" not in systematic:
        output[zerobins] = min_value
        sumw2[zerobins] = 0.
    if "nominal" not in systematic and "data" not in systematic:
        output = histogram.integrate("systematic", systematic).values()[()][recoil, :, category_map[category]]
        output[zerobins] = 1.
        output[~zerobins] /= nominal[~zerobins]
        output[~zerobins] = np.maximum(output[~zerobins], 1e-5)
        output[np.isnan(output)] = 1.
    binning = (
        dictionary[region]
        .integrate("process", process)
        .integrate("systematic", systematic)
        .axis("fjmass")
        .edges()
    )
    if read_sumw2:
        return (output, binning, 'fjmass'+mass, sumw2)
    return (output, binning, 'fjmass'+mass)

def remap_histograms(hists):
    data_hists = {}
    bkg_hists = {}
    signal_hists = {}
    fakedata_map = OrderedDict()

    # For Claude: the mapping needs updating
    process = hist.Cat("process", "Process", sorting="placement")
    cats = ("process",)
    sig_map = OrderedDict()
    bkg_map = OrderedDict()
    data_map = OrderedDict()
    bkg_map["Hbb"] = ("Hbb*",)
    bkg_map["DY+jets"] = ("DY+*",)
    bkg_map["VV"] = (["WW", "WZ", "ZZ"],)
    bkg_map["ST"] = ("ST*",)
    bkg_map["TT"] = ("TT*",)
    bkg_map["W+jets"] = ("W+*",)
    bkg_map["W+HF"] = ("W+HF",)
    bkg_map["W+LF"] = ("W+LF",)
    bkg_map["Z+jets"] = ("Z+*",)
    bkg_map["Z+HF"] = ("Z+HF",)
    bkg_map["Z+LF"] = ("Z+LF",)
    bkg_map["G+jets"] = ("G+*",)
    bkg_map["QCD"] = ("QCD*",)
    data_map["JetMET"] = ("JetMET",)
    data_map["SingleElectron"] = ("SingleElectron",)
    data_map["SinglePhoton"] = ("SinglePhoton",)
    data_map["EGamma"] = ("EGamma",)

    # For Claude: the following block used to work with old coffea histograms, need updating
    for signal in hists['sig']['template'].identifiers('process'):
        if 'mhs' not in str(signal): continue
        sig_map[str(signal)] = (str(signal),)  ## signals
        
    fakedata_list = []
    for bkg in hists['bkg']['template'].identifiers('process'):
        fakedata_list.append(str(bkg))
    fakedata_map['FakeData'] = (fakedata_list,)
    
    for key in hists["data"].keys():
        bkg_hists[key] = hists["bkg"][key].group(cats, process, bkg_map)
        signal_hists[key] = hists["sig"][key].group(cats, process, sig_map)
        data_hists[key] = hists["data"][key].group(cats, process, data_map)
        data_hists[key] += hists["bkg"][key].group(cats, process, fakedata_map)
    
    bkg_hists["template"] = bkg_hists["template"].rebin(
        "fjmass", hist.Bin("fjmass", "Mass", mass_binning)
    )
    signal_hists["template"] = signal_hists["template"].rebin(
        "fjmass", hist.Bin("fjmass", "Mass", mass_binning)
    )
    data_hists["template"] = data_hists["template"].rebin(
        "fjmass", hist.Bin("fjmass", "Mass", mass_binning)
    )

    bkg_hists["template"] = bkg_hists["template"].rebin(
        "recoil", hist.Bin("recoil", "Recoil", recoil_binning)
    )
    signal_hists["template"] = signal_hists["template"].rebin(
        "recoil", hist.Bin("recoil", "Recoil", recoil_binning)
    )
    data_hists["template"] = data_hists["template"].rebin(
        "recoil", hist.Bin("recoil", "Recoil", recoil_binning)
    )

    hists = {"bkg": bkg_hists, "sig": signal_hists, "data": data_hists}

    return hists

def makeTF(num, den, epsilon=1e-5, effect_threshold=0.01, addMCStat=True):

    tf = num.getExpectation()/den.getExpectation()
    if not addMCStat:
        return tf
    
    tfSystTemplate = (np.ones_like(num._nominal), num._observable._binning, num._observable._name)
    tfSyst = rl.TemplateSample(num._name+'TF', rl.Sample.BACKGROUND, tfSystTemplate)

    num=unumpy.uarray(( num._nominal, np.sqrt(num._sumw2) ))  
    den=unumpy.uarray(( den._nominal, np.sqrt(den._sumw2) ))  
    ratio=num/den
    for i in range(templ.observable.nbins):
        effect_up = np.ones_like(tfSyst._nominal)
        effect_down = np.ones_like(tfSyst._nominal)
        effect = unumpy.std_devs(ratio)[i]/unumpy.nominal_values(ratio)[i]
        if effect < effect_threshold:
            continue
        effect_up[i] = 1.0 + min(1.0, effect)
        effect_down[i] = max(epsilon, 1.0 - min(1.0, effect))
        print(tfSyst._name, i, tf[i], effect_up[i], effect_down[i])
        param = rl.NuisanceParameter(tfSyst._name + '_mcstat_bin%i' % i, combinePrior='shape')
        tfSyst.setParamEffect(param, effect_up, effect_down)

    return tf*tfSyst.getExpectation() 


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
    
    for i in range(first_sample.observable.nbins):
        ntot_bb, etot2_bb = 0, 0  # for the decision to use bblite or not
        ntot, etot2 = 0, 0  # for the bblite uncertainty
    
        # check if neff = ntot^2 / etot2 > threshold
        for sample in channel._samples.values():
            ntot += sample._nominal[i]
            etot2 += sample._sumw2[i]
    
            if not include_signal and sample._sampletype == Sample.SIGNAL:
                continue
    
            ntot_bb += sample._nominal[i]
            etot2_bb += sample._sumw2[i]
    
        if etot2 <= 0.0:
            continue
        elif etot2_bb <= 0:
            # this means there is signal but no background, so create stats unc. for signal only
            for sample in channel._samples.values():
                if sample._sampletype == Sample.SIGNAL:
                    sample_name = None if channel_name is None else channel_name + "_" + sample._name[sample._name.find("_") + 1 :]
                    sample.autoMCStats(epsilon=epsilon, sample_name=sample_name, bini=i)
    
            continue
    
        neff_bb = ntot_bb**2 / etot2_bb
        if neff_bb <= threshold:
            for sample in channel._samples.values():
                sample_name = None if channel_name is None else channel_name + "_" + sample._name[sample._name.find("_") + 1 :]
                sample.autoMCStats(epsilon=epsilon, sample_name=sample_name, bini=i)
        else:
            effect_up = np.ones_like(first_sample._nominal)
            effect_down = np.ones_like(first_sample._nominal)

            effect = np.sqrt(etot2)/ntot
            if effect < effect_threshold:
                continue
            effect_up[i] = 1.0 + min(1.0, effect)
            effect_down[i] = max(epsilon, 1.0 - min(1.0, effect))
    
            param = NuisanceParameter(name + "_mcstat_bin%i" % i, combinePrior="shape")
    
            for sample in channel._samples.values():
                if sample._nominal[i] <= 1e-5:
                    continue
                print(sample._name, i, sample._nominal[i], effect_up[i], effect_down[i])
                sample.setParamEffect(param, effect_up, effect_down)

#For Claude: this used to work for multiple year. We don't want to get rid of this though, we will most likely run multiple years soon
def addBtagSyst(dictionary, recoil, process, region, templ, category, mass):
    btagUp = template(dictionary, process, "btagSFbc_correlatedUp", recoil, region, category, mass)[0]
    btagDown = template(dictionary, process, "btagSFbc_correlatedDown", recoil, region, category, mass)[0]
    templ.setParamEffect(btagSFbc_correlated, btagUp, btagDown)
    btagUp = template(dictionary, process, "btagSFbc_uncorrelatedUp", recoil, region, category, mass)[0]
    btagDown = template(dictionary, process, "btagSFbc_uncorrelatedDown", recoil, region, category, mass)[0]
    templ.setParamEffect(btagSFbc, btagUp, btagDown)
    btagUp = template(dictionary, process, "btagSFlight_correlatedUp", recoil, region, category, mass)[0]
    btagDown = template(dictionary, process, "btagSFlight_correlatedDown", recoil, region, category, mass)[0]
    templ.setParamEffect(btagSFlight_correlated, btagUp, btagDown)
    btagUp = template(dictionary, process, "btagSFlight_uncorrelatedUp", recoil, region, category, mass)[0]
    btagDown = template(dictionary, process, "btagSFlight_uncorrelatedDown", recoil, region, category, mass)[0]
    templ.setParamEffect(btagSFlight, btagUp, btagDown)

#For Claude: this is just a placeholder for the moment
def addTopTagSyst(dictionary, recoil, process, region, templ, category, mass):
    toptagUp = template(dictionary, process, 'toptagUp', recoil, region, category, mass)[0]
    toptagDown = template(dictionary, process, 'toptagDown', recoil, region, category, mass)[0]
    templ.setParamEffect(toptag, toptagUp, toptagDown)

#For Claude: this must change to adapt to the new V+jets uncertainties
def addVJetsSyst(dictionary, recoil, process, region, templ, category):
    def addSyst(dictionary, recoil, process, region, templ, category, syst, string):
        histogram = dictionary[region].integrate("process", process)
        nominal=histogram.integrate("systematic", "nominal").values()[()][recoil, :, category_map[category]]
        up=histogram.integrate("systematic", string+"Up").values()[()][recoil, :, category_map[category]]
        down=histogram.integrate("systematic",string+"Down").values()[()][recoil, :, category_map[category]]
        systUp = np.array( up.sum() / nominal.sum() )
        systUp[np.isnan(systUp)] = 1.
        systUp = systUp.sum()
        templ.setParamEffect(syst, systUp)
    addSyst(dictionary, recoil, process, region, templ, category, ew1, "ew1")
    addSyst(dictionary, recoil, process, region, templ, category, ew2W, "ew2W")
    addSyst(dictionary, recoil, process, region, templ, category, ew2Z, "ew2Z")
    addSyst(dictionary, recoil, process, region, templ, category, ew3W, "ew3W")
    addSyst(dictionary, recoil, process, region, templ, category, ew3Z, "ew3Z")
    addSyst(dictionary, recoil, process, region, templ, category, mix, "mix")
    addSyst(dictionary, recoil, process, region, templ, category, qcd1, "qcd1")
    addSyst(dictionary, recoil, process, region, templ, category, qcd2, "qcd2")
    addSyst(dictionary, recoil, process, region, templ, category, qcd3, "qcd3")
    #addSyst(dictionary, recoil, process, region, templ, category, muF, "muF")
    #addSyst(dictionary, recoil, process, region, templ, category, muR, "muR")

#For Claude: this must change with the new luminosity uncertainties and correlation scheme, if any
def addLumiSyst(templ, year):
    vlumi={
        '2016': 1.01,
        '2017': 1.02,
        '2018': 1.015,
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
    templ.setParamEffect(lumi_corr, vlumi_corr[year])
    if '2016' not in year: templ.setParamEffect(lumi_1718, vlumi_1718[year])

def addPileupSyst(templ):
    templ.setParamEffect(pu, 1.01)

#For Claude: this must disappear, it's now included in the JEC uncertainty
def addMETSyst(templ):
    templ.setParamEffect(met, 1.05)

#For Claude: this must be adapted to the new JEC/JERSF uncertanities 
def addJESSyst(templ):
    templ.setParamEffect(jes, 1.04)
    
#For Claude: this must be either updated or removed
def addPrefiringSyst(templ, year):
    if '2018' not in year: templ.setParamEffect(prefiring, 1.01)

#For Claude: all the 'Norm' uncertainties are uncertainties in the cross sections. Let's update using mono-jet numbers.
def addSingleTopNormSyst(templ):
    templ.setParamEffect(st_norm, 1.1)

def addTTbarNormSyst(templ):
    templ.setParamEffect(ttMC_norm, 1.1)

def addHbbNormSyst(templ):
    templ.setParamEffect(hbb_norm, 1.2)

def addDibosonNormSyst(templ):
    templ.setParamEffect(vv_norm, 1.2)

def addDrellYanNormSyst(templ):
    templ.setParamEffect(zjetsMC_norm, 1.2)

def addWjetsNormSyst(templ):
    templ.setParamEffect(wjetsMC_norm, 1.4)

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
    if category == 'pass' and options.fakedata:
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
        addPrefiringSyst(sr_tt, year)
        addMETSyst(sr_tt)
        addJESSyst(sr_tt)
        addMETTrigSyst(sr_tt, year)
        sr_tt.setParamEffect(veto_tau, nveto_tau)
        addTTbarNormSyst(sr_tt)
        addBtagSyst(background, recoil, "TT", "sr", sr_tt, category, mass)
        sr.addSample(sr_tt)
        
    sr_wjetsTemplate = template(background, "W+jets", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_wjets = rl.TemplateSample( "sr" + model_id + "_wjetsMC", rl.Sample.BACKGROUND, sr_wjetsTemplate)
    addLumiSyst(sr_wjets, year)
    addPileupSyst(sr_wjets)
    addPrefiringSyst(sr_wjets, year)
    addMETSyst(sr_wjets)
    addJESSyst(sr_wjets)
    addMETTrigSyst(sr_wjets, year)
    sr_wjets.setParamEffect(veto_tau, nveto_tau)
    addWjetsNormSyst(sr_wjets)
    addBtagSyst(background, recoil, "W+jets", "sr", sr_wjets, category, mass)
    addVJetsSyst(background, recoil, "W+jets", "sr", sr_wjets, category)
    sr.addSample(sr_wjets)

    sr_stTemplate = template(background, "ST", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_st = rl.TemplateSample(ch_name + "_stMC", rl.Sample.BACKGROUND, sr_stTemplate)
    addLumiSyst(sr_st, year)
    addPileupSyst(sr_st)
    addPrefiringSyst(sr_st, year)
    addMETSyst(sr_st)
    addJESSyst(sr_st)
    addMETTrigSyst(sr_st, year)
    sr_st.setParamEffect(veto_tau, nveto_tau)
    addSingleTopNormSyst(sr_st)
    addBtagSyst(background, recoil, "ST", "sr", sr_st, category, mass)
    sr.addSample(sr_st)

    sr_dyjetsTemplate = template(background, "DY+jets", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_dyjets = rl.TemplateSample(ch_name + "_dyjetsMC", rl.Sample.BACKGROUND, sr_dyjetsTemplate)
    addLumiSyst(sr_dyjets, year)
    addPileupSyst(sr_dyjets)
    addPrefiringSyst(sr_dyjets, year)
    addMETSyst(sr_dyjets)
    addJESSyst(sr_dyjets)
    addMETTrigSyst(sr_dyjets, year)
    sr_dyjets.setParamEffect(veto_tau, nveto_tau)
    addDrellYanNormSyst(sr_dyjets)
    addBtagSyst(background, recoil, "DY+jets", "sr", sr_dyjets, category, mass)
    addVJetsSyst(background, recoil, "DY+jets", "sr", sr_dyjets, category)
    sr.addSample(sr_dyjets)

    sr_vvTemplate = template(background, "VV", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_vv = rl.TemplateSample(ch_name + "_vvMC", rl.Sample.BACKGROUND, sr_vvTemplate)
    addLumiSyst(sr_vv, year)
    addPileupSyst(sr_vv)
    addPrefiringSyst(sr_vv, year)
    addMETSyst(sr_vv)
    addJESSyst(sr_vv)
    addMETTrigSyst(sr_vv, year)
    sr_vv.setParamEffect(veto_tau, nveto_tau)
    addDibosonNormSyst(sr_vv)
    addBtagSyst(background, recoil, "VV", "sr", sr_vv, category, mass)
    sr.addSample(sr_vv)

    sr_hbbTemplate = template(background, "Hbb", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_hbb = rl.TemplateSample(ch_name + "_hbbMC", rl.Sample.BACKGROUND, sr_hbbTemplate)
    addLumiSyst(sr_hbb, year)
    addPileupSyst(sr_hbb)
    addPrefiringSyst(sr_hbb, year)
    addMETSyst(sr_hbb)
    addJESSyst(sr_hbb)
    addMETTrigSyst(sr_hbb, year)
    sr_hbb.setParamEffect(veto_tau, nveto_tau)
    addHbbNormSyst(sr_hbb)
    addBtagSyst(background, recoil, "Hbb", "sr", sr_hbb, category, mass)
    sr.addSample(sr_hbb)

    sr_qcdTemplate = template(background, "QCD", "nominal", recoil, "sr", category, mass, read_sumw2=True)
    sr_qcd = rl.TemplateSample(ch_name + "_qcdMC", rl.Sample.BACKGROUND, sr_qcdTemplate)
    addLumiSyst(sr_qcd, year)
    addPileupSyst(sr_qcd)
    addPrefiringSyst(sr_qcd, year)
    addMETSyst(sr_qcd)
    addJESSyst(sr_qcd)
    addMETTrigSyst(sr_qcd, year)
    sr_qcd.setParamEffect(veto_tau, nveto_tau)
    sr_qcd.setParamEffect(qcdsig_norm, nqcd_norm)
    addBtagSyst(background, recoil, "QCD", "sr", sr_qcd, category, mass)
    sr.addSample(sr_qcd)

    ###
    # Add BB-lite
    ###

    addBBliteSyst(sr)

    ###
    # top-antitop data-driven model
    ###

    if not isttMC:
        sr_ttTemplate = template(background, "TT", "nominal", recoil, "sr", category, mass, min_value=1., read_sumw2=True)
        sr_ttMC = rl.TemplateSample("sr" + model_id + "_ttMC",rl.Sample.BACKGROUND,sr_ttTemplate)
        addMETTrigSyst(sr_ttMC, year)
        addBtagSyst(background, recoil, "TT", "sr", sr_ttMC, category, mass)
        
        sr_ttObservable = rl.Observable("fjmass"+mass, sr_ttTemplate[1])
        sr_ttBinYields = np.array([rl.IndependentParameter(ch_name + "_tt_mu"+str(b), sr_ttTemplate[0][b], 1e-5, sr_ttTemplate[0].max()*2) for b in range(len(sr_ttTemplate[0]))])
        sr_tt = rl.ParametericSample(ch_name + "_tt", rl.Sample.BACKGROUND, sr_ttObservable, sr_ttBinYields)
        sr.addSample(sr_tt)

    ###
    # Signal
    ###

    
    for s in signal["sr"].identifiers("process"):
        sr_signalTemplate = template(signal, s, "nominal", recoil, "sr", category, mass, read_sumw2=True)
        sr_signal = rl.TemplateSample(ch_name + "_" + str(s), rl.Sample.SIGNAL, sr_signalTemplate)
        addLumiSyst(sr_signal, year)
        addPileupSyst(sr_signal)
        addPrefiringSyst(sr_signal, year)
        addMETSyst(sr_signal)
        addJESSyst(sr_signal)
        addMETTrigSyst(sr_signal, year)
        sr_signal.setParamEffect(veto_tau, nveto_tau)
        addBtagSyst(signal, recoil, str(s), "sr", sr_signal, category, mass)
        addDoubleBtagSyst(signal, recoil, str(s), "sr", sr_signal, category, mass)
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
        addPrefiringSyst(tmcr_tt, year)
        addJESSyst(tmcr_tt)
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
    addPrefiringSyst(tmcr_wjets, year)
    addJESSyst(tmcr_wjets)
    addMETTrigSyst(tmcr_wjets, year)
    tmcr_wjets.setParamEffect(veto_tau, nveto_tau)
    addWjetsNormSyst(tmcr_wjets)
    tmcr_wjets.setParamEffect(id_mu, nlepton)
    tmcr_wjets.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoilbin, "W+jets", "tmcr", tmcr_wjets, category, mass)
    addVJetsSyst(background, recoil, "W+jets", "tmcr", tmcr_wjets, category)
    tmcr.addSample(tmcr_wjets)

    tmcr_stTemplate = template(background, "ST", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_st = rl.TemplateSample(ch_name + "_stMC", rl.Sample.BACKGROUND, tmcr_stTemplate)
    addLumiSyst(tmcr_st, year)
    addPileupSyst(tmcr_st)
    addPrefiringSyst(tmcr_st, year)
    addJESSyst(tmcr_st)
    addMETTrigSyst(tmcr_st, year)
    tmcr_st.setParamEffect(veto_tau, nveto_tau)
    addSingleTopNormSyst(tmcr_st)
    tmcr_st.setParamEffect(id_mu, nlepton)
    tmcr_st.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoilbin, "ST", "tmcr", tmcr_st, category, mass)
    tmcr.addSample(tmcr_st)

    tmcr_dyjetsTemplate = template(background, "DY+jets", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_dyjets = rl.TemplateSample(ch_name + "_dyjetsMC", rl.Sample.BACKGROUND, tmcr_dyjetsTemplate)
    addLumiSyst(tmcr_dyjets, year)
    addPileupSyst(tmcr_dyjets)
    addPrefiringSyst(tmcr_dyjets, year)
    addJESSyst(tmcr_dyjets)
    addMETTrigSyst(tmcr_dyjets, year)
    tmcr_dyjets.setParamEffect(veto_tau, nveto_tau)
    addDrellYanNormSyst(tmcr_dyjets)
    tmcr_dyjets.setParamEffect(id_mu, nlepton)
    tmcr_dyjets.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoilbin, "DY+jets", "tmcr", tmcr_dyjets, category, mass)
    addVJetsSyst(background, recoil, "DY+jets", "tmcr", tmcr_dyjets, category)
    tmcr.addSample(tmcr_dyjets)

    tmcr_vvTemplate = template(background, "VV", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_vv = rl.TemplateSample(ch_name + "_vvMC", rl.Sample.BACKGROUND, tmcr_vvTemplate)
    addLumiSyst(tmcr_vv, year)
    addPileupSyst(tmcr_vv)
    addPrefiringSyst(tmcr_vv, year)
    addJESSyst(tmcr_vv)
    addMETTrigSyst(tmcr_vv, year)
    tmcr_vv.setParamEffect(veto_tau, nveto_tau)
    addDibosonNormSyst(tmcr_vv)
    tmcr_vv.setParamEffect(id_mu, nlepton)
    tmcr_vv.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoilbin, "VV", "tmcr", tmcr_vv, category, mass)
    tmcr.addSample(tmcr_vv)

    tmcr_hbbTemplate = template(background, "Hbb", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_hbb = rl.TemplateSample(ch_name + "_hbbMC", rl.Sample.BACKGROUND, tmcr_hbbTemplate)
    addLumiSyst(tmcr_hbb, year)
    addPileupSyst(tmcr_hbb)
    addPrefiringSyst(tmcr_hbb, year)
    addJESSyst(tmcr_hbb)
    addMETTrigSyst(tmcr_hbb, year)
    tmcr_hbb.setParamEffect(veto_tau, nveto_tau)
    addHbbNormSyst(tmcr_hbb)
    tmcr_hbb.setParamEffect(id_mu, nlepton)
    tmcr_hbb.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoilbin, "Hbb", "tmcr", tmcr_hbb, category, mass)
    tmcr.addSample(tmcr_hbb)

    tmcr_qcdTemplate = template(background, "QCD", "nominal", recoil, "tmcr", category, mass, read_sumw2=True)
    tmcr_qcd = rl.TemplateSample(ch_name + "_qcdMC", rl.Sample.BACKGROUND, tmcr_qcdTemplate)
    addLumiSyst(tmcr_qcd, year)
    addPileupSyst(tmcr_qcd)
    addPrefiringSyst(tmcr_qcd, year)
    addJESSyst(tmcr_qcd)
    addMETTrigSyst(tmcr_qcd, year)
    tmcr_qcd.setParamEffect(veto_tau, nveto_tau)
    tmcr_qcd.setParamEffect(qcdmu_norm, nqcd_norm)
    tmcr_qcd.setParamEffect(id_mu, nlepton)
    tmcr_qcd.setParamEffect(iso_mu, nlepton)
    addBtagSyst(background, recoilbin, "QCD", "tmcr", tmcr_qcd, category, mass)
    tmcr.addSample(tmcr_qcd)

    ###
    # Add BB-lite
    ###

    addBBliteSyst(tmcr)

    ###
    # top-antitop data-driven model
    ###

    if not isttMC:
        tmcr_ttTemplate = template(background, "TT", "nominal", recoil, "tmcr", category, mass, min_value=1., read_sumw2=True)
        tmcr_ttMC = rl.TemplateSample("tmcr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tmcr_ttTemplate)
        addMETTrigSyst(tmcr_ttMC, year)
        tmcr_ttMC.setParamEffect(id_mu, nlepton)
        tmcr_ttMC.setParamEffect(iso_mu, nlepton)
        addBtagSyst(background, recoil, "TT", "tmcr", tmcr_ttMC, category, mass)
        
        tmcr_ttTransferFactor = makeTF(tmcr_ttMC, sr_ttMC)
        tmcr_tt = rl.TransferFactorSample(ch_name + "_tt", rl.Sample.BACKGROUND, tmcr_ttTransferFactor, sr_tt)  
        tmcr.addSample(tmcr_tt)

    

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
    if year == "2018":
        dataTemplate = template(data, "EGamma", "data", recoil, "tecr", category, mass)
    else:
        dataTemplate = template(data, "SingleElectron", "data", recoil, "tecr", category, mass)
    tecr.setObservation(dataTemplate)
    
    ###
    # MC-driven processes
    ###

    if isttMC:
        tecr_ttTemplate = template(background, "TT", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
        tecr_tt = rl.TemplateSample("tecr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tecr_ttTemplate)
        addLumiSyst(tecr_tt, year)
        addPileupSyst(tecr_tt)
        addPrefiringSyst(tecr_tt, year)
        addJESSyst(tecr_tt)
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
    addPrefiringSyst(tecr_wjets, year)
    addJESSyst(tecr_wjets)
    tecr_wjets.setParamEffect(trig_e, ntrig_e)
    tecr_wjets.setParamEffect(veto_tau, nveto_tau)
    addWjetsNormSyst(tecr_wjets)
    addEleIDSyst(tecr_wjets, year)
    tecr_wjets.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoilbin, "W+jets", "tecr", tecr_wjets, category, mass)
    addVJetsSyst(background, recoil, "W+jets", "tecr", tecr_wjets, category)
    tecr.addSample(tecr_wjets)

    tecr_stTemplate = template(background, "ST", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_st = rl.TemplateSample(ch_name + "_stMC", rl.Sample.BACKGROUND, tecr_stTemplate)
    addLumiSyst(tecr_st, year)
    addPileupSyst(tecr_st)
    addPrefiringSyst(tecr_st, year)
    addJESSyst(tecr_st)
    tecr_st.setParamEffect(trig_e, ntrig_e)
    tecr_st.setParamEffect(veto_tau, nveto_tau)
    addSingleTopNormSyst(tecr_st)
    addEleIDSyst(tecr_st, year)
    tecr_st.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoilbin, "ST", "tecr", tecr_st, category, mass)
    tecr.addSample(tecr_st)

    tecr_dyjetsTemplate = template(background, "DY+jets", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_dyjets = rl.TemplateSample(ch_name + "_dyjetsMC", rl.Sample.BACKGROUND, tecr_dyjetsTemplate)
    addLumiSyst(tecr_dyjets, year)
    addPileupSyst(tecr_dyjets)
    addPrefiringSyst(tecr_dyjets, year)
    addJESSyst(tecr_dyjets)
    tecr_dyjets.setParamEffect(trig_e, ntrig_e)
    tecr_dyjets.setParamEffect(veto_tau, nveto_tau)
    addDrellYanNormSyst(tecr_dyjets)
    addEleIDSyst(tecr_dyjets, year)
    tecr_dyjets.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoilbin, "DY+jets", "tecr", tecr_dyjets, category, mass)
    addVJetsSyst(background, recoil, "DY+jets", "tecr", tecr_dyjets, category)
    tecr.addSample(tecr_dyjets)

    tecr_vvTemplate = template(background, "VV", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_vv = rl.TemplateSample(ch_name + "_vvMC", rl.Sample.BACKGROUND, tecr_vvTemplate)
    addLumiSyst(tecr_vv, year)
    addPileupSyst(tecr_vv)
    addPrefiringSyst(tecr_vv, year)
    addJESSyst(tecr_vv)
    tecr_vv.setParamEffect(trig_e, ntrig_e)
    tecr_vv.setParamEffect(veto_tau, nveto_tau)
    addDibosonNormSyst(tecr_vv)
    addEleIDSyst(tecr_vv, year)
    tecr_vv.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoilbin, "VV", "tecr", tecr_vv, category, mass)
    tecr.addSample(tecr_vv)

    tecr_hbbTemplate = template(background, "Hbb", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_hbb = rl.TemplateSample(ch_name + "_hbbMC", rl.Sample.BACKGROUND, tecr_hbbTemplate)
    addLumiSyst(tecr_hbb, year)
    addPileupSyst(tecr_hbb)
    addPrefiringSyst(tecr_hbb, year)
    addJESSyst(tecr_hbb)
    tecr_hbb.setParamEffect(trig_e, ntrig_e)
    tecr_hbb.setParamEffect(veto_tau, nveto_tau)
    addHbbNormSyst(tecr_hbb)
    addEleIDSyst(tecr_hbb, year)
    tecr_hbb.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoilbin, "Hbb", "tecr", tecr_hbb, category, mass)
    tecr.addSample(tecr_hbb)

    tecr_qcdTemplate = template(background, "QCD", "nominal", recoil, "tecr", category, mass, read_sumw2=True)
    tecr_qcd = rl.TemplateSample(ch_name + "_qcdMC", rl.Sample.BACKGROUND, tecr_qcdTemplate)
    addLumiSyst(tecr_qcd, year)
    addPileupSyst(tecr_qcd)
    addPrefiringSyst(tecr_qcd, year)
    addJESSyst(tecr_qcd)
    tecr_qcd.setParamEffect(trig_e, ntrig_e)
    tecr_qcd.setParamEffect(veto_tau, nveto_tau)
    tecr_qcd.setParamEffect(qcde_norm, nqcd_norm)
    addEleIDSyst(tecr_qcd, year)
    tecr_qcd.setParamEffect(reco_e, nlepton)
    addBtagSyst(background, recoilbin, "QCD", "tecr", tecr_qcd, category, mass)
    tecr.addSample(tecr_qcd)

    ###
    # Add BB-lite
    ###

    addBBliteSyst(tecr)

    ###
    # top-antitop data-driven model
    ###

    if not isttMC:
        tecr_ttTemplate = template(background, "TT", "nominal", recoil, "tecr", category, mass, min_value=1., read_sumw2=True)
        tecr_ttMC = rl.TemplateSample("tecr" + model_id + "_ttMC", rl.Sample.BACKGROUND, tecr_ttTemplate)
        tecr_ttMC.setParamEffect(trig_e, ntrig_e)
        addEleIDSyst(tecr_ttMC, year)
        tecr_ttMC.setParamEffect(reco_e, nlepton)
        addBtagSyst(background, recoil, "TT", "tecr", tecr_ttMC, category, mass)
    
        tecr_ttTransferFactor = makeTF(tecr_ttMC, sr_ttMC)
        tecr_tt = rl.TransferFactorSample(ch_name + "_tt", rl.Sample.BACKGROUND, tecr_ttTransferFactor, sr_tt)
        tecr.addSample(tecr_tt)

    ###
    # End of single electron top control region
    ###

    return model


if __name__ == "__main__":
    if not os.path.exists("datacards"):
        os.mkdir("datacards")
    parser = OptionParser()
    parser.add_option("-y", "--year", help="year", dest="year", default="2018")
    parser.add_option("-m", "--mass", help="mass", dest="mass", default="40to300")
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
        
    if '40to' in mass:
        cut = mass.split('40to')[1]
        index = mass_binning.index(int(cut))
        mass_binning = mass_binning[:(index+1)]
        nmass = len(mass_binning) - 1
    if 'to300' in mass:
        nmass = len(mass_binning) - 1
        cut = mass.split('to300')[0]
        index = mass_binning.index(int(cut))
        mass_binning = mass_binning[index:]
        nmass = nmass - (len(mass_binning) - 1)
        
    ###
    # Reload and remap histograms 
    ###

    hists = load("hists/wprime" + year + ".scaled")
    hists = remap_histograms(hists)

    ###
    # Manipulate histograms to be fed to the model
    ###

    signal_hists = hists["sig"]
    signal = {}
    for r in signal_hists["template"].identifiers("region"):
        signal[str(r)] = signal_hists["template"].integrate("region", r)
        
    bkg_hists = hists["bkg"]
    background = {}
    for r in bkg_hists["template"].identifiers("region"):
        background[str(r)] = bkg_hists["template"].integrate("region", r)

    data_hists = hists["data"]
    data = {}
    for r in data_hists["template"].identifiers("region"):
        data[str(r)] = data_hists["template"].integrate("region", r)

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
    prefiring = rl.NuisanceParameter("prefiring" + year, "lnN")
    id_e = rl.NuisanceParameter("id_e" + year, "lnN")
    id_mu = rl.NuisanceParameter("id_mu" + year, "lnN")
    id_pho = rl.NuisanceParameter("id_pho" + year, "lnN")
    reco_e = rl.NuisanceParameter("reco_e" + year, "lnN")
    iso_mu = rl.NuisanceParameter("iso_mu" + year, "lnN")
    trig_e = rl.NuisanceParameter("trig_e" + year, "lnN")
    trig_met = rl.NuisanceParameter("trig_met" + year, "lnN")
    trig_pho = rl.NuisanceParameter("trig_pho" + year, "lnN")
    veto_tau = rl.NuisanceParameter("veto_tau" + year, "lnN")
    jes = rl.NuisanceParameter("jes" + year, "lnN")
    met = rl.NuisanceParameter("met" + year, "lnN")
    btagSFbc_correlated = rl.NuisanceParameter("btagSFbc_correlated", "shape")  # AK4 btag
    btagSFbc = rl.NuisanceParameter("btagSFbc_" + year, "shape")  # AK4 btag
    btagSFlight_correlated = rl.NuisanceParameter("btagSFlight_correlated", "shape")  # AK4 btag
    btagSFlight = rl.NuisanceParameter("btagSFlight_" + year, "shape")  # AK4 btag 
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
    for recoilbin in range(nrecoil)
             
        for category in ["boosted", "resolved"]:

            # For Claude: I believe these can go, or better saying moved outside this loop
            # Given the way our "boosted" and "resolved" cagegories are defined, 
            # cross section uncertainies can be correlated. Therefore we don't need separate numbers in separate categories
            qcdpho_norm = rl.NuisanceParameter("qcdpho_norm" + year + category, "lnN")
            qcde_norm = rl.NuisanceParameter("qcde_norm" + year + category, "lnN")
            qcdmu_norm = rl.NuisanceParameter("qcdmu_norm" + year + category, "lnN")
            qcdsig_norm = rl.NuisanceParameter("qcdsig_norm" + year + category, "lnN")
            st_norm = rl.NuisanceParameter("st_norm" + year + category, "lnN")
            ttMC_norm = rl.NuisanceParameter("tt_norm" + year + category, "lnN")
            vv_norm = rl.NuisanceParameter("vv_norm" + year + category, "lnN")
            hbb_norm = rl.NuisanceParameter("hbb_norm" + year + category, "lnN")
            wjetsMC_norm = rl.NuisanceParameter("wjets_norm" + year + category, "lnN")
            zjetsMC_norm = rl.NuisanceParameter("zjets_norm" + year + category, "lnN")

            # For Claude: if we want to keep the mass splitting option we should update the conditions
            isttMC = ('40to' in mass and not 'to300' in mass) | (category=='fail') | (recoilbin==4)
            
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
