import cloudpickle
import pickle
import gzip
import os
from collections import defaultdict, OrderedDict
from coffea import processor 
import hist
import numpy as np
from coffea.util import load, save

###
# Signal cross sections in pb, applied when scaling: the processor runs the signal samples with cross section 1 (data/process.py).
# Leading order, model LRSM-glgr-ver3 with its default couplings (g_R = 0.36), both W' charges, 13.6 TeV,
# with the generator requirement pT(dark Higgs) > 200 GeV.
# Each value is the one MadGraph prints when the gridpack of the point is made, times 2.08 GeV over the total
# width of the W'. The cards fix the W' width at 2.08 GeV for every mass, and MadGraph normalises the decay
# W' -> t b to the width in the card; the factor puts the total width computed by MadGraph in its place
# (two-body decays; from 1.38 GeV at 200 GeV to 32.6 GeV at 3 TeV, the same for the three dark Higgs masses).
# The points (200, 10), (200, 100) and (300, 10) were generated again with the s-channel W' only, as in the paper
# (p p > w2 > w2 h02): their values are the ones of the s-channel gridpacks.
###
xsec = {
    "wprimedm_MWp200_MHd10":   0.0005986,
    "wprimedm_MWp200_MHd100":  0.0004586,
    "wprimedm_MWp300_MHd10":   0.002478,
    "wprimedm_MWp300_MHd100":  0.001933,
    "wprimedm_MWp300_MHd250":  0.0007646,
    "wprimedm_MWp400_MHd10":   0.002547,
    "wprimedm_MWp400_MHd100":  0.002022,
    "wprimedm_MWp400_MHd250":  0.0008433,
    "wprimedm_MWp500_MHd10":   0.002135,
    "wprimedm_MWp500_MHd100":  0.001727,
    "wprimedm_MWp500_MHd250":  0.0007553,
    "wprimedm_MWp600_MHd10":   0.001716,
    "wprimedm_MWp600_MHd100":  0.001396,
    "wprimedm_MWp600_MHd250":  0.000637,
    "wprimedm_MWp700_MHd10":   0.001335,
    "wprimedm_MWp700_MHd100":  0.001097,
    "wprimedm_MWp700_MHd250":  0.0005186,
    "wprimedm_MWp800_MHd10":   0.001038,
    "wprimedm_MWp800_MHd100":  0.0008584,
    "wprimedm_MWp800_MHd250":  0.0004187,
    "wprimedm_MWp900_MHd10":   0.0008056,
    "wprimedm_MWp900_MHd100":  0.0006693,
    "wprimedm_MWp900_MHd250":  0.0003334,
    "wprimedm_MWp1000_MHd10":  0.0006242,
    "wprimedm_MWp1000_MHd100": 0.0005242,
    "wprimedm_MWp1000_MHd250": 0.0002672,
    "wprimedm_MWp1500_MHd10":  0.0001871,
    "wprimedm_MWp1500_MHd100": 0.0001601,
    "wprimedm_MWp1500_MHd250": 8.802e-05,
    "wprimedm_MWp2000_MHd10":  6.093e-05,
    "wprimedm_MWp2000_MHd100": 5.279e-05,
    "wprimedm_MWp2000_MHd250": 3.042e-05,
    "wprimedm_MWp2500_MHd10":  2.138e-05,
    "wprimedm_MWp2500_MHd100": 1.866e-05,
    "wprimedm_MWp2500_MHd250": 1.097e-05,
    "wprimedm_MWp3000_MHd10":  7.884e-06,
    "wprimedm_MWp3000_MHd100": 6.845e-06,
    "wprimedm_MWp3000_MHd250": 4.145e-06,
}

###
# Flat correction to the signal cross sections, one per dark Higgs mass, applied on top of xsec when scaling.
# Computed at 13 TeV with the process, run card and parton densities of the paper (arXiv:2311.13578), the
# width-corrected cross sections are on average 0.717 (mHd = 100 GeV, 9 points, 0.70-0.74) and 0.714
# (mHd = 250 GeV, 9 points, 0.70-0.73) of the ones of the paper, the same at every W' mass, and 1.035
# (mHd = 10 GeV, 9 points, 0.96-1.12) with a dependence on the W' mass. The origin of the difference at 100 and 250 GeV
# is not understood: the correction brings those cross sections to the ones of the paper.
###
xsec_correction = {
    "MHd10":  1.,
    "MHd100": 1/0.717,
    "MHd250": 1/0.714,
}

def scale(folder):

    ###
    # Reading the output of run.py: one file per dataset, hists/<processor>/<dataset>.coffea,
    # each holding the histograms of the dataset. Arranged here as hists[variable][dataset].
    ###

    hists = {}
    for filename in sorted(os.listdir(folder)):
        if not filename.endswith('.coffea'): continue
        dataset = filename.replace('.coffea', '')
        print('Opening:', folder+'/'+filename)
        hin = load(folder+'/'+filename)
        for key in hin.keys():
            if key not in hists: hists[key] = {}
            hists[key][dataset] = hin[key]

    ###
    # Rescaling MC histograms by the sum of generator weights (the processor has already applied
    # cross section and luminosity). 'sumw' has one value per systematic: the histograms without a
    # systematic axis are divided by the nominal one, each systematic of 'template' by its own, so
    # that a theory variation, which changes the generator weights, is normalised to its own sum.
    ###

    for key in hists.keys():
        if key == 'sumw': continue
        for dataset in hists[key].keys():
            if 'JetMET' in dataset or 'EGamma' in dataset: continue
            sumw = hists['sumw'][dataset]
            if 'systematic' not in hists[key][dataset].axes.name:
                hists[key][dataset] *= 1/sumw['nominal']
            else:
                # 'systematic' is the second axis of the histogram (after 'region')
                view = hists[key][dataset].view(flow=True)
                for i, systematic in enumerate(hists[key][dataset].axes['systematic']):
                    # Slice i of the systematic axis, divided by its sum of generator weights: its own for a
                    # theory variation, which changes the generator weights, the nominal one for the others
                    norm = sumw['nominal']
                    if systematic in sumw.axes['systematic']:
                        norm = sumw[systematic]
                    view['value'][:, i]    /= norm
                    view['variance'][:, i] /= norm**2
    print('Histograms scaled')


    ###
    # Defining 'process', to aggregate different samples into a single process
    ##

    sig_map = {}
    bkg_map = {}
    data_map = {}
    bkg_map["Z+jets"] = ["Zto2Nu"]
    bkg_map["DY+jets"] = ["DYto2L"]
    bkg_map["W+jets"] = ["WtoLNu"]
    bkg_map["TT"] = ["TTto"]
    bkg_map["ST"] = ["TBbarQ", "TbarBQ", "TBbarto", "TbarBto", "TWminus", "TbarWplus"]
    bkg_map["WW"] = ["WW"]
    bkg_map["WZ"] = ["WZ"]
    bkg_map["ZZ"] = ["ZZ"]
    bkg_map["QCD"] = ["QCD"]
    data_map["JetMET"] = ["JetMET"]
    data_map["EGamma"] = ["EGamma"]
    # Signals: one process per mass point found in the folder, named as the dataset without the underscore that ends it
    for dataset in hists['template'].keys():
        if 'wprimedm' in dataset:
            sig_map[dataset.rstrip('_')] = [dataset]
    print('Processes defined')
    
    ###
    # Storing signal and background histograms
    ###
    bkg_hists={}
    sig_hists={}
    data_hists={}
    for key in hists.keys():
        if key == 'sumw': continue
        bkg_hists[key]={}
        sig_hists[key]={}
        data_hists[key]={}
        for process in bkg_map.keys():
            for dataset in hists[key].keys():
                if not any(d in dataset for d in bkg_map[process]): continue
                #print('Adding',dataset,'to',process,'for variable',key)
                try:
                    bkg_hists[key][process]+=hists[key][dataset]
                except:
                    bkg_hists[key][process]=hists[key][dataset].copy()
        for process in data_map.keys():
            for dataset in hists[key].keys():
                if not any(d in dataset for d in data_map[process]): continue
                #print('Adding',dataset,'to',process,'for variable',key)
                try:
                    data_hists[key][process]+=hists[key][dataset]
                except:
                    data_hists[key][process]=hists[key][dataset].copy()
        for process in sig_map.keys():
            for dataset in hists[key].keys():
                if not any(d in dataset for d in sig_map[process]): continue
                #print('Adding',dataset,'to',process,'for variable',key)
                try:
                    sig_hists[key][process]+=hists[key][dataset]
                except:
                    sig_hists[key][process]=hists[key][dataset].copy()
        for signal in sig_hists[key].keys():
            # signal is wprimedm_MWp<W' mass>_MHd<dark Higgs mass>: its last part selects the correction
            correction = xsec_correction[signal.split('_')[-1]]
            print('Scaling '+signal+' by xsec '+str(xsec[signal])+' and correction '+str(correction))
            sig_hists[key][signal] *= xsec[signal]*correction
        
    print('Histograms grouped')

    return bkg_hists, sig_hists, data_hists

if __name__ == '__main__':
    from optparse import OptionParser
    parser = OptionParser()
    parser.add_option('-f', '--folder', help='folder with the output of run.py, e.g. hists/monowprime2024', dest='folder')
    (options, args) = parser.parse_args()

    bkg_hists, sig_hists, data_hists = scale(options.folder.rstrip('/'))

    hists={
        'bkg': bkg_hists,
        'sig': sig_hists,
        'data': data_hists
    }
    save(hists,options.folder.rstrip('/')+'.scaled')
