import cloudpickle
import pickle
import gzip
import os
from collections import defaultdict, OrderedDict
from coffea import processor 
import hist
import numpy as np
from coffea.util import load, save

def scale(folder):

    ###
    # Reading the output of run.py: one file per dataset, hists/<processor>/<dataset>.coffea,
    # each holding the histograms of the dataset. Arranged here as hists[variable][dataset].
    ###

    # The sums of generator weights come from the output of the processor in 'cache' mode, which is
    # the one reading all the events: hists/cache_<processor>/<dataset>.coffea.
    sumw_folder = os.path.dirname(folder)+'/cache_'+os.path.basename(folder)

    hists = {'sumw': {}}
    for filename in sorted(os.listdir(folder)):
        if not filename.endswith('.coffea'): continue
        dataset = filename.replace('.coffea', '')
        print('Opening:', folder+'/'+filename)
        hin = load(folder+'/'+filename)
        for key in hin.keys():
            if key not in hists: hists[key] = {}
            hists[key][dataset] = hin[key]
        hists['sumw'][dataset] = load(sumw_folder+'/'+filename)['sumw']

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
    bkg_map["ST"] = ["TBbarQ", "TbarBQ", "TWminus", "TbarWplus"]
    bkg_map["WW"] = ["WW"]
    bkg_map["WZ"] = ["WZ"]
    bkg_map["ZZ"] = ["ZZ"]
    bkg_map["QCD"] = ["QCD"]
    data_map["JetMET"] = ["JetMET"]
    data_map["EGamma"] = ["EGamma"]
    # Signals: to be added when the mono-W' samples exist, as sig_map[dataset] = [dataset]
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
        #for signal in sig_hists[key].keys():
        #    print('Scaling '+ signal +' by xsec '+str(xsec[signal]))
        #    sig_hists[key] *= xsec[str(signal)]
        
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
