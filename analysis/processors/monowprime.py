#!/usr/bin/env python
import logging
import numpy as np
import awkward as ak
import json
import copy
from collections import defaultdict
from coffea import processor
import hist
from coffea.analysis_tools import Weights, PackedSelection
from coffea.lumi_tools import LumiMask
from coffea.util import load, save
from optparse import OptionParser
from coffea.nanoevents.methods import vector
import gzip
import glob
import os
import sys

def update(events, collections):
    """Return a shallow copy of events array with some collections swapped out"""
    out = events
    for name, value in collections.items():
        out = ak.with_field(out, value, name)
    return out

class AnalysisProcessor(processor.ProcessorABC):

    lumis = {
        # Integrated luminosity for the 2024 Golden JSON, in 1/fb.
        # https://twiki.cern.ch/twiki/bin/view/CMS/LumiRecommendationsRun3 (r39):
        # 110.11 +/- 1.77 (1.6%), reference CERN-CMS-DP-2026-003.
        '2024': 110.11
    }

    lumiMasks = {
        # https://twiki.cern.ch/twiki/bin/view/CMS/PdmVRun3Analysis
        '2024': LumiMask("data/jsons/Cert_Collisions2024_378981_386951_Golden.json"),
    }

    met_filters = {
        # https://cms-jme-jmar.docs.cern.ch/recommendations/met/noise_filters/
        # Run 3 list; HBHENoiseFilter and HBHENoiseIsoFilter are not required,
        # and Flag_METFilters no longer exists in NanoAODv15.
        '2024': [
                'goodVertices',
                'globalSuperTightHalo2016Filter',
                'EcalDeadCellTriggerPrimitiveFilter',
                'BadPFMuonFilter',
                'BadPFMuonDzFilter',
                'hfNoisyHitsFilter',
                'eeBadScFilter',
                'ecalBadCalibFilter'
                ]
    }

    def __init__(self, year, xsec, corrections, ids, common, mode='analysis', name=''):

        # name: the name given to the processors (option -n). In analysis mode, the output of the
        # run in btag mode is read from hists/btag_monowprime<name>/.

        # mode 'analysis': templates and control histograms, with the b-tagging event weight.
        # mode 'btag':     b-tagging efficiency maps only (simulation, nominal collections, no event
        #                  weights), filled in the phase space of the signal regions without their
        #                  b-tag requirements. To be run once, before analysis mode, which reads
        #                  the maps back through BTagCorrector (BTV: efficiencies must be derived in the
        #                  phase space of the analysis and per group of processes; here per dataset).
        if mode not in ('analysis', 'btag'):
            raise ValueError(f"Unknown mode '{mode}': use 'analysis' or 'btag'")
        self._mode = mode
        self._year = year
        self._lumi = 1000.*float(AnalysisProcessor.lumis[year])
        self._xsec = xsec
        self._systematics = True

        # Jet energy scale sources: each one is two more passes over the simulated events (up, down).
        # Either the reduced set of 11 sources (JME default, Run 3 mono-jet AN-2023/206: six correlated
        # across years, five per year) or the single source 'Total'. Both are in corrections.py.
        # For the moment the single source, to keep the number of passes low.
        #self._jes_sources = [
        #    'Regrouped_Absolute',
        #    'Regrouped_RelativeBal',
        #    'Regrouped_BBEC1',
        #    'Regrouped_EC2',
        #    'Regrouped_HF',
        #    'Regrouped_FlavorQCD',
        #    f'Regrouped_Absolute_{year}',
        #    f'Regrouped_RelativeSample_{year}',
        #    f'Regrouped_BBEC1_{year}',
        #    f'Regrouped_EC2_{year}',
        #    f'Regrouped_HF_{year}',
        #]
        self._jes_sources = ['Total']

        # Substrings matched against the dataset name (13.6 TeV naming, see data/process.py).
        mc = ('Zto2Nu','WtoLNu','DYto2L','TTto','TBbarQ','TbarBQ','TBbarto','TbarBto','TWminus','TbarWplus','WW','WZ','ZZ','QCD')
        # Signal: all the mono-W' mass points, wprimedm_MWp<W' mass>_MHd<dark Higgs mass>_
        signal = ('wprimedm',)
        self._samples = {
            'sr':    mc + signal + ('JetMET',),
            'tmcr':  mc + signal + ('JetMET',),
            'tecr':  mc + signal + ('EGamma',),
        }
        
        # Trigger paths follow the Run 3 mono-jet analysis (NPS-25-008, AN-2023/206,
        # Table "HLT paths and the associated L1 seeds", 2022-2023 data).
        # All paths are present in 2024 NanoAODv15 (checked in Run2024F).
        self._met_triggers = {
            # JetMET primary dataset
            '2024': [
                'PFMETNoMu120_PFMHTNoMu120_IDTight',
                'PFMETNoMu120_PFMHTNoMu120_IDTight_PFHT60'
            ]
        }

        self._singleelectron_triggers = {
            # EGamma primary dataset
            '2024': [
                'Ele32_WPTight_Gsf',
                'Ele115_CaloIdVT_GsfTrkIdT',
                'Photon200'
            ]
        }

        self._corrections = corrections
        self._ids = ids
        self._common = common
        # Top tagging: loose working point (5% QCD mistag rate) of the mass-decorrelated GloParT discriminant
        self._TvsQCDwp = {
            year: wps['loose'] for year, wps in self._common['toptagWPs']['glopart3'].items()
        }

        # Groups of simulated datasets sharing one b-tagging efficiency map: BTV asks for efficiencies derived
        # separately for groups of simulated processes, leaving the grouping to the analysis. Substrings
        # matched against the dataset name, as in self._samples. With one map per dataset most maps had too
        # few jets. In the samples of 2024 the efficiencies of ttbar and single top agree within statistics.
        # Z->nunu and DY are the same physics process and share a map; W+jets has its own (its light-jet
        # efficiency is 13% higher than the one of Z->nunu).
        # To change the groups, edit them here and create the processor again: the 'btag' mode keeps the
        # jet counts of each dataset, so nothing has to be run again.
        self._btag_groups = {
            'Top':     ('TTto','TBbarQ','TbarBQ','TBbarto','TbarBto','TWminus','TbarWplus'),
            'WJets':   ('WtoLNu',),
            'ZJets':   ('Zto2Nu','DYto2L'),
            'Diboson': ('WW','WZ','ZZ'),
            'QCD':     ('QCD',),
        }

        # Output of the 'btag' mode (one file per dataset, written by run.py): the two maps of the dataset
        # (resolved and boosted, see postprocess) and the jet counts they are made from, by working point,
        # pass/fail, hadron flavour, pT, |eta| and category. The counts are read here, once, when the processor is created,
        # so that the maps are pickled with the processor and no file is read while the events are processed.
        # Not needed in 'btag' mode, which is the one producing these files.
        if self._mode == 'analysis':

            # Jet counts of the datasets of each group. The histograms are kept in a list and not added to
            # each other: adding two histograms whose axes are not defined in the same way (as the 'btag'
            # axis of outputs made before and after it got fixed categories) gives wrong counts, with no error.
            btageff = {}
            for filename in glob.glob('hists/btag_monowprime'+name+'/*.coffea'):
                dataset = os.path.basename(filename).replace('.coffea', '')
                counts = load(filename)['btageff']
                # No event of the dataset passes the selection (e.g. QCD at low HT)
                if counts.sum() == 0:
                    continue
                for group, names in self._btag_groups.items():
                    if not any(_name in dataset for _name in names):
                        continue
                    if group not in btageff:
                        btageff[group] = []
                    btageff[group].append(counts[{'region': sum, 'ntoptaggable': sum}])

            # One efficiency map per group: the fraction of jets passing each working point, by hadron
            # flavour, |eta| and pT. The signal regions and the two categories (0 and 1 top-taggable AK8
            # jets) are added together: the efficiencies of the two categories agree within a few percent,
            # and the boosted one alone has too few jets. An efficiency is a ratio: it is computed here,
            # from the counts of all the datasets of the group, added bin by bin. Format of the BTV example (see BTagCorrector in corrections.py): inputs
            # working point (L, M, ...), hadron flavour (0, 4, 5), |eta| and pT. Empty bins get efficiency 0.
            wp_names = {'loose': 'L', 'medium': 'M', 'tight': 'T', 'xtight': 'XT', 'xxtight': 'XXT'}
            self._btagmaps = {}
            for group in btageff:
                pt_edges = [float(x) for x in btageff[group][0].axes['pt'].edges]
                abseta_edges = [float(x) for x in btageff[group][0].axes['abseta'].edges]
                wp_content = []
                for wp in btageff[group][0].axes['wp']:
                    flav_content = []
                    for flav in [0, 4, 5]:
                        passed = sum(counts[{'wp': wp, 'btag': 'pass', 'flavor': hist.loc(flav)}].values() for counts in btageff[group])
                        total = sum(counts[{'wp': wp, 'btag': sum, 'flavor': hist.loc(flav)}].values() for counts in btageff[group])
                        eff = np.where(total > 0, passed/np.maximum(total, 1e-12), 0.)   # axes: pt, abseta
                        abseta_content = [
                            {"nodetype": "binning", "input": "pt", "edges": pt_edges, "flow": "clamp",
                             "content": [float(eff[ipt, ieta]) for ipt in range(len(pt_edges)-1)]}
                            for ieta in range(len(abseta_edges)-1)
                        ]
                        flav_content.append({"key": flav, "value": {
                            "nodetype": "binning", "input": "abseta", "edges": abseta_edges, "flow": "clamp",
                            "content": abseta_content}})
                    wp_content.append({"key": wp_names[wp], "value": {"nodetype": "category", "input": "flav", "content": flav_content}})
                self._btagmaps[group] = [{
                    "version": 1,
                    "name": group,
                    "inputs": [
                        {"name": "wp", "type": "string"},
                        {"name": "flav", "type": "int"},
                        {"name": "abseta", "type": "real"},
                        {"name": "pt", "type": "real"},
                    ],
                    "output": {"name": "efficiency", "type": "real"},
                    "data": {"nodetype": "category", "input": "wp", "content": wp_content},
                }]

        self.make_btag_output = lambda: {
            'btageff': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.StrCategory([], name='wp', growth=True, label='Working point'),
                hist.axis.StrCategory(['pass', 'fail'], name='btag', label='pass/fail'),
                hist.axis.IntCategory([0, 4, 5], name='flavor', label='Jet hadronFlavour'),
                # Binning of the BTV scale factor derivation
                hist.axis.Variable([20, 30, 50, 70, 100, 140, 200, 300, 600, 1000], name='pt', label=r'Jet $p_{T}$ [GeV]'),
                hist.axis.Variable([0, 1.4, 2.0, 2.5], name='abseta', label=r'Jet |$\eta$|'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
            ),
        }

        # Categories: the axis 'ntoptaggable' of the histograms is the number of top-taggable AK8 jets.
        # 0: resolved, 1: boosted, as the index of the region definitions (regions[0], regions[1]).
        # Events with two or more are in neither category and are not filled.
        self.make_output = lambda: {
            # Sum of generator weights, for each systematic filled in 'template'
            'sumw': hist.Hist(
                hist.axis.StrCategory([], name='systematic', growth=True),
                storage=hist.storage.Double(),
            ),
            'template': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.StrCategory([], name='systematic', growth=True),
                hist.axis.Variable([250,310,370,3000], name='recoil', label=r'$U$ [GeV]'),
                # 50 GeV bins from 150 GeV to 1 TeV, 250 GeV bins from 1 to 3.25 TeV
                hist.axis.Variable([150,200,250,300,350,400,450,500,550,600,650,700,750,800,850,900,950,1000,1250,1500,1750,2000,2250,2500,2750,3000,3250], name='mWprime', label=r"W' candidate mass [GeV]"),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'TvsQCD': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(15,0,1, name='TvsQCD', label='TvsQCD'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'mindphirecoil': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,0,3.5, name='mindphirecoil', label='Min dPhi(Recoil,AK4s)'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'minDphirecoil': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,0,3.5, name='minDphirecoil', label='Min dPhi(Recoil,AK8s)'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'CaloMinusPfOverRecoil': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(35,0,1, name='CaloMinusPfOverRecoil', label='Calo - Pf / Recoil'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'recoil': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,250,1000, name='recoil', label=r'$U$ [GeV]'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'j1pt': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(40,30,1250., name='j1pt', label='AK4 Leading Jet Pt'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'fj1pt': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,160.,1250., name='fj1pt', label='AK8 Leading SoftDrop Jet Pt'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'fj1msd': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,0,300, name='fj1msd', label=r'Top-taggable AK8 Jet Soft-Drop Mass [GeV]'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'njets': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.IntCategory([0, 1, 2, 3, 4, 5, 6], name='njets', label='AK4 Number of Jets'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'nbtagM': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.IntCategory([0, 1, 2, 3, 4, 5, 6], name='nbtagM', label='AK4 Number of UParT Medium b-tagged Jets'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'mT': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(20,0,600, name='mT', label='Transverse Mass'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'wmass': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,0,300, name='wmass', label=r'W candidate mass [GeV]'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'topmass': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(40,0,400, name='topmass', label=r'Top quark candidate mass [GeV]'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'mTb': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(30,0,600, name='mTb', label=r'$m_{T}^{b}$ [GeV]'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'mlb': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(24,0,600, name='mlb', label=r'$m_{\ell b}$ [GeV]'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'l1pt': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(40,30,1250, name='l1pt', label='Leading Lepton Pt'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
            'l1eta': hist.Hist(
                hist.axis.StrCategory([], name='region', growth=True),
                hist.axis.Regular(48,-2.4,2.4, name='l1eta', label='Leading Lepton Eta'),
                hist.axis.Integer(0, 2, name='ntoptaggable', label='Top-taggable AK8 jets', underflow=False, overflow=False),
                storage=hist.storage.Weight(),
            ),
    }
    def preprocess(self, events, output):

        ###
        # What is done once for each chunk of events, before anything else:
        # - the sums of generator weights (simulation), which need all the events of the chunk;
        # - the event selection every region requires: certified luminosity sections (data), MET filters,
        #   and at least one of the triggers.
        # The selected events are returned, and the sums are added to the 'sumw' histogram of the output.
        #
        # With the column cache (run.py), both are saved for the chunk the first time, whatever the mode.
        # In the runs that follow they are taken from there and nothing of this is computed again: the
        # columns it needs are not read for all the events any more. If the selection or the sums are
        # changed here, the cache has to be deleted.
        ###

        isData = not hasattr(events, "genWeight")

        # The column cache of this chunk, or None when run.py is told not to use it (--nocache)
        column_cache = events.attrs['@events_factory'].buffer_cache
        chunk = events.attrs['@events_factory']._partition_key

        saved = None
        if column_cache is not None:
            saved = column_cache.preselection(chunk)

        if saved is not None:
            selected, sumw = saved

        else:

            # Sum of generator weights over all the events of the chunk, before the selection: the nominal one
            # and the one of each theory variation, which changes the generator weights (see process_shift).
            # They normalise the histograms to cross section and luminosity (macros/scale.py).
            sumw = {}
            if not isData:
                sumw['nominal'] = ak.sum(events.genWeight)

                # Renormalisation and factorisation scales: envelope of the seven-point variation.
                # LHEScaleWeight (muR, muF): [0] (0.5, 0.5), [1] (0.5, 1), [3] (1, 0.5), [4] (1, 1), [5] (1, 2), [7] (2, 1), [8] (2, 2)
                if hasattr(events, 'LHEScaleWeight') and ak.all(ak.num(events.LHEScaleWeight, axis=1) == 9):
                    seven_points = events.LHEScaleWeight[:, [0, 1, 3, 4, 5, 7, 8]]
                    sumw['scaleUp'] = ak.sum(events.genWeight*ak.max(seven_points, axis=1))
                    sumw['scaleDown'] = ak.sum(events.genWeight*ak.min(seven_points, axis=1))

                # Parton shower. PSWeight: [0] ISR up, [1] FSR up, [2] ISR down, [3] FSR down
                if hasattr(events, 'PSWeight') and ak.all(ak.num(events.PSWeight, axis=1) == 4):
                    sumw['ISRUp'] = ak.sum(events.genWeight*events.PSWeight[:, 0])
                    sumw['ISRDown'] = ak.sum(events.genWeight*events.PSWeight[:, 2])
                    sumw['FSRUp'] = ak.sum(events.genWeight*events.PSWeight[:, 1])
                    sumw['FSRDown'] = ak.sum(events.genWeight*events.PSWeight[:, 3])

                # Parton distribution functions and alpha_S, combined in quadrature for each event.
                # LHEPdfWeight: [1]-[100] Hessian members, [101] and [102] the two alpha_S variations
                if hasattr(events, 'LHEPdfWeight') and ak.all(ak.num(events.LHEPdfWeight, axis=1) == 103):
                    pdf_members = events.LHEPdfWeight[:, 1:101]
                    pdf_unc     = np.sqrt(ak.sum((pdf_members - 1)**2, axis=1))
                    alphas_unc  = abs(events.LHEPdfWeight[:, 102] - events.LHEPdfWeight[:, 101])/2
                    pdfas_unc   = np.sqrt(pdf_unc**2 + alphas_unc**2)
                    sumw['pdfUp'] = ak.sum(events.genWeight*(1 + pdfas_unc))
                    sumw['pdfDown'] = ak.sum(events.genWeight*(1 - pdfas_unc))

            # Event selection: certified luminosity sections (data), MET filters, at least one trigger
            lumimask = np.ones(len(events), dtype='bool')
            if isData:
                lumimask = ak.to_numpy(AnalysisProcessor.lumiMasks[self._year](events.run, events.luminosityBlock))

            met_filters = np.ones(len(events), dtype='bool')
            #if isData: met_filters = met_filters & events.Flag['eeBadScFilter']#this filter is recommended for data only
            for flag in AnalysisProcessor.met_filters[self._year]:
                met_filters = met_filters & ak.to_numpy(events.Flag[flag])

            # The pTmiss triggers (signal and muon regions) and the electron ones (electron region). An event is
            # kept if it fires either; each region then asks for its own (see the region definitions).
            met_triggers = np.zeros(len(events), dtype='bool')
            for path in self._met_triggers[self._year]:
                if not hasattr(events.HLT, path): continue
                met_triggers = met_triggers | ak.to_numpy(events.HLT[path])

            singleelectron_triggers = np.zeros(len(events), dtype='bool')
            for path in self._singleelectron_triggers[self._year]:
                if not hasattr(events.HLT, path): continue
                singleelectron_triggers = singleelectron_triggers | ak.to_numpy(events.HLT[path])

            selected = lumimask & met_filters & (met_triggers | singleelectron_triggers)

        # Only the selected events are used from here on. The column cache saves the selection and the
        # sums, and every column of the chunk with the selected events only.
        if column_cache is not None:
            column_cache.select(selected, sumw)

        # The b-tagging efficiency maps ('btag' mode) are not normalised: their output has no 'sumw'
        if self._mode == 'analysis':
            for systematic in sumw:
                output['sumw'].fill(systematic=systematic, weight=sumw[systematic])

        return events[selected]

    def process(self, events):
        isData = not hasattr(events, "genWeight")

        # Empty histograms of the output
        if self._mode == 'btag':
            output = self.make_btag_output()
        else:
            output = self.make_output()

        events = self.preprocess(events, output)

        # Chunks in which no event is selected: the sum of generator weights is still returned
        if len(events) == 0:
            return output

        # V+jets: each sample binned in the boson pT holds all the events above its threshold (the
        # PTNuNu-200 one has every event with pT(nunu) > 200 GeV), so the samples overlap. From each one
        # only the events up to the threshold of the next are kept, as the Run 3 mono-jet analysis does
        # (pyRAT, modules/sample_stitcher.py). LHE.Vpt is the pT of the boson at matrix-element level.
        # Thresholds: 100, 200, 400 and 600 GeV. The events are dropped here, before the corrections and
        # the passes over the systematic variations, which are then not computed for them. The sum of
        # generator weights is filled in preprocess with all the events of the sample, as its cross
        # section requires. Not part of the preselection, which is stored in the column cache.
        dataset = events.metadata['dataset']
        if 'PTNuNu-100' in dataset or 'PTLNu-100' in dataset or 'PTLL-100' in dataset:
            events = events[events.LHE.Vpt < 200]
        if 'PTNuNu-200' in dataset or 'PTLNu-200' in dataset or 'PTLL-200' in dataset:
            events = events[events.LHE.Vpt < 400]
        if 'PTNuNu-400' in dataset or 'PTLNu-400' in dataset or 'PTLL-400' in dataset:
            events = events[events.LHE.Vpt < 600]

        # Chunks in which no event is left
        if len(events) == 0:
            column_cache = events.attrs['@events_factory'].buffer_cache
            if column_cache is not None:
                column_cache.send()
            return output

        ###
        # Jet energy corrections, with the factories built in corrections.py (coffea's CorrectedJetsFactory
        # and the JME correctionlib files).
        # Data and simulation: the energy scale stored in NanoAOD is undone and the recommended one
        # is applied (run dependent in data). Simulation only: resolution smearing, and the varied
        # collections for each energy scale source and for the resolution.
        # AK4 jets and soft-drop subjets take the AK4 corrections, AK8 jets the AK8 ones.
        ###

        jet_factory    = self._corrections['jet_factory'][self._year]
        fatjet_factory = self._corrections['fatjet_factory'][self._year]
        met_factory    = self._corrections['met_factory']

        def build_jecs(jets, genjets, jet_factory, threshold):
            # jets: the collection to correct. genjets: name of the generator-level jets it is matched to
            # in simulation. threshold: largest distance of the match, half the jet radius (JME).
            jets['pt_raw'] = (1 - jets.rawFactor)*jets.pt
            jets['mass_raw'] = (1 - jets.rawFactor)*jets.mass
            # Not 'rho': coffea's vector methods read a field of that name as the transverse momentum
            jets['event_rho'] = ak.broadcast_arrays(events.Rho.fixedGridRhoFastjetAll, jets.pt)[0]
            jets['run'] = ak.broadcast_arrays(ak.values_astype(events.run, np.int64), jets.pt)[0]
            if isData:
                return jet_factory['data'].build(jets)
            # pT of the closest generator-level jet within the threshold, 0 if there is none.
            # coffea then uses the scaling method for the resolution smearing if this is non-zero and
            # within three times the resolution of the jet pT, and random smearing otherwise.
            jets['pt_gen'] = ak.values_astype(ak.fill_none(jets.nearest(events[genjets], threshold=threshold).pt, 0.), np.float32)
            # b-tagging efficiency maps: only the nominal jets are used, so the factories without the
            # energy scale uncertainty sources are taken (see corrections.py)
            mc = 'mc_nominal' if self._mode == 'btag' else 'mc'
            return jet_factory[mc].build(jets)

        # nominal: the corrected collections, which replace the ones of NanoAOD in every pass over the events.
        # shifts: one entry for each pass, with the collections that replace the nominal ones and the name of
        # the variation. The first is the nominal pass, with nothing replaced.
        # A collection is corrected only if the selected events of the chunk have at least one of its
        # objects: coffea cannot correct an empty collection of jets in simulation (it takes the seed of the
        # resolution smearing from the first and last jet).
        nominal = {}
        shifts = [({}, None)]

        if ak.sum(ak.num(events.Jet, axis=1)) > 0:
            jets = build_jecs(events.Jet, 'GenJet', jet_factory, 0.2)
            nominal["Jet"] = jets

            ###
            # Missing transverse momentum: the change of the AK4 jets with respect to NanoAOD (new energy
            # scale, resolution smearing, and their variations) is propagated to PuppiMET, for the jets
            # entering the Type-1 correction (pT > 15 GeV, electromagnetic fraction < 0.9).
            # AK8 jets are not propagated (JME recommendation).
            ###

            met = events.PuppiMET
            met['MetUnclustEnUpDeltaX'] = met.ptUnclusteredUp*np.cos(met.phiUnclusteredUp) - met.pt*np.cos(met.phi)
            met['MetUnclustEnUpDeltaY'] = met.ptUnclusteredUp*np.sin(met.phiUnclusteredUp) - met.pt*np.sin(met.phi)
            type1_jets = jets[(jets.pt > 15) & ((jets.neEmEF + jets.chEmEF) < 0.9)]
            met = met_factory.build(met, type1_jets)
            nominal["PuppiMET"] = met
        else:
            # No AK4 jet in the chunk: no region can be entered, and the missing transverse momentum,
            # whose correction comes from the AK4 jets, cannot be corrected. The chunk ends here.
            # A column cache on another storage (xrootd) receives what was read.
            column_cache = events.attrs['@events_factory'].buffer_cache
            if column_cache is not None:
                column_cache.send()
            return output

        if ak.sum(ak.num(events.SubJet, axis=1)) > 0:
            subjets = build_jecs(events.SubJet, 'SubGenJetAK8', jet_factory, 0.2)
            nominal["SubJet"] = subjets

        if ak.sum(ak.num(events.FatJet, axis=1)) > 0:
            fatjets = build_jecs(events.FatJet, 'GenJetAK8', fatjet_factory, 0.4)
            nominal["FatJet"] = fatjets

        ###
        # Muon momentum scale (data and simulation) and resolution (simulation), applied here with the
        # Muon POG module, following its coffea example. Muons outside 26 < pT < 200 GeV keep their pT.
        # The corrected muon pT is not propagated to the missing transverse momentum.
        ###

        import contextlib, io
        if ak.sum(ak.num(events.Muon, axis=1)) > 0:
            MuonScaRe, muon_cset = self._corrections['get_mu_pt_sf'](self._year)
            muons = events.Muon
            # The module prints a message for every chunk with muons outside 26-200 GeV: silenced here.
            with contextlib.redirect_stdout(io.StringIO()):
                if isData:
                    muons['pt'] = MuonScaRe.pt_scale(1, muons.pt, muons.eta, muons.phi, muons.charge, muon_cset, nested=True)
                else:
                    pt_scaled  = MuonScaRe.pt_scale(0, muons.pt, muons.eta, muons.phi, muons.charge, muon_cset, nested=True)
                    pt_smeared = MuonScaRe.pt_resol(pt_scaled, muons.eta, muons.phi, muons.nTrackerLayers, events.event, events.luminosityBlock, muon_cset, nested=True)
                    muons['pt'] = pt_smeared
            nominal["Muon"] = muons

        if self._systematics and not isData and self._mode == 'analysis':
            # Jet energy scale sources and jet energy resolution. A variation moves all the corrected jet
            # collections and the missing transverse momentum together, in one pass over the events.
            for variation in [f'JES_{source}' for source in self._jes_sources] + ['JER']:
                for direction, label in [('up', 'Up'), ('down', 'Down')]:
                    collections = {
                        "Jet": jets[variation][direction],
                        "PuppiMET": met[variation][direction],
                    }
                    if "SubJet" in nominal:
                        collections["SubJet"] = subjets[variation][direction]
                    if "FatJet" in nominal:
                        collections["FatJet"] = fatjets[variation][direction]
                    shifts.append((collections, variation+label))

            # Unclustered energy
            shifts.append(({"PuppiMET": met.MET_UnclusteredEnergy.up}, "UESUp"))
            shifts.append(({"PuppiMET": met.MET_UnclusteredEnergy.down}, "UESDown"))

            # Muon momentum scale and resolution.
            # ak.with_field returns a new array: muons['pt'] = ... would change the array already stored
            # in nominal and in the previous variations, and all passes would see the last variation.
            if "Muon" in nominal:
                with contextlib.redirect_stdout(io.StringIO()):
                    # The Muon POG functions can return a pT that is not a number: the uncertainty of the
                    # scale is the square root of a sum that turns negative for a few muons of very low pT
                    # (seen for one of 5.7 GeV), far below the 26-200 GeV range of the correction. Such a
                    # muon keeps its nominal pT in the variation.
                    pt_scale_up = MuonScaRe.pt_scale_var(pt_smeared, muons.eta, muons.phi, muons.charge, 'up', muon_cset, nested=True)
                    pt_scale_up = ak.where(np.isfinite(pt_scale_up), pt_scale_up, pt_smeared)
                    muons = ak.with_field(muons, pt_scale_up, 'pt')
                    shifts.append(({"Muon": muons}, 'muon_scaleUp'))

                    pt_scale_down = MuonScaRe.pt_scale_var(pt_smeared, muons.eta, muons.phi, muons.charge, 'dn', muon_cset, nested=True)
                    pt_scale_down = ak.where(np.isfinite(pt_scale_down), pt_scale_down, pt_smeared)
                    muons = ak.with_field(muons, pt_scale_down, 'pt')
                    shifts.append(({"Muon": muons}, 'muon_scaleDown'))

                    pt_resolution_up = MuonScaRe.pt_resol_var(pt_scaled, pt_smeared, muons.eta, 'up', muon_cset, nested=True)
                    pt_resolution_up = ak.where(np.isfinite(pt_resolution_up), pt_resolution_up, pt_smeared)
                    muons = ak.with_field(muons, pt_resolution_up, 'pt')
                    shifts.append(({"Muon": muons}, 'muon_resolutionUp'))

                    pt_resolution_down = MuonScaRe.pt_resol_var(pt_scaled, pt_smeared, muons.eta, 'dn', muon_cset, nested=True)
                    pt_resolution_down = ak.where(np.isfinite(pt_resolution_down), pt_resolution_down, pt_smeared)
                    muons = ak.with_field(muons, pt_resolution_down, 'pt')
                    shifts.append(({"Muon": muons}, 'muon_resolutionDown'))

        # Each pass: the nominal collections, with the ones of the variation in their place.
        # Their histograms are added to the output, which holds the sum of generator weights.
        output = processor.accumulate([output] + [self.process_shift(update(events, {**nominal, **collections}), name) for collections, name in shifts])

        # All the columns of this chunk have been read: a column cache on another storage (xrootd) receives them now
        column_cache = events.attrs['@events_factory'].buffer_cache
        if column_cache is not None:
            column_cache.send()

        return output

    def process_shift(self, events, shift_name):

        dataset = events.metadata['dataset']

        selected_regions = []
        for region, samples in self._samples.items():
            for sample in samples:
                if sample not in dataset: continue
                selected_regions.append(region)

        isData = not hasattr(events, "genWeight")
        selection = PackedSelection(dtype="uint64")
        if self._mode == 'btag':
            output = self.make_btag_output()
        else:
            output = self.make_output()

        ###
        #Getting corrections, ids from .coffea files
        ###

        get_met_trig_weight      = self._corrections['get_met_trig_weight']
        get_ele_loose_id_sf      = self._corrections['get_ele_loose_id_sf']
        get_ele_tight_id_sf      = self._corrections['get_ele_tight_id_sf']
        get_ele_trig_weight      = self._corrections['get_ele_trig_weight']
        get_ele_reco_sf_below20  = self._corrections['get_ele_reco_sf_below20']
        get_ele_reco_sf_above20  = self._corrections['get_ele_reco_sf_above20']
        get_mu_loose_id_sf       = self._corrections['get_mu_loose_id_sf']
        get_mu_tight_id_sf       = self._corrections['get_mu_tight_id_sf']
        get_mu_loose_iso_sf      = self._corrections['get_mu_loose_iso_sf']
        get_mu_tight_iso_sf      = self._corrections['get_mu_tight_iso_sf']
        get_pu_weight            = self._corrections['get_pu_weight']    
        get_nlo_ewk_weight       = self._corrections['get_nlo_ewk_weight']    
        
        isLooseElectron = self._ids['isLooseElectron'] 
        isTightElectron = self._ids['isTightElectron'] 
        isLooseMuon     = self._ids['isLooseMuon']     
        isTightMuon     = self._ids['isTightMuon']     
        isLooseTau      = self._ids['isLooseTau']      
        isLoosePhoton   = self._ids['isLoosePhoton']   
        isGoodAK4       = self._ids['isGoodAK4']       
        passJetID       = self._ids['passJetID']
        passJetVetoMap  = self._common['passJetVetoMap']
        passPileupJetID = self._common['passPileupJetID']
        isGoodAK8       = self._ids['isGoodAK8']       
        
        btagWPs = self._common['btagWPs']['upartak4'][self._year]

        ###
        #Initialize global quantities (MET ecc.)
        ###

        calomet = events.CaloMET
        met = events.PuppiMET
        # Two-vector in the transverse plane, as for the leptons and jets below: the recoil is the sum of
        # this vector and the lepton one. (coffea 2026: the magnitude is named 'rho'; '.r' still reads it.)
        met['T'] = ak.zip(
            {
                "rho": met.pt,
                "phi": met.phi,
            },
            with_name="PolarTwoVector",
            behavior=vector.behavior,
        )

        ###
        #Initialize physics objects
        ###

        # Muons carry the momentum scale and resolution corrections here (see process)
        mu = events.Muon
        # The MUO scale factors are binned in the signed eta, and differ between the two sides of the detector
        mu['isloose'] = isLooseMuon(mu)
        mu['id_sf'] = ak.where(
            mu.isloose, 
            get_mu_loose_id_sf(self._year, mu.eta, mu.pt), 
            ak.ones_like(mu.pt)
        )
        mu['iso_sf'] = ak.where(
            mu.isloose, 
            get_mu_loose_iso_sf(self._year, mu.eta, mu.pt), 
            ak.ones_like(mu.pt)
        )
        mu['istight'] = isTightMuon(mu)
        mu['id_sf'] = ak.where(
            mu.istight, 
            get_mu_tight_id_sf(self._year, mu.eta, mu.pt), 
            mu.id_sf
        )
        mu['iso_sf'] = ak.where(
            mu.istight, 
            get_mu_tight_iso_sf(self._year, mu.eta, mu.pt), 
            mu.iso_sf
        )
        mu['T'] = ak.zip(
            {
                "rho": mu.pt,
                "phi": mu.phi,
            },
            with_name="PolarTwoVector",
            behavior=vector.behavior,
        )
        mu_loose=mu[mu.isloose]
        mu_tight=mu[mu.istight]
        mu_ntot = ak.num(mu, axis=1)
        mu_nloose = ak.num(mu_loose, axis=1)
        mu_ntight = ak.num(mu_tight, axis=1)
        leading_mu = ak.firsts(mu_tight)

        e = events.Electron
        e['isclean'] = ak.all(e.metric_table(mu_loose) > 0.3, axis=2)
        e['reco_sf'] = ak.where(
            (e.pt<20),
            get_ele_reco_sf_below20(self._year, e.eta+e.deltaEtaSC, e.pt), 
            get_ele_reco_sf_above20(self._year, e.eta+e.deltaEtaSC, e.pt)
        )
        e['isloose'] = isLooseElectron(e)
        e['id_sf'] = ak.where(
            e.isloose,
            get_ele_loose_id_sf(self._year, e.eta+e.deltaEtaSC, e.pt),
            ak.ones_like(e.pt)
        )
        e['istight'] = isTightElectron(e)
        e['id_sf'] = ak.where(
            e.istight,
            get_ele_tight_id_sf(self._year, e.eta+e.deltaEtaSC, e.pt),
            e.id_sf
        )
        e['T'] = ak.zip(
            {
                "rho": e.pt,
                "phi": e.phi,
            },
            with_name="PolarTwoVector",
            behavior=vector.behavior,
        )
        e_clean = e[e.isclean]
        e_loose = e_clean[e_clean.isloose]
        e_tight = e_clean[e_clean.istight]
        e_ntot = ak.num(e, axis=1)
        e_nloose = ak.num(e_loose, axis=1)
        e_ntight = ak.num(e_tight, axis=1)
        leading_e = ak.firsts(e_tight)

        tau = events.Tau
        tau['isclean']=(
            ak.all(tau.metric_table(mu_loose) > 0.4, axis=2) 
            & ak.all(tau.metric_table(e_loose) > 0.4, axis=2)
        )
        
        tau['isloose']=isLooseTau(tau)
        tau_clean=tau[tau.isclean]
        tau_loose=tau_clean[tau_clean.isloose]
        tau_ntot=ak.num(tau, axis=1)
        tau_nloose=ak.num(tau_loose, axis=1)

        pho = events.Photon
        pho['isclean']=(
            ak.all(pho.metric_table(mu_loose) > 0.5, axis=2)
            & ak.all(pho.metric_table(e_loose) > 0.5, axis=2)
            & ak.all(pho.metric_table(tau_loose) > 0.5, axis=2)
        )
        pho['isloose']=isLoosePhoton(pho)
        pho_clean=pho[pho.isclean]
        pho_loose=pho_clean[pho_clean.isloose]
        pho_ntot=ak.num(pho, axis=1)
        pho_nloose=ak.num(pho_loose, axis=1)

        fj = events.FatJet
        # Soft-drop mass: invariant mass of the two subjets, which carry the AK4 energy scale and resolution
        # corrections (JME jet-mass recommendation; no further mass correction needed). Residual uncertainties,
        # not applied here: 1% on the mass scale, 2% on the mass resolution; provisional for 2024.
        # The subjets are taken from events.SubJet, which holds the corrected ones, through their position
        # within the event (subJetIdx1 and subJetIdx2, -1 when the subjet does not exist). Not through
        # fj.subjets or subJetIdxG: those count positions from the start of the chunk as read from the file,
        # so they return the uncorrected subjets and are no longer valid after the trigger selection in process.
        subjet1 = events.SubJet[ak.mask(fj.subJetIdx1, fj.subJetIdx1 >= 0)]
        subjet2 = events.SubJet[ak.mask(fj.subJetIdx2, fj.subJetIdx2 >= 0)]
        # Sum of the two four-momenta; a subjet that does not exist contributes zero
        sd = ak.zip(
            {
                "x": ak.fill_none(subjet1.x, 0.) + ak.fill_none(subjet2.x, 0.),
                "y": ak.fill_none(subjet1.y, 0.) + ak.fill_none(subjet2.y, 0.),
                "z": ak.fill_none(subjet1.z, 0.) + ak.fill_none(subjet2.z, 0.),
                "t": ak.fill_none(subjet1.t, 0.) + ak.fill_none(subjet2.t, 0.),
            },
            with_name="LorentzVector",
            behavior=vector.behavior,
        )
        fj['msd_corr'] = sd.mass
        # Soft-drop (groomed) pT, from the same subjets. Not used yet: fj.pt is the AK8 jet pT with the AK8 corrections.
        fj['ptsd'] = sd.pt
        fj['isclean'] = (
            ak.all(fj.metric_table(mu_loose) > 0.8, axis=2)
            & ak.all(fj.metric_table(e_loose) > 0.8, axis=2)
            & ak.all(fj.metric_table(tau_loose) > 0.8, axis=2)
            & ak.all(fj.metric_table(pho_loose) > 0.8, axis=2)
        )
        fj['isgood'] = isGoodAK8(fj)
        # Jets on which the top tag is evaluated: the pT range and the soft-drop mass window in which
        # JME defines the GloParT top-tagging working points (pT > 400 GeV, 90 < mSD < 250 GeV).
        fj['istoptaggable'] = (fj.pt > 400) & (fj.msd_corr > 90) & (fj.msd_corr < 250)
        fj['T'] = ak.zip(
            {
                "rho": fj.pt,
                "phi": fj.phi,
            },
            with_name="PolarTwoVector",
            behavior=vector.behavior,
        )
        # Mass-decorrelated GloParT top discriminant recommended by JME:
        # https://cms-jme-jmar.docs.cern.ch/recommendations/boosted-object-tagging/
        probQCD=fj.globalParT3_QCD
        probT=fj.globalParT3_TopbWqq+fj.globalParT3_TopbWq
        fj['TvsQCD'] = probT/(probT+probQCD)
        # Top tag: loose working point (5% QCD mistag rate)
        fj['istoptagged'] = (fj.TvsQCD > self._TvsQCDwp[self._year])
        fj_good = fj[fj.isgood]
        fj_clean = fj_good[fj_good.isclean]
        fj_toptaggable = fj_clean[fj_clean.istoptaggable]
        fj_toptagged = fj_toptaggable[fj_toptaggable.istoptagged]
        fj_ntot = ak.num(fj, axis=1)
        fj_ngood = ak.num(fj_good, axis=1)
        fj_nclean = ak.num(fj_clean, axis=1)
        fj_ntoptaggable = ak.num(fj_toptaggable, axis=1)
        fj_ntoptagged = ak.num(fj_toptagged, axis=1)
        leading_fj = ak.firsts(fj_toptaggable)

        j = events.Jet
        # Jets carry the final energy corrections here (see process). Pileup jet ID: placeholder, no 2024 working point yet.
        j['isgood'] = isGoodAK4(j, self._year) & passPileupJetID(j, self._year)
        j['isclean'] = (
            ak.all(j.metric_table(mu_loose) > 0.4, axis=2)
            & ak.all(j.metric_table(e_loose) > 0.4, axis=2)
            & ak.all(j.metric_table(tau_loose) > 0.4, axis=2)
            & ak.all(j.metric_table(pho_loose) > 0.4, axis=2)
        )
        # Away from every top-taggable AK8 jet: all jets pass in events without one (resolved category)
        j['isiso'] = ak.all(j.metric_table(fj_toptaggable) > 0.8, axis=2)
        j['isbtagM'] = (j.btagUParTAK4B>btagWPs['medium'])
        # Quark (u, d, s, c) versus gluon score, from the UParT class probabilities:
        #   btagUParTAK4QvG = (u+d+s)/(u+d+s+g) and btagUParTAK4CvL = c/(c+u+d+s+g), so that
        #   1 - (1-QvG)*(1-CvL) = (u+d+s+c)/(u+d+s+c+g).
        # Charm is included because about half of the hadronic W boson decays are W -> cs.
        # NanoAOD stores -1 when a score is not defined: those jets get -1 and rank last.
        j['qvg'] = ak.where(
            (j.btagUParTAK4QvG >= 0) & (j.btagUParTAK4CvL >= 0),
            1 - (1 - j.btagUParTAK4QvG)*(1 - j.btagUParTAK4CvL),
            -1.
        )
        
        j['T'] = ak.zip(
            {
                "rho": j.pt,
                "phi": j.phi,
            },
            with_name="PolarTwoVector",
            behavior=vector.behavior,
        )
        j_good = j[j.isgood]
        j_clean = j_good[j_good.isclean]
        j_iso = j_clean[j_clean.isiso]
        j_btagM = j_clean[j_clean.isbtagM]
        j_iso_btagM = j_iso[j_iso.isbtagM]
        j_ntot=ak.num(j, axis=1)
        j_ngood=ak.num(j_good, axis=1)
        j_nclean=ak.num(j_clean, axis=1)
        j_niso=ak.num(j_iso, axis=1)
        j_nbtagM=ak.num(j_btagM, axis=1)
        j_iso_nbtagM=ak.num(j_iso_btagM, axis=1)
        leading_j = ak.firsts(j_clean)

        ###
        # W boson candidate of the resolved category: the two most quark-like AK4 jets among those that
        # are not b-tagged. No mass information is used to choose them.
        # No candidate in events with fewer than two such jets.
        ###

        j_nonb = j_clean[~j_clean.isbtagM]
        j_nonb = j_nonb[ak.argsort(j_nonb.qvg, axis=1, ascending=False)]
        j_w = ak.pad_none(j_nonb, 2, axis=1)
        w_candidate = j_w[:, 0] + j_w[:, 1]

        ###
        # Top quark candidate of the resolved category: the W boson candidate and the b-tagged AK4 jet
        # closest to it in Delta R. The other b-tagged jets are the extra b jets of the category.
        # No candidate in events without a W boson candidate or without a b-tagged jet.
        ###

        j_btagM_ranked = j_btagM[ak.argsort(j_btagM.delta_r(w_candidate), axis=1)]
        b_top = ak.firsts(j_btagM_ranked)
        top_candidate = w_candidate + b_top
        j_extra_btagM = j_btagM_ranked[:, 1:]

        # Masses of the two candidates; -1 in events without the candidate
        wmass = ak.fill_none(w_candidate.mass, -1.)
        topmass = ak.fill_none(top_candidate.mass, -1.)

        ###
        # W' boson candidate: the top quark candidate and the leading extra b jet.
        # Resolved (0 top-taggable AK8 jets): the top quark candidate built from AK4 jets and the leading
        # b-tagged AK4 jet not used in it.
        # Boosted: the top-taggable AK8 jet and the leading b-tagged AK4 jet that does not overlap with it.
        # -1 in events without a top quark candidate or without an extra b jet.
        ###

        def get_mWprime(top, bjets):
            leading = ak.argmax(bjets.pt, axis=1, keepdims=True)
            b = ak.firsts(bjets[leading])
            return ak.fill_none((top + b).mass, -1.)

        mWprime = ak.where(
            fj_ntoptaggable==0,
            get_mWprime(top_candidate, j_extra_btagM),
            get_mWprime(leading_fj, j_iso_btagM)
        )

        ###
        # Calculate recoil and transverse mass
        ###

        u = {
            'sr'    : met.T,
            'tecr'  : met.T+leading_e.T,
            'tmcr'  : met.T+leading_mu.T,
        }

        mT = {
            'tecr'  : np.sqrt(2*leading_e.pt*met.pt*(1-np.cos(met.T.delta_phi(leading_e.T)))),
            'tmcr'  : np.sqrt(2*leading_mu.pt*met.pt*(1-np.cos(met.T.delta_phi(leading_mu.T)))) 
        }

        # m_T^b: transverse mass of the recoil and the leading extra b jet, the b-tagged AK4 jet that does
        # not belong to the hadronic top quark candidate.
        # In ttbar events with a leptonic top quark decay, the extra b jet and the missing momentum come from
        # that top quark, and m_T^b is bounded by the top quark mass.
        # -1 in events without an extra b jet.
        # In the control regions the recoil takes the place of the missing momentum, as in the signal region.
        def get_mTb(recoil, bjets):
            leading = ak.argmax(bjets.pt, axis=1, keepdims=True)
            b = ak.firsts(bjets[leading])
            return ak.fill_none(np.sqrt(2*b.pt*recoil.r*(1-np.cos(recoil.delta_phi(b.T)))), -1.)

        # One definition per category, chosen event by event with the number of top-taggable AK8 jets.
        # Resolved (0): the extra b jets are the b-tagged AK4 jets not used in the top quark candidate.
        # Boosted: the b-tagged AK4 jets that do not overlap with the AK8 jet.
        # ak.zip turns each dictionary into one array with a field per region, so that mTb[region] works.
        mTb = ak.where(
            fj_ntoptaggable==0,
            ak.zip({region: get_mTb(u[region], j_extra_btagM) for region in u}),
            ak.zip({region: get_mTb(u[region], j_iso_btagM) for region in u})
        )

        # m_lb: invariant mass of the lepton and the leading extra b jet, the same b jet used in m_T^b.
        # Only in the lepton control regions.
        # If the lepton and the b jet come from the same top quark, as in ttbar events with one leptonic top
        # quark decay, m_lb is bounded by sqrt(m_top^2 - m_W^2), about 153 GeV.
        # In tW events where the lepton comes from the W boson produced with the top quark, the lepton and
        # the b jet do not come from the same particle and m_lb has no bound.
        # -1 in events without an extra b jet.
        def get_mlb(lepton, bjets):
            leading = ak.argmax(bjets.pt, axis=1, keepdims=True)
            b = ak.firsts(bjets[leading])
            return ak.fill_none((lepton + b).mass, -1.)

        # One definition per category, as for m_T^b.
        mlb = ak.where(
            fj_ntoptaggable==0,
            ak.zip({'tecr': get_mlb(leading_e, j_extra_btagM), 'tmcr': get_mlb(leading_mu, j_extra_btagM)}),
            ak.zip({'tecr': get_mlb(leading_e, j_iso_btagM), 'tmcr': get_mlb(leading_mu, j_iso_btagM)})
        )

        ###
        #Calculating weights
        ###

        # The inputs to the event weights are computed here, in simulation. The weights themselves are all
        # added in one place, in the loop over the regions below.

        # No event weight is computed in 'btag' mode: the efficiency maps are filled unweighted (BTV)
        if not isData and self._mode == 'analysis':
            
            gen = events.GenPart

            # No top-pT reweighting of ttbar: for searches with ttbar as a background the TOP PAG asks
            # to compare data and simulation in a ttbar-enriched control region first, and not to apply
            # its reweighting functions by default (https://twiki.cern.ch/twiki/bin/view/CMS/TopPtReweighting,
            # case 3.1). ttbar is constrained from data through the control regions and transfer factors.
                
            gen['isW'] = (abs(gen.pdgId)==24)&gen.hasFlags(['fromHardProcess', 'isLastCopy'])
            gen['isZ'] = (abs(gen.pdgId)==23)&gen.hasFlags(['fromHardProcess', 'isLastCopy'])
            
            genWs = gen[gen.isW] 
            genZs = gen[gen.isZ]
            genDYs = gen[gen.isZ&(gen.mass>30)]
            
            # NLO electroweak correction for V+jets samples generated at NLO in QCD, as a function of the
            # generator-level boson pT, with its up/down variation as uncertainty (one nuisance per process).
            # Events without a generator-level boson are left uncorrected.
            nlo_ewk      = np.ones(len(events), dtype='float')
            nlo_ewk_up   = np.ones(len(events), dtype='float')
            nlo_ewk_down = np.ones(len(events), dtype='float')
            if 'WtoLNu' in dataset:
                has_boson    = ak.to_numpy(ak.num(genWs, axis=1) > 0)
                boson_pt     = ak.firsts(genWs).pt
                nlo_ewk      = np.where(has_boson, get_nlo_ewk_weight('w', boson_pt), 1.)
                nlo_ewk_up   = np.where(has_boson, get_nlo_ewk_weight('w', boson_pt, 'up'), 1.)
                nlo_ewk_down = np.where(has_boson, get_nlo_ewk_weight('w', boson_pt, 'down'), 1.)
            elif 'DYto2L' in dataset:
                has_boson    = ak.to_numpy(ak.num(genDYs, axis=1) > 0)
                boson_pt     = ak.firsts(genDYs).pt
                nlo_ewk      = np.where(has_boson, get_nlo_ewk_weight('dy', boson_pt), 1.)
                nlo_ewk_up   = np.where(has_boson, get_nlo_ewk_weight('dy', boson_pt, 'up'), 1.)
                nlo_ewk_down = np.where(has_boson, get_nlo_ewk_weight('dy', boson_pt, 'down'), 1.)
            elif 'Zto2Nu' in dataset:
                has_boson    = ak.to_numpy(ak.num(genZs, axis=1) > 0)
                boson_pt     = ak.firsts(genZs).pt
                nlo_ewk      = np.where(has_boson, get_nlo_ewk_weight('z', boson_pt), 1.)
                nlo_ewk_up   = np.where(has_boson, get_nlo_ewk_weight('z', boson_pt, 'up'), 1.)
                nlo_ewk_down = np.where(has_boson, get_nlo_ewk_weight('z', boson_pt, 'down'), 1.)

            ###
            # Calculate PU weight and systematic variations
            ###

            pu = get_pu_weight(self._year, events.Pileup.nTrueInt)

            ###
            # Trigger efficiency weight
            ###
           
            # Lepton weights are 1 for events without the lepton of the region (they do not pass its selection)
            trig = {
                'sr':   get_met_trig_weight(self._year, met.pt),
                'tmcr': ak.fill_none(get_met_trig_weight(self._year, u['tmcr'].r), 1.),
                'tecr': ak.fill_none(get_ele_trig_weight(self._year, leading_e.eta+leading_e.deltaEtaSC, leading_e.pt), 1.),
            }

            ### 
            # Calculating electron and muon ID weights
            ###

            ids ={
                'sr':  np.ones(len(events), dtype='float'),
                'tmcr': ak.fill_none(leading_mu.id_sf, 1.),
                'tecr': ak.fill_none(leading_e.id_sf, 1.),
            }
           
            ###
            # Reconstruction weights for electrons
            ###
                                                  
            reco = {
                'sr': np.ones(len(events), dtype='float'),
                'tmcr': np.ones(len(events), dtype='float'),
                'tecr': ak.fill_none(leading_e.reco_sf, 1.),
            }

            ###
            # Isolation weights for muons
            ###

            isolation = {
                'sr': np.ones(len(events), dtype='float'),
                'tmcr': ak.fill_none(leading_mu.iso_sf, 1.),
                'tecr': np.ones(len(events), dtype='float'),
            }

            ###
            # AK4 b-tagging weights
            ###

            # Event weight from the BTV scale factors and the simulated efficiencies, for all the jets whose
            # b-tag decision is used: all clean jets in the resolved category, the jets away from the
            # top-taggable AK8 jet in the boosted one. b/c and light-flavour scale factors are varied separately.
            # The efficiency map is the one of the group of the dataset (see self._btag_groups).
            # The signal has no group: it is not used to make a map, and it takes the one of the top quark processes.
            if 'wprimedm' in dataset:
                btag_group = 'Top'
            else:
                btag_group = [group for group, names in self._btag_groups.items() if any(_name in dataset for _name in names)][0]
            btag = self._corrections['get_btag_weight']('upartak4', self._year, 'medium', self._btagmaps[btag_group])

            btagSF = ak.to_numpy(ak.where(
                fj_ntoptaggable==0,
                btag.compute_btag_event_weight_multi_wp(j_clean, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'central', 'central'),
                btag.compute_btag_event_weight_multi_wp(j_iso, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'central', 'central')
            ))

            # One data-taking period: simple up/down variations, one nuisance for b/c jets and one for light jets (BTV).
            btagSFbcUp = ak.to_numpy(ak.where(
                fj_ntoptaggable==0,
                btag.compute_btag_event_weight_multi_wp(j_clean, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'up', 'central'),
                btag.compute_btag_event_weight_multi_wp(j_iso, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'up', 'central')
            ))
            btagSFbcDown = ak.to_numpy(ak.where(
                fj_ntoptaggable==0,
                btag.compute_btag_event_weight_multi_wp(j_clean, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'down', 'central'),
                btag.compute_btag_event_weight_multi_wp(j_iso, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'down', 'central')
            ))
            btagSFlightUp = ak.to_numpy(ak.where(
                fj_ntoptaggable==0,
                btag.compute_btag_event_weight_multi_wp(j_clean, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'central', 'up'),
                btag.compute_btag_event_weight_multi_wp(j_iso, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'central', 'up')
            ))
            btagSFlightDown = ak.to_numpy(ak.where(
                fj_ntoptaggable==0,
                btag.compute_btag_event_weight_multi_wp(j_clean, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'central', 'down'),
                btag.compute_btag_event_weight_multi_wp(j_iso, btag.algo, btag.sf, btag.eff(btag_group), [btag.wp], 'central', 'down')
            ))

            # To combine several data-taking periods, BTV asks to split each variation into a part shared
            # between periods and a part separate for each: the same lines, with 'up_correlated',
            # 'down_correlated', 'up_uncorrelated' and 'down_uncorrelated' in place of 'up' and 'down'.


            

        
        ###
        # Selections
        ###

        # Luminosity sections, MET filters and "at least one trigger" are applied in preprocess. Here, the
        # trigger of each region: the pTmiss ones in the signal and muon regions, the electron ones in the
        # electron region.
        met_triggers = np.zeros(len(events), dtype='bool')
        for path in self._met_triggers[self._year]:
            if not hasattr(events.HLT, path): continue
            met_triggers = met_triggers | ak.to_numpy(events.HLT[path])
        selection.add('met_triggers', met_triggers)

        singleelectron_triggers = np.zeros(len(events), dtype='bool')
        for path in self._singleelectron_triggers[self._year]:
            if not hasattr(events.HLT, path): continue
            singleelectron_triggers = singleelectron_triggers | ak.to_numpy(events.HLT[path])
        selection.add('singleelectron_triggers', singleelectron_triggers)

        selection.add('iszeroL', (e_nloose==0)&(mu_nloose==0)&(tau_nloose==0)&(pho_nloose==0))
        selection.add('isoneM', (e_nloose==0)&(mu_ntight==1)&(mu_nloose==1)&(tau_nloose==0)&(pho_nloose==0))
        selection.add('isoneE', (e_ntight==1)&(e_nloose==1)&(mu_nloose==0)&(tau_nloose==0)&(pho_nloose==0))
        #selection.add('leading_e_pt',(leading_e.pt>40))
        # Exactly one extra b jet (b-tagged AK4 jet that does not overlap with the AK8 jet)
        selection.add('extrab', (j_iso_nbtagM==1))
        selection.add('fatjet', (fj_nclean>0))
        selection.add('toptagged', (fj_ntoptagged==1))
        # Resolved category: at least four clean AK4 jets, of which exactly two are b-tagged,
        # and the mass windows of the W boson and top quark candidates
        selection.add('fourjets', (j_nclean>=4))
        selection.add('twobjets', (j_nbtagM==2))
        selection.add('wmass', (wmass > 60) & (wmass < 110))
        selection.add('topmass', (topmass > 90) & (topmass < 250))
        # Jet veto map: an event selection, evaluated on jets with the final energy corrections.
        selection.add('jetvetomap', passJetVetoMap(j, events.Muon, passJetID(j, 'AK4PUPPI_Tight', self._year), self._year))
        selection.add('met100',(met.pt>100))

        # Region definitions, one dictionary per category. The index is the number of top-taggable AK8 jets
        # of the event: regions[0] is the resolved category, regions[1] the boosted one.
        # Events with two or more top-taggable AK8 jets are in neither.
        regions = [
            {
                # Resolved
                'sr': ['topmass','wmass','fourjets','twobjets','iszeroL','jetvetomap','met_triggers'],
                'tmcr': ['topmass','wmass','fourjets','twobjets','isoneM','jetvetomap','met_triggers'],
                'tecr': ['topmass','wmass','fourjets','twobjets','isoneE','jetvetomap','singleelectron_triggers','met100'],
            },
            {
                # Boosted
                'sr': ['toptagged','fatjet','iszeroL','extrab','jetvetomap','met_triggers'],
                'tmcr': ['toptagged','isoneM','fatjet','extrab','jetvetomap','met_triggers'],
                'tecr': ['toptagged','isoneE','fatjet','extrab','jetvetomap','singleelectron_triggers','met100'],
            },
        ]

        def normalize(val, cut):
            if cut is None:
                ar = ak.to_numpy(ak.fill_none(val, np.nan))
                return ar
            else:
                ar = ak.to_numpy(ak.fill_none(val[cut], np.nan))
                return ar
                
        def fill(region, systematic):
            # Each event is tested against the definition of the region for its own category: resolved
            # (regions[0]) with no top-taggable AK8 jet, boosted (regions[1]) otherwise. Events with two or
            # more top-taggable AK8 jets are not filled: the ntoptaggable axis has no overflow bin.
            cut = ak.to_numpy(ak.where(fj_ntoptaggable==0, selection.all(*regions[0][region]), selection.all(*regions[1][region])))
            sname = 'nominal' if systematic is None else systematic
            if systematic in weights.variations:
                weight = weights.weight(modifier=systematic)[cut]
            else:
                weight = weights.weight()[cut]
            output['template'].fill(
                  region=region,
                  systematic=sname,
                  recoil=normalize(u[region].r, cut),
                  mWprime=normalize(mWprime, cut),
                  ntoptaggable=normalize(fj_ntoptaggable, cut),
                  weight=weight
            )
            if systematic is None:
                variables = {
                    'mindphirecoil':          ak.min(abs(u[region].delta_phi(j_clean.T)), axis=1,mask_identity=False),
                    'minDphirecoil':          ak.min(abs(u[region].delta_phi(fj_clean.T)), axis=1,mask_identity=False),
                    'CaloMinusPfOverRecoil':  abs(calomet.pt - met.pt) / u[region].r,
                    'recoil':                 u[region].r,
                    'j1pt':                   leading_j.pt,
                    'fj1pt':                  leading_fj.pt,
                    'fj1msd':                 leading_fj.msd_corr,
                    'njets':                  j_nclean,
                    'nbtagM':                 j_nbtagM,
                    'mTb':                    mTb[region],
                    'wmass':                  wmass,
                    'topmass':                topmass,
                    'TvsQCD':                 leading_fj.TvsQCD,
                }
                if region in mT:
                    variables['mT']           = mT[region]
                    variables['mlb']          = mlb[region]
                if 'e' in region:
                    variables['l1pt']      = leading_e.pt
                    variables['l1eta']     = leading_e.eta
                if 'm' in region:
                    variables['l1pt']      = leading_mu.pt
                    variables['l1eta']     = leading_mu.eta
                # "N-1" plots: a variable the selection cuts on is shown without its own requirement,
                # and with all the others. Variables not listed here are shown with the full selection.
                nminusone = {
                    'mindphirecoil':          'mindphi_'+region,
                    'minDphirecoil':          'minDphi_'+region,
                    'CaloMinusPfOverRecoil':  'calo_'+region,
                    'njets':                  'fourjets',
                    'nbtagM':                 'twobjets',
                    'mTb':                    'ttveto_'+region,
                    'mT':                     'mT_'+region,
                    'mlb':                    'mlb_'+region,
                    'wmass':                  'wmass',
                    'topmass':                'topmass',
                    'TvsQCD':                 'toptagged',
                }
                for variable in output:
                    if variable not in variables:
                        continue
                    cut_variable = ak.to_numpy(ak.where(
                        fj_ntoptaggable==0,
                        selection.all(*[c for c in regions[0][region] if c != nminusone.get(variable)]),
                        selection.all(*[c for c in regions[1][region] if c != nminusone.get(variable)])
                    ))
                    normalized_variable = {variable: normalize(variables[variable],cut_variable)}
                    output[variable].fill(
                        region=region,
                        ntoptaggable=normalize(fj_ntoptaggable, cut_variable),
                        **normalized_variable,
                        weight=weights.weight()[cut_variable],
                    )

        def fill_btag(region):
            # Jets whose b-tag decision the analysis uses, in events passing the selection of the region
            # without the requirements that depend on b-tag decisions. Unweighted, for every working point.
            # Resolved: all clean jets. The W and top candidates and the ttbar veto are built from the b-tag decisions.
            # Boosted: jets away from the top-taggable AK8 jet.
            cut = ak.where(
                fj_ntoptaggable==0,
                selection.all(*[c for c in regions[0][region] if c not in ('twobjets', 'wmass', 'topmass', 'ttveto_'+region)]),
                selection.all(*[c for c in regions[1][region] if c not in ('extrab', 'ttveto_'+region)])
            )
            # Chosen field by field: choosing between the two whole jet collections would read every
            # field they have, also the ones not used here (e.g. the links to the matched leptons).
            jets_btag   = ak.where(fj_ntoptaggable==0, j_clean.btagUParTAK4B, j_iso.btagUParTAK4B)[cut]
            jets_flavor = ak.where(fj_ntoptaggable==0, j_clean.hadronFlavour, j_iso.hadronFlavour)[cut]
            jets_pt     = ak.where(fj_ntoptaggable==0, j_clean.pt, j_iso.pt)[cut]
            jets_abseta = ak.where(fj_ntoptaggable==0, abs(j_clean.eta), abs(j_iso.eta))[cut]
            # The number of top-taggable AK8 jets of the event, repeated for each of its jets
            ntoptaggable = ak.broadcast_arrays(fj_ntoptaggable[cut], jets_pt)[0]

            for wp, threshold in btagWPs.items():
                passbtag = (jets_btag > threshold)
                for label, mask in [('pass', passbtag), ('fail', ~passbtag)]:
                    output['btageff'].fill(
                        region=region,
                        wp=wp,
                        btag=label,
                        flavor=ak.flatten(jets_flavor[mask]),
                        pt=ak.flatten(jets_pt[mask]),
                        abseta=ak.flatten(jets_abseta[mask]),
                        ntoptaggable=ak.flatten(ntoptaggable[mask]),
                    )

        for region in regions[0]:
            if region not in selected_regions: continue

            ###
            # Adding recoil and minDPhi requirements
            ###

            selection.add('recoil_'+region, (u[region].r>250))
            selection.add('mindphi_'+region, (ak.min(abs(u[region].delta_phi(j_clean.T)), axis=1, mask_identity=False) > 0.4))
            selection.add('minDphi_'+region, (ak.min(abs(u[region].delta_phi(fj_clean.T)), axis=1, mask_identity=False) > 0.8))
            selection.add('calo_'+region, ( (abs(calomet.pt - met.pt) / u[region].r) < 0.5))
            # ttbar veto: m_T^b above the top quark mass endpoint
            selection.add('ttveto_'+region, (mTb[region] >= 175))
            for category in regions:
                category[region].insert(0, 'recoil_'+region)
                category[region].insert(3, 'mindphi_'+region)
                category[region].insert(4, 'calo_'+region)
                category[region].append('ttveto_'+region)
            # Boosted category only: recoil away from the AK8 jets
            regions[1][region].insert(4, 'minDphi_'+region)
            # Lepton control regions: transverse mass of the lepton and the missing transverse momentum
            # below 160 GeV, as expected with a single leptonic W boson decay
            if region in mT:
                selection.add('mT_'+region, (mT[region]<160))
                for category in regions:
                    category[region].append('mT_'+region)
                # Lepton control regions: m_lb below 175 GeV, to select ttbar and reject single top (tW).
                # With the lepton and the b jet from the same top quark m_lb is bounded by about 153 GeV;
                # in tW events with the lepton from the W boson produced with the top quark it is not.
                selection.add('mlb_'+region, (mlb[region]<175))
                for category in regions:
                    category[region].append('mlb_'+region)

            if self._mode == 'btag':
                # Signal regions only: the control region requirements do not change the jet kinematics
                if region.startswith('sr'):
                    fill_btag(region)
                continue

            ###
            # Event weights of the region. Every weight is added here.
            # In data nothing is added: all weights are 1.
            ###

            weights = Weights(len(events), storeIndividual=True)
            if not isData:
                if hasattr(events, "L1PreFiringWeight"):
                    weights.add('prefiring', events.L1PreFiringWeight.Nom, events.L1PreFiringWeight.Up, events.L1PreFiringWeight.Dn)
                weights.add('genw', events.genWeight)

                ###
                # Theory variations, as variations of the event weight. They do not change which events are selected:
                # one pass over the events fills the nominal template and the varied ones.
                # The sum of generator weights of each variation, which normalises its template, is in preprocess.
                # LHEScaleWeight, PSWeight and LHEPdfWeight hold, for each event, the ratio of the varied
                # generator weight to the nominal one. Samples without them are skipped.
                #
                # How the entries of each group are combined, and where the prescription comes from:
                # - Scale: muR and muF are varied by factors of 0.5 and 2, leaving out the two combinations in which
                #   they move in opposite directions (seven-point variation), and the envelope is taken.
                #   arXiv:1810.01996, Sec. 2; arXiv:2108.01089, Eq. (12) (envelope, bin by bin for histograms).
                # - Parton shower: initial- and final-state radiation are independent sources, each varied up and down.
                #   arXiv:1605.08352 (automated parton-shower variations in Pythia 8).
                # - PDF: the differences of the 100 Hessian members from the nominal are summed in quadrature.
                #   PDF4LHC15, arXiv:1510.03865, Sec. 6.2 (master formula for Hessian sets).
                # - alpha_S: half the difference of the two alpha_S members, Eq. (27) of arXiv:1510.03865, summed in
                #   quadrature with the PDF uncertainty, Eq. (28). Quadrature is exact for Hessian sets:
                #   arXiv:1004.4624, arXiv:2106.10289, Eq. (5).
                # These prescriptions apply to an observable (here, each bin of the template). The scale envelope and
                # the PDF and alpha_S sum are taken here for each event, which gives variations at least as large.
                # To be checked on the 2024 samples: that the PDF set is Hessian, and the alpha_S values of members
                # 101 and 102 (arXiv:1510.03865 uses 0.1165 and 0.1195; Eqs. (29)-(30) rescale for other values).
                ###
                if self._systematics:
                    # Renormalisation and factorisation scales: envelope of the seven-point variation.
                    # LHEScaleWeight (muR, muF): [0] (0.5, 0.5), [1] (0.5, 1), [3] (1, 0.5), [4] (1, 1), [5] (1, 2), [7] (2, 1), [8] (2, 2)
                    if hasattr(events, 'LHEScaleWeight') and ak.all(ak.num(events.LHEScaleWeight, axis=1) == 9):
                        seven_points = events.LHEScaleWeight[:, [0, 1, 3, 4, 5, 7, 8]]
                        weights.add('scale', np.ones(len(events), dtype='float'), ak.max(seven_points, axis=1), ak.min(seven_points, axis=1))

                    # Parton shower. PSWeight: [0] ISR up, [1] FSR up, [2] ISR down, [3] FSR down
                    if hasattr(events, 'PSWeight') and ak.all(ak.num(events.PSWeight, axis=1) == 4):
                        weights.add('ISR', np.ones(len(events), dtype='float'), events.PSWeight[:, 0], events.PSWeight[:, 2])
                        weights.add('FSR', np.ones(len(events), dtype='float'), events.PSWeight[:, 1], events.PSWeight[:, 3])

                    # Parton distribution functions and alpha_S, combined in quadrature for each event.
                    # LHEPdfWeight: [1]-[100] Hessian members, [101] and [102] the two alpha_S variations
                    if hasattr(events, 'LHEPdfWeight') and ak.all(ak.num(events.LHEPdfWeight, axis=1) == 103):
                        pdf_members = events.LHEPdfWeight[:, 1:101]
                        pdf_unc     = np.sqrt(ak.sum((pdf_members - 1)**2, axis=1))
                        alphas_unc  = abs(events.LHEPdfWeight[:, 102] - events.LHEPdfWeight[:, 101])/2
                        pdfas_unc   = np.sqrt(pdf_unc**2 + alphas_unc**2)
                        weights.add('pdf', np.ones(len(events), dtype='float'), 1 + pdfas_unc, 1 - pdfas_unc)

                weights.add('nlo_ewk', nlo_ewk, nlo_ewk_up, nlo_ewk_down)
                weights.add('pileup', pu)
                weights.add('trig', trig[region])
                weights.add('ids', ids[region])
                weights.add('reco', reco[region])
                weights.add('isolation', isolation[region])
                weights.add('btagSF', btagSF)
                weights.add('btagSFbc', np.ones(len(events), dtype='float'), btagSFbcUp/btagSF, btagSFbcDown/btagSF)
                weights.add('btagSFlight', np.ones(len(events), dtype='float'), btagSFlightUp/btagSF, btagSFlightDown/btagSF)
                # Split for several data-taking periods (see the b-tagging weights above):
                #weights.add('btagSFbc_correlated', np.ones(len(events), dtype='float'), btagSFbc_correlatedUp/btagSF, btagSFbc_correlatedDown/btagSF)
                #weights.add('btagSFbc_uncorrelated', np.ones(len(events), dtype='float'), btagSFbc_uncorrelatedUp/btagSF, btagSFbc_uncorrelatedDown/btagSF)
                #weights.add('btagSFlight_correlated', np.ones(len(events), dtype='float'), btagSFlight_correlatedUp/btagSF, btagSFlight_correlatedDown/btagSF)
                #weights.add('btagSFlight_uncorrelated', np.ones(len(events), dtype='float'), btagSFlight_uncorrelatedUp/btagSF, btagSFlight_uncorrelatedDown/btagSF)

            if shift_name is None:
                systematics = [None] + list(weights.variations)
            else:
                systematics = [shift_name]

            for systematic in systematics:
                if isData and systematic is not None:
                    continue
                fill(region, systematic)

        if self._mode == 'btag':
            # Jet counts: no normalisation to cross section and luminosity
            return output

        scale = 1
        if self._xsec[dataset]!= -1: 
            scale = self._lumi*self._xsec[dataset]

        for key in output:
            if key == 'sumw':
                continue
            output[key] *= scale
                
        return output

    def postprocess(self, accumulator):

        ###
        # 'btag' mode: called once, on the jet counts of all the events of the dataset added together.
        # The counts are turned into the b-tagging efficiency maps, one for each category: the fraction of
        # jets passing each working point, by hadron flavour, |eta| and pT, in the events with 0 (resolved)
        # and 1 (boosted) top-taggable AK8 jets. An efficiency is a ratio, so it cannot be computed for each
        # chunk of events and added: it has to be computed here, from the total counts.
        # Format of the BTV example (see BTagCorrector in corrections.py): inputs working point (L, M, ...),
        # hadron flavour (0, 4, 5), |eta| and pT. Empty bins get efficiency 0. The signal regions are added together.
        # The output keeps the jet counts too ('btageff'): the 'analysis' processor builds from them the maps of
        # the groups of datasets (see __init__), since efficiencies of different datasets cannot be added.
        ###

        if self._mode == 'btag':
            wp_names = {'loose': 'L', 'medium': 'M', 'tight': 'T', 'xtight': 'XT', 'xxtight': 'XXT'}
            accumulator['maps'] = {}
            for category, ntoptaggable in [('resolved', 0), ('boosted', 1)]:
                btageff = accumulator['btageff'][{'region': sum, 'ntoptaggable': hist.loc(ntoptaggable)}]
                pt_edges = [float(x) for x in btageff.axes['pt'].edges]
                abseta_edges = [float(x) for x in btageff.axes['abseta'].edges]
                wp_content = []
                for wp in btageff.axes['wp']:
                    flav_content = []
                    for flav in [0, 4, 5]:
                        passed = btageff[{'wp': wp, 'btag': 'pass', 'flavor': hist.loc(flav)}].values()
                        total = btageff[{'wp': wp, 'btag': sum, 'flavor': hist.loc(flav)}].values()
                        eff = np.where(total > 0, passed/np.maximum(total, 1e-12), 0.)   # axes: pt, abseta
                        abseta_content = [
                            {"nodetype": "binning", "input": "pt", "edges": pt_edges, "flow": "clamp",
                             "content": [float(eff[ipt, ieta]) for ipt in range(len(pt_edges)-1)]}
                            for ieta in range(len(abseta_edges)-1)
                        ]
                        flav_content.append({"key": flav, "value": {
                            "nodetype": "binning", "input": "abseta", "edges": abseta_edges, "flow": "clamp",
                            "content": abseta_content}})
                    wp_content.append({"key": wp_names[wp], "value": {"nodetype": "category", "input": "flav", "content": flav_content}})
                accumulator['maps'][category] = [{
                    "version": 1,
                    "name": category,
                    "inputs": [
                        {"name": "wp", "type": "string"},
                        {"name": "flav", "type": "int"},
                        {"name": "abseta", "type": "real"},
                        {"name": "pt", "type": "real"},
                    ],
                    "output": {"name": "efficiency", "type": "real"},
                    "data": {"nodetype": "category", "input": "wp", "content": wp_content},
                }]

        return accumulator

if __name__ == '__main__':
    parser = OptionParser()
    parser.add_option('-y', '--year', help='year', dest='year')
    parser.add_option('-m', '--metadata', help='metadata', dest='metadata')
    parser.add_option('-n', '--name', help='name', dest='name')
    parser.add_option('-o', '--mode', help="'analysis' (default) or 'btag' (b-tagging efficiency maps, to be run first)", dest='mode', default='analysis')
    (options, args) = parser.parse_args()


    with gzip.open('metadata/'+options.metadata+'.json.gz') as fin:
        samplefiles = json.load(fin)
        xsec = {k: v['xs'] for k,v in samplefiles.items()}

    corrections = load('data/corrections.coffea')
    ids         = load('data/ids.coffea')
    common      = load('data/common.coffea')
    name        = 'monowprime'+options.name
    if options.mode == 'btag': name = 'btag_'+name

    processor_instance=AnalysisProcessor(year=options.year,
                                         xsec=xsec,
                                         corrections=corrections,
                                         ids=ids,
                                         common=common,
                                         mode=options.mode,
                                         name=options.name)

    save(processor_instance, 'data/'+name+'.processor')
