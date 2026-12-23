#!/usr/bin/env python
'''@package docstring
List of processes and properties for the 2024 (13.6 TeV) analysis.

Each entry is  'primary dataset name': (short name, 'Data' or 'MC', cross section in pb).

MC names and cross sections are taken from the Run 3 mono-jet analysis note
(CMS AN-2023/206, NPS-25-008), which uses the Summer22/Summer23 campaigns.
The names below are written as they appear in that note.

TO BE CHECKED against DAS for RunIII2024Summer24NanoAODv15: the Summer24
campaign uses "Bin-" and "Par-" tags in dataset names (for example
"..._Bin-PTG-25_Par-BiasedPTG_..."), and the pT-binned V+jets entries of the
note are abbreviated. Exact primary dataset names must replace these keys
before macros/list.py can find the files.
'''

processes =    {

    # data (2024: JetMET0/JetMET1, EGamma0/EGamma1)
    # The muon control regions use JetMET: the pTmiss triggers are computed without muons.
    'JetMET':('JetMET','Data',1),
    'EGamma':('EGamma','Data',1),

    # Z->nunu, NLO, binned in pT(nunu)
    'Zto2Nu-2Jets_PTNuNu-100_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_PTNuNu-100', 'MC', 209.0),
    'Zto2Nu-2Jets_PTNuNu-200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_PTNuNu-200', 'MC', 21.65),
    'Zto2Nu-2Jets_PTNuNu-400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_PTNuNu-400', 'MC', 1.204),
    'Zto2Nu-2Jets_PTNuNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_PTNuNu-600', 'MC', 0.1627),

    # Z->ll, NLO, binned in pT(ll)
    'DYto2L-2Jets_MLL-50_PTLL-100_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_MLL-50_PTLL-100', 'MC', 110.3),
    'DYto2L-2Jets_MLL-50_PTLL-200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_MLL-50_PTLL-200', 'MC', 11.44),
    'DYto2L-2Jets_MLL-50_PTLL-400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_MLL-50_PTLL-400', 'MC', 0.6531),
    'DYto2L-2Jets_MLL-50_PTLL-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_MLL-50_PTLL-600', 'MC', 0.08875),

    # W->lnu, NLO, binned in pT(lnu)
    'WtoLNu-2Jets_PTLNu-100_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_PTLNu-100', 'MC', 892.4),
    'WtoLNu-2Jets_PTLNu-200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_PTLNu-200', 'MC', 88.30),
    'WtoLNu-2Jets_PTLNu-400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_PTLNu-400', 'MC', 4.907),
    'WtoLNu-2Jets_PTLNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_PTLNu-600', 'MC', 0.6713),

    # ttbar, NLO; total normalised to NNLO+NNLL in the note
    'TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8' :('TTto2L2Nu', 'MC', 96.98),
    'TTto4Q_TuneCP5_13p6TeV_powheg-pythia8'    :('TTto4Q', 'MC', 422.1),
    'TTtoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8' :('TTtoLNu2Q', 'MC', 404.5),

    # single top, t-channel, NLO
    'TQbarto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8'  :('TQbarto2Q-t-channel', 'MC', 87.10),
    'TbarQto2Q-t-channel_TuneCP5_13p6TeV_powheg-pythia8'  :('TbarQto2Q-t-channel', 'MC', 52.64),
    'TQbartoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8' :('TQbartoLNu-t-channel', 'MC', 42.90),
    'TbarQtoLNu-t-channel_TuneCP5_13p6TeV_powheg-pythia8' :('TbarQtoLNu-t-channel', 'MC', 25.92),

    # single top, tW, NLO. Listed but commented out in the note.
    'TbarWplusto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8' :('TbarWplusto2L2Nu', 'MC', 3.926),
    'TbarWplustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8' :('TbarWplustoLNu2Q', 'MC', 15.94),
    'TbarWplusto4Q_TuneCP5_13p6TeV_powheg-pythia8'    :('TbarWplusto4Q', 'MC', 16.18),
    'TWminusto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8'   :('TWminusto2L2Nu', 'MC', 3.919),
    'TWminustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8'   :('TWminustoLNu2Q', 'MC', 15.91),
    'TWminusto4Q_TuneCP5_13p6TeV_powheg-pythia8'      :('TWminusto4Q', 'MC', 16.16),

    # dibosons, LO. The note applies NNLO/LO k-factors of 1.77 (WW), 1.87 (WZ), 1.72 (ZZ),
    # which are NOT included in the values below.
    'WW_TuneCP5_13p6TeV_pythia8' :('WW', 'MC', 80.50),
    'WZ_TuneCP5_13p6TeV_pythia8' :('WZ', 'MC', 29.10),
    'ZZ_TuneCP5_13p6TeV_pythia8' :('ZZ', 'MC', 13.01),

    # QCD multijet, LO, binned in HT
    'QCD-4Jets_HT-40to70_TuneCP5_13p6TeV_madgraphMLM-pythia8'     :('QCD-4Jets_HT-40to70', 'MC', 3.131e+08),
    'QCD-4Jets_HT-70to100_TuneCP5_13p6TeV_madgraphMLM-pythia8'    :('QCD-4Jets_HT-70to100', 'MC', 5.839e+07),
    'QCD-4Jets_HT-100to200_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_HT-100to200', 'MC', 2.524e+07),
    'QCD-4Jets_HT-200to400_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_HT-200to400', 'MC', 1.956e+06),
    'QCD-4Jets_HT-400to600_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_HT-400to600', 'MC', 9.633e+04),
    'QCD-4Jets_HT-600to800_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_HT-600to800', 'MC', 1.348e+04),
    'QCD-4Jets_HT-800to1000_TuneCP5_13p6TeV_madgraphMLM-pythia8'  :('QCD-4Jets_HT-800to1000', 'MC', 3.037e+03),
    'QCD-4Jets_HT-1000to1200_TuneCP5_13p6TeV_madgraphMLM-pythia8' :('QCD-4Jets_HT-1000to1200', 'MC', 8.825e+02),
    'QCD-4Jets_HT-1200to1500_TuneCP5_13p6TeV_madgraphMLM-pythia8' :('QCD-4Jets_HT-1200to1500', 'MC', 3.820e+02),
    'QCD-4Jets_HT-1500to2000_TuneCP5_13p6TeV_madgraphMLM-pythia8' :('QCD-4Jets_HT-1500to2000', 'MC', 1.246e+02),
    'QCD-4Jets_HT-2000_TuneCP5_13p6TeV_madgraphMLM-pythia8'       :('QCD-4Jets_HT-2000', 'MC', 2.623e+01),

    # Signal: mono-W' samples to be added.

}
