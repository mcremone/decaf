#!/usr/bin/env python
'''@package docstring
List of processes and properties for the 2024 (13.6 TeV) analysis.

Each entry is  'primary dataset name': (short name, 'Data' or 'MC', cross section in pb).

MC names are the ones of the RunIII2024Summer24NanoAODv15 campaign, checked against the dataset
catalogue (DBS) on 2026-12-24. Names and cross sections follow the 2024 sample list of the
Run 3 mono-jet analysis framework (gitlab.cern.ch/shjeon/pyRAT, samples/RunIII2024Summer24 and
samples/cross_sections); see data/jsons/README.md for the files and versions.
Where that framework stores a cross section and a branching fraction, the value below is their product.
'''

processes =    {

    # data (2024: JetMET0/JetMET1, EGamma0/EGamma1)
    # The muon control regions use JetMET: the pTmiss triggers are computed without muons.
    'JetMET':('JetMET','Data',1),
    'EGamma':('EGamma','Data',1),

    # Z->nunu, NLO, binned in pT(nunu)
    'Zto2Nu-2Jets_Bin-PTNuNu-100_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_Bin-PTNuNu-100', 'MC', 203.7),
    'Zto2Nu-2Jets_Bin-PTNuNu-200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_Bin-PTNuNu-200', 'MC', 20.82),
    'Zto2Nu-2Jets_Bin-PTNuNu-400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_Bin-PTNuNu-400', 'MC', 1.152),
    'Zto2Nu-2Jets_Bin-PTNuNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('Zto2Nu-2Jets_Bin-PTNuNu-600', 'MC', 0.157),

    # Z->ll, NLO, binned in pT(ll)
    'DYto2L-2Jets_Bin-MLL-50-PTLL-100_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_Bin-MLL-50-PTLL-100', 'MC', 108.2),
    'DYto2L-2Jets_Bin-MLL-50-PTLL-200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_Bin-MLL-50-PTLL-200', 'MC', 11.21),
    'DYto2L-2Jets_Bin-MLL-50-PTLL-400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_Bin-MLL-50-PTLL-400', 'MC', 0.6303),
    'DYto2L-2Jets_Bin-MLL-50-PTLL-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('DYto2L-2Jets_Bin-MLL-50-PTLL-600', 'MC', 0.08699),

    # W->lnu, NLO, binned in pT(lnu)
    'WtoLNu-2Jets_Bin-PTLNu-100_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_Bin-PTLNu-100', 'MC', 872.6),
    'WtoLNu-2Jets_Bin-PTLNu-200_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_Bin-PTLNu-200', 'MC', 85.6),
    'WtoLNu-2Jets_Bin-PTLNu-400_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_Bin-PTLNu-400', 'MC', 4.753),
    'WtoLNu-2Jets_Bin-PTLNu-600_TuneCP5_13p6TeV_amcatnloFXFX-pythia8' :('WtoLNu-2Jets_Bin-PTLNu-600', 'MC', 0.6554),

    # ttbar. 923.6 pb, times the branching fractions 0.105 (2L2Nu), 0.457 (4Q), 0.438 (LNu2Q).
    'TTto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8' :('TTto2L2Nu', 'MC', 96.98),
    'TTto4Q_TuneCP5_13p6TeV_powheg-pythia8'    :('TTto4Q', 'MC', 422.1),
    'TTtoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8' :('TTtoLNu2Q', 'MC', 404.5),

    # single top, t-channel, four-flavour scheme. 145.0 pb (top) and 87.2 pb (antitop), times the
    # branching fractions 0.67 (hadronic) and 0.33 (leptonic).
    'TBbarQto2Q-t-channel-4FS_TuneCP5_13p6TeV_powheg-madspin-pythia8'  :('TBbarQto2Q-t-channel-4FS', 'MC', 97.15),
    'TbarBQto2Q-t-channel-4FS_TuneCP5_13p6TeV_powheg-madspin-pythia8'  :('TbarBQto2Q-t-channel-4FS', 'MC', 58.42),
    'TBbarQtoLNu-t-channel-4FS_TuneCP5_13p6TeV_powheg-madspin-pythia8' :('TBbarQtoLNu-t-channel-4FS', 'MC', 47.85),
    'TbarBQtoLNu-t-channel-4FS_TuneCP5_13p6TeV_powheg-madspin-pythia8' :('TbarBQtoLNu-t-channel-4FS', 'MC', 28.78),

    # single top, s-channel. 7.244 pb (top) and 4.534 pb (antitop), NNLO, from the same LHC top working
    # group page as the t-channel and tW values (LHCPhysics/SingleTopNNLORef), times the branching
    # fractions 0.67 (hadronic) and 0.33 (leptonic).
    'TBbarto2Q-s-channel_TuneCP5_13p6TeV_powheg-pythia8'  :('TBbarto2Q-s-channel', 'MC', 4.853),
    'TbarBto2Q-s-channel_TuneCP5_13p6TeV_powheg-pythia8'  :('TbarBto2Q-s-channel', 'MC', 3.038),
    'TBbartoLNu-s-channel_TuneCP5_13p6TeV_powheg-pythia8' :('TBbartoLNu-s-channel', 'MC', 2.391),
    'TbarBtoLNu-s-channel_TuneCP5_13p6TeV_powheg-pythia8' :('TbarBtoLNu-s-channel', 'MC', 1.496),

    # single top, tW. 87.9 pb for top plus antitop, times the branching fractions per charge:
    # 0.05445 (2L2Nu), 0.2211 (LNu2Q), 0.2211 (4Q).
    'TbarWplusto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8' :('TbarWplusto2L2Nu', 'MC', 4.786),
    'TbarWplustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8' :('TbarWplustoLNu2Q', 'MC', 19.43),
    'TbarWplusto4Q_TuneCP5_13p6TeV_powheg-pythia8'    :('TbarWplusto4Q', 'MC', 19.43),
    'TWminusto2L2Nu_TuneCP5_13p6TeV_powheg-pythia8'   :('TWminusto2L2Nu', 'MC', 4.786),
    'TWminustoLNu2Q_TuneCP5_13p6TeV_powheg-pythia8'   :('TWminustoLNu2Q', 'MC', 19.43),
    'TWminusto4Q_TuneCP5_13p6TeV_powheg-pythia8'      :('TWminusto4Q', 'MC', 19.43),

    # dibosons, LO. The note applies NNLO/LO k-factors of 1.77 (WW), 1.87 (WZ), 1.72 (ZZ),
    # which are NOT included in the values below.
    'WW_TuneCP5_13p6TeV_pythia8' :('WW', 'MC', 80.50),
    'WZ_TuneCP5_13p6TeV_pythia8' :('WZ', 'MC', 29.10),
    'ZZ_TuneCP5_13p6TeV_pythia8' :('ZZ', 'MC', 13.01),

    # QCD multijet, LO, binned in HT
    'QCD-4Jets_Bin-HT-40to70_TuneCP5_13p6TeV_madgraphMLM-pythia8'     :('QCD-4Jets_Bin-HT-40to70', 'MC', 3.131e+08),
    'QCD-4Jets_Bin-HT-70to100_TuneCP5_13p6TeV_madgraphMLM-pythia8'    :('QCD-4Jets_Bin-HT-70to100', 'MC', 5.839e+07),
    'QCD-4Jets_Bin-HT-100to200_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_Bin-HT-100to200', 'MC', 2.524e+07),
    'QCD-4Jets_Bin-HT-200to400_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_Bin-HT-200to400', 'MC', 1.956e+06),
    'QCD-4Jets_Bin-HT-400to600_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_Bin-HT-400to600', 'MC', 9.633e+04),
    'QCD-4Jets_Bin-HT-600to800_TuneCP5_13p6TeV_madgraphMLM-pythia8'   :('QCD-4Jets_Bin-HT-600to800', 'MC', 1.348e+04),
    'QCD-4Jets_Bin-HT-800to1000_TuneCP5_13p6TeV_madgraphMLM-pythia8'  :('QCD-4Jets_Bin-HT-800to1000', 'MC', 3.037e+03),
    'QCD-4Jets_Bin-HT-1000to1200_TuneCP5_13p6TeV_madgraphMLM-pythia8' :('QCD-4Jets_Bin-HT-1000to1200', 'MC', 8.825e+02),
    'QCD-4Jets_Bin-HT-1200to1500_TuneCP5_13p6TeV_madgraphMLM-pythia8' :('QCD-4Jets_Bin-HT-1200to1500', 'MC', 3.820e+02),
    'QCD-4Jets_Bin-HT-1500to2000_TuneCP5_13p6TeV_madgraphMLM-pythia8' :('QCD-4Jets_Bin-HT-1500to2000', 'MC', 1.246e+02),
    'QCD-4Jets_Bin-HT-2000_TuneCP5_13p6TeV_madgraphMLM-pythia8'       :('QCD-4Jets_Bin-HT-2000', 'MC', 2.623e+01),

    # Signal: mono-W' (W' -> t b produced with a dark Higgs boson that leaves the detector unseen), private production.
    # One sample per mass point: wprimedm_MWp<W' mass in GeV>_MHd<dark Higgs mass in GeV>_.
    # The underscore at the end is there on purpose: datasets are selected by strings contained in their names
    # (list.py, run.py, the processor), and without it MHd10 would also select MHd100.
    # Cross sections: leading order, model LRSM-glgr-ver3 with its default couplings (g_R = 0.36), both W' charges,
    # 13.6 TeV, with the generator requirement pT(dark Higgs) > 200 GeV.
    # Each value is the one MadGraph prints when the gridpack of the point is made, times 2.08 GeV over the total
    # width of the W'. The cards fix the W' width at 2.08 GeV for every mass, and MadGraph normalises the decay
    # W' -> t b to the width in the card; the factor puts the total width computed by MadGraph in its place
    # (two-body decays; from 1.38 GeV at 200 GeV to 32.6 GeV at 3 TeV, the same for the three dark Higgs masses).
    # The points (200, 10), (200, 100) and (300, 10) were generated again with the s-channel W' only, as in the paper
    # (p p > w2 > w2 h02): with all diagrams, 76%, 76% and 8% of their cross section is not s-channel W'.
    # Their values are the ones of the s-channel gridpacks. At the other 35 points the two agree within 1%.
    'wprimedm_MWp200_MHd10_'    :('wprimedm_MWp200_MHd10',    'MC', 0.0005986),
    'wprimedm_MWp200_MHd100_'   :('wprimedm_MWp200_MHd100',   'MC', 0.0004586),
    'wprimedm_MWp300_MHd10_'    :('wprimedm_MWp300_MHd10',    'MC', 0.002478),
    'wprimedm_MWp300_MHd100_'   :('wprimedm_MWp300_MHd100',   'MC', 0.001933),
    'wprimedm_MWp300_MHd250_'   :('wprimedm_MWp300_MHd250',   'MC', 0.0007646),
    'wprimedm_MWp400_MHd10_'    :('wprimedm_MWp400_MHd10',    'MC', 0.002547),
    'wprimedm_MWp400_MHd100_'   :('wprimedm_MWp400_MHd100',   'MC', 0.002022),
    'wprimedm_MWp400_MHd250_'   :('wprimedm_MWp400_MHd250',   'MC', 0.0008433),
    'wprimedm_MWp500_MHd10_'    :('wprimedm_MWp500_MHd10',    'MC', 0.002135),
    'wprimedm_MWp500_MHd100_'   :('wprimedm_MWp500_MHd100',   'MC', 0.001727),
    'wprimedm_MWp500_MHd250_'   :('wprimedm_MWp500_MHd250',   'MC', 0.0007553),
    'wprimedm_MWp600_MHd10_'    :('wprimedm_MWp600_MHd10',    'MC', 0.001716),
    'wprimedm_MWp600_MHd100_'   :('wprimedm_MWp600_MHd100',   'MC', 0.001396),
    'wprimedm_MWp600_MHd250_'   :('wprimedm_MWp600_MHd250',   'MC', 0.000637),
    'wprimedm_MWp700_MHd10_'    :('wprimedm_MWp700_MHd10',    'MC', 0.001335),
    'wprimedm_MWp700_MHd100_'   :('wprimedm_MWp700_MHd100',   'MC', 0.001097),
    'wprimedm_MWp700_MHd250_'   :('wprimedm_MWp700_MHd250',   'MC', 0.0005186),
    'wprimedm_MWp800_MHd10_'    :('wprimedm_MWp800_MHd10',    'MC', 0.001038),
    'wprimedm_MWp800_MHd100_'   :('wprimedm_MWp800_MHd100',   'MC', 0.0008584),
    'wprimedm_MWp800_MHd250_'   :('wprimedm_MWp800_MHd250',   'MC', 0.0004187),
    'wprimedm_MWp900_MHd10_'    :('wprimedm_MWp900_MHd10',    'MC', 0.0008056),
    'wprimedm_MWp900_MHd100_'   :('wprimedm_MWp900_MHd100',   'MC', 0.0006693),
    'wprimedm_MWp900_MHd250_'   :('wprimedm_MWp900_MHd250',   'MC', 0.0003334),
    'wprimedm_MWp1000_MHd10_'   :('wprimedm_MWp1000_MHd10',   'MC', 0.0006242),
    'wprimedm_MWp1000_MHd100_'  :('wprimedm_MWp1000_MHd100',  'MC', 0.0005242),
    'wprimedm_MWp1000_MHd250_'  :('wprimedm_MWp1000_MHd250',  'MC', 0.0002672),
    'wprimedm_MWp1500_MHd10_'   :('wprimedm_MWp1500_MHd10',   'MC', 0.0001871),
    'wprimedm_MWp1500_MHd100_'  :('wprimedm_MWp1500_MHd100',  'MC', 0.0001601),
    'wprimedm_MWp1500_MHd250_'  :('wprimedm_MWp1500_MHd250',  'MC', 8.802e-05),
    'wprimedm_MWp2000_MHd10_'   :('wprimedm_MWp2000_MHd10',   'MC', 6.093e-05),
    'wprimedm_MWp2000_MHd100_'  :('wprimedm_MWp2000_MHd100',  'MC', 5.279e-05),
    'wprimedm_MWp2000_MHd250_'  :('wprimedm_MWp2000_MHd250',  'MC', 3.042e-05),
    'wprimedm_MWp2500_MHd10_'   :('wprimedm_MWp2500_MHd10',   'MC', 2.138e-05),
    'wprimedm_MWp2500_MHd100_'  :('wprimedm_MWp2500_MHd100',  'MC', 1.866e-05),
    'wprimedm_MWp2500_MHd250_'  :('wprimedm_MWp2500_MHd250',  'MC', 1.097e-05),
    'wprimedm_MWp3000_MHd10_'   :('wprimedm_MWp3000_MHd10',   'MC', 7.884e-06),
    'wprimedm_MWp3000_MHd100_'  :('wprimedm_MWp3000_MHd100',  'MC', 6.845e-06),
    'wprimedm_MWp3000_MHd250_'  :('wprimedm_MWp3000_MHd250',  'MC', 4.145e-06),

}
