# Files in this folder

| File | Source |
|---|---|
| `Cert_Collisions2024_378981_386951_Golden.json` | CMS DQM certification area, downloaded with `macros/get_golden_json.sh` |
| `electron_trigger_sf_2024.json` | Run 3 mono-jet analysis (AN-2023/206), `gitlab.cern.ch/shjeon/hinvisible`, commit `1545092c` (2026-10-28), `data/corrections/trigger/Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15/latest/electron_trigger_sf.json` |
| `METNoMu_trigger_sf_2024.json` | Same repository, commit and folder, `METNoMu_trigger_sf.json` |
| `nlo_kfactor_13p6.json` | Run 3 mono-jet analysis framework, `gitlab.cern.ch/shjeon/pyRAT`, file last changed in commit `20c24d42` (2026-03-27), `corrections/theory/nlo_kfactor/13p6/latest/nlo_kfactor.json` |

The two trigger files are correctionlib JSONs with three corrections each
(`data_efficiency`, `mc_efficiency`, `sf`) and `central`/`up`/`down` variations.
The numerical content is identical to the source files (checked by SHA-256 on transfer).

- Electron trigger: Ele32_WPTight_Gsf OR Ele115_CaloIdVT_GsfTrkIdT OR Photon200,
  as a function of electron pT (40-1000 GeV) and eta. The barrel-endcap gap is set to 1.
- MET trigger: PFMETNoMu120_PFMHTNoMu120_IDTight (with and without PFHT60),
  as a function of the missing transverse momentum computed without muons (160-600 GeV).

The derivation is described in the trigger sections of AN-2023/206.

`nlo_kfactor_13p6.json` holds the higher-order corrections for V+jets as a function of the
generator-level boson pT (150-1250 GeV), with `central`/`up`/`down` variations:
`nlo_kfactor_ewk_ptv_{w,z,g}jets` are the NLO electroweak corrections for samples generated
at NLO in QCD; `nlo_kfactor_qcd_ptv_{w,z,g}jets` are NLO QCD corrections for samples generated
at LO. See the "Higher-order reweighting for V+jets" section of AN-2023/206.
