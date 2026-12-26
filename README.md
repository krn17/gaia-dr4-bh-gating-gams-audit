# Raw-CCD, Photometric, and Multi-Archive Vetting of Gaia DR4 Black-Hole and Compact-Object Candidates

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25489461.svg)](https://doi.org/10.5281/zenodo.25489461)

Author: Karan Singh (Independent Researcher; GitHub: @krn17, X: @kagniea; karan@domainfa.com).  
Release: v1.0.0 (2026-12-21 UTC)  
Zenodo DOI: 10.5281/zenodo.25489461  
License: MIT (code and scripts) / CC-BY-4.0 (tables, figures, and manuscripts)

This deposit archives standalone verification code, four machine-readable CSV catalogs, minimalist black-and-white vector PDF/PNG figures, and two AASTeX631 Research Notes of the AAS (RNAAS) manuscripts covering an audit of ESA's Gaia DR4 black-hole table (`gaiadr4.bh_two_body_orbit`), an uncataloged Gaia DR4 involuntary gating bias, live GAMS v0.0 (`tap.gams-triage.org`), all 253,233 Gaia DR4 `AstroSpectroSB1` orbits, and 15 unclaimed GAMS-missed dark-remnant follow-up targets.

## Summary of Findings and Prior-Art Attribution

1. **Uncataloged Gaia DR4 Involuntary Faint-Star Gating Bias (`g_class >= 2` and `gates > 0`) and Bright Under-Gating (Absent from ESA DR4 Known Issues as of 2026-12-21):**
   - Across 78,982 finite AF1-AF9 CCDs (107 astrometric binaries), ungated faint CCDs with `ccd_proc_flags = 528` (`g_class >= 2`, `gates = 0`, N = 431) show zero systematic offset (median `-0.046 mas`).
   - Involuntarily gated faint 1D-window CCDs (`g_class >= 2` and `gates > 0`, N = 128 across 18 targets) show a systematic negative along-scan offset across all processing flags (`528`, `8720`, `8192`, and `0`), with 96 to 97% shifted by `> 2 mas` and a non-monotonic gate curve peaking at Gate 9 (`-13.15 mas`).
   - Exactly 49/128 (38.3%) of these shifted CCDs across 11 targets were accepted by AGIS (`used_by_agis_al = True`), inflating official AGIS transit reduced chi-squared even on `conf=1` `Gaia-BH26` (`6905816175086865792`: `102.6 -> 1.19`; cf. Mathur 2026, `10.5281/zenodo.25361956`) and `flag = 0` star `4323034086964230272` (`2.10 -> 0.96`).
   - Bright-star under-gating (`g_class = 0`, `gate >= modal_gate + 2`) similarly inflated AGIS on `951794272105247232` (`G = 6.25`: `112.1 -> 1.42 to 1.70`) and `Gaia-BHOI-104` / OS Vel (`G = 7.35`, modal gate 4: masking 40 gate 7-11 CCDs drops AGIS `33.92 -> 1.798` and restores bootstrap `L15 = 1.00`, verifying ESA's orbit despite its `1.91 arcsec` co-moving neighbor). Genuine ungated failure control `280724014566945536` remains at `rX2_tr = 5.46 to 5.67`.

2. **Gaia DR4 Black-Hole Table Audit (99 / 126 rows of `gaiadr4.bh_two_body_orbit`; 0/26 `conf=1` false alarms):**
   - **Four unclaimed `conf=2` refutations (zero Dec 2026 arXiv/Zenodo hits):** `Gaia-BHOI-065` (`2922533968571295488`: `0.0264 mag` `P/2 = 21.24 d` ellipsoidal HR 6819 stripped-giant twin), `Gaia-BHOI-108` (`5864966688135985920`: `0.1876 mag` `P/2 = 13.52 d` Roche-lobe-filling stripped giant + Be, X-ray quiet), `Gaia-BHOI-107` (`5858879379518839168`: 23.1% double-lined SB2 + composite `Teff`), and `Gaia-BHOI-098` (`5350445548988371456`: V0426 Car H-deficient upsilon Sgr supergiant).
   - **Two unclaimed `conf=2` orbital caveats:** `Gaia-BHOI-126` (`4050270953275933440`: 49.50% seasonal blind gap with 0/62 transits across periastron plus 31 DR4 neighbors `< 4.2 arcsec`) and `Gaia-BHOI-099` (`5476577876477650944`: sitting 2.50 deg from the South Ecliptic Pole at `b_ecl = -87.50 deg`, its 101.28 d orbit is `R^2 = 91.4%` collinear with an ordinary 1,668.25 d, `0.0625 Msun` brown dwarf trailing by only `dchi2 = +11.07`; missed in Mathur 2026, `10.5281/zenodo.25362189`).
   - **Independent reproduction and extension of prior Dec 2026 Zenodo notes:** Reproduces Mathur (2026, `10.5281/zenodo.25165317`, `25162517`, `25163236`), Fung (2026, `10.5281/zenodo.25455031`), and Elghamry & Baslak (2026, `10.5281/zenodo.25426960`) on `BHOI-123`, `BHOI-027`, `BHOI-075`, `BHOI-085`, and `BHOI-072`, while documenting the verbatim `arXiv:2612.04279` Section 2.3 `e > 0.98` archive leak (`10` vs `9` `conf=2` `AstroSpectroSB1` rows) and live GAMS v0.0 persistence (`7.61 Msun`) on `Gaia-BHOI-027`.

3. **Live GAMS v0.0 (`N = 965`), All-Sky `AstroSpectroSB1` (`N = 253,233`), WD+NS Blends, and 15 Follow-Up Targets:**
   - Exact `sin(i)` eccentric-MC RV falsification yields `0/303` flat-RV kills across live GAMS `Orbital` targets and 202 standalone `rvs_two_body_orbit` matches (median `K1_spec/K1_astro = 0.96`).
   - Identifies 13 non-compact live GAMS `q_nss41=True` impostors (10 non-pulsating diluted-eclipse triple EBs + 3 high-`dl` SB2s, keeping 4 cautionary flags separate), 2 live RVS-glitch kills (`BHOI-027` and `397900824164775040`), exact all-sky `BHOI-123` 3:1 twin `5952859375595362944` (`dchi2 = +432`, `M2: 1.52 -> 0.68 Msun`), and live GAMS dropping `Gaia NS1` (`6328149636482597888`) via `m1_flag_m`.
   - Optical/SED blend inspection updates `arXiv:2612.22381` and Wilson (2026, `10.5281/zenodo.25098869`) on `4480561186576873856` (`3.2 arcsec` PS1 neighbor + red SED, `dchi2 = 78.0`) and supports Mathur (2026, `10.5281/zenodo.25361323`) on `904448889095016704` (`1.41 arcsec` LSDR10 blend).
   - Lists 15 isolated GAMS-missed dark-remnant follow-up targets (led by high-latitude `4782630836409949824`, `b = -45.4 deg`, `M2 = 1.82 Msun`, `14.3x` twin-MS) with zero hits across HTTP-200 queries of 12 Dec 2026 arXiv LaTeX tarballs, Zenodo, arXiv API, CrossRef, and CfA VizieR. All unconfirmed follow-up targets remain spectroscopy-pending.


## Summary Figures

### Note 1: Gaia DR4 Black-Hole Candidates and Involuntary Faint-Star Gating Bias
![Note 1 Summary Figure](figures/Fig1_RNAAS_Note1_BHOI_and_Gating.png)

### Note 2: Live GAMS v0.0 Impostors, All-Sky Twin, and Optical Blend Vetting
![Note 2 Summary Figure](figures/Fig1_RNAAS_Note2_GAMS_and_FITS.png)

## Quick 3-Second Reproduction

```bash
pip install numpy scipy pandas astropy
python3 reproduce_all_findings.py
python3 verify_rnaas_compliance.py
```

## Release Files

- `reproduce_all_findings.py`: Standalone 10-check verifier operating directly on bundled raw ESA Gaia DR4 files (~3 s).
- `verify_rnaas_compliance.py`: Automated AAS RNAAS manuscript formatting, citation, and path-portability checker.
- `table1_bhoi_conf2_audit_29rows.csv`: All 29 `conf=2` Gaia DR4 BH rows with prior-art citations and verdicts.
- `table2_gaia_dr4_gating_bias_108targets.csv`: Raw-CCD gating-bias audit table across 107 astrometric binaries plus OS Vel.
- `table3_gams_impostors_and_allsky_kills.csv`: Deduplicated live-GAMS impostors, all-sky `AstroSpectroSB1` kills, and `Gaia NS1` drop.
- `table4_15_zero_prior_art_and_wd_refutes.csv`: 15 unclaimed GAMS-missed dark-remnant follow-up targets plus 2 blended WD+NS systems.
- `Fig1_RNAAS_Note1_BHOI_and_Gating.png` / `.pdf`: Single multi-panel B&W figure for RNAAS Note 1.
- `Fig1_RNAAS_Note2_GAMS_and_FITS.png` / `.pdf`: Single multi-panel B&W figure for RNAAS Note 2.
- `manuscripts/`: Both AAS RNAAS AASTeX631 LaTeX manuscripts (`rnaas_note1_gaia_dr4_bh_and_gating.tex`, `rnaas_note2_gams_impostors_and_15_missed.tex`).
- `data/`: Minimal raw ESA Gaia DR4 `EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`, and primary catalog files used by `reproduce_all_findings.py`.
- Full Zenodo archive (version 1.0.0): `https://doi.org/10.5281/zenodo.25489461`.
