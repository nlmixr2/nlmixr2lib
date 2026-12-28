Wei_2023_enrofloxacin_aucmic <- function() {
  description <- "In vitro (one-compartment dynamic infection model). Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of enrofloxacin (ENR) given alone against the Klebsiella pneumoniae clinical isolate ZJ42. This file carries the fit driven by the AUC24h/MIC index. Wei 2023 parameterises the effect as E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the change in K. pneumoniae count from 0 h to 24 h in log10 CFU/mL (negative = reduction) and Ce is the PK/PD index. NOTE THE INVERTED NAMING, identical to the sibling models Gao_2025_cefquinome_pkpd_index and Wei_2026_cefquinome_enrofloxacin_plasma_tmic: Wei 2023 defines its Emax as the 0-24 h change in the drug-free growth control and its E0 as the maximum antibacterial effect. This file maps Wei 2023's Emax onto the canonical `e0` (effect at zero exposure) and Wei 2023's E0 onto the canonical `emax` (maximal drug effect) and writes the algebraically identical E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N); no value is altered by the remapping. Parameters are the unrounded estimates of the authors' deposited workbook (Supplementary Material 4, sheet 'PKPD parameter-dynamic', block 'Enrofloxacin alone', row 'AUC24h/MIC (h)'), which round to Wei 2023 Table 4: e0 = 2.90, emax = -3.64 log10 CFU/mL, EC50 = 24.00, Hill N = 5.51 (R^2 = 0.917). The transcription was confirmed against a value Wei 2023 printed separately from the parameters: inverting this model at E = e0 - 3 (a 3 log10 CFU/mL reduction relative to the growth control) returns the published Table 4 target of 23.29. There is NO PK component: Wei 2023 derived the indices from one-compartment WinNonlin fits to the medium concentrations of each arm and published no PK parameters, so exposure enters as the externally supplied covariate AUCMIC_ENROFLOXACIN, carried as an already-formed ratio (see covariateData notes). Wei 2023 reports neither replicate variability nor a residual error magnitude, so there are no eta parameters and addSd is FIXED at 0; the model is intended for typical-value simulation. Sibling models from the same paper: Wei_2023_enrofloxacin_cmaxmic, Wei_2023_enrofloxacin_tmic, Wei_2023_cefquinome_aucmic, Wei_2023_cefquinome_cmaxmic, Wei_2023_cefquinome_tmic, Wei_2023_cefquinome_enrofloxacin_aucmic, Wei_2023_cefquinome_enrofloxacin_cmaxmic, Wei_2023_cefquinome_enrofloxacin_tmic, plus the static kill-rate models Wei_2023_enrofloxacin_killrate, Wei_2023_cefquinome_killrate, Wei_2023_cefquinome_enrofloxacin_killrate_ZJ42s and Wei_2023_cefquinome_enrofloxacin_killrate_CLS2."
  reference <- paste(
    "Wei Y, Zhang F, Liu X, Li X, Li T, Li Y, Ding H. (2023).",
    "PK-PD integration of enrofloxacin and cefquinome alone and in combination against",
    "Klebsiella pneumoniae using an in vitro dynamic model.",
    "Frontiers in Pharmacology 14:1226936.",
    "doi:10.3389/fphar.2023.1226936. PMCID: PMC10587432.",
    "Model equation: Materials and methods, 'Fitting and analyses of dynamic time-kill curves'. Parameter estimates: Table 4 and Supplementary Material 4, sheet 'PKPD parameter-dynamic', block 'Enrofloxacin alone', row 'AUC24h/MIC (h)'.",
    sep = " "
  )
  vignette <- "Wei_2023_enrofloxacin_cefquinome"

  units <- list(
    time = "h",
    dosing = "h (enrofloxacin AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: 0-24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_ENROFLOXACIN")

  covariateData <- list(
    AUCMIC_ENROFLOXACIN = list(
      description = "Enrofloxacin PK/PD index: area under the medium concentration-time curve over 0-24 h divided by the MIC (AUC24h/MIC), in hours",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as an already-formed ratio rather than as an absolute exposure divided by a model `mic` parameter. Wei 2023 computed the index from a one-compartment WinNonlin fit to each arm's measured medium concentrations and plots, but does not tabulate, the per-arm values (Figure 5); it never states which MIC formed the denominator, and enrofloxacin-selected subpopulations with 4- to 8-fold raised MICs emerged within several arms (Table 3), so the reported ZJ42 MIC of 0.13 ug/mL cannot be shown to split the ratio. The AUC interval is 0-24 h (a single 24 h experiment), not the 72 h cumulative convention of the founding AUCMIC_CEFQ models. Set to 0 for the drug-free growth control so the sigmoid term vanishes and the predicted 0-24 h change reduces to e0.",
      source_name = "AUC24h/MIC (Wei 2023 Table 4 row label and Figure 5 x-axis; Materials and methods, 'Fitting and analyses of dynamic time-kill curves')"
    )
  )

  population <- list(
    species = "in vitro (Klebsiella pneumoniae clinical isolate ZJ42)",
    n_studies = 1L,
    organism = "Klebsiella pneumoniae clinical isolate ZJ42 (identified by 16S rDNA sequencing), South China Agricultural University. MIC 0.13 ug/mL for enrofloxacin and 0.13 ug/mL for cefquinome (Table 1)",
    system = "In vitro one-compartment dynamic model (Materials and methods, 'In vitro dynamic PK/PD model'): a 200 mL central compartment of MHII broth fed from a fresh-medium reservoir and drained to waste by a peristaltic pump at 0.35 mL/min for enrofloxacin (simulating the chicken plasma elimination half-life of 6.53 h) or 1.49 mL/min for cefquinome (half-life 1.55 h). Bacterial samples (0.1 mL) at 0, 1, 3, 6, 9, 12, 15 and 24 h; drug concentrations measured by HPLC (enrofloxacin) and HPLC-MS/MS (cefquinome); plate-count detection limit 50 CFU/mL",
    disease_state = "Not applicable (in vitro culture)",
    dose_range = "Eight enrofloxacin regimens labelled by initial medium concentration: single doses of 0.2, 0.75, 1.25, 1.5 and 2 mg/L, and 1, 1.5 and 2 mg/L split into two equal doses 12 h apart; plus a drug-free growth control",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Wei 2023 fitted the same inhibitory sigmoid Emax structure independently against three PK/PD indices (AUC24h/MIC, Cmax/MIC and %T>MIC) for each of three treatment blocks (enrofloxacin alone, cefquinome alone, and cefquinome with a constant 1x MIC enrofloxacin background) and reports all nine parameter sets in Table 4, so all nine are packaged. For enrofloxacin alone the paper selects Cmax/MIC (highest R^2, 0.951) and AUC24h/MIC as the relevant indices, concluding concentration-dependent killing, and describes the %T>MIC curve as not conforming to the pharmacological effect."
  )

  ini({
    # Wei 2023 Materials and methods ('Fitting and analyses of dynamic
    # time-kill curves'): E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N),
    # with 'Emax is the change in the control group (log10 CFU/mL) from
    # 0 h to 24 h; E0 is the maximum value of the antibacterial effect'.
    # Canonical roles used here: e0 <- Wei 2023's Emax (effect at zero
    # exposure), emax <- Wei 2023's E0 (maximal drug effect). Values are the
    # unrounded deposited estimates (Supplementary Material 4, sheet
    # 'PKPD parameter-dynamic', block 'Enrofloxacin alone', row 'AUC24h/MIC (h)').
    e0 <- 2.90025
    label("0-24 h change in K. pneumoniae count at zero exposure, i.e. the growth control (log10 CFU/mL)") # Wei 2023 Table 4, Enrofloxacin alone, AUC24h/MIC (h) row, Emax = 2.90; Supplementary Material 4 = 2.90025
    emax <- -3.64046
    label("Maximal 0-24 h change in K. pneumoniae count; negative = reduction (log10 CFU/mL)") # Wei 2023 Table 4, Enrofloxacin alone, AUC24h/MIC (h) row, E0 = -3.64; Supplementary Material 4 = -3.64046
    lec50 <- log(23.9974)
    label("Log AUC24h/MIC index producing 50% of the maximal antibacterial effect EC50 (h)") # Wei 2023 Table 4, Enrofloxacin alone, AUC24h/MIC (h) row, EC50 = 24.00; Supplementary Material 4 = 23.9974
    lhill <- log(5.50835)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Wei 2023 Table 4, Enrofloxacin alone, AUC24h/MIC (h) row, Hill coefficient = 5.51; Supplementary Material 4 = 5.50835

    # Wei 2023 reports R^2 only, with no residual SD and no standard errors.
    addSd <- fixed(0)
    label("Additive residual SD on the 0-24 h change; not reported in Wei 2023 (log10 CFU/mL)") # Wei 2023 Table 4 reports R^2 = 0.917 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index supplied as an already-formed ratio (see covariateData).
    ce <- AUCMIC_ENROFLOXACIN

    # Inhibitory sigmoid Emax with canonical roles: Cc is the 0-24 h change
    # in log10 CFU/mL, equal to e0 at zero exposure and approaching emax at
    # saturating exposure.
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
