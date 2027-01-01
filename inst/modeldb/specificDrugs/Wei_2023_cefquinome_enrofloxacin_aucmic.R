Wei_2023_cefquinome_enrofloxacin_aucmic <- function() {
  description <- "In vitro (one-compartment dynamic infection model). Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of cefquinome (CEQ) given on top of a constant 1x MIC enrofloxacin (ENR) background, pooled over two Klebsiella pneumoniae strains (the enrofloxacin-selected ZJ42 derivative ZJ42-1.5s and the clinical isolate CLS2). This file carries the fit driven by the AUC24h/MIC index. Wei 2023 parameterises the effect as E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the change in K. pneumoniae count from 0 h to 24 h in log10 CFU/mL (negative = reduction) and Ce is the PK/PD index. NOTE THE INVERTED NAMING, identical to the sibling models Gao_2025_cefquinome_pkpd_index and Wei_2026_cefquinome_enrofloxacin_plasma_tmic: Wei 2023 defines its Emax as the 0-24 h change in the drug-free growth control and its E0 as the maximum antibacterial effect. This file maps Wei 2023's Emax onto the canonical `e0` (effect at zero exposure) and Wei 2023's E0 onto the canonical `emax` (maximal drug effect) and writes the algebraically identical E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N); no value is altered by the remapping. Parameters are the unrounded estimates of the authors' deposited workbook (Supplementary Material 4, sheet 'PKPD parameter-dynamic', block 'Cefquinome in combination with enrofloxacin', row 'AUC24h/MIC (h)'), which round to Wei 2023 Table 4: e0 = 2.29, emax = -2.98 log10 CFU/mL, EC50 = 5.06, Hill N = 3.82 (R^2 = 0.941). Wei 2023 Table 4 prints 4.78 as the index giving a 3 log10 CFU/mL reduction from the growth control for this fit, but that value does NOT follow from the printed parameters (inverting this model at E = e0 - 3 returns 5.44); the parameters are kept because the fitted curve of Figure 5 agrees with them, and the discrepancy is documented in the vignette. There is NO PK component: Wei 2023 derived the indices from one-compartment WinNonlin fits to the medium concentrations of each arm and published no PK parameters, so exposure enters as the externally supplied covariate AUCMIC_CEFQ, carried as an already-formed ratio (see covariateData notes). Wei 2023 reports neither replicate variability nor a residual error magnitude, so there are no eta parameters and addSd is FIXED at 0; the model is intended for typical-value simulation. Sibling models from the same paper: Wei_2023_enrofloxacin_aucmic, Wei_2023_enrofloxacin_cmaxmic, Wei_2023_enrofloxacin_tmic, Wei_2023_cefquinome_aucmic, Wei_2023_cefquinome_cmaxmic, Wei_2023_cefquinome_tmic, Wei_2023_cefquinome_enrofloxacin_cmaxmic, Wei_2023_cefquinome_enrofloxacin_tmic, plus the static kill-rate models Wei_2023_enrofloxacin_killrate, Wei_2023_cefquinome_killrate, Wei_2023_cefquinome_enrofloxacin_killrate_ZJ42s and Wei_2023_cefquinome_enrofloxacin_killrate_CLS2."
  reference <- paste(
    "Wei Y, Zhang F, Liu X, Li X, Li T, Li Y, Ding H. (2023).",
    "PK-PD integration of enrofloxacin and cefquinome alone and in combination against",
    "Klebsiella pneumoniae using an in vitro dynamic model.",
    "Frontiers in Pharmacology 14:1226936.",
    "doi:10.3389/fphar.2023.1226936. PMCID: PMC10587432.",
    "Model equation: Materials and methods, 'Fitting and analyses of dynamic time-kill curves'. Parameter estimates: Table 4 and Supplementary Material 4, sheet 'PKPD parameter-dynamic', block 'Cefquinome in combination with enrofloxacin', row 'AUC24h/MIC (h)'.",
    sep = " "
  )
  vignette <- "Wei_2023_enrofloxacin_cefquinome"

  units <- list(
    time = "h",
    dosing = "h (cefquinome AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: 0-24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_CEFQ")

  covariateData <- list(
    AUCMIC_CEFQ = list(
      description = "Cefquinome PK/PD index: area under the medium concentration-time curve over 0-24 h divided by the MIC (AUC24h/MIC), in hours",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as an already-formed ratio rather than as an absolute exposure divided by a model `mic` parameter. Wei 2023 computed the index from a one-compartment WinNonlin fit to each arm's measured medium concentrations and plots, but does not tabulate, the per-arm values (Figure 5); it never states which MIC formed the denominator, and this fit pools two strains (ZJ42-1.5s and CLS2) whose cefquinome MIC alone and in the presence of enrofloxacin differ (Table 1), so no single strain MIC can be shown to split the ratio. The AUC interval is 0-24 h (a single 24 h experiment), not the 72 h cumulative convention of the founding AUCMIC_CEFQ models. Set to 0 for the drug-free growth control so the sigmoid term vanishes and the predicted 0-24 h change reduces to e0.",
      source_name = "AUC24h/MIC (Wei 2023 Table 4 row label and Figure 5 x-axis; Materials and methods, 'Fitting and analyses of dynamic time-kill curves')"
    )
  )

  population <- list(
    species = "in vitro (Klebsiella pneumoniae ZJ42-1.5s and CLS2)",
    n_studies = 1L,
    organism = "Klebsiella pneumoniae ZJ42-1.5s, an enrofloxacin-selected derivative of ZJ42 recovered at 30 h from the 1.5 mg/L split-dose enrofloxacin arm (enrofloxacin MIC 1 ug/mL, cefquinome MIC 0.13 ug/mL, cefquinome MIC 0.02 ug/mL with 0.5x MIC enrofloxacin; aac(6')-Ib-cr mediated), and the clinical isolate CLS2 (enrofloxacin MIC 2 ug/mL, cefquinome MIC 0.13 ug/mL, cefquinome MIC 0.03 ug/mL with 0.5x MIC enrofloxacin) (Tables 1 and 3)",
    system = "In vitro one-compartment dynamic model (Materials and methods, 'In vitro dynamic PK/PD model'): a 200 mL central compartment of MHII broth fed from a fresh-medium reservoir and drained to waste by a peristaltic pump at 0.35 mL/min for enrofloxacin (simulating the chicken plasma elimination half-life of 6.53 h) or 1.49 mL/min for cefquinome (half-life 1.55 h). Bacterial samples (0.1 mL) at 0, 1, 3, 6, 9, 12, 15 and 24 h; drug concentrations measured by HPLC (enrofloxacin) and HPLC-MS/MS (cefquinome); plate-count detection limit 50 CFU/mL",
    disease_state = "Not applicable (in vitro culture)",
    dose_range = "Enrofloxacin held constant at 1x the strain's MIC by continuous infusion; cefquinome 0.75, 1.25, 2 and 4 mg/L split into two doses 12 h apart, and 4 mg/L as a single dose; plus drug-free, enrofloxacin-only and cefquinome-only (2 and 4 mg/L split-12 h) control arms",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Wei 2023 fitted the same inhibitory sigmoid Emax structure independently against three PK/PD indices (AUC24h/MIC, Cmax/MIC and %T>MIC) for each of three treatment blocks (enrofloxacin alone, cefquinome alone, and cefquinome with a constant 1x MIC enrofloxacin background) and reports all nine parameter sets in Table 4, so all nine are packaged. For the combination the paper selects %T>MIC (R^2 0.959), whose 3 log10 CFU/mL target fell from 48.66 with cefquinome alone to 18.04, and describes the AUC24h/MIC and Cmax/MIC curves as not complying with the law of drug killing."
  )

  ini({
    # Wei 2023 Materials and methods ('Fitting and analyses of dynamic
    # time-kill curves'): E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N),
    # with 'Emax is the change in the control group (log10 CFU/mL) from
    # 0 h to 24 h; E0 is the maximum value of the antibacterial effect'.
    # Canonical roles used here: e0 <- Wei 2023's Emax (effect at zero
    # exposure), emax <- Wei 2023's E0 (maximal drug effect). Values are the
    # unrounded deposited estimates (Supplementary Material 4, sheet
    # 'PKPD parameter-dynamic', block 'Cefquinome in combination with enrofloxacin', row 'AUC24h/MIC (h)').
    e0 <- 2.29328
    label("0-24 h change in K. pneumoniae count at zero exposure, i.e. the growth control (log10 CFU/mL)") # Wei 2023 Table 4, Cefquinome in combination with enrofloxacin, AUC24h/MIC (h) row, Emax = 2.29; Supplementary Material 4 = 2.29328
    emax <- -2.9817
    label("Maximal 0-24 h change in K. pneumoniae count; negative = reduction (log10 CFU/mL)") # Wei 2023 Table 4, Cefquinome in combination with enrofloxacin, AUC24h/MIC (h) row, E0 = -2.98; Supplementary Material 4 = -2.9817
    lec50 <- log(5.063086)
    label("Log AUC24h/MIC index producing 50% of the maximal antibacterial effect EC50 (h)") # Wei 2023 Table 4, Cefquinome in combination with enrofloxacin, AUC24h/MIC (h) row, EC50 = 5.06; Supplementary Material 4 = 5.063086
    lhill <- log(3.822819)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Wei 2023 Table 4, Cefquinome in combination with enrofloxacin, AUC24h/MIC (h) row, Hill coefficient = 3.82; Supplementary Material 4 = 3.822819

    # Wei 2023 reports R^2 only, with no residual SD and no standard errors.
    addSd <- fixed(0)
    label("Additive residual SD on the 0-24 h change; not reported in Wei 2023 (log10 CFU/mL)") # Wei 2023 Table 4 reports R^2 = 0.941 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index supplied as an already-formed ratio (see covariateData).
    ce <- AUCMIC_CEFQ

    # Inhibitory sigmoid Emax with canonical roles: Cc is the 0-24 h change
    # in log10 CFU/mL, equal to e0 at zero exposure and approaching emax at
    # saturating exposure.
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
