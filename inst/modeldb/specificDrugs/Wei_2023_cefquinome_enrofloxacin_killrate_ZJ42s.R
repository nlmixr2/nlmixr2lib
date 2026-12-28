Wei_2023_cefquinome_enrofloxacin_killrate_ZJ42s <- function() {
  description <- "In vitro (static time-kill). Sigmoid Emax kill-rate model for cefquinome in combination with a fixed 0.5x MIC enrofloxacin background against the enrofloxacin-selected ZJ42 derivative ZJ42-1.5s (enrofloxacin MIC 1 ug/mL, so the background is 0.5 mg/L; cefquinome MIC 0.13 ug/mL). Wei 2023 Materials and methods ('Exposure to a static concentration of antibiotic') parameterises the kill rate as E = Emax * Ce^N / (EC50^N + Ce^N), where E is the kill rate in log10 CFU/mL per hour (positive = killing), Ce is the cefquinome concentration in ug/mL and there is no baseline term, so the kill rate is zero without drug. The kill rate was fitted over 0-9 h only, because no colonies were detected after 9 h at the higher concentrations. Parameters are the unrounded estimates of the authors' deposited workbook (Supplementary Material 4, sheet 'PKPD parameter-static', group C); Wei 2023 Table 2 group C prints Emax = 1.25 log10 CFU/mL/h, EC50 = 0.90 ug/mL, Hill N = 0.18 (R^2 = 0.986). The Hill coefficient of 0.18 is as deposited (0.1793) and printed (0.18); it gives an almost linear-in-log concentration response over the tested range. Wei 2023 does not state how the per-concentration kill rate was derived from the colony counts, and the static fit carries no growth term, so this file returns the kill rate itself as the output rather than integrating a bacterial density. No replicate variability or residual error magnitude is reported, so there are no eta parameters and addSd is FIXED at 0. Sibling static models from the same paper: Wei_2023_enrofloxacin_killrate, Wei_2023_cefquinome_killrate, Wei_2023_cefquinome_enrofloxacin_killrate_CLS2; the paper's dynamic-model PK/PD-index fits are packaged as the nine Wei_2023_*_aucmic, *_cmaxmic and *_tmic models."
  reference <- paste(
    "Wei Y, Zhang F, Liu X, Li X, Li T, Li Y, Ding H. (2023).",
    "PK-PD integration of enrofloxacin and cefquinome alone and in combination against",
    "Klebsiella pneumoniae using an in vitro dynamic model.",
    "Frontiers in Pharmacology 14:1226936.",
    "doi:10.3389/fphar.2023.1226936. PMCID: PMC10587432.",
    "Model equation: Materials and methods, 'Exposure to a static concentration of antibiotic'. Parameter estimates: Table 2 and Supplementary Material 4, sheet 'PKPD parameter-static', group C.",
    sep = " "
  )
  vignette <- "Wei_2023_enrofloxacin_cefquinome"

  units <- list(
    time = "h",
    dosing = "mg/L (static cefquinome medium concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL/h (observation: kill rate, positive = killing)"
  )

  depends <- c("CONC_CEFQUINOME_MGL")

  covariateData <- list(
    CONC_CEFQUINOME_MGL = list(
      description = "Static (time-invariant) cefquinome concentration applied to the broth of the in vitro time-kill experiment",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Wei 2023 tested multiples of the strain's MIC (Static cefquinome at 0.25 to 4x MIC with enrofloxacin at 0.5x MIC, alongside cefquinome-alone and enrofloxacin-alone arms (Figure 1C; Supplementary Material 4, sheet 'PD-static')). The fitted EC50 is in ug/mL (= mg/L), so supply the absolute concentration, not the MIC multiple. Set to 0 for the drug-free control, where the kill rate is 0.",
      source_name = "Ce (Wei 2023 Materials and methods, static Emax model; Figure 2 x-axis)"
    )
  )

  population <- list(
    species = "in vitro (Klebsiella pneumoniae ZJ42-1.5s)",
    n_studies = 1L,
    organism = "cefquinome in combination with a fixed 0.5x MIC enrofloxacin background against the enrofloxacin-selected ZJ42 derivative ZJ42-1.5s (enrofloxacin MIC 1 ug/mL, so the background is 0.5 mg/L; cefquinome MIC 0.13 ug/mL)",
    system = "Static time-kill curves: 5 mL MHII broth cultures at about 10^6 CFU/mL, incubated at 37 C with shaking, sampled at 0, 1, 3, 6, 9, 12 and 24 h for plate counts (limit of detection 50 CFU/mL); performed following CLSI recommendations",
    disease_state = "Not applicable (in vitro culture)",
    dose_range = "Static cefquinome at 0.25 to 4x MIC with enrofloxacin at 0.5x MIC, alongside cefquinome-alone and enrofloxacin-alone arms (Figure 1C; Supplementary Material 4, sheet 'PD-static')",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Wei 2023 Table 2 reports four static kill-rate fits (A enrofloxacin alone vs ZJ42; B cefquinome alone vs ZJ42; C cefquinome with 0.5x MIC enrofloxacin vs ZJ42-1.5s; D the same vs CLS2), each packaged as its own file."
  )

  ini({
    # Wei 2023 Materials and methods ('Exposure to a static concentration
    # of antibiotic'): E = Emax * Ce^N / (EC50^N + Ce^N); E = kill rate,
    # log10 CFU/mL per hour. Unrounded values from Supplementary Material 4,
    # sheet 'PKPD parameter-static', group C.
    lemax <- log(1.25285)
    label("Maximum kill rate Emax (log10 CFU/mL/h)") # Wei 2023 Table 2, group C, Emax = 1.25; Supplementary Material 4 = 1.25285
    lec50 <- log(0.903959)
    label("Cefquinome concentration producing half the maximum kill rate EC50 (ug/mL)") # Wei 2023 Table 2, group C, EC50 = 0.90 ug/mL; Supplementary Material 4 = 0.903959
    lhill <- log(0.1793)
    label("Hill coefficient N of the kill-rate curve (unitless)") # Wei 2023 Table 2, group C, Hill coefficient = 0.18; Supplementary Material 4 = 0.1793

    # Wei 2023 reports R^2 only, with no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the kill rate; not reported in Wei 2023 (log10 CFU/mL/h)") # Wei 2023 Table 2 reports R^2 = 0.986 only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- CONC_CEFQUINOME_MGL

    # Kill rate in log10 CFU/mL per hour; zero without drug.
    Cc <- emax * ce^hill / (ec50^hill + ce^hill)
    Cc ~ add(addSd)
  })
}
