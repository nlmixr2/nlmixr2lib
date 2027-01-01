Thuy_2026_azithromycin_extracellular_resistant <- function() {
  description <- paste0(
    "In vitro (THP-1 macrophage culture medium, azithromycin-resistant Salmonella Typhi). ",
    "Static-concentration sigmoid Emax PK/PD model for the EXTRACELLULAR killing of ",
    "azithromycin-resistant (AzithR; MIC 96 to >256 mg/L, AcrB R717Q/R717L) S. Typhi by ",
    "azithromycin, pooled across eight isolates: Thuy 2026 Table 3 fit of the change in log10 ",
    "CFU/mL between 0 and 24 h (Delta log10 CFU) of extracellular bacteria against the azithromycin ",
    "concentration in mg/L. The Hill slope was fixed at 1, so E = Emin + (Emax - Emin) * C / ",
    "(C + EC50): Emin = 3.73 log10 CFU/mL (net growth at zero drug), Emax = -0.84 log10 CFU/mL (net ",
    "change at saturating drug) and EC50 = 6.64 mg/L (R^2 = 0.704). Extracellular azithromycin is ",
    "bacteriostatic against AzithR S. Typhi (static concentration Cs = 29.31 mg/L, below the ",
    "isolate MICs). There is no PK component and no ODE state; exposure enters through the covariate ",
    "CONC_AZITHROMYCIN_MGL. Neither between-isolate variability nor a residual error magnitude was ",
    "reported, so the model is for typical-value simulation. One of five sibling fits from Thuy ",
    "2026 sharing the vignette Thuy_2026_azithromycin."
  )
  reference <- paste0(
    "Thuy NTT, Pham DT, Higginson EE, Karkey A, Baker S, et al. Determining intracellular and ",
    "extracellular activities of azithromycin against azithromycin-resistant Salmonella Typhi and ",
    "their association with clinical treatment responses. EBioMedicine. 2026. ",
    "doi:10.1016/j.ebiom.2026.106447. PMCID: PMC13524848. ",
    "Model equation: Data analysis (Hill equation, slope 1). Parameter estimates: Table 3, ",
    "Extracellular, AzithR S. Typhi isolates (n = 8) row."
  )
  vignette <- "Thuy_2026_azithromycin"

  units <- list(
    time = "h",
    dosing = "none (azithromycin exposure is supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in extracellular bacterial count)"
  )

  depends <- c("CONC_AZITHROMYCIN_MGL")

  covariateData <- list(
    CONC_AZITHROMYCIN_MGL = list(
      description = "Static azithromycin concentration in the culture medium (total), the exposure driving the extracellular kill",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 exposed extracellular AzithR S. Typhi to azithromycin from 0.4 to 128 mg/L for ",
        "24 h (Methods, Extracellular activity). The concentration is constant over the assay, so no ",
        "PK ODE state is needed, and the Figure 3 x-axis is the absolute concentration in mg/L. Set ",
        "to 0 for the drug-free growth control, where the sigmoid term vanishes and the prediction ",
        "reduces to Emin."
      ),
      source_name = "azithromycin concentration (Thuy 2026 Figure 3 x-axis, mg/L)"
    )
  )

  population <- list(
    species = "in vitro (azithromycin-resistant Salmonella Typhi clinical isolates)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste0(
      "Eight azithromycin-resistant Salmonella Typhi clinical isolates from Nepal carrying AcrB ",
      "R717L or R717Q substitutions, MIC 96 to >256 mg/L (Supplementary Table 1)"
    ),
    system = paste0(
      "Extracellular time-kill assay in THP-1 macrophage culture medium (RPMI-1640 with 10% FBS, ",
      "1 mM sodium pyruvate, 2 mM GlutaMAX, 10 mM HEPES) seeded at about 1e5 CFU/mL, exposed to ",
      "azithromycin 0.4-128 mg/L; CFU enumerated at 0.5, 2, 4 and 24 h, three biological replicates ",
      "per isolate"
    ),
    medium = "RPMI-1640 with 10% FBS, 1 mM sodium pyruvate, 2 mM GlutaMAX and 10 mM HEPES",
    disease_state = "in vitro; azithromycin-resistant typhoid isolates",
    regions = "Nepal (isolates); Viet Nam (Oxford University Clinical Research Unit)",
    notes = paste0(
      "Pooled extracellular AzithR fit (Thuy 2026 Table 3, n = 8 row). The pooled fit has the ",
      "lowest goodness of fit of the four killing models (R^2 = 0.704) because the per-isolate ",
      "extracellular Emax ranges widely (-0.37 to -4.62 log10 CFU/mL); the per-isolate values are ",
      "in the vignette. One of five Thuy 2026 fits packaged together."
    )
  )

  ini({
    # =================================================================
    # Thuy 2026 Table 3, Extracellular, AzithR S. Typhi isolates (n = 8)
    # Sigmoid Emax (Hill slope fixed at 1) of the 24 h change in log10
    # CFU/mL against azithromycin concentration in mg/L, written as
    # E = Emin + (Emax - Emin) * conc / (conc + EC50).
    # =================================================================
    e0 <- 3.73
    label("Change in log10 CFU/mL over 24 h at zero azithromycin, the net extracellular growth Emin (log10 CFU/mL)") # Thuy 2026 Table 3, Extracellular, n = 8, Emin = 3.73 (95% CI 3.30-4.16)
    emax <- -0.84
    label("Change in log10 CFU/mL over 24 h at saturating azithromycin, the maximal extracellular effect Emax (log10 CFU/mL)") # Thuy 2026 Table 3, Extracellular, n = 8, Emax = -0.84 (95% CI -1.15 to -0.52)
    lec50 <- log(6.64)
    label("Log azithromycin concentration giving half the maximal effect EC50 (mg/L)") # Thuy 2026 Table 3, Extracellular, n = 8, EC50 = 6.64 mg/L

    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0, not reported (log10 CFU/mL)") # Thuy 2026 Table 3: R^2 only (0.704), no residual error reported
  })

  model({
    ec50 <- exp(lec50)

    # Absolute azithromycin concentration in mg/L.
    conc <- CONC_AZITHROMYCIN_MGL

    # Sigmoid Emax, Hill slope 1 (Methods, Data analysis). Cc is the
    # SIGNED 24 h change in extracellular log10 CFU/mL.
    Cc <- e0 + (emax - e0) * conc / (conc + ec50)
    Cc ~ add(addSd)
  })
}
