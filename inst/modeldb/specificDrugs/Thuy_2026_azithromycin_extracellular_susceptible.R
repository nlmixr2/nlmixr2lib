Thuy_2026_azithromycin_extracellular_susceptible <- function() {
  description <- paste0(
    "In vitro (THP-1 macrophage culture medium, azithromycin-susceptible Salmonella Typhi). ",
    "Static-concentration sigmoid Emax PK/PD model for the EXTRACELLULAR killing of ",
    "azithromycin-susceptible (AzithS; MIC 6-16 mg/L) S. Typhi by azithromycin, pooled across eight ",
    "isolates: Thuy 2026 Table 2 fit of the change in log10 CFU/mL between 0 and 24 h (Delta log10 ",
    "CFU) of extracellular bacteria against the azithromycin concentration expressed as multiples ",
    "of the isolate MIC. The Hill slope was fixed at 1, so with X = concentration / MIC the ",
    "equation is E = Emin + (Emax - Emin) * X / (X + EC50): Emin = 3.78 log10 CFU/mL (net growth ",
    "at zero drug), Emax = -0.91 log10 CFU/mL (net change at saturating drug) and EC50 = 0.18 x MIC ",
    "(R^2 = 0.939). Extracellular azithromycin is only bacteriostatic (static concentration Cs = ",
    "0.72 x MIC, close to the MIC), in contrast to the concentration-dependent intracellular kill ",
    "(Thuy_2026_azithromycin_intracellular_susceptible). There is no PK component and no ODE state; ",
    "exposure enters through the covariates CONC_AZITHROMYCIN_MGL (mg/L) and MIC, which the model ",
    "divides to form the x MIC index. Neither between-isolate variability nor a residual error ",
    "magnitude was reported, so the model is for typical-value simulation. One of five sibling fits ",
    "from Thuy 2026 sharing the vignette Thuy_2026_azithromycin."
  )
  reference <- paste0(
    "Thuy NTT, Pham DT, Higginson EE, Karkey A, Baker S, et al. Determining intracellular and ",
    "extracellular activities of azithromycin against azithromycin-resistant Salmonella Typhi and ",
    "their association with clinical treatment responses. EBioMedicine. 2026. ",
    "doi:10.1016/j.ebiom.2026.106447. PMCID: PMC13524848. ",
    "Model equation: Data analysis (Hill equation, slope 1). Parameter estimates: Table 2, ",
    "Extracellular, AzithS S. Typhi isolates (n = 8) row."
  )
  vignette <- "Thuy_2026_azithromycin"

  units <- list(
    time = "h",
    dosing = "none (azithromycin exposure is supplied as covariates)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in extracellular bacterial count)"
  )

  depends <- c("CONC_AZITHROMYCIN_MGL", "MIC")

  covariateData <- list(
    CONC_AZITHROMYCIN_MGL = list(
      description = "Static azithromycin concentration in the culture medium (total), the exposure driving the extracellular kill",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 exposed extracellular S. Typhi to azithromycin from 0.1 x MIC to 8 x MIC for the ",
        "AzithS isolates (0.6-128 mg/L) in the same medium as the intracellular assay for 24 h ",
        "(Methods, Extracellular activity). The concentration is constant over the assay, so no PK ",
        "ODE state is needed. Divided by MIC in the model to form the x MIC index (Figure 2 x-axis). ",
        "Set to 0 for the drug-free growth control, where the sigmoid term vanishes and the ",
        "prediction reduces to Emin."
      ),
      source_name = "azithromycin concentration (Thuy 2026 Figure 2 x-axis, multiples of MIC)"
    ),
    MIC = list(
      description = "Azithromycin MIC of the challenge azithromycin-susceptible S. Typhi isolate by standard broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 Supplementary Table 1: the eight AzithS isolates have MICs of 6, 6, 8, 8, 12, 12, ",
        "16 and 16 mg/L. Denominator of the x MIC index of the pooled fit (Figure 2). Must be ",
        "positive."
      ),
      source_name = "MIC (Thuy 2026 Supplementary Table 1; Table 2 MIC groups 6-16 mg/L)"
    )
  )

  population <- list(
    species = "in vitro (azithromycin-susceptible Salmonella Typhi clinical isolates)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste0(
      "Eight azithromycin-susceptible Salmonella Typhi clinical isolates from Nepal (genotype ",
      "4.3.1.2, no AcrB mutation), MIC groups 6, 8, 12 and 16 mg/L (Supplementary Table 1)"
    ),
    system = paste0(
      "Extracellular time-kill assay in THP-1 macrophage culture medium (RPMI-1640 with 10% FBS, ",
      "1 mM sodium pyruvate, 2 mM GlutaMAX, 10 mM HEPES) seeded at about 1e5 CFU/mL, exposed to ",
      "azithromycin 0.1-8 x MIC; CFU enumerated at 0.5, 2, 4 and 24 h, three biological replicates ",
      "per isolate"
    ),
    medium = "RPMI-1640 with 10% FBS, 1 mM sodium pyruvate, 2 mM GlutaMAX and 10 mM HEPES",
    disease_state = "in vitro; azithromycin-susceptible typhoid isolates",
    regions = "Nepal (isolates); Viet Nam (Oxford University Clinical Research Unit)",
    notes = paste0(
      "Pooled extracellular AzithS fit (Thuy 2026 Table 2, n = 8 row; the extracellular curve of ",
      "Figure 2C). Azithromycin is bacteriostatic extracellularly: the static concentration Cs = ",
      "0.72 x MIC lies close to the MIC, unlike the intracellular compartment where a static effect ",
      "needs several multiples of the MIC. One of five Thuy 2026 fits packaged together."
    )
  )

  ini({
    # =================================================================
    # Thuy 2026 Table 2, Extracellular, AzithS S. Typhi isolates (n = 8)
    # Sigmoid Emax (Hill slope fixed at 1) of the 24 h change in log10
    # CFU/mL against azithromycin concentration / MIC, written as
    # E = Emin + (Emax - Emin) * (conc/MIC) / ((conc/MIC) + EC50).
    # =================================================================
    e0 <- 3.78
    label("Change in log10 CFU/mL over 24 h at zero azithromycin, the net extracellular growth Emin (log10 CFU/mL)") # Thuy 2026 Table 2, Extracellular, n = 8, Emin = 3.78 (95% CI 3.66-3.90)
    emax <- -0.91
    label("Change in log10 CFU/mL over 24 h at saturating azithromycin, the maximal extracellular effect Emax (log10 CFU/mL)") # Thuy 2026 Table 2, Extracellular, n = 8, Emax = -0.91 (95% CI -1.04 to -0.79)
    lec50 <- log(0.18)
    label("Log azithromycin / MIC giving half the maximal effect EC50, in multiples of MIC (unitless)") # Thuy 2026 Table 2, Extracellular, n = 8, EC50 = 0.18 x MIC

    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0, not reported (log10 CFU/mL)") # Thuy 2026 Table 2: R^2 only (0.939), no residual error reported
  })

  model({
    ec50 <- exp(lec50)

    # Extracellular azithromycin concentration as a multiple of MIC.
    xmic <- CONC_AZITHROMYCIN_MGL / MIC

    # Sigmoid Emax, Hill slope 1 (Methods, Data analysis). Cc is the
    # SIGNED 24 h change in extracellular log10 CFU/mL.
    Cc <- e0 + (emax - e0) * xmic / (xmic + ec50)
    Cc ~ add(addSd)
  })
}
