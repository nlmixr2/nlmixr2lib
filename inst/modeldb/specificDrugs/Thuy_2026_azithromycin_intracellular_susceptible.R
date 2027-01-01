Thuy_2026_azithromycin_intracellular_susceptible <- function() {
  description <- paste0(
    "In vitro (THP-1 human macrophage infection model, azithromycin-susceptible Salmonella Typhi). ",
    "Static-concentration sigmoid Emax PK/PD model for the INTRACELLULAR killing of ",
    "azithromycin-susceptible (AzithS; MIC 6-16 mg/L) S. Typhi by azithromycin, pooled across eight ",
    "isolates: Thuy 2026 Table 2 fit of the change in log10 CFU/mL between 0 and 24 h (Delta log10 ",
    "CFU) of intracellular bacteria against the EXTRACELLULAR azithromycin concentration expressed ",
    "as multiples of the isolate MIC. The Hill slope was fixed at 1 (three-parameter logistic), so ",
    "with X = extracellular concentration / MIC the GraphPad equation reduces to E = Emin + ",
    "(Emax - Emin) * X / (X + EC50): Emin = 0.62 log10 CFU/mL (net growth at zero drug), Emax = ",
    "-1.65 log10 CFU/mL (net kill at saturating drug) and EC50 = 1.06 x MIC (R^2 = 0.832). The ",
    "effect is observed directly as the signed 24 h change; there is no PK component and no ODE ",
    "state, so exposure enters through the covariates CONC_AZITHROMYCIN_MGL (extracellular, mg/L) ",
    "and MIC, which the model divides to form the x MIC index. The static concentration where ",
    "growth is just halted (Delta log10 CFU = 0) is Cs = 0.39 x MIC; the paper converts the ",
    "corresponding extracellular EC50/Cs to intracellular levels of EC50i = 126.63-337.69 mg/L and ",
    "Csi = 46.86-123.78 mg/L using the THP-1 accumulation curve (Thuy_2026_azithromycin_accumulation). ",
    "Neither between-isolate variability nor a residual error magnitude was reported, so the model ",
    "is for typical-value simulation. One of five sibling fits from Thuy 2026 sharing the vignette ",
    "Thuy_2026_azithromycin."
  )
  reference <- paste0(
    "Thuy NTT, Pham DT, Higginson EE, Karkey A, Baker S, et al. Determining intracellular and ",
    "extracellular activities of azithromycin against azithromycin-resistant Salmonella Typhi and ",
    "their association with clinical treatment responses. EBioMedicine. 2026. ",
    "doi:10.1016/j.ebiom.2026.106447. PMCID: PMC13524848. ",
    "Model equation: Data analysis (Hill equation, slope 1). Parameter estimates: Table 2, ",
    "Intracellular, AzithS S. Typhi isolates (n = 8) row."
  )
  vignette <- "Thuy_2026_azithromycin"

  units <- list(
    time = "h",
    dosing = "none (azithromycin exposure is supplied as covariates)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in intracellular bacterial count)"
  )

  depends <- c("CONC_AZITHROMYCIN_MGL", "MIC")

  covariateData <- list(
    CONC_AZITHROMYCIN_MGL = list(
      description = "Static extracellular azithromycin concentration in the THP-1 macrophage culture medium (total), the exposure driving the intracellular kill",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 exposed infected THP-1 macrophages to azithromycin from 0.1 x MIC to 8 x MIC for ",
        "the AzithS isolates (0.6-128 mg/L across MIC groups) for 24 h (Methods, Concentration- and ",
        "time-dependent killing assays). The medium concentration is constant over the assay, so no ",
        "PK ODE state is needed. Divided by MIC in the model to form the x MIC index that is the ",
        "x-axis of Figure 2. Set to 0 for the drug-free growth control, where the sigmoid term ",
        "vanishes and the prediction reduces to Emin."
      ),
      source_name = "extracellular azithromycin concentration (Thuy 2026 Figure 2 x-axis, multiples of MIC)"
    ),
    MIC = list(
      description = "Azithromycin MIC of the challenge azithromycin-susceptible S. Typhi isolate by standard broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 Supplementary Table 1: the eight AzithS isolates (all Nepal, genotype 4.3.1.2, no ",
        "AcrB mutation) have MICs of 6, 6, 8, 8, 12, 12, 16 and 16 mg/L. This is the denominator of ",
        "the x MIC index; the pooled fit standardises the extracellular concentration as a multiple ",
        "of MIC, which collapses the per-MIC-group curves (Figure 2). Must be positive."
      ),
      source_name = "MIC (Thuy 2026 Supplementary Table 1; Table 2 MIC groups 6-16 mg/L)"
    )
  )

  population <- list(
    species = "in vitro (azithromycin-susceptible Salmonella Typhi clinical isolates, THP-1 human macrophages)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste0(
      "Eight azithromycin-susceptible Salmonella Typhi clinical isolates from Nepal (genotype ",
      "4.3.1.2, no AcrB mutation), spanning MIC groups 6, 8, 12 and 16 mg/L (two isolates per ",
      "group; Supplementary Table 1)"
    ),
    system = paste0(
      "THP-1 human macrophage infection model (ATCC TIB-202) differentiated and infected with S. ",
      "Typhi at MOI 10 for 45 min (reaching about 1e5 CFU/mL intracellular), extracellular bacteria ",
      "killed with 100 ug/mL gentamicin, then exposed to azithromycin 0.1-8 x MIC; intracellular ",
      "bacteria recovered by 0.05% Triton X-100 lysis and enumerated by CFU at 0.5, 2, 4 and 24 h, ",
      "three biological replicates per isolate"
    ),
    medium = "RPMI-1640 with 10% FBS, 1 mM sodium pyruvate, 2 mM GlutaMAX and 10 mM HEPES",
    disease_state = "in vitro model of intracellular typhoid infection",
    regions = "Nepal (isolates); Viet Nam (Oxford University Clinical Research Unit)",
    notes = paste0(
      "Thuy 2026 fitted the sigmoid Emax model to the 24 h change in log10 CFU/mL against the ",
      "extracellular azithromycin concentration (x MIC), separately for the intracellular and ",
      "extracellular compartments and for AzithS and AzithR isolates; Table 2 (AzithS) and Table 3 ",
      "(AzithR) report pooled and per-isolate fits. The four pooled compartment x resistance fits ",
      "plus the THP-1 accumulation model are packaged as five files. This file is the pooled ",
      "intracellular AzithS fit (Table 2, n = 8 row; the combined curve of Figure 4A). Parameters ",
      "were fitted by naive pooling of the eight isolates."
    )
  )

  ini({
    # =================================================================
    # Thuy 2026 Table 2, Intracellular, AzithS S. Typhi isolates (n = 8)
    # Sigmoid Emax (Hill slope fixed at 1) of the 24 h change in log10
    # CFU/mL against the extracellular azithromycin concentration in
    # multiples of MIC. GraphPad printed the three-parameter logistic
    # in log-concentration X: Y = Emin + (Emax - Emin)/(1 + 10^(logEC50
    # - X)); with X = log10(conc/MIC) this is exactly Emin + (Emax -
    # Emin) * (conc/MIC) / ((conc/MIC) + EC50), which is how the model
    # is written. Emin is the net growth at zero drug and Emax the net
    # kill at saturating drug; both are signed log10 differences on the
    # natural scale. EC50 is a positive x MIC value carried as a log.
    e0 <- 0.62
    label("Change in log10 CFU/mL over 24 h at zero azithromycin, the net intracellular growth Emin (log10 CFU/mL)") # Thuy 2026 Table 2, Intracellular, n = 8, Emin = 0.62 (95% CI 0.46-0.78)
    emax <- -1.65
    label("Change in log10 CFU/mL over 24 h at saturating azithromycin, the maximal intracellular kill Emax (log10 CFU/mL)") # Thuy 2026 Table 2, Intracellular, n = 8, Emax = -1.65 (95% CI -1.81 to -1.49)
    lec50 <- log(1.06)
    label("Log extracellular azithromycin / MIC giving half the maximal effect EC50, in multiples of MIC (unitless)") # Thuy 2026 Table 2, Intracellular, n = 8, EC50 = 1.06 x MIC

    # Table 2 reports R^2 (0.832) only, with no residual SD and no
    # between-isolate variance, so the residual SD is held at zero for
    # deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0, not reported (log10 CFU/mL)") # Thuy 2026 Table 2: R^2 only, no residual error reported
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index: extracellular azithromycin concentration standardised
    # as a multiple of the isolate MIC (the x-axis of Figure 2).
    xmic <- CONC_AZITHROMYCIN_MGL / MIC

    # Sigmoid Emax with Hill slope fixed at 1 (Methods, Data analysis).
    # Cc is the SIGNED 24 h change in intracellular log10 CFU/mL: it
    # equals Emin at zero exposure and approaches Emax at saturating
    # exposure.
    Cc <- e0 + (emax - e0) * xmic / (xmic + ec50)
    Cc ~ add(addSd)
  })
}
