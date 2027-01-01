Thuy_2026_azithromycin_intracellular_resistant <- function() {
  description <- paste0(
    "In vitro (THP-1 human macrophage infection model, azithromycin-resistant Salmonella Typhi). ",
    "Static-concentration sigmoid Emax PK/PD model for the INTRACELLULAR killing of ",
    "azithromycin-resistant (AzithR; MIC 96 to >256 mg/L, AcrB R717Q/R717L) S. Typhi by ",
    "azithromycin, pooled across eight isolates: Thuy 2026 Table 3 fit of the change in log10 ",
    "CFU/mL between 0 and 24 h (Delta log10 CFU) of intracellular bacteria against the EXTRACELLULAR ",
    "azithromycin concentration in mg/L (the AzithR curves are reported on an absolute mg/L axis, ",
    "not x MIC, because the isolate MICs are too high and varied to collapse the curves). The Hill ",
    "slope was fixed at 1, so E = Emin + (Emax - Emin) * C / (C + EC50): Emin = 3.54 log10 CFU/mL ",
    "(net growth at zero drug), Emax = -1.66 log10 CFU/mL (net kill at saturating drug) and EC50 = ",
    "11.71 mg/L (R^2 = 0.825). The static concentration where growth is just halted (Delta log10 ",
    "CFU = 0) is Cs = 24.55 mg/L extracellular, which the paper converts to an INTRACELLULAR Csi = ",
    "460.63 mg/L using the THP-1 accumulation curve (Thuy_2026_azithromycin_accumulation) - above ",
    "the azithromycin concentration reached in human white blood cells (114-146 mg/L), the ",
    "mechanistic basis for the clinical finding that AzithR typhoid fails azithromycin treatment. ",
    "There is no PK component and no ODE state; exposure enters through the covariate ",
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
    "Intracellular, AzithR S. Typhi isolates (n = 8) row."
  )
  vignette <- "Thuy_2026_azithromycin"

  units <- list(
    time = "h",
    dosing = "none (azithromycin exposure is supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in intracellular bacterial count)"
  )

  depends <- c("CONC_AZITHROMYCIN_MGL")

  covariateData <- list(
    CONC_AZITHROMYCIN_MGL = list(
      description = "Static extracellular azithromycin concentration in the THP-1 macrophage culture medium (total), the exposure driving the intracellular kill",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 exposed infected THP-1 macrophages to azithromycin from 0.4 to 128 mg/L for the ",
        "AzithR isolates for 24 h (Methods, Concentration- and time-dependent killing assays; 128 ",
        "mg/L was the maximum non-toxic concentration, Figure 1C). The medium concentration is ",
        "constant over the assay, so no PK ODE state is needed, and the Figure 3 x-axis is the ",
        "absolute concentration in mg/L (not x MIC). Set to 0 for the drug-free growth control, ",
        "where the sigmoid term vanishes and the prediction reduces to Emin."
      ),
      source_name = "extracellular azithromycin concentration (Thuy 2026 Figure 3 x-axis, mg/L)"
    )
  )

  population <- list(
    species = "in vitro (azithromycin-resistant Salmonella Typhi clinical isolates, THP-1 human macrophages)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = paste0(
      "Eight azithromycin-resistant Salmonella Typhi clinical isolates from Nepal carrying AcrB ",
      "R717L (ST1997, ST2004, ST2019, ST2098, ST2113, ST2124) or R717Q (ACT105-032, ACT105-033) ",
      "substitutions, MIC 96 to >256 mg/L (Supplementary Table 1); ACT105-032 and ACT105-033 are ",
      "from the ACT-South Asia trial"
    ),
    system = paste0(
      "THP-1 human macrophage infection model (ATCC TIB-202) infected with S. Typhi at MOI 10 for ",
      "45 min, extracellular bacteria killed with 100 ug/mL gentamicin, then exposed to azithromycin ",
      "0.4-128 mg/L; intracellular bacteria recovered by 0.05% Triton X-100 lysis and enumerated by ",
      "CFU at 0.5, 2, 4 and 24 h, three biological replicates per isolate"
    ),
    medium = "RPMI-1640 with 10% FBS, 1 mM sodium pyruvate, 2 mM GlutaMAX and 10 mM HEPES",
    disease_state = "in vitro model of intracellular azithromycin-resistant typhoid infection",
    regions = "Nepal (isolates); Viet Nam (Oxford University Clinical Research Unit)",
    notes = paste0(
      "Pooled intracellular AzithR fit (Thuy 2026 Table 3, n = 8 row; the combined curve of Figure ",
      "4B). Per-isolate fits (Table 3) span EC50 1.84-64.28 mg/L and Csi 162.31-959.78 mg/L, so the ",
      "pooled fit (R^2 = 0.825) averages a wide inter-isolate range; the per-isolate values are in ",
      "the vignette. One of five Thuy 2026 fits packaged together."
    )
  )

  ini({
    # =================================================================
    # Thuy 2026 Table 3, Intracellular, AzithR S. Typhi isolates (n = 8)
    # Sigmoid Emax (Hill slope fixed at 1) of the 24 h change in log10
    # CFU/mL against the absolute extracellular azithromycin
    # concentration in mg/L. GraphPad printed the three-parameter
    # logistic in log-concentration X: Y = Emin + (Emax - Emin)/(1 +
    # 10^(logEC50 - X)); with X = log10(conc) this is exactly Emin +
    # (Emax - Emin) * conc / (conc + EC50). Emin is the net growth at
    # zero drug and Emax the net kill at saturating drug; both are
    # signed log10 differences on the natural scale. EC50 is a positive
    # mg/L value carried as a log.
    e0 <- 3.54
    label("Change in log10 CFU/mL over 24 h at zero azithromycin, the net intracellular growth Emin (log10 CFU/mL)") # Thuy 2026 Table 3, Intracellular, n = 8, Emin = 3.54 (95% CI 3.23-3.85)
    emax <- -1.66
    label("Change in log10 CFU/mL over 24 h at saturating azithromycin, the maximal intracellular kill Emax (log10 CFU/mL)") # Thuy 2026 Table 3, Intracellular, n = 8, Emax = -1.66 (95% CI -1.98 to -1.34)
    lec50 <- log(11.71)
    label("Log extracellular azithromycin concentration giving half the maximal effect EC50 (mg/L)") # Thuy 2026 Table 3, Intracellular, n = 8, EC50 = 11.71 mg/L

    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0, not reported (log10 CFU/mL)") # Thuy 2026 Table 3: R^2 only (0.825), no residual error reported
  })

  model({
    ec50 <- exp(lec50)

    # Absolute extracellular azithromycin concentration in mg/L.
    conc <- CONC_AZITHROMYCIN_MGL

    # Sigmoid Emax with Hill slope fixed at 1 (Methods, Data analysis).
    # Cc is the SIGNED 24 h change in intracellular log10 CFU/mL: Emin at
    # zero exposure, approaching Emax at saturating exposure.
    Cc <- e0 + (emax - e0) * conc / (conc + ec50)
    Cc ~ add(addSd)
  })
}
