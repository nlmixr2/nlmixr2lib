Thuy_2026_azithromycin_accumulation <- function() {
  description <- paste0(
    "In vitro (THP-1 human macrophages). One-phase exponential-association model for the ",
    "accumulation of azithromycin inside THP-1 macrophages after 24 h as a function of the ",
    "extracellular concentration: Thuy 2026 Figure 1D / Table 1, intracellular concentration = ",
    "Ymax * (1 - exp(-k * extracellular)). Azithromycin accumulates intracellularly to 20-72 fold ",
    "the extracellular level, and this curve is what the paper uses to convert the extracellular ",
    "EC50 and static concentration of its killing models into the intracellular EC50i and Csi ",
    "quoted in Tables 2 and 3. The observation is the 24 h intracellular azithromycin concentration ",
    "(mg/L); there is no PK time course and no ODE state, so the extracellular concentration enters ",
    "through the covariate CONC_AZITHROMYCIN_MGL. IMPORTANT: Thuy 2026 reports the fitted Ymax and ",
    "k only on the graph of Figure 1D, which is not on disk, so the packaged Ymax = 4090 mg/L and ",
    "k = 0.004867 L/mg are a maintainer least-squares refit of the four 24 h data points of Table 1 ",
    "(residual SE 15.4 mg/L); the refit reproduces the printed intracellular EC50i values of ",
    "Tables 2-3 and Supplementary Table 2 to within about 6%, and its low-concentration slope ",
    "Ymax * k = 19.9 matches the near-constant intracellular/extracellular ratio of the EC50 ",
    "conversion. One of five sibling fits from Thuy 2026 sharing the vignette Thuy_2026_azithromycin."
  )
  reference <- paste0(
    "Thuy NTT, Pham DT, Higginson EE, Karkey A, Baker S, et al. Determining intracellular and ",
    "extracellular activities of azithromycin against azithromycin-resistant Salmonella Typhi and ",
    "their association with clinical treatment responses. EBioMedicine. 2026. ",
    "doi:10.1016/j.ebiom.2026.106447. PMCID: PMC13524848. ",
    "Model equation: Methods, Measurement of azithromycin accumulation (one-phase exponential ",
    "association, Y = Ymax * (1 - exp(-k * X))); Figure 1D. Data: Table 1, 24 h column."
  )
  vignette <- "Thuy_2026_azithromycin"

  units <- list(
    time = "h",
    dosing = "none (extracellular azithromycin concentration is supplied as a covariate)",
    concentration = "mg/L (observation: 24 h intracellular azithromycin concentration)"
  )

  depends <- c("CONC_AZITHROMYCIN_MGL")

  # Ymax and k parameterise this paper's own THP-1 accumulation curve and
  # are used by no other model, so they are declared paper-specific.
  paper_specific_parameters <- c("lcoef_accumulation_concentration")

  covariateData <- list(
    CONC_AZITHROMYCIN_MGL = list(
      description = "Static extracellular (initial medium) azithromycin concentration, the input of the accumulation curve",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Thuy 2026 Table 1 incubated THP-1 macrophages with extracellular azithromycin at 0.4, 8, 16 ",
        "and 128 mg/L and measured the intracellular concentration by LC-MS/MS over 24 h (the ",
        "intracellular value uses an average macrophage volume of 4989.9 um^3). This is the ",
        "x-axis of Figure 1D. Must be non-negative; at 0 the predicted intracellular concentration ",
        "is 0."
      ),
      source_name = "initial extracellular concentration (Thuy 2026 Table 1 row header; Figure 1D x-axis)"
    )
  )

  population <- list(
    species = "in vitro (THP-1 human macrophages)",
    n_subjects = 3L,
    n_studies = 1L,
    organism = "THP-1 human macrophages (ATCC TIB-202), uninfected, for azithromycin uptake quantification",
    system = paste0(
      "THP-1 macrophages incubated with azithromycin at 0.4, 8, 16 and 128 mg/L; intracellular ",
      "azithromycin measured by LC-MS/MS in cell lysate at 0.5, 2, 4 and 24 h and converted to a ",
      "concentration using the total cell volume (number of cells times the average macrophage ",
      "volume 4989.9 um^3). Means of three replicates (Table 1)"
    ),
    medium = "RPMI-1640 with 10% FBS, 1 mM sodium pyruvate, 2 mM GlutaMAX and 10 mM HEPES",
    disease_state = "in vitro accumulation assay (uninfected macrophages)",
    regions = "Viet Nam (Oxford University Clinical Research Unit)",
    notes = paste0(
      "At 24 h the intracellular concentration was 26.61 mg/L at 0.4 mg/L extracellular (72-fold), ",
      "and about 20-fold at 8, 16 and 128 mg/L (146.15, 311.38 and 1896.32 mg/L; Table 1). The ",
      "accumulation model links the extracellular-concentration killing models ",
      "(Thuy_2026_azithromycin_{intracellular,extracellular}_{susceptible,resistant}) to the ",
      "intracellular azithromycin levels compared against human white-blood-cell concentrations in ",
      "the paper's clinical interpretation. One of five Thuy 2026 fits packaged together."
    )
  )

  ini({
    # =================================================================
    # Thuy 2026 one-phase exponential association, 24 h accumulation
    #   intracellular = Ymax * (1 - exp(-k * extracellular))
    # (Methods, Measurement of azithromycin accumulation; Figure 1D).
    # Ymax and k are NOT printed in the text or supplement -- Thuy 2026
    # gives them only on the Figure 1D graph, which is not on disk. The
    # values below are a maintainer nls() refit of the four 24 h points
    # of Table 1 (0.4 -> 26.61, 8 -> 146.15, 16 -> 311.38, 128 ->
    # 1896.32 mg/L); residual SE 15.4 mg/L. The refit is validated in
    # the vignette against the printed intracellular EC50i of Tables 2-3
    # and Supplementary Table 2 (reproduced within about 6%). Both are
    # positive and carried as logs.
    lemax_accumulation <- log(4090)
    label("Log maximal intracellular azithromycin concentration at saturating extracellular drug Ymax (mg/L)") # Thuy 2026 Figure 1D (maintainer refit of Table 1, 24 h): Ymax = 4090 mg/L
    lcoef_accumulation_concentration <- log(0.004867)
    label("Log accumulation rate constant k of the exponential-association curve (L/mg)") # Thuy 2026 Figure 1D (maintainer refit of Table 1, 24 h): k = 0.004867 L/mg

    # Table 1 reports replicate SDs, not a residual SD for the fitted
    # curve, so the residual SD is held at zero for typical-value
    # simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h intracellular concentration; 0, not reported (mg/L)") # Thuy 2026 Figure 1D: no residual SD reported for the fitted curve
  })

  model({
    emax_accumulation <- exp(lemax_accumulation)
    k <- exp(lcoef_accumulation_concentration)

    # Extracellular (initial medium) azithromycin concentration in mg/L.
    conc <- CONC_AZITHROMYCIN_MGL

    # One-phase exponential association (Methods): the 24 h intracellular
    # azithromycin concentration rises from 0 at zero extracellular drug
    # toward Ymax at saturating extracellular drug.
    Cc <- emax_accumulation * (1 - exp(-k * conc))
    Cc ~ add(addSd)
  })
}
