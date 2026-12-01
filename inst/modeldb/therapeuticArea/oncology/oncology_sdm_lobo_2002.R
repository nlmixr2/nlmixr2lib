oncology_sdm_lobo_2002 <- function() {
  description <- "Signal transduction model for delayed concentration effects on cancer cell growth"
  reference <- paste(
    "Lobo ED, Balthasar JP. Pharmacodynamic modeling of chemotherapeutic",
    "effects: application of a transit compartment model to characterize",
    "methotrexate effects in vitro. AAPS PharmSci. 2002;4(4):212-222.",
    "doi:10.1208/ps040442.",
    sep = " "
  )
  depends <- c("Cc", "tumor_vol0")
  units <- list(time = "h", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  # Values for lkng, ltau, lec50, and kmax are for methotrexate from Lobo 2002,
  # Table 2.  propErr and addErr are added as reasonable values though not from
  # Lobo 2002 where no value is apparent in the paper.
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    tumor_vol = list(analyte = "tumour_size", units = NA_character_, specimen = "tumor", verified = FALSE),
    transit1 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit2 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit3 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE),
    transit4 = list(analyte = "drug", units = NA_character_, specimen = "administration site", verified = FALSE)
  )

  ini({
    lkng <- log(0.02) ; label("Cell net growth rate (growth minus death) (1/h)")
    ltau <- log(34.1) ; label("Mean transit time of each transit compartment (h)")
    lec50 <- log(0.1) ; label("Drug concentration reducing the cell growth by 50% (ug/mL)")
    kmax <- 0.29 ; label("Maximum drug-related reduction in cell growth (1/h)")

    propSd_tumor_vol <- c(0, 0.3) ; label("Proportional residual error (fraction)")
    addSd_tumor_vol <- c(0, 50, 1000) ; label("Additive residual error; tumor volume units (not stated)")
  })
  model({
    # Cc is the drug concentration
    kng <- exp(lkng)
    tau <- exp(ltau)
    ec50 <- exp(lec50)

    drugEffectTumorVol <- kmax*Cc/(ec50 + Cc)

    tumor_vol(0) <- tumor_vol0
    d/dt(tumor_vol) <- kng*tumor_vol - transit4*tumor_vol
    d/dt(transit1) <- (drugEffectTumorVol - transit1)/tau
    d/dt(transit2) <- (transit1 - transit2)/tau
    d/dt(transit3) <- (transit2 - transit3)/tau
    d/dt(transit4) <- (transit3 - transit4)/tau
    tumor_vol ~ prop(propSd_tumor_vol) + add(addSd_tumor_vol)
  })
}
