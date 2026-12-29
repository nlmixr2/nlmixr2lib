Goetz_2024_tumorsize_melanoma <- function() {
  description <- paste(
    "Stein bi-exponential (exponential growth and decay) tumour growth",
    "inhibition model of the sum of target-lesion diameters in melanoma",
    "patients treated with belvarafenib alone or with cobimetinib in Phase 1",
    "trials (Goetz 2024). There is no drug input: the growth and shrinkage",
    "rate constants are empirical per-patient quantities, and the paper",
    "summarised their individual estimates by BRAF or NRAS mutation and",
    "cobimetinib regimen. Typical values only; the inter-individual",
    "variances were not reported."
  )
  reference <- paste(
    "Goetz A, Shanahan F, Brooks L, Lin E, Mroue R, Dela Cruz D, Hunsaker T,",
    "Czech B, Dixit P, Segal U, Martin S, Foster SA, Gerosa L. Computational",
    "Modeling of Drug Response Identifies Mutant-Specific Constraints for Dosing",
    "panRAF and MEK Inhibitors in Melanoma. Cancers (Basel). 2024;16(16):2914.",
    "doi:10.3390/cancers16162914. Model code: GitHub lgerosa/panRAFi_MEKi_combo",
    "(commit f0c9efd, data/pk_models/tgi_model.cpp). Model form: Stein WD et al.",
    "Clin Cancer Res. 2011;17(4):907-917, doi:10.1158/1078-0432.CCR-10-1762.",
    sep = " "
  )
  vignette <- "Goetz_2024_belvarafenib_cobimetinib_melanoma"

  units <- list(
    time = "week",
    dosing = "n/a (no dose input; the belvarafenib and cobimetinib effect is absorbed into the empirical shrinkage rate kse)",
    concentration = "mm (the observable TS is the sum of target-lesion diameters, not a drug concentration)"
  )

  compartmentData <- list(
    growth = list(
      analyte = "tumour size, growing (treatment-resistant) fraction of the Stein decomposition",
      units = "mm",
      specimen = "tissue",
      verified = TRUE
    ),
    shrink = list(
      analyte = "tumour size, decaying (treatment-sensitive) fraction of the Stein decomposition",
      units = "mm",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 2L,
    disease_state = "Advanced BRAF- or NRAS-mutant melanoma",
    dose_range = "Belvarafenib monotherapy (400 or 450 mg BID) or belvarafenib with cobimetinib 20 mg QD or 20 mg QOD/TIW (Figure 7).",
    regions = "Republic of Korea (Institutional Review Board of Asan Medical Center).",
    notes = paste(
      "Goetz 2024 Section 2.11: a clinical tumour growth inhibition model fitted in",
      "NONMEM 7.5.0 to the tumour dynamics of patients treated in NCT03118817 and",
      "NCT03284502; the best model was the Stein bi-exponential. The deposited",
      "individual estimates (data/PK_variability/clinical_tgi_data.csv) cover 37",
      "melanoma patients in studies HM-RAFI-102 (16, belvarafenib monotherapy) and",
      "HM-RAFI-103 (21, belvarafenib with cobimetinib); 15 BRAF-mutant and 22",
      "NRAS-mutant. The paper prints no parameter values; the typical values are",
      "those of the authors' deposited mrgsolve code."
    )
  )

  ini({
    # Deposited mrgsolve code data/pk_models/tgi_model.cpp, [PARAM] block.
    lrbase <- log(65.1); label("Typical baseline sum of target-lesion diameters TS0 (mm)") # tgi_model.cpp TVBSL = 65.1
    lkge <- log(0.0130); label("Tumour growth rate constant KG (1/week)") # tgi_model.cpp TVKG = 0.0130
    lkse <- log(0.0346); label("Tumour shrinkage rate constant KS (1/week)") # tgi_model.cpp TVKS = 0.0346

    # DV = IPRED + sqrt(EPSVAL) * ADD with ADD ~ N(0, 1): EPSVAL is a variance.
    addSd <- 6.504; label("Additive residual error on the sum of diameters (mm)") # tgi_model.cpp EPSVAL = 42.3 (variance); sqrt(42.3) = 6.504
  })
  model({
    rbase <- exp(lrbase)
    kge <- exp(lkge)
    kse <- exp(lkse)

    # tgi_model.cpp, treatment start TT = 0:
    # TS(t) = BSL * (exp(KG * t) + exp(-KS * t) - 1), written as two exponential
    # sub-states sharing the initial condition BSL.
    d/dt(growth) <- kge * growth
    d/dt(shrink) <- -kse * shrink
    growth(0) <- rbase
    shrink(0) <- rbase

    TS <- growth + shrink - rbase

    TS ~ add(addSd)
  })
}
