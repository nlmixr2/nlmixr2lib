Deng_2018_geniposide_rat_60mgkg <- function() {
  description <- paste(
    "Preclinical (rat). PD-only Dayneka Type I indirect-response ODE model for",
    "articular-cavity microdialysate prostaglandin E2 (PGE2, pg/mL) in male",
    "Sprague-Dawley rats with Freund's complete adjuvant (FCA)-induced adjuvant",
    "arthritis (AA) receiving oral geniposide 60 mg/kg/day for 7 days",
    "(middle/optimal-dose group, n = 6; Deng 2018 Table 4). Driven by the",
    "measured joint-cavity dialysate geniposide concentration covariate",
    "CONC_GENIPOSIDE_NGML (ng/mL, converted inline to ug/mL to match IC50).",
    "Typical-value only: Table 4 summarizes per-rat Phoenix WinNonlin 6.4 fits",
    "as group mean +/- SD with no population IIV or residual error reported.",
    "Pharmacokinetics were summarized non-compartmentally (Table 3) and the",
    "absorption rate constant K01 of Equation 6 was not reported."
  )

  reference <- paste(
    "Deng R, Wang W, Wu H, Zhang Y, Wang W, Dai L, Zhang Z, Fu J, Li F.",
    "A Microdialysis in Adjuvant Arthritic Rats for",
    "Pharmacokinetics-Pharmacodynamics Modeling Study of Geniposide with",
    "Determination of Drug Concentration and Efficacy Levels in Dialysate.",
    "Molecules. 2018;23(5):987. doi:10.3390/molecules23050987"
  )

  vignette <- "Deng_2018_geniposide_rat"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by dialysate geniposide concentration covariate)",
    concentration = "pg/mL"
  )

  paper_specific_compartments <- c("pge2", "PGE2")

  covariateData <- list(
    CONC_GENIPOSIDE_NGML = list(
      description = "Unbound articular-cavity microdialysate geniposide concentration (ng/mL) driving inhibition of PGE2 production in Equation 8.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying unbound geniposide concentration sampled from knee-joint",
        "articular-cavity microdialysate (synovial extracellular fluid) by",
        "UHPLC-MS/MS (linear range 5-4000 ng/mL, Methods 4.2 and Results 2.1;",
        "probe flow rate 1 uL/min, 60 min intervals over 1-8 h post-dose on day 7).",
        "Corresponds to Cp in Equation 8; divided by 1000 inside model() to",
        "convert ng/mL to ug/mL (= mg/L) matching Table 4 IC50 units. In the",
        "60 mg/kg group, Table 3 reports Cmax = 469.258 +/- 37.999 ng/mL at",
        "Tmax = 2 h and AUC0-t = 1477.928 +/- 80.7 ng*h/mL. Set to 0 for a",
        "drug-free baseline (PGE2 remains at Kin / Kout)."
      ),
      source_name = "Cp"
    )
  )

  compartmentData <- list(
    pge2 = list(
      analyte = "prostaglandin E2",
      units = "pg/mL",
      specimen = "dialysate",
      verified = TRUE,
      notes = paste(
        "Articular-cavity microdialysate (knee-joint synovial extracellular fluid)",
        "PGE2 concentration in pg/mL (UHPLC-MS/MS linear range 100-10,000 pg/mL,",
        "Results 2.2; Figure 3). Initial condition pge2(0) = Kin / Kout =",
        "556.5 / 1.08 = 515.28 pg/mL."
      )
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "220 +/- 20 g",
    sex_female_pct = 0,
    disease_state = "Freund's complete adjuvant (FCA)-induced adjuvant arthritis (AA)",
    dose_range = "60 mg/kg/day oral geniposide for 7 days (intragastric gavage; middle/optimal-dose group)",
    regions = "China (Anhui University of Chinese Medicine, Hefei)",
    sampling_window = paste(
      "Joint-cavity microdialysis on day 7 of continuous gavage under 20%",
      "urethane anesthesia (0.6 mL/100 g IP), perfused with Ringer's solution",
      "at 1 uL/min; 1 h stabilization followed by hourly 60 uL dialysate",
      "samples over 1-8 h post-dose (in vivo probe relative loss ~40%, Figure 1)."
    ),
    notes = paste(
      "Six male SPF Sprague-Dawley rats in the 60 mg/kg middle-dose arm (36 rats",
      "total across 6 arms of n = 6: blank, AA model, Tripterygium wilfordii",
      "Hook F positive control 40 mg/kg, and geniposide 30, 60, and 120 mg/kg;",
      "Methods 4.3-4.5). Introduction identifies 60 mg/kg as the optimal oral",
      "dose in AA rats, and Results 2.5 reports a significant PGE2 reduction vs.",
      "the AA model group (p < 0.01). Table 4 reports group mean +/- SD (and SE)",
      "across the 6 individual Phoenix WinNonlin 6.4 fits and omits parameter",
      "units; ODE verification against Figures 2-5 establishes IC50 in ug/mL,",
      "Kin in pg/mL/h, and Kout in 1/h."
    )
  )

  ini({
    # Table 4 (60 mg/kg row): individual WinNonlin 6.4 fits (n = 6), mean +/- SD (SE).
    # Units are omitted in Table 4 and verified against Figures 2-5.
    lic50 <- log(2.62); label("Dialysate geniposide concentration giving half-maximal PGE2 inhibition, IC50 (ug/mL)") # Table 4, 60 mg/kg row: IC50 = 2.62 +/- 0.44 (SE 0.18); units verified as ug/mL against Figures 2-5
    lkin <- log(556.5); label("Zero-order articular-cavity PGE2 production rate, Kin (pg/mL/h)") # Table 4, 60 mg/kg row: Kin = 556.5* +/- 170.94 (SE 69.78); units verified as pg/mL/h against Figure 3
    lkout <- log(1.08); label("First-order articular-cavity PGE2 elimination rate constant, Kout (1/h)") # Table 4, 60 mg/kg row: Kout = 1.08 +/- 0.32 (SE 0.13); units verified as 1/h against Figure 3

    # Residual error model and magnitude are not reported in the paper; held at 0.
    addSd_PGE2 <- fixed(0); label("Additive residual SD on dialysate PGE2 concentration; not reported (pg/mL)") # Table 4: no residual-error row reported
  })

  model({
    # 1. Derived covariate terms
    # Convert driving dialysate geniposide concentration from ng/mL (Figure 2,
    # Table 3) to ug/mL (= mg/L) to match Table 4 IC50; clamp non-negative.
    cp_ge_ugml <- max(CONC_GENIPOSIDE_NGML, 0) / 1000

    # 2. Structural parameters (typical-value only; no IIV reported)
    ic50 <- exp(lic50)
    kin <- exp(lkin)
    kout <- exp(lkout)

    # 3. Indirect-response ODE (Deng 2018 Equation 8; Dayneka Type I, Imax = 1)
    # Source prints dR/dT = Kin(1 - (Cp/Cp + IC50)) - Kout * R (missing outer
    # parentheses around Cp + IC50).
    d/dt(pge2) <- kin * (1 - cp_ge_ugml / (cp_ge_ugml + ic50)) - kout * pge2
    pge2(0) <- kin / kout

    # 4. Observation and residual error
    PGE2 <- pge2
    PGE2 ~ add(addSd_PGE2)
  })
}
