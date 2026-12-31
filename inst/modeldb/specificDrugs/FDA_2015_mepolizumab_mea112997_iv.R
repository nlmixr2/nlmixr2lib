FDA_2015_mepolizumab_mea112997_iv <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous mepolizumab (75, 250,",
    "or 750 mg IV every 4 weeks) in adults and adolescents with severe",
    "uncontrolled refractory eosinophilic asthma from Phase 2b/3 Study",
    "MEA112997 (DREAM; n = 443, 1193 plasma concentrations), with estimated",
    "body-weight power exponents on CL and Vc and inter-individual variability",
    "on CL, Vc, and Vp; residual error was not printed in the review",
    "(FDA BLA 125526 ORIG-1 Clinical Pharmacology Review, 2015; sponsor",
    "GlaxoSmithKline CSR MEA112997 Table 14.02)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology,",
    "Division of Pharmacometrics. Clinical Pharmacology Review (Pediatric",
    "Clinical Pharmacology Review, PREA): BLA 125526 ORIG-1 (Nucala /",
    "mepolizumab, add-on maintenance treatment for severe eosinophilic asthma).",
    "Reference ID 3787583; signed 2015-07-05; decision date 2015-11-04.",
    "Appendix Section 4.1.8, Table 4.17 (sponsor GlaxoSmithKline Phase 2b/3",
    "Study MEA112997 / DREAM; CSR MEA112997 page 1522, Table 14.02). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/125526%20mepolizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power model centred on 70 kg with estimated exponents on CL (0.685)",
        "and Vc / V1 (0.626) (Appendix Section 4.1.8, Table 4.17, p. 70 /",
        "PDF p. 66). Weight quartile range from Figure 4.18 (p. 71 / PDF p. 67):",
        "44-162 kg (quartiles: 44-65, 65-78, 78-91, 91-162 kg)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 443L,
    n_studies = 1L,
    age_range = "Adults plus 1 adolescent (15 years, 250 mg IV arm)",
    weight_range = "44-162 kg (quartiles: 44-65, 65-78, 78-91, 91-162 kg; Figure 4.18)",
    weight_median = "78 kg (median cut-point between Q2 and Q3 in Figure 4.18)",
    disease_state = "Severe uncontrolled refractory eosinophilic asthma",
    dose_range = "75, 250, or 750 mg IV every 4 weeks for 48 weeks (13 doses)",
    notes = paste(
      "Phase 2b/3 dose-ranging Study MEA112997 (DREAM); 443 active-arm",
      "subjects (148 at 75 mg, 147 at 250 mg, 148 at 750 mg) contributed 1193",
      "plasma mepolizumab concentrations (1-3 samples per subject; 345/443",
      "had 3 samples; 27 observations excluded for data entry error). Fitted",
      "by sponsor GlaxoSmithKline (CSR MEA112997 Table 14.02). Residual error",
      "variance was not reported in Table 4.17 of the FDA review."
    )
  )

  ini({
    # Structural parameters for a typical 70 kg subject (Appendix Table 4.17, p. 70 / PDF p. 66)
    lcl <- log(0.232); label("Clearance CL for a 70 kg subject (L/day)")               # Table 4.17 'CL (L/day)' 0.232 (95% CI 0.226-0.240)
    lvc <- log(3.21);  label("Central volume of distribution V1 for a 70 kg subject (L)") # Table 4.17 'V1 (L)' 3.21 (95% CI 3.10-3.32)
    lq  <- log(0.541); label("Inter-compartmental clearance Q (L/day)")                 # Table 4.17 'Q (L/Day)' 0.541 (95% CI 0.385-0.697)
    lvp <- log(2.21);  label("Peripheral volume of distribution V2 (L)")                # Table 4.17 'V2 (L)' 2.21 (95% CI 2.05-2.37)

    # Estimated body-weight power exponents on CL and V1 (Table 4.17)
    cov_wt_cl <- 0.685; label("Power exponent of body weight on CL (unitless)") # Table 4.17 'CL ~ WT exponent' 0.685 (95% CI 0.572-0.798)
    cov_wt_vc <- 0.626; label("Power exponent of body weight on V1 (unitless)") # Table 4.17 'V1 ~ WT exponent' 0.626 (95% CI 0.493-0.759)

    # Inter-individual variability variances (Table 4.17; prose p. 70 notes 26% CV on CL)
    etalcl ~ 0.0671 # Table 4.17 'IIV (CL)' 0.0671 (95% CI 0.0450-0.0892; sqrt(0.0671) = 25.9%)
    etalvc ~ 0.0815 # Table 4.17 'IIV (V1)' 0.0815 (95% CI 0.0448-0.1181)
    etalvp ~ 0.0858 # Table 4.17 'IIV (V2)' 0.0858 (95% CI 0.0482-0.1234)
    # Residual error not printed in FDA review Table 4.17; omitted rather than fabricated
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
  })
}
