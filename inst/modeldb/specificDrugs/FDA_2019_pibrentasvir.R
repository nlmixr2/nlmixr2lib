FDA_2019_pibrentasvir <- function() {
  description <- "Two-compartment population PK model with absorption lag time, first-order absorption, and linear elimination for oral pibrentasvir (co-administered with glecaprevir as Mavyret 300/120 mg once daily with food) in adolescents aged 12 to <18 years with chronic hepatitis C virus infection (Study M16-123 / DORA Part 1). Fitted independently by the FDA Office of Clinical Pharmacology review team (NDA 209394 SUPPL-6, 2019), extending the applicant's one-compartment model by adding a peripheral compartment (OFV drop of 22 units). The absorption rate constant is parameterized as a multiple of each subject's elimination rate constant (ka = karatio * CL/Vc) to avoid flip-flop kinetics. No covariates were retained. Time is in days."
  reference <- "U.S. Food and Drug Administration (FDA), Office of Clinical Pharmacology Review, NDA 209394 SUPPL-6 (MAVYRET, glecaprevir/pibrentasvir), Pediatric Efficacy Supplement (Reference ID 4412022; signed 2019-03-29; decision date 2019-04-30). https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/209394S6%20mavyret%20clinpharm%20prea.pdf"
  vignette <- "FDA_2019_glecaprevir_pibrentasvir"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "pibrentasvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pibrentasvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pibrentasvir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Evaluated graphically against individual CL/F in Figure 3 (p. 12) and confirmed not to be a significant covariate within the observed adolescent data (Key Review Issue 2, p. 6; Section 3.3, p. 11-12).",
      source_name = "WTKG"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Evaluated graphically against individual CL/F in Figure 3 (p. 12); no trend observed (Section 3.3, p. 11-12).",
      source_name = "AGE"
    ),
    RACE_JAPANESE = list(
      description = "Japanese heritage indicator",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated graphically against individual CL/F in Figure 3 (p. 12; JPN = 0 non-Japanese, JPN = 1 Japanese); difference in pibrentasvir exposure between Japanese and non-Japanese adolescents was not significant in the review team's model (Section 3.3, p. 11-12).",
      source_name = "JPN"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    age_range = "12-17 years",
    age_median = "14 years",
    disease_state = "Chronic hepatitis C virus (HCV) infection, genotypes 1-6 (mostly GT1a 51% and GT1b 28%); no cirrhosis.",
    dose_range = "300 mg glecaprevir / 120 mg pibrentasvir (three 100/40 mg tablets) orally once daily with food for 8, 12, or 16 weeks.",
    notes = "Study M16-123 (DORA Part 1, Cohort 1): 48 adolescents enrolled, 47 dosed and included in the popPK analysis (74.5% White; 3 subjects [6%] weighed <45 kg, the protocol minimum; includes Japanese and non-Japanese adolescents; Section 3 Results, p. 4). Intensive PK samples at Week 2 (pre-dose, 2, 4, 6, 12 h) from 14 subjects (3 subjects at one site excluded from intensive PK due to IV-line dilution) plus sparse PK samples (Day 1 at 4 h; Weeks 4, 8, 12, or 16; additional Week 2 pre-dose, 2, and 4 h in Japanese adolescents) from all 47 subjects. Parameter estimates are bootstrap medians (95% CI) from the FDA review team's independent 2-compartment analysis (Section 3.3, Table 3, p. 10)."
  )

  ini({
    # Structural parameters (bootstrap medians from FDA review team's independent 2-compartment analysis)
    lcl <- log(2240); label("Apparent clearance CL/F (L/day)") # Section 3.3, Table 3, p. 10: CL/F = 2240 L/day (95% CI: 1702, 2870)
    lvc <- log(372); label("Apparent central volume Vc/F (L)") # Section 3.3, Table 3, p. 10: Vc/F = 372 L (95% CI: 269, 537)
    lvp <- log(3710); label("Apparent peripheral volume Vp/F (L)") # Section 3.3, Table 3, p. 10: Vp/F = 3710 L (95% CI: 1083, 6397)
    lq <- log(1040); label("Apparent intercompartmental clearance Q/F (L/day)") # Section 3.3, Table 3, p. 10: Q/F = 1040 L/day (95% CI: 789, 1351)
    lkaratio <- log(1.07); label("Ratio of absorption rate ka to elimination rate CL/Vc (unitless)") # Section 3.3, Table 3, p. 10: Absorption factor = 1.07 (95% CI: 0.53, 2.61); Section 3-2, p. 7: ka parameterized as a multiple of K = CL/V2
    ltlag <- log(0.07); label("Absorption lag time ALAG (day)") # Section 3.3, Table 3, p. 10: ALAG = 0.070 days (95% CI: 0.06, 0.08)

    # Inter-individual variability (variances; no covariance reported in Table 3)
    etalcl ~ 0.21 # Section 3.3, Table 3, p. 10: 'Variance on CL/F' = 0.21 (95% CI: 0.14, 0.33)
    etalvc ~ 0.22 # Section 3.3, Table 3, p. 10: 'Variance on Vc/F' = 0.22 (95% CI: 0.13, 0.36)

    # Residual error: Table 3 prints Proportional error (%) = 24.9 (95% CI: 11.0, 41.1)
    propSd <- 0.249; label("Proportional residual error (fraction)") # Section 3.3, Table 3, p. 10: Proportional error (%) = 24.9 (95% CI: 11.0, 41.1)
  })

  model({
    # Individual pharmacokinetic parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    karatio <- exp(lkaratio)
    tlag <- exp(ltlag)

    # Micro-constants; absorption rate tied to individual elimination rate to prevent flip-flop
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    ka <- karatio * kel

    # ODE system (two-compartment with first-order absorption and lag time)
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # mg / L = ug/mL; multiply by 1000 for ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
