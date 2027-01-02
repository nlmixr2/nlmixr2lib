Zavyalova_2017_RA36 <- function() {
  description <- "Preclinical (rat). Two-compartment intravenous pharmacokinetic model for the anti-thrombin DNA aptamer RA-36, fit to 32P-radiotracer whole-blood data in Sprague-Dawley rats."
  reference <- "Zavyalova E, Samoylenkova N, Revishchin A, Turashev A, Gordeychuk I, Golovin A, Kopylov A, Pavlova G. The Evaluation of Pharmacodynamics and Pharmacokinetics of Anti-thrombin DNA Aptamer RA-36. Front Pharmacol. 2017;8:922. doi:10.3389/fphar.2017.00922."
  vignette <- "Zavyalova_2017_RA36"
  units <- list(time = "min", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "aptamer RA-36", units = "ug", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "aptamer RA-36", units = "ug", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "6 months",
    weight_range = "450-500 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "7.0 mg/kg single intravenous bolus (32P-labeled aptamer)",
    regions = "Russian Federation",
    notes = paste(
      "Pharmacokinetics from the blood-sampling arm: ten rats catheterized in the femoral vein,",
      "32P-labeled RA-36 injected 7.0 mg/kg IV bolus into the tail vein, blood sampled at",
      "1, 3, 5, 7, 10, 15, 20, 30, 40 min; the biexponential elimination fit (Figure 4A, Table 2)",
      "is from eight rats. A separate ten-rat arm gave tissue/organ uptake at 3 min (Figure 4B).",
      "Methods 'Experiments with Blood Sampling' and 'Pharmacokinetic Data Treatment'."
    )
  )

  ini({
    # Structural two-compartment IV parameters. The paper reports a biexponential fit
    # C = A*exp(-alpha*t) + B*exp(-beta*t) (Table 2, 'Pharmacokinetic Data Treatment')
    # with A = 59 ug/ml, B = 6.9 ug/ml, alpha = 0.70/min, beta = 0.030/min, and the
    # back-calculated micro-rate constants kel, k12, k21 plus V1. The model below is
    # parameterized in clearance form derived from those reported Table 2 values; it
    # reproduces A, B, alpha, beta exactly (see vignette 'Source trace').
    lcl <- fixed(log(0.21 * 110)); label("Clearance (mL/min)") # Table 2: kel 0.21/min x V1 110 mL = 23.1 mL/min; Table 2 reported Cl 22 mL/min (rounding)
    lvc <- fixed(log(110)); label("Central volume V1 (mL)") # Table 2 'V1, ml' = 110
    lq <- fixed(log(0.42 * 110)); label("Intercompartmental clearance (mL/min)") # Table 2: k12 0.42/min x V1 110 mL = 46.2 mL/min
    lvp <- fixed(log(0.42 * 110 / 0.10)); label("Peripheral volume V2 (mL)") # Table 2: k12 0.42 x V1 110 / k21 0.10 = 462 mL; gives Vss V1+V2 = 572 ~ Table 2 Vss 550; reported 'V2, ml' 750 is inconsistent with the micro-constants (see vignette Errata)
  })

  model({
    # Clearance-to-rate-constant conversion; reproduces the Table 2 micro-constants
    # kel = cl/vc = 0.21, k12 = q/vc = 0.42, k21 = q/vp = 0.10 (per min).
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Whole-blood concentration (Figure 4A). The pooled weighted (1/y^2)
    # least-squares fit reports no inter-individual or residual error model, so the
    # packaged model is the deterministic typical-value structure (see Errata).
    Cc <- central / vc
  })
}
