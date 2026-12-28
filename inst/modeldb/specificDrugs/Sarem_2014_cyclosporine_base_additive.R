Sarem_2014_cyclosporine_base_additive <- function() {
  description <- "Two-compartment population PK structural model (no covariates) for cyclosporine in pediatric hematopoietic stem cell transplantation recipients given intravenous (2-h infusion) and oral cyclosporine twice daily, with additive residual error (Sarem 2014 Model 6). First-order absorption with a lag time and estimated oral bioavailability; the Vc random effect is the CL random effect scaled by a factor; correlated CL and Q random effects. The authors selected this model as the best for Bayesian limited-sampling AUC prediction of oral profiles."
  reference <- "Sarem S, Li J, Barriere O, Litalien C, Theoret Y, Lapeyraque AL, Nekka F. Bayesian approach for the estimation of cyclosporine area under the curve using limited sampling strategies in pediatric hematopoietic stem cell transplantation. Theor Biol Med Model. 2014;11:39. doi:10.1186/1742-4682-11-39"
  vignette <- "Sarem_2014_cyclosporine"
  paper_specific_parameters <- c("sd_ratio_vc")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    n_profiles = "62 steady-state profiles (23 intravenous, 39 oral)",
    age_range = "0.5-18.2 years at transplantation; 1-18.3 years at the PK profile",
    age_median = "10.4 years (IV profiles), 11.9 years (PO profiles) at the PK profile",
    weight_range = "8-83 kg",
    weight_median = "33 kg (IV profiles), 38 kg (PO profiles)",
    sex_female_pct = NA_real_,
    disease_state = "Pediatric hematopoietic stem cell transplantation (sibling or unrelated donor); cyclosporine for graft-versus-host disease prophylaxis.",
    dose_range = "Intravenous 2-h infusion twice daily, median 2.5 (1-3.2) mg/kg/day; oral suspension or capsule twice daily, median 4.2 (1-8.3) mg/kg/day; doses adjusted to institutional AUC0-12h targets.",
    regions = "Canada (Centre Hospitalier Universitaire Sainte-Justine, Montreal)",
    notes = "Same 62-profile data set as the final covariate model Sarem_2014_cyclosporine. Baseline characteristics in Sarem 2014 Table 1."
  )

  ini({
    # Structural model with additive residual error (Model 6), Sarem 2014
    # Appendix Table 4, right-hand block. No covariates.
    lcl <- log(14.49); label("Clearance CL (L/h)") # Table 4 additive, CL = 14.49
    lvc <- log(24.91); label("Central volume of distribution Vc (L)") # Table 4 additive, Vc = 24.91
    lq <- log(13.14); label("Inter-compartmental clearance Q (L/h)") # Table 4 additive, Q = 13.14
    lvp <- log(86.15); label("Peripheral volume of distribution Vp (L)") # Table 4 additive, Vp = 86.15
    lka <- log(0.58); label("First-order absorption rate constant Ka (1/h)") # Table 4 additive, KA = 0.58
    ltlag <- log(0.39); label("Absorption lag time (h)") # Table 4 additive, ALAG = 0.39
    lfdepot <- log(0.61); label("Oral bioavailability F (fraction)") # Table 4 additive, F = 0.61
    sd_ratio_vc <- 1.02; label("Scale factor of the CL random effect giving the Vc random effect (unitless)") # Table 4 additive, theta8 = 1.02; footnote IIV(Vc) = IIV(CL) x theta8

    # IIV: 'Inter-individual variability %' read as CV%, omega^2 = log(1 + CV^2);
    # the 'Cov (CL, Q)' entry 48 read as a correlation of 0.48.
    etalcl + etalq ~ c(0.0974896, 0.124777, 0.693147) # Table 4 additive: CL 32 %, Q 100 %, Cov (CL, Q) 48
    etalka ~ log(1 + 0.75^2) # Table 4 additive, KA IIV 75 %
    etalfdepot ~ log(1 + 0.29^2) # Table 4 additive, F IIV 29 %

    addSd <- 100; label("Additive residual error (ng/mL)") # Table 4 additive, residual error Add. 100 ng/mL
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + sd_ratio_vc * etalcl)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + etalfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg and Vc in L give mg/L; x 1000 for ng/mL (whole blood).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
