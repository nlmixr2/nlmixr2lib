Sarem_2014_cyclosporine <- function() {
  description <- "Two-compartment population PK model for cyclosporine in pediatric hematopoietic stem cell transplantation recipients given intravenous (2-h infusion) and oral (suspension or capsule) cyclosporine twice daily (Sarem 2014 final covariate model, Model 1). First-order absorption with a lag time and estimated oral bioavailability; allometric weight scaling (fixed exponents 0.75 on CL and 1 on Vc), age and alkaline phosphatase effects on CL, age on Vc, linear weight on Q, and time post transplantation, dosage form and age effects on the lag time. Combined additive and proportional residual error on whole-blood concentrations."
  reference <- "Sarem S, Li J, Barriere O, Litalien C, Theoret Y, Lapeyraque AL, Nekka F. Bayesian approach for the estimation of cyclosporine area under the curve using limited sampling strategies in pediatric hematopoietic stem cell transplantation. Theor Biol Med Model. 2014;11:39. doi:10.1186/1742-4682-11-39"
  vignette <- "Sarem_2014_cyclosporine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "cyclosporine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "cyclosporine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Weight at the PK profile. Allometric scaling of CL (exponent 0.75) and Vc (exponent 1) and a linear effect on Q, all centred at 36.1 kg (Table 5 footnote equations).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age at the PK profile date",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL and Vc centred at 11.82 years; linear effect on the absorption lag time centred at 11.82 years (Table 5 footnote equations).",
      source_name = "AG"
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on CL centred at 99 U/L (Table 5 footnote equation for CL).",
      source_name = "AP"
    ),
    POD = list(
      description = "Time post transplantation",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "The paper's TPT is entered into the lag-time equation as exp(THETA(8) * (TPT - 3.71)). The paper does not state the unit of TPT in the equation; 3.71 is read as WEEKS (the pooled median of the 62 profiles lies between the IV median 0.13 months = 0.6 weeks and the PO median 1.28 months = 5.5 weeks, as WT 36.1 kg, AG 11.82 years and AP 99 U/L are pooled medians of the Table 1 IV and PO columns), so the model converts POD (days) to weeks as POD / 7.",
      source_name = "TPT"
    ),
    FORM_CYCLOSPORINE_SUSP = list(
      description = "Oral cyclosporine dosage form: 1 = oral suspension, 0 = capsule",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (capsule)",
      notes = "Enters the lag time only, as (1 + THETA(9)) with THETA(9) = -0.39 for suspension and -0.022 for capsule (Table 5). Irrelevant for intravenous doses, which carry no lag.",
      source_name = "FORM"
    )
  )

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
    notes = "Retrospective, August 2009 to August 2010. 19 patients contributed IV profiles (10 male / 9 female) and 20 contributed PO profiles (12 male / 8 female); 18 had both. Whole-blood cyclosporine by ARCHITECT i2000SR immunoassay (LLOQ 30 ng/mL). Baseline characteristics in Sarem 2014 Table 1."
  )

  ini({
    # Final covariate model (Model 1), Sarem 2014 Appendix Table 5, at the
    # reference subject WT 36.1 kg, AGE 11.82 years, ALP 99 U/L, TPT 3.71 weeks.
    lcl <- log(15.66); label("Clearance CL at the reference subject (L/h)") # Table 5 theta1 = 15.66
    lvc <- log(36.68); label("Central volume of distribution Vc at the reference subject (L)") # Table 5 theta2 = 36.68
    lq <- log(14.71); label("Inter-compartmental clearance Q at 36.1 kg (L/h)") # Table 5 theta3 = 14.71
    lvp <- log(105); label("Peripheral volume of distribution Vp (L)") # Table 5 theta4 = 105
    lka <- log(0.8); label("First-order absorption rate constant Ka (1/h)") # Table 5 theta5 = 0.8
    ltlag <- log(0.46); label("Absorption lag time before the dosage-form factor (h)") # Table 5 theta6 = 0.46
    lfdepot <- log(0.59); label("Oral bioavailability F (fraction)") # Table 5 theta7 = 0.59

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on CL (unitless)") # Table 5 CL equation (WT/36.1)**0.75; Results 'powers of 3/4 and 1'
    cov_wt_vc <- fixed(1); label("Allometric exponent of weight on Vc (unitless)") # Table 5 Vc equation (WT/36.1)
    cov_age_cl <- -0.32; label("Power exponent of age on CL (unitless)") # Table 5 theta10 = -0.32
    cov_alp_cl <- 0.0017; label("Linear effect of alkaline phosphatase on CL (L/U)") # Table 5 theta11 = 0.0017
    cov_age_vc <- -0.39; label("Power exponent of age on Vc (unitless)") # Table 5 theta13 = -0.39
    cov_wt_q <- 0.023; label("Linear effect of weight on Q (1/kg)") # Table 5 theta12 = 0.023
    cov_pod_tlag <- 0.005; label("Exponential effect of time post transplantation on the lag time (1/week)") # Table 5 theta8 = 0.005
    cov_form_susp_tlag <- -0.39; label("Fractional change in lag time for the oral suspension (fraction)") # Table 5 theta9 = -0.39 for suspension
    cov_form_cap_tlag <- -0.022; label("Fractional change in lag time for the capsule (fraction)") # Table 5 theta9 = -0.022 for capsule
    cov_age_tlag <- -0.014; label("Linear effect of age on the lag time (1/year)") # Table 5 theta14 = -0.014

    # IIV: Table 5 'Inter-individual variability %' read as CV%, omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.17^2) # Table 5 CL IIV 17 %: log(1 + 0.17^2)
    etalvc ~ log(1 + 0.02^2) # Table 5 Vc IIV 2 %: log(1 + 0.02^2)
    etalq ~ log(1 + 0.55^2) # Table 5 Q IIV 55 %: log(1 + 0.55^2)
    etalka ~ log(1 + 0.72^2) # Table 5 KA IIV 72 %: log(1 + 0.72^2)
    etalfdepot ~ log(1 + 0.30^2) # Table 5 F IIV 30 %: log(1 + 0.30^2)

    propSd <- 0.16; label("Proportional residual error (fraction)") # Table 5 residual error Prop. 16
    addSd <- 19; label("Additive residual error (ng/mL)") # Table 5 residual error Add. 19 ng/mL
  })
  model({
    # Time post transplantation in weeks (see covariateData$POD notes).
    tpt_wk <- POD / 7

    cl <- exp(lcl + etalcl) * (WT / 36.1)^cov_wt_cl * (AGE / 11.82)^cov_age_cl * (1 + cov_alp_cl * (ALP - 99))
    vc <- exp(lvc + etalvc) * (WT / 36.1)^cov_wt_vc * (AGE / 11.82)^cov_age_vc
    q <- exp(lq + etalq) * (1 + cov_wt_q * (WT - 36.1))
    vp <- exp(lvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag) * exp(cov_pod_tlag * (tpt_wk - 3.71)) *
      (1 + cov_form_susp_tlag * FORM_CYCLOSPORINE_SUSP + cov_form_cap_tlag * (1 - FORM_CYCLOSPORINE_SUSP)) *
      (1 + cov_age_tlag * (AGE - 11.82))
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
    Cc ~ add(addSd) + prop(propSd)
  })
}
