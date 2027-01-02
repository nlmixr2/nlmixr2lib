Zdolsek_2022_albumin <- function() {
  description <- paste(
    "One-compartment population kinetic model of the EXCESS plasma albumin",
    "after an intravenous infusion of 3 mL/kg of 20% albumin over 30 min in",
    "70 adults (healthy volunteers, post-burn patients, patients during",
    "surgery with minor or with major hemorrhage, and postoperative",
    "patients). The infused albumin mass is distributed in a volume Vc and",
    "eliminated by two parallel first-order routes: capillary leakage (kb)",
    "and the known losses with hemorrhage and blood sampling (kbleed), the",
    "latter collected in a cumulative blood-loss compartment. Ongoing",
    "surgery with major hemorrhage multiplies kb by exp(1.38). Final model",
    "(analysis No. 4): the observation is the rise of plasma albumin above",
    "baseline corrected for Hb-derived plasma dilution and for the",
    "bleeding-induced change in blood volume. Fitted in Phoenix NLME (FOCE",
    "ELS); between-subject and residual variances were not published, so",
    "the model is typical-value only with the additive residual SD fixed",
    "at 0."
  )
  reference <- "Zdolsek M, Wuethrich PY, Gunnstrom M, Zdolsek JH, Hasselgren E, Beilstein CM, Engel D, Hahn RG. Plasma disappearance rate of albumin when infused as a 20% solution. Crit Care. 2022;26:104. doi:10.1186/s13054-022-03979-1. PMID 35410365; PMC9003982."
  vignette <- "Zdolsek_2022_albumin"
  units <- list(time = "min", dosing = "g", concentration = "g/L")

  # The model describes only the infused (excess) albumin mass on top of the
  # pre-existing intravascular albumin; baseline albumin is not a state
  # (Methods, 'Kinetic model').
  compartmentData <- list(
    central = list(
      analyte = "infused (excess) albumin",
      units = "g",
      specimen = "plasma",
      verified = TRUE
    ),
    blood_loss = list(
      analyte = "infused (excess) albumin",
      units = "g",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    SURG_MAJOR_HEMORRHAGE = list(
      description = "Ongoing surgery with major hemorrhage (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteers, post-burn patients, surgery with minor hemorrhage, postoperative patients)",
      notes = "1 for the 10 patients studied during open radical cystectomy with pelvic lymph node dissection and urinary diversion (blood loss median 940 mL, range 640-1840 mL; Table 1); 0 for the other 60 subjects. Exponential effect on the capillary-leakage rate constant: kb = tvkb * exp(1.38 * covariate) (Methods equation for kb in a specific group; Table 2 analysis No. 4).",
      source_name = "Grp 4"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 4L,
    n_observations = 1033L,
    age_range = "Adults; group means 31-66 years (Table 1)",
    weight_range = "Group means 72-95 kg (Table 1)",
    sex_female_pct = 32.9,
    race_ethnicity = "Not reported.",
    disease_state = "Healthy volunteers (n = 15), post-burn patients about one week after a 7-48% TBSA burn (n = 15), patients during elective surgery with minor blood loss (n = 15), patients during open radical cystectomy with major blood loss (n = 10) and patients on the morning after open abdominal cancer surgery (n = 15).",
    dose_range = "3 mL/kg of 20% albumin (0.6 g/kg; 27-78 g) infused at a constant rate over 30 min.",
    regions = "Not stated in this paper; pooled from four earlier studies (references 9-12 of the paper).",
    notes = "Females/males 23/47 (Table 1). Blood sampled at 0, 10, 20, 30, 40, 50, 60, 75, 90, 120, 150, 180, 210, 240 and 300 min (no 210-min sample in the major-hemorrhage group); 1033 paired plasma albumin and blood Hb measurements (Results, 'Kinetic analyses'). Age, body weight, baseline plasma albumin, inflammation and the postoperative setting were tested and not retained as covariates (Results, 'Final model')."
  )

  ini({
    # Table 2, analysis No. 4 ('Plasma dilution corrected for bleeding-induced
    # changes in distribution volume'), the final model (Results, 'Final model').
    # The Table 2 'CV%' column is the relative standard error of each estimate
    # (it equals the 95% CI half-width / 1.96 / estimate on every row), not
    # between-subject variability.
    lvc <- log(5.17)
    label("Volume of distribution of the infused albumin mass, Vc (L)") # Table 2 No. 4 tvVc = 5.17 L (95% CI 4.86-5.48)
    lkel_leak <- log(7.12e-4)
    label("Capillary-leakage elimination rate constant, kb (1/min)") # Table 2 No. 4 tvkb = 7.12 x 10^-4 min^-1 (95% CI 6.04-8.21); T1/2 16.2 h
    lkel_bleed <- log(5.81e-4)
    label("Hemorrhage and blood-sampling elimination rate constant, kbleed (1/min)") # Table 2 No. 4 tvkbleed = 5.81 x 10^-4 min^-1 (95% CI 4.82-6.79)
    cov_surg_major_hemorrhage_kel_leak <- 1.38
    label("Exponential effect of ongoing surgery with major hemorrhage on kb (unitless)") # Table 2 No. 4 'Surgery with major hemorrhage, covariate (0/1)' = 1.38 (95% CI 1.06-1.70)

    # Phoenix additive within-subject error (Methods, 'Kinetic analysis'); its
    # magnitude is not reported, so it is held at 0.
    addSd <- fixed(0)
    label("Additive residual error, magnitude not reported (g/L)")
  })

  model({
    vc <- exp(lvc)
    # Methods equation: kb(specific group) = kb(all groups) * 2.718^covariate.
    kel_leak <- exp(lkel_leak + cov_surg_major_hemorrhage_kel_leak * SURG_MAJOR_HEMORRHAGE)
    kel_bleed <- exp(lkel_bleed)
    kel <- kel_leak + kel_bleed

    # Fig. 1: infusion into Vc, two parallel first-order eliminations. The
    # blood-loss arm is collected so the cumulative lost amount can be read.
    d/dt(central) <- -kel * central
    d/dt(blood_loss) <- kel_bleed * central

    # Dilution- and blood-volume-corrected rise of plasma albumin above
    # baseline (g/L).
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
