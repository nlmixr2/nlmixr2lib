Healy_2023_tramadol <- function() {
  description <- "Two-compartment population PK model for oral tramadol (parent drug) in children aged 3 months to <18 years with chronic pain (Healy 2023), adapted from the Garrido 2006 pediatric tramadol/O-desmethyltramadol model with the oral-drop absorption rate of Payne 2002, and used for clinical trial simulations of a titration regimen. Tramadol leaves the central compartment by elimination (Cle, linear in body weight) and by formation of the O-desmethyltramadol (M1) metabolite (Clf); M1 disposition is not parameterized in the source, so M1 is not a model state."
  reference <- "Healy P, Verrest L, Felisi M, Ceci A, Della Pasqua O, on behalf of the GAPP Consortium. Dose rationale for gabapentin and tramadol in pediatric patients with chronic pain. Pharmacol Res Perspect. 2023;11(5):e01138. doi:10.1002/prp2.1138"
  vignette <- "Healy_2023_gabapentin_tramadol"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear scaling to a 19.64 kg reference: V = theta1 + theta2 * (WT / 19.64) and Cle = theta4 * WT / 19.64 (Supplement Table S3). Clf, K12 and K21 carry no weight term.",
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tramadol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tramadol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tramadol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "3 months to <18 years (simulated target population)",
    age_median = "4.0 years (virtual cohort, Table 1)",
    weight_range = "4.5-76.6 kg (virtual cohort, Table 1)",
    weight_median = "15.1 kg (virtual cohort, Table 1)",
    disease_state = "Chronic (neuropathic) pain; the underlying Garrido 2006 model was fitted to children with acute (postoperative) pain",
    dose_range = "1-8 mg/kg/day given t.i.d. as oral drops, titrated in five steps, capped at 400 mg/day (Table 2)",
    regions = "Virtual cohort built from NHANES (USA), CALIPER (Canada) and WHO child growth standards",
    notes = "The authors adapted the Garrido et al. (Pharm Res 2006;23:2014-23) pediatric tramadol model, reporting that the adaptation 'improved model performance, reducing inter-individual variability and residual error when compared with the original model', and took the absorption rate constant from Payne et al. (Anesth Prog 2002;49:109-12, oral drops in children aged 4-7 years). Supplement Table S3 estimates were used to simulate the GABA-1 trial protocol in an 800-subject virtual cohort (94 subjects per simulated trial arm). Virtual-cohort demographics: main-text Table 1."
  )

  ini({
    # Supplement Table S3 'Parameter estimates of final pharmacokinetic model
    # used in the simulation scenarios'. 95% CI in each comment.
    lvc <- log(3.12)
    label("Weight-independent part of the central volume (L)") # Table S3 theta1, 'V = theta1 + theta2 * (WT/19.64) (L)' = 3.12 (0.4-7)
    cov_wt_vc <- 4.89
    label("Central volume per unit of WT/19.64 (L)") # Table S3 theta2 = 4.89 (1.75-11)
    lcl_form_m1 <- log(0.51)
    label("Apparent formation clearance of O-desmethyltramadol (M1), Clf (L/h)") # Table S3 theta3, 'Clf (L/h)' = 0.51 (0.21-1.2)
    lcl <- log(14.7)
    label("Tramadol clearance Cle for a 19.64 kg child (L/h)") # Table S3 theta4, 'Cle = theta4 * WT/19.64) (L/h)' = 14.7 (12.6-16.2)
    lk12 <- log(8.4)
    label("Central-to-peripheral transfer rate constant (1/h)") # Table S3 theta5, printed 'K12 (L/h)' = 8.4 (5.1-12.6); a rate constant, per hour
    lk21 <- log(1.76)
    label("Peripheral-to-central transfer rate constant (1/h)") # Table S3 theta6, printed 'K21 (L/h)' = 1.76 (1.5-2.7); a rate constant, per hour
    lka <- fixed(log(0.834 * 60))
    label("First-order absorption rate constant, oral drops (1/h)") # Table S3 theta7, 'Ka (min-1)' = 0.834 per min = 50.04 per h; no CI, from Payne 2002
    lfdepot <- fixed(log(0.68))
    label("Oral bioavailability (fraction)") # Table S3 theta8, 'F' = 0.68; no CI, literature value

    # Inter-individual variability: Table S3 Omega1-Omega4, values taken as
    # variances (0.1681 = 0.41^2, 0.1444 = 0.38^2, 0.0784 = 0.28^2,
    # 0.2809 = 0.53^2).
    etalvc ~ 0.1681 # Table S3 'V' Omega1 = 0.1681
    etalcl_form_m1 ~ 0.1444 # Table S3 'Clf' Omega2 = 0.1444
    etalcl ~ 0.0784 # Table S3 'Cle' Omega3 = 0.0784
    etalk12 ~ 0.2809 # Table S3 'K12' Omega4 = 0.2809

    addSd <- 43.01
    label("Additive residual error (ng/mL)") # Table S3 'Additive error (ng/mL)' sigma1 = 43.01 (10-59)
  })
  model({
    # Table S3: V = theta1 + theta2 * (WT/19.64); Cle = theta4 * WT/19.64.
    vc <- (exp(lvc) + cov_wt_vc * (WT / 19.64)) * exp(etalvc)
    cl_e <- exp(lcl + etalcl) * (WT / 19.64)
    cl_form_m1 <- exp(lcl_form_m1 + etalcl_form_m1)
    # Supplement Figure S3: Cle and Clf are separate outflows from the
    # tramadol central compartment, so the parent's total clearance is their
    # sum. The M1 compartment and its clearance ClM1 are drawn in Figure S3
    # but have no estimates in Table S3, so M1 is not modelled.
    cl <- cl_e + cl_form_m1
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21)
    ka <- exp(lka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
