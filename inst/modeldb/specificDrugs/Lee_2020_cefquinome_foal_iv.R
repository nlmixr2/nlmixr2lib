Lee_2020_cefquinome_foal_iv <- function() {
  description <- paste0(
    "Preclinical (horse, Thoroughbred foal). Two-compartment intravenous pharmacokinetic model ",
    "for cefquinome, a fourth-generation veterinary cephalosporin, in six healthy 6-month to ",
    "1-year-old Thoroughbred foals given a single 1 mg/kg bolus via the jugular vein in a ",
    "two-phase crossover (Lee 2020). Lee 2020 selected a two-compartment open model by AIC in ",
    "Phoenix WinNonlin 8.1 and reported the intravenous disposition as the biexponential ",
    "C_IV(t) = A*exp(-alpha*t) + B*exp(-beta*t) (Table 3: A = 55.89 ug/mL, alpha = 4.92 1/h, ",
    "B = 1.25 ug/mL, beta = 0.25 1/h). The clearance and volume parameters carried here ",
    "(vc = 0.017501 L/kg, cl = 0.061126 L/h/kg, q = 0.023191 L/h/kg, vp = 0.065853 L/kg) are ",
    "the exact algebraic transformation of that mean biexponential and reproduce A, alpha, B ",
    "and beta exactly while matching the separately averaged Table 3 secondary summaries ",
    "(CLB = 0.06 L/h/kg, Vdss = 0.09 L/kg, K12 = 1.44 1/h, K21 = 0.37 1/h, AUC = 15.15 ug*h/mL, ",
    "MRT = 1.43 h, beta_HL = 2.77 h) within 8% and within one reported SD. All disposition ",
    "states and parameters are normalised per kg body weight (dose in mg/kg, volumes in L/kg, ",
    "clearances in L/h/kg, serum concentration in ug/mL). Lee 2020 fitted each foal individually ",
    "and reported only the mean +/- SD of the per-foal estimates, with no population model, ",
    "between-subject random effects, or residual error magnitude; there are therefore no eta ",
    "parameters and addSd is held at 0 for deterministic typical-value simulation. The ",
    "companion intramuscular one-compartment model is modellib('Lee_2020_cefquinome_foal_im') ",
    "and the companion ex vivo sigmoid Emax PD model is ",
    "modellib('Lee_2020_cefquinome_pkpd_index')."
  )
  reference <- paste(
    "Lee DH, Birhanu BT, Lee EB, Lee SJ, Boby N, Park YS, Park SC. (2020).",
    "Pharmacokinetic and pharmacodynamic integration for optimal dosage of cefquinome",
    "against Streptococcus equi subsp. equi in foals.",
    "Veterinary Research 51:131.",
    "doi:10.1186/s13567-020-00853-2.",
    sep = " "
  )
  vignette <- "Lee_2020_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cefquinome", units = "mg/kg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "horse (Thoroughbred foal)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6 months to 1 year",
    weight_range = "186 +/- 23.5 kg (mean +/- SD)",
    disease_state = "Healthy. Foals were acclimatised for 3 weeks, confirmed healthy by physical examination, heart rate and rectal temperature, and had received no antibiotic treatment for 1 month prior to the experiment",
    dose_range = "Single 1 mg/kg IV bolus of cefquinome sulphate (Cefa4 inj, 2 mL per 50 kg) via the jugular vein",
    design = "Two-phase crossover in six foals (3 IV / 3 IM in period 1, 2-week washout, routes reversed in period 2; distinct jugular veins used for dosing and blood sampling). IV and IM profiles were modelled separately in Phoenix WinNonlin 8.1",
    sampling = "Left jugular vein blood at 0, 0.25, 0.5, 0.75, 1, 2, 4, 8, 12 and 24 h after dosing; serum assayed by HPLC-UV at 268 nm (LOD 0.05 ug/mL, LOQ 0.16 ug/mL, linear 0.08-2.5 ug/mL, recovery >90%, repeatability CV 1.0-3.9%)",
    protein_binding = "3.91 +/- 0.95% in horse serum across 0.15625-20 ug/mL (Additional file 1)",
    regions = "Republic of Korea (Korea National College of Agriculture and Fisheries; Kyungpook National University)",
    notes = "Ethics approval Gyeongbuk IACUC-81 (Gyeongsangbuk-do, Republic of Korea). Lee 2020 Table 3 reports the intravenous two-compartment parameters as mean +/- SD over the 6 foals: A 55.89 +/- 13.21 ug/mL, alpha 4.92 +/- 1.59 1/h, alpha_HL 0.16 +/- 0.08 h, B 1.25 +/- 0.16 ug/mL, beta 0.25 +/- 0.04 1/h, beta_HL 2.77 +/- 0.40 h, AUC 15.15 +/- 1.47 ug*h/mL, AUMC 21.82 +/- 4.39 ug*h^2/mL, K12 1.44 +/- 0.16 1/h, K21 0.37 +/- 0.06 1/h, MRT 1.43 +/- 0.21 h, Vdss 0.09 +/- 0.01 L/kg, CLB 0.06 +/- 0.01 L/h/kg. Sex distribution was not reported."
  )

  ini({
    # =================================================================
    # Two-compartment intravenous disposition -- Lee 2020 Table 3
    # =================================================================
    # Lee 2020 Methods ('Pharmacokinetics analysis') and Table 3 report
    # the biexponential fit C_IV(t) = A*exp(-alpha*t) + B*exp(-beta*t)
    # after a 1 mg/kg IV bolus (mean +/- SD across n = 6 foals):
    #   A     = 55.89 +/- 13.21 ug/mL
    #   alpha =  4.92 +/-  1.59 1/h
    #   B     =  1.25 +/-  0.16 ug/mL
    #   beta  =  0.25 +/-  0.04 1/h
    #
    # Exact algebraic conversion of the mean biexponential to clearance
    # and volume parameters (with Dose = 1 mg/kg and 1 mg/L = 1 ug/mL):
    #   vc  = Dose / (A + B)                     = 1 / 57.14 = 0.017501 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B)       = 0.35216 1/h  (Table 3: 0.37 +/- 0.06)
    #   k10 = alpha * beta / k21                 = 3.49271 1/h
    #   k12 = alpha + beta - k21 - k10           = 1.32513 1/h  (Table 3: 1.44 +/- 0.16)
    #   cl  = k10 * vc                           = 0.061126 L/h/kg (Table 3: 0.06 +/- 0.01)
    #   q   = k12 * vc                           = 0.023191 L/h/kg
    #   vp  = q / k21                            = 0.065853 L/kg  (vc + vp = 0.08335 vs Table 3 Vdss 0.09 +/- 0.01)
    #
    # These four parameters reproduce A, alpha, B and beta identically
    # and yield AUC = 16.36 ug*h/mL (Table 3: 15.15 +/- 1.47), AUMC =
    # 22.31 ug*h^2/mL (Table 3: 21.82 +/- 4.39), MRT = 1.364 h (Table 3:
    # 1.43 +/- 0.21) and t1/2,beta = 2.773 h (Table 3: 2.77 +/- 0.40).
    lvc <- log(0.017501)
    label("Central volume of distribution (L/kg)")  # DERIVED from Lee 2020 Table 3 mean A = 55.89 and B = 1.25 ug/mL: Dose/(A+B)
    lcl <- log(0.061126)
    label("Total body clearance (L/h/kg)")  # DERIVED from Lee 2020 Table 3 mean A, alpha, B, beta; Table 3 reports CLB = 0.06 +/- 0.01 L/h/kg
    lq <- log(0.023191)
    label("Intercompartmental clearance (L/h/kg)")  # DERIVED from Lee 2020 Table 3 mean A, alpha, B, beta (k12*vc; Table 3 K12 = 1.44 +/- 0.16 1/h)
    lvp <- log(0.065853)
    label("Peripheral volume of distribution (L/kg)")  # DERIVED from Lee 2020 Table 3 mean A, alpha, B, beta (vc + vp = 0.08335 vs Table 3 Vdss = 0.09 +/- 0.01 L/kg)

    # =================================================================
    # Residual error
    # =================================================================
    # Lee 2020 fitted each foal separately in Phoenix WinNonlin 8.1
    # using unweighted nonlinear regression and reported no residual
    # error variance. Held at zero for deterministic typical-value
    # simulation.
    addSd <- fixed(0)
    label("Additive residual SD on serum concentration; not reported in Lee 2020 (ug/mL)")  # Lee 2020 reports no residual error model; only per-foal mean +/- SD
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
