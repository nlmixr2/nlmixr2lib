Assmus_2022_dndi6148_hamster <- function() {
  description <- paste(
    "Preclinical (hamster, non-infected Golden Syrian PK and Leishmania-infected",
    "curative PD). Two-compartment population PK model with first-order oral",
    "absorption for the benzoxaborole antileishmanial DNDI-6148 in Golden Syrian",
    "hamsters (n = 33; 6.25-25 mg/kg single dose as arginine salt and 25-50 mg/kg",
    "BID for 1 or 5 days), coupled to sequential cumulative-AUCinf sigmoidal Emax",
    "exposure-response models for percent reduction of tissue amastigotes in",
    "L. donovani and L. infantum visceral leishmaniasis models (Assmus 2022,",
    "PAGE 30 Abstr 10186). Higher oral dose decreases apparent clearance (CL/F)",
    "via an exponential function of weight-normalised dose (mg/kg per occasion);",
    "theory-based allometric body-weight scaling (0.75 on CL/F and Q/F, 1 on",
    "Vc/F and Vp/F, referenced to 100 g) scales size. A bookkeeping state",
    "auc_total integrates total plasma concentration (ug*h/mL) to drive the",
    "tissue- and strain-specific sigmoidal Emax curves (E0 = 0%, Emax = 100%:",
    "liver and spleen Hill = 3.81, AUC50 = 106 / 55.4 ug*h/mL for L. donovani /",
    "L. infantum; bone marrow Hill = 1.49, AUC50 = 62.7 / 32.8 ug*h/mL). See",
    "modellib('Assmus_2022_dndi6148_mouse') for the companion Balb/c mouse model",
    "from the same poster.",
    sep = " "
  )
  reference <- paste(
    "Assmus F, Plitphonganphim S, Hoglund RM, Mowbray CE, Braillard S,",
    "Chatelain E, Maes L, Caljon G, Scandale I, Tarning J.",
    "Pharmacokinetic-pharmacodynamic analysis of DNDi-6148 in pre-clinical",
    "models of visceral leishmaniasis. PAGE 30 (2022) Abstr 10186",
    "[www.page-meeting.org/?abstract=10186].",
    sep = " "
  )
  vignette <- "Assmus_2022_dndi6148"

  # Bookkeeping accumulator integrating plasma Cc (ug/mL) over time (h) to
  # yield cumulative total plasma AUC (ug*h/mL), which converges to AUCinf
  # after washout and drives the Table 2 sigmoidal Emax curves. Same idiom
  # as Assmus_2025_benznidazole_mouse.R.
  paper_specific_compartments <- c("auc_total")

  # Tissue- and Leishmania-strain-stratified sigmoidal Emax parameters from
  # Poster Table 2 (Syrian hamster liver & spleen vs bone marrow; L. donovani
  # vs L. infantum). Declared paper-specific because the tissue-by-strain
  # stratification is unique to this visceral leishmaniasis curative assay.
  paper_specific_parameters <- c(
    "hill_liver_spleen",
    "hill_bone_marrow",
    "lauc50_liver_spleen_donovani",
    "lauc50_liver_spleen_infantum",
    "lauc50_bone_marrow_donovani",
    "lauc50_bone_marrow_infantum"
  )

  # Dosing in ug and volumes in mL keep all Table 1 PK parameters verbatim
  # (mL/h and mL) and produce Cc directly in ug/mL and auc_total directly in
  # ug*h/mL, matching Table 2 AUC50 without unit conversion. Multiply Cc by
  # 1000 for ng/mL (Figures 2 and 3 of the poster).
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on all clearance (CL/F, Q/F; exponent 0.75) and",
        "volume (Vc/F, Vp/F; exponent 1) parameters (Poster Table 1 footnote c).",
        "Neither the exponents nor the centering weight are printed in the",
        "abstract or poster; theory-based exponents (0.75/1) and the 100 g",
        "(0.100 kg) typical simulation weight from Poster Figure 3 are assumed.",
        "Time-fixed per animal.",
        sep = " "
      ),
      source_name = "body weight"
    ),
    DOSE_DNDI6148_MGKG = list(
      description = "Administered DNDI-6148 oral dose per occasion, weight-normalised",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as an uncentered exponential function on apparent clearance:",
        "exp(cov_dose_cl * DOSE_DNDI6148_MGKG) (Poster Table 1 footnote d). Unlike",
        "the mouse model, no dose effect on F was retained in hamsters.",
        "Poster does not print the exact algebraic form, centering dose, or",
        "dose units; per-occasion dose in mg/kg is confirmed against Poster",
        "Figures 3 and 5. Required as a data column because rxode2 model code",
        "cannot read the amt of the dose record it scales; the absolute dose in",
        "ug carried by amt is DOSE_DNDI6148_MGKG * WT * 1000.",
        sep = " "
      ),
      source_name = "dose"
    )
  )

  compartmentData <- list(
    depot       = list(analyte = "DNDI-6148", units = "ug",      specimen = "administration site", verified = TRUE),
    central     = list(analyte = "DNDI-6148", units = "ug",      specimen = "plasma",              verified = TRUE),
    peripheral1 = list(analyte = "DNDI-6148", units = "ug",      specimen = "plasma",              verified = TRUE),
    auc_total   = list(analyte = "DNDI-6148", units = "ug*h/mL", specimen = "not applicable",      verified = TRUE)
  )

  population <- list(
    species        = "hamster (Golden Syrian)",
    n_subjects     = 33L,
    n_studies      = NA_integer_,
    age_range      = "not reported in abstract or poster",
    weight_range   = "not reported in abstract or poster; 100 g (0.100 kg) used in Poster Fig 3 simulations",
    sex_female_pct = NA_real_,
    disease_state  = paste(
      "PK: non-infected Golden Syrian hamsters (n = 33, satellite PK studies).",
      "PD: curative visceral leishmaniasis hamster models infected with",
      "Leishmania donovani or Leishmania infantum amastigotes; treatment",
      "initiated 10 or 21 days post-infection; endpoint is % reduction of",
      "amastigotes in liver, spleen and bone marrow relative to vehicle controls.",
      sep = " "
    ),
    dose_range     = paste(
      "Satellite PK: 6.25, 12.5 and 25 mg/kg DNDI-6148 arginine salt (single",
      "oral gavage); 25 and 50 mg/kg DNDI-6148 BID for 1 or 5 days.",
      "Efficacy/simulations (Poster Fig 3): 6.25-50 mg/kg QD or BID for 5 or 10 days.",
      sep = " "
    ),
    notes          = paste(
      "Conference abstract and poster (PAGE 30, 2022, Abstr 10186). Satellite PK",
      "fitted in NONMEM v7.4 with parameter precision from sampling importance",
      "resampling (SIR). Sequential exposure-response screening in R v4.0 and",
      "final sigmoidal Emax fits in NONMEM against simulated regimen AUCinf.",
      "Plasma protein binding used for in vitro IC50/IC90 scaling: f_unbound =",
      "12.37% (Poster Fig 3). Table 2 footnote b notes tissue-specific PD",
      "differences might reflect different parasite quantification methods for",
      "liver/spleen (organ weight considered) vs bone marrow.",
      sep = " "
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Structural PK parameters (Poster Table 1, Syrian hamster column).
    # Only oral gavage data were analysed, so CL, Vc, Q and Vp are apparent
    # (relative to F, anchored to 1). Volumes in mL and clearances in mL/h
    # match Table 1 verbatim.
    # -----------------------------------------------------------------------
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability reference value (fraction)")  # Poster Table 1: 'Relative bioavailability, F' = '1 (fixed)'

    lka <- log(0.975)
    label("First-order oral absorption rate constant (1/h)")  # Poster Table 1: 'Absorption rate constant, KA (h-1)' = 0.975 (RSE 17.2%)

    lcl <- log(147)
    label("Apparent elimination clearance CL/F at 100 g body weight (mL/h)")  # Poster Table 1: 'Elimination clearance, CL/F (mL/h)' = 147 (RSE 4.37%)

    lvc <- log(345)
    label("Apparent central volume of distribution Vc/F at 100 g body weight (mL)")  # Poster Table 1: 'Central volume of distribution, VC/F (mL)' = 345 (RSE 10.9%)

    lq <- log(7.45)
    label("Apparent inter-compartmental clearance Q/F at 100 g body weight (mL/h)")  # Poster Table 1: 'Inter-compartmental clearance Q/F (mL/h)' = 7.45 (RSE 12.2%)

    lvp <- log(411)
    label("Apparent peripheral volume of distribution Vp/F at 100 g body weight (mL)")  # Poster Table 1: 'Peripheral volume of distribution, VP/F (mL)' = 411 (RSE 31.2%)

    # -----------------------------------------------------------------------
    # Allometric exponents. Poster Table 1 footnote c states 'allometric
    # scaling on clearance & volume parameters' without printing exponents;
    # theory-based 0.75 (clearances) and 1 (volumes) are assumed and held
    # constant here (see vignette Assumptions and deviations).
    # -----------------------------------------------------------------------
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F and Q/F; assumed theory-based (unitless)")  # Poster Table 1 footnote c; exponent not printed, 0.75 assumed

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on Vc/F and Vp/F; assumed theory-based (unitless)")  # Poster Table 1 footnote c; exponent not printed, 1 assumed

    # -----------------------------------------------------------------------
    # Dose effect on CL/F (Poster Table 1 footnote d: 'exponential function').
    # No dose effect on F was retained for Syrian hamsters ('-' in Table 1).
    # -----------------------------------------------------------------------
    cov_dose_cl <- -0.0082
    label("Exponential effect of weight-normalised dose on CL/F (kg/mg)")  # Poster Table 1: 'Dose effect on CL/F' = -0.0082 (RSE 24.9%), footnote d

    # -----------------------------------------------------------------------
    # Inter-individual variability (Poster Table 1, Syrian hamster IIV column).
    # Table 1 reports IIV on F (16.4 %CV, RSE 17.8%) and KA (44.4 %CV, RSE
    # 25.6%), converted via omega^2 = log(1 + CV^2). IIV on CL/F, Vc/F, Q/F
    # and Vp/F is reported as '-' (not estimated / zero) and is omitted rather
    # than written as ~ fixed(0) to keep OMEGA positive definite for rxode2.
    # -----------------------------------------------------------------------
    etalfdepot ~ log(1 + 0.164^2)  # Poster Table 1: Syrian hamster IIV on 'Relative bioavailability, F' = 16.4 %CV (RSE 17.8%)
    etalka     ~ log(1 + 0.444^2)  # Poster Table 1: Syrian hamster IIV on 'Absorption rate constant, KA' = 44.4 %CV (RSE 25.6%)

    # -----------------------------------------------------------------------
    # Residual unexplained variability (Poster Table 1).
    # Table 1 prints 'Residual unexplained variabiliy, sigma' = 0.16 (RSE
    # 6.51%) without naming the error model or units. Consistent with this
    # author group's NONMEM log-transformed (LTBS) convention (cf.
    # Assmus_2025_benznidazole_mouse and Assmus_2026_dndi6148) and verified
    # against the 5th-95th percentile spread of the Poster Figure 2 hamster
    # VPC (~4-fold span), 0.16 is the NONMEM $SIGMA variance on the
    # natural-log scale, giving log-scale SD = sqrt(0.16) = 0.40.
    # -----------------------------------------------------------------------
    expSd <- sqrt(0.16)
    label("Log-normal residual error, SD on the natural-log scale (unitless)")  # Poster Table 1: 'Residual unexplained variabiliy, sigma' = 0.16 (RSE 6.51%); NONMEM $SIGMA variance -> SD = sqrt(0.16) = 0.40

    # -----------------------------------------------------------------------
    # Sequential sigmoidal Emax exposure-response PD parameters (Poster
    # Table 2, Syrian hamster Liver & spleen and Bone marrow columns; Poster
    # Figure 4 caption: 'assumptions: E0 = 0%, EMAX = 100%'). No IIV, RSE, or
    # residual error is reported for the PD models in Table 2.
    # -----------------------------------------------------------------------
    emax <- fixed(100)
    label("Maximal reduction in tissue amastigotes vs vehicle; assumed (%)")  # Poster Fig 4 caption: 'assumptions: E0=0%, EMAX=100%'

    hill_liver_spleen <- 3.81
    label("Hill slope of the liver and spleen amastigote-reduction sigmoidal Emax model (unitless)")  # Poster Table 2: Syrian hamster 'Liver & spleen' 'Hill slope' = 3.81

    hill_bone_marrow <- 1.49
    label("Hill slope of the bone marrow amastigote-reduction sigmoidal Emax model (unitless)")  # Poster Table 2: Syrian hamster 'Bone marrow' 'Hill slope' = 1.49

    lauc50_liver_spleen_donovani <- log(106)
    label("Total plasma AUCinf giving 50% reduction in liver and spleen L. donovani amastigotes (ug*h/mL)")  # Poster Table 2: Syrian hamster 'Liver & spleen' 'AUC50 (donovani)' = 106 ug*h/mL

    lauc50_liver_spleen_infantum <- log(55.4)
    label("Total plasma AUCinf giving 50% reduction in liver and spleen L. infantum amastigotes (ug*h/mL)")  # Poster Table 2: Syrian hamster 'Liver & spleen' 'AUC50 (infantum)' = 55.4 ug*h/mL

    lauc50_bone_marrow_donovani <- log(62.7)
    label("Total plasma AUCinf giving 50% reduction in bone marrow L. donovani amastigotes (ug*h/mL)")  # Poster Table 2: Syrian hamster 'Bone marrow' 'AUC50 (donovani)' = 62.7 ug*h/mL

    lauc50_bone_marrow_infantum <- log(32.8)
    label("Total plasma AUCinf giving 50% reduction in bone marrow L. infantum amastigotes (ug*h/mL)")  # Poster Table 2: Syrian hamster 'Bone marrow' 'AUC50 (infantum)' = 32.8 ug*h/mL
  })

  model({
    # 1. Derived covariate terms. Reference weight 0.100 kg (100 g) from
    #    Poster Fig 3; uncentered exponential dose term on CL/F.
    wtRatio      <- WT / 0.100
    doseEffectCl <- exp(cov_dose_cl * DOSE_DNDI6148_MGKG)

    # 2. Individual PK parameters
    fdepot <- exp(lfdepot + etalfdepot)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl) * wtRatio^cov_wt_cl * doseEffectCl
    vc     <- exp(lvc) * wtRatio^cov_wt_vc
    q      <- exp(lq)  * wtRatio^cov_wt_cl
    vp     <- exp(lvp) * wtRatio^cov_wt_vc

    # 3. Micro-constants (Poster Fig 2 schematic)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. Two-compartment oral PK ODE system (Poster Fig 2) plus cumulative
    #    plasma exposure accumulator (ug*h/mL)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-                k12 * central         - k21 * peripheral1

    Cc <- central / vc
    d/dt(auc_total)   <- Cc

    # 5. Bioavailability on gut depot (Poster Fig 2: 'F x Dose')
    f(depot) <- fdepot

    # 6. Sequential sigmoidal Emax exposure-response (Poster Table 2, Fig 5):
    #    % reduction of tissue amastigotes vs vehicle at total plasma AUCinf.
    #    Guard non-negativity against ODE solver noise at t = 0.
    auc50_ls_don <- exp(lauc50_liver_spleen_donovani)
    auc50_ls_inf <- exp(lauc50_liver_spleen_infantum)
    auc50_bm_don <- exp(lauc50_bone_marrow_donovani)
    auc50_bm_inf <- exp(lauc50_bone_marrow_infantum)
    auc_pos      <- max(auc_total, 0)

    reduction_liver_spleen_donovani <- emax * auc_pos^hill_liver_spleen /
      (auc50_ls_don^hill_liver_spleen + auc_pos^hill_liver_spleen)
    reduction_liver_spleen_infantum <- emax * auc_pos^hill_liver_spleen /
      (auc50_ls_inf^hill_liver_spleen + auc_pos^hill_liver_spleen)
    reduction_bone_marrow_donovani  <- emax * auc_pos^hill_bone_marrow /
      (auc50_bm_don^hill_bone_marrow + auc_pos^hill_bone_marrow)
    reduction_bone_marrow_infantum  <- emax * auc_pos^hill_bone_marrow /
      (auc50_bm_inf^hill_bone_marrow + auc_pos^hill_bone_marrow)

    # 7. Residual error on plasma concentration
    Cc ~ lnorm(expSd)
  })
}
