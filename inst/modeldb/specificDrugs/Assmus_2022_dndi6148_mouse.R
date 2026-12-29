Assmus_2022_dndi6148_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, non-infected Balb/c PK and Leishmania-infected curative PD).",
    "Two-compartment population PK model with first-order oral absorption for the",
    "benzoxaborole antileishmanial DNDI-6148 in Balb/c mice (n = 38; 6.25-50 mg/kg",
    "single oral gavage), coupled to a sequential cumulative-AUCinf Emax",
    "exposure-response model for percent reduction of liver amastigotes in",
    "L. donovani and L. infantum visceral leishmaniasis models (Assmus 2022, PAGE 30",
    "Abstr 10186). Higher oral dose decreases both apparent clearance (CL/F) and",
    "relative bioavailability (F) via exponential functions of weight-normalised",
    "dose (mg/kg per occasion); theory-based allometric body-weight scaling",
    "(0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F, referenced to 20 g) scales size.",
    "A bookkeeping state auc_total integrates total plasma concentration (ug*h/mL)",
    "to drive the liver Emax model (E0 = 0%, Emax = 100%, Hill = 1, AUC50 = 66.0",
    "ug*h/mL for both strains). See modellib('Assmus_2022_dndi6148_hamster') for",
    "the companion Golden Syrian hamster model from the same poster.",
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
  # after washout and drives the Table 2 Emax exposure-response curve. Same
  # idiom as Assmus_2025_benznidazole_mouse.R.
  paper_specific_compartments <- c("auc_total")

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
        "abstract or poster; theory-based exponents (0.75/1) and the 20 g",
        "(0.020 kg) typical simulation weight from Poster Figure 3 are assumed.",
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
        "Enters as an uncentered exponential function on both apparent clearance",
        "and relative bioavailability: exp(cov_dose_cl * DOSE_DNDI6148_MGKG) and",
        "exp(cov_dose_fdepot * DOSE_DNDI6148_MGKG) (Poster Table 1 footnote d).",
        "Poster does not print the exact algebraic form, centering dose, or",
        "dose units; per-occasion dose in mg/kg is confirmed against Poster",
        "Figures 3 and 4. Required as a data column because rxode2 model code",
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
    species        = "mouse (Balb/c)",
    n_subjects     = 38L,
    n_studies      = NA_integer_,
    age_range      = "not reported in abstract or poster",
    weight_range   = "not reported in abstract or poster; 20 g (0.020 kg) used in Poster Fig 3 simulations",
    sex_female_pct = NA_real_,
    disease_state  = paste(
      "PK: non-infected Balb/c mice (n = 38, satellite PK studies).",
      "PD: curative visceral leishmaniasis mouse models infected with",
      "Leishmania donovani or Leishmania infantum amastigotes; treatment",
      "initiated 7 days post-infection; endpoint is % reduction of liver",
      "amastigotes relative to vehicle-treated infected controls.",
      sep = " "
    ),
    dose_range     = paste(
      "Satellite PK: 6.25, 12.5, 25 and 50 mg/kg DNDI-6148 single oral gavage.",
      "Efficacy/simulations (Poster Fig 3): 3.25-50 mg/kg QD or BID for 5 or 10 days.",
      sep = " "
    ),
    notes          = paste(
      "Conference abstract and poster (PAGE 30, 2022, Abstr 10186). Satellite PK",
      "fitted in NONMEM v7.4 with parameter precision from sampling importance",
      "resampling (SIR). Sequential exposure-response screening in R v4.0 and",
      "final Emax fit in NONMEM against simulated regimen AUCinf. Plasma protein",
      "binding used for in vitro IC50/IC90 scaling: f_unbound = 6.6% (Poster Fig 3).",
      sep = " "
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Structural PK parameters (Poster Table 1, Balb/c mice column).
    # Only oral gavage data were analysed, so CL, Vc, Q and Vp are apparent
    # (relative to F, anchored to 1). Volumes in mL and clearances in mL/h
    # match Table 1 verbatim.
    # -----------------------------------------------------------------------
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability reference value (fraction)")  # Poster Table 1: 'Relative bioavailability, F' = '1 (fixed)'

    lka <- log(8.2)
    label("First-order oral absorption rate constant (1/h)")  # Poster Table 1: 'Absorption rate constant, KA (h-1)' = 8.2 (RSE 17.2%)

    lcl <- log(6.99)
    label("Apparent elimination clearance CL/F at 20 g body weight (mL/h)")  # Poster Table 1: 'Elimination clearance, CL/F (mL/h)' = 6.99 (RSE 4.68%)

    lvc <- log(16.8)
    label("Apparent central volume of distribution Vc/F at 20 g body weight (mL)")  # Poster Table 1: 'Central volume of distribution, VC/F (mL)' = 16.8 (RSE 4.97%)

    lq <- log(0.0359)
    label("Apparent inter-compartmental clearance Q/F at 20 g body weight (mL/h)")  # Poster Table 1: 'Inter-compartmental clearance Q/F (mL/h)' = 0.0359 (RSE 19.5%)

    lvp <- log(0.389)
    label("Apparent peripheral volume of distribution Vp/F at 20 g body weight (mL)")  # Poster Table 1: 'Peripheral volume of distribution, VP/F (mL)' = 0.389 (RSE 11.8%)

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
    # Dose effects (Poster Table 1 footnote d: 'exponential function').
    # Negative values reflect decreasing CL/F and decreasing F as oral dose
    # increases from 6.25 to 50 mg/kg. Units are kg/mg because the covariate
    # is dose per occasion in mg/kg.
    # -----------------------------------------------------------------------
    cov_dose_cl <- -0.0184
    label("Exponential effect of weight-normalised dose on CL/F (kg/mg)")  # Poster Table 1: 'Dose effect on CL/F' = -0.0184 (RSE 11.0%), footnote d

    cov_dose_fdepot <- -0.0108
    label("Exponential effect of weight-normalised dose on relative bioavailability F (kg/mg)")  # Poster Table 1: 'Dose effect on F' = -0.0108 (RSE 19.4%), footnote d

    # -----------------------------------------------------------------------
    # Inter-individual variability (Poster Table 1, Balb/c mice IIV column).
    # Table 1 reports IIV only on CL/F as 16.2 %CV (RSE 9.64%), converted via
    # omega^2 = log(1 + CV^2) = log(1 + 0.162^2) = 0.025906. IIV on F, KA,
    # Vc/F, Q/F and Vp/F is reported as '-' (not estimated / zero) and is
    # omitted rather than written as ~ fixed(0) because a zero-variance
    # diagonal renders OMEGA singular for rxode2's Cholesky sampler.
    # -----------------------------------------------------------------------
    etalcl ~ log(1 + 0.162^2)  # Poster Table 1: Balb/c mice IIV on 'Elimination clearance, CL/F' = 16.2 %CV (RSE 9.64%)

    # -----------------------------------------------------------------------
    # Residual unexplained variability (Poster Table 1).
    # Table 1 prints 'Residual unexplained variabiliy, sigma' = 0.16 (RSE
    # 5.89%) without naming the error model or units. Consistent with this
    # author group's NONMEM log-transformed (LTBS) convention (cf.
    # Assmus_2025_benznidazole_mouse and Assmus_2026_dndi6148) and directly
    # verified against the 5th-95th percentile spread of the Poster Figure 2
    # mouse VPC at t = 0.5 h (~3.8-fold span), 0.16 is the NONMEM $SIGMA
    # variance on the natural-log scale, giving log-scale SD = sqrt(0.16) = 0.40.
    # -----------------------------------------------------------------------
    expSd <- sqrt(0.16)
    label("Log-normal residual error, SD on the natural-log scale (unitless)")  # Poster Table 1: 'Residual unexplained variabiliy, sigma' = 0.16 (RSE 5.89%); NONMEM $SIGMA variance -> SD = sqrt(0.16) = 0.40

    # -----------------------------------------------------------------------
    # Sequential exposure-response PD parameters (Poster Table 2, Balb/c mice
    # liver; Poster Figure 4 caption: 'assumptions: E0 = 0%, EMAX = 100%').
    # No IIV or residual error is reported for the PD model in Table 2.
    # -----------------------------------------------------------------------
    emax <- fixed(100)
    label("Maximal reduction in liver amastigotes vs vehicle; assumed (%)")  # Poster Fig 4 caption: 'assumptions: E0=0%, EMAX=100%'

    hill <- fixed(1)
    label("Hill slope of the liver amastigote-reduction Emax model (unitless)")  # Poster Table 2: Balb/c mice Liver 'Hill slope' = '1 (fixed)'

    lauc50 <- log(66.0)
    label("Total plasma AUCinf giving 50% reduction in liver amastigotes for L. donovani and L. infantum (ug*h/mL)")  # Poster Table 2: Balb/c mice Liver 'AUC50' = 66.0 ug*h/mL (footnote c: no strain difference)
  })

  model({
    # 1. Derived covariate terms. Reference weight 0.020 kg (20 g) from
    #    Poster Fig 3; uncentered exponential dose terms on CL/F and F.
    wtRatio          <- WT / 0.020
    doseEffectCl     <- exp(cov_dose_cl     * DOSE_DNDI6148_MGKG)
    doseEffectFdepot <- exp(cov_dose_fdepot * DOSE_DNDI6148_MGKG)

    # 2. Individual PK parameters
    fdepot <- exp(lfdepot)       * doseEffectFdepot
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl)  * wtRatio^cov_wt_cl * doseEffectCl
    vc     <- exp(lvc)           * wtRatio^cov_wt_vc
    q      <- exp(lq)            * wtRatio^cov_wt_cl
    vp     <- exp(lvp)           * wtRatio^cov_wt_vc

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

    # 6. Sequential Emax exposure-response (Poster Table 2, Fig 4):
    #    % reduction of liver amastigotes vs vehicle at total plasma AUCinf.
    #    Guard non-negativity against ODE solver noise at t = 0.
    auc50           <- exp(lauc50)
    auc_pos         <- max(auc_total, 0)
    reduction_liver <- emax * auc_pos^hill / (auc50^hill + auc_pos^hill)

    # 7. Residual error on plasma concentration
    Cc ~ lnorm(expSd)
  })
}
