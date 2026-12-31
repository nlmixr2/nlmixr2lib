Yoneyama_2019_irinotecan_rat_qsp <- function() {
  description <- paste(
    "QSP (preclinical, rat). Population quantitative system toxicology (QST)",
    "model of irinotecan (CPT-11) and SN-38 toxicokinetics linked to",
    "intestinal crypt-villus cell dynamics and plasma citrulline turnover in",
    "Sprague-Dawley rats (Yoneyama 2019). Intraperitoneal irinotecan has",
    "saturable presystemic loss feeding a parallel presystemic SN-38",
    "absorption depot, two-compartment irinotecan disposition with both",
    "Michaelis-Menten and linear conversion to SN-38, and one-compartment",
    "SN-38 disposition. SN-38 exerts concentration- and cell-depletion-dependent",
    "cytotoxicity on intestinal crypt stem cells and four proliferative",
    "progenitor transit stages, attenuated by a four-compartment tolerance",
    "chain (moderator1-4) driven by SN-38. Proliferative progenitors mature",
    "into five enterocyte migration stages whose residual fraction drives",
    "stem-cell feedback and zero-order plasma citrulline production. Doses",
    "are entered in umol/kg into both depot and depot_sn38 alongside the",
    "per-administration mg/kg dose covariate DOSE; time is in days and",
    "plasma concentrations of irinotecan, SN-38, and citrulline are in nM."
  )
  reference <- paste(
    "Yoneyama T, Abdul-Hadi K, Brown A, Guan E, Wagoner M, Zhu AZX.",
    "A Citrulline-Based Translational Population System Toxicology Model for",
    "Gastrointestinal-Related Adverse Events Associated With Anticancer",
    "Treatments. CPT Pharmacometrics Syst Pharmacol. 2019;8(12):951-961.",
    "doi:10.1002/psp4.12475. Structure and equations follow Supplementary",
    "Information (Supplement 6 NONMEM control stream and Supplement 7",
    "mathematical description); final parameter estimates follow Table 1."
  )
  vignette <- "Yoneyama_2019_irinotecan"

  paper_specific_parameters <- c("cv_ratio", "ldmaxm", "ldmaxp", "lk_ent", "lk_ppc", "ltol_coef")
  units <- list(
    time = "day",
    dosing = "umol/kg",
    concentration = "nM",
    citrulline = "nM"
  )
  dosing <- c("depot", "depot_sn38")

  # Intestinal crypt-villus cell-dynamics states and plasma citrulline are
  # mechanistic QST states specific to this epithelial turnover network.
  paper_specific_compartments <- c(
    "stem",
    "ppc1",
    "ppc2",
    "ppc3",
    "ppc4",
    "ent1",
    "ent2",
    "ent3",
    "ent4",
    "ent5",
    "citrulline"
  )

  covariateData <- list(
    DOSE = list(
      description = "Administered intraperitoneal irinotecan dose per administration",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a): per-subject nominal dose per administration in mg/kg",
        "(12.5, 25, 50, or 100 mg/kg single dose; 6.25 or 25 mg/kg BIW; 1.8 or",
        "7.2 mg/kg QD). Drives saturable presystemic loss F2 = 1 - Dmaxp /",
        "(Dmp + DOSE) on depot and presystemic SN-38 formation F6 = (1 - F2) *",
        "Dmaxm / (Dmm + DOSE) on depot_sn38 (Eqs. 6-7; Supplement 6). Place",
        "rxode2 event columns (id, time, amt, evid, cmt) BEFORE DOSE so rxSolve",
        "does not misread DOSE as the dose-amount column."
      ),
      source_name = "DOSE"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "irinotecan",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Intraperitoneal irinotecan absorption depot (X2 in Supplement 7; COMP 2 'DOSE' in Supplement 6); receives dose amt in umol/kg with bioavailability f(depot) = 1 - Dmaxp/(Dmp + DOSE)."
    ),
    central = list(
      analyte = "irinotecan",
      units = "umol/kg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Irinotecan central compartment (A1 in Supplement 7; COMP 1 'CPT11' in Supplement 6)."
    ),
    peripheral1 = list(
      analyte = "irinotecan",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Irinotecan peripheral compartment (A4 in Supplement 7; COMP 4 '11PERI' in Supplement 6)."
    ),
    depot_sn38 = list(
      analyte = "SN-38",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Presystemic SN-38 absorption depot (X5 in Supplement 7; COMP 6 'mDos' in Supplement 6); receives identical irinotecan dose amt in umol/kg with bioavailability f(depot_sn38) = (Dmaxp/(Dmp + DOSE)) * Dmaxm/(Dmm + DOSE)."
    ),
    central_sn38 = list(
      analyte = "SN-38",
      units = "umol/kg",
      specimen = "plasma",
      verified = TRUE,
      notes = "SN-38 central compartment (B3 in Supplement 7; COMP 3 'SN38' in Supplement 6)."
    ),
    stem = list(
      analyte = "intestinal crypt stem cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Stem cells per intestinal crypt (SC in Supplement 7 Eq. 8; COMP 7 'SC' in Supplement 6)."
    ),
    ppc1 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 1)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "First proliferative progenitor transit compartment (PPC1 in Supplement 7 Eq. 9; COMP 8 'TADC1' in Supplement 6)."
    ),
    ppc2 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 2)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Second proliferative progenitor transit compartment (PPC2 in Supplement 7 Eq. 10; COMP 9 'TADC2' in Supplement 6)."
    ),
    ppc3 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 3)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Third proliferative progenitor transit compartment (PPC3 in Supplement 7 Eq. 11; COMP 10 'TADC3' in Supplement 6)."
    ),
    ppc4 = list(
      analyte = "intestinal crypt proliferative progenitor cells (division stage 4)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fourth proliferative progenitor transit compartment (PPC4 in Supplement 7 Eq. 12; COMP 11 'TADC4' in Supplement 6)."
    ),
    ent1 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 1)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "First enterocyte villus migration compartment (ENT1 in Supplement 7 Eq. 13; COMP 12 'ENT1' in Supplement 6)."
    ),
    ent2 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 2)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Second enterocyte villus migration compartment (ENT2 in Supplement 7 Eq. 14; COMP 13 'ENT2' in Supplement 6)."
    ),
    ent3 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 3)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Third enterocyte villus migration compartment (ENT3 in Supplement 7 Eq. 15; COMP 14 'ENT3' in Supplement 6)."
    ),
    ent4 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 4)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fourth enterocyte villus migration compartment (ENT4 in Supplement 7 Eq. 16; COMP 15 'ENT4' in Supplement 6)."
    ),
    ent5 = list(
      analyte = "matured intestinal villus enterocytes (migration stage 5)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fifth enterocyte villus migration compartment (ENT5 in Supplement 7 Eq. 17; COMP 16 'ENT5' in Supplement 6)."
    ),
    citrulline = list(
      analyte = "citrulline",
      units = "nM",
      specimen = "plasma",
      verified = TRUE,
      notes = "Endogenous plasma citrulline concentration state (Cit in Supplement 7 Eq. 21; COMP 21 'PD' in Supplement 6)."
    ),
    moderator1 = list(
      analyte = "hypothetical SN-38 tolerance transit pool (stage 1)",
      units = "umol/kg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "First tolerance transit compartment driven by central_sn38 without mass transfer (Tol1 in Supplement 7 Eq. 22; COMP 22 'Tol1' in Supplement 6)."
    ),
    moderator2 = list(
      analyte = "hypothetical SN-38 tolerance transit pool (stage 2)",
      units = "umol/kg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Second tolerance transit compartment (Tol2 in Supplement 7 Eq. 23; COMP 23 'Tol2' in Supplement 6)."
    ),
    moderator3 = list(
      analyte = "hypothetical SN-38 tolerance transit pool (stage 3)",
      units = "umol/kg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Third tolerance transit compartment (Tol3 in Supplement 7 Eq. 24; COMP 24 'Tol3' in Supplement 6)."
    ),
    moderator4 = list(
      analyte = "hypothetical SN-38 tolerance transit pool (stage 4)",
      units = "umol/kg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Terminal tolerance transit compartment attenuating SN-38 cytotoxicity (Tol4 in Supplement 7 Eq. 25; COMP 25 'Tol4' in Supplement 6)."
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 24L,
    n_studies = 1L,
    disease_state = "Healthy Sprague-Dawley rats evaluated for chemotherapy-induced gastrointestinal toxicity",
    dose_range = paste(
      "Intraperitoneal irinotecan in 5% dextrose (n = 3 per group): single",
      "dose 12.5, 25, 50, or 100 mg/kg on day 1; twice-weekly (BIW) 6.25 or",
      "25 mg/kg on days 1 and 4; once-daily (QD) 1.8 or 7.2 mg/kg for 7 days."
    ),
    regions = "Preclinical (Takeda Pharmaceutical International)",
    notes = paste(
      "Serial plasma sampling from the same animals for TK (0.5, 1, 3, 7, 24 h",
      "on day 1, plus day 4 in multiple-dose groups) and citrulline TD",
      "(predose, 7 h on day 1, and days 2-9, 11, 13, 15, 17). Eight dose",
      "groups (n = 3 each; 24 rats total) informed TK; the 1.8 mg/kg QD group",
      "was excluded from the citrulline TD fit (Supplement 6: IGNORE GRP.EQ.7,",
      "leaving 21 rats in Figure 3). Sequential NONMEM VI FOCE-I estimation:",
      "irinotecan TK first, then joint SN-38 TK with IIV/covariance, then",
      "citrulline TD conditional on individual posthoc TK parameters (Table 1)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Irinotecan TK parameters (Table 1). Per-hour rates are multiplied
    # by 24 to place the full system on the day time base of Supplement 6.
    # ------------------------------------------------------------------
    lvmax <- log(20.6 * 24)
    label("Maximum rate of conversion from irinotecan to SN-38 (nmol/day/kg)") # Table 1 Vmax = 20.6 nmol/hour/kg (23.3% RSE); x24 = 494.4 nmol/day/kg
    lkm <- log(91.5)
    label("Concentration for half-maximum conversion from irinotecan to SN-38 (nM)") # Table 1 km = 91.5 nM (26.4% RSE)
    lcl <- log(0.178 * 24)
    label("Nonsaturable clearance of irinotecan (L/day/kg)") # Table 1 CL = 0.178 L/hour/kg (14.2% RSE); x24 = 4.272 L/day/kg (Supp 6: 4.27)
    lvc <- log(0.499)
    label("Central volume of distribution of irinotecan (L/kg)") # Table 1 V1 = 0.499 L/kg (14.2% RSE)
    lq <- log(0.0614 * 24)
    label("Intercompartmental clearance of irinotecan (L/day/kg)") # Table 1 Q = 0.0614 L/hour/kg (16.6% RSE); x24 = 1.4736 L/day/kg (Supp 6: 1.47)
    lvp <- log(0.229)
    label("Peripheral volume of distribution of irinotecan (L/kg)") # Table 1 V4 = 0.229 L/kg (14.2% RSE)
    lka <- fixed(log(10 * 24))
    label("Absorption rate constant of irinotecan (1/day)") # Table 1 ka = 10 1/hour (NA); Supp 6 TH3 = 240 FIX 1/day
    ldmaxp <- log(430)
    label("Coefficient for maximum irinotecan presystemic loss during absorption (mg/kg)") # Table 1 Dmaxp = 430 mg/kg (20.0% RSE)
    led50_presystemic_irinotecan <- log(458)
    label("Dose of half-maximum irinotecan presystemic loss during absorption (mg/kg)") # Table 1 Dmp = 458 mg/kg (19.1% RSE)

    # ------------------------------------------------------------------
    # SN-38 TK parameters (Table 1).
    # ------------------------------------------------------------------
    lcl_sn38 <- log(0.464 * 24)
    label("Clearance of SN-38 (L/day/kg)") # Table 1 CLm = 0.464 L/hour/kg (4.6% RSE); x24 = 11.136 L/day/kg (Supp 6: 11.1)
    lvc_sn38 <- fixed(log(0.01))
    label("Central volume of distribution of SN-38 (L/kg)") # Table 1 Vm = 0.01 L/kg (NA); Supp 6 TH11 = 0.01 FIX
    lfm_sn38 <- log(0.00275)
    label("Fraction of nonsaturable irinotecan clearance converted to SN-38 (fraction)") # Table 1 fm,lin = 0.00275 (19.5% RSE)
    lka_sn38 <- log(1.47 * 24)
    label("Presystemic absorption rate constant of SN-38 (1/day)") # Table 1 kam = 1.47 1/hour (18.0% RSE); x24 = 35.28 1/day
    ldmaxm <- log(0.021)
    label("Coefficient for presystemic absorption of SN-38 (mg/kg)") # Table 1 Dmaxm = 0.021 mg/kg (21.2% RSE)
    led50_presystemic_sn38 <- log(4.16)
    label("Dose of half-maximum presystemic absorption of SN-38 (mg/kg)") # Table 1 Dmm = 4.16 mg/kg (38.5% RSE)

    # ------------------------------------------------------------------
    # Intestinal crypt-villus cell dynamics & citrulline TD (Table 1).
    # nPPC = 4 is encoded structurally by compartments ppc1..ppc4.
    # ------------------------------------------------------------------
    lrbase_stem <- fixed(log(10))
    label("Steady-state number of stem cells per crypt (cells)") # Table 1 SCss = 10 cells (NA); Supp 6 TH16 = 10 FIX (Shankaran 2018)
    lkgrow_stem <- fixed(log(1.5))
    label("Stem cell doubling rate constant (1/day)") # Table 1 k1 = 1.5 1/day (NA); Supp 6 TH17 = 1.5 FIX (Shankaran 2018)
    lk_ppc <- fixed(log(2))
    label("Proliferative progenitor cell doubling rate constant (1/day)") # Table 1 k2 = 2 1/day (NA); Supp 6 TH18 = 2 FIX (Shankaran 2018)
    lk_ent <- fixed(log(2.25))
    label("Matured enterocyte transit and shedding rate constant (1/day)") # Table 1 k3 = 2.25 1/day (NA); Supp 6 TH19 = 2.25 FIX (Shankaran 2018)
    cv_ratio <- fixed(7)
    label("Number of crypts feeding each villus (unitless)") # Table 1 CV = 7 crypt/villus (NA); Supp 6 TH20 = 7 FIX (Shankaran 2018)
    lkkill <- log(12.6)
    label("Cytotoxic kill rate constant by SN-38 (1/uM/day)") # Table 1 kkill = 12.6 1/day/uM (5.3% RSE)
    lpow_feedback <- log(0.602)
    label("Feedback exponent on stem cell proliferation (unitless)") # Table 1 gamma = 0.602 (30.6% RSE)
    hill <- fixed(1)
    label("Hill coefficient on residual fraction of proliferative cells for cytotoxicity (unitless)") # Table 1 hill = 1 (NA); Supp 6 TH27 = 1 FIX
    lrbase <- log(90100)
    label("Baseline plasma citrulline concentration (nM)") # Table 1 BL = 90,100 nM (1.4% RSE)
    lkout <- fixed(log(8.52))
    label("Elimination rate constant of plasma citrulline (1/day)") # Table 1 kout = 8.52 1/day (NA); Supp 6 TH24 = 8.52 FIX
    lktol <- fixed(log(0.256))
    label("Transit rate constant for tolerance development (1/day)") # Table 1 kt = 0.256 1/day (NA); Supp 6 TH25 = 0.256 FIX
    ltol_coef <- fixed(log(34400))
    label("Tolerance inhibition coefficient for SN-38 cytotoxicity (1/uM)") # Table 1 tol = 34,400 1/uM (NA); Supp 6 TH26 = 34400 FIX

    # ------------------------------------------------------------------
    # Inter-individual variability (Table 1, final simultaneous TK fit
    # and TD fit; log-normal variances and covariance).
    # ------------------------------------------------------------------
    etaldmaxp ~ 0.000121 # Table 1 SN-38 TK joint fit 'IIV on Dmaxp' = 0.000121 (47.4% RSE; step-1 irinotecan-only fit was 0.000141)
    etalvmax + etalcl_sn38 ~ c(0.195, 0.103, 0.0706) # Table 1 SN-38 TK joint fit 'IIV on Vmax' = 0.195 (33.2% RSE), 'Cov between Vmax and CLm' = 0.103 (40.9% RSE, r = 0.878), 'IIV on CLm' = 0.0706 (45.2% RSE)
    etalrbase ~ 0.0119 # Table 1 TD 'IIV on BL' = 0.0119 (60.0% RSE)

    # ------------------------------------------------------------------
    # Proportional residual error (Table 1 reports NONMEM $SIGMA variances
    # for Y = IPRE*(1 + ERR(1)); converted to SD = sqrt(variance)).
    # ------------------------------------------------------------------
    propSd <- sqrt(0.038)
    label("Proportional residual SD for plasma irinotecan (fraction)") # Table 1 Irinotecan TK 'Residual error' variance = 0.038 (15.7% RSE); SD = 0.1949
    propSd_sn38 <- sqrt(0.0511)
    label("Proportional residual SD for plasma SN-38 (fraction)") # Table 1 SN-38 TK 'Residual error' variance = 0.0511 (12.3% RSE); SD = 0.2261
    propSd_citrulline <- sqrt(0.028)
    label("Proportional residual SD for plasma citrulline (fraction)") # Table 1 TD 'Residual error' variance = 0.028 (17.9% RSE); SD = 0.1673
  })

  model({
    # 1. Individual parameters
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    dmaxp <- exp(ldmaxp + etaldmaxp)
    ed50_presystemic_irinotecan <- exp(led50_presystemic_irinotecan)

    cl_sn38 <- exp(lcl_sn38 + etalcl_sn38)
    vc_sn38 <- exp(lvc_sn38)
    fm_sn38 <- exp(lfm_sn38)
    ka_sn38 <- exp(lka_sn38)
    dmaxm <- exp(ldmaxm)
    ed50_presystemic_sn38 <- exp(led50_presystemic_sn38)

    rbase_stem <- exp(lrbase_stem)
    kgrow_stem <- exp(lkgrow_stem)
    k_ppc <- exp(lk_ppc)
    k_ent <- exp(lk_ent)
    kkill <- exp(lkkill)
    pow_feedback <- exp(lpow_feedback)
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout)
    ktol <- exp(lktol)
    tol_coef <- exp(ltol_coef)

    # 2. Micro-constants, steady-state constants, and bioavailabilities
    k12 <- q / vc
    k21 <- q / vp
    kel_sn38 <- cl_sn38 / vc_sn38

    kin <- rbase * kout
    ppc1_ss <- rbase_stem * (kgrow_stem / k_ppc)
    enbl <- 16 * rbase_stem * (kgrow_stem / k_ent) * cv_ratio

    # Saturable presystemic loss and SN-38 formation (Eqs. 6-7; Supp 6)
    f_loss <- dmaxp / (ed50_presystemic_irinotecan + DOSE)
    fdepot <- 1 - f_loss
    fdepot_sn38 <- f_loss * dmaxm / (ed50_presystemic_sn38 + DOSE)

    # 3. Concentrations and derived cytotoxicity / feedback terms
    # Amounts are in umol/kg and volumes in L/kg -> amount/V is in uM;
    # multiplying by 1000 yields nM (Supp 6 S1 = V1/1000, S3 = Vm/1000).
    Cc <- central / vc * 1000
    c_sn38_um <- central_sn38 / vc_sn38
    Cc_sn38 <- c_sn38_um * 1000

    ent_total <- ent1 + ent2 + ent3 + ent4 + ent5
    ent_res_frac <- ent_total / (5 * enbl)
    fdbc <- (1 / ent_res_frac)^pow_feedback
    # Supp 6 line 100: tolerance concentration is moderator4 / vc_sn38 (uM)
    kl_tadc <- kkill * c_sn38_um / (1 + tol_coef * moderator4 / vc_sn38)

    # 4. ODE system -- TK of irinotecan and SN-38 (Eqs. 1-5; Supp 6)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (vmax / (km + Cc) + cl) * central / vc - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(depot_sn38) <- -ka_sn38 * depot_sn38
    d/dt(central_sn38) <- ka_sn38 * depot_sn38 + (vmax / (km + Cc) + fm_sn38 * cl) * central / vc - kel_sn38 * central_sn38

    # 5. ODE system -- Intestinal crypt-villus cell dynamics (Eqs. 8-17)
    d/dt(stem) <- kgrow_stem * rbase_stem * fdbc - kgrow_stem * stem - kl_tadc * stem * (abs(rbase_stem / stem))^hill
    d/dt(ppc1) <- kgrow_stem * stem - k_ppc * ppc1 - kl_tadc * ppc1 * (abs(ppc1_ss / ppc1))^hill
    d/dt(ppc2) <- 2 * k_ppc * ppc1 - k_ppc * ppc2 - kl_tadc * ppc2 * (abs(2 * ppc1_ss / ppc2))^hill
    d/dt(ppc3) <- 2 * k_ppc * ppc2 - k_ppc * ppc3 - kl_tadc * ppc3 * (abs(4 * ppc1_ss / ppc3))^hill
    d/dt(ppc4) <- 2 * k_ppc * ppc3 - k_ppc * ppc4 - kl_tadc * ppc4 * (abs(8 * ppc1_ss / ppc4))^hill

    d/dt(ent1) <- 2 * cv_ratio * k_ppc * ppc4 - k_ent * ent1
    d/dt(ent2) <- k_ent * (ent1 - ent2)
    d/dt(ent3) <- k_ent * (ent2 - ent3)
    d/dt(ent4) <- k_ent * (ent3 - ent4)
    d/dt(ent5) <- k_ent * (ent4 - ent5)

    # 6. ODE system -- Plasma citrulline turnover and tolerance (Eqs. 21-25)
    d/dt(citrulline) <- ent_res_frac * kin - kout * citrulline

    d/dt(moderator1) <- ktol * (central_sn38 - moderator1)
    d/dt(moderator2) <- ktol * (moderator1 - moderator2)
    d/dt(moderator3) <- ktol * (moderator2 - moderator3)
    d/dt(moderator4) <- ktol * (moderator3 - moderator4)

    # 7. Initial conditions (Supplement 7 lines 38-42; Supp 6 lines 82-92)
    stem(0) <- rbase_stem
    ppc1(0) <- ppc1_ss
    ppc2(0) <- 2 * ppc1_ss
    ppc3(0) <- 4 * ppc1_ss
    ppc4(0) <- 8 * ppc1_ss
    ent1(0) <- enbl
    ent2(0) <- enbl
    ent3(0) <- enbl
    ent4(0) <- enbl
    ent5(0) <- enbl
    citrulline(0) <- rbase

    # 8. Bioavailability (Eqs. 6-7; Supp 6 lines 79-80)
    f(depot) <- fdepot
    f(depot_sn38) <- fdepot_sn38

    # 9. Derived PD metrics and observation error models
    pct_ent_loss <- (1 - ent_res_frac) * 100
    pct_cit_change <- (citrulline - rbase) / rbase * 100

    Cc ~ prop(propSd)
    Cc_sn38 ~ prop(propSd_sn38)
    citrulline ~ prop(propSd_citrulline)
  })
}
