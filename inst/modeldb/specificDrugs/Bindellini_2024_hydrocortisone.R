Bindellini_2024_hydrocortisone <- function() {
  description <- paste(
    "Joint population pharmacokinetic-pharmacodynamic model of oral and",
    "intravenous hydrocortisone and the endogenous hypothalamic-pituitary-adrenal",
    "(HPA) axis (ACTH and cortisol) in healthy male adults (n = 29; Bindellini",
    "2024). Oral hydrocortisone immediate-release granules (0.5-20 mg) enter a",
    "central cortisol compartment through a Savic transit-compartment absorption",
    "model with dose-dependent mean transit time, inter-occasion variability on",
    "MTT, and logit-normal bioavailability. Two-compartment cortisol disposition",
    "acts on unbound cortisol computed from saturable corticosteroid-binding",
    "globulin (CBG) binding and linear albumin binding, with theory-based",
    "allometric body-weight scaling (70 kg reference). Endogenous ACTH is",
    "modelled as a baseline turnover process plus two circadian Lorentzian surges",
    "(morning peak at 06:18 with body-weight power scaling on amplitude, midday",
    "peak at 11:48) inhibited by unbound cortisol via a sigmoidal Imax feedback",
    "loop and suppressed by dexamethasone; ACTH drives adrenal cortisol",
    "production via a sigmoidal Emax function. Model time is clock time in hours",
    "after midnight (00:00)."
  )
  reference <- paste(
    "Bindellini D, Michelet R, Aulin LBS, Melin J, Neumann U, Blankenstein O,",
    "Huisinga W, Whitaker MJ, Ross R, Kloft C.",
    "A quantitative modeling framework to understand the physiology of the",
    "hypothalamic-pituitary-adrenal axis and interaction with cortisol",
    "replacement therapy.",
    "J Pharmacokinet Pharmacodyn. 2024;51(6):809-824.",
    "doi:10.1007/s10928-024-09934-7.",
    "NONMEM control stream (FinalModel.mod) published by the authors at",
    "https://github.com/Kloft-Lab/Bindellini-et-al._EndogenousACTH-cortisol-HC_PK_NONMEM_script.",
    sep = " "
  )
  vignette <- "Bindellini_2024_hydrocortisone"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of cortisol disposition with 70 kg reference",
        "(exponent 0.75 on CL and Q, 1 on Vc and Vp) and power covariate on",
        "the morning ACTH surge amplitude SA1: (WT / 70)^6.53 (Table 2 and",
        "FinalModel.mod). Study cohort median 81.7 kg, range 64.7-102 kg",
        "(Table 1)."
      ),
      source_name = "BW"
    ),
    TRANSCORTIN = list(
      description = "Plasma corticosteroid-binding globulin (CBG) concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets saturable CBG binding capacity with one binding site per CBG",
        "molecule (MW 52 kDa): Bmax (nmol/L) = TRANSCORTIN (mg/L = ug/mL) *",
        "1000 / 52 * exp(lbs_cbg + etalbs_cbg). Measured CBG was used in Study",
        "2; the authors substituted 22.4 mg/L (ug/mL) when unmeasured in Study",
        "1 (FinalModel.mod: 'IF(CBG.EQ.-99) CBG2=22.4; CBGmol=CBG2*1000/52')."
      ),
      source_name = "CBG"
    ),
    CONMED_DEXAMETHASONE = list(
      description = "Dexamethasone co-medication indicator for endogenous ACTH suppression",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "0 = no dexamethasone (physiological endogenous HPA axis; FinalModel.mod",
        "FLAG == 20, IDEX = 1), 1 = multiple-dose dexamethasone suppression",
        "active (FinalModel.mod FLAG != 20, IDEX = 1 - 10000/10000 = 0, fully",
        "suppressing pulsatile ACTH surges while leaving basal secretion Kin",
        "unchanged)."
      ),
      source_name = "FLAG != 20"
    ),
    DOSE = list(
      description = "Administered oral hydrocortisone dose level for the dose-dependent MTT power term",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the dose-dependent mean transit time of oral hydrocortisone",
        "granules, MTT = exp(lmtt + iov_mtt) * (DOSE / 5)^0.179, centred at",
        "5 mg (Table 2; FinalModel.mod 'MTT=THETA(26)*(DOSECOV/5)**THETA(36)*EXP(VAR)').",
        "Carried in mg because event-table amt is in nmol (1 mg = 2758.925 nmol,",
        "MW 362.46 g/mol). Set to 0 (or 5) during endogenous-only or IV-bolus",
        "periods; when DOSE <= 0 the model defaults the MTT factor to the 5 mg",
        "reference so transit rate constants remain finite."
      ),
      source_name = "DOSE / DOSECOV"
    ),
    OCC = list(
      description = "Integer occasion index selecting inter-occasion variability on oral hydrocortisone MTT",
      units = "(categorical)",
      type = "categorical",
      reference_category = 0,
      notes = paste(
        "1 to 5 select the five independent same-variance IOV etas on MTT",
        "(FinalModel.mod FLAG = 1, 2, 3, 4, 6 corresponding to 0.5, 2, 5, 10,",
        "and 20 mg oral hydrocortisone occasions; omega^2 = 0.0787, 28.6% CV).",
        "Set OCC = 0 during endogenous-only or IV-bolus periods (iov_mtt = 0)."
      ),
      source_name = "FLAG (1, 2, 3, 4, 6)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened on all parameters with IIV via stepwise covariate modeling",
        "(forward p < 0.05, backward p < 0.005) and not retained in the final",
        "model (Methods 'Step 2' and Results 'Step 2'). Cohort median 38.5",
        "years, range 21.0-60.0 years (Table 1)."
      ),
      source_name = "AGE"
    )
  )

  paper_specific_parameters <- c("n_surge", "nsalb")

  compartmentData <- list(
    depot = list(
      analyte = "hydrocortisone",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    effect = list(
      analyte = "adrenocorticotropic hormone (ACTH)",
      units = "pmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    central = list(
      analyte = "cortisol",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "cortisol",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 2L,
    age_range = "21.0-60.0 years",
    age_median = "38.5 years",
    weight_range = "64.7-102 kg",
    weight_median = "81.7 kg",
    sex_female_pct = 0,
    disease_state = "Healthy male adult volunteers (simulated forward to adult patients with mild and severe congenital adrenal hyperplasia)",
    dose_range = paste(
      "Study 1 (n = 16, NCT02777268): dexamethasone suppression plus single oral",
      "doses of 0.5, 2, 5, and 10 mg hydrocortisone immediate-release granules.",
      "Study 2 (n = 13 analysed, 14 enrolled, NCT01960530): 24 h unperturbed",
      "endogenous sampling plus crossover dexamethasone-only, dexamethasone +",
      "20 mg oral hydrocortisone granules, and dexamethasone + 20 mg IV bolus",
      "hydrocortisone."
    ),
    regions = "United Kingdom (South East Wales Research Ethics Committee)",
    n_observations = "1865 intervention total cortisol, 325 endogenous total cortisol, and 310 endogenous ACTH concentrations",
    notes = paste(
      "Bindellini 2024 Methods 'ACTH and cortisol clinical trial database' and",
      "Table 1. One Study 2 participant was excluded because pre-dose ACTH",
      "exceeded 20 pg/mL under dexamethasone suppression. Race/ethnicity was",
      "not reported. Unbound cortisol observations were excluded from the final",
      "joint estimation (FinalModel.mod IGNORE(DVID.EQ.2))."
    )
  )

  ini({
    # ---- Hydrocortisone / cortisol PK (Table 2 Step 3 and FinalModel.mod) ----
    lka <- log(24); label("Oral hydrocortisone first-order absorption rate constant Ka (1/h)") # Table 2 Step 3 'Ka [1/h]' = 24.0; FinalModel.mod THETA(25) = 24
    lmtt <- log(0.868); label("Mean transit time of oral hydrocortisone at 5 mg dose MTT (h)") # Table 2 Step 3 'MTT [h] (5 mg dose)' = 0.868; FinalModel.mod THETA(26) = 0.868
    cov_dose_mtt <- 0.179; label("Power exponent of oral hydrocortisone dose on MTT (unitless)") # Table 2 Step 3 'Power Dose-MTT' = 0.179; FinalModel.mod THETA(36) = 0.179
    lntr <- log(2.12); label("Number of transit compartments for oral hydrocortisone absorption Ntr (unitless)") # Table 2 Step 3 'Ntr' = 2.12; FinalModel.mod THETA(34) = 2.12
    logitfdepot <- qlogis(0.344); label("Logit oral bioavailability of hydrocortisone granules F (unitless)") # Table 2 Step 3 'F' = 0.344; FinalModel.mod THETA(27) = 0.344, logit-normal IIV
    lcl <- log(106); label("Unbound cortisol clearance at 70 kg CL (L/h)") # Table 2 Step 3 'CL [L/h] (70 kg)' = 106; FinalModel.mod THETA(28) = 106
    lvc <- log(2.15); label("Cortisol central volume of distribution at 70 kg Vc (L)") # Table 2 Step 3 'VC [L] (70 kg)' = 2.15; FinalModel.mod THETA(29) = 2.15
    lq <- log(89.9); label("Cortisol intercompartmental clearance at 70 kg Q (L/h)") # Table 2 Step 3 'Q [L/h] (70 kg)' = 89.9; FinalModel.mod THETA(30) = 89.9
    lvp <- log(61.7); label("Cortisol peripheral volume of distribution at 70 kg Vp (L)") # Table 2 Step 3 'Vp [L] (70 kg)' = 61.7; FinalModel.mod THETA(31) = 61.7
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of body weight on CL and Q (unitless)") # Table 2 footnote and FinalModel.mod '(BW/70)**0.75'
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight on Vc and Vp (unitless)") # Table 2 footnote and FinalModel.mod '(BW/70)'

    # ---- Cortisol plasma protein binding and initial central amount ----
    lkd_cbg <- fixed(log(9.71)); label("Equilibrium dissociation constant of cortisol for CBG Kd, from Melin 2018 (nmol/L)") # Table 2 Step 3 'Kd [nmol/L]' = 9.71*; FinalModel.mod THETA(32) = 9.71 FIX
    nsalb <- fixed(4.15); label("Ratio of albumin-bound to unbound cortisol NS, from Melin 2018 (unitless)") # Table 2 Step 3 'NS' = 4.15*; FinalModel.mod THETA(33) = 4.15 FIX
    lbs_cbg <- fixed(log(1)); label("Cortisol binding sites per CBG molecule NCBG, from Melin 2018 (unitless)") # FinalModel.mod THETA(13) = 1 FIX
    lrbase_cortisol <- fixed(log(15.7)); label("Initial central cortisol amount at t = 0 IBASE (nmol)") # FinalModel.mod THETA(35) = 15.7 FIX ('A_0(3)=IBASE')

    # ---- Endogenous ACTH circadian secretion and elimination (Table 2 Step 3 and FinalModel.mod) ----
    # Note: Table 2 prints SA1 and SA2 in [pmol/h]; FinalModel.mod integrates ACTH
    # directly as concentration in pmol/L without a volume parameter, so SA1 and SA2
    # enter d/dt(effect) in pmol/(L*h) (implicit 1 L distribution volume).
    lsurge_amp_morning <- log(1300); label("Morning ACTH surge amplitude at 70 kg SA1 (pmol/(L*h))") # Table 2 Step 3 'SA1 [pmol/h] (70 kg)' = 1300; FinalModel.mod THETA(1) = 1300
    cov_wt_surge_amp_morning <- 6.53; label("Power exponent of body weight on morning ACTH surge amplitude SA1 (unitless)") # Table 2 Step 3 'Power BW-SA1' = 6.53; FinalModel.mod THETA(37) = 6.53
    lsurge_width_morning <- log(0.606); label("Morning ACTH surge width SW1 (h)") # Table 2 Step 3 'SW1 [h]' = 0.606; FinalModel.mod THETA(2) = 0.606
    tacro_morning <- 6.3; label("Clock peak time of morning ACTH surge Pt1; 06:18 hh:mm (h)") # Table 2 Step 3 'Pt1 [hh:mm]' = 06:18; FinalModel.mod THETA(3) = 15.3 h after 15:00 = 06:18
    lsurge_amp_midday <- log(50); label("Midday ACTH surge amplitude SA2 (pmol/(L*h))") # Table 2 Step 3 'SA2 [pmol/h]' = 50.0; FinalModel.mod THETA(4) = 50
    lsurge_width_midday <- log(2.33); label("Midday ACTH surge width SW2 (h)") # Table 2 Step 3 'SW2 [h]' = 2.33; FinalModel.mod THETA(20) = 2.33
    tacro_midday <- 11.8; label("Clock peak time of midday ACTH surge Pt2; 11:48 hh:mm (h)") # Table 2 Step 3 'Pt2 [hh:mm]' = 11:48; FinalModel.mod THETA(5) = 20.8 h after 15:00 = 11:48
    n_surge <- fixed(4); label("Surge function even shape exponent n (unitless)") # Table 2 Step 3 'n' = 4*; FinalModel.mod exponent 4
    lkout <- log(0.613); label("ACTH first-order elimination rate constant Kout (1/h)") # Table 2 Step 3 'Kout [1/h]' = 0.613; FinalModel.mod THETA(6) = 0.613
    lrbase <- log(1.29); label("Baseline ACTH concentration Base (pmol/L)") # Table 2 Step 3 'Base [pmol/L]' = 1.29; FinalModel.mod THETA(9) = 1.29
    imax_dexamethasone <- fixed(1); label("Maximum fractional suppression of ACTH pulsatile secretion by dexamethasone IDEX (fraction)") # Table 2 Step 3 'IDEX (%)' = 100*; FinalModel.mod THETA(21) = 10000 FIX / 10000

    # ---- ACTH-dependent cortisol production and cortisol-mediated ACTH feedback ----
    lec50 <- log(6.63); label("ACTH concentration for half-maximal cortisol production EC50 (pmol/L)") # Table 2 Step 3 'EC50 [pmol/L]' = 6.63; FinalModel.mod THETA(11) = 6.63
    lemax <- log(5400); label("Maximum adrenal cortisol production rate Emax (nmol/h)") # Table 2 Step 3 'Emax [nmol/h]' = 5400; FinalModel.mod THETA(10) = 5400
    hill_cortisol <- 2.94; label("Hill coefficient for ACTH-dependent cortisol production gammaE (unitless)") # Table 2 Step 3 'gammaE' = 2.94; FinalModel.mod THETA(12) = 2.94
    lic50 <- log(4.60); label("Unbound cortisol concentration for half-maximal ACTH suppression IC50 (nmol/L)") # Table 2 Step 3 'IC50 [nmol/L]' = 4.60; FinalModel.mod THETA(8) = 4.6
    imax <- fixed(0.999); label("Maximum fractional inhibition of ACTH pulsatile secretion by unbound cortisol Imax (fraction)") # Table 2 Step 3 'Imax (%)' = 99.9*; FinalModel.mod THETA(7) = 9990 FIX / 10000
    hill_acth <- 5.33; label("Hill coefficient for cortisol-dependent ACTH suppression gammaI (unitless)") # Table 2 Step 3 'gammaI' = 5.33; FinalModel.mod THETA(22) = 5.33

    # ---- Inter-individual variability (FinalModel.mod $OMEGA; exact match to Table 2 CV%) ----
    etalsurge_amp_morning ~ 0.184 # FinalModel.mod $OMEGA 1 = 0.184; Table 2 'omega SA1' = 44.9% CV
    etalkout ~ 0.253 # FinalModel.mod $OMEGA 2 = 0.253; Table 2 'omega Kout' = 53.7% CV
    # FinalModel.mod $OMEGA BLOCK(2) gives cov = 0.0626 (r = 0.951, matching text '95.0%');
    # Table 2 printed 0.0686, which exceeds sqrt(0.0589 * 0.0736) = 0.0658 and is non-PD.
    etalrbase + etalec50 ~ c(0.0589, 0.0626, 0.0736) # FinalModel.mod $OMEGA BLOCK(2); Table 2 Base 24.6% CV, EC50 27.6% CV, r = 95.0%
    etalntr ~ 0.17 # FinalModel.mod $OMEGA 10 = 0.17; Table 2 'omega Ntr' = 43.0% CV
    etalogitfdepot ~ 0.207 # FinalModel.mod $OMEGA 11 = 0.207 on logit(F); Table 2 'omega F' = 48.0% CV
    etalcl ~ 0.013 # FinalModel.mod $OMEGA 12 = 0.013; Table 2 'omega CL' = 11.4% CV
    etalvp ~ 0.0148 # FinalModel.mod $OMEGA 15 = 0.0148; Table 2 'omega Vp' = 12.2% CV
    etalbs_cbg ~ fixed(0.049) # FinalModel.mod $OMEGA 5 = 0.049 FIX ('IIV_NCBG', from Melin 2018)
    etalrbase_cortisol ~ fixed(0.091) # FinalModel.mod $OMEGA 23 = 0.091 FIX ('IIV_Base')

    # ---- Inter-occasion variability on oral hydrocortisone MTT (5 occasions) ----
    etaiov_mtt_1 ~ 0.0787 # FinalModel.mod $OMEGA BLOCK(1) 0.0787; Table 2 'omega MTT' IOV = 28.6% CV
    etaiov_mtt_2 ~ fixed(0.0787) # FinalModel.mod $OMEGA BLOCK(1) SAME (occasion 2)
    etaiov_mtt_3 ~ fixed(0.0787) # FinalModel.mod $OMEGA BLOCK(1) SAME (occasion 3)
    etaiov_mtt_4 ~ fixed(0.0787) # FinalModel.mod $OMEGA BLOCK(1) SAME (occasion 4)
    etaiov_mtt_5 ~ fixed(0.0787) # FinalModel.mod $OMEGA BLOCK(1) SAME (occasion 5)

    # ---- Residual unexplained variability (log-transform-both-sides, FinalModel.mod $ERROR) ----
    # FinalModel.mod uses Y = LOG(IPRED) + THETA * EPS(1) with $SIGMA 1 FIX:
    # THETA(17) = 0.146 for total cortisol (14.7% CV) and THETA(15) = 0.252 for ACTH (25.6% CV).
    # Table 2 reported 39.5% and 53.7% by applying sqrt(exp(theta) - 1) to the SDs as if variances.
    expSd <- 0.146; label("Log-scale residual SD of total plasma cortisol (unitless)") # FinalModel.mod THETA(17) 'PROP_ERR_CORT' = 0.146
    expSd_acth <- 0.252; label("Log-scale residual SD of plasma ACTH (unitless)") # FinalModel.mod THETA(15) 'PROP_ERR_ACTH' = 0.252
  })

  model({
    # 1. Derived covariate terms and occasion selection
    dose_eff <- ifelse(DOSE > 0, DOSE, 5)
    iov_mtt <- (OCC == 1) * etaiov_mtt_1 +
      (OCC == 2) * etaiov_mtt_2 +
      (OCC == 3) * etaiov_mtt_3 +
      (OCC == 4) * etaiov_mtt_4 +
      (OCC == 5) * etaiov_mtt_5

    # 2. Individual hydrocortisone / cortisol PK parameters
    ka <- exp(lka)
    mtt <- exp(lmtt) * exp(iov_mtt) * (dose_eff / 5)^cov_dose_mtt
    ntr <- exp(lntr + etalntr)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp

    # 3. Micro-constants and cortisol plasma protein binding
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # CBG binding capacity: TRANSCORTIN (mg/L = ug/mL) * 1000 / 52 kDa -> nmol/L
    bmax <- TRANSCORTIN * 1000 / 52 * exp(lbs_cbg + etalbs_cbg)
    kd_cbg <- exp(lkd_cbg)
    kcbg_amt <- kd_cbg * vc
    bmax_amt <- bmax * vc

    # Unbound cortisol amount in central (positive quadratic root; FinalModel.mod AU).
    # Non-negative clamping guards fractional Hill powers against LSODA undershoot near 0.
    central_pos <- max(central, 0)
    bterm <- central_pos - kcbg_amt * (1 + nsalb) - bmax_amt
    central_unbound <- max(
      (bterm + sqrt(bterm^2 + 4 * kcbg_amt * central_pos * (1 + nsalb))) /
        (2 * (1 + nsalb)),
      0
    )
    Cc_unbound <- central_unbound / vc

    # 4. Endogenous ACTH and HPA-axis feedback parameters
    surge_amp_morning <- exp(lsurge_amp_morning + etalsurge_amp_morning) * (WT / 70)^cov_wt_surge_amp_morning
    surge_width_morning <- exp(lsurge_width_morning)
    surge_amp_midday <- exp(lsurge_amp_midday)
    surge_width_midday <- exp(lsurge_width_midday)
    kout <- exp(lkout + etalkout)
    rbase <- exp(lrbase + etalrbase)
    kin <- rbase * kout

    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax)
    ic50 <- exp(lic50)

    # Circadian clock time in [0, 24) h after midnight (repeats daily)
    t_clock <- t - 24 * floor(t / 24)
    sur1 <- surge_amp_morning / (((t_clock - tacro_morning) / surge_width_morning)^n_surge + 1)
    sur2 <- surge_amp_midday / (((t_clock - tacro_midday) / surge_width_midday)^n_surge + 1)
    dex_factor <- 1 - CONMED_DEXAMETHASONE * imax_dexamethasone

    # Cortisol-mediated negative feedback on ACTH pulsatile secretion
    fl <- 1 - imax * (Cc_unbound^hill_acth) / (Cc_unbound^hill_acth + ic50^hill_acth)
    # ACTH-driven adrenal cortisol production rate (nmol/h)
    effect_pos <- max(effect, 0)
    eacth <- emax * (effect_pos^hill_cortisol) / (ec50^hill_cortisol + effect_pos^hill_cortisol)

    # 5. ODE system
    # Savic transit absorption into depot (f(depot) <- 0 suppresses direct bolus)
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ka * depot
    d/dt(effect) <- kin + (sur1 + sur2) * dex_factor * fl - kout * effect
    d/dt(central) <- eacth - (kel + k12) * central_unbound + k21 * peripheral1 + ka * depot
    d/dt(peripheral1) <- k12 * central_unbound - k21 * peripheral1

    f(depot) <- 0
    effect(0) <- rbase
    central(0) <- exp(lrbase_cortisol + etalrbase_cortisol)

    # 6. Observations and residual error
    Cc <- central / vc
    acth <- effect

    Cc ~ lnorm(expSd)
    acth ~ lnorm(expSd_acth)
  })
}
