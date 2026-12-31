Wattanakul_2021_piperaquine <- function() {
  description <- paste(
    "Population PK / semimechanistic parasite-dynamics PD model of oral",
    "piperaquine in healthy adult volunteers inoculated with Plasmodium",
    "falciparum 3D7 blood-stage parasites (induced blood-stage malaria",
    "volunteer infection study; Wattanakul 2021). PK: two transit",
    "absorption compartments (ka = ktr = 3 / MTT) feeding a",
    "three-compartment disposition model with fixed allometric body-weight",
    "scaling (exponent 0.75 on clearances, 1 on volumes, reference 69.3 kg),",
    "between-subject variability on F, CL/F, Q1/F, Vp1/F, Q2/F and Vp2/F",
    "and between-occasion variability on F and MTT. PD: a three-compartment",
    "parasite life-cycle model (circulating small rings, circulating large",
    "rings / trophozoites / schizonts, sequestered trophozoites / schizonts)",
    "whose maturation, sequestration and schizont-rupture transfers are",
    "switched on and off by smoothed square-wave functions of time since",
    "inoculation over a 38.8 h life cycle; rupture multiplies parasites by",
    "the per-cycle multiplication rate PMR. Piperaquine kills the two",
    "mature-stage pools with a sigmoid Emax function of plasma",
    "concentration. Observed output is total circulating parasites",
    "(small rings + circulating mature stages) on the log scale.",
    sep = " "
  )
  reference <- paste(
    "Wattanakul T, Baker M, Mohrle J, McWhinney B, Hoglund RM, McCarthy JS,",
    "Tarning J. Semimechanistic pharmacokinetic and pharmacodynamic modeling",
    "of piperaquine in a volunteer infection study with Plasmodium",
    "falciparum blood-stage malaria. Antimicrob Agents Chemother.",
    "2021;65(4):e01583-20. doi:10.1128/AAC.01583-20. PMC8097471.",
    sep = " "
  )
  vignette <- "Wattanakul_2021_piperaquine"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Life-cycle stage pools of the semimechanistic parasite model. The
  # register keeps parasite_<stage> names paper-specific because the stage
  # vocabulary does not generalise across parasite species.
  paper_specific_compartments <- c(
    "parasite_smallrings",
    "parasite_mature",
    "parasite_sequestered"
  )

  compartmentData <- list(
    depot = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE),
    parasite_smallrings = list(
      analyte = "Plasmodium falciparum small-ring parasites (P1)",
      units = "parasites",
      specimen = "whole blood",
      verified = TRUE
    ),
    parasite_mature = list(
      analyte = "Plasmodium falciparum circulating large rings, trophozoites and schizonts (P2)",
      units = "parasites",
      specimen = "whole blood",
      verified = TRUE
    ),
    parasite_sequestered = list(
      analyte = "Plasmodium falciparum sequestered trophozoites and schizonts (P3)",
      units = "parasites",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of all clearance (exponent 0.75) and volume",
        "(exponent 1) parameters, normalised to the cohort median of",
        "69.3 kg (Equation 1; Table 1). The same weight converts measured",
        "parasite density to total circulating parasites in the data",
        "(PCIR = parasites/mL x WT x 80 mL/kg, Equation 2) and sets the",
        "individual limit of detection (1 parasite/mL x WT x 80 mL/kg)."
      ),
      source_name = "BW"
    ),
    OCC = list(
      description = "Piperaquine dosing occasion",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "1 = the study's single treatment dose; 2 = the 960 mg piperaquine",
        "rescue dose given for recrudescence in cohorts 3a and 3b (Methods,",
        "'Study design'). Selects the between-occasion random effect on",
        "relative bioavailability and mean transit time. Set OCC = 1 on",
        "every record of a single-dose simulation."
      ),
      source_name = "OCC (implied by the IOV in Table 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    n_observations = 475L,
    age_range = "18-32 years (median 22.5)",
    weight_range = "51.1-86.9 kg (median 69.3)",
    sex_female_pct = 37.5,
    race_ethnicity = c(`Australian White` = 83.3, `Australian Asian` = 4.17, Other = 12.5),
    disease_state = paste(
      "Malaria-naive healthy volunteers inoculated intravenously with about",
      "1,800 viable P. falciparum 3D7-infected erythrocytes on day 0",
      "(induced blood-stage malaria model)."
    ),
    dose_range = paste(
      "Single oral piperaquine phosphate dose of 960 mg (cohort 1), 640 mg",
      "(cohort 2) or 480 mg (cohorts 3a and 3b) on day 7 (cohorts 1 and 3b,",
      "n = 11) or day 8 (cohorts 2 and 3a, n = 13) after inoculation; a",
      "second 960 mg dose treated recrudescence in cohorts 3a and 3b."
    ),
    regions = "Australia (Q-Pharm, Brisbane)",
    trial_registration = "ANZCTRN12613000565741",
    notes = paste(
      "Demographics from Table 1. 475 piperaquine plasma concentrations",
      "(none below the limit of quantification); parasite density by 18S",
      "rRNA qPCR, 8.82 percent of values below the limit of detection and",
      "handled with the M3 method. The PD parameters were estimated",
      "sequentially, driven by the individual post hoc PK parameters."
    )
  )

  paper_specific_parameters <- c(
    "ninoc",
    "f_surviving_inoculum",
    "ldur_parasite_cycle",
    "tsq_delay",
    "f_sequestered_mature",
    "krupture_schizont",
    "lsf_parasite_multiplication",
    "kmat_parasite"
  )

  ini({
    # ---- Piperaquine PK (Table 2; typical values at 69.3 kg) ----
    lmtt <- log(3.05)
    label("Mean absorption transit time MTT (h)")
    # Table 2: MTT (h) = 3.05 (%RSE 5.44; 95% CI 2.66-3.31)
    lcl <- log(52.4)
    label("Apparent elimination clearance CL/F at 69.3 kg (L/h)")
    # Table 2: CL/F (liter/h) = 52.4 (%RSE 10.4; 95% CI 42.2-63.4)
    lvc <- log(542)
    label("Apparent central volume Vc/F at 69.3 kg (L)")
    # Table 2: VC/F (liter) = 542 (%RSE 22.1; 95% CI 349-842)
    lq <- log(2400)
    label("Apparent intercompartmental clearance to peripheral1 Q1/F at 69.3 kg (L/h)")
    # Table 2: Q1/F (liter/h) = 2,400 (%RSE 41.1; 95% CI 1,210-4,670)
    lvp <- log(3320)
    label("Apparent first peripheral volume Vp1/F at 69.3 kg (L)")
    # Table 2: VP1/F (liter) = 3,320 (%RSE 12.7; 95% CI 2,580-4,220)
    lq2 <- log(152)
    label("Apparent intercompartmental clearance to peripheral2 Q2/F at 69.3 kg (L/h)")
    # Table 2: Q2/F (liter/h) = 152 (%RSE 12.3; 95% CI 122-196)
    lvp2 <- log(13500)
    label("Apparent second peripheral volume Vp2/F at 69.3 kg (L)")
    # Table 2: VP2/F (liter) = 13,500 (%RSE 13.0; 95% CI 10,500-17,300)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F (fraction)")
    # Table 2: F = '1 Fixed'
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F, Q1/F and Q2/F (unitless)")
    # Equation 1 text: 'n was set to be equal to 0.75 for clearance parameters'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on Vc/F, Vp1/F and Vp2/F (unitless)")
    # Equation 1 text: 'and 1 for volume parameters'

    # ---- Semimechanistic parasite growth model (Table 3; NONMEM code) ----
    ninoc <- fixed(1800)
    label("Number of viable parasites inoculated (parasites)")
    # Methods: 'initial total number of circulating parasites (PCIR) was set to 1,800'; NONMEM code A_0(7) = 1800*FSURV
    f_surviving_inoculum <- fixed(0.05)
    label("Fraction of inoculated parasites surviving inoculation FSUR (fraction)")
    # Table 3: FSUR (%) = 5, not estimated; NONMEM $THETA 1 FSURV = 0.05
    ldur_parasite_cycle <- fixed(log(38.8))
    label("Duration of the parasite life cycle TPC (h)")
    # Table 3: TPC (h) = 38.8, not estimated (taken from the pooled growth analysis, ref 17)
    kmat_parasite <- fixed(2)
    label("First-order rate constant of parasite maturation kMAT (1/h)")
    # Table 3: kMAT (h-1) = 2, not estimated (arbitrary high value, Results)
    tsq_delay <- 9.74
    label("Delay of sequestration onset after half the life cycle; TSQ = TPC/2 + delay (h)")
    # NONMEM $THETA 4 TSEQ = 9.74 with MMI2 = (24/48)*CYCLE + TSEQ = 29.14 h; Table 3: TSQ (h) = 29.1 (%RSE 4.84; 95% CI 27.7-29.7)
    f_sequestered_mature <- fixed(0.9)
    label("Fraction of mature parasites sequestered per cycle FSQ (fraction)")
    # Table 3: FSQ (%) = 90, not estimated; NONMEM $THETA 5 FSQ = 90 (percent)
    krupture_schizont <- fixed(2)
    label("First-order rate constant of schizont rupture kRUP (1/h)")
    # Table 3: kRUP (h-1) = 2, not estimated
    lsf_parasite_multiplication <- log(15.7)
    label("Parasite multiplication rate per life cycle PMRLC (unitless)")
    # Table 3: PMRLC = 15.7 (%RSE 8.43; 95% CI 14.1-19.9)

    # ---- In vivo parasiticidal effect of piperaquine (Table 3) ----
    lemax <- log(0.289)
    label("Maximum parasite killing rate of piperaquine Emax (1/h)")
    # Table 3: Emax (h-1) = 0.289 (%RSE 5.31; 95% CI 0.262-0.321)
    lec50 <- log(5.43)
    label("Piperaquine plasma concentration at half-maximal killing rate EC50 (ng/mL)")
    # Table 3: EC50 (ng/ml) = 5.43 (%RSE 29.4; 95% CI 1.77-7.33)
    hill <- fixed(2.8)
    label("Hill coefficient of the piperaquine killing function (unitless)")
    # Table 3: gamma = 2.8, not estimated

    # ---- Between-subject variability ----
    # Tables 2 and 3 footnote b: %CV = 100 * sqrt(exp(omega^2) - 1), so
    # omega^2 = log(CV^2 + 1). No IIV on MTT (IOV only) or on Vc/F.
    # Table 2 F IIV 43.7 %CV: log(0.437^2 + 1) = 0.174767
    etalfdepot ~ 0.174767
    # Table 2 CL/F IIV 39.2 %CV: log(0.392^2 + 1) = 0.142943
    etalcl ~ 0.142943
    # Table 2 Q1/F IIV 298 %CV: log(2.98^2 + 1) = 2.29055
    etalq ~ 2.29055
    # Table 2 VP1/F IIV 27.4 %CV: log(0.274^2 + 1) = 0.0723914
    etalvp ~ 0.0723914
    # Table 2 Q2/F IIV 20.7 %CV: log(0.207^2 + 1) = 0.0419564
    etalq2 ~ 0.0419564
    # Table 2 VP2/F IIV 18.8 %CV: log(0.188^2 + 1) = 0.0347337
    etalvp2 ~ 0.0347337
    # NONMEM $OMEGA 2 IIV_CT = 0.00359 (Table 3 TPC IIV 6.00 %CV)
    etaldur_parasite_cycle ~ fixed(0.00359)
    # NONMEM $OMEGA 7 IIV_FOLD = 0.0328 (Table 3 PMRLC IIV 18.3 %CV)
    etalsf_parasite_multiplication ~ fixed(0.0328)
    # Table 3 Emax IIV 23.6 %CV: log(0.236^2 + 1) = 0.0542003
    etalemax ~ 0.0542003
    # Table 3 EC50 IIV 114 %CV: log(1.14^2 + 1) = 0.832735
    etalec50 ~ 0.832735

    # ---- Between-occasion variability (Table 2 footnote d) ----
    # Table 2 F IOV 19.0 %CV: log(0.190^2 + 1) = 0.0354637
    etaiov_fdepot_1 ~ 0.0354637
    # Same variance as occasion 1
    etaiov_fdepot_2 ~ fixed(0.0354637)
    # Table 2 MTT IOV 39.4 %CV: log(0.394^2 + 1) = 0.144305
    etaiov_mtt_1 ~ 0.144305
    # Same variance as occasion 1
    etaiov_mtt_2 ~ fixed(0.144305)

    # ---- Residual error: additive on natural-log-transformed data ----
    expSd <- sqrt(0.114)
    label("Residual SD of log-transformed piperaquine concentration (unitless)")
    # Table 2: sigma = 0.114 (%RSE 5.04; 95% CI 0.091-0.134), read as a variance like the Table 3 sigma; SD = sqrt(0.114) = 0.338
    expSd_parasites <- sqrt(4.69)
    label("Residual SD of log-transformed total circulating parasites (unitless)")
    # Table 3: sigma = 4.69 (%RSE 4.80; 95% CI 3.81-5.55); NONMEM W = SQRT(SIGMA(1,1)) so it is a variance; SD = sqrt(4.69) = 2.17
  })

  model({
    # ---- Piperaquine PK ----
    iov_fdepot <- (OCC == 1) * etaiov_fdepot_1 + (OCC == 2) * etaiov_fdepot_2
    iov_mtt <- (OCC == 1) * etaiov_mtt_1 + (OCC == 2) * etaiov_mtt_2

    allom_cl <- (WT / 69.3)^cov_wt_cl
    allom_v <- (WT / 69.3)^cov_wt_vc

    cl <- exp(lcl + etalcl) * allom_cl
    vc <- exp(lvc) * allom_v
    q <- exp(lq + etalq) * allom_cl
    vp <- exp(lvp + etalvp) * allom_v
    q2 <- exp(lq2 + etalq2) * allom_cl
    vp2 <- exp(lvp2 + etalvp2) * allom_v

    # NONMEM code: NN = 2 transit compartments, KTR = (NN + 1) / MT, so the
    # depot -> transit1 -> transit2 -> central chain has three equal rates.
    mtt <- exp(lmtt + iov_mtt)
    ktr <- 3 / mtt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(central) <- ktr * transit2 - kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- exp(lfdepot + etalfdepot + iov_fdepot)

    # Dose in mg, volume in L -> mg/L; x1000 -> ng/mL (NONMEM S2 = V2/1000).
    Cc <- 1000 * central / vc

    # ---- Parasite life cycle ----
    # Time t is time since inoculation: the square waves are periodic in t.
    dur_parasite_cycle <- exp(ldur_parasite_cycle + etaldur_parasite_cycle)
    sf_parasite_multiplication <- exp(lsf_parasite_multiplication + etalsf_parasite_multiplication)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)

    # Smoothed square waves (Equations 6-8, as coded in the supplement):
    # REG = (|S2 - S1| - (S2 - S1)) / (2 * sqrt(1e-5 + (S2 - S1)^2)) is ~1
    # while S2 < S1 and ~0 otherwise. The windows per cycle (Figure 4) are
    # REG1 9.7-19.4 h (maturation), REG2 TSQ-38.8 h (sequestration) and
    # REG3 38.8-46.9 h (rupture at the end of each cycle).
    pi_c <- 3.14159265359
    mmi1 <- (36 / 48) * dur_parasite_cycle
    per1 <- 2 * pi_c * mmi1 / dur_parasite_cycle
    si1 <- sin((pi_c - per1) / 2)
    si2 <- sin(2 * pi_c * t / dur_parasite_cycle + (pi_c - per1 + 2 * pi_c) / 2)
    dreg1 <- si2 - si1
    reg1 <- (sqrt(dreg1 * dreg1) - dreg1) / (2 * sqrt(1e-5 + dreg1 * dreg1))

    mmi2 <- (24 / 48) * dur_parasite_cycle + tsq_delay
    per2 <- 2 * pi_c * mmi2 / dur_parasite_cycle
    si3 <- sin((pi_c - per2) / 2)
    si4 <- sin(2 * pi_c * t / dur_parasite_cycle + (pi_c - per2) / 2)
    dreg2 <- si4 - si3
    reg2 <- (sqrt(dreg2 * dreg2) - dreg2) / (2 * sqrt(1e-5 + dreg2 * dreg2))

    mmi3 <- (38 / 48) * dur_parasite_cycle
    per3 <- 2 * pi_c * mmi3 / dur_parasite_cycle
    si5 <- sin((pi_c - per3) / 2)
    si6 <- sin(2 * pi_c * t / dur_parasite_cycle + (pi_c - per3 + 3.16 * pi_c) / 2)
    dreg3 <- si6 - si5
    reg3 <- (sqrt(dreg3 * dreg3) - dreg3) / (2 * sqrt(1e-5 + dreg3 * dreg3))

    # Equation 12: sequestration rate that moves FSQ of P2 into P3 between
    # TSQ and the end of the cycle (FSQ as a fraction here).
    ksq <- log(1 / (1 - f_sequestered_mature)) / (dur_parasite_cycle - mmi2)

    # Equation 13 with the code's 1e-6 offsets that keep the power finite.
    cp_eff <- Cc + 1e-6
    eff <- emax * cp_eff^hill / (cp_eff^hill + (ec50 + 1e-6)^hill)

    # Cure: once the total parasite biomass falls below one parasite the
    # multiplication at rupture is switched off (REC1 = 1 / FOLD).
    parasite_total <- parasite_smallrings + parasite_mature + parasite_sequestered
    rec <- 1
    if (parasite_total < 1) rec <- 1 / sf_parasite_multiplication

    # Equations 9, 14 and 15.
    d/dt(parasite_smallrings) <- -kmat_parasite * reg1 * parasite_smallrings +
      krupture_schizont * reg3 * sf_parasite_multiplication * rec * (parasite_mature + parasite_sequestered)
    d/dt(parasite_mature) <- kmat_parasite * reg1 * parasite_smallrings -
      ksq * reg2 * parasite_mature - krupture_schizont * reg3 * parasite_mature -
      eff * parasite_mature
    d/dt(parasite_sequestered) <- ksq * reg2 * parasite_mature -
      krupture_schizont * reg3 * parasite_sequestered - eff * parasite_sequestered

    parasite_smallrings(0) <- ninoc * f_surviving_inoculum

    # Observed: total circulating parasites P1 + P2 (parasites in the whole
    # circulating blood volume), log-transformed with additive error.
    parasites <- parasite_smallrings + parasite_mature

    Cc ~ lnorm(expSd)
    parasites ~ lnorm(expSd_parasites)
  })
}
