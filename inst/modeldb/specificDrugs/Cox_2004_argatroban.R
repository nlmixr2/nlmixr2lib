Cox_2004_argatroban <- function() {
  description <- paste(
    "Sequential two-compartment intravenous population PK and direct-effect",
    "baseline sigmoid Emax PD model for argatroban administered in combination",
    "with a platelet glycoprotein IIb/IIIa receptor antagonist (abciximab or",
    "eptifibatide) in adult patients undergoing percutaneous coronary",
    "intervention (PCI) (Cox 2004). Clearance increases linearly with body",
    "weight centered at the cohort median of 87 kg; no covariates were retained",
    "on other PK parameters or on the activated clotting time (ACT) PD model.",
    "PK residual error is combined proportional and additive; PD residual error",
    "on ACT is proportional.",
    sep = " "
  )
  reference <- paste(
    "Cox DS, Kleiman NS, Boyle DA, Aluri J, Parchman LG, Holdbrook F,",
    "Fossler MJ. Pharmacokinetics and Pharmacodynamics of Argatroban in",
    "Combination With a Platelet Glycoprotein IIB/IIIA Receptor Antagonist in",
    "Patients Undergoing Percutaneous Coronary Intervention. J Clin Pharmacol.",
    "2004;44(9):981-990. doi:10.1177/0091270004267651.",
    sep = " "
  )
  vignette <- "Cox_2004_argatroban"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    central = list(
      analyte = "argatroban",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "argatroban",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight (baseline)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at the population median body weight of 87 kg (Table II",
        "footnote b); cohort mean (SD) was 89 (18) kg (Methods, p. 983).",
        "Enters CL linearly as CL = 22.0 + 0.018 * (WT - 87)."
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age (baseline)",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened on PK and PD parameters (Methods, pp. 983-984). Adding age",
        "linearly to CL aborted the covariance step (Table I, Model 5), and",
        "no relationship with PD parameters was observed (Results, p. 986);",
        "not retained. Cohort mean (SD) age was 63 (11) years."
      )
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened as 'gender' on PK and PD parameters (Methods, pp. 983-984;",
        "Results, pp. 984-986) and not retained. Cohort was 46 females and",
        "106 males (30.3% female)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    age_range = "Adult (>= 18 years); mean (SD) 63 (11) years (Methods, p. 983)",
    weight_range = "Mean (SD) 89 (18) kg (Methods, p. 983)",
    weight_median = "87 kg (Table II footnote b, p. 985)",
    sex_female_pct = 30.3,
    race_ethnicity = "Not tabulated in Cox 2004 (cross-referenced to Jang et al. 2003); race was screened as a covariate on PK and PD and not retained",
    disease_state = "Adults with documented coronary artery disease undergoing percutaneous coronary intervention (PCI)",
    co_medication = paste(
      "Aspirin (160-325 mg) plus clopidogrel (300 mg) or ticlopidine (150 mg),",
      "plus a platelet GPIIb/IIIa receptor antagonist: abciximab (0.25 mg/kg",
      "bolus then 0.125 ug/kg/min for 12 h; n = 150) or eptifibatide (double",
      "bolus 180 ug/kg then 1.5 ug/kg/min for 12 h; n = 2)"
    ),
    dose_range = paste(
      "Part 1 (n = 101): 250 ug/kg IV bolus then 15 ug/kg/min IV infusion",
      "during PCI; Part 2 (n = 51): 300 ug/kg IV bolus then 15 ug/kg/min IV",
      "infusion during PCI; up to 3 supplemental 150 ug/kg boluses as needed",
      "to maintain target ACT 275-325 s (majority of PCIs completed by 43 min)"
    ),
    regions = "United States (multicenter study, 9 clinical sites; Appendix, p. 989)",
    notes = paste(
      "Open-label multicenter adaptive-design study (n = 152; 106 males, 46",
      "females). Sparse sampling (3-6 paired plasma argatroban and whole-blood",
      "ACT samples per patient, up to 4 h). Plasma argatroban assayed by",
      "LC/MS/MS (LLOQ 5.00 ng/mL); ACT measured by Hemochron or HemoTec.",
      "NONMEM V level 1.0 (ADVAN3 TRANS4, FO estimation; FOCE and FOCE INT",
      "terminated). Model developed on 70% index dataset, validated on 30%",
      "validation dataset, then refit to combined 100% dataset (n = 152) for",
      "final estimates reported in Tables II and IV."
    )
  )

  ini({
    # =========================================================================
    # Population PK -- two-compartment IV disposition (Table II, p. 985;
    # combined index + validation dataset, n = 152).
    # Dose units are ug and volume units are L, so central / vc is directly in
    # ug/L = ng/mL, matching plasma concentration, addSd (14 ug/L), and EC50
    # (1920 ng/mL).
    # =========================================================================
    lcl <- log(22.0)
    label("Clearance at median body weight of 87 kg (L/h)")                                # Table II, p. 985: CL = 22 (4% CV); footnote b & Abstract: 22.0 L/h
    lvc <- log(11.0)
    label("Central volume of distribution (L)")                                            # Table II, p. 985: V1 = 11 (4% CV); Abstract: 11.0 L
    lvp <- log(13.0)
    label("Peripheral volume of distribution (L)")                                         # Table II, p. 985: V2 = 13 (10% CV); Abstract: 13.0 L
    lq  <- log(10.0)
    label("Inter-compartmental clearance (L/h)")                                           # Table II, p. 985: Q = 10 (9% CV)

    # Linear weight covariate effect on CL (Table II footnote b, p. 985):
    # CL = 22.0 + 0.018 * (weight - 87). Estimated in Model 4 (OFV drop 76 pts;
    # Table I, p. 985); RSE not tabulated.
    cov_wt_cl <- 0.018
    label("Linear slope of body weight on clearance (L/h/kg)")                             # Table II footnote b, p. 985: CL = 22.0 + 0.018 * (weight - 87)

    # PK inter-individual variability -- exponential model Eq. (1), p. 983:
    # P_i = P * exp(eta_i). Table II reports IIV as %CV; converted to log-scale
    # variance via omega^2 = log(CV^2 + 1). Q IIV is 'NE' (not evaluated) in
    # Table II; the unreported scaling factor on eta3 from Table I Model 2 is
    # omitted (see vignette Assumptions and deviations).
    etalcl ~ log(0.38^2 + 1)   # Table II, p. 985: CL IIV = 38% (%CV = 11%); omega^2 = log(0.38^2 + 1)
    etalvc ~ log(0.36^2 + 1)   # Table II, p. 985: V1 IIV = 36% (%CV = 17%); omega^2 = log(0.36^2 + 1)
    etalvp ~ log(0.45^2 + 1)   # Table II, p. 985: V2 IIV = 45% (%CV = 34%); omega^2 = log(0.45^2 + 1)

    # PK residual error -- combined proportional + additive Eq. (2), p. 983
    # and Table II footnote, p. 985.
    propSd <- 0.21
    label("Proportional residual error SD on plasma argatroban (fraction)")                # Table II footnote, p. 985: sigma_CCV = 21% (precision = 5%)
    addSd <- 14
    label("Additive residual error SD on plasma argatroban (ng/mL)")                       # Table II footnote, p. 985: sigma_additive = 14 ug/L = 14 ng/mL (precision = 25%)

    # =========================================================================
    # Population PD -- direct-effect baseline sigmoid Emax model for ACT
    # Eq. (3), p. 984 and Table IV, p. 986 (combined dataset, n = 152):
    #   E(t) = E0 + Emax * C^gamma / (EC50^gamma + C^gamma)
    # =========================================================================
    lemax <- log(316)
    label("Maximal increase in ACT from baseline (s)")                                     # Table IV, p. 986: Emax = 316 sec (9% CV)
    lec50 <- log(1920)
    label("Argatroban concentration producing 50% of maximal ACT increase (ng/mL)")        # Table IV, p. 986: EC50 = 1920 ng/mL (14% CV)
    le0 <- log(148)
    label("Baseline ACT in absence of argatroban (s)")                                     # Table IV, p. 986: E0 = 148 sec (2% CV)
    hill <- 1.13
    label("Hill shape factor for ACT concentration-effect relationship (unitless)")        # Table IV, p. 986: gamma = 1.13 (8% CV); natural-scale estimate with exponential IIV (Eq. 1)

    # PD inter-individual variability -- exponential model Eq. (1), p. 983.
    # Table IV reports IIV for Emax (36%) and gamma (23%); EC50 and E0 are 'NE'
    # (not evaluated) in the final combined-dataset fit.
    etalemax ~ log(0.36^2 + 1) # Table IV, p. 986: Emax IIV = 36% (%CV = 18%); omega^2 = log(0.36^2 + 1)
    etahill  ~ log(0.23^2 + 1) # Table IV, p. 986: gamma IIV = 23% (%CV = 30%); omega^2 = log(0.23^2 + 1)

    # PD residual error -- proportional (CCV) model (Methods, p. 984; Table IV
    # footnote, p. 986).
    propSd_ACT <- 0.12
    label("Proportional residual error SD on ACT (fraction)")                              # Table IV footnote, p. 986: sigma_CCV = 12% (precision = 8%)
  })

  model({
    # 1. Individual PK parameters (Eq. 1, p. 983; Table II, p. 985)
    # Linear weight covariate on CL centered at median 87 kg (Table II note b)
    tvcl <- exp(lcl) + cov_wt_cl * (WT - 87)
    cl   <- tvcl * exp(etalcl)
    vc   <- exp(lvc + etalvc)
    vp   <- exp(lvp + etalvp)
    q    <- exp(lq)

    # 2. Micro-constants for 2-compartment IV disposition (ADVAN3 TRANS4)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. Two-compartment ODE system (IV bolus and/or IV infusion into central)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # 4. Plasma argatroban concentration in ng/mL (= ug/L; dose in ug, vc in L)
    Cc <- central / vc

    # 5. Individual PD parameters (Eq. 1, p. 983; Table IV, p. 986)
    emax   <- exp(lemax + etalemax)
    ec50   <- exp(lec50)
    e0     <- exp(le0)
    hill_i <- hill * exp(etahill)

    # 6. Direct-effect baseline sigmoid Emax model for ACT (Eq. 3, p. 984)
    # Guard against tiny negative ODE solver noise before fractional power
    Cc_pos <- max(Cc, 0)
    ACT <- e0 + emax * (Cc_pos^hill_i) / (ec50^hill_i + Cc_pos^hill_i)

    # 7. Residual error models (Eq. 2, p. 983; Tables II and IV footnotes)
    Cc  ~ add(addSd) + prop(propSd)
    ACT ~ prop(propSd_ACT)
  })
}
