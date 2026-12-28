Kim_2022_remimazolam <- function() {
  description <- paste(
    "Coupled population PK/PD model for remimazolam effect-site concentration",
    "and probability of recovery of responsiveness (ROR, eye-opening to loud",
    "verbal commands) during emergence from remimazolam-remifentanil general",
    "anesthesia in 81 ASA I-II Korean adult surgical patients (Kim 2022).",
    "The three-compartment plasma PK and blood-brain effect-compartment",
    "equilibration model (V1 scaled linearly with body weight, V2, V3, CL, Q2,",
    "Q3, ke0) is reproduced with fixed typical-value parameters from Schuttler",
    "2020 as tabulated in Kim 2022 Table 1 and used in Asan Pump to simulate",
    "effect-site concentration (Ce, ug/mL).",
    "Probability of ROR follows a decreasing sigmoid Emax function of Ce,",
    "prob_ror = 1 - Ce^hill / (Ce50^hill + Ce^hill), with linear age",
    "dependence on Ce50,ROR = 0.632 - 0.205 * (AGE / 56) ug/mL, log-normal",
    "inter-individual variability on Ce50,ROR (CV 55.86%), and Hill steepness",
    "32.3 (IIV fixed to zero). The source paper fits a NONMEM Bernoulli",
    "LAPLACE likelihood; this model exposes the deterministic probability",
    "prob_ror with a tiny placeholder additive residual SD (see vignette",
    "Assumptions and deviations).",
    sep = " "
  )
  reference <- paste(
    "Kim KM, Bang JY, Lee JM, Yang HS, Choi BM, Noh GJ. Effect-site",
    "concentration of remimazolam at loss and recovery of responsiveness",
    "during general anesthesia: a simulation study. Anesth Pain Med (Seoul).",
    "2022;17(3):262-270. doi:10.17085/apm.21121. PMID: 35918858.",
    "PMCID: PMC9346207.",
    "Fixed PK and ke0 backbone from Schuttler J, Eisenried A, Lerch M,",
    "Fechner J, Jeleazcov C, Ihmsen H. Pharmacokinetics and pharmacodynamics",
    "of remimazolam (CNS 7056) after continuous infusion in healthy male",
    "volunteers: part I. Pharmacokinetics and clinical pharmacodynamics.",
    "Anesthesiology. 2020;132(4):636-651. doi:10.1097/ALN.0000000000003103.",
    sep = " "
  )
  vignette <- "Kim_2022_remimazolam"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # State definitions verified against Kim 2022 Methods and Table 1:
  # three-compartment remimazolam plasma disposition (V1, V2, V3 in L; amounts
  # in mg so central / vc gives mg/L = ug/mL) driving an effect compartment
  # (effect, ug/mL) via ke0 = 0.27 1/min.
  compartmentData <- list(
    central = list(
      analyte = "remimazolam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "remimazolam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "remimazolam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "remimazolam",
      units = "ug/mL",
      specimen = "not applicable",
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
        "Scales remimazolam central volume linearly as V1 = 0.0627 * WT (L)",
        "per Kim 2022 Table 1 (Schuttler 2020 PK backbone). Cohort median",
        "(IQR): 58.5 (51.2, 66.5) kg across n = 81 patients (Kim 2022 Table 2)."
      ),
      source_name = "body weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters Ce50,ROR linearly normalized by 56 years (approximate cohort",
        "mean 56.6 +/- 12.7 years, Table 2) as",
        "Ce50,ROR = 0.632 - 0.205 * (AGE / 56) ug/mL per Kim 2022 Table 3",
        "and Figure 4. Evaluated across ages 30, 50, and 80 years in Results",
        "and Figure 4 (observed cohort range approximately 24-82 years in",
        "Figure 2). Linear form remains strictly positive up to 172 years."
      ),
      source_name = "age"
    )
  )

  # Sex was screened by Mann-Whitney Rank Sum Test on simulated Ce at LOR
  # (P = 0.299 for 6 mg/kg/h; P = 0.342 for 12 mg/kg/h) and ROR (P = 0.818),
  # found non-significant, and not carried into the NONMEM PD model (Results).
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Tested against simulated Ce at LOR (P = 0.299 and P = 0.342) and",
        "ROR (P = 0.818) by Mann-Whitney Rank Sum Test (Results); not included",
        "in the population PD model. Cohort: 51 female / 30 male (Table 2)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 81L,
    n_studies = 1L,
    age_mean = "56.6 +/- 12.7 years",
    age_range = "approximately 24-82 years (Figure 2)",
    weight_median = "58.5 kg (IQR 51.2-66.5 kg)",
    height_median = "159.1 cm (IQR 153.5-186.0 cm)",
    sex_female_pct = 100 * 51 / 81,
    race_ethnicity = c(Asian = 100),
    asa_class = "ASA I: 40 (49.4%), ASA II: 41 (50.6%)",
    disease_state = paste(
      "Korean adult patients (ASA physical status I-II) undergoing elective",
      "general surgery under total intravenous anesthesia with remimazolam",
      "and remifentanil (Asan Medical Center, Seoul, August 4 - October 12,",
      "2021)."
    ),
    dose_range = paste(
      "Remimazolam IV induction infusion at 6 mg/kg/h (n = 40) or 12 mg/kg/h",
      "(n = 41) until LOR (median 1.9 min, cumulative 0.3 mg/kg), followed by",
      "0.3-2.0 mg/kg/h (median 0.7 mg/kg/h) to maintain BIS < 60; mean",
      "total infusion duration 106.5 +/- 54.5 min, median total dose 140.1 mg",
      "(IQR 80.4-185.2 mg). Co-administered remifentanil effect-site TCI",
      "(Minto model, 3-20 ng/mL) started after LOR."
    ),
    regions = "South Korea (Asan Medical Center, University of Ulsan College of Medicine, Seoul)",
    notes = paste(
      "Retrospective review of medical records and Asan Pump simulation files",
      "(IRB 2021-1747); demographics in Kim 2022 Table 2. Note Table 2 prints",
      "identical height summaries across Total and both subgroups, likely a",
      "typesetting carry-over. Population PD analysis in NONMEM VII level 5",
      "(LIKELIHOOD LAPLACE METHOD = conditional); 2,000-replicate bootstrap",
      "in fit4NM 3.3.3."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Three-compartment remimazolam PK and effect-site equilibration rate
    # constant (ke0) from Schuttler et al. (2020), held constant in Asan
    # Pump to simulate Ce (Kim 2022 Table 1; no PK IIV).
    # -------------------------------------------------------------------
    lvc <- fixed(log(0.0627))
    label("Remimazolam central volume per kg body weight; from Schuttler 2020 (L/kg)") # Kim 2022 Table 1: V1 (L) = 0.0627 * body weight

    lvp <- fixed(log(14.5))
    label("Remimazolam rapid peripheral volume V2; from Schuttler 2020 (L)") # Kim 2022 Table 1: V2 = 14.5 L

    lvp2 <- fixed(log(15.5))
    label("Remimazolam slow peripheral volume V3; from Schuttler 2020 (L)") # Kim 2022 Table 1: V3 = 15.5 L

    lcl <- fixed(log(1.14))
    label("Remimazolam systemic clearance CL; from Schuttler 2020 (L/min)") # Kim 2022 Table 1: CL = 1.14 L/min

    lq <- fixed(log(1.04))
    label("Remimazolam rapid intercompartmental clearance Q2; from Schuttler 2020 (L/min)") # Kim 2022 Table 1: Q2 = 1.04 L/min

    lq2 <- fixed(log(0.19))
    label("Remimazolam slow intercompartmental clearance Q3; from Schuttler 2020 (L/min)") # Kim 2022 Table 1: Q3 = 0.19 L/min

    lke0 <- fixed(log(0.27))
    label("Blood-brain effect-site equilibration rate constant ke0; from Schuttler 2020 (1/min)") # Kim 2022 Table 1: ke0 = 0.27 1/min

    # -------------------------------------------------------------------
    # Population PD model for recovery of responsiveness (ROR) vs.
    # remimazolam Ce (Kim 2022 Table 3 Final model, OFV = 102.3):
    #   Ce50,ROR = theta1 - theta2 * (AGE / 56)   [ug/mL]
    #   P(ROR)   = 1 - Ce^gamma / (Ce50^gamma + Ce^gamma)
    # Note: Table 3 prints '(ug/kg)' under Final Ce50,ROR as a typographical
    # error; Basic model row, Results prose, and Figure 4 confirm ug/mL.
    # -------------------------------------------------------------------
    lec50 <- log(0.632)
    label("Remimazolam Ce50,ROR intercept at age 0 (ug/mL)") # Kim 2022 Table 3 Final model: theta1 = 0.632 (RSE 9.7%), bootstrap 0.637 (0.50-0.841)

    cov_age_ec50 <- -0.205
    label("Linear age slope on Ce50,ROR per 56 years (ug/mL)") # Kim 2022 Table 3 Final model: -theta2 = -0.205 (RSE 25.5%), bootstrap 0.201 (0.092-0.321)

    hill <- 32.3
    label("Hill steepness coefficient gamma of the ROR concentration-response curve (unitless)") # Kim 2022 Table 3 Final model: gamma = 32.3 (RSE 33.7%), bootstrap 32.8 (3.720-120.0); estimated on natural scale

    # Inter-individual variability: log-normal on Ce50,ROR (Kim 2022 Methods
    # and Table 3 Final model, CV = 55.86%; omega^2 = log(1 + 0.5586^2) =
    # 0.271578). IIV on gamma was fixed to zero in the source paper.
    etalec50 ~ 0.271578 # Kim 2022 Table 3 Final model: IIV on Ce50,ROR CV = 55.86%, log-normal; log(1 + 0.5586^2)

    # Residual-error placeholder. The source paper fits an exact Bernoulli
    # likelihood in NONMEM (LIKELIHOOD LAPLACE METHOD = conditional) with no
    # continuous residual error. A tiny placeholder additive SD is exposed
    # on prob_ror so rxode2/nlmixr2 accepts the observation declaration; see
    # vignette Assumptions and deviations.
    addSd_prob_ror <- fixed(0.001)
    label("Placeholder additive residual SD on prob_ror; not from source (fraction)") # not from source; source likelihood is Bernoulli
  })

  model({
    # 1. Individual PK and effect-site parameters (Schuttler 2020, Table 1).
    vc <- exp(lvc) * WT
    vp <- exp(lvp)
    vp2 <- exp(lvp2)
    cl <- exp(lcl)
    q <- exp(lq)
    q2 <- exp(lq2)
    ke0 <- exp(lke0)

    # 2. Micro-constants (1/min).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment plasma PK (amounts in mg) and effect compartment
    #    (concentration in ug/mL, since mg / L = ug/mL).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    d/dt(effect) <- ke0 * (Cc - effect)

    # 4. Individual PD parameter Ce50,ROR (ug/mL) with linear age effect
    #    and log-normal IIV (Kim 2022 Methods and Table 3 Final model).
    ref_age <- 56
    ec50 <- (exp(lec50) + cov_age_ec50 * (AGE / ref_age)) * exp(etalec50)

    # 5. Probability of recovery of responsiveness (Kim 2022 Eq. 1):
    #      P(ROR) = 1 - Ce^gamma / (Ce50^gamma + Ce^gamma)
    #             = 1 / (1 + (Ce / Ce50)^gamma)
    #    Guard non-negative effect-site concentration against solver noise
    #    because gamma = 32.3 is non-integer, and use the ratio form to
    #    avoid 0/0 or Inf/Inf overflow at steep Hill exponent.
    ce_pos <- max(effect, 0)
    prob_ror <- 1 / (1 + (ce_pos / ec50)^hill)

    # 6. Observation declaration (deterministic probability with tiny
    #    placeholder additive SD; binary draws can be sampled externally via
    #    rbinom(n, 1, prob_ror)).
    prob_ror ~ add(addSd_prob_ror)
  })
}
