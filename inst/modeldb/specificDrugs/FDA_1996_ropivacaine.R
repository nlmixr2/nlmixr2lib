FDA_1996_ropivacaine <- function() {
  description <- "One-compartment population PK model of unbound ropivacaine after a single epidural injection for elective caesarean section, with two parallel first-order absorption routes from the epidural space (fast 20%, slow 80%) and saturable binding to plasma alpha-1-acid glycoprotein that converts the unbound concentration to the total plasma concentration (FDA NDA 020533 clinical pharmacology review of sponsor study 90R033, 1996). Typical values only: the review prints no IIV or residual error."
  reference <- "U.S. Food and Drug Administration. NDA 020533 (Naropin, ropivacaine HCl injection; Astra USA), original application (ORIG-1), Clinical Pharmacology and Biopharmaceutics Review, review of Study I18 (sponsor study 90R033) 'A double-blind comparative study between ropivacaine and bupivacaine in epidural anesthesia for Caesarean section', section 'NONMEM ANALYSIS' (review pages 67-69; PDF pages 216-218) and the summary NONMEM paragraph in section 3.4.2 (review page 11; PDF page 159); approval date September 24, 1996. https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020533Orig1s000rev.pdf"
  vignette <- "FDA_1996_ropivacaine_bupivacaine"
  paper_specific_parameters <- c("lbs_aag")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The dose record goes into BOTH depots with the full nominal amount;
  # f(depot) and f(depot2) split it between the fast and the slow route.
  dosing <- c("depot", "depot2")

  covariateData <- list(
    AAG = list(
      description = "Plasma alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "STRUCTURAL rather than a covariate effect: AAG sets the capacity of the saturable binding that relates the unbound concentration to the total concentration (review page 68, 'a significant relationship was found between the unbound, total, and alpha1-acid glycoprotein concentrations. In the case of ropivacaine a saturable relationship best described the data'). The sponsor's assay reported AAG in umol/L (review page 86 bioanalytical methods: immunodiffusion, linear to about 20 umol/L, limit of determination 2 umol/L). The model takes the register's canonical g/L and converts to umol/L with an AAG molecular weight of 42000 g/mol; the review does not print the molecular weight the analysts used. AAG was measured in every patient at delivery; the review prints no AAG summary for the study. The binding parameters printed in the review (Kd 0.29 mg/L, N 1) give a mean maternal unbound fraction of 0.09 at AAG = 0.60 g/L, which is the value the vignette uses.",
      source_name = "alpha1-acid glycoprotein"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ropivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "ropivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "ropivacaine (unbound-equivalent amount in the body)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    age_range = "Adult women at term; Part II mean age 32 years (review page 66)",
    weight_range = "Part I mean weight 74 kg (review page 66); Part II not stated",
    sex_female_pct = 100,
    disease_state = "Healthy pregnant women at term undergoing elective caesarean section under epidural anaesthesia",
    dose_range = "Single epidural injection of 30 mL 0.5% ropivacaine (150 mg) (review page 67). The title of review Table 1 says 140 mg; the study design and AUC = dose / CL (150 mg / 256 mL/min = 9.8 mg*h/L, as tabulated) both give 150 mg.",
    sampling = "Part II: maternal venous blood before dosing, at the end of injection, 5, 10, 20, 30 and 60 min and 2, 4, 6, 8, 12 and 24 h in 10 patients per drug group; maternal vein, umbilical vein and umbilical artery at delivery in all 60 patients; total and unbound drug and AAG measured (review page 67). Part I (open pilot, 5 patients): before dosing, 30 min and delivery.",
    regions = "Not stated in the review (sponsor Astra Pain Control AB, Sodertalje, Sweden)",
    notes = "Part II randomised 29 women to ropivacaine and 30 (31 in the summary) to bupivacaine. The review does not say whether the 5 Part I pilot patients entered the population analysis; n_subjects counts the Part II ropivacaine group. Population analysis performed by the sponsor in NONMEM at the University of Uppsala, Sweden (sponsor report methods reproduced in the review appendix); the FDA reviewer did not receive the data sets and reviewed the sponsor's results without refitting (review page 68)."
  )

  ini({
    # Absorption from the epidural space: two parallel first-order routes
    # (review page 68). The review prints half-lives; rate constant =
    # log(2) / half-life, time in hours. The study-level paragraph on page 68
    # attributes '7.7 minutes and 6.5 hours' to 'bupivacaine'; the summary
    # NONMEM paragraph on review page 11 (section 3.4.2) attributes the same numbers
    # to ropivacaine, and the next sentence on page 68 gives bupivacaine its
    # own values, so these are the ropivacaine estimates.
    lka_fast <- log(log(2) / (7.7 / 60))
    label("Fast-route epidural absorption rate constant (1/h)") # Review p.68: fast absorption half-life 7.7 min -> ka = log(2)/(7.7/60) = 5.40 /h
    lka_slow <- log(log(2) / 6.5)
    label("Slow-route epidural absorption rate constant (1/h)") # Review p.68: slow absorption half-life 6.5 h -> ka = log(2)/6.5 = 0.107 /h
    logitfrel <- log(0.2 / 0.8)
    label("Logit of the dose fraction absorbed by the fast route (unitless)") # Review p.68: 'the fraction of drug absorbed by the slow route was estimated to be 80%' -> fast fraction 0.20

    # Disposition in terms of unbound drug (review page 68).
    lcl <- log(3.3 * 60)
    label("Unbound clearance CLu (L/h)") # Review p.68: 'The unbound clearances were 3.3 ... liters/minute' -> 198 L/h
    lvc <- log(192)
    label("Unbound volume of distribution Vu (L)") # Review p.68: 'the unbound volume of distribution was 192 ... liters'

    # Saturable binding to alpha-1-acid glycoprotein (review page 68).
    lkd <- log(0.29)
    label("Ropivacaine-AAG equilibrium dissociation constant Kd, unbound concentration (mg/L)") # Review p.68: 'The dissociation constant (Kd) ... was estimated to be 0.29 mg/liter'
    lbs_aag <- log(1)
    label("Ropivacaine binding sites per AAG molecule N (unitless)") # Review p.68: 'and the number of binding sites 1'; estimated, standard errors 30-40%

    # The review prints no residual error model or magnitude; fixed to zero.
    propSd <- fixed(0)
    label("Proportional residual error on total ropivacaine; not reported in the review (fraction)") # not reported in the review
    propSd_Cc_unbound <- fixed(0)
    label("Proportional residual error on unbound ropivacaine; not reported in the review (fraction)") # not reported in the review
  })
  model({
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    frel <- expit(logitfrel)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kd <- exp(lkd)
    bs_aag <- exp(lbs_aag)
    kel <- cl / vc

    d/dt(depot) <- -ka_fast * depot
    d/dt(depot2) <- -ka_slow * depot2
    d/dt(central) <- ka_fast * depot + ka_slow * depot2 - kel * central

    f(depot) <- frel
    f(depot2) <- 1 - frel

    # The one-compartment model is written in unbound terms (amount = Vu * Cu),
    # so central / vc is the unbound concentration in mg/L.
    Cc_unbound <- central / vc

    # Binding capacity in ropivacaine mass units: N sites per AAG molecule,
    # AAG g/L -> umol/L with 42000 g/mol, and 1 umol/L ropivacaine base =
    # 0.27443 mg/L (molecular weight 274.43 as base, review page 83).
    aag_umol <- AAG * 1e6 / 42000
    bmax <- bs_aag * aag_umol * 274.43 / 1000
    Cc <- Cc_unbound + bmax * Cc_unbound / (kd + Cc_unbound)

    Cc ~ prop(propSd)
    Cc_unbound ~ prop(propSd_Cc_unbound)
  })
}
