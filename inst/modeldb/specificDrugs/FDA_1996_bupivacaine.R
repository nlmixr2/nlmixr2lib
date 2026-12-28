FDA_1996_bupivacaine <- function() {
  description <- "One-compartment population PK model of unbound bupivacaine after a single epidural injection for elective caesarean section, with two parallel first-order absorption routes from the epidural space (fast 14%, slow 86%) (FDA NDA 020533 ropivacaine clinical pharmacology review, comparator arm of sponsor study 90R033, 1996). The output Cc is the UNBOUND plasma concentration: the review states that a linear unbound-total-AAG binding relationship was fitted but does not print its coefficient. Typical values only: the review prints no IIV or residual error."
  reference <- "U.S. Food and Drug Administration. NDA 020533 (Naropin, ropivacaine HCl injection; Astra USA), original application (ORIG-1), Clinical Pharmacology and Biopharmaceutics Review, review of Study I18 (sponsor study 90R033) 'A double-blind comparative study between ropivacaine and bupivacaine in epidural anesthesia for Caesarean section', section 'NONMEM ANALYSIS' (review pages 67-69; PDF pages 216-218) and the summary NONMEM paragraph in section 3.4.2 (review page 11; PDF page 159); approval date September 24, 1996. https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020533Orig1s000rev.pdf"
  vignette <- "FDA_1996_ropivacaine_bupivacaine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The dose record goes into BOTH depots with the full nominal amount;
  # f(depot) and f(depot2) split it between the fast and the slow route.
  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "bupivacaine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "bupivacaine (unbound-equivalent amount in the body)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "Adult women at term; Part II mean age 32 years (review page 66)",
    weight_range = "Not stated for Part II",
    sex_female_pct = 100,
    disease_state = "Healthy pregnant women at term undergoing elective caesarean section under epidural anaesthesia",
    dose_range = "Single epidural injection of 30 mL 0.5% bupivacaine (150 mg) (review page 67)",
    sampling = "Maternal venous blood before dosing, at the end of injection, 5, 10, 20, 30 and 60 min and 2, 4, 6, 8, 12 and 24 h in 10 patients; maternal vein, umbilical vein and umbilical artery at delivery in all patients; total and unbound drug and AAG measured (review page 67).",
    regions = "Not stated in the review (sponsor Astra Pain Control AB, Sodertalje, Sweden)",
    notes = "Comparator arm of the ropivacaine study: 30 women per the study review (31 in the summary, review page 9). Population analysis performed by the sponsor in NONMEM at the University of Uppsala, Sweden; the FDA reviewer did not receive the data sets and reviewed the sponsor's results without refitting (review page 68). Companion model: FDA_1996_ropivacaine."
  )

  ini({
    # Absorption from the epidural space: two parallel first-order routes
    # (review page 68 and page 11). Rate constant = log(2) / half-life, h.
    lka_fast <- log(log(2) / (5.3 / 60))
    label("Fast-route epidural absorption rate constant (1/h)") # Review p.68 and p.11: bupivacaine absorption half-lives '5.3 minutes and 10.3 hours' -> ka = log(2)/(5.3/60) = 7.85 /h
    lka_slow <- log(log(2) / 10.3)
    label("Slow-route epidural absorption rate constant (1/h)") # Review p.68 and p.11: slow absorption half-life 10.3 h -> ka = log(2)/10.3 = 0.0673 /h
    logitfrel <- log(0.14 / 0.86)
    label("Logit of the dose fraction absorbed by the fast route (unitless)") # Review p.68: 'the slow absorption phase estimated to comprise 86% of absorption' -> fast fraction 0.14

    # Disposition in terms of unbound drug (review page 68).
    lcl <- log(4.2 * 60)
    label("Unbound clearance CLu (L/h)") # Review p.68: 'The unbound clearances were 3.3 and 4.2 liters/minute ... for ropivacaine and bupivacaine' -> 252 L/h
    lvc <- log(212)
    label("Unbound volume of distribution Vu (L)") # Review p.68: 'the unbound volume of distribution was 192 and 212 liters respectively for ropivacaine and bupivacaine'

    # The review prints no residual error model or magnitude; fixed to zero.
    propSd <- fixed(0)
    label("Proportional residual error on unbound bupivacaine; not reported in the review (fraction)") # not reported in the review
  })
  model({
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    frel <- expit(logitfrel)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(depot) <- -ka_fast * depot
    d/dt(depot2) <- -ka_slow * depot2
    d/dt(central) <- ka_fast * depot + ka_slow * depot2 - kel * central

    f(depot) <- frel
    f(depot2) <- 1 - frel

    # Written in unbound terms (amount = Vu * Cu), so Cc = central / vc is the
    # UNBOUND plasma concentration in mg/L, not the total. The total
    # concentration would need the linear binding coefficient, which the
    # review does not print.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
