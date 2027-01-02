ElHewaity_2014_cefquinome_goat <- function() {
  description <- paste0(
    "Preclinical (goat, Egyptian Baladi). One-compartment PK model with first-order ",
    "intramuscular absorption plus an immediately absorbed fraction for cefquinome ",
    "(Cobactan 2.5%), a fourth-generation veterinary cephalosporin, in healthy nonlactating ",
    "female goats given 2 mg/kg intramuscularly once daily for three days. El-Hewaity 2014 ",
    "fitted the mean of individual curve-stripped (R-strip) fits of C(t) = B exp(-Kel t) - ",
    "A exp(-Kab t) to each dosing day separately and reported A, Kab, B and Kel (Table 1). ",
    "Because the reported A (1.73 ug/mL) is smaller than B (2.43 ug/mL), the equation starts ",
    "at 0.70 ug/mL rather than zero; it is reproduced exactly by a one-compartment model in ",
    "which a fraction 1 - ffo of the dose enters `central` at once and the remainder is ",
    "absorbed from `depot` at Kab. Each intramuscular dose is therefore TWO dose records of the ",
    "same amount, one into `depot` and one into `central`; the bioavailability terms split it. ",
    "Volume and clearance are apparent (V/F, CL/F; no intravenous arm) and are per kg body ",
    "weight. Parameters are the first-day (single-dose) fit; the paper's separate second- and ",
    "third-day fits show slower apparent elimination (Kel 0.057 and 0.044 1/h) than linear ",
    "superposition of the first-day model gives, so the model under-predicts the 48-h and 72-h ",
    "troughs (see the vignette). No between-animal variability or residual error was ",
    "estimated; addSd is fixed at 0 and the model is for typical-value simulation."
  )
  reference <- paste(
    "El-Hewaity M, Abd El Latif A, Soliman A, Aboubakr M. (2014).",
    "Comparative pharmacokinetics of cefquinome (Cobactan 2.5%) following repeated",
    "intramuscular administrations in sheep and goats.",
    "Journal of Veterinary Medicine 2014:949642.",
    "doi:10.1155/2014/949642.",
    sep = " "
  )
  vignette <- "ElHewaity_2014_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "goat (Egyptian Baladi)",
    n_subjects = 5L,
    n_studies = 1L,
    sex_female_pct = 100,
    weight_range = "22-28 kg",
    disease_state = "Healthy, nonlactating; no antibiotic treatment for one month before the trial",
    dose_range = "2 mg/kg cefquinome (Cobactan 2.5%) intramuscularly into the deep gluteal muscle once daily for three consecutive days",
    design = "Single-arm repeated-dose study run in parallel with a sheep cohort (ElHewaity_2014_cefquinome_sheep)",
    sampling = "Jugular blood at 5, 15 and 30 min and 1, 2, 4, 8, 12 and 24 h after each of the three injections; serum assayed by agar-well diffusion microbiological assay with Micrococcus luteus ATCC 9341 (linear 0.098-25 ug/mL, r = 0.991, LOQ 0.098 ug/mL), which measures total antibacterial activity and does not separate parent drug from active metabolites",
    regions = "Egypt",
    notes = paste(
      "El-Hewaity 2014 Table 1 (mean +/- SE, n = 5) for goats, days 1/2/3:",
      "A 1.73/1.75/1.56 ug/mL; Kab 0.93/0.83/1.03 1/h; T1/2ab 0.73/0.82/0.67 h;",
      "B 2.43/2.71/2.74 ug/mL; Kel 0.068/0.057/0.044 1/h; T1/2el 10.14/11.57/15.71 h;",
      "Cmax 1.88/2.15/2.38 ug/mL; Tmax 2.62/2.88/2.62 h; AUC0-inf 31.11/45.22/61.20 ug*h/mL;",
      "MRT 15.16/16.97/23.06 h; dosing interval for the day-1 fit 28.82 h.",
      "In vitro serum protein binding 14.42%. No parameter differed significantly from sheep",
      "(Student's t-test). Pharmacokinetic analysis in R-strip (MicroMath) with model choice by",
      "visual inspection and Akaike's criterion; the paper calls the fitted model",
      "'two-compartment open', counting the absorption site as a compartment, but Table 1",
      "carries only one disposition exponent (Kel) and so describes a one-compartment",
      "disposition model with first-order absorption."
    )
  )

  ini({
    # =================================================================
    # Derivation (El-Hewaity 2014 Table 1, goat, 1st day)
    # =================================================================
    # The fitted curve is C(t) = B exp(-Kel t) - A exp(-Kab t), with
    # A = 1.73 ug/mL, Kab = 0.93 1/h, B = 2.43 ug/mL, Kel = 0.068 1/h
    # and Dose = 2 mg/kg. A one-compartment model receiving a fraction
    # fimm = 1 - ffo of the dose directly into central and ffo via a
    # first-order depot gives B - A = (D/V) fimm and
    # B - A Kel/Kab = D/V. Hence
    #   D/V   = 2.43 - 1.73 x 0.068 / 0.93 = 2.30351 ug/mL,
    #   V/F   = 2 / 2.30351               = 0.86824 L/kg,
    #   fimm  = (2.43 - 1.73) / 2.30351   = 0.30389,
    #   CL/F  = Kel x V/F                 = 0.059040 L/h/kg.
    # These reproduce the printed curve exactly. Cross-checks against
    # Table 1 rows that were NOT used: Tmax 2.64 h (printed 2.62),
    # Cmax 1.88 ug/mL (printed 1.88), AUC0-inf = D / (CL/F) = 33.88
    # ug*h/mL (printed 31.11, 8.9% lower; the printed AUC is a mean of
    # per-animal AUCs, not the AUC of the mean parameters).
    lcl <- log(0.059040)
    label("Apparent clearance CL/F (L/h/kg)") # DERIVED from El-Hewaity 2014 Table 1 goat 1st day: Kel x V/F = 0.068 x 2 / (2.43 - 1.73 x 0.068 / 0.93)

    lvc <- log(0.86824)
    label("Apparent volume of distribution V/F (L/kg)") # DERIVED from El-Hewaity 2014 Table 1 goat 1st day: Dose / (B - A x Kel / Kab) = 2 / (2.43 - 1.73 x 0.068 / 0.93)

    lka <- log(0.93)
    label("First-order intramuscular absorption rate constant Kab (1/h)") # El-Hewaity 2014 Table 1, goat 1st day, Kab = 0.93 +/- 0.015 1/h

    logitf_first_order <- qlogis(1 - 0.30389)
    label("Logit of the fraction of the dose absorbed first-order from depot (unitless)") # DERIVED from El-Hewaity 2014 Table 1 goat 1st day: 1 - ffo = (B - A) / (B - A x Kel / Kab) = 0.70 / 2.30351

    # El-Hewaity 2014 estimated no population model and reported no
    # residual error; the +/- values in Table 1 are standard errors of
    # the per-animal estimates.
    addSd <- fixed(0)
    label("Additive residual SD on serum concentration; not reported in El-Hewaity 2014 (ug/mL)") # El-Hewaity 2014 reports no residual error; Table 1 is mean +/- SE of per-animal fits
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    ka <- exp(lka)
    f_first_order <- expit(logitf_first_order)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Each intramuscular dose is two records of the same amount: one on
    # cmt = "depot" (fraction ffo, absorbed at ka) and one on
    # cmt = "central" (fraction 1 - ffo, appearing at once). Together they
    # reproduce the A != B curve-stripped equation of Table 1.
    f(depot) <- f_first_order
    f(central) <- 1 - f_first_order

    # mg/kg divided by L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
