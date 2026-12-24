Koga_2013_glycyrrhizicAcidDiethylEster_rat <- function() {
  description <- paste(
    "Preclinical (rat).",
    "Two-compartment descriptive pharmacokinetic model for glycyrrhizic",
    "acid diethyl ester (GZ-DE), a prodrug of glycyrrhizic acid (GZ),",
    "characterising its biliary excretion profile after a single",
    "intravenous bolus (GZ-equivalent dose 2 mg per rat) in male",
    "Sprague-Dawley rats with a cannulated common bile duct.",
    "Koga 2013 fitted the bile GZ-DE concentration-time data with a",
    "biexponential (C = A*exp(-alpha*t) + B*exp(-beta*t)) using the",
    "non-linear least-squares program MULTI (Eq. 1, Table 1); the",
    "biexponential is re-expressed here in the equivalent two-compartment",
    "micro-constant form (apparent central volume vc = dose / (A + B),",
    "elimination kel = k10, and inter-compartmental k12 / k21). Because",
    "the fitted concentration is measured in BILE rather than plasma, the",
    "volume and rate constants are APPARENT, bile-referenced quantities,",
    "not physiologic plasma disposition parameters. The companion species",
    "GZ (the hydrolysis product that appears in bile) was fitted by the",
    "authors as its own independent biexponential and is packaged",
    "separately as Koga_2013_glycyrrhizicAcid_rat. The model is a mean-data",
    "least-squares fit (n = 3 experiments) with no mixed-effects IIV and no",
    "residual-error model, so there are no etas and propSd is fixed at 0.",
    sep = " "
  )
  reference <- paste(
    "Koga K, Kawamura M, Iwase H, Yoshikawa N.",
    "Intestinal absorption and biliary elimination of glycyrrhizic acid",
    "diethyl ester in rats.",
    "Drug Des Devel Ther. 2013;7:1235-1243.",
    "doi:10.2147/DDDT.S51638.",
    sep = " "
  )
  vignette <- "Koga_2013_glycyrrhizin"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  # The fitted concentration C is the GZ-DE concentration in BILE (Table 1,
  # Figure 2A). The central/peripheral states carry an apparent amount in ug;
  # central / vc reproduces the biliary concentration in ug/mL.
  compartmentData <- list(
    central = list(analyte = "glycyrrhizic acid diethyl ester", units = "ug", specimen = "bile", verified = TRUE),
    peripheral1 = list(analyte = "glycyrrhizic acid diethyl ester", units = "ug", specimen = "bile", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "7 weeks at purchase",
    weight_range = "240-265 g at dosing",
    sex_female_pct = 0,
    disease_state = "Healthy (no disease model); urethane-anesthetised, bile-duct cannulated",
    dose_range = paste(
      "Single intravenous bolus of GZ-DE propylene glycol solution",
      "(GZ-equivalent dose 2 mg in 100 uL per rat) via the right subclavian",
      "vein, injected over 30 seconds. The 23.85 mg/mL GZ-DE solution is",
      "equivalent to 20 mg/mL GZ (Methods, Preparation of dosage",
      "formulations)."
    ),
    regions = "Japan (Hokuriku University)",
    notes = paste(
      "Bile collected via a PE10 common-bile-duct cannula at 0.5, 1, 1.5, 2,",
      "2.5, 3, 3.5, 4, 5, 6, 7 and 8 h post-dose; GZ-DE quantified by",
      "HPLC-UV at 254 nm. Pharmacokinetic parameters (Table 1) are the mean",
      "+/- SD of three experiments, obtained by biexponential least-squares",
      "fitting (program MULTI). The reported CLtotal for GZ-DE (0.26 mL/h)",
      "is inconsistent with dose / AUC = 2000 / 6502 = 0.31 mL/h computed",
      "from the same Table 1 row; see vignette Errata. See Koga 2013",
      "Methods and Table 1."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters, re-expressed from the biexponential bile-GZ-DE
    # fit of Koga 2013 Table 1 (intravenous GZ-DE, GZ dose 2 mg per rat):
    #   A = 28964 ug/mL, alpha = 4.56 /h, B = 37.5 ug/mL, beta = 0.245 /h.
    # Standard two-compartment (IV bolus) relations, with an apparent
    # central volume referenced to the back-extrapolated t=0 BILE
    # concentration A + B and the GZ-equivalent dose D = 2000 ug:
    #   vc  = D / (A + B)               = 2000 / 29001.5      = 0.068962 mL
    #   k21 = (A*beta + B*alpha)/(A+B)  = 7267.18 / 29001.5   = 0.250580 /h
    #   kel = alpha*beta / k21          = 1.11720 / 0.250580  = 4.458863 /h
    #   k12 = alpha + beta - k21 - kel  = 4.805 - 4.709443    = 0.095558 /h
    # These are APPARENT, bile-referenced quantities (see description /
    # vignette Errata). The estimated macro-constants carry between-
    # experiment SDs (Table 1) but no mixed-effects IIV was fitted.
    # ------------------------------------------------------------------
    lvc  <- log(0.068962) ; label("Apparent central volume vc = dose / (A + B) (mL)")       # Koga 2013 Table 1: A + B = 29001.5 ug/mL; D = 2000 ug
    lkel <- log(4.458863) ; label("Apparent elimination rate constant k10 (1/h)")           # Koga 2013 Table 1: alpha = 4.56, beta = 0.245 /h -> alpha*beta/k21
    lk12 <- log(0.095558) ; label("Apparent rate constant central -> peripheral1 k12 (1/h)")  # Koga 2013 Table 1: alpha + beta - k21 - k10
    lk21 <- log(0.250580) ; label("Apparent rate constant peripheral1 -> central k21 (1/h)")  # Koga 2013 Table 1: (A*beta + B*alpha)/(A + B)

    # No residual-error model: Koga 2013 fitted mean data (n = 3) by
    # least squares and reported no residual variance. propSd is fixed at 0.
    propSd <- fixed(0) ; label("Proportional residual error (fraction)")  # Koga 2013: no residual-error model reported
  })

  model({
    # 1. Individual parameters (typical values only; no IIV fitted).
    vc  <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # 2. Two-compartment disposition (amounts in ug). An IV bolus into
    #    central reproduces the biexponential C(t) = A*exp(-alpha*t) +
    #    B*exp(-beta*t) of Koga 2013 Eq. 1, with central(0) / vc = A + B.
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 3. Observation: GZ-DE concentration in bile (ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
