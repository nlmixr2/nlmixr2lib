Deferm_2021_mannitol <- function() {
  description <- "One-compartment population PK model of intravenous mannitol, a marker of glomerular filtration rate, in (near-)term neonates with perinatal asphyxia from the ALBINO trial, with or without therapeutic whole-body hypothermia (Deferm 2021): birth-weight allometry (fixed exponents 0.75 on CL and 1 on V), a sigmoid gestational-age maturation function on CL fixed to the Rhodin 2009 GFR values, and a multiplicative clearance factor for neonates treated with therapeutic hypothermia."
  reference <- paste(
    "Deferm N, Annink KV, Faelens R, Schroth M, Maiwald CA, el Bakkali L,",
    "van Bel F, Benders MJNL, van Weissenbruch MM, Hagen A, Smits A,",
    "Annaert P, Franz AR, Allegaert K; ALBINO Study Group.",
    "Glomerular Filtration Rate in Asphyxiated Neonates Under Therapeutic",
    "Whole-Body Hypothermia, Quantified by Mannitol Clearance.",
    "Clin Pharmacokinet. 2021;60(7):897-906.",
    "doi:10.1007/s40262-021-00991-6.",
    sep = " "
  )
  vignette <- "Deferm_2021_mannitol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "mannitol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT_BIRTH = list(
      description = "Body weight at birth",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort median 3.4 kg (IQR 0.5; Table 2). Enters CL as",
        "(BW / 3.4)^0.75 and V as (BW / 3.4)^1, centred on the cohort median",
        "birth weight of 3.4 kg (Table 3 legend and footnotes a and b)."
      ),
      source_name = "BW"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort median 39.5 weeks (IQR 1; Table 2). Drives the sigmoid",
        "maturation of CL, GA^3.4 / (47.7^3.4 + GA^3.4) (Equation 3 and",
        "Table 3 footnote a). The paper uses GA in place of postmenstrual age",
        "because sampling ended within a few days of birth."
      ),
      source_name = "GA"
    ),
    THERAPEUTIC_HYPOTHERMIA = list(
      description = "Neonate treated with therapeutic whole-body hypothermia (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no therapeutic hypothermia; mild hypoxic-ischaemic encephalopathy)",
      notes = paste(
        "Subject-level, time-fixed: the same value on every record of a",
        "neonate, before, during and after the cooling window. Cooling",
        "(33.5 degC core temperature for 72 h) was started within 6 h of",
        "birth in neonates with moderate-to-severe encephalopathy; neonates",
        "who recovered quickly (mild encephalopathy) were not cooled. The",
        "effect is therefore confounded with asphyxia severity (Discussion).",
        "13 of 17 neonates were cooled (Table 2). Equation 1 coding:",
        "CL = CL_noTH * (1 - TH) + CL_TH * TH."
      ),
      source_name = "TH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17L,
    n_studies = 1L,
    n_observations = 77L,
    age_range = "Neonates sampled from birth to 7 days postnatal age (Table 1)",
    ga_range = ">= 36 weeks (inclusion criterion); median 39.5 weeks, IQR 1",
    weight_range = "Birth weight >= 2.5 kg (inclusion criterion); median 3.4 kg, IQR 0.5",
    disease_state = paste(
      "(Near-)term neonates with perinatal asphyxia and early signs of",
      "evolving hypoxic-ischaemic encephalopathy enrolled in the ALBINO",
      "trial (NCT03162653) and randomised to the mannitol placebo arm.",
      "13 (76.5%) underwent therapeutic whole-body hypothermia",
      "(moderate-to-severe encephalopathy); 4 recovered quickly and were not",
      "cooled. 8 (47.1%) received inotropes; median Thompson score 9.5."
    ),
    dose_range = paste(
      "Mannitol 20 mg/kg IV within 45 min of birth; neonates who were",
      "subsequently cooled received a second dose of 10 mg/kg IV over",
      "10 min 12 h after the first."
    ),
    regions = "Amsterdam and Utrecht (the Netherlands), Nuernberg and Tuebingen (Germany).",
    notes = paste(
      "PK sub-study of the ALBINO trial. Sex distribution not reported.",
      "Height median 54.1 cm; LDH 1520 U/L; ALT 63.8 U/L; age at start of",
      "cooling 2.1 h (Table 2). Total mannitol by LC-MS, LLOQ 0.2 ug/mL.",
      "NONMEM 7.4, FOCE-I; parameter uncertainty by SIR."
    )
  )

  ini({
    # Final pharmacokinetic model, Table 3. The typical values apply to a
    # neonate with birth weight 3.4 kg and full GFR maturation, not cooled.
    lcl <- log(0.441); label("Clearance at birth weight 3.4 kg and full maturation, not cooled (L/h)") # Table 3 final model: CL = 0.441 L/h (10% RSE)
    lvc <- log(1.400); label("Volume of distribution at birth weight 3.4 kg (L)") # Table 3 final model: V = 1.400 L (13% RSE)

    cov_wt_birth_cl <- fixed(0.75); label("Allometric exponent of birth weight on CL (unitless)") # Table 3: Birthweight on CL = 0.75 Fixed
    cov_wt_birth_vc <- fixed(1); label("Allometric exponent of birth weight on V (unitless)") # Table 3: Birthweight on V = 1 Fixed

    # GFR maturation by gestational age (Equation 3), fixed to Rhodin 2009.
    tmat50 <- fixed(47.7); label("Gestational age at 50 percent GFR maturation (week)") # Table 3: TM50 = 47.7 weeks Fixed (footnote c, Rhodin 2009)
    hill_mat <- fixed(3.4); label("Hill coefficient of GFR maturation (unitless)") # Table 3: Hill coefficient = 3.40 Fixed (footnote c, Rhodin 2009)

    cov_therapeutic_hypothermia_cl <- 0.399; label("Multiplicative CL factor in neonates treated with therapeutic hypothermia (unitless)") # Table 3: theta TH = 0.399 (39% RSE)

    # IIV reported as CV%; omega^2 = log(1 + CV^2). Base-model 176% maps to
    # the 1.41 the Results quote, and the final 137% to the 1.06 implied by the
    # Discussion's -24.8%, confirming the log-normal CV form.
    #   CL 137%   -> log(1 + 1.37^2)  = 1.05668
    #   V  41.9%  -> log(1 + 0.419^2) = 0.161735
    etalcl ~ 1.05668 # Table 3 final model: IIV CL 137 CV% (65% RSE)
    etalvc ~ 0.161735 # Table 3 final model: IIV V 41.9 CV% (40% RSE)

    propSd <- 0.292; label("Proportional residual error (fraction)") # Table 3 final model: proportional 29.2% (23% RSE)
    addSd <- 0.358; label("Additive residual error (mg/L)") # Table 3 final model: additive 0.358 ug/mL (36% RSE)
  })

  model({
    # Sigmoid GFR maturation on gestational age (Equation 3).
    fmat <- GA^hill_mat / (tmat50^hill_mat + GA^hill_mat)

    # Table 3 footnote a: CL = PopCL x (BW/3.4)^0.75 x maturation x theta_TH,
    # with theta_TH applied only to cooled neonates (Equation 1).
    cl <- exp(lcl + etalcl) * (WT_BIRTH / 3.4)^cov_wt_birth_cl * fmat *
      cov_therapeutic_hypothermia_cl^THERAPEUTIC_HYPOTHERMIA
    # Table 3 footnote b: V = PopV x (BW/3.4)^1.
    vc <- exp(lvc + etalvc) * (WT_BIRTH / 3.4)^cov_wt_birth_vc

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # Dose in mg, volume in L: concentration in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
