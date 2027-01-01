FDA_2011_esomeprazole_iv <- function() {
  description <- paste(
    "Two-compartment population PK model of intravenous esomeprazole with its",
    "5-hydroxy and sulphone metabolites in children aged 0 to 17 years, fitted",
    "by the sponsor (AstraZeneca) to Study D9615C00021 and summarised in the",
    "FDA Office of Clinical Pharmacology review of NDA 21-689 S017 (2011).",
    "Parent clearance is split into a CYP2C19 arm forming the 5-hydroxy",
    "metabolite and a CYP3A4 arm forming the sulphone; each metabolite is a",
    "one-compartment model parameterised as CL/fm and Vss/fm. Clearances and",
    "Q scale with (WT/70)^0.75 and volumes with WT/70; the 5-hydroxy",
    "metabolite clearance also matures with postmenstrual age through a Hill",
    "function. Log-normal IIV on every structural parameter (one shared eta",
    "on the two metabolite volumes) and a combined proportional-plus-additive",
    "residual error per analyte, with IIV on the esomeprazole residual",
    "magnitude."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 21-689 Supplement",
    "17 (SE1; SDN 94 and SDN 114; Nexium I.V., esomeprazole sodium for",
    "injection; AstraZeneca), Pediatric Clinical Pharmacology and",
    "Pharmacometrics Review under PREA, signed 2011-04-05 (Reference ID",
    "2927915), Section 4.1.1, Figure 4 and Table 3 (review pp. 21-22 of 49),",
    "reproduced from the sponsor's IV Population PK Report pp. 18 and 47. The",
    "review fulfils the pediatric requirement of the NDA 21-689 original",
    "approval of 2005-03-31. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21689_Esomeprazole_Clinpharm_Prea.pdf"
  )
  vignette <- "FDA_2011_esomeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")
  dosing <- "central"
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with exponents fixed to 0.75 on every clearance",
        "and Q and 1.0 on every volume, referenced to 70 kg (review Section",
        "4.2.5.1 and the Table 3 units 'L/h/70kg^3/4' and 'L/70kg')."
      ),
      source_name = "BW"
    ),
    PAGE = list(
      description = "Postmenstrual (corrected) age: gestational age plus postnatal age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the maturation of the 5-hydroxy metabolite clearance,",
        "MF = 1 / (1 + (PAGE / 41.6)^-18.9). The review writes 'age' without",
        "naming the scale; the 41.6-week half-maturation age is only",
        "meaningful as postmenstrual age in weeks, the scale the review uses",
        "for its neonatal group ('corrected age ... the sum of gestational",
        "age and postnatal age', Table 4 footnote a). Declared in weeks here,",
        "not the register's default months."
      ),
      source_name = "age (corrected age)"
    )
  )
  compartmentData <- list(
    central = list(analyte = "esomeprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "esomeprazole", units = "mg", specimen = "tissue", verified = TRUE),
    central_5oh = list(
      analyte = "5-hydroxy esomeprazole",
      units = "umol",
      specimen = "plasma",
      verified = TRUE,
      notes = "Amount divided by the unknown fraction of the CYP2C19 arm that forms the metabolite (fm), as the CL/fm and Vss/fm parameterisation implies."
    ),
    central_sfn = list(
      analyte = "esomeprazole sulphone",
      units = "umol",
      specimen = "plasma",
      verified = TRUE,
      notes = "Amount divided by the unknown fraction metabolised (fm), as the CL/fm and Vss/fm parameterisation implies."
    )
  )
  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "2 days to 17.6 years (postnatal)",
    weight_range = "2.4-76 kg",
    disease_state = "Pediatric patients needing acid suppression (GERD) who received IV esomeprazole",
    dose_range = paste(
      "IV esomeprazole as a 3-minute injection once daily for 4 days: 0.5",
      "mg/kg (0-1 month), 1.0 mg/kg (1-11 months), 10 mg (1-5 years), 10 or 20",
      "mg (6-11 years), 20 or 40 mg (12-17 years)"
    ),
    regions = "Multinational (country list not given in the review)",
    notes = paste(
      "Study D9615C00021, randomized, open-label, 7 age/dose groups; PK",
      "sampled pre-dose and up to 8.5 h after the Day-4 dose (6 samples in",
      "0-11 year olds, 8 in 12-17 year olds). The review appendix plots",
      "subject IDs 1-50; Table 4 summarises 49 after excluding one outlier",
      "(ID39, suspected wrong dose). Ranges are from review Table 4. The 0-1",
      "month group is defined by corrected age 32 to < 44 weeks."
    )
  )
  ini({
    # Parent esomeprazole clearance arms (Table 3 final model, review p. 22)
    lcl_3a4 <- log(2.55); label("Esomeprazole clearance via CYP3A4, forming the sulphone for a 70 kg subject (L/h)") # Table 3 'CLeso,CYP3A4 (L/h/70kg^3/4)' final estimate 2.55
    lcl_2c19 <- log(5.1); label("Esomeprazole clearance via CYP2C19, forming the 5-hydroxy metabolite for a 70 kg subject (L/h)") # Table 3 'CLeso,CYP2C19 (L/h/70kg^3/4)' final estimate 5.1

    # Parent distribution (Table 3)
    lvc <- log(2.65); label("Esomeprazole central volume Vc for a 70 kg subject (L)") # Table 3 'Vc (L/70kg)' final estimate 2.65
    lq <- log(27.3); label("Esomeprazole intercompartmental clearance Q for a 70 kg subject (L/h)") # Table 3 'Q (L/h/70kg^3/4)' final estimate 27.3
    lvp <- log(12.8); label("Esomeprazole peripheral volume Vp for a 70 kg subject (L)") # Table 3 'Vp (L/70kg)' final estimate 12.8

    # Metabolites, confounded with the fraction metabolised (Table 3)
    lcl_5oh <- log(32.9); label("5-hydroxy metabolite clearance CL/fm5-hyd for a mature 70 kg subject (L/h)") # Table 3 'CL/fm5-hyd (L/h/70kg^3/4)' final estimate 32.9
    lvc_5oh <- log(25.2); label("5-hydroxy metabolite volume Vss/fm5-hyd for a 70 kg subject (L)") # Table 3 'Vss/fm5-hyd (L/70kg)' final estimate 25.2
    lcl_sfn <- log(3.53); label("Sulphone metabolite clearance CL/fmsul for a 70 kg subject (L/h)") # Table 3 'CL/fmsul (L/h/70kg^3/4)' final estimate 3.53
    lvc_sfn <- log(22.5); label("Sulphone metabolite volume Vss/fmsul for a 70 kg subject (L)") # Table 3 'Vss/fmsul (L/70kg)' final estimate 22.5

    # Maturation of the 5-hydroxy metabolite clearance (Table 3; equation p. 22)
    ltmat50 <- log(41.6); label("Postmenstrual age at half maturation of CL/fm5-hyd (week)") # Table 3 'Maturation half-life CL/fm5-hyd (w)' 41.6
    hill <- 18.9; label("Hill coefficient of the CL/fm5-hyd maturation function (unitless)") # Table 3 'Slope of maturation function' 18.9

    # Residual error (Table 3; all SDs, concentrations in umol/L)
    propSd <- 0.19; label("Esomeprazole proportional residual SD (fraction)") # Table 3 'Esoprop' 0.19
    addSd <- 0.01; label("Esomeprazole additive residual SD (umol/L)") # Table 3 'Esoadd (umol/L)' 0.01
    propSd_5oh <- 0.08; label("5-hydroxy metabolite proportional residual SD (fraction)") # Table 3 '5-hydprop' 0.08
    addSd_5oh <- 0.01; label("5-hydroxy metabolite additive residual SD (umol/L)") # Table 3 '5-hydadd (umol/L)' 0.01
    propSd_sfn <- 0.11; label("Sulphone metabolite proportional residual SD (fraction)") # Table 3 'Sulprop' 0.11
    addSd_sfn <- 0.03; label("Sulphone metabolite additive residual SD (umol/L)") # Table 3 'Suladd (umol/L)' 0.03

    # IIV (Table 3 'IIV%' of the final model, read as 100 * sqrt(omega^2), so
    # omega^2 = (IIV% / 100)^2)
    etalcl_3a4 ~ 0.6241 # Table 3 IIV 79% on CLeso,CYP3A4; 0.79^2
    etalcl_2c19 ~ 0.3249 # Table 3 IIV 57% on CLeso,CYP2C19; 0.57^2
    etalcl_5oh ~ 0.2025 # Table 3 IIV 45% on CL/fm5-hyd; 0.45^2
    etalcl_sfn ~ 0.3481 # Table 3 IIV 59% on CL/fmsul; 0.59^2
    etalvc ~ 0.3721 # Table 3 IIV 61% on Vc; 0.61^2
    etalq ~ 0.2704 # Table 3 IIV 52% on Q; 0.52^2
    etalvp ~ 0.1296 # Table 3 IIV 36% on Vp; 0.36^2
    etalvc_5oh ~ 0.3136 # Table 3 IIV 56% shared by Vss/fm5-hyd and Vss/fmsul (footnote e 'A single IIV term'); 0.56^2
    etapropSd ~ 0.0169 # Table 3 IIV 13% on both Esoprop and Esoadd (one term: identical bootstrap RSE 81.0%); 0.13^2
  })
  model({
    wt_ratio <- WT / 70

    # Maturation of the 5-hydroxy metabolite clearance (review p. 22):
    # MF = 1 / (1 + (age / t50)^-Hill), age = postmenstrual age in weeks
    tmat50 <- exp(ltmat50)
    fmat_5oh <- 1 / (1 + (PAGE / tmat50)^(-hill))

    cl_3a4 <- exp(lcl_3a4 + etalcl_3a4) * wt_ratio^0.75
    cl_2c19 <- exp(lcl_2c19 + etalcl_2c19) * wt_ratio^0.75
    vc <- exp(lvc + etalvc) * wt_ratio
    q <- exp(lq + etalq) * wt_ratio^0.75
    vp <- exp(lvp + etalvp) * wt_ratio
    cl_5oh <- exp(lcl_5oh + etalcl_5oh) * wt_ratio^0.75 * fmat_5oh
    vc_5oh <- exp(lvc_5oh + etalvc_5oh) * wt_ratio
    cl_sfn <- exp(lcl_sfn + etalcl_sfn) * wt_ratio^0.75
    vc_sfn <- exp(lvc_sfn + etalvc_5oh) * wt_ratio

    cl <- cl_3a4 + cl_2c19
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Esomeprazole in umol/L: mg/L * 1000 / 345.4 g/mol (parent molecular
    # weight, review Section 2.2.2)
    Cc <- central / vc * 1000 / 345.4

    # Metabolite states hold umol / fm: the CYP2C19 arm feeds the 5-hydroxy
    # metabolite and the CYP3A4 arm the sulphone (Figure 4), each at
    # clearance x parent concentration (umol/h)
    d/dt(central_5oh) <- cl_2c19 * Cc - cl_5oh / vc_5oh * central_5oh
    d/dt(central_sfn) <- cl_3a4 * Cc - cl_sfn / vc_sfn * central_sfn
    Cc_5oh <- central_5oh / vc_5oh
    Cc_sfn <- central_sfn / vc_sfn

    # IIV on the esomeprazole residual magnitude: W * exp(eta) on both terms
    propSd_i <- propSd * exp(etapropSd)
    addSd_i <- addSd * exp(etapropSd)

    Cc ~ add(addSd_i) + prop(propSd_i) + combined2()
    Cc_5oh ~ add(addSd_5oh) + prop(propSd_5oh) + combined2()
    Cc_sfn ~ add(addSd_sfn) + prop(propSd_sfn) + combined2()
  })
}
