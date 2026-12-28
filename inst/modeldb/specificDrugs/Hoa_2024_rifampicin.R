Hoa_2024_rifampicin <- function() {
  description <- "One-compartment population pharmacokinetic model with first-order absorption and first-order elimination for oral rifampicin at autoinduced steady state in Korean adults with tuberculosis (Hoa 2024); total body weight is an allometric covariate on CL/F and Vd/F (fixed exponents 0.75 and 1, 60 kg reference), and CL/F is 16.6% higher in SLCO1B1 c.521T>C (rs4149056) wild-type (TT) patients than in carriers of the variant allele (TC or CC)"
  reference <- paste(
    "Hoa PQ, Kim HK, Jang TW, Seo H, Oh JY, Kim HC, Shin AY, Min J, Jayanti RP,",
    "Hung TM, Anh NK, Ahn S, Long NP, Cho Y-S, Shin J-G; on behalf of the cPMTb.",
    "Population pharmacokinetic model of rifampicin for personalized tuberculosis",
    "pharmacotherapy: Effects of SLCO1B1 polymorphisms on drug exposure.",
    "Int J Antimicrob Agents. 2024;63(2):107034.",
    "doi:10.1016/j.ijantimicag.2023.107034."
  )
  vignette <- "Hoa_2024_rifampicin"

  # The assay and every table report rifampicin concentrations in ug/mL
  # (validated range 0.2-10 ug/mL; LLOQ 0.2 ug/mL). ug/mL and mg/L are the same
  # unit, so a dose in mg divided by a volume in L needs no conversion.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size descriptor on both CL/F and Vd/F with fixed exponents 0.75 and 1, normalised to a 60 kg typical patient (Table 3 parameter rows 'CL/F ... = theta1 * (WT/60)^0.75' and 'Vd/F (L) = theta3 * (WT/60)^1', and the Table 3 footnote: 'typical values reported here refer to the typical patient, with a body weight of 60 kg'). Training-set median 57.5 kg, range 32.0-104.0 kg (Table 1).",
      source_name = "WT"
    ),
    SNP_SLCO1B1_RS4149056_HET = list(
      description = "SLCO1B1 c.521T>C (rs4149056) heterozygous (TC) indicator (1 = TC, 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Hoa 2024 pools the heterozygous (TC) and homozygous-variant (CC) genotypes into a single 'variant' group because only 18 of 869 patients (2.1%) were CC (Table 2; Discussion: 'we divided the genotype into wildtype (TT) and variant (TC and CC)'). The variant group is the CL/F reference (theta1); wild-type TT patients take the fractional increase theta2. The model therefore reads the genotype as wild-type = 1 - HET - HOM, and the HET and HOM columns must never both be 1. Genotype counts in the full cohort: TT 658 (75.7%), TC 193 (22.2%), CC 18 (2.1%) (Table 2).",
      source_name = "rs4149056 genotype (c.521T>C), TC"
    ),
    SNP_SLCO1B1_RS4149056_HOM = list(
      description = "SLCO1B1 c.521T>C (rs4149056) homozygous-variant (CC) indicator (1 = CC, 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Pooled with the heterozygote into the 'variant' group, which takes the reference CL/F (see SNP_SLCO1B1_RS4149056_HET). The paper estimates no separate CC effect.",
      source_name = "rs4149056 genotype (c.521T>C), CC"
    )
  )

  # Covariates that Hoa 2024 screened in the stepwise covariate search
  # (Results 3.2; Supplementary S.1) but did not retain. Documentation only.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on ka, CL/F and Vd/F; not retained. Training-set median 59 years, range 18-96 (Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened; not retained. Training-set median 165 cm, range 140-190 (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. Training set 68.8% male (Table 1)."
    ),
    FED = list(
      description = "Fed state at dosing (1 = fed)",
      units = "(binary)",
      type = "binary",
      notes = "Fasting/fed condition screened and not retained in the final model, although the Discussion notes lower bioavailability and ka in fed patients. Training set 91.2% fasting (Table 1)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened; not retained. Training-set median 25 U/L (Table 1)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened; not retained. Training-set median 19 U/L (Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. Training-set median 0.6 mg/dL (Table 1). Serum total protein (median 7.2 g/dL), BUN and creatinine were screened as well and not retained; they have no canonical covariate column in this library."
    ),
    SNP_SLCO1B1_RS2306283_HET = list(
      description = "SLCO1B1 c.388A>G (rs2306283) heterozygous indicator",
      units = "(binary)",
      type = "binary",
      notes = "rs2306283 was genotyped and screened on CL/F but 'was not a significant covariate' (Discussion). AA 6.1%, AG 39.4%, GG 54.5% (Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 510L,
    n_observations = 545L,
    n_studies = 1L,
    n_sites = 22L,
    age_range = "18-96 years (training set; median 59)",
    age_median = "59 years",
    weight_range = "32.0-104.0 kg (training set)",
    weight_median = "57.5 kg",
    sex_female_pct = 31.2,
    race_ethnicity = c(Korean = 100),
    disease_state = "Adults (>= 18 years) with pulmonary or extrapulmonary tuberculosis treated with rifampicin for at least 2 weeks (to reach maximal autoinduction); critically ill patients excluded.",
    dose_range = "Oral rifampicin 450 or 600 mg once daily (10 +/- 5 mg/kg).",
    regions = "Republic of Korea (22 hospitals of the cPMTb cohort; NCT05280886).",
    genotype = "SLCO1B1 rs4149056 TT 75.7%, TC 22.2%, CC 2.1%; rs2306283 AA 6.1%, AG 39.4%, GG 54.5% (Table 2, full cohort of 869).",
    notes = "Model developed on a training set of 510 patients (545 concentrations) randomly split 4:1 from patients enrolled up to 2021-11-24; externally validated on 359 patients (372 concentrations). One or two samples per patient drawn at random times 0-24 h after the last dose. Below-LLOQ concentrations (LLOQ 0.2 ug/mL) were imputed as half the LLOQ. Fasting 91.2% in the training set. Demographics from Table 1, genotype distribution from Table 2."
  )

  ini({
    # Structural parameters (Table 3, typical patient of 60 kg body weight).
    # The SLCO1B1 rs4149056 VARIANT group (TC or CC) is the CL/F reference:
    # Table 3 row 'CL/F, variant group (L/h) = theta1 * (WT/60)^0.75'.
    lcl <- log(6.05); label("Apparent clearance for a 60 kg SLCO1B1 rs4149056 variant (TC/CC) patient (L/h)") # Table 3 theta1 = 6.05; Results 'CL/F ... 6.05 (L/h) in the ... variant group'
    lvc <- log(36.5); label("Apparent volume of distribution for a 60 kg patient (L)") # Table 3 theta3 = 36.5; Results 'Vd/F ... 36.5 L'
    lka <- log(1.52); label("Absorption rate constant (1/h)") # Table 3 theta4 = 1.52; Results 'ka ... 1.52 (1/h)'

    # Allometric exponents appear as fixed numbers inside the Table 3 equations
    # (no theta, no RSE), so they are encoded as fixed.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 3 '(WT/60)^0.75'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vd/F (unitless)") # Table 3 '(WT/60)^1'

    # Fractional increase in CL/F for wild-type (TT) patients:
    # Table 3 'CL/F, wild-type group (L/h) = theta1 * (1 + theta2)' prints
    # theta2 = 0.17 to two decimals; the Abstract and Discussion state the
    # unrounded effect, 'CL/F was 16.6% higher in the wild-type group', and the
    # Results give the two typical values 7.05 and 6.05 L/h (7.05 / 6.05 =
    # 1.165). 0.166 is used so the model reproduces all three statements.
    cov_slco1b1_wt_cl <- 0.166; label("Fractional increase in CL/F for SLCO1B1 rs4149056 wild-type (TT) patients (unitless)") # Abstract/Discussion '16.6% higher'; Table 3 theta2 = 0.17 (rounded)

    # Interindividual variability, reported in Table 3 as '% CV' with
    # exponential (log-normal) random effects (Supplementary S.1). The paper
    # gives no CV definition, so omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.259^2) # Table 3 'IIV of CL (% CV)' = 25.9
    etalvc ~ log(1 + 0.417^2) # Table 3 'IIV of Vd (% CV)' = 41.7
    etalka ~ log(1 + 1.187^2) # Table 3 'IIV of ka (% CV)' = 118.7

    # Combined additive + proportional residual error. Table 3 reports both
    # components as sigma^2 and its footnote defines sigma^2 as the 'variance
    # of residual variability', so the standard deviations are the square
    # roots of the printed values.
    addSd <- sqrt(1.77); label("Additive residual standard deviation (mg/L)") # Table 3 'sigma^2 Add' = 1.77 (variance)
    propSd <- sqrt(0.18); label("Proportional residual standard deviation (fraction)") # Table 3 'sigma^2 Prop' = 0.18 (variance)
  })

  model({
    # SLCO1B1 rs4149056 wild-type (TT) indicator. The paper pools TC and CC
    # as 'variant' (the reference); TT carries the clearance increase.
    slco1b1Wildtype <- 1 - SNP_SLCO1B1_RS4149056_HET - SNP_SLCO1B1_RS4149056_HOM

    # Individual parameters (Table 3):
    #   CL/F = 6.05 * (WT/60)^0.75 * (1 + 0.166 * TT)
    #   Vd/F = 36.5 * (WT/60)^1
    #   ka   = 1.52
    cl <- exp(lcl + etalcl) * (WT / 60)^cov_wt_cl * (1 + cov_slco1b1_wt_cl * slco1b1Wildtype)
    vc <- exp(lvc + etalvc) * (WT / 60)^cov_wt_vc
    ka <- exp(lka + etalka)

    kel <- cl / vc

    # One-compartment disposition with first-order absorption (NONMEM ADVAN2
    # equivalent). CL/F and Vd/F are apparent oral parameters, so no f(depot).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
