Prados_2014_cephalexin_dog <- function() {
  description <- "Preclinical (dog). One-compartment population PK model with first-order absorption and an absorption lag time for oral cephalexin in healthy adult and aged Beagle and mixed-breed dogs given a single 25 mg/kg dose as an aqueous solution or a tablet (Prados 2014). The model is parameterised in apparent volume per kilogram (Vd/F) and an elimination rate constant (ke): age class (aged vs adult) acts on lag time, Vd/F and ke, breed (Beagle vs mixed breed) on Vd/F, and sex on ke, all as exponential effects of 0/1 indicators. Formulation had no effect. The paper estimated inter-individual and inter-occasion variability on all four parameters but did not report their magnitudes, so this file carries the typical-value model and the reported combined residual error only."
  reference <- "Prados AP, Schaiquevich P, Kreil V, Monfrinotti A, Quaine P, Tarragona L, Hallu R, Rebuelto M. A Population Pharmacokinetic Approach to Describe Cephalexin Disposition in Adult and Aged Dogs. Vet Med Int. 2014;2014:789353. doi:10.1155/2014/789353"
  vignette <- "Prados_2014_cephalexin_dog"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to convert the per-kilogram apparent volume (Vd/F, mL/kg in Prados 2014",
        "Table 3) to an absolute volume, so that a dose in mg gives a concentration in ug/mL.",
        "Body weight was not tested as a covariate in the paper; every dog received 25 mg/kg",
        "(Methods 2.2), so a 25 * WT mg dose reproduces the study design. Adults weighed",
        "8-26 kg (median 12) and aged dogs 10-24 kg (median 14) (Table 1)."
      ),
      source_name = "body weight (dose normalisation)"
    ),
    AGE_GE10 = list(
      description = "Aged-dog indicator (1 = aged dog, 0 = adult dog)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult dog)",
      notes = paste(
        "Prados 2014 codes age as a categorical covariate, '0 = adult; 1 = aged dog'",
        "(Methods 2.3 and Table 2 footnote), without printing the age that separates the two",
        "classes. The aged dogs were 10-13 years old (median 12, n = 5) and the adults 2-8",
        "years old (median 3, n = 9) (Table 1), so AGE >= 10 years reproduces the paper's",
        "classification of every dog in the analysis; any cut between 8 and 10 years would",
        "do the same, and the paper gives no basis for classifying a 9-year-old dog. Acts on",
        "Tlag, Vd/F and ke (Table 3 footnote a)."
      ),
      source_name = "age (0 = adult; 1 = aged dog)"
    ),
    STRAIN_BEAGLE = list(
      description = "Beagle-breed indicator (1 = Beagle, 0 = mixed breed)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mixed-breed dog)",
      notes = paste(
        "Prados 2014 codes breed as '0 = mixed breed and 1 = Beagle' (Methods 2.3), same",
        "orientation as this column, no value transformation. Nine Beagles and five",
        "mixed-breed dogs (Table 1). Acts on Vd/F only (Table 3 footnote a)."
      ),
      source_name = "breed (0 = mixed breed; 1 = Beagle)"
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Prados 2014 codes sex as '0 = female and 1 = male' (Methods 2.3), the reverse of",
        "SEXF, so the paper's sex indicator is (1 - SEXF) and the coefficient cov_male_kel",
        "keeps the paper's sign: males eliminate cephalexin faster. Seven females and seven",
        "males, none castrated (Table 1; Discussion). Acts on ke only (Table 3 footnote a)."
      ),
      source_name = "sex (0 = female; 1 = male)"
    )
  )

  covariatesDataExcluded <- list(
    FORM_CEPHALEXIN_TABLET = list(
      description = "Tablet-formulation indicator (1 = 500 mg tablet, 0 = 5% aqueous solution)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral solution)",
      notes = paste(
        "Coded '0 = solution and 1 = tablet' (Methods 2.3); 14 solution and 8 tablet",
        "pharmacokinetic studies (Table 1). Screened on all four parameters and not",
        "retained: 'Formulation did not affect the variability of any of the",
        "pharmacokinetic parameters' (Abstract; Discussion)."
      ),
      source_name = "pharmaceutical formulation"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cephalexin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cephalexin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "dog (Beagle and mixed breed)",
    n_subjects = 14L,
    n_studies = 3L,
    n_observations = "286 plasma cephalexin concentrations from 22 pharmacokinetic studies (occasions) in 14 dogs; 55 concentrations below the 0.78 ug/mL limit of quantification were modelled as censored (Results).",
    age_range = "2-8 years in adults (median 3, n = 9); 10-13 years in aged dogs (median 12, n = 5)",
    weight_range = "8-26 kg in adults (median 12); 10-24 kg in aged dogs (median 14)",
    sex_female_pct = 50,
    breed = "Beagle n = 9; mixed breed n = 5",
    disease_state = "healthy, non-castrated dogs from the kennels of the Facultad de Ciencias Veterinarias, Universidad de Buenos Aires",
    dose_range = "single oral 25 mg/kg cephalexin after an overnight fast, as a 5% aqueous solution of cephalexin monohydrate (14 occasions) or a 500 mg tablet (8 occasions), with at least one week of wash-out between occasions",
    regions = "Argentina",
    notes = paste(
      "Pooled from three earlier studies by the same group (Prados et al., refs 9-11) plus",
      "unpublished data with a common design: morning dosing after an overnight fast, food",
      "at 6 h and water at 2 h post-dose, jugular sampling at 0, 0.16, 0.33, 0.5, 0.75, 1,",
      "1.5, 2, 2.5, 3.5, 5.5, 7.5, 9.5 and 11.5 h, microbiological assay (Methods 2.1-2.2).",
      "Fitted in Monolix 4.2 by SAEM (Methods 2.3)."
    )
  )

  ini({
    # Structural typical values -- Prados 2014 Table 3, 'Final model mean
    # estimate (s.e)' column, i.e. a non-Beagle adult female dog. Table 3
    # footnote a restates the final model with Tlag = 0.144 rather than the
    # table's 0.143; the table cell is used (difference 0.7%, within the
    # rounding of either). Vd/F is printed in mL/kg and is carried here in
    # L/kg (565 mL/kg = 0.565 L/kg).
    ltlag <- log(0.143); label("Absorption lag time Tlag (h)") # Prados 2014 Table 3: Tlag = 0.143 h (s.e. 0.051); footnote a: 0.144
    lka <- log(1.39); label("First-order absorption rate constant ka (1/h)") # Prados 2014 Table 3: Ka = 1.39 1/h (s.e. 0.15)
    lvc <- log(0.565); label("Apparent volume of distribution Vd/F per kg body weight (L/kg)") # Prados 2014 Table 3: Vd/F = 565 mL/kg (s.e. 30)
    lkel <- log(0.340); label("Elimination rate constant ke, printed 'ke/F' (1/h)") # Prados 2014 Table 3: Ke/F = 0.340 1/h (s.e. 0.014); footnote a: 0.34

    # Covariate effects -- Prados 2014 Table 3 footnote a:
    #   Tlag = 0.144 * exp(1.42 * age)
    #   Vd/F = 565 * exp(-0.25 * age) * exp(0.337 * breed)
    #   Ke   = 0.34 * exp(0.124 * sex) * exp(-0.154 * age)
    # with age 1 = aged, breed 1 = Beagle, sex 1 = male (Methods 2.3).
    cov_age_ge10_tlag <- 1.42; label("Effect of aged-dog status on log Tlag (unitless)") # Prados 2014 Table 3 footnote a: exp(1.42 x age)
    cov_age_ge10_vc <- -0.25; label("Effect of aged-dog status on log Vd/F (unitless)") # Prados 2014 Table 3 footnote a: exp(-0.25 x age)
    cov_strain_beagle_vc <- 0.337; label("Effect of Beagle breed on log Vd/F (unitless)") # Prados 2014 Table 3 footnote a: exp(0.337 x breed)
    cov_male_kel <- 0.124; label("Effect of male sex on log ke (unitless)") # Prados 2014 Table 3 footnote a: exp(0.124 x sex), sex 1 = male
    cov_age_ge10_kel <- -0.154; label("Effect of aged-dog status on log ke (unitless)") # Prados 2014 Table 3 footnote a: exp(-0.154 x age)

    # Residual error -- Prados 2014 Table 3, 'Residual variability' rows of
    # the final model; 'combination error model' (Results). The proportional
    # row is headed '(%)' but its value 0.133 is a fraction (13.3%).
    propSd <- 0.133; label("Proportional residual error (fraction)") # Prados 2014 Table 3: Proportional = 0.133 (s.e. 0.009)
    addSd <- 0.100; label("Additive residual error (ug/mL)") # Prados 2014 Table 3: Additive = 0.100 mg/L (s.e. 0.03)
  })

  model({
    # Typical-value model: Prados 2014 estimated exponential inter-individual
    # and inter-occasion variability on all four parameters (Results) but did
    # not report their magnitudes, so no random effects are carried.
    tlag <- exp(ltlag + cov_age_ge10_tlag * AGE_GE10)
    ka <- exp(lka)
    vc <- exp(lvc + cov_age_ge10_vc * AGE_GE10 + cov_strain_beagle_vc * STRAIN_BEAGLE) * WT
    kel <- exp(lkel + cov_male_kel * (1 - SEXF) + cov_age_ge10_kel * AGE_GE10)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # vc in L and central in mg give mg/L = ug/mL.
    Cc <- central / vc
    # Monolix 4.2 combined error; the paper does not say which of Monolix's
    # two combined forms was used, and 'combined1' (SD = a + b * f) is taken.
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
