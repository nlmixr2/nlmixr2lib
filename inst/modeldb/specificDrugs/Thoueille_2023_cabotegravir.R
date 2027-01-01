Thoueille_2023_cabotegravir <- function() {
  description <- paste(
    "One-compartment population PK model for oral and long-acting intramuscular",
    "cabotegravir in real-life people living with HIV in the Swiss HIV Cohort",
    "Study (SHCS-879; Thoueille et al., PAGE 31, 2023, Abstr 10475). Oral and",
    "intramuscular administrations enter the central compartment through distinct",
    "first-order absorption rate constants (ka_oral = 2.76 1/h; ka_im = 0.0011 1/h)",
    "with distinct apparent distribution volumes (vc_oral = 10.6 L; vc_im = 19 L)",
    "switched by ROUTE_ORAL, and share an identical linear apparent clearance",
    "(cl = 0.199 L/h). Intramuscular cabotegravir displays flip-flop kinetics",
    "(ka_im < cl / vc_im). Female sex (SEXF) reduces ka_im by 43%, lowering the",
    "early intramuscular trough at week 8 and raising the week 24 trough. Because",
    "the source is a conference abstract, unreported inter-individual variabilities",
    "(ka_oral, vc_oral) and unreported residual error are encoded as fixed(0)."
  )
  reference <- "Thoueille P, Decosterd LA, Buclin T, Guidi M, Swiss HIV Cohort Study. Pharmacometrics-based analysis of long-acting cabotegravir over 6 months in real-life people living with HIV in Switzerland. PAGE 31 (2023) Abstr 10475 [www.page-meeting.org/?abstract=10475]."
  vignette <- "Thoueille_2023_cabotegravir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot_oral", "depot_im")

  covariateData <- list(
    SEXF = list(
      description = "Biological sex / gender indicator, 1 = female (women), 0 = male (men)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Time-fixed subject covariate. Results report a significant association",
        "between gender and k12 with a 43% slower k12 in women compared to men",
        "(ka_im * (1 - 0.43 * SEXF)), attributed to flip-flop kinetics after",
        "intramuscular injection. Applied to ka_im only (not ka_oral). Anchoring",
        "the abstract's reported base-model k12 IM (0.0011 1/h) at SEXF = 0",
        "reproduces the abstract's simulated week 24 median Cmin and 95% intervals",
        "in both sexes within 1%."
      ),
      source_name = "gender"
    ),
    ROUTE_ORAL = list(
      description = "Administration route indicator: 1 = oral cabotegravir dosing period, 0 = long-acting intramuscular cabotegravir dosing period",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (long-acting intramuscular injection; no third route is modelled)",
      notes = paste(
        "Row-level indicator selecting the apparent central distribution volume",
        "(vc_oral = 10.6 L when ROUTE_ORAL = 1; vc_im = 19 L when ROUTE_ORAL = 0).",
        "Oral doses are entered into depot_oral with ROUTE_ORAL = 1 and",
        "intramuscular doses into depot_im with ROUTE_ORAL = 0. In a sequential",
        "oral lead-in followed by intramuscular injection, switch ROUTE_ORAL from",
        "1 to 0 starting at the first intramuscular loading dose; oral carryover",
        "decays with t1/2 = 37 h and is negligible by week 8 (4 weeks post-loading)."
      ),
      source_name = "administration route (oral vs i.m.)"
    )
  )

  # Covariates listed in Methods as available and tested for significance on the
  # base model parameters, but not retained in the final covariate model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on base model parameters (Methods) and not retained; baseline distribution not reported in the abstract.",
      source_name = "age"
    ),
    RACE_BLACK = list(
      description = "Self-reported Black ethnicity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = "Ethnicity was screened on base model parameters (Methods) and not retained; ethnic breakdown and coding are not reported in the abstract.",
      source_name = "ethnicity"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on base model parameters (Methods) and not retained; baseline distribution not reported in the abstract.",
      source_name = "bodyweight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on base model parameters (Methods) and not retained; baseline distribution not reported in the abstract.",
      source_name = "body mass index"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on base model parameters (Methods) and not retained; baseline distribution not reported in the abstract.",
      source_name = "height"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate by CKD-EPI equations (Levey 2009)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on base model parameters as CKD-EPI eGFR (Methods, Ref. 8) and not retained; baseline distribution not reported in the abstract.",
      source_name = "eGFR (CKD-EPI)"
    ),
    DIS_CIRRHOSIS = list(
      description = "Liver cirrhosis indicator (classified according to the Child-Pugh score)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver cirrhosis)",
      notes = "Screened on base model parameters classified by Child-Pugh score (Methods, Ref. 9) and not retained; prevalence not reported in the abstract.",
      source_name = "liver cirrhosis (Child-Pugh score)"
    ),
    DIS_CHF = list(
      description = "Heart failure indicator (classified according to the NYHA scale)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no heart failure)",
      notes = "Screened on base model parameters classified by NYHA scale (Methods, Ref. 10) and not retained; prevalence not reported in the abstract.",
      source_name = "heart failure (NYHA scale)"
    )
  )

  compartmentData <- list(
    depot_oral = list(analyte = "cabotegravir", units = "mg", specimen = "administration site", verified = TRUE),
    depot_im = list(analyte = "cabotegravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cabotegravir", units = "mg", specimen = "plasma", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 154L,
    n_observations = 622L,
    n_studies = 1L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = "Real-life people living with HIV (PLWH) enrolled in the Swiss HIV Cohort Study (SHCS-879) receiving long-acting injectable cabotegravir plus rilpivirine under prospective therapeutic drug monitoring.",
    dose_range = "Optional 1-month oral lead-in (standard labelled dose 30 mg once daily; not printed in abstract), followed by intramuscular loading doses (600 mg) and maintenance injections every 2 months (600 mg q2m) or every 1 month (400 mg q1m) per cited product labels [1-3].",
    regions = "Switzerland (nationwide multicenter Swiss HIV Cohort Study, SHCS-879)",
    notes = paste(
      "622 cabotegravir concentrations measured in 154 PLWH (501 obtained during",
      "the long-acting intramuscular dosing period; 121 during oral lead-in).",
      "Analysis performed in NONMEM. Baseline demographic distributions (age,",
      "weight, BMI, height, sex proportion, ethnicity, eGFR, Child-Pugh, NYHA)",
      "are not printed in the PAGE 31 conference abstract. A subsequent full",
      "journal article on an expanded SHCS dataset was published in Clin Pharmacol",
      "Ther 2024;115(6):1450-1459 (doi:10.1002/cpt.3240)."
    )
  )

  ini({
    # =====================================================================
    # Structural PK parameters from Thoueille et al. PAGE 31 (2023) Abstr 10475,
    # Results section. All parameters are apparent (bioavailability is not
    # mentioned or estimated in the abstract). Because the abstract prints only
    # the base-model parameter table alongside the gender effect on k12, the
    # reported k12 IM (0.0011 1/h) is anchored as the male reference (SEXF = 0);
    # see vignette Errata for the quantitative check against reported week 8
    # and week 24 Cmin values.
    # =====================================================================
    lka_oral <- log(2.76);   label("Oral first-order absorption rate constant k12 oral (1/h)")                    # Results: 'k12 of 2.76 h-1 ... for oral'
    lka_im   <- log(0.0011); label("Intramuscular first-order absorption rate constant k12 IM for men (1/h)")    # Results: 'k12 of ... 0.0011 h-1 (39%) ... for i.m. administrations'
    lvc_oral <- log(10.6);   label("Oral apparent central volume of distribution V oral (L)")                    # Results: 'volumes of distribution of 10.6 L ... for oral'
    lvc_im   <- log(19);     label("Intramuscular apparent central volume of distribution V IM (L)")             # Results: 'volumes of distribution of ... 19 L (73%) ... for i.m. administrations'
    lcl      <- log(0.199);  label("Apparent clearance CL shared across oral and IM administrations (L/h)")      # Results: 'an identical CL of 0.199 L/h (26%)'

    # =====================================================================
    # Retained covariate effect (Results section).
    # Female sex reduces intramuscular k12 by 43% compared to men, i.e.
    # ka_im(women) = 0.57 * ka_im(men).
    # =====================================================================
    cov_sexf_ka_im <- -0.43; label("Fractional change in intramuscular k12 in women versus men (unitless)")        # Results: '43% slower k12 in women compared to men'

    # =====================================================================
    # Inter-individual variability (log-normal: omega^2 = log(1 + CV^2)).
    # The abstract reports IIV CV% for k12 IM (39%), V IM (73%), and CL (26%),
    # and does not report IIV for k12 oral or V oral. Unreported IIVs are
    # encoded as fixed(0) rather than class-typical placeholders; setting
    # etalvc_oral = 0 is also confirmed by the abstract's oral steady-state
    # Cmin 95% interval (2584-9071 ng/mL).
    # =====================================================================
    etalka_oral ~ fixed(0)    # Not reported in abstract; encoded as zero
    etalka_im   ~ 0.1415868   # Results: k12 IM IIV 39% CV; log(1 + 0.39^2) = 0.1415868
    etalvc_oral ~ fixed(0)    # Not reported in abstract; encoded as zero (confirmed by oral SS Cmin 95% CI)
    etalvc_im   ~ 0.4271604   # Results: V IM IIV 73% CV; log(1 + 0.73^2) = 0.4271604
    etalcl      ~ 0.0654125   # Results: CL IIV 26% CV; log(1 + 0.26^2) = 0.0654125

    # =====================================================================
    # Residual unexplained variability.
    # Not reported in the conference abstract; encoded as fixed(0) so the model
    # does not inject an unverified class-typical error term.
    # =====================================================================
    propSd <- fixed(0); label("Proportional residual error; not reported in abstract (fraction)")                # Not reported in abstract; encoded as zero
  })

  model({
    # 1. Individual PK parameters
    ka_oral <- exp(lka_oral + etalka_oral)
    ka_im   <- exp(lka_im + etalka_im) * (1 + cov_sexf_ka_im * SEXF)
    vc_oral <- exp(lvc_oral + etalvc_oral)
    vc_im   <- exp(lvc_im + etalvc_im)
    vc      <- ROUTE_ORAL * vc_oral + (1 - ROUTE_ORAL) * vc_im
    cl      <- exp(lcl + etalcl)

    # 2. Micro-constant (k20 = CL / V)
    kel <- cl / vc

    # 3. One-compartment ODE system with distinct oral and IM first-order depots
    d/dt(depot_oral) <- -ka_oral * depot_oral
    d/dt(depot_im)   <- -ka_im * depot_im
    d/dt(central)    <-  ka_oral * depot_oral + ka_im * depot_im - kel * central

    # 4. Observation in ng/mL (dose in mg, volume in L -> central / vc is mg/L = ug/mL; * 1000 -> ng/mL)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
