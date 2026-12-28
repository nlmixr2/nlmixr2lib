Courlet_2020_atorvastatin <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for oral atorvastatin and its",
    "major active metabolite o-hydroxyatorvastatin (o-OH-atorvastatin) in aging",
    "people living with HIV (Courlet 2020). A single depot is absorbed with a",
    "total first-order rate constant ka (fixed); a fraction FR of the absorbed",
    "dose reaches the metabolite compartment directly (presystemic metabolism,",
    "logit scale) and the rest enters a two-compartment atorvastatin system.",
    "Atorvastatin is converted systemically to o-OH-atorvastatin with a",
    "first-order rate constant k23 that is part of the total apparent",
    "atorvastatin clearance; o-OH-atorvastatin has one compartment sharing the",
    "atorvastatin central volume. Boosted antiretrovirals lower atorvastatin",
    "CL/F by 58% and logit(FR) by 2.25; CYP3A4 inducers raise CL/F by 78%.",
    "Dose and both concentrations are molar (nmol, nmol/L). Proportional",
    "residual error for atorvastatin and combined error for the metabolite;",
    "the 66% correlation between the two residual errors is not encoded."
  )
  reference <- paste(
    "Courlet P, Decosterd LA, Alves Saldanha S, Cavassini M, Stader F,",
    "Stoeckle M, Buclin T, Marzolini C, Csajka C, Guidi M; Swiss HIV Cohort",
    "Study. Influence of Drug-Drug Interactions on the Pharmacokinetics of",
    "Atorvastatin and Its Major Active Metabolite ortho-OH-Atorvastatin in",
    "Aging People Living with HIV. Clin Pharmacokinet. 2020;59(8):1037-1048.",
    "doi:10.1007/s40262-020-00876-0"
  )
  vignette <- "Courlet_2020_atorvastatin"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = paste(
      "nmol/L for Cc (atorvastatin) and Cc_oatv (o-OH-atorvastatin); the",
      "analysis converted doses to nmol and concentrations to nmol/L (Methods,",
      "Base Model). A 10 mg atorvastatin dose is 10e6 / 558.64 = 17,901 nmol."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "atorvastatin",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "atorvastatin",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "atorvastatin",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_oatv = list(
      analyte = "o-hydroxyatorvastatin",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_CYP3A4_INH_STRONG = list(
      description = paste(
        "Concomitant boosted antiretroviral regimen (1 = ritonavir- or",
        "cobicistat-boosted darunavir, ritonavir-boosted atazanavir or",
        "cobicistat-boosted elvitegravir; 0 = none)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no boosted ARV regimen)",
      notes = paste(
        "Paper covariate 'boosted ARVs' (Table 2). Two effects:",
        "CL/F x (1 - 0.58 * CONMED_CYP3A4_INH_STRONG) and",
        "logit(FR) - 2.25 * CONMED_CYP3A4_INH_STRONG (Table 2 footnote 'Final",
        "model'). Table 1 flags the four boosted ARVs as strong CYP3A4 and",
        "OATP1B1 inhibitors; boosted darunavir accounts for 74 of their 78",
        "concentrations. Verapamil (2 concentrations) carries the same Table 1",
        "footnote and is not named in the covariate model, but the Discussion's",
        "count of 80 concentrations under boosted regimens equals 78 + 2, which",
        "suggests the 2 verapamil concentrations were coded 1 as well. 12 of",
        "those 80 concentrations were also under a CYP3A4 inducer (Discussion)."
      ),
      source_name = "boosted ARVs"
    ),
    CONMED_CYP3A4_IND = list(
      description = paste(
        "Concomitant CYP3A4-inducing antiretroviral (1 = efavirenz, etravirine",
        "or nevirapine; 0 = none)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CYP3A4-inducing ARV)",
      notes = paste(
        "Paper covariate 'CYP3A4 inducers' (Table 2):",
        "CL/F x (1 + 0.78 * CONMED_CYP3A4_IND). Table 1 classifies efavirenz",
        "(12 concentrations) and etravirine (29) as strong and nevirapine (4)",
        "as a moderate CYP3A4 inducer after the FDA table cited in Methods; the",
        "covariate model pools 'CYP3A4 inducers' without stating whether the",
        "moderate inducer nevirapine was included."
      ),
      source_name = "CYP3A4 inducers"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F and FR and not retained (Delta OFV > -0.4, p > 0.1; Results, Base and Covariate Model)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Not tested: exploratory plots showed no effect (Results, Base and Covariate Model)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Not tested: exploratory plots showed no effect (Results, Base and Covariate Model)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Not tested: exploratory plots showed no effect (Results, Base and Covariate Model)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Not tested: exploratory plots showed no effect (Results, Base and Covariate Model)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 59L,
    n_studies = 2L,
    n_observations = "176 atorvastatin + 115 o-OH-atorvastatin concentrations",
    age_median = "64 years (IQR 58-71)",
    weight_median = "73 kg (IQR 65-84)",
    sex_female_pct = 22,
    disease_state = "Aging people living with HIV on antiretroviral therapy and taking atorvastatin",
    dose_range = "Atorvastatin 5-40 mg orally once daily; steady state assumed except after reported missed doses",
    regions = "Switzerland",
    co_medication = paste(
      "Per atorvastatin concentration (n = 176, Table 1): ritonavir-boosted",
      "darunavir 50, cobicistat-boosted darunavir 24, ritonavir-boosted",
      "atazanavir 2, cobicistat-boosted elvitegravir 2, efavirenz 12,",
      "etravirine 29, nevirapine 4, rilpivirine 2, dolutegravir 80,",
      "raltegravir 26, verapamil 2"
    ),
    notes = paste(
      "Rich-sampling DDI study in the Swiss HIV Cohort Study (NCT03515772; 9",
      "subjects, 98 atorvastatin and 62 o-OH-atorvastatin concentrations) plus",
      "sparse samples at biannual cohort visits (SHCS project 815; 55 subjects,",
      "78 and 53 concentrations). 38% of o-OH-atorvastatin concentrations were",
      "below the 0.5 ng/mL LLOQ (M6 method for rich data, excluded for sparse",
      "data). Demographics from Table 1."
    )
  )

  ini({
    lka <- fixed(log(2.59)); label("Total first-order absorption rate constant ka (1/h)") # Table 2, 'ka (h-1)' = 2.59 FIX (from the preliminary rich-data parent analysis)
    logitfm_oatv <- -1.56; label("Logit of FR, the fraction of the absorbed dose reaching o-OH-atorvastatin presystemically (unitless)") # Table 2, 'Logit FRator-oOH' = -1.56 (RSE 10%)
    cov_conmed_cyp3a4_inh_strong_logitfm_oatv <- -2.25; label("Additive shift in logit(FR) with a boosted ARV regimen (unitless)") # Table 2, 'theta boosted ARVs' (FR row) = -2.25 (RSE 28%)
    lcl <- log(230); label("Total apparent atorvastatin clearance CLator (L/h)") # Table 2, 'CLator (L/h)' = 230 (RSE 12%)
    cov_conmed_cyp3a4_inh_strong_cl <- -0.58; label("Fractional change in CLator with a boosted ARV regimen (unitless)") # Table 2, 'theta boosted ARVs' (CL row) = -0.58 (RSE 9%)
    cov_conmed_cyp3a4_ind_cl <- 0.78; label("Fractional change in CLator with a CYP3A4 inducer (unitless)") # Table 2, 'theta CYP3A4 inducers' = 0.78 (RSE 39%)
    lvc <- log(2910); label("Apparent central volume of atorvastatin, shared by o-OH-atorvastatin, Vcator = Vcmet (L)") # Table 2, 'Vcator=Vcmet (L)' = 2910 (RSE 33%)
    lvp <- log(617); label("Apparent peripheral volume of atorvastatin Vpator (L)") # Table 2, 'Vpator (L)' = 617 (RSE 27%)
    lq <- log(98); label("Apparent intercompartmental clearance Q (L/h)") # Table 2, 'Q (L/h)' = 98 (RSE 14%)
    lk_oatv_form <- log(0.0072); label("Systemic atorvastatin to o-OH-atorvastatin formation rate constant k23 (1/h)") # Table 2, 'k23 (h-1)' = 0.0072 (RSE 14%)
    lcl_oatv <- log(116); label("Apparent o-OH-atorvastatin clearance CLo-OH-ator (L/h)") # Table 2, 'CLo-OH-ator (L/h)' = 116 (RSE 10%)

    etalka ~ log(1 + 2.46^2) # Table 2, 'omega ka (CV%)' = 246; omega^2 = log(1 + CV^2)
    etalogitfm_oatv ~ (0.70 / (1 - 1 / (1 + exp(1.56))))^2 # Table 2, 'omega logitFRator-oOH (CV%)' = 70, a CV of FR; SD on the logit scale = 0.70 / (1 - FR) at the typical FR 0.174
    etalcl ~ log(1 + 0.63^2) # Table 2, 'omega CLator (CV%)' = 63; omega^2 = log(1 + CV^2)
    etalvc ~ log(1 + 1.31^2) # Table 2, 'omega Vcator (CV%)' = 131; omega^2 = log(1 + CV^2)

    propSd <- 0.38; label("Atorvastatin proportional residual SD (fraction)") # Table 2, 'sigma ator, prop (CV%)' = 38 (RSE 22%)
    propSd_oatv <- 0.28; label("o-OH-atorvastatin proportional residual SD (fraction)") # Table 2, 'sigma o-OH-ator, prop (CV%)' = 28 (RSE 16%)
    addSd_oatv <- 0.41; label("o-OH-atorvastatin additive residual SD (nmol/L)") # Table 2 prints 41 nmol/L; read as 0.41 (base model 0.44 nmol/L in Results; observed range 0.9-42 nmol/L) - see vignette
  })

  model({
    # Total absorption rate constant; IIV is on the total ka (Table 2).
    ka <- exp(lka + etalka)

    # Logit-scale FR with the boosted-ARV shift (Table 2 footnote:
    # TVLogit(FR) = -1.56 - 2.25 x boosted ARVs).
    logitfm_oatv_ind <- logitfm_oatv +
      cov_conmed_cyp3a4_inh_strong_logitfm_oatv * CONMED_CYP3A4_INH_STRONG +
      etalogitfm_oatv
    fm_oatv <- expit(logitfm_oatv_ind)

    # Table 2 footnote: TVCL = 230 x (1 - 0.58 x boosted ARVs) x
    # (1 + 0.78 x CYP3A4 inducers).
    cl <- exp(lcl + etalcl) *
      (1 + cov_conmed_cyp3a4_inh_strong_cl * CONMED_CYP3A4_INH_STRONG) *
      (1 + cov_conmed_cyp3a4_ind_cl * CONMED_CYP3A4_IND)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    k_oatv_form <- exp(lk_oatv_form)
    cl_oatv <- exp(lcl_oatv)
    vc_oatv <- vc # Vcmet = Vcator (Methods, Base Model; identifiability)

    # Figure 2: k20 = CLator / Vcator - k23, so CLator is the total
    # atorvastatin clearance and k23 is the part of it forming the metabolite.
    # The parent leaves central at cl / vc whatever the split.
    kel <- cl / vc
    k20 <- kel - k_oatv_form
    k12 <- q / vc
    k21 <- q / vp
    kel_oatv <- cl_oatv / vc_oatv

    # Figure 2: depot -> atorvastatin at (1 - FR) x ka, depot -> metabolite at
    # FR x ka. Amounts are nmol, so the conversion is mole for mole.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- (1 - fm_oatv) * ka * depot -
      (k20 + k_oatv_form) * central -
      k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_oatv) <- fm_oatv * ka * depot +
      k_oatv_form * central -
      kel_oatv * central_oatv

    # nmol / L
    Cc <- central / vc
    Cc_oatv <- central_oatv / vc_oatv

    Cc ~ prop(propSd)
    Cc_oatv ~ add(addSd_oatv) + prop(propSd_oatv) + combined2()
  })
}
