Zou_2022_delamanid <- function() {
  description <- "Joint population PK model for oral delamanid and its metabolite DM-6705 in healthy adults given 50 mg tablets whole or dispersed in water: two-compartment delamanid disposition with absorption through four transit compartments (mean transit time) and a first-order absorption step, first-order formation of a two-compartment DM-6705 in proportion to the fraction metabolised, allometric body-weight scaling (reference 60 kg), a dispersing effect on the mean transit time, dose-level (25 mg, 50 mg) effects on bioavailability, and inter-occasion variability on the absorption rate, mean transit time and bioavailability."
  reference <- "Zou Y, de Jager V, Diacon A, Hesseling A, Garcia-Prats A, Svensson EM. Relative bioavailability of delamanid dispersed in water in healthy volunteers. PAGE 30 (2022) Abstr 10075 [www.page-meeting.org/?abstract=10075]."
  vignette <- "Zou_2022_delamanid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (Cc = delamanid; Cc_dm6705 = DM-6705)"
  )
  # Oral doses enter the first of the four transit compartments; `depot` is
  # the absorption compartment downstream of the chain, emptying into
  # `central` at KA. Same layout as Zou_2022_pretomanid (same authors and
  # year), where the dose enters the transit compartment and the absorption
  # compartment follows it.
  dosing <- "transit1"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of the clearances (CL/F, Q/F, CLM1/F/fm, QM1/F/fm) and volumes (Vc/F, Vp/F, VcM1/F/fm, VpM1/F/fm) of delamanid and DM-6705 around a 60 kg reference participant (poster parameter-table title 'relative to a healthy participant weighing 60 kg'; Methods 'the model used in clinical trial simulations with allometric scaling'). The exponents are not printed; 0.75 (clearances) and 1 (volumes), both fixed, are assumed, as in the Sasaki 2022 base model the poster cites.",
      source_name = "WT"
    ),
    DOSE_DELAMANID_MG = list(
      description = "Amount of delamanid, in mg, given on this dose record",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Level selector for the dose effect on bioavailability; reference 100 mg (2 x 50 mg tablets), F multiplier 1. F is multiplied by 1.34 for a 50 mg dose and 1.74 for a 25 mg dose, relative to 100 mg (poster table rows 'Dose effect of 50 mg on F (proportional)' and 'Dose effect of 25 mg on F (proportional)'). Only 25, 50 and 100 mg were studied; any other value receives the 100 mg multiplier of 1. Must be set on the dose records, where f(transit1) is evaluated.",
      source_name = "Dose"
    ),
    FORM_CRUSHED_OR_DISPERSED = list(
      description = "1 = the 50 mg delamanid tablet(s) dispersed in 5 mL water (plus 5-15 mL sugar syrup) before administration; 0 = tablets swallowed whole",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (whole tablets)",
      notes = "Multiplies the mean transit time by 0.494 (poster table row 'Dispersing effect on MTT (proportional)'). A form effect on bioavailability was tested and not retained: dispersed / whole F = 107% (90% CI 99.7-114%; abstract Results). Must be set on the dose records and on the records of the following absorption phase.",
      source_name = "Form"
    ),
    OCC = list(
      description = "Dosing-period occasion (1-4) for inter-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Each of the four single doses of the crossover (days 1, 8, 15 and 22) is one occasion, with one eta on KA, MTT and F per occasion sharing one variance per parameter. Any other OCC value (for example 0) switches the inter-occasion random effects off. Must be set on the dose records for the F term.",
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    transit1 = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    depot = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "delamanid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "delamanid", units = "mg", specimen = "plasma", verified = TRUE),
    central_dm6705 = list(
      analyte = "DM-6705",
      units = "mg delamanid-equivalents",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_dm6705 = list(
      analyte = "DM-6705",
      units = "mg delamanid-equivalents",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 26L,
    n_studies = 1L,
    n_observations = 1477L,
    age_range = "adults; not reported",
    weight_range = "not reported",
    sex_female_pct = 19.2,
    disease_state = "healthy adult volunteers",
    dose_range = "single oral doses of 25 mg (1/2 x 50 mg tablet), 50 mg and 100 mg (2 x 50 mg tablets) after a meal, each dose level given both whole and dispersed in water; every participant received 2 of the 3 dose levels (1:1:1 randomisation to 25 + 50, 25 + 100 or 50 + 100 mg) over four periods on days 1, 8, 15 and 22",
    regions = "South Africa (Cape Town)",
    notes = "Phase 1 single-dose, open-label, randomised four-period crossover relative-bioavailability study. Abstract: 21 male and 5 female participants enrolled, two withdrew and were replaced; 763 delamanid and 714 DM-6705 observations; samples pre-dose and 1, 2, 4, 6, 8, 24 and 48 h after each dose, plus 168 h after the fourth dose. The poster states '24 volunteers (5 male) completed the study', which contradicts the abstract's sex split; the abstract figure is used for sex_female_pct."
  )

  ini({
    # Absorption (poster parameter table, for 2 x 50 mg whole tablets).
    lka <- log(0.812)
    label("Absorption rate constant from the absorption compartment into central KA (1/h)") # Poster table 'KA (h-1)' = 0.812 (90% CI 0.681-0.959)
    lmtt <- log(1.41)
    label("Mean transit time through the four transit compartments, whole tablets (h)") # Poster table 'MTT (h)' = 1.41 (90% CI 1.25-1.57)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F; reference 100 mg dose (unitless)") # Poster table 'F' = '1 (fixed)'

    # Delamanid disposition, for a 60 kg participant.
    lcl <- log(20.3)
    label("Apparent clearance of delamanid CL/F (L/h)") # Poster table 'CL DLM/F (L/h)' = 20.3 (90% CI 19.1-21.7)
    lvc <- log(258)
    label("Apparent central volume of delamanid Vc/F (L)") # Poster table 'Vd DLM,central/F (L)' = 258 (90% CI 223-297)
    lvp <- log(610)
    label("Apparent peripheral volume of delamanid Vp/F (L)") # Poster table 'Vd DLM,peripheral/F (L)' = 610 (90% CI 566-660)
    lq <- log(34.3)
    label("Apparent intercompartmental clearance of delamanid Q/F (L/h)") # Poster table 'Q DLM/F (L/h)' = 34.3 (90% CI 30.3-38.5)

    # DM-6705 (M1) disposition, apparent with respect to F and fm.
    lfm <- fixed(log(1))
    label("Fraction of delamanid clearance forming DM-6705 fm (fraction)") # Poster table 'fm' = '1 (fixed)'
    lcl_dm6705 <- log(90.9)
    label("Apparent clearance of DM-6705 CLM1/F/fm (L/h)") # Poster table 'CL M1/F/fm (L/h)' = 90.9 (90% CI 83.2-98.1)
    lvc_dm6705 <- log(532)
    label("Apparent central volume of DM-6705 VcM1/F/fm (L)") # Poster table 'Vd M1,central/F/fm (L)' = 532 (90% CI 405-666)
    lvp_dm6705 <- log(20800)
    label("Apparent peripheral volume of DM-6705 VpM1/F/fm (L)") # Poster table 'Vd M1,peripheral/F/fm (L)' = 20800 (90% CI 19500-22100)
    lq_dm6705 <- log(1800)
    label("Apparent intercompartmental clearance of DM-6705 QM1/F/fm (L/h)") # Poster table 'Q M1/F/fm (L/h)' = 1800 (90% CI 1700-1910)

    # Body-weight scaling around 60 kg; exponents not printed (see the vignette).
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F, Q/F, CLM1/F/fm and QM1/F/fm (unitless)") # not printed; theory-based 0.75 as in the cited Sasaki 2022 base model
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on Vc/F, Vp/F, VcM1/F/fm and VpM1/F/fm (unitless)") # not printed; theory-based 1 as in the cited Sasaki 2022 base model

    # Covariate effects (poster parameter table).
    cov_form_crushed_or_dispersed_mtt <- 0.494
    label("Multiplier on the mean transit time for tablets dispersed in water (unitless)") # Poster table 'Dispersing effect on MTT (proportional)' = 0.494 (90% CI 0.413-0.590)
    cov_dose_50mg_fdepot <- 1.34
    label("Multiplier on F for a 50 mg dose relative to 100 mg (unitless)") # Poster table 'Dose effect of 50 mg on F (proportional)' = 1.34 (90% CI 1.26-1.42)
    cov_dose_25mg_fdepot <- 1.74
    label("Multiplier on F for a 25 mg dose relative to 100 mg (unitless)") # Poster table 'Dose effect of 25 mg on F (proportional)' = 1.74 (90% CI 1.64-1.86)

    # Inter-individual variability. The poster reports CV%; variances are
    # omega^2 = log(CV^2 + 1). No correlations are reported.
    etalcl ~ 0.0126882 # Poster table 'CL DLM/F' CV 11.3% (IIV)
    etalvc ~ 0.1560810 # Poster table 'Vd DLM,central/F' CV 41.1% (IIV)
    etalfm ~ 0.0188649 # Poster table 'fm' CV 13.8% (IIV)
    etalcl_dm6705 ~ 0.0472652 # Poster table 'CL M1/F/fm' CV 22.0% (IIV)

    # Inter-occasion variability, one eta per occasion with a shared
    # variance (occasions 2-4 fixed to the occasion-1 value).
    etaiov_ka_1 ~ 0.2215450 # Poster table 'KA' CV 49.8% (IOV)
    etaiov_ka_2 ~ fixed(0.2215450) # same variance as occasion 1
    etaiov_ka_3 ~ fixed(0.2215450) # same variance as occasion 1
    etaiov_ka_4 ~ fixed(0.2215450) # same variance as occasion 1
    etaiov_mtt_1 ~ 0.2442600 # Poster table 'MTT' CV 52.6% (IOV)
    etaiov_mtt_2 ~ fixed(0.2442600) # same variance as occasion 1
    etaiov_mtt_3 ~ fixed(0.2442600) # same variance as occasion 1
    etaiov_mtt_4 ~ fixed(0.2442600) # same variance as occasion 1
    etaiov_fdepot_1 ~ 0.0237409 # Poster table 'F' CV 15.5% (IOV)
    etaiov_fdepot_2 ~ fixed(0.0237409) # same variance as occasion 1
    etaiov_fdepot_3 ~ fixed(0.0237409) # same variance as occasion 1
    etaiov_fdepot_4 ~ fixed(0.0237409) # same variance as occasion 1

    # Residual error: proportional for each analyte.
    propSd <- 0.249
    label("Proportional residual error, delamanid (fraction)") # Poster table 'Proportional error in DLM' = 24.9%
    propSd_dm6705 <- 0.097
    label("Proportional residual error, DM-6705 (fraction)") # Poster table 'Proportional error in M1' = 9.70%
  })

  model({
    # Occasion indicators for the inter-occasion variability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 + oc3 * etaiov_mtt_3 + oc4 * etaiov_mtt_4
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4

    # Allometric scaling around 60 kg.
    wt_cl <- (WT / 60)^cov_wt_cl
    wt_v <- (WT / 60)^cov_wt_vc

    # Delamanid disposition.
    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    q <- exp(lq) * wt_cl
    vp <- exp(lvp) * wt_v

    # DM-6705 disposition.
    cl_dm6705 <- exp(lcl_dm6705 + etalcl_dm6705) * wt_cl
    vc_dm6705 <- exp(lvc_dm6705) * wt_v
    q_dm6705 <- exp(lq_dm6705) * wt_cl
    vp_dm6705 <- exp(lvp_dm6705) * wt_v

    # Absorption: four transit compartments sharing one rate constant span
    # the mean transit time; the absorption compartment then empties into
    # central at KA, so the mean absorption time is MTT + 1/KA.
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt) * cov_form_crushed_or_dispersed_mtt^FORM_CRUSHED_OR_DISPERSED
    ktr <- 4 / mtt

    # Bioavailability: dose-level effects relative to 100 mg.
    f_dose <- 1 + (cov_dose_50mg_fdepot - 1) * (DOSE_DELAMANID_MG == 50) +
      (cov_dose_25mg_fdepot - 1) * (DOSE_DELAMANID_MG == 25)
    fdepot <- exp(lfdepot + iov_fdepot) * f_dose

    fm <- exp(lfm + etalfm)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_dm6705 <- cl_dm6705 / vc_dm6705
    k12_dm6705 <- q_dm6705 / vc_dm6705
    k21_dm6705 <- q_dm6705 / vp_dm6705

    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(depot) <- ktr * transit4 - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_dm6705) <- fm * kel * central - kel_dm6705 * central_dm6705 - k12_dm6705 * central_dm6705 + k21_dm6705 * peripheral1_dm6705
    d/dt(peripheral1_dm6705) <- k12_dm6705 * central_dm6705 - k21_dm6705 * peripheral1_dm6705

    f(transit1) <- fdepot

    # The metabolite states hold delamanid-equivalent mass: the poster
    # reports both analytes in nmol/L, so formation is taken as
    # mole-for-mole. Molecular weights from PubChem (not printed in the
    # source): delamanid C25H25F3N4O6 534.5 g/mol (CID 6480466), DM-6705
    # C23H26F3N3O4 465.5 g/mol (CID 44511499).
    mw_ratio_dm6705 <- 465.5 / 534.5

    Cc <- central / vc * 1000
    Cc_dm6705 <- central_dm6705 / vc_dm6705 * 1000 * mw_ratio_dm6705

    Cc ~ prop(propSd)
    Cc_dm6705 ~ prop(propSd_dm6705)
  })
}
