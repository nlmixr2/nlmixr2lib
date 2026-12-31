Othman_2014_levodopa <- function() {
  description <- "Two-compartment population PK model for levodopa in advanced Parkinson's disease given as levodopa-carbidopa intestinal gel (LCIG) jejunal infusion or as oral immediate-release levodopa-carbidopa, with one transit compartment for absorption, a treatment-arm-specific transit rate constant, bioavailability of LCIG relative to oral levodopa-carbidopa, allometric body-weight scaling of Vc/F and treatment-arm-specific combined residual error (Othman 2014)"
  reference <- paste(
    "Othman AA, Dutta S.",
    "Population pharmacokinetics of levodopa in subjects with advanced Parkinson's disease:",
    "levodopa-carbidopa intestinal gel infusion vs. oral tablets.",
    "Br J Clin Pharmacol. 2014;78(1):94-105.",
    "doi:10.1111/bcp.12324"
  )
  vignette <- "Othman_2014_levodopa"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "depot_oral")

  compartmentData <- list(
    depot = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
    depot_oral = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "levodopa", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levodopa", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "levodopa", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of Vc/F only, reference weight 70 kg and fixed exponent 1 (Othman 2014 Table 2 'Vc/F (l) 58.5 * WT(kg)/70'; Supplementary Table S1 Model 13). Weight on CL/F, Q/F and Vp/F was tested and not retained.",
      source_name = "WT"
    ),
    ROUTE_ORAL = list(
      description = "Treatment-arm indicator: 1 = subject on oral immediate-release levodopa-carbidopa (the LC-oral arm of the phase 3 double-dummy study), 0 = subject on levodopa-carbidopa intestinal gel (LCIG) jejunal infusion (the phase 1 study and the LCIG arm of the phase 3 study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (LCIG jejunal infusion)",
      notes = "Per-subject (treatment-arm) indicator. Selects the transit rate constant (Othman 2014 Table 2 'Ktr LCIG 9.2 / LC-oral 2.4'; Supplementary Table S1 Model 9 'different KTR for LC-oral arm of Study 2') and the residual-error magnitudes (Table 2; Model 19). It is constant within a subject, so night-time and rescue oral tablets taken by an LCIG-arm subject use the LCIG transit rate constant, as in the source parameterisation. The bioavailability difference is carried by the dose compartment instead (LCIG doses into `depot`, every oral levodopa-carbidopa dose into `depot_oral`).",
      source_name = "(treatment arm: LC-oral vs LCIG)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a power covariate on CL/F normalised to 60 years; dOFV -7.65 (P = 0.0057) narrowly missed the P < 0.005 inclusion criterion and was not retained (Othman 2014 Results; Supplementary Table S1 Model 17)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested as a ratio effect on CL/F; not significant (P > 0.01) and not retained (Othman 2014 Results; Supplementary Table S1 Model 16)."
    ),
    CONMED_ENTACAPONE = list(
      description = "Concomitant entacapone on the pharmacokinetic sampling day (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no entacapone)",
      notes = "Tested as a ratio effect on CL/F in 12 of 68 subjects; not significant (P > 0.01) and not retained (Othman 2014 Results; Supplementary Table S1 Model 18)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 2L,
    age_range = "39-83 years",
    age_mean = "64.4 years (SD 8.7)",
    weight_range = "44.7-148 kg",
    weight_mean = "73.3 kg (SD 18.1)",
    sex_female_pct = 38.2,
    race_ethnicity = c(White = 95.5, Asian = 2.9, Other = 1.4),
    disease_state = "Advanced, levodopa-responsive Parkinson's disease with motor fluctuations",
    dose_range = "LCIG: 16 h jejunal infusion as a morning dose (80-230 mg levodopa at 40 mL/h), a continuous maintenance infusion (54-122 mg/h) and extra doses, mean (SD) total 1580 (403) mg on the phase 1 PK day; LC-oral: over-encapsulated immediate-release levodopa-carbidopa 100/25 mg, mean (SD) 1351 (618) mg/day; night-time oral levodopa-carbidopa tablets in both arms",
    regions = "Multicentre (not itemised in the paper)",
    notes = "45 LCIG subjects (18 from the open-label phase 1 PK study, 27 from the LCIG arm of the 12-week double-blind double-dummy phase 3 study) and 23 LC-oral subjects (LC-oral arm of the same phase 3 study); 1182 levodopa concentrations. Demographics from Othman 2014 Table 1. External evaluation used 1037 sparse concentrations from 311 LCIG subjects of a 12-month open-label phase 3 study, which did not contribute to the estimates."
  )

  ini({
    lktr_intrajejunal <- log(9.2); label("Transit rate constant, LCIG (intrajejunal gel) arm (1/h)") # Table 2 'Ktr (h-1) LCIG 9.2 (19)'
    lktr_oral <- log(2.4); label("Transit rate constant, LC-oral arm (1/h)") # Table 2 'Ktr (h-1) LC-oral 2.4 (30)'
    lcl <- log(24.8); label("Apparent clearance CL/F (L/h)") # Table 2 'CL/F (l h-1) 24.8 (5)'
    lvc <- log(58.5); label("Apparent central volume Vc/F at 70 kg (L)") # Table 2 'Vc/F (l) 58.5 (11) * WT(kg)/70'
    lq <- log(6.8); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 'Q/F (l h-1) 6.8 (22)'
    lvp <- log(72.9); label("Apparent peripheral volume Vp/F (L)") # Table 2 'Vp/F (l) 72.9 (49)'
    lfdepot <- log(0.97); label("Bioavailability of LCIG relative to oral levodopa-carbidopa (unitless)") # Table 2 'Frel LCIG 0.97 (1)'; 'LC-oral 1 Fixed' is the reference (depot_oral, f = 1)
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc/F (unitless)") # Table 2 'WT(kg)/70' on Vc/F; Results 'allometric model with a fixed exponent of 1'

    # Table 2 footnote: ISV = omega * 100, so omega^2 = (ISV/100)^2;
    # cov(CL, Ktr) = -0.47 * 0.32 * 0.88 = -0.132352
    etalcl + etalktr ~ c(0.1024, -0.132352, 0.7744) # Table 2 'ISV CL (%) 32', 'ISV Ktr (%) 88', 'Correlation Ktr,CL (%) -47'; one Ktr eta shared by both arms
    etalvc ~ 0.3721 # Table 2 'ISV Vc (%) 61'

    propSd_Cc_intrajejunal <- 0.15; label("Proportional residual SD, LCIG arm (fraction)") # Table 2 'Proportional error (%) LCIG 15 (15)'
    propSd_Cc_oral <- 0.29; label("Proportional residual SD, LC-oral arm (fraction)") # Table 2 'Proportional error (%) LC-oral 29 (14)'
    addSd_Cc_intrajejunal <- 0.30; label("Additive residual SD, LCIG arm (ug/mL)") # Table 2 'Additive error SD (ug ml-1) LCIG 0.30 (20)'
    addSd_Cc_oral <- 0.59; label("Additive residual SD, LC-oral arm (ug/mL)") # Table 2 'Additive error SD (ug ml-1) LC-oral 0.59 (15)'
  })

  model({
    ktr <- exp(lktr_oral * ROUTE_ORAL + lktr_intrajejunal * (1 - ROUTE_ORAL) + etalktr)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # LCIG doses (morning, continuous, extra and tube-flush) enter depot; oral
    # levodopa-carbidopa doses enter depot_oral. Both drain at the subject's ktr
    # into the single transit compartment, which is exact because the chain is
    # linear and ktr is constant within a subject.
    d/dt(depot) <- -ktr * depot
    d/dt(depot_oral) <- -ktr * depot_oral
    d/dt(transit1) <- ktr * depot + ktr * depot_oral - ktr * transit1
    d/dt(central) <- ktr * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    Cc <- central / vc

    propSd <- propSd_Cc_oral * ROUTE_ORAL + propSd_Cc_intrajejunal * (1 - ROUTE_ORAL)
    addSd <- addSd_Cc_oral * ROUTE_ORAL + addSd_Cc_intrajejunal * (1 - ROUTE_ORAL)
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
