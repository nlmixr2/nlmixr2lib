Yamashita_2013_cyp3a4_induction <- function() {
  description <- paste(
    "In vitro (pooled human hepatocytes, 24 sources). CYP3A4 enzyme-induction",
    "DYNAMICS by rifampicin, written as an indirect-response (turnover) model",
    "so that the TIME COURSE of induction - not just its steady-state plateau -",
    "is captured. CYP3A4 activity, normalised to its pre-dose baseline",
    "(CYP' = CYP/CYP0, starting at 1), follows",
    "d/dt(CYP') = kdeg * (1 + Emax*RIF/(EC50+RIF) - CYP') (Eq. 13), driven by",
    "the rifampicin concentration RIF supplied as the covariate CP_RIF_UM.",
    "The enzyme degradation rate constant kdeg could not be estimated by",
    "curve-fitting (the maximally induced state is not reached in the data), so",
    "it is fixed from the literature; this file carries the value corrected for",
    "better in vitro/in vivo extrapolation (kdeg = 0.03 /h, Refs. 51-52), which",
    "gave the better clinical DDI prediction (Q^2 = 0.570) than the Simcyp",
    "default (kdeg = 0.0072 /h). Inter-donor variability is on Emax.",
    "This is the dynamic companion to the static three-parameter Emax model of",
    "the same enzyme and inducer already packaged as",
    "Almond_2016_rifampicin_invitro.R (fold = 1 + Emax*C/(EC50+C)); the Yamashita",
    "static fit (Eq. 14) is that same form and is not re-packaged here. The",
    "paper's richer transcription/translation model (Eqs. 6-8, PXR + mRNA +",
    "enzyme) is NOT packaged because its mRNA degradation rate constant",
    "krna,deg is unreported; see the vignette Errata. The inducer PBPK that",
    "supplies RIF in vivo is the companion file Yamashita_2013_rifampicin_pbpk.R.",
    sep = " "
  )

  reference <- paste(
    "Yamashita F, Sasa Y, Yoshida S, Hisaka A, Asai Y, Kitano H, Hashida M,",
    "Suzuki H. Modeling of rifampicin-induced CYP3A4 activation dynamics for",
    "the prediction of clinical drug-drug interactions from in vitro data.",
    "PLoS One. 2013;8(9):e70330. doi:10.1371/journal.pone.0070330.",
    "PMID: 24086247. PMCID: PMC3782498.",
    "Indirect-response induction model: Eq. 11 (dCYP/dt = ksyn*(1 + Emax*RIF/",
    "(EC50+RIF)) - kdeg*CYP), steady-state normalisation Eqs. 12 and the",
    "normalised Eq. 13 (Materials and Methods, 'Conventional modeling of the",
    "induction dynamics of CYP3A4 activity'). Estimated EC50 = 0.269 uM and",
    "Emax = 16.7 with omega^2(Emax) = 0.702 for the kdeg = 0.03 /h case, and",
    "EC50 = 0.283 uM, Emax = 37.1, omega^2(Emax) = 0.726 for the Simcyp-default",
    "kdeg = 0.0072 /h case: Results, 'Modeling of CYP induction dynamics'.",
    "Fixed kdeg values from Refs. 51-52 (corrected 0.03 /h) and the Simcyp",
    "simulator default (0.0072 /h).",
    sep = " "
  )

  vignette <- "Yamashita_2013_rifampicin_cyp3a4_ddi"

  units <- list(
    time = "h",
    dosing = "(none; turnover model driven by an external rifampicin concentration covariate)",
    concentration = "(the state and output enzyme_3a4 is CYP3A4 catalytic activity as a fold of the pre-induction baseline, dimensionless; the driving covariate CP_RIF_UM is the rifampicin concentration in uM)"
  )

  paper_specific_compartments <- c("enzyme_3a4")

  compartmentData <- list(
    enzyme_3a4 = list(
      analyte = paste(
        "Catalytically active CYP3A4, expressed as a fold of the pre-induction",
        "baseline activity (CYP0); equals 1 before induction and rises toward",
        "1 + Emax at a saturating rifampicin concentration."
      ),
      units = "fold of baseline (dimensionless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_RIF_UM = list(
      description = paste(
        "Rifampicin concentration driving CYP3A4 induction, supplied as a",
        "covariate (the quantity the source calls RIF). In vitro this is the",
        "nominal medium concentration; in the paper's IVIVE it is the unbound",
        "liver concentration computed from the companion rifampicin PBPK model",
        "(Eqs. 15-17, exposed there as cuh). Reused canonical, same rationale",
        "and units (uM) as in Almond_2016_rifampicin_invitro.R."
      ),
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Set to 0 for the baseline (no-rifampicin) condition, at which the",
        "induction term is 0 and the enzyme state holds at 1 for all time.",
        "Units: uM. 1 uM rifampicin = 0.823 mg/L (MW 823 g/mol)."
      ),
      source_name = "RIF (rifampicin concentration)"
    )
  )

  population <- list(
    species = "in vitro (pooled primary human hepatocytes, 24 different sources)",
    n_subjects = NA_integer_,
    n_studies = 24L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Not applicable -- primary human hepatocytes in culture.",
    dose_range = NA_character_,
    notes = paste(
      "The pooled data set comprised 43 CYP3A4 activity points and 40 mRNA",
      "points from 24 literature sources (Results). This indirect-response",
      "model was fitted to the CYP3A4 ACTIVITY time course only (the mRNA layer",
      "belongs to the transcription/translation model, which is not packaged).",
      "Estimation used the ADVAN9 routine of NONMEM 7.2 with an extended least",
      "squares objective that placed inter-donor variability on Emax.",
      "kdeg (CYP3A4 enzyme degradation) could not be estimated because the",
      "activity profile never reaches the fully induced plateau; it was fixed.",
      "The value carried is 0.03 /h (corrected for in vitro/in vivo",
      "extrapolation, Refs. 51-52), corresponding to a CYP3A4 turnover half-",
      "life of about 23 h, within the reported 10-140 h range. The Simcyp",
      "default kdeg = 0.0072 /h is an alternative fit (see Errata).",
      "omega^2(Emax) = 0.702 is inter-donor variability on the maximum fold",
      "induction, read as a log-normal variance on Emax."
    )
  )

  ini({
    # =====================================================================
    # Indirect-response CYP3A4 induction (Eq. 13), kdeg = 0.03 /h case.
    # Results, 'Modeling of CYP induction dynamics':
    #   EC50 = 0.269 uM, Emax = 16.7, omega^2(Emax) = 0.702.
    # =====================================================================
    lemax <- log(16.7)
    label("Log maximal fractional increase in CYP3A4 activity over baseline, Emax (unitless)") # Results: 'the EC50 and Emax values were estimated to be 0.269 uM and 16.7' (kdeg = 0.03 /h case)

    lec50 <- log(0.269)
    label("Log rifampicin concentration producing half-maximal CYP3A4 induction, EC50 (uM)") # Results: 'the EC50 and Emax values were estimated to be 0.269 uM and 16.7' (kdeg = 0.03 /h case)

    # kdeg is FIXED (not estimable from the activity profile alone). Value
    # corrected for in vitro/in vivo extrapolation (Refs. 51-52). The Simcyp
    # default 0.0072 /h is an alternative (EC50 = 0.283 uM, Emax = 37.1); see
    # the vignette Errata.
    lkdeg <- fixed(log(0.03))
    label("Log CYP3A4 enzyme degradation (turnover) rate constant kdeg (1/h)") # Results and Discussion: kdeg 'corrected for more accurate in vitro-in vivo extrapolation (0.03 h-1) [51],[52]'

    # Inter-donor variability on Emax (extended least squares). Reported as a
    # variance; read as a log-normal variance on Emax.
    etalemax ~ 0.702 # Results: 'a omega_Emax^2 of 0.702' (kdeg = 0.03 /h case)

    # =====================================================================
    # Residual error was not reported for this fit. Per the standing policy
    # on unreported residual error it is fixed at zero so the model returns
    # the deterministic induction curve per simulated donor. Flagged in the
    # vignette Errata.
    # =====================================================================
    addSd <- fixed(0)
    label("Additive residual SD of fold CYP3A4 activity; ZERO because the source reports no residual-error model (fraction)")
  })

  model({
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    kdeg <- exp(lkdeg)

    # Indirect-response (turnover) induction of CYP3A4 activity, normalised to
    # the pre-induction baseline (Eq. 13):
    #   d/dt(CYP') = kdeg * (1 + Emax*RIF/(EC50+RIF) - CYP'),  CYP'(0) = 1.
    # At RIF = 0 the state holds at 1; at a saturating RIF it relaxes toward
    # the plateau 1 + Emax with rate constant kdeg.
    enzyme_3a4(0) <- 1
    d/dt(enzyme_3a4) <-
      kdeg * (1 + emax * CP_RIF_UM / (ec50 + CP_RIF_UM) - enzyme_3a4)

    enzyme_3a4 ~ add(addSd)
  })
}
