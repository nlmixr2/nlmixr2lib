SteenLouws_2019_il410fp_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment intravenous population PK model for the",
    "sialic-acid-engineered IL4-10 fusion protein (IL4-10 FP) in female Wistar",
    "rats. Clearance is split into a fast, asialoglycoprotein-receptor",
    "(ASGPR)-mediated route that removes a glycoform-dependent fraction of the",
    "dose almost immediately, and a slow linear route (CL 0.734 mL/min,",
    "V 21.9 mL, t1/2 20.7 min) that eliminates the surviving fraction. The dose",
    "fraction escaping the fast route is 0.17 for the poorly sialylated lowSA",
    "glycoform and 0.67 for the highly sialylated highSA glycoform; asialofetuin",
    "pretreatment blocks the ASGPR and abolishes the fast route (Steen-Louws 2019)",
    sep = " "
  )
  reference <- paste(
    "Steen-Louws C, Boross P, Prado J, Meeldijk J, Langenhorst JB, Huitema ADR,",
    "den Hartog MT, Boon L, Lafeber FPJG, Hack CE, Eijkelkamp N,",
    "Popov-Celeketic J. Sialic Acid-Engineered IL4-10 Fusion Protein is",
    "Bioactive and Rapidly Cleared from the Circulation. Pharm Res.",
    "2019;37(2):17. doi:10.1007/s11095-019-2744-y.",
    sep = " "
  )
  vignette <- "SteenLouws_2019_il4_10_fusion_protein"
  # Concentrations (IL-10 ELISA) and the fitted V/CL are reported in mL and
  # mL/min (Fig. 4c); doses are 5 ug IV, so the central amount is carried in ug
  # and central/vc is ug/mL, the unit of the Fig. 4a/4b concentration axis.
  units <- list(time = "min", dosing = "ug", concentration = "ug/mL")

  covariateData <- list(
    FORM_IL410FP_HIGHSA = list(
      description = "Indicator for the highly sialylated IL4-10 FP glycoform (highSA) versus the poorly sialylated glycoform (lowSA)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (low-sialylated glycoform, IL4-10 FP lowSA)",
      notes = paste(
        "Per-subject (per-group) indicator. 1 = IL4-10 FP highSA (clone CHO372,",
        "MAA/ECL lectin ratio 3.8); 0 = IL4-10 FP lowSA (clone CHO38, MAA/ECL",
        "ratio 0.7). Governs the glycoform-specific fraction of the dose that",
        "survives rapid ASGPR-mediated clearance (Fig. 4c 'F-slow': 0.67 highSA,",
        "0.17 lowSA). Both glycoforms share the same slow-route V and CL.",
        sep = " "
      ),
      source_name = "IL4-10 FP highSA"
    ),
    CONMED_ASIALOFETUIN = list(
      description = "Indicator for asialofetuin pretreatment blocking the hepatic ASGPR",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no asialofetuin; ASGPR available)",
      notes = paste(
        "Per-subject (per-group) indicator. 1 = the rat received 30 mg",
        "asialofetuin IV 10 min before IL4-10 FP lowSA to saturate the hepatic",
        "asialoglycoprotein receptor (Methods 'Rat Model'). The paper assumed the",
        "fast-clearance proportion to be zero in pretreated rats, so the surviving",
        "fraction becomes 1 regardless of glycoform. In the study asialofetuin was",
        "given only with lowSA.",
        sep = " "
      ),
      source_name = "+ Asialofetuin"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "IL4-10 fusion protein",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar Crl:WI, female)",
    n_subjects = 6,
    disease_state = "healthy",
    dose_range = "5 ug IL4-10 FP IV (single tail-vein bolus)",
    weight_median = "205 g (SD 15 g)",
    sex_female_pct = 100,
    notes = paste(
      "Clearance of IL4-10 FP from the circulation was studied in female Wistar",
      "Crl:WI rats (Methods 'Rat Model to Evaluate the Pharmacokinetics of",
      "IL4-10 FP'). Each curve is the mean of 6 animals, 3 sampled per",
      "alternating time-point set (5/15/30/120 min or 10/20/60/120 min). The",
      "pharmacokinetics were fit by nonlinear mixed-effects modelling in",
      "NONMEM v7.3; a one-compartment linear-elimination structure was used with",
      "clearance differentiated into a fast (ASGPR-mediated) and a slow route.",
      sep = " "
    )
  )

  ini({
    lvc <- log(21.9)
    label("Central volume of distribution, slow-route pool (mL)")
    # Fig. 4c table: V (IL4-10 FP) = 21.9 mL.
    lcl <- log(0.734)
    label("Slow (non-ASGPR) clearance (mL/min)")
    # Fig. 4c table: CL (IL4-10 FP) = 0.734 mL/min. Gives t1/2 =
    # 0.693 * 21.9 / 0.734 = 20.7 min, matching the Fig. 4c T1/2 row.

    lfcentral <- log(0.17)
    label("Fraction of the IV dose surviving fast ASGPR clearance, lowSA reference (fraction)")
    # Fig. 4c 'F-slow' table: IL4-10 FP lowSA fraction = 0.17 (Results: 95% CI
    # 0.14-0.22). Encoded as a bioavailability into central: of the IV dose,
    # only this fraction reaches the slowly cleared, measurable pool.

    cov_form_il410fp_highsa_fcentral <- log(0.67 / 0.17)
    label("Effect of high sialylation (highSA) on the log surviving fraction (unitless)")
    # Fig. 4c 'F-slow' table: IL4-10 FP highSA fraction = 0.67 (Results: 95% CI
    # 0.5-0.86). On the log scale the highSA glycoform shifts the reference
    # (lowSA) fraction 0.17 to 0.67: log(0.67/0.17) = 1.372, so
    # exp(log(0.17) + 1.372) = 0.67.

    # IIV: the paper states a per-subject random effect was included ('two levels
    # of random effects; per subject (IIV)') but reports no magnitude, so the
    # variances are fixed to zero rather than invented (see vignette Errata).
    etalvc ~ fixed(0)
    etalcl ~ fixed(0)

    # Residual: a per-measurement random effect was in the model but its
    # magnitude is not reported; fixed to zero rather than invented.
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    kel <- cl / vc

    # Fraction of the dose that escapes the fast ASGPR route and enters the
    # slowly cleared central pool. The glycoform sets the baseline fraction
    # (0.17 lowSA -> 0.67 highSA); asialofetuin blocks the ASGPR, so the whole
    # dose survives the fast route (surviving fraction = 1). The asialofetuin
    # override is applied on the linear (fraction) scale because F = 1 is a
    # structural ceiling, not a log-additive shift.
    fsurv_base <- exp(lfcentral + cov_form_il410fp_highsa_fcentral * FORM_IL410FP_HIGHSA)
    fsurv <- fsurv_base + (1 - fsurv_base) * CONMED_ASIALOFETUIN

    d/dt(central) <- -kel * central
    f(central) <- fsurv

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
