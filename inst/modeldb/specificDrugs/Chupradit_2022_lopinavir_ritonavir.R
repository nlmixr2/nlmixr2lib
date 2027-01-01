Chupradit_2022_lopinavir_ritonavir <- function() {
  description <- paste(
    "Coupled one-compartment population PK model for oral lopinavir (LPV)",
    "and ritonavir (RTV) in African children living with HIV receiving the",
    "LPV/r 40/10 mg oral pellets twice daily by WHO weight band (LIVING",
    "study, Kenya and Uganda). Each drug has first-order absorption with a",
    "lag time and first-order elimination; apparent CL/F and V/F of both",
    "drugs are allometrically scaled to 13.6 kg (exponents 0.75 and 1",
    "assumed, not printed in the source). LPV CL/F is directly inhibited by",
    "the individual predicted RTV plasma concentration through an Imax",
    "model (Imax fixed to 0.9, IC50 0.049 mg/L). Extracted from the PAGE 30",
    "(2022) conference abstract; residual error was not reported and is",
    "fixed to zero."
  )
  reference <- "Chupradit S, Wamalwa DC, Maleche-Obimbo E, Kekitiinwa AR, Mwanga-Amumpaire J, Bukusi EA, Nyandiko WM, Mbuthia JK, Swanson A, Cressey TR, Punyawudho B, Musiime V. Population Pharmacokinetic analysis of lopinavir in children with HIV in Africa receiving the pediatric lopinavir/ritonavir pellets formulation. PAGE 30 (2022) Abstr 10102 [www.page-meeting.org/?abstract=10102]."
  vignette <- "Chupradit_2022_lopinavir_ritonavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "depot_rtv")

  compartmentData <- list(
    depot = list(analyte = "lopinavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lopinavir", units = "mg", specimen = "plasma", verified = TRUE),
    depot_rtv = list(analyte = "ritonavir", units = "mg", specimen = "administration site", verified = TRUE),
    central_rtv = list(analyte = "ritonavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1) of",
        "both LPV and RTV, reference weight 13.6 kg. The abstract states that",
        "body weight was included a priori with allometric scaling and prints",
        "the typical values 'per 13.6 kg'; the exponents are not printed and",
        "the theory-based values are assumed (see vignette Errata)."
      ),
      source_name = "Bodyweight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Age-based maturation of CL/F was tested and 'did not improve the model fit'; not retained (PAGE 30 abstract Results).",
      source_name = "age"
    ),
    WAZ = list(
      description = "Weight-for-age z-score",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Malnutrition status classified from WAZ (normal > -2, moderate -3 to -2, severe < -3) was tested stepwise and 'did not influence the PK of LPV and RTV'; not retained (PAGE 30 abstract Methods and Results).",
      source_name = "WAZ"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Gender was tested stepwise (PAGE 30 abstract Methods); no gender effect is reported in the final model, so it is treated as not retained.",
      source_name = "Gender"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 514L,
    n_observations = 2998L,
    n_studies = 1L,
    age_range = "0.3-12.4 years (mean 3.28, SD 2.01)",
    weight_range = "4.6-25 kg (mean 12.56, SD 3.97)",
    sex_female_pct = 52,
    race_ethnicity = "African children (Kenya and Uganda); not further detailed in the abstract.",
    disease_state = "Children living with HIV on LPV/r oral pellets plus abacavir/lamivudine (60/30 mg) dispersible tablets. 17% moderately and 9% severely underweight by weight-for-age z-score.",
    dose_range = "LPV/r 40/10 mg pellet capsules twice daily by WHO weight band: 2, 3, 4, 5 and 6 capsules for 3-5.9, 6-9.9, 10-13.9, 14-19.9 and 20-24.9 kg (80/20 to 240/60 mg LPV/RTV per dose).",
    regions = "Kenya and Uganda (LIVING study, NCT02346487).",
    notes = "Sparse PK sampling at month 1 and every 6 months thereafter. Separate LPV and RTV popPK models were developed in NONMEM, then the RTV concentration effect on LPV CL/F was added. Source is the PAGE 30 (2022) conference abstract; the later full paper is Chupradit et al., Clin Pharmacol Ther 2024;115(5):1105-1113."
  )

  ini({
    # Lopinavir. Values from the PAGE 30 abstract Results: 'Population
    # estimates of LPV CL/F (IIV), V/F (IIV), Ka (IIV), lag time were
    # 5.70 L/h/13.6 kg (14.6%), 29.90 L/13.6 kg (31.90%), 0.50 h-1 (88.40%)
    # and 0.46 h'. CL/F here is the typical value before RTV inhibition.
    lcl <- log(5.70); label("LPV apparent clearance CL/F without RTV inhibition at 13.6 kg (L/h)") # PAGE 30 abstract Results: LPV CL/F 5.70 L/h/13.6 kg
    lvc <- log(29.90); label("LPV apparent central volume V/F at 13.6 kg (L)") # PAGE 30 abstract Results: LPV V/F 29.90 L/13.6 kg
    lka <- log(0.50); label("LPV first-order absorption rate constant (1/h)") # PAGE 30 abstract Results: LPV Ka 0.50 h-1
    ltlag <- log(0.46); label("LPV absorption lag time (h)") # PAGE 30 abstract Results: LPV lag time 0.46 h

    # Ritonavir. PAGE 30 abstract Results: 'Population estimates of RTV CL/F
    # (IIV), V/F (IIV), Ka and lag time of RTV were 11.40 L/h/13.6 kg
    # (32.60%), 38.8 L/13.6 kg (74.10), 0.16 h-1 and 0.29 h'.
    lcl_rtv <- log(11.40); label("RTV apparent clearance CL/F at 13.6 kg (L/h)") # PAGE 30 abstract Results: RTV CL/F 11.40 L/h/13.6 kg
    lvc_rtv <- log(38.8); label("RTV apparent central volume V/F at 13.6 kg (L)") # PAGE 30 abstract Results: RTV V/F 38.8 L/13.6 kg
    lka_rtv <- log(0.16); label("RTV first-order absorption rate constant (1/h)") # PAGE 30 abstract Results: RTV Ka 0.16 h-1
    ltlag_rtv <- log(0.29); label("RTV absorption lag time (h)") # PAGE 30 abstract Results: RTV lag time 0.29 h

    # Allometric exponents: not printed in the abstract; theory-based values
    # assumed (abstract: 'Bodyweight influenced LPV and RTV clearance (CL/F)
    # and apparent volume of distribution (V/F) using allometric scaling').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F of LPV and RTV (unitless)") # assumed theory-based value; not printed in the PAGE 30 abstract
    cov_wt_vc <- fixed(1); label("Allometric exponent on V/F of LPV and RTV (unitless)") # assumed theory-based value; not printed in the PAGE 30 abstract

    # RTV inhibition of LPV CL/F: 'The dynamic influence of RTV
    # concentrations on LPV CL/F was modeled using an Emax model as direct
    # inhibition. Emax was fixed to 0.9, while RTV concentration producing
    # half of the maximal inhibition effect (IC50) was estimated to be
    # 0.049 mg/L.'
    limax_cl <- fixed(log(0.9)); label("Maximum fractional inhibition of LPV CL/F by RTV (unitless)") # PAGE 30 abstract Results: Emax fixed to 0.9
    lic50_cl <- log(0.049); label("RTV plasma concentration giving half-maximal inhibition of LPV CL/F (mg/L)") # PAGE 30 abstract Results: IC50 0.049 mg/L

    # IIV printed as %CV; converted to log-normal variance omega^2 =
    # log(CV^2 + 1) (the abstract does not say how CV was derived).
    etalcl ~ 0.02109 # PAGE 30 abstract Results: IIV LPV CL/F 14.6% -> log(0.146^2 + 1)
    etalvc ~ 0.09691 # PAGE 30 abstract Results: IIV LPV V/F 31.90% -> log(0.319^2 + 1)
    etalka ~ 0.57743 # PAGE 30 abstract Results: IIV LPV Ka 88.40% -> log(0.884^2 + 1)
    etalcl_rtv ~ 0.10100 # PAGE 30 abstract Results: IIV RTV CL/F 32.60% -> log(0.326^2 + 1)
    etalvc_rtv ~ 0.43766 # PAGE 30 abstract Results: IIV RTV V/F 74.10 -> log(0.741^2 + 1)

    # Residual error is not reported in the abstract; fixed to zero.
    propSd <- fixed(0); label("LPV proportional residual error (fraction)") # not reported in the PAGE 30 abstract; fixed(0)
    propSd_rtv <- fixed(0); label("RTV proportional residual error (fraction)") # not reported in the PAGE 30 abstract; fixed(0)
  })

  model({
    # Ritonavir, computed first so its concentration can drive LPV CL/F
    cl_rtv <- exp(lcl_rtv + etalcl_rtv) * (WT / 13.6)^cov_wt_cl
    vc_rtv <- exp(lvc_rtv + etalvc_rtv) * (WT / 13.6)^cov_wt_vc
    ka_rtv <- exp(lka_rtv)
    tlag_rtv <- exp(ltlag_rtv)

    # Direct inhibition of LPV CL/F by the individual predicted RTV
    # concentration: CL/F = CLtyp * (1 - Imax * C_RTV / (IC50 + C_RTV))
    crtv <- central_rtv / vc_rtv
    imax_cl <- exp(limax_cl)
    ic50_cl <- exp(lic50_cl)
    inhib <- imax_cl * crtv / (ic50_cl + crtv)

    # Lopinavir
    cl <- exp(lcl + etalcl) * (WT / 13.6)^cov_wt_cl * (1 - inhib)
    vc <- exp(lvc + etalvc) * (WT / 13.6)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl / vc * central
    d/dt(depot_rtv) <- -ka_rtv * depot_rtv
    d/dt(central_rtv) <- ka_rtv * depot_rtv - cl_rtv / vc_rtv * central_rtv

    alag(depot) <- tlag
    alag(depot_rtv) <- tlag_rtv

    Cc <- central / vc
    Cc_rtv <- central_rtv / vc_rtv

    Cc ~ prop(propSd)
    Cc_rtv ~ prop(propSd_rtv)
  })
}
