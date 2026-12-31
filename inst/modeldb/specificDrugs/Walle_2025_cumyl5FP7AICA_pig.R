Walle_2025_cumyl5FP7AICA_pig <- function() {
  description <- "Preclinical (pig). Population toxicokinetic parent-metabolite model for the synthetic cannabinoid cumyl-5F-P7AICA and its N-pentanoic acid (NPA) metabolite after intravenous bolus or ultrasonic-nebulizer pulmonary administration to pigs: a three-compartment parent disposition with linear clearance, a two-compartment NPA disposition (NPA central volume fixed to the parent central volume), metabolite formation as a fraction of total parent clearance delayed through one (intravenous) or two (pulmonary) transit compartments, a lung absorption compartment emptied at the end of the inhalation, and body-weight allometric scaling (exponent 0.75 on every clearance and volume) that upscales the pig fit to humans (Walle 2025)"
  reference <- "Walle N, Dings C, Zaher O, Doerr AA, Peters B, Laschke MW, Lehr T, Menger MD, Schmidt PH, Meyer MR, Schaefer N. Does a carboxamide moiety alter the toxicokinetics of synthetic cannabinoids? A study after pulmonary and intravenous administration of cumyl-5F-P7AICA to pigs. Arch Toxicol. 2025;99(2):683-696. doi:10.1007/s00204-024-03906-z"
  vignette <- "Walle_2025_cumyl5FP7AICA"
  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Allometric size descriptor. Walle 2025 Methods 'Population TK modeling' and the SI 'Parameter calculation' scale every clearance and volume by WT^0.75 without a reference-weight normalisation (e.g. CLi = CL * WGT^0.75), so each structural parameter is reported per kg^0.75; the same relation upscales the pig fit to a 70 kg human. Pig body weights ranged 44-64 kg; the human predictions used 70 kg.",
      source_name = "WGT / BW"
    ),
    ROUTE_IV = list(
      description = "Administration route indicator: 1 = intravenous bolus, 0 = pulmonary (ultrasonic-nebulizer) administration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pulmonary / inhalation); the source's own indicator AP = 1 for i.v. and 0 for inhalation maps directly to ROUTE_IV. The nebulized route is the comparator, as in Duflot_2022_morphine.R.",
      notes = "Per-subject route. It selects the dose compartment (intravenous doses enter `central`, pulmonary doses enter the lung absorption `depot`), the number of metabolite-formation transit compartments (one for i.v. via `transit1`, two for pulmonary via `transit2`; Walle 2025 Results 'PopTK model'), and the fraction metabolised (24% i.v. vs 12% pulmonary) through the pulmonary fractional-change term cov_neb_fm applied to (1 - ROUTE_IV). Walle 2025 SI 'Parameter calculation' defines AP as 1 for i.v. and 0 for inhalation.",
      source_name = "AP"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cumyl-5F-P7AICA", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cumyl-5F-P7AICA", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cumyl-5F-P7AICA", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "cumyl-5F-P7AICA", units = "ug", specimen = "tissue", verified = TRUE),
    transit1 = list(
      analyte = "cumyl-5F-P7AICA",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "cumyl-5F-P7AICA",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_npa = list(analyte = "N-pentanoic acid metabolite", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1_npa = list(
      analyte = "N-pentanoic acid metabolite",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Intravenous doses enter `central`; pulmonary doses enter the lung
  # absorption `depot`. Declare both so the registry records the two targets.
  dosing <- c("depot", "central")

  population <- list(
    species = "pig (Swabian Hall strain, domestic male)",
    n_subjects = 16L,
    n_studies = 1L,
    weight_range = "44-64 kg (i.v. 51 +/- 4.9 kg, inhalation 52 +/- 6.3 kg)",
    sex_female_pct = 0,
    disease_state = "Healthy anaesthetised pigs in a controlled toxicokinetic study",
    dose_range = "Single 200 ug/kg body-weight dose of cumyl-5F-P7AICA: intravenous bolus over 30 s (n = 6) or pulmonary ultrasonic-nebulizer administration (n = 10)",
    regions = "Germany (Saarland University, Homburg)",
    notes = "Walle 2025 Methods 'Animals' / 'Study design'. Serum cumyl-5F-P7AICA and its NPA metabolite quantified by LC-quadrupole-TOF-MS over 360 min (83 parent and 83 NPA i.v. measurements; 180 parent and 156 NPA inhalation measurements). The population TK model was fit to serum concentrations; whole-blood profiles are reported but not modelled. The final pig model was upscaled to a 70 kg human by the WT^0.75 allometric relation."
  )

  ini({
    # Structural parameters. Time in minutes, amounts in ug, volumes in L,
    # clearances in L/min; concentration ug/L = ng/mL. Values from Walle 2025
    # Table 2 'Model parameter estimates'. Clearances and volumes are reported
    # per kg^0.75 and applied as parameter * WT^0.75 (SI 'Parameter
    # calculation'), so WT must be present in the data.
    lka <- log(0.051)
    label("First-order absorption rate from the lung compartment Ka (1/min)") # Table 2 row 'Ka' = 0.051 (RSE 19%)
    lfdepot <- log(0.48)
    label("Bioavailable fraction after inhalation F (fraction)") # Table 2 row 'F' = 0.48 (RSE 16%); applied to the pulmonary dose into depot
    lcl <- log(0.092)
    label("Clearance from the central compartment CL (L/min/kg^0.75)") # Table 2 row 'CL' = 0.092 (RSE 6.9%)
    lvc <- log(1.5)
    label("Central volume of distribution V (L/kg^0.75)") # Table 2 row 'V' = 1.5 (RSE 16%)
    lvp <- log(4.4)
    label("First peripheral volume VP1 (L/kg^0.75)") # Table 2 row 'VP1' = 4.4 (RSE 5.8%)
    lq <- log(0.030)
    label("Intercompartmental clearance to peripheral1 Q1 (L/min/kg^0.75)") # Table 2 row 'Q1' = 0.030 (RSE 16%)
    lvp2 <- log(3.3)
    label("Second peripheral volume VP2 (L/kg^0.75)") # Table 2 row 'VP2' = 3.3 (RSE 4.5%)
    lq2 <- log(0.21)
    label("Intercompartmental clearance to peripheral2 Q2 (L/min/kg^0.75)") # Table 2 row 'Q2' = 0.21 (RSE 18%)

    # Metabolite (NPA). The NPA central volume VM is fixed to the parent
    # central volume V (Walle 2025 Results 'PopTK model'), so no separate
    # NPA central-volume parameter appears.
    fm <- 0.24
    label("Fraction of total parent clearance metabolised to NPA, intravenous reference fMET (fraction)") # Table 2 row 'fMET' = 0.24 (RSE 24%)
    cov_neb_fm <- -0.48
    label("Pulmonary (nebulized) fractional change of fMET fAPP (unitless)") # Table 2 row 'fAPP' = -0.48 (RSE 22%); applied to (1 - ROUTE_IV): fMET_pulmonary = fMET * (1 + fAPP) = 0.12
    lktr <- log(0.15)
    label("Transit rate between cumyl-5F-P7AICA and NPA ktr (1/min)") # Table 2 row 'ktr' = 0.15 (RSE 20%)
    lcl_npa <- log(0.18)
    label("NPA clearance from its central compartment CLM (L/min/kg^0.75)") # Table 2 row 'CLM' = 0.18 (RSE 19%)
    lvp_npa <- log(8.2)
    label("NPA peripheral volume VPM (L/kg^0.75)") # Table 2 row 'VPM' = 8.2 (RSE 27%)
    lq_npa <- log(0.024)
    label("NPA intercompartmental clearance QM (L/min/kg^0.75)") # Table 2 row 'QM' = 0.024 (RSE 45%)

    # Body-weight allometric exponents, fixed at 0.75 on every clearance and
    # volume (Walle 2025 Methods 'Population TK modeling': 'an exponent of
    # 0.75 to facilitate allometric scaling to human subjects').
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on CL (unitless)")
    cov_wt_vc <- fixed(0.75)
    label("Allometric exponent on V (unitless)")
    cov_wt_vp <- fixed(0.75)
    label("Allometric exponent on VP1 (unitless)")
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent on Q1 (unitless)")
    cov_wt_vp2 <- fixed(0.75)
    label("Allometric exponent on VP2 (unitless)")
    cov_wt_q2 <- fixed(0.75)
    label("Allometric exponent on Q2 (unitless)")
    cov_wt_cl_npa <- fixed(0.75)
    label("Allometric exponent on CLM (unitless)")
    cov_wt_q_npa <- fixed(0.75)
    label("Allometric exponent on QM (unitless)")
    cov_wt_vp_npa <- fixed(0.75)
    label("Allometric exponent on VPM (unitless)")

    # Between-subject variability. The table reports %CV, converted to the
    # log-normal variance as omega^2 = log(CV^2 + 1).
    etalfdepot ~ 0.3435 # Table 2 row 'IIV F' = 64 %CV; log(0.64^2 + 1)
    etalcl ~ 0.0560 # Table 2 row 'IIV CL' = 24 %CV; log(0.24^2 + 1)
    etalvc ~ 0.3075 # Table 2 row 'IIV V' = 60 %CV; log(0.60^2 + 1)
    etalq ~ 0.2152 # Table 2 row 'IIV Q1' = 49 %CV; log(0.49^2 + 1)
    etalq2 ~ 0.3893 # Table 2 row 'IIV V2' = 69 %CV (labelled 'V2' in the table but the Results prose lists Q2 as the IIV parameter); log(0.69^2 + 1)
    etafm ~ 0.1697 # Table 2 row 'IIV fMET' = 43 %CV; log(0.43^2 + 1)
    etalktr ~ 0.3617 # Table 2 row 'IIV ktr' = 66 %CV; log(0.66^2 + 1)
    etalq_npa ~ 0.9508 # Table 2 row 'IIV QM' = 126 %CV; log(1.26^2 + 1)

    # Residual error. Combined proportional plus a fixed small additive term.
    propSd <- 0.09
    label("Proportional residual error, cumyl-5F-P7AICA (fraction)") # Table 2 parent row 'PRE' = 9.0% (RSE 9.2%)
    addSd <- fixed(0.010)
    label("Additive residual error, cumyl-5F-P7AICA (ng/mL)") # Table 2 parent row 'ARE (fixed)' = 0.010
    propSd_npa <- 0.18
    label("Proportional residual error, NPA (fraction)") # Table 2 metabolite row 'PRE' = 18% (RSE 12%)
    addSd_npa <- fixed(0.010)
    label("Additive residual error, NPA (ng/mL)") # Table 2 metabolite row 'ARE (fixed)' = 0.010
  })

  model({
    # Pulmonary (nebulized) indicator, the source's AP complement.
    neb <- 1 - ROUTE_IV

    # Individual parameters with WT^0.75 allometric scaling (no reference-weight
    # normalisation, matching the SI 'Parameter calculation').
    ka <- exp(lka)
    fdepot <- exp(lfdepot + etalfdepot)
    cl <- exp(lcl + etalcl) * WT^cov_wt_cl
    vc <- exp(lvc + etalvc) * WT^cov_wt_vc
    vp <- exp(lvp) * WT^cov_wt_vp
    q <- exp(lq + etalq) * WT^cov_wt_q
    vp2 <- exp(lvp2) * WT^cov_wt_vp2
    q2 <- exp(lq2 + etalq2) * WT^cov_wt_q2
    cl_npa <- exp(lcl_npa) * WT^cov_wt_cl_npa
    vp_npa <- exp(lvp_npa) * WT^cov_wt_vp_npa
    q_npa <- exp(lq_npa + etalq_npa) * WT^cov_wt_q_npa
    ktr <- exp(lktr + etalktr)

    # Fraction metabolised: the intravenous reference fm, reduced by the
    # pulmonary fractional change for inhalation (fMET 24% i.v. vs 12%
    # pulmonary). See Assumptions and deviations in the vignette: the SI's
    # DADT(7) prints the change on the i.v. indicator AP, which contradicts
    # the table label, the reported 24 vs 12% split and the metabolite:parent
    # exposure ratio; all three agree the change applies to the pulmonary route.
    fmet <- fm * exp(etafm) * (1 + cov_neb_fm * neb)

    # Molecular-weight ratio converting parent mass eliminated to NPA mass
    # formed (SI 'Parameter calculation': F_WGT = 379.5 / 367.5).
    fwgt <- 379.5 / 367.5

    # Lung absorption compartment. The pulmonary dose enters here (f(depot));
    # the intravenous dose enters `central` directly. The unabsorbed lung
    # content is removed at the end of the inhalation by a compartment-reset
    # record in the event table (see the vignette), reproducing the authors'
    # "absorption compartment emptied after the inhalation duration".
    d/dt(depot) <- -ka * depot

    # Parent three-compartment disposition (SI DADT(2), DADT(4), DADT(5); the
    # printed DADT(2) absorption term 'ka*A(2)' is a transcription typo for
    # 'ka*A(1)' - the lung compartment feeds central).
    d/dt(central) <- ka * depot - cl / vc * central -
      q / vc * central + q / vp * peripheral1 -
      q2 / vc * central + q2 / vp2 * peripheral2
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2

    # Metabolite-formation transit chain (SI DADT(7), DADT(8)). Formation is a
    # fraction of total parent clearance, mass-corrected by fwgt. One transit
    # (transit1) feeds NPA after i.v. dosing; two (transit1 -> transit2) after
    # pulmonary dosing. The unused branch (transit2 for i.v.) is a dead sink
    # that does not reach the observed NPA compartment.
    d/dt(transit1) <- cl / vc * central * fmet * fwgt - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2

    # NPA two-compartment disposition (SI DADT(3), DADT(6)). The NPA central
    # volume equals the parent central volume vc (VM = V).
    d/dt(central_npa) <- ktr * (transit1 * ROUTE_IV + transit2 * neb) -
      cl_npa / vc * central_npa -
      q_npa / vc * central_npa + q_npa / vp_npa * peripheral1_npa
    d/dt(peripheral1_npa) <- q_npa / vc * central_npa - q_npa / vp_npa * peripheral1_npa

    # Pulmonary bioavailability applies to the lung dose only; intravenous
    # doses into `central` carry an implicit F = 1.
    f(depot) <- fdepot

    # Concentrations (ng/mL = ug/L). NPA uses the shared central volume vc.
    Cc <- central / vc
    Cc_npa <- central_npa / vc

    Cc ~ prop(propSd) + add(addSd)
    Cc_npa ~ prop(propSd_npa) + add(addSd_npa)
  })
}
