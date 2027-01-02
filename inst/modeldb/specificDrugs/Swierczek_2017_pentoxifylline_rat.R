Swierczek_2017_pentoxifylline_rat <- function() {
  description <- paste(
    "Preclinical (rat). Joint parent-metabolite PK/PD model for intravenous",
    "pentoxifylline (PTX) and its interconversion metabolite lisofylline",
    "((+/-)-LSF) in male Wistar rats challenged with lipopolysaccharide",
    "(endotoxemia), using plasma cyclic AMP (cAMP) as the marker of PDE-",
    "inhibitor pharmacological response (Swierczek 2017). PK: one-compartment",
    "linear disposition of PTX (central) with first-order disappearance ke,",
    "feeding a one-compartment apparent lisofylline metabolite (central_lsf)",
    "that eliminates (kem) and back-converts to PTX (km21); the lisofylline",
    "volume is the apparent VLSFm/fm (formation fraction not identifiable, so",
    "fm is taken as 1). PD: the additive-interaction indirect-response model",
    "II, where cAMP turnover (zero-order kin, first-order kout, baseline",
    "R0 = kin/kout) has kout inhibited by the product of two independent Imax",
    "(fixed to 1) functions of the PTX and lisofylline plasma concentrations",
    "with IC50,PTX and IC50,LSF and Hill coefficients fixed to 1. Parameters",
    "are naive-pooled typical values fitted simultaneously to the 40 and",
    "80 mg/kg dose levels in Phoenix WinNonlin; the paper reports no IIV or",
    "residual-error model."
  )
  reference <- paste(
    "Swierczek A, Wyska E, Baranowska-Kortylewicz J.",
    "PK/PD studies on non-selective PDE inhibitors in rats using cAMP as a",
    "marker of pharmacological response.",
    "Naunyn Schmiedebergs Arch Pharmacol. 2017;390(10):1013-1026.",
    "doi:10.1007/s00210-017-1406-z",
    sep = " "
  )
  vignette <- "Swierczek_2017_pde_inhibitors_camp"
  paper_specific_parameters <- c(
    "lk_ptx_form_lsf"
  )

  units <- list(time = "min", dosing = "mg/kg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what units, in what matrix.
  compartmentData <- list(
    central = list(analyte = "pentoxifylline", units = "mg/kg", specimen = "plasma", verified = TRUE),
    central_lsf = list(analyte = "lisofylline", units = "mg/kg", specimen = "plasma", verified = TRUE),
    camp = list(analyte = "cyclic AMP", units = "pmol/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = "3-4 per dose group",
    n_studies = 1L,
    weight_range = "250-300 g",
    disease_state = paste(
      "Endotoxemia induced by lipopolysaccharide (LPS, E. coli 055:B5)",
      "1 mg/kg i.v. given simultaneously with pentoxifylline."
    ),
    dose_range = paste(
      "Pentoxifylline 40 or 80 mg/kg as an intravenous bolus (1 mL/kg) to the",
      "tail vein, co-administered with LPS 1 mg/kg i.v. Plasma sampled at 0,",
      "15, 30, 60, 75 and 90 min post-dose."
    ),
    regions = "Poland (Jagiellonian University, Cracow)",
    notes = paste(
      "Rats fasted overnight, implanted with a jugular-vein catheter 2 days",
      "before the experiment. Both dose levels were fitted simultaneously to",
      "a single set of typical-value parameters (naive pooling); n = 3-4 per",
      "group. cAMP, pentoxifylline and lisofylline measured by validated",
      "HPLC. The analytical method for lisofylline is non-chiral, so the",
      "lisofylline parameters relate to the sum of the R-(-) and S-(+)",
      "enantiomers co-occurring in plasma."
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Pentoxifylline (parent) disposition. Swierczek 2017 Table 2, PTX column.
    # One-compartment linear model (Fig. 3a); both dose levels fitted jointly.
    # -----------------------------------------------------------------------
    lvc <- log(1.07)
    label("Pentoxifylline central volume of distribution (L/kg)") # Swierczek 2017 Table 2: VPTX = 1.07 L/kg (CV 1.24%)
    lkel <- log(0.056)
    label("Pentoxifylline first-order disappearance rate constant, ke (1/min)") # Swierczek 2017 Table 2: ke = 0.056 1/min (CV 3.04%)

    # -----------------------------------------------------------------------
    # Lisofylline (interconversion metabolite) disposition. Table 2, PTX
    # column. The reported volume is the apparent VLSFm/fm; fm is not
    # identifiable separately, so it is taken as 1 (see vignette Errata) and
    # the metabolite is tracked in apparent amount with this apparent volume.
    # -----------------------------------------------------------------------
    lvc_lsf <- log(1.77)
    label("Lisofylline metabolite apparent volume of distribution, VLSFm/fm (L/kg)") # Swierczek 2017 Table 2: VLSFm/fm = 1.77 L/kg (CV 15.23%)
    lkel_lsf <- log(0.157)
    label("Lisofylline metabolite elimination rate constant, kem (1/min)") # Swierczek 2017 Table 2: kem = 0.157 1/min (CV 15.34%)
    lk_ptx_form_lsf <- log(0.015)
    label("Lisofylline -> pentoxifylline back-conversion rate constant, km21 (1/min)") # Swierczek 2017 Table 2: km21 = 0.015 1/min (CV 9.89%)

    # -----------------------------------------------------------------------
    # cAMP turnover and PDE-inhibition pharmacodynamics. Swierczek 2017
    # Table 3, interaction indirect-response model II column, and Eqs. 1-4.
    # kin was not estimated but computed as R0 * kout (R0 = pre-dose mean
    # cAMP); baseline rbase = kin/kout = 19.0 pmol/mL.
    # -----------------------------------------------------------------------
    lkin <- log(6.650)
    label("cAMP zero-order production rate, kin (pmol/mL/min)") # Swierczek 2017 Table 3 (interaction model): kin = 6.650 pmol/mL/min (computed as R0*kout, not estimated)
    lkout <- log(0.350)
    label("cAMP first-order loss rate constant, kout (1/min)") # Swierczek 2017 Table 3 (interaction model): kout = 0.350 1/min (CV 10.54%)
    lic50_ptx <- log(4.478)
    label("Pentoxifylline concentration at half-maximal PDE inhibition, IC50,PTX (mg/L)") # Swierczek 2017 Table 3 (interaction model): IC50,PTX = 4.478 mg/L (CV 22.24%)
    lic50_lsf <- log(3.428)
    label("Lisofylline concentration at half-maximal PDE inhibition, IC50,LSF (mg/L)") # Swierczek 2017 Table 3 (interaction model): IC50,LSF = 3.428 mg/L (CV 19.07%)
    imax_ptx <- fixed(1)
    label("Maximum fractional pentoxifylline inhibition of kout, Imax,PTX (fraction)") # Swierczek 2017 Eq. 4 and Methods: Imax fixed to 1 during fitting
    imax_lsf <- fixed(1)
    label("Maximum fractional lisofylline inhibition of kout, Imax,LSF (fraction)") # Swierczek 2017 Eq. 4 and Methods: Imax fixed to 1 during fitting
    hill_ptx <- fixed(1)
    label("Hill coefficient of the pentoxifylline inhibition, gamma_PTX (unitless)") # Swierczek 2017 Eq. 4 and Methods: gamma fixed to 1 during fitting
    hill_lsf <- fixed(1)
    label("Hill coefficient of the lisofylline inhibition, gamma_LSF (unitless)") # Swierczek 2017 Eq. 4 and Methods: gamma fixed to 1 during fitting

    # -----------------------------------------------------------------------
    # Residual error. Swierczek 2017 reports no residual-error model (the PK
    # and PD were naive-pooled typical-value fits of mean profiles in Phoenix
    # WinNonlin); the CV% in Tables 2-3 are estimate precisions, not residual
    # SDs. Nominal 10% proportional SDs are assigned per output as simulation
    # plumbing only -- see vignette Errata. Use zeroRe() to reproduce the
    # deterministic typical-value fit.
    # -----------------------------------------------------------------------
    propSd <- 0.1
    label("Pentoxifylline proportional residual SD; nominal, not reported (fraction)") # Nominal; Swierczek 2017 reports no residual-error model
    propSd_lsf <- 0.1
    label("Lisofylline proportional residual SD; nominal, not reported (fraction)") # Nominal; Swierczek 2017 reports no residual-error model
    propSd_cAMP <- 0.1
    label("cAMP proportional residual SD; nominal, not reported (fraction)") # Nominal; Swierczek 2017 reports no residual-error model
  })

  model({
    # Molecular weights (g/mol). Pentoxifylline 278.31, lisofylline 280.29;
    # confirmed by Swierczek 2017 Discussion, which converts IC50,PTX = 4.478
    # mg/L to 16.09 uM and IC50,LSF = 3.428 mg/L to 12.23 uM. The two differ
    # by only ~0.7%, so the first-order interconversion fluxes are not mass-
    # corrected (the authors modelled them in mass units).
    mwPtx <- 278.31
    mwLsf <- 280.29

    # Typical-value structural parameters (no IIV reported).
    vc <- exp(lvc)
    kel <- exp(lkel)
    vc_lsf <- exp(lvc_lsf)
    kel_lsf <- exp(lkel_lsf)
    k_ptx_form_lsf <- exp(lk_ptx_form_lsf)

    kin <- exp(lkin)
    kout <- exp(lkout)
    ic50_ptx <- exp(lic50_ptx)
    ic50_lsf <- exp(lic50_lsf)

    # Plasma concentrations (mg/L): parent pentoxifylline and apparent
    # lisofylline metabolite.
    Cc <- central / vc
    Cc_lsf <- central_lsf / vc_lsf

    # Additive-interaction inhibition of cAMP loss (Swierczek 2017 Eq. 4).
    # With Imax and the Hill coefficients fixed to 1 each factor reduces to
    # ic50 / (ic50 + C); the product is the net fraction of kout remaining.
    inh_ptx <- imax_ptx * Cc^hill_ptx / (ic50_ptx^hill_ptx + Cc^hill_ptx)
    inh_lsf <- imax_lsf * Cc_lsf^hill_lsf / (ic50_lsf^hill_lsf + Cc_lsf^hill_lsf)
    infx <- (1 - inh_ptx) * (1 - inh_lsf)

    # PK ODEs (amounts in mg/kg). fm taken as 1: the entire parent loss ke
    # feeds the apparent lisofylline pool, whose concentration is read with
    # the apparent volume VLSFm/fm. The small km21 back-conversion
    # (0.015/min) returns lisofylline to the pentoxifylline compartment.
    d/dt(central) <- -kel * central + k_ptx_form_lsf * central_lsf
    d/dt(central_lsf) <- kel * central -
      kel_lsf * central_lsf -
      k_ptx_form_lsf * central_lsf

    # cAMP indirect-response turnover (Swierczek 2017 Eq. 1); the drug-free
    # steady state is R0 = kin/kout (Eq. 2).
    d/dt(camp) <- kin - kout * infx * camp
    camp(0) <- kin / kout

    cAMP <- camp

    Cc ~ prop(propSd)
    Cc_lsf ~ prop(propSd_lsf)
    cAMP ~ prop(propSd_cAMP)
  })
}
