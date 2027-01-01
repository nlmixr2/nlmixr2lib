Swierczek_2017_lisofylline_rat <- function() {
  description <- paste(
    "Preclinical (rat). Joint parent-metabolite PK/PD model for intravenous",
    "(+/-)-lisofylline (LSF) and its interconversion metabolite pentoxifylline",
    "(PTX) in male Wistar rats challenged with lipopolysaccharide",
    "(endotoxemia), using plasma cyclic AMP (cAMP) as the marker of PDE-",
    "inhibitor pharmacological response (Swierczek 2017). PK: one-compartment",
    "disposition of lisofylline (central) with saturable Michaelis-Menten",
    "elimination (Vmax, Km) and first-order conversion to a one-compartment",
    "pentoxifylline metabolite (central_ptx) via km12, with back-conversion",
    "km21 and metabolite elimination kem (Fig. 3b); lisofylline shows",
    "non-linear PK in endotoxemic rats. PD: the additive-interaction indirect-",
    "response model II, where cAMP turnover (zero-order kin, first-order kout,",
    "baseline R0 = kin/kout) has kout inhibited by the product of two",
    "independent Imax (fixed to 1) functions of the lisofylline and",
    "pentoxifylline plasma concentrations with IC50,LSF and IC50,PTX and Hill",
    "coefficients fixed to 1. Parameters are naive-pooled typical values",
    "fitted simultaneously to the 40 and 80 mg/kg dose levels in Phoenix",
    "WinNonlin; the paper reports no IIV or residual-error model."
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
    "lk_ptx_form",
    "lk_lsf_form_ptx"
  )

  units <- list(time = "min", dosing = "mg/kg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what units, in what matrix.
  compartmentData <- list(
    central = list(analyte = "lisofylline", units = "mg/kg", specimen = "plasma", verified = TRUE),
    central_ptx = list(analyte = "pentoxifylline", units = "mg/kg", specimen = "plasma", verified = TRUE),
    camp = list(analyte = "cyclic AMP", units = "pmol/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = "3-4 per dose group",
    n_studies = 1L,
    weight_range = "250-300 g",
    disease_state = paste(
      "Endotoxemia induced by lipopolysaccharide (LPS, E. coli 055:B5)",
      "1 mg/kg i.v. given simultaneously with (+/-)-lisofylline."
    ),
    dose_range = paste(
      "(+/-)-Lisofylline 40 or 80 mg/kg as an intravenous bolus (1 mL/kg) to",
      "the tail vein, co-administered with LPS 1 mg/kg i.v. Plasma sampled at",
      "0, 15, 30, 60, 90 and 120 min post-dose."
    ),
    regions = "Poland (Jagiellonian University, Cracow)",
    notes = paste(
      "Rats fasted overnight, implanted with a jugular-vein catheter 2 days",
      "before the experiment. Both dose levels were fitted simultaneously to",
      "a single set of typical-value parameters (naive pooling); n = 3-4 per",
      "group. cAMP, lisofylline and pentoxifylline measured by validated",
      "HPLC. The analytical method for lisofylline is non-chiral, so the",
      "lisofylline parameters relate to the sum of the R-(-) and S-(+)",
      "enantiomers co-occurring in plasma."
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Lisofylline (parent) disposition. Swierczek 2017 Table 2, LSF column.
    # One-compartment model with Michaelis-Menten elimination (Fig. 3b);
    # both dose levels fitted jointly.
    # -----------------------------------------------------------------------
    lvc <- log(1.22)
    label("Lisofylline central volume of distribution (L/kg)") # Swierczek 2017 Table 2: VLSF = 1.22 L/kg (CV 3.44%)
    lvmax <- log(0.433)
    label("Lisofylline maximal elimination rate, Vmax (mg/min/kg)") # Swierczek 2017 Table 2: Vmax = 0.433 mg/min/kg (CV 56.85%)
    lkm <- log(6.02)
    label("Lisofylline Michaelis constant, Km (mg/L)") # Swierczek 2017 Table 2: Km = 6.02 mg/L (CV 91.82%)
    lk_ptx_form <- log(0.203)
    label("Lisofylline -> pentoxifylline conversion rate constant, km12 (1/min)") # Swierczek 2017 Table 2: km12 = 0.203 1/min (CV 12.74%)

    # -----------------------------------------------------------------------
    # Pentoxifylline (interconversion metabolite) disposition. Table 2, LSF
    # column. Both the metabolite volume (VPTXm) and the formation rate (km12)
    # are identifiable here, so no fm scaling is needed (contrast the sibling
    # pentoxifylline-dosing model).
    # -----------------------------------------------------------------------
    lvc_ptx <- log(2.01)
    label("Pentoxifylline metabolite volume of distribution, VPTXm (L/kg)") # Swierczek 2017 Table 2: VPTXm = 2.01 L/kg (CV 9.48%)
    lkel_ptx <- log(0.116)
    label("Pentoxifylline metabolite elimination rate constant, kem (1/min)") # Swierczek 2017 Table 2: kem = 0.116 1/min (CV 9.75%)
    lk_lsf_form_ptx <- log(0.095)
    label("Pentoxifylline -> lisofylline back-conversion rate constant, km21 (1/min)") # Swierczek 2017 Table 2: km21 = 0.095 1/min (CV 12.87%)

    # -----------------------------------------------------------------------
    # cAMP turnover and PDE-inhibition pharmacodynamics. Swierczek 2017
    # Table 3, interaction indirect-response model II column, and Eqs. 1-4.
    # The PD parameters are a single set fitted simultaneously to both the
    # pentoxifylline and lisofylline experiments; baseline rbase = kin/kout
    # = 19.0 pmol/mL.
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
    label("Lisofylline proportional residual SD; nominal, not reported (fraction)") # Nominal; Swierczek 2017 reports no residual-error model
    propSd_ptx <- 0.1
    label("Pentoxifylline proportional residual SD; nominal, not reported (fraction)") # Nominal; Swierczek 2017 reports no residual-error model
    propSd_cAMP <- 0.1
    label("cAMP proportional residual SD; nominal, not reported (fraction)") # Nominal; Swierczek 2017 reports no residual-error model
  })

  model({
    # Molecular weights (g/mol). Lisofylline 280.29, pentoxifylline 278.31;
    # confirmed by Swierczek 2017 Discussion, which converts IC50,LSF = 3.428
    # mg/L to 12.23 uM and IC50,PTX = 4.478 mg/L to 16.09 uM. The two differ
    # by only ~0.7%, so the first-order interconversion fluxes are not mass-
    # corrected (the authors modelled them in mass units).
    mwLsf <- 280.29
    mwPtx <- 278.31

    # Typical-value structural parameters (no IIV reported).
    vc <- exp(lvc)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    k_ptx_form <- exp(lk_ptx_form)
    vc_ptx <- exp(lvc_ptx)
    kel_ptx <- exp(lkel_ptx)
    k_lsf_form_ptx <- exp(lk_lsf_form_ptx)

    kin <- exp(lkin)
    kout <- exp(lkout)
    ic50_ptx <- exp(lic50_ptx)
    ic50_lsf <- exp(lic50_lsf)

    # Plasma concentrations (mg/L): parent lisofylline and pentoxifylline
    # metabolite.
    Cc <- central / vc
    Cc_ptx <- central_ptx / vc_ptx

    # Additive-interaction inhibition of cAMP loss (Swierczek 2017 Eq. 4).
    # With Imax and the Hill coefficients fixed to 1 each factor reduces to
    # ic50 / (ic50 + C); the product is the net fraction of kout remaining.
    inh_lsf <- imax_lsf * Cc^hill_lsf / (ic50_lsf^hill_lsf + Cc^hill_lsf)
    inh_ptx <- imax_ptx * Cc_ptx^hill_ptx / (ic50_ptx^hill_ptx + Cc_ptx^hill_ptx)
    infx <- (1 - inh_ptx) * (1 - inh_lsf)

    # PK ODEs (amounts in mg/kg). Lisofylline eliminates by Michaelis-Menten
    # (Vmax acting on the concentration Cc gives an amount rate) and converts
    # first-order to the pentoxifylline metabolite (km12), which eliminates
    # (kem) and back-converts (km21).
    d/dt(central) <- -vmax * Cc / (km + Cc) -
      k_ptx_form * central +
      k_lsf_form_ptx * central_ptx
    d/dt(central_ptx) <- k_ptx_form * central -
      kel_ptx * central_ptx -
      k_lsf_form_ptx * central_ptx

    # cAMP indirect-response turnover (Swierczek 2017 Eq. 1); the drug-free
    # steady state is R0 = kin/kout (Eq. 2).
    d/dt(camp) <- kin - kout * infx * camp
    camp(0) <- kin / kout

    cAMP <- camp

    Cc ~ prop(propSd)
    Cc_ptx ~ prop(propSd_ptx)
    cAMP ~ prop(propSd_cAMP)
  })
}
