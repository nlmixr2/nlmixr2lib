Wang_2022_tralokinumab <- function() {
  description <- "Mechanistic two-compartment population PK model of IgG4 Fab-arm exchange for tralokinumab (Wang 2022) in healthy male volunteers after a single 150 mg IV infusion: intact (bivalent) tralokinumab and endogenous IgG4 dissociate into half molecules that re-associate at random into intact tralokinumab, intact endogenous IgG4 or monovalent tralokinumab/IgG4 hybrids, with endogenous IgG4 at steady state before the dose and three assay outputs (intact tralokinumab, total tralokinumab, total IgG4)."
  reference <- "Wang B, Goodman J, Roskos LK. Mechanistic modeling of a human IgG4 monoclonal antibody (tralokinumab) Fab-arm exchange with endogenous IgG4 in healthy volunteers. CPT Pharmacometrics Syst Pharmacol. 2022;11(4):438-446. doi:10.1002/psp4.12738"
  vignette <- "Wang_2022_tralokinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # The half-molecule and hybrid species are specific to the Fab-arm
  # exchange mechanism of this paper and have no canonical compartment.
  paper_specific_compartments <- c(
    "central_half",
    "peripheral1_half",
    "central_half_igg",
    "peripheral1_half_igg",
    "central_hybrid",
    "peripheral1_hybrid"
  )
  # Every state is an amount expressed as intact-IgG4 mass equivalents: the
  # molar amount (nmol) times the 150 kDa molecular weight implied by Wang 2022
  # Results ('21.6 nM or 3.24 ug/ml'). One nmol of half molecule is therefore
  # 0.15 mg-equivalent, so the assay weights of Supplement Eq. 11-12 (1/2 for a
  # half molecule) carry over unchanged.
  compartmentData <- list(
    central = list(analyte = "tralokinumab (intact bivalent)", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tralokinumab (intact bivalent)", units = "mg", specimen = "tissue", verified = TRUE),
    central_half = list(analyte = "tralokinumab half molecule", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1_half = list(analyte = "tralokinumab half molecule", units = "mg", specimen = "tissue", verified = TRUE),
    central_igg = list(
      analyte = "endogenous IgG4 (intact bivalent)",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_igg = list(
      analyte = "endogenous IgG4 (intact bivalent)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_half_igg = list(
      analyte = "endogenous IgG4 half molecule",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_half_igg = list(
      analyte = "endogenous IgG4 half molecule",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_hybrid = list(
      analyte = "monovalent tralokinumab/endogenous IgG4 hybrid",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1_hybrid = list(
      analyte = "monovalent tralokinumab/endogenous IgG4 hybrid",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    age_mean = "30 years",
    weight_mean = "78.7 kg",
    sex_female_pct = 0,
    race_ethnicity = "80% White",
    disease_state = "Healthy volunteers",
    dose_range = "150 mg tralokinumab as a single 30-min IV infusion (the 150 and 300 mg SC arms of the same study were not used in the model)",
    regions = "Not stated",
    baseline_igg4 = "Median endogenous IgG4 304 ug/mL (range 58-1383 ug/mL) in the 9 subjects with a quantifiable baseline; unquantifiable (< 4 ug/mL) in 1 subject",
    notes = "Randomised single-dose open-label study NCT00638989 (30 healthy men, 10 per arm). Only the 10 IV subjects were modelled: 424 quantifiable intact tralokinumab, total tralokinumab and total IgG4 concentrations (Wang 2022 Results 'Subjects and data set')."
  )

  ini({
    lcl <- log(0.151); label("Clearance of intact IgG4: tralokinumab, endogenous IgG4 and hybrid (L/day)") # Table 2 'CL (L/d)' = 0.151
    lvc <- log(2.94); label("Central (serum) volume of distribution (L)") # Table 2 'Vc (L)' = 2.94
    lq <- log(0.559); label("Intercompartmental clearance, shared by every species (L/day)") # Table 2 'Q (L/d)' = 0.559
    lvp <- log(3.18); label("Peripheral volume of distribution, shared by every species (L)") # Table 2 'Vp (L)' = 3.18
    lcl_half_ratio <- log(20.9); label("Ratio of half-molecule clearance to intact IgG4 clearance (unitless)") # Table 2 'CLhf/CL' = 20.9
    lbl_igg <- log(2330); label("Baseline serum endogenous IgG4 as measured by the total IgG4 assay, intact plus half molecules / 2 (nM)") # Table 2 'IgG4baseline (nM)' = 2330
    lkon_half_igg4 <- log(0.260); label("Association rate constant of IgG4 half molecules (1/(nM*day))") # Table 2 'kon (nM-1 d-1)' = 0.260
    kd_half_igg4 <- fixed(3.8); label("Equilibrium dissociation constant of IgG4 half molecules (nM)") # Table 2 'Kd (nM)' = 3.8 fixed (in-vitro FRET, ref 14/15)
    cal_slope_hybrid <- 0.685; label("Signal of the monovalent hybrid relative to intact tralokinumab in the total tralokinumab assay (unitless)") # Table 2 'Scaling factor (hybrid)' = 0.685

    # Table 2 reports IIV as %CV = 100 * sqrt(omega^2), so omega^2 = (CV/100)^2.
    # The Figure 4a 5th-95th percentile band of total IgG4 (about 82-1740
    # ug/mL) back-solves to a log-scale SD of 0.93, which matches
    # sqrt(0.912^2 + 0.155^2) = 0.925 and rules out the log(1 + CV^2) reading
    # (0.79).
    etalcl ~ 0.0225 # Table 2 'etaCL' 15.0 %CV: 0.150^2
    etalvc ~ 0.029241 # Table 2 'etaVc' 17.1 %CV: 0.171^2
    etalvp ~ 0.104976 # Table 2 'etaVp' 32.4 %CV: 0.324^2
    etalbl_igg ~ 0.831744 # Table 2 'etaIgG4baseline' 91.2 %CV: 0.912^2

    # Log-transformed data with an additive residual error (Methods 'Data
    # analysis'); the Table 2 %CV is read as the SD on the log scale.
    expSd <- 0.122; label("Residual error, intact tralokinumab assay; SD on log scale (unitless)") # Table 2 'Intact tralokinumab assay' 12.2 %CV
    expSd_tab <- 0.150; label("Residual error, total tralokinumab assay; SD on log scale (unitless)") # Table 2 'Total tralokinumab assay' 15.0 %CV
    expSd_igg4_total <- 0.155; label("Residual error, total IgG4 assay; SD on log scale (unitless)") # Table 2 'Total IgG4 assay' 15.5 %CV
  })

  model({
    # ug/mL per nM, from the 150 kDa intact-IgG4 molecular weight implied by
    # Results ('21.6 nM or 3.24 ug/ml'); converts mg-equivalent concentrations
    # to the molar scale of k1 and kd.
    mwc <- 150 / 1000

    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    cl_half <- cl * exp(lcl_half_ratio)
    bl_igg <- exp(lbl_igg + etalbl_igg)
    kon_half_igg4 <- exp(lkon_half_igg4)
    k2 <- kon_half_igg4 * kd_half_igg4 # Methods: koff = kon * Kd (0.988 1/day at the typical values)

    kel <- cl / vc
    kel_half <- cl_half / vc
    k12 <- q / vc
    k21 <- q / vp

    # Pre-dose steady state of endogenous IgG4 (Supplement Eq. 13-16):
    # bl_igg = XX0 + X0 / 2 on the molar scale; X0 solves
    # 2 * k1 * X0^2 + (kel_half + k2) * X0 - 2 * k2 * bl_igg = 0.
    half_igg0 <- (-(kel_half + k2) + sqrt((kel_half + k2)^2 + 16 * kon_half_igg4 * k2 * bl_igg)) / (4 * kon_half_igg4)
    igg0 <- bl_igg - half_igg0 / 2
    ksyn <- (kel * igg0 + 0.5 * kel_half * half_igg0) * vc * mwc # Supplement Eq. 15, mg-equivalent/day

    central_igg(0) <- igg0 * vc * mwc
    peripheral1_igg(0) <- igg0 * vp * mwc # Supplement Eq. 16
    central_half_igg(0) <- half_igg0 * vc * mwc
    peripheral1_half_igg(0) <- half_igg0 * vp * mwc

    # Molar central concentrations (nM) of the species that associate.
    half_nm <- central_half / vc / mwc
    half_igg_nm <- central_half_igg / vc / mwc

    # Association fluxes (mg-equivalent/day of dimer formed).
    form_aa <- kon_half_igg4 * half_nm * half_nm * vc * mwc
    form_xx <- kon_half_igg4 * half_igg_nm * half_igg_nm * vc * mwc
    form_ax <- 2 * kon_half_igg4 * half_nm * half_igg_nm * vc * mwc

    # Supplement Eq. 5-6: intact bivalent tralokinumab (AA)
    d/dt(central) <- -kel * central + form_aa - k2 * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Supplement Eq. 7-8: tralokinumab half molecule (A)
    d/dt(central_half) <- -kel_half * central_half - 2 * form_aa + 2 * k2 * central - form_ax + k2 * central_hybrid - k12 * central_half + k21 * peripheral1_half
    d/dt(peripheral1_half) <- k12 * central_half - k21 * peripheral1_half
    # Supplement Eq. 1-2: intact endogenous IgG4 (XX)
    d/dt(central_igg) <- ksyn - kel * central_igg + form_xx - k2 * central_igg - k12 * central_igg + k21 * peripheral1_igg
    d/dt(peripheral1_igg) <- k12 * central_igg - k21 * peripheral1_igg
    # Supplement Eq. 3-4: endogenous IgG4 half molecule (X)
    d/dt(central_half_igg) <- -kel_half * central_half_igg - 2 * form_xx + 2 * k2 * central_igg - form_ax + k2 * central_hybrid - k12 * central_half_igg + k21 * peripheral1_half_igg
    d/dt(peripheral1_half_igg) <- k12 * central_half_igg - k21 * peripheral1_half_igg
    # Supplement Eq. 9-10: monovalent hybrid (AX)
    d/dt(central_hybrid) <- -kel * central_hybrid + form_ax - k2 * central_hybrid - k12 * central_hybrid + k21 * peripheral1_hybrid
    d/dt(peripheral1_hybrid) <- k12 * central_hybrid - k21 * peripheral1_hybrid

    # Intact tralokinumab (double-bridging assay)
    Cc <- central / vc
    # Total tralokinumab (Supplement Eq. 12)
    Cc_tab <- (central + central_half / 2 + cal_slope_hybrid * central_hybrid) / vc
    # Total IgG4 (Supplement Eq. 11)
    igg4_total <- (central + central_igg + central_hybrid + central_half / 2 + central_half_igg / 2) / vc

    Cc ~ lnorm(expSd)
    Cc_tab ~ lnorm(expSd_tab)
    igg4_total ~ lnorm(expSd_igg4_total)
  })
}
