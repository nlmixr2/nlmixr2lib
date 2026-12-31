igg_kim_2006 <- function() {
  description <- "Immunoglobulin G (IgG) model for nonlinear metabolism in healthy subjects"
  reference <- "Kim J, Hayton WL, Robinson JM, Anderson CL. Kinetics of FcRn-mediated recycling of IgG and albumin in human: pathophysiology and therapeutic implications using a simplified mechanism-based model. Clin Immunol. 2007 Feb;122(2):146-55. doi: 10.1016/j.clim.2006.09.001. Epub 2006 Oct 13. PMID: 17046328; PMCID: PMC2791364."
  vignette <- "igg_kim_2006"
  # Page numbers in the comments below are those of the NIH author manuscript
  # (PMC2791364), where Table 1 is on p. 18 and Eqs 1-3 are on pp. 3-4.
  units <- list(
    time = "day",
    dosing = "mg/mL",
    concentration = "mg/mL"
  )
  # The paper gives no doses; the model holds IgG at its steady state. The
  # state `igg` is a plasma CONCENTRATION (mg/mL), so an exogenous IgG bolus
  # (e.g., IVIG) is entered as the concentration increment it produces in the
  # vascular compartment: amt = dose (mg/kg) / V1 (42 mL/kg).
  dosing <- "igg"

  covariateData <- list()

  # What each ODE state holds, in what units, in what biological matrix.
  # Checked against Kim 2007 Fig. 1B and Eqs 1-3 (pp. 3-4): the single state is
  # the IgG concentration in the vascular compartment, which the paper equates
  # with plasma. It is held as a concentration, not an amount.
  compartmentData <- list(
    igg = list(analyte = "Immunoglobulin G", units = "mg/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "not reported (adult literature data)",
    disease_state = "Normal (healthy) humans; Km was fitted to the IgG catabolic rate versus serum IgG concentration relationship of patients with a wide range of IgG concentrations (hypo- to hypergammaglobulinaemia), redrawn from Waldmann and Strober 1969",
    dose_range = "(no doses; endogenous IgG at steady state)",
    notes = "No new subjects were studied. Jmax (0.98 umol/d/kg) and kint (0.18 1/d) were taken from Waldmann and Strober 1969 (ref 2), V1 (42.0 mL/kg) from Wani et al. 2006 (ref 16), and Km was fitted by nonlinear least squares to the kcat vs Css data of Fig. 2 (Kim 2007 Methods, p. 4). Body-weight normalised parameters (per kg); Fig. 3 converts them to a 70 kg human. The paper also reports albumin and myotonic dystrophy (DM) parameter sets in Table 1; only the normal-IgG set is encoded here."
  )

  ini({
    # Kim 2007 Table 1 (p. 18), 'Normal IgG' column. Jmax and kint are
    # literature values (asterisked in Table 1); Km is the paper's fit.
    lvmax_fcrn_recycling <- log(147); label("Maximal rate of FcRn-mediated recycling (Jmax); i.e., in vivo recycling capacity (mg/day/kg)") # Table 1 'Jmax' row, 147 mg/d/kg (0.98 umol/d/kg); Methods p. 4
    lkm <- log(21); label("Plasma concentration at which a half Jmax reached (Km); The Michaelis constant (mg/mL)") # Table 1 'Km' row, 21.0 mg/mL (140 umol/L); Results p. 5
    kdeg_igg_intrinsic <- 0.18; label("Fractional intrinsic catabolic rate (1/day)") # Table 1 'kint' row, 0.180 1/d; Methods p. 4
    lvc <- log(42); label("Vascular compartment volume (mL/kg)") # Table 1 'V1' row, 42.0 mL/kg; Methods p. 4
    rbase_igg <- 12.1; label("Steady-state plasma concentration (mg/mL)") # Table 1 'Css' row, 12.1 mg/mL (80.7 umol/L); Results p. 5
  })
  model({
    vmax_fcrn_recycling <- exp(lvmax_fcrn_recycling)
    km <- exp(lkm)
    vc <- exp(lvc)
    # Equation 2
    krmr_0 <- vmax_fcrn_recycling/(vc*(km + rbase_igg))
    jrmr <- krmr_0 * vc * rbase_igg
    # Equation 3
    kcat_0 <- kdeg_igg_intrinsic - krmr_0
    # Equation 1
    jcat_0 <- kcat_0 * vc * rbase_igg
    jpro_0 <- jcat_0

    krmr <- vmax_fcrn_recycling/(vc*(km + igg))
    kcat <- kdeg_igg_intrinsic - krmr
    d/dt(igg) <- jpro_0/vc - kcat*igg
    igg(0) <- rbase_igg
  })
}
