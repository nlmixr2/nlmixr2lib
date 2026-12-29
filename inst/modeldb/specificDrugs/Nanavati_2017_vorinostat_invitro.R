Nanavati_2017_vorinostat_invitro <- function() {
  description <- "In vitro (U266 human multiple myeloma cell line). QSP cell-signalling model of vorinostat (pan-HDAC inhibitor) effects on U266 myeloma cells (Nanavati 2017 Eqs 1-14): the vorinostat medium concentration stimulates p21 through a Hill function with a three-compartment transit chain and negative feedback (Eqs 1-3), stimulates phosphorylated NF-kB through one transit compartment (Eqs 4-5), inhibits Bcl-xL production directly while NF-kB stimulates it and cleaved PARP accelerates its loss (Eq 6), inhibits mutant-p53 production through a four-compartment transit chain (Eqs 7-9), and stimulates cleaved PARP, whose production is also scaled by the wild-type / mutant p53 ratio (Eqs 12-13); cleaved PARP in turn drives wild-type p53 production (Eqs 10-11). Cell proliferation (viability, normalised to t = 0) grows exponentially with a growth rate divided by p21 and dies at a rate stimulated by cleaved PARP and by Bcl-xL loss (Eq 14). Every protein state and the cell state are normalised to 1 at t = 0. The measured total p53 is the mean of the mutant and wild-type pools, as in the authors' ADAPT5 code. The drug enters as the time-varying covariate CONC_VORINOSTAT_UM; the paper drove the 2 and 5 uM experiments with bi-exponential degradation profiles of vorinostat in the culture medium (Supplementary Table S1), which the user supplies as that covariate. Deterministic (naive pooled fit; the residual-error estimates are not reported)."
  reference <- "Nanavati C, Ruszaj D, Mager DE. Cell Signaling Model Connects Vorinostat Pharmacokinetics and Tumor Growth Response in Multiple Myeloma Xenografts. CPT Pharmacometrics Syst Pharmacol. 2017;6(11):756-764. doi:10.1002/psp4.12246"
  vignette <- "Nanavati_2017_vorinostat"

  paper_specific_parameters <- c("gamma_clparp", "gamma_mp53", "gamma_p21_transit")

  units <- list(
    time = "h",
    dosing = "none (no doses; the vorinostat medium concentration enters as the covariate CONC_VORINOSTAT_UM)",
    concentration = "uM (CONC_VORINOSTAT_UM); protein expression and cell proliferation are dimensionless ratios to their t = 0 values"
  )

  # The protein states are the paper's own Figure 1 compartments (transit
  # chains for p21, pNF-kB, mutant p53, wild-type p53 and cleaved PARP);
  # none is a reusable canonical compartment.
  paper_specific_compartments <- c(
    "p21_tr1",
    "p21_tr2",
    "p21",
    "pnfkb_tr",
    "pnfkb",
    "bclxl",
    "clparp_tr",
    "clparp",
    "mp53_tr1",
    "mp53_tr2",
    "mp53_tr3",
    "mp53",
    "wtp53_tr",
    "wtp53"
  )

  compartmentData <- list(
    p21_tr1 = list(
      analyte = "p21 transit 1 (receives the vorinostat Hill stimulation and p21 feedback)",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    p21_tr2 = list(analyte = "p21 transit 2", units = "ratio to t = 0", specimen = "not applicable", verified = TRUE),
    p21 = list(
      analyte = "p21 (cyclin-dependent kinase inhibitor 1A) protein expression",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    pnfkb_tr = list(
      analyte = "phosphorylated NF-kB transit",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    pnfkb = list(
      analyte = "phosphorylated NF-kB (p65) relative to total NF-kB",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    bclxl = list(
      analyte = "Bcl-xL protein expression",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    clparp_tr = list(
      analyte = "cleaved PARP transit",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    clparp = list(
      analyte = "cleaved PARP relative to total PARP",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    mp53_tr1 = list(
      analyte = "mutant p53 transit 1 (receives the vorinostat inhibition)",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    mp53_tr2 = list(
      analyte = "mutant p53 transit 2",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    mp53_tr3 = list(
      analyte = "mutant p53 transit 3",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    mp53 = list(
      analyte = "mutant p53 population (latent)",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    wtp53_tr = list(
      analyte = "wild-type p53 transit (driven by cleaved PARP)",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    wtp53 = list(
      analyte = "wild-type p53 population (latent)",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    ),
    viability = list(
      analyte = "U266 cell proliferation (WST-1)",
      units = "ratio to t = 0",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_VORINOSTAT_UM = list(
      description = "Vorinostat concentration in the U266 culture medium (time-varying)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "The forcing function CV of Eqs 1, 4, 6, 7 and 12. 0 for untreated control wells. Vorinostat degrades in RPMI 1640 + 15% FBS at 37 C, so the paper drove the nominal 2 and 5 uM experiments with bi-exponential profiles fitted to measured medium concentrations (Supplementary Table S1), as hard-coded in the authors' ADAPT5 code (Supplement 3): 5 uM nominal, CV = 3.38 * exp(-0.001285 * t) + 1 * exp(-0.6313 * t); 2 uM nominal, CV = 0.9073 * exp(-0.2196 * t) + 0.8344 * exp(-0.001237 * t) (t in h). Supply the profile on a fine time grid (the 5 uM fast phase has a 1.1 h half-life) and solve with covsInterpolation = 'linear'.",
      source_name = "CV"
    )
  )

  population <- list(
    species = "in vitro (U266 human multiple myeloma cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Multiple myeloma (U266 cells, ATCC; heterozygous for p53, carrying mutant and wild-type alleles).",
    dose_range = "Protein dynamics: vorinostat 2 and 5 uM nominal, sampled over 48 h (immunoblotting, n = 3). Cell proliferation: vorinostat 1, 2 and 5 uM nominal over 96 h (WST-1 assay); the 1 uM arm was a model qualification set (Supplementary Figure S3), not used in the fit.",
    cell_line = "U266 (ATCC).",
    culture = "RPMI 1640 with 15% fetal bovine serum and 1% penicillin/streptomycin, 37 C. Immunoblotting: 5 x 10^6 cells per 10 mL in 10 cm2 dishes. Proliferation: 10,000 cells per well in 96-well plates.",
    notes = "Naive pooled maximum-likelihood fit in ADAPT5 with a combined additive + proportional variance model VAR = (sigma1 + sigma2 * Y)^2 shared across all outputs; the sigma estimates are not reported. Protein expression normalised to vehicle control at time 0; phosphorylated and cleaved proteins normalised to their total protein."
  )

  ini({
    # Transit / turnover rate constants (Table 1). Each rate constant is used
    # for both production and loss of its pool, so every state starts at 1.
    lktr_p21 <- log(0.121); label("p21 transit rate constant ktr_p21 (1/h)") # Table 1 'ktr_p21' 0.121 h-1 (CV 0.53%); ADAPT5 code kout_p21
    lktr_pnfkb <- log(0.171); label("pNF-kB transit rate constant ktr_pNFkB (1/h)") # Table 1 'ktr_pNF-kB' 0.171 h-1 (CV 8.77%); ADAPT5 code kout_pp65
    lkout_bclxl <- log(0.186); label("Bcl-xL removal rate constant kout_BclxL (1/h)") # Table 1 'kout_BclxL' 0.186 h-1 (CV 159.6%); ADAPT5 code kout_bclxl
    lktr_clparp <- log(0.131); label("Cleaved PARP transit rate constant ktr_cl.PARP (1/h)") # Table 1 'ktr_cl.PARP' 0.131 h-1 (CV 11.9%); ADAPT5 code kout_clparp
    lktr_mp53 <- log(0.497); label("Mutant p53 transit rate constant ktr_mp53 (1/h)") # Table 1 'ktr_mp53' 0.497 h-1 (CV 6.14%); ADAPT5 code kout_p53
    lktr_wtp53 <- log(0.032); label("Wild-type p53 transit rate constant ktr_wtp53 (1/h)") # Table 1 'ktr_wtp53' 0.032 h-1 (CV 1.42%); ADAPT5 code ktr

    # Vorinostat effects (Table 1)
    lemax_p21 <- log(4840); label("Maximum stimulation of p21 production Smax_p21 (unitless)") # Table 1 'Smax_p21' 4840 (CV 4.75%); ADAPT5 code stm_p21
    lec50_p21 <- log(6.57); label("Vorinostat concentration giving half-maximal p21 stimulation SC50_p21 (uM)") # Table 1 'SC50_p21' 6.57 uM (CV 1.21%); ADAPT5 code ic_p21
    lslope_pnfkb <- log(0.629); label("Linear vorinostat stimulation coefficient of pNF-kB production S_pNFkB (1/uM)") # Table 1 'SpNF-kB' 0.629 uM-1 (CV 0.744%); ADAPT5 code stm_pp65
    lkinhib_bclxl <- log(0.109); label("Linear vorinostat inhibition coefficient of Bcl-xL production I_BclxL (1/uM)") # Table 1 'IBclxL' 0.109 uM-1 (CV 97.3%); ADAPT5 code inh_bclxl
    lslope_clparp <- log(45.7); label("Linear vorinostat stimulation coefficient of cleaved PARP production S_cl.PARP (1/uM)") # Table 1 'Scl.PARP' 45.7 uM-1 (CV 33.9%); ADAPT5 code stm_clparp
    lkinhib_mp53 <- log(0.202); label("Linear vorinostat inhibition coefficient of mutant p53 production I_mp53 (1/uM)") # Table 1 'Imp53' 0.202 uM-1 (CV 5.22%); ADAPT5 code stm_p53

    # Power coefficients (Table 1)
    gamma_p21_transit <- 0.609; label("Power coefficient on the p21 transit signal gamma_p21 (unitless)") # Table 1 'gamma p21' 0.609 (CV 1.06%); ADAPT5 code gamma
    gamma_clparp <- 0.241; label("Power coefficient on the cleaved PARP transit signal gamma_cl.PARP (unitless)") # Table 1 'gamma cl.PARP' 0.241 (CV 6.44%); ADAPT5 code gparp
    gamma_mp53 <- fixed(5.00); label("Power coefficient on the mutant p53 transit signal gamma_mp53 (unitless)") # Table 1 'gamma mp53' 5.00, CV 'N/A' (not estimated); ADAPT5 code gamma_p53

    # Cell proliferation (Table 1, Eq 14)
    lkgrow <- log(0.020); label("U266 cell growth rate constant kg (1/h)") # Table 1 'kg' 0.020 h-1 (CV 74.5%)
    lkdeath <- log(0.0036); label("U266 cell death rate constant kd (1/h)") # Table 1 'kd' 0.0036 h-1 (CV 33.0%)
  })

  model({
    ktr_p21 <- exp(lktr_p21)
    ktr_pnfkb <- exp(lktr_pnfkb)
    kout_bclxl <- exp(lkout_bclxl)
    ktr_clparp <- exp(lktr_clparp)
    ktr_mp53 <- exp(lktr_mp53)
    ktr_wtp53 <- exp(lktr_wtp53)
    emax_p21 <- exp(lemax_p21)
    ec50_p21 <- exp(lec50_p21)
    slope_pnfkb <- exp(lslope_pnfkb)
    kinhib_bclxl <- exp(lkinhib_bclxl)
    slope_clparp <- exp(lslope_clparp)
    kinhib_mp53 <- exp(lkinhib_mp53)
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)

    cv <- CONC_VORINOSTAT_UM

    # Eqs 1-3: p21, Hill stimulation by vorinostat with negative feedback of
    # the last compartment on production; power coefficient on the transit
    # signal entering p21.
    d/dt(p21_tr1) <- ktr_p21 * (1 + emax_p21 * cv / (ec50_p21 + cv)) / p21 - ktr_p21 * p21_tr1
    d/dt(p21_tr2) <- ktr_p21 * p21_tr1 - ktr_p21 * p21_tr2
    d/dt(p21) <- ktr_p21 * p21_tr2^gamma_p21_transit - ktr_p21 * p21

    # Eqs 4-5: phosphorylated NF-kB, linear stimulation by vorinostat
    d/dt(pnfkb_tr) <- ktr_pnfkb * (1 + slope_pnfkb * cv) - ktr_pnfkb * pnfkb_tr
    d/dt(pnfkb) <- ktr_pnfkb * pnfkb_tr - ktr_pnfkb * pnfkb

    # Eq 6: Bcl-xL production stimulated by pNF-kB and inhibited by
    # vorinostat; loss stimulated by cleaved PARP
    d/dt(bclxl) <- kout_bclxl * pnfkb * (1 - kinhib_bclxl * cv) - kout_bclxl * clparp * bclxl

    # Eqs 7-9: mutant p53, linear inhibition of production by vorinostat,
    # four compartments with a power coefficient on the last transfer
    d/dt(mp53_tr1) <- ktr_mp53 * (1 - kinhib_mp53 * cv) - ktr_mp53 * mp53_tr1
    d/dt(mp53_tr2) <- ktr_mp53 * mp53_tr1 - ktr_mp53 * mp53_tr2
    d/dt(mp53_tr3) <- ktr_mp53 * mp53_tr2 - ktr_mp53 * mp53_tr3
    d/dt(mp53) <- ktr_mp53 * mp53_tr3^gamma_mp53 - ktr_mp53 * mp53

    # Eqs 10-11: wild-type p53 production driven by cleaved PARP
    d/dt(wtp53_tr) <- ktr_wtp53 * clparp - ktr_wtp53 * wtp53_tr
    d/dt(wtp53) <- ktr_wtp53 * wtp53_tr - ktr_wtp53 * wtp53

    # Eqs 12-13: cleaved PARP, linear stimulation by vorinostat scaled by the
    # wild-type / mutant p53 ratio (last compartment of each chain, per the
    # ADAPT5 code X(15)/X(13))
    d/dt(clparp_tr) <- ktr_clparp * (1 + slope_clparp * cv) * (wtp53 / mp53) - ktr_clparp * clparp_tr
    d/dt(clparp) <- ktr_clparp * clparp_tr^gamma_clparp - ktr_clparp * clparp

    # Eq 14: cell proliferation; p21 divides the growth rate, cleaved PARP
    # and Bcl-xL loss (2 - Bcl-xL, between 1 and 2) stimulate death
    d/dt(viability) <- kgrow * viability / p21 - kdeath * viability * clparp * (2 - bclxl)

    p21_tr1(0) <- 1
    p21_tr2(0) <- 1
    p21(0) <- 1
    pnfkb_tr(0) <- 1
    pnfkb(0) <- 1
    bclxl(0) <- 1
    mp53_tr1(0) <- 1
    mp53_tr2(0) <- 1
    mp53_tr3(0) <- 1
    mp53(0) <- 1
    wtp53_tr(0) <- 1
    wtp53(0) <- 1
    clparp_tr(0) <- 1
    clparp(0) <- 1
    viability(0) <- 1

    # Measured total p53: mean of the two normalised populations, so that it
    # is 1 at baseline (ADAPT5 code OUTPUT, Y = (X(13) + X(15)) / 2)
    p53 <- (mp53 + wtp53) / 2
  })
}
