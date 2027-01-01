ParraGuillen_2021_V937_invivo <- function() {
  description <- paste(
    "Preclinical (immunodeficient mouse xenograft). QSP. Semi-physiological",
    "viral-kinetic, viral-dynamic and tumour-growth model of the oncolytic",
    "Coxsackievirus A21 strain V937 (CAVATAK) in SK-Mel-28 melanoma xenografts,",
    "describing both intratumoral and intravenous administration. Four ODE states:",
    "viral load in serum (VLS) and in tumour vasculature (VLVAS) exchange through",
    "a minimum physiological model (tumour blood flow QTUM, serum volume VS,",
    "fractional tumour vascular volume FVAS, tumour retention factor RF), serum",
    "virus is cleared first-order (KVIR, t1/2 ~ 4.3 min), vascular virus infects",
    "uninfected tumour cells (uTC) at second-order rate beta (fixed from the in",
    "vitro model), infected cells (iTC) are lysed at rate delta releasing alpha",
    "virions each (alpha fixed from the in vitro model), and tumour size is uTC +",
    "iTC converted at 1e6 cells/mm3. Serum/tumour viral load and tumour size are",
    "fitted; baseline tumour size and infected-cell death rate carry exponential",
    "between-animal variability (each mean profile treated as one animal). Defaults",
    "reproduce the primary lesion; override kgrow_net_tumour/tc0 for the secondary lesion",
    "(kgrow_net_tumour 0.129 1/day, tc0 148 mm3). alpha and beta are fixed from",
    "modellib('ParraGuillen_2021_V937_invitro').",
    sep = " "
  )
  reference <- paste(
    "Parra-Guillen ZP, Freshwater T, Cao Y, Mayawala K, Zalba S, Garrido MJ,",
    "de Alwis D, Troconiz IF. Mechanistic Modeling of a Novel Oncolytic Virus,",
    "V937, to Describe Viral Kinetic and Dynamic Processes Following Intratumoral",
    "and Intravenous Administration. Front Pharmacol. 2021;12:705443.",
    "doi:10.3389/fphar.2021.705443.",
    "In vitro viral infectivity (beta) and replication (alpha) fixed from",
    "modellib('ParraGuillen_2021_V937_invitro').",
    sep = " "
  )
  vignette <- "ParraGuillen_2021_V937"

  paper_specific_parameters <- c("f_vascular_tumor", "ratio", "rnavol", "moi50")

  units <- list(
    time = "day",
    dosing = "TCID50",
    concentration = "TCID50/mL"
  )
  # i.v. doses enter VLS; i.t. doses enter VLVAS (set cmt accordingly).
  dosing <- c("VLS", "VLVAS")

  covariateData <- list()

  compartmentData <- list(
    VLS = list(
      analyte = "V937 virus in serum",
      units = "TCID50",
      specimen = "serum",
      verified = TRUE
    ),
    VLVAS = list(
      analyte = "V937 virus in tumour vasculature",
      units = "TCID50",
      specimen = "tumor",
      verified = TRUE
    ),
    uTC = list(
      analyte = "Uninfected tumour cells",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    iTC = list(
      analyte = "V937-infected tumour cells",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (SCID and NOD-SCID, SK-Mel-28 human melanoma xenograft)",
    disease_state = "subcutaneous / intradermal SK-Mel-28 melanoma xenograft",
    dose_range = paste(
      "single V937 dose 10 to 1e7 TCID50 intratumorally or intravenously",
      "(retro-orbital); PBS controls",
      sep = " "
    ),
    notes = paste(
      "Integrated in-house viral-kinetic data (SCID mice, i.v. 1e4 and 1e7",
      "TCID50) and digitised tumour-growth data from Shafren et al. 2004 and Au",
      "et al. 2005. Viral kinetics fitted by naive pooling; tumour-growth mean",
      "profiles fitted with a population approach. Baseline tumour volume",
      "50-600 mm3; tumour volume converted to cell counts at 1e6 cells/mm3.",
      sep = " "
    )
  )

  # Mechanistic viral-kinetic / viral-dynamic states, not canonical compartments.
  paper_specific_compartments <- c("VLS", "VLVAS", "uTC", "iTC")

  ini({
    n_burst <- fixed(208)
    label("Infectious virions released per infected cell over its life span (TCID50/cells)") # Table 2 (alpha = 208); fixed from the in vitro model
    kinfect <- fixed(0.489e-8 * 24)
    label("Second-order viral infectivity rate constant (1/(TCID50*day))") # Table 2 (beta = 0.489e-8 1/TCID50/h); fixed from the in vitro model and converted h->day (x24)
    kdeath_infected <- 0.17
    label("First-order death (lysis) rate of infected cells in vivo (1/day)") # Table 2 (delta invivo = 0.17 1/day, RSE 16.1%)
    kgrow_net_tumour <- 0.0601
    label("Net tumour-cell growth rate constant, primary lesion (1/day)") # Table 2 (lambda1 = 0.0601 1/day, RSE 6.8%; secondary lesion lambda2 = 0.129)
    kel_virus <- 232
    label("First-order viral degradation (elimination) rate from serum (1/day)") # Table 2 (KVIR = 232 1/day, RSE 14%; t1/2 ~ 4.3 min)
    q_tumor <- fixed(144)
    label("Blood flow to the tumour (mL/day)") # Table 2 (QTUM = 144 mL/day); literature value Baxter 1995
    v_serum <- fixed(0.974)
    label("Serum volume (mL)") # Table 2 (VS = 0.974 mL); literature value Baxter 1995 / Mitruka 1981
    f_vascular_tumor <- fixed(0.07)
    label("Fraction of baseline tumour volume that is vascular (fraction)") # Table 2 (FVAS = 0.07); literature value Baxter 1995
    kp_tumor <- 623
    label("Tumour retention factor (viral affinity for the tumour) (unitless)") # Table 2 (RF = 623, RSE 12.4%)
    ratio <- 170
    label("Number of viral RNA copies per TCID50 (copies/TCID50)") # Table 2 (RATIO = 170, RSE 4.5%)
    rnavol <- 1580
    label("Scaling factor converting tumour virus to copies/ug RNA (not stated)") # Table 2 (RNAVOL = 1580, RSE 50.1%); see vignette Errata on normalization
    rbase_tumor_size <- 256
    label("Baseline tumour size, primary lesion (mm^3)") # Table 2 (Tc_01 = 256 mm3, RSE 19.1%; secondary lesion Tc_02 = 148)
    moi50 <- fixed(1e-6)
    label("Multiplicity of infection giving half-maximal infectivity (unitless)") # Methods: MOI50 fixed to 1e-6 after sensitivity analysis
    etakdeath_infected ~ 0.261
    label("IIV on infected-cell death rate") # Table 2 (delta invivo variability 54.6% CV, RSE 21.6%); omega2 = log(1 + 0.546^2)
    etarbase_tumor_size ~ 0.330
    label("IIV on baseline tumour size") # Table 2 (Tc_01 variability 62.5% CV, RSE 20%); omega2 = log(1 + 0.625^2)
    expSd_serum_tcid <- 1.743
    label("Additive log-scale residual SD, serum viral load in TCID50/mL (fraction)") # Table 2 (additive error log10 TCID50/mL = 0.757, RSE 8.8%); converted to natural-log SD (x ln10)
    expSd_serum_copies <- 1.858
    label("Additive log-scale residual SD, serum viral load in copies/mL (fraction)") # Table 2 (additive error log10 copies/mL = 0.807, RSE 8.4%); converted to natural-log SD (x ln10)
    expSd_tumor_rna <- 2.970
    label("Additive log-scale residual SD, tumour viral load in copies/ug RNA (fraction)") # Table 2 (additive error log10 copies/ug RNA = 1.29, RSE 11.2%); converted to natural-log SD (x ln10)
    expSd_tumor_size <- 0.523
    label("Additive log-scale residual SD, tumour size (fraction)") # Table 2 (additive error log10 mm3 = 0.227, RSE 14.1%); converted to natural-log SD (x ln10)
  })
  model({
    # Units: time in days; virus in TCID50; cells as counts; tumour size in mm3.
    CELLS_PER_MM3 <- 1e6 # tumour volume <-> cell-count conversion (Makkat 2007)

    # Individual (between-animal) parameters: exponential IIV on delta and tc0.
    delta_i <- kdeath_infected * exp(etakdeath_infected)
    tc0_i <- rbase_tumor_size * exp(etarbase_tumor_size)

    # Tumour vascular volume = FVAS of baseline tumour volume; mm3 -> mL (1e-3).
    VVAS <- f_vascular_tumor * tc0_i * 1e-3

    # Multiplicity-of-infection gate: cancels infection when virus is negligible
    # relative to the total tumour-cell burden (introduced for simulation).
    MOI <- VLVAS / (uTC + iTC + 1e-30)
    FMOI <- MOI / (MOI + moi50)
    infect <- FMOI * kinfect * uTC * VLVAS

    # Serum <-> tumour-vasculature exchange (minimum physiological model).
    exch <- q_tumor * (VLS / v_serum - VLVAS / (kp_tumor * VVAS))

    # ODEs (eqs 4-7). alpha and beta are fixed from the in vitro model.
    d/dt(VLS) <- -exch - kel_virus * VLS
    d/dt(VLVAS) <- exch - infect + delta_i * n_burst * iTC
    d/dt(uTC) <- kgrow_net_tumour * uTC - infect
    d/dt(iTC) <- infect - delta_i * iTC

    # Baseline uninfected tumour cells from baseline tumour volume.
    uTC(0) <- tc0_i * CELLS_PER_MM3

    # Observables. i.v. doses VLS (serum); i.t. doses VLVAS (tumour vasculature).
    serum_tcid <- VLS / v_serum # serum viral load (TCID50/mL)
    serum_copies <- VLS / v_serum * ratio # serum viral load (copies/mL)
    vas_tcid <- VLVAS / VVAS # tumour-vasculature viral load (TCID50/mL)
    tumor_rna <- (VLVAS + n_burst * iTC) * ratio / rnavol # tumour viral load (copies/ug RNA); normalization uncertain, see Errata
    tumor_size <- (uTC + iTC) / CELLS_PER_MM3 # tumour size (mm3)

    serum_tcid ~ lnorm(expSd_serum_tcid)
    serum_copies ~ lnorm(expSd_serum_copies)
    tumor_rna ~ lnorm(expSd_tumor_rna)
    tumor_size ~ lnorm(expSd_tumor_size)
  })
}
