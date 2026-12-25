vonAu_2026_thiacloprid_hazteca <- function() {
  description <- paste(
    "Ecotoxicology (amphipod, Hyalella azteca). Two-compartment",
    "toxicokinetic-receptor model of the neonicotinoid thiacloprid (THI) in",
    "Hyalella azteca exposed through the water medium (von Au 2026, Environ",
    "Sci Technol). The organism is split into a structure compartment",
    "(central, CS) that exchanges reversibly with the water and an",
    "irreversible membrane-protein receptor compartment (complex, CMP). The",
    "structure takes up drug from the water at rate constant kassim * Cw and",
    "loses it with elimination rate constant kel; ligand binds the",
    "nicotinic-acetylcholine-receptor membrane protein with second-order",
    "association constant k1 (kon) toward a maximum binding capacity bmax and",
    "does not dissociate (koff = 0, irreversible binding). First-order growth",
    "dilution kgrow acts on both compartments (lab-cultured H. azteca grow",
    "measurably during the food-supplied elimination phase), which drives the",
    "slow apparent decline of the elimination-resistant fraction. Total",
    "tissue concentration is Ctot = CS + CMP * FMS. Fitted deterministically",
    "in the BYOM platform (parameter-space explorer, no between-animal",
    "variability or residual error). Intended for typical-value simulation of",
    "whole-body toxicokinetics under a given water-exposure scenario."
  )
  reference <- paste(
    "von Au C, Madea N, Raths J, Hollender J. Receptor Binding Drives",
    "Toxicokinetic Processes: Insights from Two Amphipod Species Exposed to",
    "Insecticides Targeting the Nicotinic Acetylcholine Receptor. Environ Sci",
    "Technol. 2026. doi:10.1021/acs.est.6c08872. Model structure and the kon",
    "default (200) follow Raths J et al. Environ Sci Technol. 2023;57:8428."
  )
  vignette <- "vonAu_2026_insecticide_toxicokinetics"
  units <- list(
    time = "day",
    dosing = "none (exposure enters through the water-concentration input cw_uptake)",
    concentration = "umol/kg"
  )

  # There is no dose: the insecticide enters through the water-concentration
  # input cw_uptake while t <= tdepur, and both states start at zero
  # (unexposed controls were free of the insecticide at t0).
  dosing <- character(0)

  covariateData <- list()

  paper_specific_parameters <- c("cw_uptake")

  compartmentData <- list(
    central = list(
      analyte = "thiacloprid",
      units = "umol/kg (structure-compartment concentration, CS)",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "thiacloprid",
      units = "umol/kg membrane protein (receptor-bound concentration, CMP)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "amphipod (Hyalella azteca)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "none (aqueous thiacloprid exposure experiment)",
    dose_range = paste(
      "Waterborne exposure. Long-duration calibration experiment H_1:",
      "measured medium thiacloprid 0.041-0.042 umol/L (nominal 10 ug/L)",
      "over a 3-day uptake phase, then clean medium to day 18."
    ),
    regions = "Eawag, Dubendorf, Switzerland (laboratory study)",
    notes = paste(
      "H. azteca from a laboratory culture; adult males and females. Held at",
      "21 C, 12:12 light-dark. Ten individuals per replicate; replicates",
      "sampled through uptake (3 d) and elimination (to day 18) with food",
      "supplied. Internal concentrations by online SPE-LC-HRMS/MS. A single",
      "growth rate (0.059/day) was determined across all long-duration",
      "H. azteca experiments and fixed in the fit. Model fitted in MATLAB",
      "2021b with the BYOM platform (v6.2); R2 = 0.93 (calibration)."
    )
  )

  ini({
    # Water-exposure scenario inputs (long-duration calibration experiment
    # H_1, SI-B8). Measured, not fitted; override to simulate another
    # exposure.
    cw_uptake <- fixed(0.0417)
    label("Water thiacloprid concentration during the uptake phase, Cw (umol/L)") # SI-B8 H_1 medium: start 0.0414, end 0.0421 umol/L
    tdepur <- fixed(3)
    label("Time of transfer to clean medium (day)") # SI-B8 H_1: 3-day uptake phase

    # Fitted toxicokinetic parameters (Table 1, best fit, H. azteca at 21 C).
    lkassim <- log(9.7)
    label("Uptake rate constant, ku (L/kg/day)") # Table 1 THI H. azteca ku = 9.7 (95% CI 8.4-11.3)
    lkel <- log(1.7)
    label("Elimination rate constant, ke (1/day)") # Table 1 THI H. azteca ke = 1.7 (95% CI 0.8-5.2)
    lbmax <- log(63.4)
    label("Maximum receptor binding capacity, Bmax (umol/kg)") # Table 1 THI H. azteca Bmax = 63.4 (95% CI 55.8-71.4)

    # Growth-dilution rate constant, fixed from the H. azteca growth fit.
    lkgrow <- fixed(log(0.059))
    label("Growth-dilution rate constant, g (1/day)") # SI-A-S5.2: g = 0.059 (0.045-0.073), exponential growth fit, H. azteca

    addSd <- fixed(0)
    label("Additive residual SD; not reported, deterministic BYOM fit (umol/kg)") # not reported in von Au 2026
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)
    bmax <- exp(lbmax)
    kgrow <- exp(lkgrow)

    # Fixed structural inputs (not fitted in this model).
    # k1 (kon): second-order association rate constant, set to the Raths 2023
    # default because association is quasi-instantaneous relative to uptake.
    k1 <- 200 # kon = 200 kg/umol/day, fixed to the Raths et al. default (Table 1)
    # FMS: membrane-protein volume fraction (kg membrane protein per kg
    # structure), density assumption 1 kg/L.
    fms <- 0.009 # FMS = 0.009 kgMP/kgStructure, H. azteca (Methods, eq 1)
    # koff = 0 (irreversible receptor binding): dissociation term omitted.

    # Water exposure: constant during uptake, zero after transfer to clean
    # medium.
    cw <- cw_uptake
    if (t > tdepur) {
      cw <- 0
    }

    # Receptor binding flux (eq 2) with growth dilution; (bmax - complex)
    # guarded >= 0 per the eq 2 constraint. The full dCMP/dt (binding minus
    # growth dilution) is carried back out of the structure compartment.
    bindflux <- k1 * central * max(bmax - complex, 0)
    dcomplexdt <- bindflux - kgrow * complex
    d/dt(complex) <- dcomplexdt
    # Structure compartment (eq 3): uptake from water, first-order
    # elimination, the receptor flux scaled by FMS, and growth dilution.
    d/dt(central) <- kassim * cw - kel * central - dcomplexdt * fms -
      kgrow * central

    # Total tissue concentration (eq 1).
    Cc <- central + complex * fms
    Cc ~ add(addSd)
  })
}
