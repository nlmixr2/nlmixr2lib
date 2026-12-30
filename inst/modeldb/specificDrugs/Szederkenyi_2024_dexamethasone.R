Szederkenyi_2024_dexamethasone <- function() {
  description <- paste(
    "Ex vivo (rat abdominal skin, skin-on-a-chip diffusion chamber).",
    "Three-compartment linear diffusion-convection model of transdermal",
    "dexamethasone acetate penetration from a 2% O/W cream (dexamethasone acetate",
    "cream) at room temperature over a 6-h collection. A constant zero-order input",
    "kin enters the outermost of three skin layers obtained by spatially",
    "discretising a diffusion-convection equation; neighbouring layers exchange by",
    "diffusion (kdiff, both directions) and by inward convection (kconv), and the",
    "deepest layer loses drug by first-order outflow kout. The deepest-layer state",
    "is the cumulative dexamethasone acetate mass permeated per cm^2 of diffusion",
    "surface (Szederkenyi 2024 Eq 1; S1 Table row '2% dexamethasone', Figure 6A).",
    "One of 13 independent least-squares fits of the same structure, one per",
    "experiment; no between-sample variability or residual error was estimated."
  )
  reference <- paste(
    "Szederkenyi G, Kocsis D, Vaghy MA, Czaran D, Sasvari P, Lengyel M, Naszlady MB,",
    "Kreis F, Antal I, Csepanyi-Komi R, Erdo F.",
    "Mathematical modeling of transdermal delivery of topical drug formulations in a",
    "dynamic microfluidic diffusion chamber in health and disease.",
    "PLoS One. 2024;19(4):e0299501. doi:10.1371/journal.pone.0299501. PMCID: PMC11008853.",
    "Model: Section 2.7, Eq 1; estimates: S1 Table (row '2% dexamethasone'); fit: Figure 6A.",
    sep = " "
  )
  vignette <- "Szederkenyi_2024_transdermal_skinonachip"
  # The cream in the donor chamber is encoded as the constant zero-order input
  # kin, so the model takes no dose records.
  units <- list(time = "h", dosing = "none", amount = "ng/cm^2", concentration = "ng/cm^2")

  covariateData <- list()

  # Each layer state holds drug mass per cm^2 of diffusion surface; the paper
  # calls the states concentrations but fits x3 to the cumulative permeated
  # mass per cm^2 (Figure axes, Section 3.2).
  paper_specific_parameters <- c("lkdiff_skin", "lk_convection_skin")

  compartmentData <- list(
    skin_slab1 = list(analyte = "dexamethasone acetate", units = "ng/cm^2", specimen = "tissue", verified = TRUE),
    skin_slab2 = list(analyte = "dexamethasone acetate", units = "ng/cm^2", specimen = "tissue", verified = TRUE),
    skin_slab3 = list(analyte = "dexamethasone acetate", units = "ng/cm^2", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "ex vivo (rat abdominal skin)",
    n_subjects = 3L,
    n_studies = 1L,
    system = paste(
      "Skin-on-a-chip microfluidic diffusion chamber (polydimethylsiloxane in an",
      "aluminium frame): a 0.5 cm^2 diffusion surface separates the cream-filled",
      "donor chamber from a receptor chamber perfused continuously with peripheral",
      "perfusion fluid (147 mM NaCl, 4 mM KCl, 2.3 mM CaCl2, pH 7.4) at 4 uL/min by",
      "a syringe pump (Sections 2.1 and 2.4)."
    ),
    tissue = paste(
      "Full-thickness 18-mm punches of shaved, depilated and tape-stripped (10",
      "strips) abdominal skin of rats weighing 599-615 g (strain not stated), stored",
      "at -80 C and thawed for 30 min before use (Sections 2.4 and 2.6)."
    ),
    dose_range = paste(
      "O/W cream (46% petrolatum basis ointment, 4% paraffin oil, 38% purified",
      "water, 10% propylene glycol) containing 2% active ingredient (Section 2.2)",
      "applied to the donor chamber; the amount applied is not stated. Modelled as a",
      "constant zero-order input kin."
    ),
    temperature = "room temperature, 23.5 C (S3 Fig caption)",
    sampling = paste(
      "Receptor fluid collected every 30 or 15 min for 6 h; drug in the collected",
      "receptor fluid by LC-MS/MS (Section 2.4)."
    ),
    disease_state = paste(
      "healthy (intact skin)"
    ),
    regions = "Hungary (Budapest)",
    notes = paste(
      "Mean of n = 3 replicate skin samples (Figure 6A caption); the model was",
      "fitted to the mean curve by minimising the relative 2-norm residual V = ||ym",
      "- yc|| / ||ym|| (Eq 7) with Matlab fmincon; V_min = 0.0935 (S1 Table).",
      "Sections 2.4 and 2.6 and the S2 / S3 Fig captions state that rat skin was",
      "used for the temperature and anti-inflammatory-drug experiments (and Table 2",
      "lists a rat body-weight window), whereas Section 3.2 and the Figure 4-6",
      "captions say mouse skin; the Methods are taken as authoritative. The cream",
      "contains dexamethasone acetate (Section 2.1, Table 1: MW 434.50, logP 2.6)."
    )
  )

  ini({
    # Estimated on the linear scale by fmincon and reported without
    # uncertainty (S1 Table); log-transformed here for positivity.
    lkin <- log(874.9814); label("Zero-order input flux into the outermost skin layer (ng/cm^2/h)") # S1 Table row '2% dexamethasone' (Figure 6.A): kin = 874.9814
    lkdiff_skin <- log(3.4005E-05); label("Diffusion rate constant between neighbouring skin layers (1/h)") # S1 Table row '2% dexamethasone': kd = 3.4005E-05
    lk_convection_skin <- log(0.2219); label("Convection rate constant from each skin layer to the next deeper one (1/h)") # S1 Table row '2% dexamethasone': kc = 0.2219
    lkout <- log(3.9239E-05); label("First-order outflow rate constant from the deepest skin layer (1/h)") # S1 Table row '2% dexamethasone': kout = 3.9239E-05
  })

  model({
    kin <- exp(lkin)
    kdiff_skin <- exp(lkdiff_skin)
    k_convection_skin <- exp(lk_convection_skin)
    kout <- exp(lkout)

    # Eq 1, with x1..x3 the outermost-to-deepest layers of the discretised
    # diffusion-convection equation (paper symbols kd = kdiff, kc = kconv).
    # Diffusion runs both ways between neighbours, convection only inward;
    # all layers start empty.
    d/dt(skin_slab1) <- kin + kdiff_skin * skin_slab2 - (kdiff_skin + k_convection_skin) * skin_slab1
    d/dt(skin_slab2) <- (kdiff_skin + k_convection_skin) * skin_slab1 + kdiff_skin * skin_slab3 - (2 * kdiff_skin + k_convection_skin) * skin_slab2
    d/dt(skin_slab3) <- (kdiff_skin + k_convection_skin) * skin_slab2 - (kdiff_skin + kout) * skin_slab3

    # Model output y = x3 (Section 2.7): cumulative mass permeated per cm^2
    # of diffusion surface (ng/cm^2).
    cum_mass <- skin_slab3
  })
}
