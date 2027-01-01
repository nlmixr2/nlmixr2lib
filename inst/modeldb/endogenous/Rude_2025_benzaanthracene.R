Rude_2025_benzaanthracene <- function() {
  description <- paste(
    "PBTK (biologically based dosimetry, developmental zebrafish). Static",
    "waterborne 96-well-plate toxicokinetic model for the polycyclic aromatic",
    "hydrocarbon (PAH) benz[a]anthracene in developmental zebrafish (Danio rerio) embryos.",
    "Three physical compartments: exposure media (a bioavailable dissolved",
    "fraction plus a solubility-limited undissolved fraction that redissolves",
    "as the dissolved pool is depleted), the polystyrene well walls (two",
    "Langmuir-type binding sites with on/off kinetics), and the embryo. Loss",
    "from the system is first-order volatilisation from the media to the",
    "headspace plus liver-volume-scaled metabolic clearance in the embryo.",
    "Embryo surface area and volume follow a time-varying yolk-sphere plus",
    "body-cylinder geometric model (Kimmel 1995); the liver fractional volume",
    "that scales clearance follows a loglogistic growth curve. Chemical-specific",
    "parameters (water solubility, log Kow, the two wall-binding affinities and",
    "the high-affinity site capacity, volatilisation, permeability,",
    "tissue:media partitioning, clearance) are the benz[a]anthracene fits of",
    "Supplementary Table S5. Deterministic: the source reports no",
    "between-subject variability and no residual error. The observation Cc is",
    "the whole-embryo tissue concentration (uM).",
    sep = " "
  )
  reference <- paste(
    "Rude CI, Smith JN, Scott RP, Schultz KJ, Anderson KA, Tanguay RL. A",
    "mixture parameterized biologically based dosimetry model to predict body",
    "burdens of polycyclic aromatic hydrocarbons in developmental zebrafish",
    "toxicity assays. Toxicol Sci. 2025;205(2):326-343.",
    "doi:10.1093/toxsci/kfaf039. PMID 40117221. PMCID PMC12118961. Model",
    "structure, geometric and physiological constants: Materials and Methods",
    "(Eqs 1-8) and the Magnolia/CSL model code in the Supplementary Material;",
    "chemical-specific parameter values: Supplementary Table S5.",
    sep = " "
  )
  vignette <- "Rude_2025_pah_zebrafish_dosimetry"
  units <- list(
    time = "h (hours since exposure start; add hpf0 to recover hours post fertilisation)",
    dosing = paste(
      "static waterborne exposure -- the nominal media concentration cm0 (uM)",
      "is split at the exposure start into the dissolved (media) and undissolved",
      "compartment initial conditions by the media solubility; there are no",
      "event-table doses"
    ),
    concentration = "uM (nmol/mL)"
  )

  # Every ODE state holds an amount in nmol. The three measured compartments
  # are the media (dissolved 'media' + 'undissolved'), the plate walls
  # (wall1 + wall2, with their free-site accounting states site1free/site2free)
  # and the embryo ('fish'). 'volatilized' and 'metabolized' are cumulative
  # accounting states for the two loss routes (used for mass balance).
  compartmentData <- list(
    media = list(
      analyte = "benz[a]anthracene, dissolved (bioavailable) amount in the exposure media",
      units = "nmol",
      specimen = "culture medium",
      verified = TRUE
    ),
    undissolved = list(
      analyte = "benz[a]anthracene, undissolved amount above the media solubility limit",
      units = "nmol",
      specimen = "culture medium",
      verified = TRUE
    ),
    wall1 = list(
      analyte = "benz[a]anthracene bound to well-wall binding site 1 (low-affinity, high-capacity)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    site1free = list(
      analyte = "free (unoccupied) well-wall binding sites of type 1",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    wall2 = list(
      analyte = "benz[a]anthracene bound to well-wall binding site 2 (high-affinity, low-capacity)",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    site2free = list(
      analyte = "free (unoccupied) well-wall binding sites of type 2",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fish = list(
      analyte = "benz[a]anthracene, whole-embryo body burden",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    volatilized = list(
      analyte = "benz[a]anthracene, cumulative amount volatilised from the media to the headspace",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    metabolized = list(
      analyte = "benz[a]anthracene, cumulative amount metabolised (cleared) by the embryo",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "zebrafish (Danio rerio, 5D line, developmental embryo-larval)",
    n_subjects = NA_integer_,
    age_range = "8 to 120 h post fertilisation (static waterborne exposure window)",
    disease_state = "developmental toxicity assay (healthy embryos)",
    dose_range = paste(
      "static waterborne 96-well-plate exposure; the training default cm0 is",
      "the per-chemical nominal exposure concentration of Supplementary Table S5",
      "(benz[a]anthracene 1.97 uM, as a constituent of the 10-PAH Supermix 10 at ~39.5 uM",
      "total PAH)"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic biologically based dosimetry",
      "model. Chemical-specific parameters were optimised by least squares on",
      "the natural log of the sum of squared residuals against media, plate-wall",
      "and whole-embryo tissue measurements over a static 96-well-plate mixture",
      "exposure (Supermix 10). The media solubility uses the Kwon and Kwon",
      "(2012) 1% DMSO cosolvency relationship (Eq 1). This is the",
      "solubility-aware model; the paper also reports a solubility-agnostic",
      "variant (not shipped). Only the freely dissolved fraction is bioavailable",
      "to the embryo. See the vignette Assumptions and deviations section."
    )
  )

  paper_specific_compartments <- c(
    "media",
    "undissolved",
    "wall1",
    "site1free",
    "wall2",
    "site2free",
    "fish",
    "volatilized",
    "metabolized"
  )
  paper_specific_parameters <- c(
    "conc_nominal_media",
    "age_embryo_exposure_start",
    "vmedia",
    "radius_well",
    "kdissolution",
    "f_dmso_media",
    "k_media_headspace",
    "hpf50liv",
    "livfrac",
    "permeability_media_embryo",
    "solubility_water",
    "log10_kp_octanol_water"
  )

  ini({
    # =====================================================================
    # Exposure / well geometry (experimental setup; CSL INITIAL block).
    # =====================================================================
    conc_nominal_media <- fixed(1.97)
    label("Nominal exposure concentration in the media (uM)") # Table S5, benz[a]anthracene cm0 = 1.97
    age_embryo_exposure_start <- fixed(8)
    label("Hours post fertilisation at exposure start (h)") # Methods 'Exposures', 8 hpf (75% epiboly); CSL driver hpf0 = 8
    vmedia <- fixed(0.1)
    label("Media volume per well (mL)") # CSL, VM = 0.1
    radius_well <- fixed(0.318)
    label("Radius of the 96-well plate well (cm)") # CSL, RW = 0.318
    kdissolution <- fixed(100000)
    label("First-order dissolution rate of undissolved compound (1/h)") # CSL, KSOL = 1e5 (very fast)
    f_dmso_media <- fixed(0.01)
    label("Fractional volume of DMSO vehicle in the media (unitless)") # CSL, DMSO = 0.01 (1%)

    # =====================================================================
    # Well-wall binding (two Langmuir sites; Eqs 2-5).
    # =====================================================================
    bmax_wall_low_affinity <- fixed(1000)
    label("Scaled Bmax of wall binding site 1, low-affinity/high-capacity (nmol/cm^2)") # Methods, set to 1000 for every compound
    bmax_wall_high_affinity <- fixed(0.099)
    label("Scaled Bmax of wall binding site 2, high-affinity/low-capacity (nmol/cm^2)") # Table S5, benz[a]anthracene abs20c = 0.099
    kd_wall_low_affinity <- fixed(372.31257486045399)
    label("Equilibrium dissociation constant, wall binding site 1 (uM)") # Table S5, benz[a]anthracene kd1
    kd_wall_high_affinity <- fixed(50000)
    label("Equilibrium dissociation constant, wall binding site 2 (uM)") # Table S5, benz[a]anthracene kd2
    kon_wall <- fixed(3600)
    label("Second-order on-rate of wall binding (mL/nmol/h)") # CSL, KON = 3600

    # =====================================================================
    # Compound-specific volatilisation, permeability, partitioning, clearance,
    # and physchem (Table S5).
    # =====================================================================
    k_media_headspace <- fixed(0.20062707474171401)
    label("First-order volatilisation rate from the media to the headspace (1/h)") # Table S5, benz[a]anthracene kem
    permeability_media_embryo <- fixed(1.2541883030117)
    label("Media-to-embryo permeability (cm/h)") # Table S5, benz[a]anthracene pazf
    kp_embryo_media <- fixed(5308.8146647911799)
    label("Embryo:media partition coefficient (unitless)") # Table S5, benz[a]anthracene pzfm
    cl_metabolic_liver <- fixed(345668.96002895501)
    label("Metabolic clearance scaled per kg liver (mL/h/kg)") # Table S5, benz[a]anthracene clc
    solubility_water <- fixed(0.0523)
    label("Water solubility (uM)") # Table S5, benz[a]anthracene solw
    log10_kp_octanol_water <- fixed(5.6)
    label("Log octanol-water partition coefficient (unitless)") # Table S5, benz[a]anthracene kow

    # =====================================================================
    # Embryo growth / liver ontogeny (shared across PAHs; Eq 8, CSL).
    # =====================================================================
    kdecay_yolk_volume <- fixed(-0.0188)
    label("First-order rate of yolk volume disappearance (1/h)") # CSL, KY = -0.0188 (Simeon 2020)
    rbase_length_embryo <- fixed(0.075)
    label("Embryo length at 0 hpf (cm)") # CSL, LE0 = 0.075 (Simeon 2020)
    hpf50liv <- fixed(97.193)
    label("Developmental time at 50% of the maximum fractional liver volume (h)") # CSL, HPF50LIV = 97.193
    livfrac <- fixed(0.0085)
    label("Maximum fractional liver volume (fraction)") # CSL, LIVFRAC = 0.0085
  })

  model({
    # ---- clock: exposure time t (h) maps to hours post fertilisation --------
    hpf <- age_embryo_exposure_start + t

    # ---- well geometry (constant): submerged wall surface area (cm^2) -------
    dm <- vmedia / (radius_well^2 * pi) # depth of media, cm
    saw <- radius_well^2 * pi + 2 * pi * radius_well * dm # submerged well surface area, cm^2

    # ---- media solubility with 1% DMSO cosolvency (Eq 1, Kwon and Kwon 2012)-
    osol <- 4.78 * log10_kp_octanol_water - 13.86 # DMSO cosolvency power extrapolated from log Kow
    solm <- 10^(log10(solubility_water) + f_dmso_media * osol) # solubility in the media, uM

    # ---- embryo geometry: yolk sphere + body cylinder (CSL DYNAMIC) ---------
    vy0 <- pi * (4 / 3) * 0.0351^3 # yolk volume at 0 hpf (radius 0.0351 cm), mL
    vy <- vy0 * exp(kdecay_yolk_volume * hpf) # yolk volume, mL
    ry <- (0.75 * (1 / pi) * vy)^(1 / 3) # yolk radius, cm
    say <- 4 * pi * ry^2 # yolk surface area, cm^2
    if (hpf < 38.68) {
      le <- rbase_length_embryo + 0.26 * hpf^4.397 / (hpf^4.397 + 26.95^4.397) # embryo length, cm
    } else {
      le <- 0.0008 * hpf + 0.26 # embryo length (linear phase), cm
    }
    haf <- 0.018 + le * 0.044 # body-cylinder width (height at anal fin), cm
    rb <- haf / 2 # body-cylinder radius, cm
    sae <- 2 * pi * rb^2 + le * pi * (rb * 2) # body-cylinder surface area, cm^2
    if (ry > rb) {
      sai <- 4 * pi * rb^2 + 8 * rb^1.5 * sqrt(ry - rb) # yolk/cylinder intersection SA
    } else {
      sai <- 4 * pi * ry^2 # yolk lies inside the cylinder
    }
    sazf <- say + sae - sai # embryo surface area, cm^2
    ve <- (haf / 2)^2 * pi * le # body-cylinder volume, mL
    if (ry > 2 * rb) {
      hint <- 2 * sqrt(ry^2 - (2 * rb - ry)^2) # height of the intersection, cm
    } else {
      hint <- 2 * ry
    }
    if (ry > rb) {
      vint <- 0.666 * (pi * rb^2 * hint) # intersection volume, mL
    } else {
      vint <- vy
    }
    vzf <- ve + vy - vint # whole-embryo volume, mL

    # ---- liver fractional volume (loglogistic growth, Eq 8) -----------------
    vlc <- expit(0.083 * (hpf - hpf50liv)) * livfrac
    vl <- vlc * vzf # liver volume, mL

    # ---- media concentrations and wall-binding rates (Eqs 4-5) --------------
    cm <- media / vmedia # dissolved media concentration, uM
    koff1 <- kon_wall * kd_wall_low_affinity # off-rate site 1, 1/h
    koff2 <- kon_wall * kd_wall_high_affinity # off-rate site 2, 1/h
    cbs1 <- site1free / vmedia # free-site-1 concentration, uM
    cb1 <- wall1 / vmedia # bound-site-1 concentration, uM
    cbs2 <- site2free / vmedia # free-site-2 concentration, uM
    cb2 <- wall2 / vmedia # bound-site-2 concentration, uM
    rab1 <- (cm * cbs1 * kon_wall - cb1 * koff1) * vmedia # net binding rate site 1, nmol/h
    rab2 <- (cm * cbs2 * kon_wall - cb2 * koff2) * vmedia # net binding rate site 2, nmol/h

    # ---- embryo uptake (Eq 6) and metabolism (Eq 7) -------------------------
    czf <- fish / vzf # whole-embryo concentration, uM
    rzfi <- permeability_media_embryo * sazf * (cm - czf / kp_embryo_media) # diffusion-limited uptake, nmol/h
    rzfm <- cl_metabolic_liver * vl / 1000 * czf # liver-scaled metabolism (vl mL -> kg via /1000), nmol/h

    # ---- media losses -------------------------------------------------------
    rem <- k_media_headspace * media # volatilisation to the headspace, nmol/h
    raudis <- -kdissolution * undissolved * (1 - cm / solm) # redissolution of undissolved, nmol/h

    # ---- ODEs (amounts in nmol; CSL DERIVATIVE block) -----------------------
    d/dt(media) <- -rzfi - rab1 - rab2 - rem - raudis
    d/dt(undissolved) <- raudis
    d/dt(wall1) <- rab1
    d/dt(site1free) <- -rab1
    d/dt(wall2) <- rab2
    d/dt(site2free) <- -rab2
    d/dt(fish) <- rzfi - rzfm
    d/dt(volatilized) <- rem
    d/dt(metabolized) <- rzfm

    # ---- initial conditions: solubility-limited split of the nominal dose ---
    a0 <- conc_nominal_media * vmedia # total amount added, nmol
    am0 <- solm * vmedia # dissolved amount at the solubility limit, nmol
    if (am0 > a0) {
      am0 <- a0 # not solubility-limited
    }
    media(0) <- am0
    undissolved(0) <- a0 - am0
    site1free(0) <- bmax_wall_low_affinity * saw # Bmax of site 1, nmol
    site2free(0) <- bmax_wall_high_affinity * saw # Bmax of site 2, nmol

    # ---- outputs ------------------------------------------------------------
    wallbound <- wall1 + wall2 # total plate-bound amount, nmol
    mediameas <- media + undissolved # measurable media amount, nmol
    Cc <- czf # observation: whole-embryo tissue concentration, uM
    # No residual-error or IIV model: the source is a deterministic model.
  })
}
