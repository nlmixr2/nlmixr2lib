Kovar_2022_diclofenac_static_invitro <- function() {
  description <- paste(
    "In vitro (16HBE human bronchial epithelial cell line). Bidirectional",
    "single-barrier two-compartment permeation model of diclofenac across",
    "a static Transwell culture insert (Kovar 2022). The apical and",
    "basolateral culture-medium compartments exchange through one",
    "symmetric apparent permeability papp_diclofenac (equal in both",
    "directions, since equilibrium with similar apical/basolateral",
    "concentrations was reached by ~24 h), scaled by the filter membrane",
    "area and divided by each compartment volume (Equations 1-2). The",
    "shipped estimate is the cell-barrier (16HBE) experiment; the drug-free",
    "control (porous membrane only, papp_diclofenac = 2.51e-3 cm/min,",
    "additive-only residual) is reproduced in the vignette by overriding",
    "papp_diclofenac and the residual-error terms. A 40 nmol dose into the",
    "0.4 mL apical compartment gives the 100 uM applied concentration.",
    "Companion fluidic-system model: Kovar_2022_diclofenac_fluidic_invitro."
  )
  reference <- paste(
    "Kovar L, Wien L, Selzer D, Kohl Y, Bals R, Lehr T.",
    "In Vitro-In Silico Modeling of Caffeine and Diclofenac Permeation in",
    "Static and Fluidic Systems with a 16HBE Lung Cell Barrier.",
    "Pharmaceuticals (Basel). 2022;15(2):250. doi:10.3390/ph15020250.",
    "Static model ODEs: Equations 1-2 (Materials and Methods 4.9).",
    "Apparent permeabilities and residual variances: Table 1.",
    sep = " "
  )
  vignette <- "Kovar_2022_caffeine_diclofenac_permeation"
  dosing <- "apical"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "uM"
  )

  # Bookkeeping: the apical and basolateral culture-medium compartments of
  # the Transwell insert are device compartments, not biological ones.
  paper_specific_compartments <- c("apical", "basolateral")

  compartmentData <- list(
    apical = list(
      analyte = "diclofenac",
      units = "nmol",
      specimen = "culture medium",
      verified = TRUE
    ),
    basolateral = list(
      analyte = "diclofenac",
      units = "nmol",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (16HBE human bronchial epithelial cell line)",
    n_subjects = NA_integer_,
    disease_state = "n/a (in-vitro Transwell permeation assay)",
    dose_range = "100 uM diclofenac applied to the apical compartment (40 nmol in 0.4 mL)",
    notes = paste(
      "Static permeation study in cell culture inserts (0.4 um pore,",
      "0.6 cm2 growth area) seeded with 4.3e4 16HBE cells and cultured",
      "5 days. Apical volume 0.4 mL, basolateral volume 0.6 mL. Apical",
      "and basolateral medium sampled at 15 min, 1.25 h, 2 h, 22 h, 24 h,",
      "46 h, 48 h and 72 h (a separate insert per time point), quantified",
      "by HPLC. Mean of n = 3 (diclofenac) replicate experiments. Model",
      "fit in NONMEM 7.4 by FOCE-I with a combined proportional + additive",
      "residual error (Equation 6). Several basolateral diclofenac",
      "concentrations at t >= 22 h were slightly above the model fit,",
      "attributed by the authors to analytical misspecification",
      "(apical+basolateral mass recovery ~10% above the applied dose)."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Apparent permeability (cm/min), estimated. Table 1, cell experiments
    # (with lung cell barrier). papp_diclofenac reflects transfer through
    # all permeation barriers present (unstirred water layers, porous
    # filter membrane, 16HBE monolayer) and is assumed equal
    # apical->basolateral and basolateral->apical. Control value (porous
    # membrane only, 2.51e-3 cm/min) is applied in the vignette by
    # overriding this term.
    # -------------------------------------------------------------------
    papp_diclofenac <- 1.38e-3
    label("Diclofenac apparent permeability, static 16HBE barrier (cm/min)") # Table 1 cell experiments: P12 diclofenac = 1.38e-3 cm/min (RSE 0.9%)

    # Combined proportional + additive residual error (Equation 6), one
    # set per experiment type (shared across both probe substances).
    # Table 1 cell experiments report variances; SD = sqrt(variance).
    propSd <- 0.0772
    label("Proportional residual error SD (fraction)") # Table 1 cell: sigma_p^2 = 0.00596 (RSE 23%); SD = sqrt(0.00596) = 0.0772
    addSd <- 1.543
    label("Additive residual error SD (uM)") # Table 1 cell: sigma_a^2 = 2.38 uM^2 (RSE 30%); SD = sqrt(2.38) = 1.543 uM
    propSd_Cc_basolateral <- 0.0772
    label("Proportional residual error SD, basolateral (fraction)") # Table 1 cell sigma_p^2 = 0.00596 (same pooled estimate as apical)
    addSd_Cc_basolateral <- 1.543
    label("Additive residual error SD, basolateral (uM)") # Table 1 cell sigma_a^2 = 2.38 uM^2 (same pooled estimate as apical)
  })

  model({
    # Fixed experimental geometry (Materials and Methods 4.9). The filter
    # membrane area and compartment volumes are experimentally determined,
    # not estimated.
    area <- 0.6 # cm^2 filter membrane area in the lung chamber
    v1 <- 0.4 # mL apical compartment volume
    v2 <- 0.6 # mL basolateral compartment volume

    # Permeability-area product as a mass-transfer clearance. papp is in
    # cm/min; x60 converts to per-hour so the ODEs run on the hour grid.
    # papp [cm/min] * area [cm^2] = [mL/min]; * 60 = [mL/h].
    perm_cl <- papp_diclofenac * area * 60

    # Compartment concentrations (uM = nmol/mL).
    capical <- apical / v1
    cbaso <- basolateral / v2

    # Bidirectional single-barrier transfer (Equations 1-2), written on
    # amounts: d(amount)/dt = perm_cl * (c_other - c_self).
    d/dt(apical) <- perm_cl * (cbaso - capical)
    d/dt(basolateral) <- perm_cl * (capical - cbaso)

    # Apical is the dosed/donor side (reported as Cc); basolateral is the
    # receiver side (Cc_basolateral).
    Cc <- capical
    Cc_basolateral <- cbaso

    Cc ~ add(addSd) + prop(propSd)
    Cc_basolateral ~ add(addSd_Cc_basolateral) + prop(propSd_Cc_basolateral)
  })
}
