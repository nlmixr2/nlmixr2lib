SteenLouws_2019_il10_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment intravenous population PK model for",
    "wild-type recombinant human interleukin-10 (IL-10) in female Wistar rats,",
    "estimated as the comparator cytokine alongside the IL4-10 fusion protein.",
    "Linear elimination (CL 1.16 mL/min, V 7.92 mL, t1/2 4.73 min); no fast",
    "ASGPR route (Steen-Louws 2019)",
    sep = " "
  )
  reference <- paste(
    "Steen-Louws C, Boross P, Prado J, Meeldijk J, Langenhorst JB, Huitema ADR,",
    "den Hartog MT, Boon L, Lafeber FPJG, Hack CE, Eijkelkamp N,",
    "Popov-Celeketic J. Sialic Acid-Engineered IL4-10 Fusion Protein is",
    "Bioactive and Rapidly Cleared from the Circulation. Pharm Res.",
    "2019;37(2):17. doi:10.1007/s11095-019-2744-y.",
    sep = " "
  )
  vignette <- "SteenLouws_2019_il4_10_fusion_protein"
  # V/CL reported in mL and mL/min (Fig. 4c); dose 5 ug IV, so central amount is
  # ug and central/vc is ug/mL, the unit of the Fig. 4a/4b concentration axis.
  units <- list(time = "min", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "interleukin-10",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar Crl:WI, female)",
    n_subjects = 6,
    disease_state = "healthy",
    dose_range = "5 ug IL-10 IV (single tail-vein bolus, as a 5 ug IL-4 + 5 ug IL-10 mixture)",
    weight_median = "205 g (SD 15 g)",
    sex_female_pct = 100,
    notes = paste(
      "Wild-type recombinant human IL-10 was co-injected with IL-4 (5 ug each)",
      "as the comparator for the IL4-10 fusion protein (Methods 'Rat Model').",
      "IL-10 plasma levels were measured by the IL-10 ELISA. PK fit in NONMEM",
      "v7.3 with a one-compartment linear-elimination model; clearance was",
      "estimated separately for IL-4, IL-10 and the fusion protein.",
      sep = " "
    )
  )

  ini({
    lvc <- log(7.92)
    label("Central volume of distribution (mL)")
    # Fig. 4c table: V (IL-10) = 7.92 mL.
    lcl <- log(1.16)
    label("Clearance (mL/min)")
    # Fig. 4c table: CL (IL-10) = 1.16 mL/min. Gives t1/2 =
    # 0.693 * 7.92 / 1.16 = 4.73 min, matching the Fig. 4c T1/2 row.

    # IIV / residual: a per-subject and a per-measurement random effect were in
    # the model ('two levels of random effects') but no magnitude is reported,
    # so the variances are fixed to zero rather than invented (vignette Errata).
    etalvc ~ fixed(0)
    etalcl ~ fixed(0)
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
