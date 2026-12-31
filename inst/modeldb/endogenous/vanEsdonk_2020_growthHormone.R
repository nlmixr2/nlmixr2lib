vanEsdonk_2020_growthHormone <- function() {
  description <- paste(
    "Physiology-informed population model of growth hormone (GH) kinetics and",
    "its feed-forward stimulation by GH-releasing hormone (GHRH) in healthy",
    "normal-weight and obese women. GHRH and GH each circulate plasma ->",
    "median eminence -> anterior pituitary -> plasma at a literature pituitary",
    "plasma flow; GHRH also distributes into the extracellular fluid and",
    "activates a pituitary GHRH-receptor pool (total fixed to 1), and the",
    "active-receptor fraction drives GH secretion into the anterior pituitary",
    "on top of a zero-order baseline. GH distributes into two single adjusting",
    "compartments and is cleared with a linear body-weight-dependent clearance",
    "(van Esdonk 2020).",
    sep = " "
  )
  reference <- paste(
    "van Esdonk MJ, Burggraaf J, van der Graaf PH, Stevens J. Model informed",
    "quantification of the feed-forward stimulation of growth hormone by growth",
    "hormone-releasing hormone. Br J Clin Pharmacol. 2020;86(8):1575-1585.",
    "doi:10.1111/bcp.14265. Equations and NONMEM control stream in Supporting",
    "Information 1.",
    sep = " "
  )
  vignette <- "vanEsdonk_2020_growthHormone"
  units <- list(
    time = "h",
    dosing = paste(
      "ug for recombinant human GH (dosed into central); nmol for GHRH",
      "(dosed into central_ghrh). 100 ug GHRH(1-44)-NH2 is about 19.84 nmol.",
      sep = " "
    ),
    concentration = "ug/L (plasma GH, Cc)"
  )
  dosing <- c("central", "central_ghrh")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear-additive effect on GH clearance centred at 70 kg (Table 2",
        "footnote: CL = intercept + slope * (WT - 70)); also enters the",
        "Retzlaff plasma and red-cell volume equations and the GHRH",
        "extracellular-fluid volume 0.247 * WT (Table 1).",
        sep = " "
      ),
      source_name = "WGT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the Retzlaff plasma and red-cell volume equations (Table 1,",
        "HT in cm). The control stream carries height in metres (HGT) and",
        "multiplies it by 100.",
        sep = " "
      ),
      source_name = "HGT"
    )
  )

  # Hypophyseal-portal and GHRH-receptor states that only this model uses.
  # ecf_ghrh is the whole-body extracellular fluid (0.247 * WT), not the
  # register's brain / tumour `ecf`.
  paper_specific_compartments <- c(
    "median_eminence",
    "median_eminence_ghrh",
    "pituitary_ghrh",
    "ecf_ghrh",
    "ghrhr_inactive",
    "ghrhr_active"
  )

  compartmentData <- list(
    central = list(analyte = "growth hormone", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "growth hormone", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "growth hormone", units = "ug", specimen = "tissue", verified = TRUE),
    median_eminence = list(analyte = "growth hormone", units = "ug", specimen = "tissue", verified = TRUE),
    pituitary = list(analyte = "growth hormone", units = "ug", specimen = "tissue", verified = TRUE),
    central_ghrh = list(
      analyte = "growth hormone-releasing hormone",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    ecf_ghrh = list(analyte = "growth hormone-releasing hormone", units = "nmol", specimen = "tissue", verified = TRUE),
    median_eminence_ghrh = list(
      analyte = "growth hormone-releasing hormone",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    pituitary_ghrh = list(
      analyte = "growth hormone-releasing hormone",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    ghrhr_inactive = list(
      analyte = "GHRH receptor (inactive fraction)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    ghrhr_active = list(
      analyte = "GHRH receptor (active fraction)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39,
    n_studies = 2,
    age_range = "median 37 years (IQR 33-42) in the GHRH study",
    weight_range = "median 81.7 kg (IQR 69.8-95) in the GHRH study",
    sex_female_pct = 100,
    disease_state = "Healthy normal-weight women and lower- or upper-body obese women",
    dose_range = paste(
      "33 ug 22-kDa rhGH as a 5-min IV infusion under a somatostatin infusion",
      "(50 ug/m2/h); 100 ug GHRH IV bolus the next day.",
      sep = " "
    ),
    regions = "Netherlands (Leiden)",
    notes = paste(
      "GHRH study: 8 normal-weight, 8 lower-body and 8 upper-body obese women",
      "(BMI median 30.3, IQR 25.1-43.2 kg/m2); the obese women repeated both",
      "experiments after losing 50% of their excess weight, and those visits",
      "were analysed as separate individuals. A further 15 in-house",
      "normal-weight women contributed rhGH-experiment data only. GH kinetics",
      "were estimated first on the rhGH data, then fixed while the GHRH",
      "stimulation parameters were estimated.",
      sep = " "
    )
  )

  ini({
    lcl <- log(26.5); label("GH clearance intercept at 70 kg (L/h)") # Table 2 'CLGH-intercept' 26.5
    cov_wt_cl <- 0.185; label("Linear slope of GH clearance on (WT - 70) (L/h/kg)") # Table 2 'CLGH-slope' 0.185
    lvp <- log(1.17); label("GH fast single adjusting compartment volume (L)") # Table 2 'VSAC-Fast' 1.17
    lq <- fixed(log(10000)); label("Fast SAC and GHRH-ECF intercompartmental flow (L/h)") # Table 2 'QSAC-Fast' 10 000, fixed
    lvp2 <- log(2.29); label("GH slow single adjusting compartment volume (L)") # Table 2 'VSAC-Slow' 2.29
    lq2 <- log(12.1); label("GH slow SAC intercompartmental flow (L/h)") # Table 2 'QSAC-Slow' 12.1
    lkin <- log(1.04); label("Zero-order baseline GH secretion into the anterior pituitary (ug/h)") # Table 2 'GH baseline' 1.04
    lkon <- fixed(log(100)); label("GHRH receptor activation rate constant (1/(nmol*h))") # Table 3 'kact' 100, fixed
    lkoff <- log(1.46); label("GHRH receptor inactivation rate constant (1/h)") # Table 3 'kinact' 1.46
    lemax <- log(99800); label("GH secretion per unit active GHRH receptor (ug/h)") # Table 3 'GHRH-stimulated secretion' 99.8 mg/h

    etalcl ~ 0.0268 # Table 2 omega2 CLGH 0.0268
    etalvp2 ~ 0.0714 # Table 2 omega2 VSAC-Slow 0.0714
    etalkin ~ 0.701 # Table 2 omega2 GH baseline 0.701
    etalemax ~ 0.59 # Table 3 omega2 GHRH-stimulated secretion 0.59

    propSd <- sqrt(0.225); label("Proportional residual error (fraction)") # Table 3 sigma2 proportional error 0.225
  })
  model({
    # Physiological system parameters (Table 1; Supporting Information 1 $PK)
    vplasma_ml <- 40.5 * HT + 8.4 * WT - 4811 # Retzlaff plasma volume (mL)
    vrbc_ml <- 16.4 * HT + 5.7 * WT - 1649 # Retzlaff red-cell volume (mL)
    vc <- vplasma_ml / 1000 # plasma volume (L)
    fplasma <- vplasma_ml / (vplasma_ml + vrbc_ml)
    qpit <- 11.47 * fplasma * 60 / 1000 # pituitary plasma flow (L/h); blood flow 11.47 mL/min
    vpit <- 0.00036743 # anterior pituitary volume (L); 367 mm3
    vmed <- 0.000036 # median eminence + infundibulum volume (L); 36 mm3
    vecf_ghrh <- 0.247 * WT # GHRH distribution volume = extracellular fluid (L)
    cl_ghrh <- log(2) * (vecf_ghrh + vc) / (6.8 / 60) # from the 6.8-min GHRH half-life

    cl <- (exp(lcl) + cov_wt_cl * (WT - 70)) * exp(etalcl)
    vp <- exp(lvp)
    q <- exp(lq)
    vp2 <- exp(lvp2 + etalvp2)
    q2 <- exp(lq2)
    kin <- exp(lkin + etalkin)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    emax <- exp(lemax + etalemax)

    # GH plasma and pituitary amounts at the steady state of baseline secretion
    css <- kin / cl

    d/dt(central) <- -qpit / vc * central + qpit / vpit * pituitary - q / vc * central + q / vp * peripheral1 - q2 / vc * central + q2 / vp2 * peripheral2 - cl / vc * central
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2
    d/dt(median_eminence) <- qpit / vc * central - qpit / vmed * median_eminence
    d/dt(pituitary) <- qpit / vmed * median_eminence - qpit / vpit * pituitary + kin + emax * ghrhr_active
    d/dt(central_ghrh) <- -qpit / vc * central_ghrh + qpit / vpit * pituitary_ghrh - q / vc * central_ghrh + q / vecf_ghrh * ecf_ghrh - cl_ghrh / vc * central_ghrh
    d/dt(ecf_ghrh) <- q / vc * central_ghrh - q / vecf_ghrh * ecf_ghrh
    d/dt(median_eminence_ghrh) <- qpit / vc * central_ghrh - qpit / vmed * median_eminence_ghrh
    d/dt(pituitary_ghrh) <- qpit / vmed * median_eminence_ghrh - qpit / vpit * pituitary_ghrh
    d/dt(ghrhr_inactive) <- -kon * pituitary_ghrh * ghrhr_inactive + koff * ghrhr_active
    d/dt(ghrhr_active) <- kon * pituitary_ghrh * ghrhr_inactive - koff * ghrhr_active

    central(0) <- css * vc
    peripheral1(0) <- css * vp
    peripheral2(0) <- css * vp2
    median_eminence(0) <- css * vmed
    pituitary(0) <- vpit * (css + kin / qpit)
    ghrhr_inactive(0) <- 1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
