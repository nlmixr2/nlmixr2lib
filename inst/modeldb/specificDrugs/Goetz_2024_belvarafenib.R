Goetz_2024_belvarafenib <- function() {
  description <- paste(
    "Two-compartment population PK model of oral belvarafenib (panRAF",
    "inhibitor) in patients from three Phase 1 trials (Goetz 2024): first-order",
    "absorption with an absorption lag time, a relative bioavailability that",
    "falls with the administered dose (inhibitory Emax on dose), and allometric",
    "body-weight scaling of clearance (exponent 0.75) and central volume",
    "(exponent 1) at 70 kg. Correlated IIV on CL and Vc, independent IIV on Vp",
    "and ka, combined proportional and additive residual error. The paper used",
    "the model to simulate steady-state free belvarafenib exposures for",
    "projection onto in vitro dose-response matrices."
  )
  reference <- paste(
    "Goetz A, Shanahan F, Brooks L, Lin E, Mroue R, Dela Cruz D, Hunsaker T,",
    "Czech B, Dixit P, Segal U, Martin S, Foster SA, Gerosa L. Computational",
    "Modeling of Drug Response Identifies Mutant-Specific Constraints for Dosing",
    "panRAF and MEK Inhibitors in Melanoma. Cancers (Basel). 2024;16(16):2914.",
    "doi:10.3390/cancers16162914. Model code: GitHub lgerosa/panRAFi_MEKi_combo",
    "(commit f0c9efd, data/pk_models/belva_model.cpp).",
    sep = " "
  )
  vignette <- "Goetz_2024_belvarafenib_cobimetinib_melanoma"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL (exponent 0.75) and Vc (exponent 1) with reference weight 70 kg (deposited model code: BWTref = 70, CLBWT = 0.75, V2BWT = 1).",
      source_name = "BWT"
    ),
    DOSE = list(
      description = "Belvarafenib amount of the current administration (mg). Drives the dose-dependent relative bioavailability F = 1 - imax_frel * DOSE / (d50_frel + DOSE).",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Use case (a) of the DOSE canonical, per dose record. The deposited code calls this column ADOSE (default 200 mg) and computes DOSEF = 1 + DMAX * ADOSE / (D50 + ADOSE) with DMAX = -0.8 and D50 = 127 mg; F is 1 as the dose tends to 0, 0.511 at 200 mg and 0.278 at 800 mg.",
      source_name = "ADOSE"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "belvarafenib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "belvarafenib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "belvarafenib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 243L,
    n_studies = 3L,
    disease_state = "Adults with advanced solid tumours treated with belvarafenib alone or with cobimetinib in Phase 1 trials NCT03118817, NCT02405065 and NCT03284502; the clinical tumour-growth analysis of the same paper used the melanoma patients.",
    dose_range = "Belvarafenib orally; the paper simulated 50 mg QD and 100, 200, 300 and 400 mg BID.",
    regions = "Republic of Korea (Institutional Review Board of Asan Medical Center).",
    notes = paste(
      "Goetz 2024 Section 2.10: 'a popPK model developed on the available individual",
      "time-concentration profiles from n = 243 patients treated with Belvarafenib in",
      "NCT03118817, NCT02405065, and NCT03284502', fitted in NONMEM. The paper prints no",
      "parameter values or demographics; the values are those of the authors' deposited",
      "mrgsolve translation (data/pk_models/belva_model.cpp). Molecular weight 478.93",
      "g/mol and plasma fraction unbound 0.00258 (Section 2.10) convert the total",
      "concentration to free micromolar."
    )
  )

  ini({
    # Deposited mrgsolve code data/pk_models/belva_model.cpp, [PARAM] block. The
    # code labels the rate constants per day, but the authors ran it with
    # dosing times in hours (data/PK_variability/pk_simulations.R: ii = 12 for
    # BID, 30 * 24 time units for 30 days), and only the hour reading gives the
    # free concentrations of Figure S4; see the vignette.
    lka <- log(0.443); label("Absorption rate constant (1/h)") # belva_model.cpp TVKA = 0.443
    lcl <- log(3.28); label("Apparent clearance at 70 kg (L/h)") # belva_model.cpp TVCL = 3.28
    lvc <- log(174); label("Apparent central volume at 70 kg (L)") # belva_model.cpp TVV2 = 174
    lq <- log(4.6); label("Apparent intercompartmental clearance (L/h)") # belva_model.cpp TVQ = 4.6
    lvp <- log(69.2); label("Apparent peripheral volume (L)") # belva_model.cpp TVV3 = 69.2
    ltlag <- log(0.502); label("Absorption lag time (h)") # belva_model.cpp TALAG = 0.502

    # Relative bioavailability F = 1 + DMAX * DOSE / (D50 + DOSE), DMAX = -0.8.
    limax_frel <- log(0.8); label("Maximum fractional reduction in relative bioavailability with dose (unitless)") # belva_model.cpp DMAX = -0.8 (a reduction of 0.8)
    lfdepot_dose50 <- log(127); label("Dose giving half the maximal reduction in relative bioavailability (mg)") # belva_model.cpp D50 = 127

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # belva_model.cpp CLBWT = 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc (unitless)") # belva_model.cpp V2BWT = 1

    # [OMEGA] @block (covariance form, mrgsolve default without @correlation):
    # ETA_CL 0.423; ETA_V2 0.321 0.701. ETA_Q is 0 and is omitted.
    etalcl + etalvc ~ c(0.423, 0.321, 0.701) # belva_model.cpp OMEGA block ETA_CL = 0.423, cov = 0.321, ETA_V2 = 0.701
    etalvp ~ 2.73 # belva_model.cpp OMEGA ETA_V3 = 2.73
    etalka ~ 1.22 # belva_model.cpp OMEGA ETA_KA = 1.22

    # W = sqrt(PROP^2 * IPRED^2 + ADD^2), EPS_1 variance 1.
    propSd <- 0.203; label("Proportional residual error (fraction)") # belva_model.cpp PROP = -0.203 (enters squared)
    addSd <- 109; label("Additive residual error (ng/mL)") # belva_model.cpp ADD = 109
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    tlag <- exp(ltlag)

    imax_frel <- exp(limax_frel)
    fdepot_dose50 <- exp(lfdepot_dose50)
    frel <- 1 - imax_frel * DOSE / (fdepot_dose50 + DOSE)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- frel
    alag(depot) <- tlag

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
