Tratensek_2021_rituximab <- function() {
  description <- paste(
    "Two-compartment target-mediated drug disposition (TMDD) population PK model",
    "of intravenous rituximab in newly diagnosed diffuse large B-cell lymphoma",
    "(DLBCL) patients receiving R-CHOP (Tratensek 2021, PAGE 29 Abstr 9852),",
    "using the Gibiansky quasi-steady-state (QSS) approximation with a post-hoc",
    "disease-progression covariate (PFS_EVENT) increasing CD20 target synthesis",
    "rate ksyn by 63.7%. Unreported IIV (CL, V1, ksyn) and combined residual",
    "error magnitudes are encoded as fixed(0)."
  )
  reference <- paste(
    "Traten\u0161ek A, Major JNR, Zdovc JA, Ro\u017eman S, Grabnar I,",
    "Novakovic S, Novakovic BJ. Target-mediated drug disposition model of",
    "rituximab in patients with diffuse large B-cell lymphoma. PAGE 29 (2021)",
    "Abstr 9852 [www.page-meeting.org/?abstract=9852]."
  )
  vignette <- "Tratensek_2021_rituximab"
  units <- list(time = "day", dosing = "nmol", concentration = "nmol/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "rituximab (total: free + CD20-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rituximab (free)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    target_total = list(
      analyte = "CD20 (total: free + rituximab-bound)",
      units = "nmol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    PFS_EVENT = list(
      description = paste(
        "Progression-free-survival event indicator (1 = patient experienced",
        "disease progression during follow-up, 0 = no disease progression",
        "observed during follow-up)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no disease progression during follow-up)",
      notes = paste(
        "Post-hoc outcome-derived covariate: 6 of 29 patients (21%)",
        "experienced disease progression during follow-up (median 52.9 months,",
        "range 9.7-66.3 months; Tratensek 2021 PAGE 29 abstract Methods).",
        "Associated with CD20 target synthesis rate ksyn (p = 0.026): ksyn was",
        "63.7% higher in patients with disease progression compared to patients",
        "without progression, encoded as ksyn = exp(lksyn + etalksyn) *",
        "(1 + cov_pfs_event_ksyn * PFS_EVENT). Because progression status is",
        "observed post-hoc over follow-up, prospective simulations should set",
        "PFS_EVENT = 0 (reference stratum) or sample from the observed 21% rate."
      ),
      source_name = "disease progression"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    age_median = "62 years",
    weight_median = "74 kg",
    disease_state = paste(
      "Newly diagnosed diffuse large B-cell lymphoma (DLBCL); 6 of 29 patients",
      "(21%) experienced disease progression during follow-up (median 52.9",
      "months, range 9.7-66.3 months)."
    ),
    dose_range = paste(
      "Rituximab 375 mg/m^2 IV every 3 weeks for 8 cycles (R-CHOP regimen);",
      "doses must be supplied in nmol to match the molar QSS TMDD parameters."
    ),
    regions = "Slovenia (Institute of Oncology Ljubljana; same 29-patient DLBCL cohort as Rozman 2017).",
    notes = paste(
      "Re-analysis of the 29-patient DLBCL rituximab dataset from Rozman et al.",
      "(2017, Br J Clin Pharmacol 83(8):1782-1790; see",
      "modellib('Rozman_2017_rituximab')). 18 blood samples per patient",
      "(cycles 1-7: peak and trough serum concentrations; cycle 8: peak plus",
      "1, 3, and 6 months post-infusion). Five nonlinear PK models were compared",
      "by OFV and AIC in NONMEM; Model 5 (Gibiansky QSS TMDD) was selected",
      "(OFV 3522.99, AIC 3546.99). PAGE 29 (2021) abstract 9852 is the sole source."
    )
  )

  ini({
    # Structural 2-compartment PK parameters (Tratensek 2021 PAGE 29 Abstr 9852 Results)
    lcl <- log(0.1766); label("Non-specific linear clearance CL (L/day)")          # PAGE 29 Abstr 9852 Results: CL 0.1766 L/day
    lvc <- log(4.15);   label("Central volume of distribution V1 (L)")             # PAGE 29 Abstr 9852 Results: V1 4.15 L
    lvp <- log(6.96);   label("Peripheral volume of distribution V2 (L)")          # PAGE 29 Abstr 9852 Results: V2 6.96 L
    lq  <- log(1.279);  label("Inter-compartmental clearance Q (L/day)")           # PAGE 29 Abstr 9852 Results: Q 1.279 L/day

    # QSS TMDD parameters (Gibiansky et al. 2008 / 2009; Tratensek 2021 Results)
    # Note: kdeg = 5736 1/day and Kss = 3.81e-4 nmol/L are encoded verbatim as
    # printed in the abstract; see vignette Errata for identifiability notes.
    lksyn <- log(4.656);    label("Target (CD20) zero-order synthesis rate constant ksyn at PFS_EVENT = 0 (nmol/L/day)") # PAGE 29 Abstr 9852 Results: ksyn 4.656 nmol/(L*day)
    lkdeg <- log(5736);     label("Free-target first-order degradation rate constant kdeg (1/day)")                      # PAGE 29 Abstr 9852 Results: kdeg 5736 1/day (as printed)
    lkss  <- log(3.81e-4);  label("Quasi-steady-state constant Kss (nmol/L)")                                            # PAGE 29 Abstr 9852 Results: Kss 3.81e-4 nmol/L
    lkint <- log(1.682e-2); label("Drug-target complex internalization rate constant kint (1/day)")                      # PAGE 29 Abstr 9852 Results: kint 1.682e-2 1/day

    # Covariate effect: disease progression during follow-up on ksyn (p = 0.026)
    cov_pfs_event_ksyn <- 0.637; label("Proportional increase in ksyn for patients with disease progression during follow-up (fraction)") # PAGE 29 Abstr 9852 Results: ksyn 63.7% higher with disease progression (p=0.026)

    # Inter-individual variability: abstract reports IIV on CL, V1, and ksyn
    # without numeric variances; encoded as fixed(0) rather than placeholder values.
    etalcl   ~ fixed(0) # PAGE 29 Abstr 9852 Results: IIV on CL included, variance not reported in abstract
    etalvc   ~ fixed(0) # PAGE 29 Abstr 9852 Results: IIV on V1 included, variance not reported in abstract
    etalksyn ~ fixed(0) # PAGE 29 Abstr 9852 Results: IIV on ksyn included, variance not reported in abstract

    # Residual variability: abstract reports combined additive + proportional
    # error without numeric estimates; encoded as fixed(0) rather than placeholders.
    addSd  <- fixed(0); label("Additive residual error; value not reported in abstract (nmol/L)")      # PAGE 29 Abstr 9852 Results: combined additive + proportional error, value not reported
    propSd <- fixed(0); label("Proportional residual error; value not reported in abstract (fraction)") # PAGE 29 Abstr 9852 Results: combined additive + proportional error, value not reported
  })

  model({
    # Individual parameters
    cl   <- exp(lcl + etalcl)
    vc   <- exp(lvc + etalvc)
    vp   <- exp(lvp)
    q    <- exp(lq)
    ksyn <- exp(lksyn + etalksyn) * (1 + cov_pfs_event_ksyn * PFS_EVENT)
    kdeg <- exp(lkdeg)
    kss  <- exp(lkss)
    kint <- exp(lkint)

    # Initial condition: drug-free CD20 target steady state (nmol/L)
    target_total(0) <- ksyn / kdeg

    # Quasi-steady-state (QSS) TMDD algebra (Gibiansky et al. 2008 Eq. 7).
    # central holds total (free + CD20-bound) rituximab amount (nmol);
    # total_target holds total (free + rituximab-bound) CD20 concentration (nmol/L).
    Cc_total  <- central / vc
    disc  <- Cc_total - target_total - kss
    Cc_unbound <- 0.5 * (disc + sqrt(disc * disc + 4 * kss * Cc_total))
    cplx  <- target_total * Cc_unbound / (kss + Cc_unbound)

    # Two-compartment IV disposition with QSS target-mediated elimination.
    # Linear non-specific CL and peripheral distribution act on free rituximab;
    # the rituximab-CD20 complex is eliminated at rate kint.
    d/dt(central)      <- -cl * Cc_unbound - q * Cc_unbound + q * (peripheral1 / vp) - kint * cplx * vc
    d/dt(peripheral1)  <-  q * Cc_unbound - q * (peripheral1 / vp)
    d/dt(target_total) <-  ksyn - kdeg * (target_total - cplx) - kint * cplx

    # Observation: free serum rituximab concentration (nmol/L).
    # CD20 is membrane-bound on B cells and serum samples in the underlying
    # Rozman 2017 study were assayed by anti-idiotype ELISA; cfree also matches
    # the Gibiansky 2008 QSS observation C and yields lower free exposure when
    # ksyn is 63.7% higher in progressors.
    Cc <- Cc_unbound
    Cc ~ add(addSd) + prop(propSd)
  })
}
