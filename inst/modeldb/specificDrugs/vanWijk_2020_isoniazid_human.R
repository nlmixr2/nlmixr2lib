vanWijk_2020_isoniazid_human <- function() {
  description <- paste(
    "Translational PK/PD simulation model of oral isoniazid in adults with",
    "pulmonary tuberculosis (van Wijk 2020): the zebrafish-larva",
    "exposure-response relationship for Mycobacterium marinum linked to the",
    "Wilkins 2011 human isoniazid PK model. PK is two-compartment with",
    "first-order absorption, an absorption lag, and fast (21.6 L/h) or slow",
    "(9.70 L/h) eliminator clearance, scaled allometrically on body weight",
    "(exponent 0.75 on clearance, 1 on volumes). The sputum bacterial burden",
    "(CFU/mL) grows exponentially at the zebrafish rate (0.0930 1/h) and",
    "isoniazid inhibits growth linearly with plasma concentration; the",
    "zebrafish slope (0.0723 L/mg) is divided by two translational factors,",
    "the M. tuberculosis to M. marinum MIC ratio (0.2/15) and the ratio of",
    "isoniazid maximal kill rates on fast- versus slow-multiplying bacteria",
    "(22.2/8.55). The inoculum is the zebrafish inoculum mapped to the mean",
    "reported human sputum burden (4888538 CFU/mL). All values are fixed",
    "simulation inputs; nothing was estimated in humans."
  )
  reference <- paste(
    "van Wijk RC, Hu W, Dijkema SM, van den Berg DJ, Liu J, Bahi R,",
    "Verbeek FJ, Simonsson USH, Spaink HP, van der Graaf PH, Krekels EHJ.",
    "Anti-tuberculosis effect of isoniazid scales accurately from zebrafish",
    "to humans. Br J Pharmacol. 2020;177(24):5518-5533.",
    "doi:10.1111/bph.15247.",
    "Model equations and values from the NONMEM simulation code in the",
    "supplementary material ('Model code: Translation to human isoniazid",
    "response'); human PK values from Wilkins JJ et al. Br J Clin Pharmacol.",
    "2011;72(1):51-62, doi:10.1111/j.1365-2125.2011.03940.x."
  )
  vignette <- "vanWijk_2020_isoniazid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    bacteria = list(
      analyte = "Mycobacterium tuberculosis",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference weight 70 kg; (WT/70)^0.75 on both eliminator clearances",
        "and (WT/70)^1 on the central and peripheral volumes, as in the",
        "simulation code. Unlike Wilkins 2011, the simulation code does not",
        "scale the intercompartmental clearance Q on weight."
      ),
      source_name = "WT"
    ),
    MIX_FAST_ELIM = list(
      description = paste(
        "1 = fast isoniazid eliminator (typical CL/F 21.6 L/h at 70 kg),",
        "0 = slow eliminator (9.70 L/h). Time-fixed per subject."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (slow eliminator)",
      notes = paste(
        "Simulation-code column METAB ('METAB is 1 for fast and 0 for slow",
        "metabolizers'); the two classes are the Wilkins 2011 mixture-model",
        "eliminator subpopulations. van Wijk 2020 simulated a 50:50 ratio of",
        "fast and slow eliminators, not the 13.2% fast fraction estimated by",
        "Wilkins 2011."
      ),
      source_name = "METAB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Adults with drug-susceptible pulmonary tuberculosis on isoniazid",
      "monotherapy (simulated); the simulation code treats all subjects as",
      "male and HIV-negative."
    ),
    dose_range = "150, 300 or 450 mg isoniazid orally once daily for 7 days",
    regions = "Simulated; PK model from South African patients (Wilkins 2011)",
    notes = paste(
      "No human data were fitted. van Wijk 2020 simulated 1,000 virtual",
      "patients per dose group with a 50:50 ratio of fast and slow",
      "eliminators and compared the 300 mg predictions with published",
      "early-bactericidal-activity sputum data (Hafner 1997, Johnson 2006,",
      "Li 2010; Figure 7)."
    )
  )

  ini({
    # Human isoniazid PK, carried from Wilkins 2011 via the simulation code
    # $THETA block (all fixed simulation inputs).
    lka <- fixed(log(1.85)); label("Absorption rate constant (1/h)") # Supplement translation code THETA(1) KA = 1.85 h-1 (Wilkins 2011)
    ltlag <- fixed(log(0.180)); label("Absorption lag time (h)") # Supplement translation code THETA(2) ALAG2 = 0.180 h
    lvc <- fixed(log(57.7)); label("Central volume of distribution V2 at 70 kg (L)") # Supplement translation code THETA(3) V2 = 57.7 L
    lvp <- fixed(log(1730)); label("Peripheral volume of distribution V3 at 70 kg (L)") # Supplement translation code THETA(4) V3 = 1730 L
    lq <- fixed(log(3.34)); label("Intercompartmental clearance Q (L/h)") # Supplement translation code THETA(5) Q = 3.34 L/h
    lcl <- fixed(log(9.70)); label("Clearance of slow eliminators at 70 kg (L/h)") # Supplement translation code THETA(6) CLS = 9.70 L/h slow metabolizer
    cov_mix_fast_elim_cl <- fixed(log(21.6 / 9.70)); label("Log ratio of fast- to slow-eliminator clearance (unitless)") # Supplement translation code THETA(7) CLF = 21.6 L/h fast metabolizer; log(21.6/9.70)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on clearance (unitless)") # Supplement translation code CLS/CLF = TV * (WT/70)**0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of weight on volumes (unitless)") # Supplement translation code V2/V3 = TV * (WT/70)**1.00

    # PD, carried from the zebrafish fit (Table 1) via the simulation code.
    lkgrow <- fixed(log(0.093007)); label("Net exponential bacterial growth rate constant kg (1/h)") # Supplement translation code THETA(8) KG = 0.093007 (Table 1 kg = 0.0930 h-1)
    lrbase <- fixed(log(16.276)); label("Zebrafish inoculum INOC before mapping to sputum CFU, as a fluorescent pixel count (unitless)") # Supplement translation code THETA(9) INOC = 16.276 (Table 1 INOC = 16.3)
    lkinhib <- fixed(log(0.07227485)); label("Zebrafish slope of linear growth inhibition, before translational factors (L/mg)") # Supplement translation code THETA(10) SLP = 0.07227485 = 0.0099117 uM-1 / 0.137139 mg/umol

    # IIV (simulation code $OMEGA, variances of exponential etas)
    etaltlag ~ fixed(0.781456) # Supplement translation code OMEGA ALAG2 0.781456, reported CV 88.4%
    etalvc ~ fixed(0.027225) # Supplement translation code OMEGA V2 0.027225, reported CV 16.5%
    etalq ~ fixed(0.866761) # Supplement translation code OMEGA Q 0.866761, reported CV 93.1%
    etalcl ~ fixed(0.033856) # Supplement translation code OMEGA CL 0.033856, reported CV 18.4%, shared by fast and slow clearance
    etalrbase ~ fixed(1.64) # Supplement translation code OMEGA INOC 1.64 (Table 1)
    etalkinhib ~ fixed(0.227) # Supplement translation code OMEGA SLP 0.227 (Table 1)

    # Residual error (simulation code $SIGMA, variances)
    expSd <- fixed(sqrt(0.042025)); label("Additive residual error on log plasma concentration (unitless)") # Supplement translation code SIGMA 0.042025 'additive on natural log scale, sd = 0.205 mg/L'
    addSd_log_cfu <- fixed(sqrt(0.124)); label("Additive residual error on log10 bacterial burden (log10 CFU/mL)") # Supplement translation code SIGMA 0.124 (Table 1 PD residual variance)
  })
  model({
    # PK (Wilkins 2011 as coded in the simulation code)
    ka <- exp(lka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + cov_mix_fast_elim_cl * MIX_FAST_ELIM + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # PD inputs. The zebrafish inoculum is mapped to fluorescence at the time
    # of infection (48 h before the start of treatment, 200 CFU injected)
    # and then scaled so that the typical inoculum equals the mean
    # published human sputum burden of 4888538 CFU/mL.
    kgrow <- exp(lkgrow)
    rbase <- exp(lrbase + etalrbase)
    fl_start <- exp(lrbase) * exp(-48 * kgrow)
    f_fl_cfu <- 200 / fl_start
    cfu_inoc <- exp(lrbase) * f_fl_cfu
    f_inoc_cfu <- 4888538 / cfu_inoc

    # Translational factors (Wicha 2018): MIC of M. tuberculosis (0.2 mg/L)
    # relative to M. marinum (15 mg/L), and the ratio of the maximal
    # isoniazid kill rates on fast- (22.2) and slow-multiplying (8.55)
    # M. tuberculosis (Clewe 2018).
    mic_fac <- 0.2 / 15
    infec_fac <- 22.2 / 8.55
    kinhib <- exp(lkinhib + etalkinhib) / mic_fac / infec_fac

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    Cc <- central / vc
    eff <- kinhib * Cc
    d/dt(bacteria) <- kgrow * bacteria * (1 - eff)
    bacteria(0) <- rbase * f_fl_cfu * f_inoc_cfu

    log_cfu <- log10(bacteria + 0.0001)

    Cc ~ lnorm(expSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
