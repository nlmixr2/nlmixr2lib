Panetta_2010_methotrexate <- function() {
  description <- paste(
    "Mechanistic (QSP) model of plasma methotrexate (MTX) disposition coupled",
    "to the intracellular accumulation and polyglutamation of methotrexate",
    "polyglutamates (MTXPG) in circulating leukemia cells, in 194 children",
    "with newly diagnosed acute lymphoblastic leukemia (ALL) on the St. Jude",
    "Total XV protocol (Panetta 2010). Plasma MTX follows a first-order",
    "two-compartment model (micro-constants k12 / k21); the uncoupled",
    "intracellular submodel carries two states, intracellular MTX (MTXPG1) and",
    "the summed higher polyglutamates MTXPG2-7, driven by the plasma MTX",
    "concentration. Intracellular MTX enters by saturable carrier-mediated",
    "influx (Michaelis-Menten Vmax-in / Km-in via the reduced folate carrier",
    "and ABC transporters) plus first-order passive influx (kp, fixed), leaves",
    "by first-order efflux (keff), is glutamylated to MTXPG2-7 by",
    "folylpolyglutamate synthetase (Michaelis-Menten Vmax-FPGS / Km-FPGS) and",
    "regenerated from MTXPG2-7 by first-order gamma-glutamyl hydrolase (kGGH).",
    "Plasma MTX was estimated per individual by MAP in ADAPT 5 with priors from",
    "prior St. Jude protocols; the intracellular population parameters were",
    "estimated by MCPEM with importance sampling in ADAPT 5, with B- and",
    "T-lineage fit separately. The coupled folate-pathway (de novo purine",
    "synthesis inhibition) submodel of Panetta 2010 is NOT included here: its",
    "enzyme-kinetic and inhibition parameters come entirely from Nijhout 2004",
    "and Morrison 1987 (off-disk) and are registered for separate acquisition.",
    "Concentrations and parameters are body-surface-area normalised (per m^2)."
  )
  reference <- paste(
    "Panetta JC, Sparreboom A, Pui CH, Relling MV, Evans WE.",
    "Modeling mechanisms of in vivo variability in methotrexate accumulation",
    "and folate pathway inhibition in acute lymphoblastic leukemia cells.",
    "PLoS Comput Biol. 2010;6(12):e1001019.",
    "doi:10.1371/journal.pcbi.1001019",
    sep = " "
  )
  vignette <- "Panetta_2010_methotrexate"
  units <- list(time = "h", dosing = "umol/m^2", concentration = "uM")

  # What each ODE state holds, in what amount units, in what matrix. The plasma
  # states are BSA-normalised amounts (umol/m^2) so that central / vc is the
  # plasma concentration in uM (Panetta 2010 Eq. 1; V in L/m^2). The
  # intracellular states are per-cell burdens in pmol per 10^9 cells, the unit
  # of the HPLC MTXPG assay (Panetta 2010 Table 2 and Fig. 1B-C).
  paper_specific_parameters <- c("lk_efflux_mtxpg1", "lk_mtxpg27_mtxpg1", "lk_influx_passive")

  compartmentData <- list(
    central = list(analyte = "methotrexate", units = "umol/m^2", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methotrexate", units = "umol/m^2", specimen = "plasma", verified = TRUE),
    mtxpg1 = list(
      analyte = "intracellular MTX (MTXPG1)",
      units = "pmol/10^9 cells",
      specimen = "blood cell",
      verified = TRUE
    ),
    mtxpg27 = list(
      analyte = "intracellular MTXPG2-7",
      units = "pmol/10^9 cells",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  # Panetta 2010 reports lineage / ploidy / molecular-subtype and infusion-length
  # DIFFERENCES in the individual parameter estimates (Table 2, Figs. 2-5) but
  # did NOT build a covariate model with estimated coefficients: the comparisons
  # are Kruskal-Wallis / Mann-Whitney tests on individual conditional means. No
  # covariate effect is therefore encoded. The subtype medians are reproduced in
  # the validation vignette as population context.
  covariatesDataExcluded <- list(
    LINEAGE = list(
      description = "ALL lineage (B vs T)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "B lineage",
      notes = "B- and T-lineage ALL were fit as separate population runs (Panetta 2010 Methods, 'Pharmacokinetic Model and Parameter Estimation'). FPGS activity (Vmax-FPGS) was 2.1x higher in B vs T lineage (p<0.0002). Reported as a between-group comparison of individual estimates, not an estimated covariate coefficient, so not encoded as a model covariate."
    ),
    PLOIDY = list(
      description = "ALL chromosomal ploidy (hyperdiploid vs non-hyperdiploid)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "non-hyperdiploid",
      notes = "Net MTX influx was ~2x higher and FPGS activity higher in hyperdiploid vs non-hyperdiploid ALL (Panetta 2010, Figs. 2-3; p<0.0009 / p<0.006). A between-group comparison of individual estimates, not an estimated covariate coefficient."
    ),
    SUBTYPE = list(
      description = "ALL molecular subtype (BHD, BNHD, ETV6-RUNX1, TCF3-PBX1, T)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "BNHD (B lineage non-hyperdiploid)",
      notes = "Per-subtype median parameters are tabulated in Panetta 2010 Table 2 (reproduced in the vignette). The typical values shipped here are the pooled population means from Table S2; the Table 2 subtype medians are descriptive statistics of individual conditional means, not estimated covariate effects."
    ),
    INFUSION_DURATION = list(
      description = "MTX infusion duration (4 vs 24 hours)",
      units = "h",
      type = "categorical",
      reference_category = "24 h",
      notes = "Patients were randomised to 1 g/m^2 MTX over 4 or 24 h. Median plasma CL was higher (122.6 vs 108.6 mL/min/m^2, p<0.001) and MTX efflux higher / net influx lower in the 24 h arm (Panetta 2010 Results). The infusion duration is set in the dosing event table (it is a schedule, not a model covariate); the reported group differences in the per-individual estimates are not encoded as coefficients."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 194L,
    n_studies = 1L,
    age_range = "Children with newly diagnosed ALL (St. Jude Total XV protocol, enrolled 2000-2007).",
    weight_range = NA_character_,
    sex_female_pct = 47.4,
    race_ethnicity = "Caucasian 79%, African American 15%, Asian 2%, Other 3% (self-declared; Table S1).",
    disease_state = "Newly diagnosed acute lymphoblastic leukemia (ALL). Lineage/ploidy/molecular subtype: B-lineage hyperdiploid 31%, B-lineage non-hyperdiploid 27%, t(12;21) ETV6-RUNX1 24%, t(1;19) TCF3-PBX1 7%, T-lineage 11% (Table 1).",
    dose_range = "1 g/m^2 MTX given intravenously over either 24 h or 4 h on the first day of therapy (randomised window therapy). Folate-pathway simulations in the paper additionally spanned 100 mg/m^2 to 5 g/m^2.",
    regions = "United States (St. Jude Children's Research Hospital).",
    n_observations = "791 plasma MTX samples and 732 leukemia-cell intracellular MTXPG samples; serial sampling at 1, 4, 24 and 42 h after the start of the MTX infusion.",
    notes = "Of 356 patients on Total XV, the 194 with adequate circulating leukemia cells for intracellular MTXPG quantification are modelled. Plasma MTX estimated by MAP (ADAPT 5) with priors from prior St. Jude protocols; intracellular MTXPG population parameters by MCPEM with importance sampling (ADAPT 5), B- and T-lineage fit separately. Passive influx kp was unidentifiable and fixed to 0.4 /h (White & Mikulecky 1981). The intracellular submodel structure was previously described (Panetta 2002)."
  )

  ini({
    # -----------------------------------------------------------------------
    # Plasma MTX: first-order two-compartment model (Panetta 2010 Eq. 1, first
    # two equations). Panetta 2010 estimated plasma MTX per individual (MAP,
    # ADAPT 5) and reports subtype MEDIANS of the individual conditional means
    # in Table 2 -- there is no population typical-value-plus-IIV plasma model.
    # The typical plasma values here are the B-lineage non-hyperdiploid (BNHD)
    # row of Table 2, the reference subtype used for the population-average fit
    # in Fig. 1B-C. The paper parameterises on CL, V, k12, k21; q and vp are
    # recovered as q = k12 * vc and vp = q / k21 (model() recomputes k12 / k21).
    # No plasma IIV is reported, so no plasma eta is carried.
    # -----------------------------------------------------------------------
    lcl <- log(6.969)   ; label("Plasma MTX clearance, per m^2 (L/h/m^2)")                          # Table 2 BNHD: CL = 116.15 mL/min/m^2 = 116.15*60/1000 L/h/m^2
    lvc <- log(11.19)   ; label("Plasma MTX central volume of distribution, per m^2 (L/m^2)")       # Table 2 BNHD: V = 11.19 L/m^2
    lq  <- log(0.5595)  ; label("Plasma MTX intercompartmental clearance, per m^2 (L/h/m^2)")       # derived q = k12*vc = 0.050 * 11.19; Table 2 BNHD k12 = 0.050 /h
    lvp <- log(5.0864)  ; label("Plasma MTX peripheral volume of distribution, per m^2 (L/m^2)")    # derived vp = q/k21 = 0.5595 / 0.11; Table 2 BNHD k21 = 0.11 /h

    # -----------------------------------------------------------------------
    # Intracellular MTXPG submodel (Panetta 2010 Eq. 1, third and fourth
    # equations). Typical values and IIV are the pooled population estimates
    # over all 194 patients (Table S2), the paper's stated population means.
    # IIV is log-normal; omega^2 = log((CV/100)^2 + 1) from the Table S2 IIV
    # (CV%) column. (The CV-to-variance convention is not stated in the paper;
    # the standard log-normal moment match is assumed -- see vignette Errata.)
    # -----------------------------------------------------------------------
    lvmax_in   <- log(796.7) ; label("Maximum carrier-mediated MTX influx into leukemia cells (pmol/10^9 cells/h)")  # Table S2: Vmax-in population mean = 796.7
    lkm_in     <- log(2.46)  ; label("Plasma MTX concentration at half-maximal influx (uM)")                        # Table S2: Km-in population mean = 2.46
    lk_efflux_mtxpg1      <- log(5.48)  ; label("First-order efflux rate constant of intracellular MTX (1/h)")                 # Table S2: Kefflux population mean = 5.48
    lvmax_fpgs <- log(255.8) ; label("Maximum FPGS glutamylation rate (pmol/10^9 cells/h)")                         # Table S2: Vmax-fpgs population mean = 255.8
    lkm_fpgs   <- log(22.2)  ; label("Intracellular MTXPG1 at half-maximal FPGS activity (pmol/10^9 cells)")        # Table S2: Km-fpgs population mean = 22.2
    lk_mtxpg27_mtxpg1      <- log(0.205) ; label("First-order GGH hydrolysis rate constant of MTXPG2-7 (1/h)")                  # Table S2: Kggh population mean = 0.205
    lk_influx_passive        <- fixed(log(0.4)) ; label("First-order passive MTX influx rate constant (1/h)")                     # Methods: kp unidentifiable, fixed to 0.4 /h (White & Mikulecky 1981)

    etalvmax_in   ~ 0.842551   # Table S2: Vmax-in IIV 115% CV; omega^2 = log(1.15^2 + 1)
    etalkm_in     ~ 1.772268   # Table S2: Km-in IIV 221% CV; omega^2 = log(2.21^2 + 1)
    etalk_efflux_mtxpg1      ~ 1.008918   # Table S2: Kefflux IIV 132% CV; omega^2 = log(1.32^2 + 1)
    etalvmax_fpgs ~ 0.633152   # Table S2: Vmax-fpgs IIV 94% CV; omega^2 = log(0.94^2 + 1)
    etalkm_fpgs   ~ 1.366989   # Table S2: Km-fpgs IIV 171% CV; omega^2 = log(1.71^2 + 1)
    etalk_mtxpg27_mtxpg1      ~ 0.862327   # Table S2: Kggh IIV 117% CV; omega^2 = log(1.17^2 + 1)

    # -----------------------------------------------------------------------
    # Residual error. Panetta 2010 (ADAPT MAP / MCPEM) does not tabulate a
    # residual-error model; these proportional SDs are placeholders that make
    # the model a complete, simulatable nlmixr2 object. Assumed, not
    # paper-derived -- see vignette Errata.
    # -----------------------------------------------------------------------
    propSd       <- fixed(0.2) ; label("Plasma MTX proportional residual SD; assumed, paper did not report residual error (fraction)")
    propSd_Cpg1  <- fixed(0.2) ; label("Intracellular MTXPG1 proportional residual SD; assumed, paper did not report residual error (fraction)")
    propSd_Cpg27 <- fixed(0.2) ; label("Intracellular MTXPG2-7 proportional residual SD; assumed, paper did not report residual error (fraction)")
  })

  model({
    # Plasma MTX two-compartment disposition. Volumes/clearances per m^2 so
    # that Cp = central / vc is the plasma concentration in uM.
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    q   <- exp(lq)
    vp  <- exp(lvp)
    ke  <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intracellular submodel parameters.
    vmax_in   <- exp(lvmax_in + etalvmax_in)
    km_in     <- exp(lkm_in + etalkm_in)
    k_efflux_mtxpg1      <- exp(lk_efflux_mtxpg1 + etalk_efflux_mtxpg1)
    vmax_fpgs <- exp(lvmax_fpgs + etalvmax_fpgs)
    km_fpgs   <- exp(lkm_fpgs + etalkm_fpgs)
    k_mtxpg27_mtxpg1      <- exp(lk_mtxpg27_mtxpg1 + etalk_mtxpg27_mtxpg1)
    k_influx_passive        <- exp(lk_influx_passive)

    # Plasma MTX concentration driving intracellular influx (uM).
    Cp <- central / vc

    # Unit bridge for the passive-influx term: the intracellular states are in
    # pmol per 10^9 cells, so the passive flux kp * Cp (uM/h) is converted with
    # 1 uM = 250 pmol / 10^9 cells, i.e. 250 fL/cell (Panetta 2010 Table 2
    # footnote a; 250 fL/cell * 10^9 cells = 2.5e-4 L, so 1 umol/L = 250 pmol).
    # The carrier-mediated Vmax-in term is already in pmol/10^9 cells/h and
    # needs no conversion.
    conv_um_pmol <- 250

    influx_active  <- vmax_in * Cp / (km_in + Cp)
    influx_passive <- k_influx_passive * Cp * conv_um_pmol
    fpgs           <- vmax_fpgs * mtxpg1 / (km_fpgs + mtxpg1)

    d/dt(central)     <- -(ke + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(mtxpg1)      <- influx_active + influx_passive - k_efflux_mtxpg1 * mtxpg1 - fpgs + k_mtxpg27_mtxpg1 * mtxpg27
    d/dt(mtxpg27)     <- fpgs - k_mtxpg27_mtxpg1 * mtxpg27

    # Observations: plasma MTX (uM, Fig. 1A), intracellular MTXPG1 and MTXPG2-7
    # (pmol/10^9 cells, Fig. 1B-C). Each is an algebraic observable (Cpg1 /
    # Cpg27 alias their state) so a single observation record with dvid = 1
    # returns all three endpoint columns.
    Cc    <- Cp
    Cpg1  <- mtxpg1
    Cpg27 <- mtxpg27

    Cc    ~ prop(propSd)
    Cpg1  ~ prop(propSd_Cpg1)
    Cpg27 ~ prop(propSd_Cpg27)
  })
}
