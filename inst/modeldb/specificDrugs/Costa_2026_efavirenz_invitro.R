Costa_2026_efavirenz_invitro <- function() {
  description <- paste(
    "In vitro (Hep3B human hepatoma cell line).",
    "Sigmoidal Hill-Emax concentration-response model for efavirenz-induced",
    "mitochondrial oxidative stress, measured as MitoSOX fluorescence",
    "(% of vehicle control) at 24 h. The structural model is",
    "E(C) = E0 + (Emax - E0) * C^hill / (EC50^hill + C^hill),",
    "where E0 is the vehicle-normalised baseline (fixed at 100%), Emax is the",
    "C -> Inf asymptote of E(C), and C is the nominal efavirenz concentration",
    "in the culture medium (uM). It was fitted by Costa et al. to four nominal",
    "concentrations (0, 10, 25, 50 uM) digitised from the 24 h panel of",
    "Apostolova et al. 2010. EC50 was FIXED at the prespecified reference",
    "value of 15 uM on the nominal-concentration axis (the four-point dataset",
    "cannot identify it); Emax (289.9%) and the Hill coefficient (3.05) were",
    "estimated by weighted nonlinear least squares with EC50 held fixed.",
    "On the free-drug axis the paper adopts an fu,vitro-corrected EC50 of",
    "0.324 uM (= 15 uM * fu,vitro, fu,vitro = 2.16% via the Kalvass-Maurer",
    "dilution correction); because the Hill-Emax form is invariant to linear",
    "rescaling of the concentration axis, Emax and the Hill coefficient are",
    "unchanged by that correction. The GastroPlus whole-body PBPK model that",
    "supplies the in-vivo efavirenz exposure in the paper is a proprietary",
    "platform model (ODEs and physiology not published; compound parameters",
    "inherited from an off-disk Simulation Plus MIDD report and the authors'",
    "prior Costa 2024 study) and is NOT reproducible here; only this in-vitro",
    "pharmacodynamic surface is carried. See the validation vignette.",
    sep = " "
  )

  reference <- paste(
    "Costa B, Gouveia MJ, Vale N, de Lima Benzi JR.",
    "Integrating PBPK Simulation and In Vitro Pharmacodynamics to Model",
    "Efavirenz-Associated Hepatic Oxidative Stress in Pregnancy.",
    "Pharmaceutics. 2026;18(10):1253. doi:10.3390/pharmaceutics18101253.",
    "Hill-Emax parameters from Section 3.1 (Emax 289.9%, Hill 3.05) and",
    "Sections 2.4 / 2.6 (fixed EC50 15 uM nominal, 0.324 uM fu,vitro-corrected;",
    "E0 fixed at 100%). Concentration-response data from Table 2 (24 h column),",
    "digitised by Costa et al. from panel A of Figure 4 of",
    "Apostolova N, Gomez-Sucerquia L, Moran A, Alvarez A, Blas-Garcia A,",
    "Esplugues JV. Enhanced Oxidative Stress and Increased Mitochondrial Mass",
    "during Efavirenz-induced Apoptosis in Human Hepatic Cells.",
    "Br J Pharmacol. 2010;160(8):2069-2084.",
    "doi:10.1111/j.1476-5381.2010.00866.x.",
    sep = " "
  )

  vignette <- "Costa_2026_efavirenz_oxidative_stress"

  units <- list(
    time = "h",
    dosing = "(none; static in vitro concentration-response model driven by an external efavirenz concentration covariate CP_EFAVIRENZ_UM in uM)",
    concentration = "(output mitosox is MitoSOX fluorescence as % of vehicle control; the driving covariate CP_EFAVIRENZ_UM is the nominal efavirenz concentration in the culture medium in uM)"
  )

  covariateData <- list(
    CP_EFAVIRENZ_UM = list(
      description = "Nominal efavirenz concentration in the Hep3B culture medium, supplied as a covariate driving the concentration-response. In this in-vitro model the column carries a culture-medium concentration rather than a plasma concentration, but the quantity and units (uM) are identical.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Costa 2026 Table 2 / Apostolova 2010: MitoSOX measured at nominal EFV concentrations 0, 10, 25 and 50 uM.",
        "Set to 0 for the vehicle-control condition, at which the model returns E0 = 100% by construction.",
        "This file uses the NOMINAL concentration axis, matching the fitted EC50 of 15 uM.",
        "The assay medium contained 10% foetal calf serum; applying the Kalvass-Maurer dilution correction (dilution factor D = 10, fu,p = 0.22%) gives fu,vitro = 2.16%, so the free concentrations are 0.0216 * nominal (0.216, 0.54 and 1.08 uM) and the fu,vitro-corrected EC50 is 0.324 uM (Section 2.6). To drive the model on the free-drug axis instead, supply free concentrations and rebuild with EC50 = 0.324 uM; Emax and the Hill coefficient are unchanged.",
        "Efavirenz molecular weight 315.67 g/mol (Section 2.2) converts a mass concentration in ug/mL to uM.",
        "Units: uM."
      ),
      source_name = "nominal EFV concentration (uM)"
    )
  )

  population <- list(
    species = "in vitro (Hep3B human hepatoma cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Not applicable -- Hep3B human hepatoma (hepatocellular carcinoma) cells in culture.",
    dose_range = "Nominal efavirenz concentrations 0, 10, 25 and 50 uM in assay medium containing 10% foetal calf serum.",
    regions = NA_character_,
    notes = paste(
      "Pharmacodynamic endpoint: MitoSOX fluorescence (% of vehicle control), a surrogate for mitochondrial superoxide (reactive oxygen species) production; fluorescence normalised to the vehicle control establishes a baseline of 100%.",
      "The concentration-response data were originally generated by Apostolova et al. 2010 in Hep3B cells and read at 1 h, 6 h and 24 h; Costa et al. digitised the three-timepoint means (Table 2) with WebPlotDigitizer and used SEM estimates as fitting weights.",
      "The 24 h timepoint was selected as the primary pharmacodynamic anchor (most informative concentration-response shape, most stable fit); only the 24 h fit is carried here.",
      "The dataset has only four concentration levels at 24 h, so EC50, Emax and the Hill coefficient are not jointly identifiable: EC50 was prespecified (not estimated) and the parameters are a working parameterisation rather than uniquely identified biological constants (Sections 2.4, 3.1).",
      "No between-subject variability and no residual-error model are reported; the fit returns a deterministic curve."
    )
  )

  ini({
    # =====================================================================
    # Sigmoidal Hill-Emax fit to the 24 h Hep3B MitoSOX concentration-
    # response data (Costa 2026 Section 2.4 eq (1); fit in Section 3.1):
    #   E(C) = E0 + (Emax - E0) * C^hill / (EC50^hill + C^hill)
    # =====================================================================

    e0 <- fixed(100)
    label("Baseline MitoSOX fluorescence, vehicle-normalised (%)")
    # Section 2.4: E0 fixed at 100% because all fluorescence was normalised
    # to the vehicle control; vehicle readings were 95.65-104.34% across the
    # three timepoints.

    lemax <- log(289.9)
    label("Log asymptotic maximal MitoSOX fluorescence Emax, the C to Inf limit of E(C) (%)")
    # Section 3.1: Emax = 289.9% from the 24 h weighted NLS fit with EC50
    # fixed at 15 uM. In eq (1) Emax is the C -> Inf asymptote of E(C) (the
    # prose also calls it the 'maximum additional response above baseline',
    # but the equation uses it as the asymptote); the maximal increment above
    # baseline is therefore emax - e0 = 189.9%.

    lec50 <- fixed(log(15))
    label("Log efavirenz concentration producing half-maximal additional response EC50, nominal-concentration axis (uM)")
    # Sections 2.4 / 3.1: EC50 = 15 uM prespecified as the reference working
    # value and held FIXED in the fit (the 4-point data cannot identify it).
    # On the free-drug axis the fu,vitro-corrected value is 0.324 uM
    # (Section 2.6 = 15 * fu,vitro, fu,vitro = 2.16%).

    hill <- 3.05
    label("Hill coefficient (sigmoidicity) of the concentration-response curve (unitless)")
    # Section 3.1: n = 3.05 estimated by weighted NLS with EC50 fixed at 15 uM.

    addSd_mitosox <- fixed(0)
    label("Additive residual error on MitoSOX fluorescence; ZERO - not reported in source (%)")
    # Section 2.4: the curve was fitted to group means by weighted NLS; no
    # residual-error model is reported, so this is fixed at 0 to return the
    # deterministic curve (standing policy on unreported residual error).
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # ===================================================================
    # Direct sigmoidal Hill-Emax concentration-response (Section 2.4 eq 1),
    # driven by the nominal efavirenz concentration in the culture medium.
    # Structural identities asserted in the validation vignette:
    #   E(0)    = E0 = 100%                (vehicle control)
    #   E(EC50) = E0 + (Emax - E0) / 2     (= 194.95% at the reference fit)
    #   E(Inf)  = Emax = 289.9%            (asymptotic maximum)
    # At C = 0, CP_EFAVIRENZ_UM^hill = 0 and the denominator is ec50^hill > 0,
    # so mitosox = e0 with no division by zero.
    # ===================================================================
    mitosox <- e0 + (emax - e0) * CP_EFAVIRENZ_UM^hill /
      (ec50^hill + CP_EFAVIRENZ_UM^hill)

    mitosox ~ add(addSd_mitosox)
  })
}
