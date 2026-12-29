Chu_2025_itraconazole <- function() {
  description <- paste(
    "Joint parent-metabolite population pharmacokinetic model for oral",
    "itraconazole (Sporanox capsules, 200 mg twice daily) and",
    "hydroxyitraconazole in Sudanese adults with eumycetoma (Chu 2025,",
    "NCT03086226): first-order absorption into a one-compartment",
    "itraconazole disposition, complete conversion (Fm = 1) to a",
    "one-compartment hydroxyitraconazole disposition, and autoinhibition of",
    "the itraconazole-to-hydroxyitraconazole clearance by the summed",
    "itraconazole plus hydroxyitraconazole concentration (Imax fixed to 1,",
    "IC50 19.3 mg/L). Clearances and volumes are allometrically scaled to",
    "70 kg (exponents fixed to 0.75 and 1). Between-subject variability on",
    "itraconazole clearance and volume and on hydroxyitraconazole clearance,",
    "between-occasion variability on bioavailability, and proportional",
    "residual error for each analyte."
  )
  reference <- paste(
    "Chu WY, Fahal AH, Ahmed ES, Bakhiet SM, Bakhiet OE, Fahal LA, Mohamed AA,",
    "Mohamedelamin ESW, Bahar MEN, Attalla HY, Siddig EE, Mhmoud NA, Musa AM,",
    "Oyieko P, Egondi T, Bruggemann RJ, Hata K, Strub-Wourgaft N, Alves F,",
    "Nyaoke BA, Zijlstra EE, Dorlo TPC.",
    "Pharmacokinetics and Pharmacodynamics of Fosravuconazole, Itraconazole,",
    "and Hydroxyitraconazole in Sudanese Patients With Eumycetoma.",
    "J Infect Dis. 2025;232(3):e518-e528.",
    "doi:10.1093/infdis/jiaf279",
    sep = " "
  )
  vignette <- "Chu_2025_eumycetoma"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CLp and CLm (exponent 0.75) and of Vp and Vm (exponent 1), normalised to 70 kg (Chu 2025 Methods, Population Pharmacokinetic Analysis; Table 2 footnote b).",
      source_name = "body weight"
    ),
    OCC = list(
      description = "Integer occasion index for between-occasion variability on bioavailability.",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the between-occasion random effect",
      notes = "Chu 2025 Methods: 'each sampling day considered as a separate occasion'. Consumed by the ini() nesting 'etaiov_lfdepot ~ ... | OCC', not by a model() expression. rxode2 draws one occasion effect per subject and occasion only when at least one subject carries two or more OCC levels.",
      source_name = "occasion (sampling day)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "itraconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "itraconazole", units = "mg", specimen = "plasma", verified = TRUE),
    central_ohi = list(analyte = "hydroxyitraconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_median = "22.0 years (IQR 19.0-27.0)",
    weight_median = "67.0 kg (IQR 51.0-72.0)",
    sex_female_pct = 30.8,
    race_ethnicity = "Sudanese (single-centre trial in Sudan; race not tabulated)",
    disease_state = "Eumycetoma (small-to-medium lesions requiring surgery, mostly Madurella mycetomatis)",
    dose_range = "Oral itraconazole (Sporanox capsules) 200 mg twice daily (400 mg/day) for 12 months, with a full meal; surgery at month 6",
    regions = "Sudan (Mycetoma Research Centre, Soba University Hospital, Khartoum)",
    notes = "Itraconazole arm of the per-protocol population of the randomised double-blind NCT03086226 trial (Chu 2025 Table 1; 9/13 male). 175 itraconazole and 180 hydroxyitraconazole concentrations; 2 of each below the LLOQ (0.05 mg/L) were excluded."
  )

  ini({
    # Structural parameters, 70 kg reference (Chu 2025 Table 2,
    # 'Itraconazole and hydroxyitraconazole' block). All clearances and
    # volumes are relative to F and Fm, both assumed 1 (Methods; Table 2
    # footnote). The paper's 'Vp' is the itraconazole central volume.
    lka <- log(0.00376); label("First-order absorption rate constant (1/h)") # Table 2: ka 0.00376 1/h (95% CI .00328-.00429)
    lcl <- log(10.7); label("Itraconazole clearance to hydroxyitraconazole (CLp) at 70 kg (L/h)") # Table 2: CLp 10.7 L/h (95% CI 9.25-12.7)
    lvc <- log(25.5); label("Itraconazole volume of distribution (Vp) at 70 kg (L)") # Table 2: Vp 25.5 L (95% CI 13.6-43.1)
    lcl_ohi <- log(5.16); label("Hydroxyitraconazole clearance (CLm) at 70 kg (L/h)") # Table 2: CLm 5.16 L/h (95% CI 4.56-5.91)
    lvc_ohi <- log(4.85); label("Hydroxyitraconazole volume of distribution (Vm) at 70 kg (L)") # Table 2: Vm 4.85 L (95% CI 2.09-8.06)
    lfdepot <- fixed(log(1)); label("Relative bioavailability of itraconazole (fraction)") # Methods: 'Relative bioavailability (F) ... were assumed to be 1'

    # Autoinhibition of CLp by itraconazole + hydroxyitraconazole
    # (Figure 2B: Inhibition = Emax * C / (EC50 + C), C = C_ITZ + C_OH-ITZ).
    limax <- fixed(log(1)); label("Maximum fractional autoinhibition of itraconazole clearance (fraction)") # Table 2: Emax 1 (fixed)
    lic50 <- log(19.3); label("Itraconazole plus hydroxyitraconazole concentration at 50% of maximum autoinhibition (mg/L)") # Table 2: EC50 19.3 mg/L (95% CI 13.6-24.2)

    # Allometric exponents, fixed a priori (Methods; Table 2 footnote b).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CLp and CLm (unitless)") # Methods: 'Fixed power exponents of 0.75 and 1 were applied to CL and Vd parameters'
    cov_wt_vc <- fixed(1); label("Allometric exponent on Vp and Vm (unitless)") # Methods: 'Fixed power exponents of 0.75 and 1 were applied to CL and Vd parameters'

    # IIV / IOV: Table 2 reports CV% = sqrt(exp(omega^2) - 1), so
    # omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.139^2) # Table 2: BSV in CLp 13.9 CV% (95% CI 8.9-19.3)
    etalvc ~ log(1 + 1.22^2) # Table 2: BSV in Vp 122 CV% (95% CI 74.5-221)
    etalcl_ohi ~ log(1 + 0.191^2) # Table 2: BSV in CLm 19.1 CV% (95% CI 10.9-26.1)
    # A nested variance must be a literal: rxode2 drops a function call such as
    # log() from a `| OCC` variance (log(1 + 0.342^2) would be stored as 1 + 0.342^2).
    etaiov_lfdepot ~ 0.110614 | OCC # = log(1 + 0.342^2); Table 2: BOV in F 34.2 CV% (95% CI 28.6-41.5); one occasion per sampling day

    propSd <- 0.216; label("Proportional residual error, itraconazole (fraction)") # Table 2: Residual proportional error, itraconazole 21.6 CV% (95% CI 19-24.8)
    propSd_ohi <- 0.138; label("Proportional residual error, hydroxyitraconazole (fraction)") # Table 2: Residual proportional error, hydroxyitraconazole 13.8 CV% (95% CI 12.1-16.1)
  })

  model({
    ref_wt <- 70
    wt_cl <- (WT / ref_wt)^cov_wt_cl
    wt_v <- (WT / ref_wt)^cov_wt_vc

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    cl_ohi <- exp(lcl_ohi + etalcl_ohi) * wt_cl
    vc_ohi <- exp(lvc_ohi) * wt_v
    imax <- exp(limax)
    ic50 <- exp(lic50)

    Cc <- central / vc
    Cc_ohi <- central_ohi / vc_ohi

    # Autoinhibition driven by the summed parent + metabolite mass
    # concentration (Figure 2B; Results). With Fm = 1 every unit of
    # itraconazole cleared appears as hydroxyitraconazole, so the inhibited
    # clearance both removes parent and forms metabolite.
    c_total <- Cc + Cc_ohi
    autoi <- imax * c_total / (ic50 + c_total)
    kel <- cl * (1 - autoi) / vc
    kel_ohi <- cl_ohi / vc_ohi

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(central_ohi) <- kel * central - kel_ohi * central_ohi

    f(depot) <- exp(lfdepot + etaiov_lfdepot)

    Cc ~ prop(propSd)
    Cc_ohi ~ prop(propSd_ohi)
  })
}
