Kane_2022_posaconazole <- function() {
  description <- "One-compartment population PK model with first-order absorption and saturable (Michaelis-Menten) clearance for intravenous, delayed-release tablet and oral suspension posaconazole in immunocompromised children, fitted to routine therapeutic drug monitoring data (Kane 2022 PAGE poster). Clearance CL = CLmax * Km / (Km + C) with CLmax, Km, V and the formulation-specific ka fixed from adult data; allometric weight scaling fixed a priori (exponent 0.75 on CLmax, 1 on V) centred on 70 kg; alanine aminotransferase power effect on CLmax. Intravenous doses are the bioavailability reference; tablet F estimated; suspension F = 1 - D/(D + D50) with D the dose per body surface area (mg/m^2), reduced by 31 percent with a concomitant proton pump inhibitor. Exponential IIV on CLmax (estimated) and V (fixed); combined additive plus proportional residual error."
  reference <- "Kane Z, Cheng I, McGarrity O, Chiesa R, Klein N, Cortina-Borja M, Standing J, Gastine S. Model based estimation of posaconazole tablet and suspension oral bioavailability using real world electronic health record (EHR) and therapeutic drug monitoring (TDM) data in children. PAGE 30 (2022) Abstr 10195 [www.page-meeting.org/?abstract=10195]."
  vignette <- "Kane_2022_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling included a priori, centred on 70 kg: CL_i = CL_std * (WT/70)^0.75 and V_i = V_std * (WT/70) (poster, equation box beside 'Run 1: Base Model'). No weight scaling on ka (WT on Ka was tested and not retained, poster Table 1 run 10). Cohort median 19.5 kg (range 4.3-86 kg; abstract Results).",
      source_name = "WT"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Divides the administered suspension amount to give the dose per body surface area D (mg/m^2) in F_sus = 1 - D/(D + D50) (poster Table 1 header; Table 2 'D50 SUS (mg/BSA)'; Figure 4C x-axis 'Suspension Dose (mg/m^2)'). The BSA formula used to build the dataset is not stated in the abstract or poster.",
      source_name = "BSA"
    ),
    FORM_TABLET = list(
      description = "Formulation of an oral posaconazole dose (1 = gastro-resistant delayed-release tablet, 0 = oral suspension)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral suspension; 70 percent of plasma levels followed a suspension dose)",
      notes = "Per-dose-record indicator, read only for doses into depot. Selects the fixed ka (tablet 0.59 1/h, suspension 0.2 1/h) and the bioavailability (tablet F estimated 0.8; suspension F dose- and PPI-dependent). Intravenous doses go into central and do not read this column. The poster codes formulation 1 = IV, 2 = DRT (tablet), 3 = SUS (Figure 3 caption).",
      source_name = "FORM"
    ),
    DOSE_POSACONAZOLE_MG = list(
      description = "Posaconazole amount of the current administration (mg)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-administration amount, divided by BSA inside the model to give the dose in mg/m^2 that enters the suspension bioavailability F_sus = 1 - D/(D + D50) (poster Table 1 header). The poster does not say whether D is the amount of one administration or a daily total; the per-administration reading follows the same group's Boonsathorn 2019 control stream (IF(AMT>0) DOSE = AMT). Only read on suspension dose records. Place this column AFTER the event columns (id, time, evid, amt, cmt) in a data frame passed to rxSolve().",
      source_name = "DOSE"
    ),
    CONMED_PPI = list(
      description = "Concomitant proton pump inhibitor (1 = on a PPI, 0 = not on a PPI)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on a PPI)",
      notes = "Time-varying: 69 percent of plasma levels were collected during periods of PPI administration (abstract Results; poster 'PPI 69%'). Acts on suspension bioavailability only, as the multiplier (1 + cov_conmed_ppi_fdepot * CONMED_PPI) = 0.69 with cov_conmed_ppi_fdepot = -0.31 (poster Table 2 'FPPI on Fsus' -0.31; Figure 4C 'TVF2 * FPPI' lies 31 percent below TVF2).",
      source_name = "PPI"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CLmax, (ALT / 49)^0.17 (poster Table 1 header 'COV_continuous = (COV_i/COV_median)^theta'; Table 2 'ALT on CLmax' 0.17). The cohort median ALT is not printed; 49 U/L is read from the 'Median ALT (U/L)' reference line of poster Figure 4A (log axis, 48.8 U/L), where the plotted CL equals 6 L/h/70 kg = CLmax/2 at C = Km.",
      source_name = "ALT"
    )
  )

  covariatesDataExcluded <- list(
    AE_DIARRHEA = list(
      description = "Diarrhoea during the sampling period",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diarrhoea)",
      notes = "Tested on suspension F (significant on forward inclusion, p = 0.021) and on CLsat, then removed on backward elimination (poster Table 1 runs 4, 5 and 14; abstract Results). 49 percent of plasma levels were collected during a period of diarrhoea.",
      source_name = "DIAR"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on V and on Km; not significant (poster Table 1 runs 6 and 11).",
      source_name = "ALB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 104L,
    n_observations = 298L,
    n_studies = 1L,
    age_median = "6.2 years (IQR 2.6-10.6)",
    weight_median = "19.5 kg",
    weight_range = "4.3-86 kg",
    disease_state = "Immunocompromised children (stem cell and solid organ transplantation) receiving posaconazole for prophylaxis or treatment of invasive fungal infection",
    dose_range = "Intravenous infusion, gastro-resistant delayed-release tablet or 'old' oral suspension; median 4.47, 5.69 and 9.25 mg/kg per dose for IV, tablet and suspension (poster Figure 3D); median tablet and suspension doses 187 and 227 mg/m^2 (Figure 4B, 4C)",
    regions = "United Kingdom (single specialist paediatric hospital, London)",
    co_medication = "Proton pump inhibitor at 69 percent of plasma levels; diarrhoea at 49 percent",
    notes = "Retrospective analysis of electronic health record and therapeutic drug monitoring data, January 2017 to July/August 2021. 298 plasma levels, IV:tablet:suspension 16:14:70 (47:40:211 levels; 10, 14 and 80 children; poster Figure 3). IV/oral crossover in 7 children and tablet/suspension crossover in 3. 6 percent of levels below the limit of quantification (M3 method). Formulation-specific median age 9.66, 13.78 and 4.73 years and median weight 34.95, 43.95 and 16.15 kg for IV, tablet and suspension (Figure 3A, 3B). NONMEM 7.4 FOCEI."
  )

  ini({
    # Disposition -- fixed from scaled adult data (poster Methods 'CL, V and Ka;
    # fixed based on scaling of prior adult data'); poster Table 2.
    lclmax <- fixed(log(12)); label("Maximum clearance CLmax at C << Km for a 70 kg child at the median ALT (L/h)") # Table 2 'CLmax (L/h/70kg)' 12 (fixed)
    lkm <- fixed(log(2)); label("Concentration at half-maximal clearance Km (mg/L)") # Table 2 'Km (mg/L)' 2 (fixed); poster 'optimised value utilised; 2 mg/L'
    lvc <- fixed(log(250)); label("Volume of distribution for a 70 kg child (L)") # Table 2 'V (L/70kg)' 250 (fixed)
    lka_tablet <- fixed(log(0.59)); label("Absorption rate constant, delayed-release tablet (1/h)") # Table 2 'KaTAB (/hr)' 0.59 (fixed)
    lka_susp <- fixed(log(0.2)); label("Absorption rate constant, oral suspension (1/h)") # Table 2 'KaSUS (/hr)' 0.2 (fixed)

    # Allometric exponents fixed a priori (poster equation box).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CLmax (unitless)") # poster 'CL_i = CL_std x (WT_i/70)^0.75'
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V (unitless)") # poster 'V_i = V_std x (WT_i/70)'

    # Covariate effect on CLmax
    cov_alt_clmax <- 0.17; label("Power exponent of ALT/49 U/L on CLmax (unitless)") # Table 2 'ALT on CLmax' 0.17 (RSE 75.7%)

    # Bioavailability (IV is the reference, F = 1)
    lfdepot_tablet <- log(0.8); label("Bioavailability of the delayed-release tablet (fraction)") # Table 2 'F1 TAB' 0.8 (RSE 22.1%); abstract 0.80
    lfdepot_dose50 <- log(39.04); label("Suspension dose per BSA giving F_sus = 0.5, D50 (mg/m^2)") # Table 2 'D50 SUS (mg/BSA)' 39.04 (RSE 14.1%); abstract 39.0 mg/BSA
    cov_conmed_ppi_fdepot <- -0.31; label("Fractional change in suspension bioavailability with a proton pump inhibitor (unitless)") # Table 2 'FPPI on Fsus' -0.31 (RSE -33.1%)

    # IIV -- poster Table 2 'IIV %CV'; omega^2 = log(1 + CV^2).
    etalclmax ~ 0.20727 # log(1 + 0.48^2); Table 2 'IIV %CV' CLmax 48% (RSE 37.5%)
    etalvc ~ fixed(0.40823) # log(1 + 0.71^2); Table 2 'IIV %CV' V 71%, not estimated (data did not support it)

    # Residual error -- poster Table 2.
    addSd <- 0.41; label("Additive residual error SD (mg/L)") # Table 2 'Add Error (mg/L)' 0.41 (RSE 57.4%)
    propSd <- 0.46; label("Proportional residual error SD (fraction)") # Table 2 'Prop Error (%)' 46 (RSE 28); abstract 43%
  })

  model({
    # Individual parameters, allometry centred on 70 kg; ALT centred on the
    # cohort median read from poster Figure 4A.
    clmax <- exp(lclmax + etalclmax) * (WT / 70)^cov_wt_cl * (ALT / 49)^cov_alt_clmax
    km <- exp(lkm)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka_tablet * FORM_TABLET + lka_susp * (1 - FORM_TABLET))

    # Bioavailability of an oral dose (poster Table 1 header). IV doses into
    # central keep F = 1.
    fdepot_tablet <- exp(lfdepot_tablet)
    fdepot_dose50 <- exp(lfdepot_dose50)
    dose_bsa <- DOSE_POSACONAZOLE_MG / BSA
    f_susp <- (1 - dose_bsa / (dose_bsa + fdepot_dose50)) *
      (1 + cov_conmed_ppi_fdepot * CONMED_PPI)
    f_dose <- fdepot_tablet * FORM_TABLET + f_susp * (1 - FORM_TABLET)

    # Saturable clearance CL = CLmax * Km / (Km + C) (poster Figure 4D).
    Cc <- central / vc
    cl <- clmax * km / (km + Cc)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc
    f(depot) <- f_dose

    Cc ~ add(addSd) + prop(propSd)
  })
}
