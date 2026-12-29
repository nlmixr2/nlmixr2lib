Gunawardana_2023_tenofovir_alafenamide_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment PK model for plasma tenofovir",
    "(TFV) after intravenous tenofovir alafenamide (TAF) or continuous TAF",
    "delivery from subdermal implants, with first-order absorption from the",
    "subcutaneous pocket scaled by an apparent bioavailability, linked to a",
    "peripheral-blood-mononuclear-cell (PBMC) tenofovir-diphosphate (TFV-DP)",
    "pool formed in proportion to the plasma TFV concentration (Vm/Km) and",
    "eliminated first order (Kout). Doses are molar TFV equivalents (umol);",
    "plasma TFV is in umol/L and PBMC TFV-DP in fmol/10^6 cells."
  )
  reference <- paste(
    "Gunawardana M, Remedios-Chan M, Sanchez D, Fanter R, Webster S,",
    "Webster P, Moss JA, Trinh M, Beliveau M, Ramirez CM, Marzinke MA,",
    "Kuo J, Gallay PA, Baum MM. Preclinical Considerations for Long-acting Delivery of",
    "Tenofovir Alafenamide from Subdermal Implants for HIV Pre-exposure",
    "Prophylaxis. Pharm Res. 2023;40(7):1657-1672.",
    "doi:10.1007/s11095-022-03440-6.",
    "Structural model (equations and the PBMC volume) from Gunawardana M,",
    "et al. Fundamental Aspects of Long-acting Tenofovir Alafenamide Delivery",
    "from Subdermal Implants for HIV Prophylaxis. Sci Rep. 2022;12(1):8224.",
    "doi:10.1038/s41598-022-11020-2."
  )
  vignette <- "Gunawardana_2023_tenofovir_alafenamide_dog"
  # Implant release is a zero-order input into the subcutaneous `depot`; an
  # IV dose goes straight into `central`.
  dosing <- c("depot", "central")

  # Results, 'Modeling TAF Implant PK in Beagle Dogs': "The data were converted
  # to molar concentrations"; Figure 8 plots both analytes in umol/L. The
  # upstream Sci Rep 2022 Figure 7 legend: "Dose represents the mass of TFV in
  # the dosing reservoir, based on a molar equivalent from the TAF drug content"
  # and "The fraction of TAF metabolized to TFV is assumed to be 100%". Table V
  # gives every rate per day.
  units <- list(time = "day", dosing = "umol", concentration = "umol/L")

  # Sci Rep 2022 Figure 7: D (dosing reservoir) -> C1 (plasma TFV, V) <-> C2
  # (peripheral, Vp); C1 -> Ccell (PBMC TFV-DP, Vcell) by Vmax/Km, drawn as a
  # dashed (non-mass-removing) arrow. Vcell = 7.55e-7 L per 10^6 cells, so the
  # Ccell amount is an amount per 10^6 cells (see model()).
  compartmentData <- list(
    depot = list(analyte = "tenofovir", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tenofovir", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tenofovir", units = "umol", specimen = "plasma", verified = TRUE),
    pbmc_tfvdp = list(analyte = "tenofovir diphosphate", units = "umol", specimen = "blood cell", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "beagle dog",
    n_subjects = 20L,
    n_studies = 3L,
    weight_range = "8.0-13.9 kg (S14168 implant study); 10.5-11.1 kg (S14161 IV study)",
    sex_female_pct = NA_real_,
    disease_state = "healthy young adult beagle dogs (HIV pre-exposure prophylaxis implant development)",
    dose_range = paste(
      "TAF 1.0 mg/kg as a 30-min IV infusion (S14161, N = 4); one or two",
      "40-mm TAF subdermal implants releasing about 2-3.5 mg/day for 30 days",
      "(S14168, N = 4 single and N = 8 dual); a historical single implant",
      "releasing 1.07 mg/day (2014 study, N = 4)"
    ),
    notes = paste(
      "Methods 'Preclinical Studies' and Table V/VI headers. S14161 and S14168",
      "used female dogs; the sex of the 2014 study (Gunawardana 2015,",
      "doi:10.1128/AAC.00656-15) is not restated, so the overall female",
      "percentage is left NA. Study S15304 (release-rate and tolerability",
      "only) contributed no PK data."
    )
  )

  ini({
    lcl <- log(174); label("Total body clearance of plasma tenofovir Cl (L/day)") # Table V 'Cl' = 174 L/d (CV 11.4%)
    lvc <- log(84.7); label("Central volume of distribution V (L)") # Table V 'V' = 84.7 L (CV 16.5%)
    lq <- log(681); label("Clearance from the second compartment Clp (L/day)") # Table V 'Clp' = 681 L/d (CV 24.7%)
    lvp <- log(534); label("Peripheral volume of distribution Vp (L)") # Table V 'Vp' = 534 L (CV 18.5%)
    # Table V 'MAT' (mean absorption time from the subcutaneous pocket) is
    # printed only as '< 1' min (CV 25.8%). ka = 1/MAT with MAT = 1 min, the
    # printed bound: 1440 /day. Any MAT under a few hours gives
    # indistinguishable profiles under zero-order implant input.
    lka <- log(1440); label("First-order absorption rate from the subcutaneous pocket, 1/MAT (1/day)") # Table V 'MAT' < 1 min; 1/(1 min) = 1440 /day
    lfdepot <- log(3.4); label("Apparent bioavailability of implant TAF relative to IV, overall across studies (unitless)") # Table V 'F' = 3.4 (CV 25.6%)
    lkinf_pbmc <- log(1.7e-4); label("Plasma TFV to PBMC TFV-DP formation clearance Vm/Km per 10^6 cells (L/day)") # Table V 'Vm/Km' = 1.7 x 10^-4 L/d (CV 80.7%)
    lkeff_pbmc <- log(1.84); label("First-order elimination rate of PBMC TFV-DP Kout (1/day)") # Table V 'Kout' = 1.84 /d (CV 77.6%)

    propSd <- 0.746; label("Proportional residual error, plasma TFV (fraction)") # Table V 'Model error, Plasma' = 74.6% (CV 11.1%)
    propSd_Cpbmc_tfvdp <- 1.05; label("Proportional residual error, PBMC TFV-DP (fraction)") # Table V 'Model error, PBMC' = 105% (CV 12.2%)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    kinf_pbmc <- exp(lkinf_pbmc)
    keff_pbmc <- exp(lkeff_pbmc)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Sci Rep 2022 Eq. 1: dC1/dt = F * Ka * D(t) / V - C1 * CL/V - CLp/V * C1
    # + CLp/Vp * C2. F multiplies the absorption flux (not the dose), so the
    # apparent F > 1 of implant delivery scales the input without stretching
    # a rate-defined implant infusion into the depot; IV doses go straight to
    # central with no F. Eq. 2 as printed (dC2/dt = CL/V * C1 + CLp/Vp * C2)
    # is a typesetting slip for the intercompartmental exchange that balances
    # Eq. 1; the balanced form is used.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Sci Rep 2022 Eq. 3: dCcell/dt = Vmax * C1 / Km - Ccell * Kout, with the
    # Vm/Km clearance of Table V (L/d) forming an amount in the PBMC volume
    # Vcell = 7.55e-7 L per 10^6 cells. The state is therefore umol per 10^6
    # cells and the formation does not deplete plasma (dashed arrow in Sci
    # Rep 2022 Figure 7).
    d/dt(pbmc_tfvdp) <- kinf_pbmc * (central / vc) - keff_pbmc * pbmc_tfvdp

    Cc <- central / vc
    # umol per 10^6 cells -> fmol per 10^6 cells, the reporting unit of
    # Table III. (Figure 8 instead plots umol/L using 0.2 uL per 10^6 cells,
    # i.e. fmol/10^6 cells x 5e-3.)
    Cpbmc_tfvdp <- pbmc_tfvdp * 1e9

    Cc ~ prop(propSd)
    Cpbmc_tfvdp ~ prop(propSd_Cpbmc_tfvdp)
  })
}
