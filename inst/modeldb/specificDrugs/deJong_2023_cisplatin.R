deJong_2023_cisplatin <- function() {
  description <- paste(
    "Four-compartment population PK model for cisplatin after adjuvant",
    "intraperitoneal (IP) administration of 100 mg/m^2 cisplatin (GOG-172",
    "regimen) in adult women with newly diagnosed stage III ovarian cancer",
    "after primary debulking surgery (de Jong 2023). The IP dose is infused",
    "into the peritoneal cavity (depot_ip, volume VIP) and absorbed",
    "first-order (ka) into the ultrafiltered (unbound) plasma compartment",
    "(central, volume VUF), which distributes to a peripheral compartment",
    "(k12 / k21, paper K24 / K42) and is converted first-order (k23, paper",
    "K23) into a protein-bound plasma compartment (bound, apparent volume",
    "VB/fbp) that is eliminated first-order (kel_bound, paper K30). Peritoneal",
    "ultrafiltered, plasma ultrafiltered and plasma protein-bound cisplatin",
    "were fitted simultaneously; total plasma cisplatin is the sum of the",
    "ultrafiltered and bound concentrations."
  )
  reference <- paste0(
    "de Jong LAW, Lambert M, van Erp NP, de Vries L, Chatelut E, ",
    "Ottevanger PB. Systemic exposure to cisplatin and paclitaxel after ",
    "intraperitoneal chemotherapy in ovarian cancer. Cancer Chemother ",
    "Pharmacol. 2023;91(3):247-256. doi:10.1007/s00280-023-04512-z"
  )
  vignette <- "deJong_2023_cisplatin"

  # bound (protein-bound plasma cisplatin) is a paper-mechanistic state, as in
  # Urien_2004_cisplatin and Royer_2011_cisplatin. Its concentration uses the
  # apparent volume VB/fbp: fbp (the fraction of ultrafiltered cisplatin
  # eliminated by protein binding) was not identifiable separately, so all
  # ultrafiltered elimination is routed through k23 and the unidentified
  # fraction is absorbed into the apparent bound volume (de Jong 2023 Results
  # 'Pharmacokinetics of ultrafiltered cisplatin' and Supplementary Fig S1).
  paper_specific_compartments <- c("bound")

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot_ip"

  compartmentData <- list(
    depot_ip = list(
      analyte = "cisplatin (ultrafiltered)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "cisplatin (ultrafiltered)", units = "mg", specimen = "plasma", verified = TRUE),
    bound = list(analyte = "cisplatin (protein-bound)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cisplatin (ultrafiltered)", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    n_observations = "147 cisplatin concentrations (6 peritoneal ultrafiltered, 71 plasma ultrafiltered, 70 plasma protein-bound)",
    age_range = "35-60 years (median 50)",
    weight_range = "57-116 kg (median 67)",
    height_range = "157-188 cm (median 169)",
    bmi_range = "20.2-39.7 kg/m^2 (median 24.7)",
    bsa_range = "1.63-2.35 m^2 (median 1.76; Mosteller formula)",
    sex_female_pct = 100,
    disease_state = "Newly diagnosed FIGO stage III (IIIb n = 2, IIIc n = 9) epithelial ovarian, fallopian tube or primary peritoneal cancer after optimal or complete primary debulking surgery (residual disease <= 1 cm); WHO performance status 0 (n = 10) or 1 (n = 1).",
    dose_range = "Cisplatin 100 mg/m^2 intraperitoneally on day 2 of a 21-day GOG-172 cycle (absolute doses 160-240 mg, geometric mean 185 mg), in 1000 mL 0.9% NaCl preceded and followed by 500 mL NaCl flushes; IP infusion time 43-73 min (geometric mean 55 min). Also received IV paclitaxel 135 mg/m^2 over 16 h on day 1 and IP paclitaxel 60 mg/m^2 on day 8.",
    regions = "Netherlands (Radboud University Medical Center, Nijmegen)",
    notes = "Pharmacokinetic sampling in cycle 1 only: plasma before and 0.25, 0.5, 1, 2, 4, 8, 16 and 24 h after the end of the IP infusion; one peritoneal fluid sample at the end of the infusion (available from 6 patients). Ultrafiltrate by Centrifree; cisplatin by flameless atomic absorption spectroscopy. NONMEM 7.4.1, FOCE-I. Trial NCT02861872. Paclitaxel data were too sparse for a model."
  )

  ini({
    lka_ip <- log(0.64); label("Absorption rate constant from the peritoneal cavity Ka (1/h)") # Supplementary Table S1: Ka = 0.64 h-1 (RSE 14.2%)
    lv_peritoneum <- log(2.26); label("Peritoneal volume VIP (L)") # Supplementary Table S1: VIP = 2.26 L (RSE 7.3%)
    lvc <- log(27.2); label("Ultrafiltered plasma (central) volume VUF (L)") # Supplementary Table S1: VUF = 27.2 L (RSE 17.1%)
    lv_bound <- log(20.3); label("Apparent protein-bound plasma volume VB/fbp (L)") # Supplementary Table S1: VB/fbp = 20.3 L (RSE 14.2%)
    lk12 <- log(0.406); label("Central-to-peripheral rate constant; paper K24 (1/h)") # Supplementary Table S1: K24 = 0.406 h-1 (RSE 29.6%)
    lk21 <- log(0.0263); label("Peripheral-to-central rate constant; paper K42 (1/h)") # Supplementary Table S1: K42 = 0.0263 h-1 (RSE 41.4%)
    lk_central_bound <- log(0.394); label("Ultrafiltered-to-protein-bound conversion rate constant; paper K23 (1/h)") # Supplementary Table S1: K23 = 0.394 h-1 (RSE 9.4%)
    lkel_bound <- log(0.033); label("Elimination rate constant of protein-bound cisplatin; paper K30 (1/h)") # Supplementary Table S1: K30 = 0.033 h-1 (RSE 17.7%)

    etalka_ip ~ 0.05829 # log(1 + 0.245^2); Supplementary Table S1: IIV Ka = 24.5% (RSE 31.6%, shrinkage 12.2%)
    etalk12 ~ 0.11930 # log(1 + 0.356^2); Supplementary Table S1: IIV K24 = 35.6% (RSE 28.5%, shrinkage 13.4%)
    etalk21 ~ 0.00825 # log(1 + 0.091^2); Supplementary Table S1: IIV K42 = 9.1% (RSE 68.4%, shrinkage 67.8%)
    etalk_central_bound ~ 0.004088 # log(1 + 0.064^2); Supplementary Table S1: IIV K23 = 6.4% (RSE 63.4%, shrinkage 60.4%)
    etalv_bound ~ 0.03259 # log(1 + 0.182^2); Supplementary Table S1: IIV VB/fbp = 18.2% (RSE 33.1%, shrinkage 17.6%)

    propSd_Cip <- 0.142; label("Proportional residual error, peritoneal ultrafiltered cisplatin (fraction)") # Supplementary Table S1: epsilon peritoneal = 14.2% (RSE 64.4%)
    propSd <- 0.292; label("Proportional residual error, plasma ultrafiltered cisplatin (fraction)") # Supplementary Table S1: epsilon UF plasma = 29.2% (RSE 31.2%)
    propSd_Cc_bound <- 0.261; label("Proportional residual error, plasma protein-bound cisplatin (fraction)") # Supplementary Table S1: epsilon bound plasma = 26.1% (RSE 23.5%)
  })

  model({
    # IIV was fixed to zero for VIP, VUF and K30 (de Jong 2023 Results).
    ka_ip <- exp(lka_ip + etalka_ip)
    v_peritoneum <- exp(lv_peritoneum)
    vc <- exp(lvc)
    v_bound <- exp(lv_bound + etalv_bound)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_bound <- exp(lk_central_bound + etalk_central_bound)
    kel_bound <- exp(lkel_bound)

    # Supplementary Fig S1: VIP -Ka-> VUF <-K24/K42-> peripheral; VUF -K23->
    # VB/fbp -K30->. All elimination of ultrafiltered cisplatin is through K23.
    d/dt(depot_ip) <- -ka_ip * depot_ip
    d/dt(central) <- ka_ip * depot_ip - (k12 + k_central_bound) * central + k21 * peripheral1
    d/dt(bound) <- k_central_bound * central - kel_bound * bound
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cip <- depot_ip / v_peritoneum
    Cc <- central / vc
    Cc_bound <- bound / v_bound
    # Total plasma cisplatin (the paper derived the bound observations as
    # total minus ultrafiltered).
    Cc_total <- Cc + Cc_bound

    Cip ~ prop(propSd_Cip)
    Cc ~ prop(propSd)
    Cc_bound ~ prop(propSd_Cc_bound)
  })
}
