
usrinfo = "WIN\\yxu143" # username for ODBC
con = dbConnect(odbc::odbc(), 
                Driver = "SQL Server", 
                Server = "ESMPMDBPR4.win.ad.jhu.edu",
                Database = "COVID_Projection",
                user = usrinfo, 
                Trusted_Connection = "True")  
dbListTables(con)

getdb <- function(this_query){
  rs_odbc = dbSendQuery(con, this_query)
  rs = dbFetch(rs_odbc); dbClearResult(rs_odbc)
  rs %>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
  #con %>% dbSendQuery(this_query) %>% dbFetch %>% dbClearResult %>% as_tibble() %>% clean_names() %>% mutate(osler_id = as.character(osler_id)) %>% return
}


where_to_save = 'S:/COVID_LDA/data/raw_data_from_projection'

meds = getdb('SELECT * FROM Covid_AllMed_Doses WHERE OSLER_ID IN (SELECT OSLER_ID FROM curated_IPEvents)')
outfile = paste0(where_to_save, "/",'meds',".rds")
saveRDS(meds, outfile)

dbDisconnect(con)
#####################################################################
meds = readRDS('S:/COVID_LDA/data/raw_data_from_projection/meds.rds' )

process_med = function(df){
  df %>% 
    mutate(
      no_dose_name = trimws(no_dose_name),
      no_dose_name = sub("ivpb$", "", no_dose_name),
      no_dose_name = sub("ivpb.*", "", no_dose_name),
      no_dose_name = sub("oral (solution|suspension)$", "", no_dose_name),
      no_dose_name = sub("infusion$", "", no_dose_name),
      no_dose_name = sub("iv infusion.*", "", no_dose_name),
      no_dose_name = sub("\\(jhh\\)", "", no_dose_name),
      no_dose_name = sub("regular", "", no_dose_name),
      no_dose_name = sub("vial powder", "", no_dose_name),
      no_dose_name = sub("loading dose.*", "", no_dose_name),
      no_dose_name = sub("powder", "", no_dose_name),
      no_dose_name = sub("autotransfusion", "", no_dose_name),
      no_dose_name = sub("bolus.*", "", no_dose_name),
      no_dose_name = sub("infusion.*", "", no_dose_name),
      no_dose_name = sub("^or ", "", no_dose_name),
      no_dose_name = sub("\\(pf\\)", "", no_dose_name),
      no_dose_name = sub("\\(generic\\)", "", no_dose_name),
      no_dose_name = trimws(no_dose_name),
      no_dose_name = sub("iv$", "", no_dose_name),
      no_dose_name = trimws(sub(" oral$", "", no_dose_name)),
      no_dose_name = ifelse(grepl("placebo", epic_generic_name),
                            paste0(no_dose_name, " or placebo"),
                            no_dose_name),
      no_dose_name = trimws(no_dose_name)
    )
}


########################################
# MEDS
########################################

# start making an attempt at generic medication
meds = meds %>%
  mutate(medication_name = tolower(medication_name),
         epic_generic_name = tolower(epic_generic_name)) %>%
  mutate(epic_generic_name = ifelse(is.na(epic_generic_name),
                                    medication_name,
                                    epic_generic_name)) %>% 
  mutate(
    potential_experimental = 
      grepl("^irb \\d{8}", epic_generic_name) |
      grepl("placebo", epic_generic_name) |
      grepl("^irb \\d{8}", medication_name) |
      grepl("placebo", medication_name),
    epic_generic_name = sub("^irb \\d{8}", "", epic_generic_name),
    epic_generic_name = trimws(epic_generic_name))

# no_dose_name has is split on a digit, which I assume is the start of extraneous stuff
# not fool proof, but gets like 80% the way
meds = meds %>%
  separate(epic_generic_name, sep = "\\d", into = c("no_dose_name", "dose"),
           remove = FALSE, extra = "merge") %>%
  mutate(no_dose_name = trimws(no_dose_name))

# these are the bolus values likely that need to be classified
no_pharm = meds %>% 
  filter(pharm_subclassname == "" | is.na(pharm_subclassname))

# these may need to go out for processing
no_pharm = no_pharm %>% 
  select(medication_name, epic_generic_name, pharm_subclassname,
         no_dose_name) %>% 
  process_med() %>% 
  distinct() %>% 
  arrange(no_dose_name)

#not sure what to do with things like this - Paul

# labeled_meds = read_csv("S:/COVID_DataWranglers/meds_for_amita_labeled.csv")
# no_pharm = no_pharm %>% 
#   select(-pharm_subclassname) %>% 
#   mutate(no_dose_name = ifelse(no_dose_name == "", NA_character_,
#                                no_dose_name))
# aj = anti_join(labeled_meds, no_pharm)
# stopifnot(nrow(aj) <=1)
# aj = anti_join(no_pharm, labeled_meds)
# aj = aj %>%
#   filter(!(
#     grepl("imopenem|meropenem|penicillin|amikacin", no_dose_name) |
#       grepl("ampicillin", no_dose_name) |
#       grepl("vancomycin|gentamicin|cefazolin", no_dose_name) | 
#       grepl("aztreonam|piperacillin", no_dose_name)))
# uaj = sort(unique(aj$no_dose_name))
# stopifnot(length(uaj) <= 27)
# # stopifnot(nrow(aj) == 0)
# no_pharm = left_join(no_pharm, labeled_meds)

meds = meds %>% 
  left_join(no_pharm %>% select(medication_name, epic_generic_name,
                                pharm_subclassname),
            by = c("medication_name", "epic_generic_name"),
            suffix = c("", ".y"))

meds = meds %>% 
  mutate(
    no_dose_name = sub("\\(gs.*", "", no_dose_name),
    no_dose_name = sub("\\(gs.*", "", no_dose_name),
    no_dose_name = sub("\\(pt weight.*", "", no_dose_name),
    no_dose_name = trimws(no_dose_name)
  )

meds = meds %>% 
  mutate(pharm_subclassname = ifelse(
    is.na(pharm_subclassname) | pharm_subclassname == "",
    pharm_subclassname.y,
    pharm_subclassname)) %>% 
  select(-pharm_subclassname.y)

sub_med = function(x, medication_name, no_dose_name, epic_generic_name) {
  grepl(x, medication_name) | 
    grepl(x, no_dose_name) |
    grepl(x, epic_generic_name)
}

# check that what we have in the lookup is the data we're grabbing
# btw - lut means look up table (LUT)
check_name = function(var, drug) {
  names = unique(meds$no_dose_name[var])
  print(names)
  if (!all(names %in% drug)) {
    stop("Not all the one you think")
  }
}

# run all the stripping/processing of the extraneous data
meds = meds %>% 
  mutate(original_no_dose = no_dose_name) %>% 
  process_med() 

# coding things into those classifications we want
meds = meds %>% 
  mutate(
    hydroxy = sub_med("hydroxychloro", medication_name, original_no_dose, epic_generic_name),
    rito = sub_med("ritonavi|kaleetra|lopinavi", medication_name, original_no_dose, epic_generic_name),
    oselt = sub_med("oselt", medication_name, original_no_dose, epic_generic_name),
    remdes = sub_med("remdes", medication_name, original_no_dose, epic_generic_name),
    das181 = sub_med("das ", medication_name, original_no_dose, epic_generic_name),
    tocil = sub_med("tocil", medication_name, original_no_dose, epic_generic_name),
    ritu = sub_med("rituximab", medication_name, original_no_dose, epic_generic_name),
    saril = sub_med("saril", medication_name, original_no_dose, epic_generic_name),
    ibrut = sub_med("ibrut", medication_name, original_no_dose, epic_generic_name),
    barici = sub_med("barici", medication_name, original_no_dose, epic_generic_name),
  )
experiment = unique(meds$no_dose_name[meds$potential_experimental])
stopifnot(all(experiment %in% c("remdesivir", "das",
                                "remdesivir or placebo", "das or placebo")))


# check that the only drugs you grab from the regular expression is a set of specific
# drugs.  Sometimes certain drugs have a methyl or other thing that gets picked up from
# the regular expression that you don't want - like methylprednisolone and prednisolone
# and prednisolone will pick up both
check_name(meds$hydroxy, "hydroxychloroquine")
check_name(meds$rito, c("ritonavir", "lopinavir", "kaleetra"))
check_name(meds$oselt, "oseltamivir")
check_name(meds$remdes, c("remdesivir", "remdesivir or placebo"))
check_name(meds$das181, c("das", "das or placebo"))
check_name(meds$tocil,  "tocilizumab")
check_name(meds$ritu,  "rituximab")
check_name(meds$saril,  "saril") # had no cases
check_name(meds$ibrut,  "ibrutinib")
check_name(meds$barici,  "baricitinib")


# lut is lookup table (LUT)
check_drugs = function(lut, check_var, drop_these = NULL) {
  check_lookup(lut, check_var, drop_these)
  uvar = sort(unique(meds$no_dose_name[check_var]))
  if (!all(uvar %in% lut)) {
    message("these are ones in the data with var=TRUE but not in LOOKUP")
    print(uvar)
    print(setdiff(uvar, lut))
    stop("Not all variables in lookup")
  }
}

check_lookup = function(lut, check_var, drop_these = NULL) {
  meds[check_var,] %>% 
    pull(no_dose_name) %>% 
    unique() %>% 
    sort %>% 
    print()
  in_dose = rowSums(sapply(lut, function(x) {
    grepl(x, meds$no_dose_name)
  })) > 0
  if (!all(in_dose == check_var)) {
    show_meds = meds %>% 
      filter(in_dose & !check_var)
    if (!is.null(drop_these)) {
      show_meds = show_meds %>% 
        filter(!no_dose_name %in% drop_these)
    }
    if (nrow(show_meds) > 0) {
      show_meds %>% 
        select(medication_name, epic_generic_name, no_dose_name, pharm_subclassname) %>% 
        distinct() %>% 
        print()
      stop("Not all drugs with name as in lookup are TRUE for this variable")
    }
  }
}

# ACE inhibitors
meds = meds %>% 
  mutate(
    ace = pharm_subclassname %in% "ACE Inhibitors"
  )
lut = c("captopril", "enalapril maleate", "lisinopril")
check_drugs(lut, check_var = meds$ace)



# ARBs
meds = meds %>% 
  mutate(
    arb = grepl("ARB|ARN|Angiotensin", pharm_subclassname)
  )
check_drugs(
  c("irbesartan", "losartan", "sacubitril", "valsartan"),
  meds$arb)

# Statins
meds = meds %>% 
  mutate(
    statins = grepl("statin", tolower(pharm_subclassname))
  )

lut = c("rosuvastatin", "simvastatin", "atorvastatin", "pravastatin")
check_drugs(lut, check_var = meds$statins)


# antibiotics
meds = meds %>% 
  mutate(
    abx = grepl("antibio", tolower(pharm_subclassname)) | 
      grepl("imipenem|meropenem|penicillin|amikacin", no_dose_name) |
      grepl("ampicillin", no_dose_name) |
      grepl("vancomycin|gentamicin|cefazolin", no_dose_name) | 
      grepl("aztreonam|piperacillin", no_dose_name)
  )
lut =   c("amikacin", "amoxicillin",
          "ampicillin",  "azithromycin", "aztreonam", 
          "cefazolin", "cefdinir", "cefepime", "ceftazidime-avibactam", 
          "ceftriaxone", "cefuroxime axetil", "cephalexin", "ciprofloxacin", 
          "clarithromycin", "clindamycin", "daptomycin", "doxycycline", 
          "ertapenem", 
          "erythromycin ethylsuccinate", "gentamicin", "imipenem-cilastatin", 
          "levofloxacin", "linezolid", "meropenem", "moxifloxacin", 
          "ofloxacin", "oxacillin", "penicillin", "piperacillin", 
          "rifaximin", "tetracycline", "tobramycin", "vancomycin", "vancomyin"
)
lut = c(
  lut, 
  "amikacin in", "amoxicillin-potassium clavulanate", 
  "ampicillin-sulbactam", "doxycycline hyclate", 
  "doxycycline monohydrate", "imipenem-cilastin", 
  "linezolid in", "penicillin g benzathine", "penicillin g pot", 
  "penicillin g potassium", "penicillin v potassium", 
  "piperacillin-tazobactam" )
check_drugs(lut, meds$abx)


# antifungals
meds = meds %>% 
  mutate(
    antifungal = grepl("antifungal", tolower(pharm_subclassname))
  )
lut = c("amphotericin", "clotrimazole", "fluconazole", "isavuconazonium", 
        "micafungin", "miconazole nitrate", "amphotericin b liposome",
        "isavuconazonium sulfate", "terbinafine hcl", 
        "nystatin", "terbinafine", "voriconazole")
check_drugs(lut, meds$antifungal)

# Heparins
meds = meds %>% 
  mutate(
    heparin = grepl("heparin", tolower(pharm_subclassname)) |
      no_dose_name %in% "heparin"
  )
lut = c("enoxaparin", "heparin", "heparin (porcine)", "heparin, porcine")
check_drugs(lut, meds$heparin)


# corticosteriods
lut = c("prednisone", "methylprednisolone",
        "hydrocortisone", "prednisolone", "dexamethasone")

meds = meds %>% 
  mutate(
    cortico = grepl(paste(lut, collapse = "|"), no_dose_name)
    # cortico = grepl("cortico", tolower(pharm_subclassname))
  )
meds = meds %>% 
  mutate(
    cortico = ifelse(no_dose_name %in% "hydrocortisone-acetic acid",
                     FALSE, cortico)
  )

lut = c("hydrocortisone", "dexamethasone", 
        "methylprednisolone", "prednisone",
        "hydrocortisone acetate",  "dexamethasone sodium phosphate", 
        "hydrocortisone sod succinate", 
        "hydrocortisone sodium succinate",
        "methylprednisolone", "methylprednisolone sod succ", 
        "prednisone", "prednisolone acetate")
check_drugs(lut, meds$cortico, drop_these = "hydrocortisone-acetic acid")


run_vars = vars(hydroxy, rito,  oselt,  remdes,
                das181, tocil, ritu, saril, ibrut, barici, ace,
                arb, statins, abx, antifungal, heparin, cortico)
rs = meds %>%
  arrange(osler_id) %>% 
  select(!!!run_vars) %>% 
  as.matrix %>% 
  rowSums()
all(is.logical(rs))
stopifnot(max(rs) <= 1)

n_doses = meds %>% 
  group_by(osler_id) %>% 
  summarise_at(run_vars, sum)


long_meds = n_doses %>%
  gather(med, n_doses, !!!run_vars, factor_key = TRUE)


long_meds = long_meds %>% 
  mutate(
    medication = as.character(med),
    medication = recode(medication,
                        hydroxy = "Hydroxychcloroquine", 
                        rito = "Ritonavir",
                        oselt = "Oseltamivir",
                        remdes = "Remdesivir",
                        das181 = "DAS-181",
                        ritu = "Rituximab",
                        tocil = "Tocilizumab",
                        saril = "Sarilumab",
                        ibrut = "Ibrutinib",
                        barici = "Baricitinib",
                        ace = "ACE inhibitors",
                        arb = 'ARBs',
                        statins = "Statins",
                        abx = "Antibiotics",
                        antifungal = "Antifungals",
                        heparin = "Heparin",
                        cortico = "Corticosteroids"))

write_dataset(n_doses, "full_meds_wide_doses")
write_dataset(long_meds, "full_meds_long_doses")


#################################################################

medname = c("hydroxy", "rito",  "oselt",  "remdes",
            "das181", "tocil", "ritu", "saril", "ibrut", "barici", "ace",
            "arb", "statins", "abx", "antifungal", "heparin", "cortico")

keep = c("osler_id", "mar_taken_time", "no_dose_name", "mar_route", "mar_dose_value",
         "mar_dose_unit", "mar_frequency", "mar_action",
         "potential_experimental", medname)

setDT(meds)
medkeep = meds[, keep, with=F]
write_dataset(medkeep, "full_meds")
