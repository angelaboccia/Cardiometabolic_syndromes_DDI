# =====================================================================================================
# FAERS 2026 · cardiometabolic adverse events of anticancer drugs + drug-drug interactions (Part H) — R replication script (tests)
# Companion of the Colab notebook "FAERS_2026_cardiometabolic_oncology_signals_DDI.ipynb". Each block corresponds to one
# notebook cell (A1 ... H5, G1), recomputes its result in R and compares it with the CSV tables exported by Python,
# printing PASS / FAIL (INFO for stochastic or external steps). Run it AFTER the Python notebook:
#   Sys.setenv(FAERS_BASE = "path/to/faers_inputs", FAERS_OUT = "path/to/faers_results"); source("faers_2026_replication.R")
# Packages: data.table, Matrix, readxl, jsonlite, igraph, dbscan, Rtsne, mclust, ggplot2, httr, scales
#   install.packages(c("data.table","Matrix","readxl","jsonlite","igraph","dbscan","Rtsne","mclust","ggplot2","httr","scales"))
# Memory: one year of FAERS needs ~16-24 GB of RAM in R. Optional: {torch} to train NSG in R (block B2, FAERS_R_TRAIN=1).
# =====================================================================================================

# A1 · setup -------------------------------------------------------------------------------------------
# Run AFTER the Python notebook. BASE = folder of the inputs, OUT = results folder of the Python run.
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(readxl); library(jsonlite); library(igraph); library(dbscan)
  library(Rtsne); library(mclust); library(ggplot2) })
BASE <- Sys.getenv("FAERS_BASE", "faers_inputs")
OUT  <- Sys.getenv("FAERS_OUT", file.path(dirname(normalizePath(BASE)), "faers_results"))
TAB  <- file.path(OUT, "tables"); RFIG <- file.path(OUT, "figures_R"); dir.create(RFIG, showWarnings = FALSE)
CFG  <- fromJSON(file.path(OUT, "run_metadata.json"))$config          # the protocol used by the Python run
SEED <- 42; set.seed(SEED); Z <- CFG$Z
RESULTS <- data.table(cell = character(), check = character(), status = character(), detail = character())
check <- function(cell, what, ok, detail = "") {                       # records and prints PASS / FAIL
  ok <- isTRUE(ok); RESULTS <<- rbind(RESULTS, data.table(cell = cell, check = what, status = if (ok) "PASS" else "FAIL", detail = detail))
  cat(sprintf("[%s] %s · %s %s\n", if (ok) "PASS" else "FAIL", cell, what, detail))
}
info <- function(cell, what, detail = "") {                             # informative comparisons (stochastic or external steps)
  RESULTS <<- rbind(RESULTS, data.table(cell = cell, check = what, status = "INFO", detail = detail)); cat(sprintf("[INFO] %s · %s %s\n", cell, what, detail))
}
same_num <- function(a, b, tol = 1e-6) {                               # equal within a relative tolerance (NA == NA)
  a <- as.numeric(a); b <- as.numeric(b); nn <- (is.na(a) & is.na(b)) | (is.infinite(a) & is.infinite(b) & sign(a) == sign(b))
  all(nn | (is.finite(a) & is.finite(b) & abs(a - b) <= tol * pmax(1, abs(b))))
}
py <- function(name) fread(file.path(TAB, paste0(name, ".csv")), encoding = "UTF-8", na.strings = c("", "NA", "nan"))
cat("R", R.version$major, ".", R.version$minor, " · data.table ", as.character(packageVersion("data.table")), " · OUT = ", OUT, "\n", sep = "")

# A2 · acquisition: the FAERS zips found in BASE must be the files analysed by Python (same MD5) ------
inv  <- py("A2_input_inventory")
ZIPS <- sort(list.files(BASE, pattern = "ascii.*20[0-9]{2}q[1-4].*\\.zip$", ignore.case = TRUE, full.names = TRUE))
md5  <- unname(tools::md5sum(ZIPS))
check("A2", "FAERS zips identical to the Python inventory (MD5)", length(md5) > 0 && setequal(md5, inv[startsWith(item, "FAERS") & md5 != "", md5]),
      paste(basename(ZIPS), collapse = ", "))

# A3 · load DEMO, DRUG, REAC, THER, INDI of every quarter ($-separated, all fields as text) -----------
read_faers <- function(f, cols) {
  x <- fread(f, sep = "$", quote = "", colClasses = "character", encoding = "Latin-1", fill = TRUE, showProgress = FALSE)
  setnames(x, tolower(trimws(names(x)))); x[, intersect(cols, names(x)), with = FALSE]
}
COLS <- list(DEMO = c("primaryid", "caseid", "caseversion", "i_f_code", "event_dt", "init_fda_dt", "fda_dt", "rept_cod", "age", "age_cod",
                      "sex", "occp_cod", "reporter_country"),
             DRUG = c("primaryid", "drug_seq", "role_cod", "drugname", "prod_ai", "dechal", "rechal"), REAC = c("primaryid", "pt"),
             THER = c("primaryid", "dsg_drug_seq", "start_dt"), INDI = c("primaryid", "indi_drug_seq", "indi_pt"))
TABS <- setNames(vector("list", 5), names(COLS)); DELETED <- character(); load_rows <- list()
for (z in ZIPS) {
  dest <- file.path(BASE, "faers_extracted", sub("\\.zip$", "", basename(z)))
  if (!dir.exists(dest)) unzip(z, exdir = dest)
  files <- list.files(dest, recursive = TRUE, full.names = TRUE)
  q <- sub(".*DEMO(\\d\\d)Q(\\d).*", "20\\1Q\\2", toupper(basename(grep("/DEMO[^/]*\\.txt$", files, value = TRUE, ignore.case = TRUE)[1])))
  for (t in names(COLS)) {
    f <- sort(grep(paste0("/", t, "[^/]*\\.txt$"), files, value = TRUE, ignore.case = TRUE))[1]
    x <- read_faers(f, COLS[[t]])[, quarter := q]; load_rows[[paste(q, t)]] <- data.table(quarter = q, table = t, rows = nrow(x))
    TABS[[t]] <- rbind(TABS[[t]], x, fill = TRUE)
  }
  for (f in grep("/DELETE[^/]*\\.txt$", files, value = TRUE, ignore.case = TRUE)) {
    x <- trimws(unlist(strsplit(readLines(f, warn = FALSE), "[[:space:]]+"))); DELETED <- union(DELETED, x[grepl("^[0-9]+$", x)])
  }
}
DEMO <- TABS$DEMO; DRUG <- TABS$DRUG; REAC <- TABS$REAC; THER <- TABS$THER; INDI <- TABS$INDI
r_rows <- dcast(rbindlist(load_rows), quarter ~ table, value.var = "rows"); p_rows <- py("A3_rows_per_quarter")[order(quarter)]
check("A3", "rows loaded per quarter and table", all(sapply(names(COLS), function(t) same_num(r_rows[[t]], p_rows[[t]], 0))),
      paste(capture.output(print(r_rows)), collapse = " | "))

# A4 · deduplication: latest CASEVERSION, then latest FDA_DT, then highest PRIMARYID; deleted cases removed
d0 <- DEMO[!duplicated(primaryid, fromLast = TRUE)]
d0[, cid := trimws(fifelse(is.na(caseid), "", caseid))][cid %in% c("", "0", "nan"), cid := paste0("MISSING_", primaryid)]
d0[, `:=`(v_ = as.numeric(caseversion), dt_ = as.numeric(fda_dt), pid_ = as.numeric(primaryid))]
setorderv(d0, c("cid", "v_", "dt_", "pid_"), na.last = FALSE)            # NA first, as in pandas na_position="first"
DEMO_L <- d0[!duplicated(cid, fromLast = TRUE)]; n_latest <- nrow(DEMO_L)
DEMO_L <- DEMO_L[!caseid %in% DELETED][, c("cid", "v_", "dt_", "pid_") := NULL]
KEEP <- DEMO_L$primaryid
DRUG_L <- unique(DRUG[primaryid %in% KEEP], by = c("primaryid", "drug_seq")); REAC_L <- REAC[primaryid %in% KEEP]
THER_L <- THER[primaryid %in% KEEP]; INDI_L <- INDI[primaryid %in% KEEP]
unit <- c(YR = 1, DEC = 10, MON = 1 / 12, WK = 1 / 52, DY = 1 / 365.25, HR = 1 / 8766)
DEMO_L[, age_years := suppressWarnings(as.numeric(age)) * unit[age_cod]][age_years < 0 | age_years > 110, age_years := NA]
DEMO_L[, age_band := fifelse(is.na(age_years), "unknown", as.character(cut(age_years, c(0, 18, 45, 65, 75, 120), right = FALSE,
                                                                           labels = c("<18", "18-44", "45-64", "65-74", "75+"))))]
DEMO_L[, sex := fifelse(sex %in% c("F", "M"), sex, "UNK")][, hcp := occp_cod %in% c("MD", "HP", "PH", "OT")]
DEMO_L[, region := fifelse(!is.na(reporter_country) & reporter_country == "US", "US",
                           fifelse(is.na(reporter_country) | grepl("NOT SPECIFIED", reporter_country), "unknown", "non-US"))][, month := substr(fda_dt, 1, 6)]
aud <- setNames(py("A4_dedup_audit")$n, py("A4_dedup_audit")$step)
check("A4", "distinct PRIMARYIDs", nrow(d0) == aud[["distinct PRIMARYIDs"]], format(nrow(d0), big.mark = ","))
check("A4", "cases after keeping the latest version", n_latest == aud[["after keeping the latest version"]], format(n_latest, big.mark = ","))
check("A4", "cases after removing deleted cases", nrow(DEMO_L) == aud[["after removing deleted cases"]], format(nrow(DEMO_L), big.mark = ","))

# A5 · MedDRA: reaction strings -> current PT (PT name, else LLT name -> parent PT), primary SOC path ----
MEDDRA_DIR <- dirname(list.files(BASE, "^pt\\.asc$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)[1])
md <- function(f, cols, nm) setnames(fread(file.path(MEDDRA_DIR, f),
                                           sep = "$", header = FALSE, quote = "", colClasses = "character", encoding = "Latin-1", select = cols), nm)
MD_PT  <- md("pt.asc", 1:2, c("pt_code", "pt_name")); MD_LLT <- md("llt.asc", 1:3, c("llt_code", "llt_name", "pt_code"))
MD_H   <- md("mdhier.asc", c(1:9, 12), c("pt_code", "hlt_code", "hlgt_code", "soc_code", "pt_name", "hlt_name", "hlgt_name", "soc_name", "soc_abbrev", "primary"))
pt_by_lower <- MD_PT[!duplicated(tolower(pt_name), fromLast = TRUE)][, setNames(pt_name, tolower(pt_name))]
pt_by_code  <- setNames(MD_PT$pt_name, MD_PT$pt_code)
llt_to_pt   <- MD_LLT[!duplicated(tolower(llt_name), fromLast = TRUE)][, setNames(unname(pt_by_code[pt_code]), tolower(llt_name))]
to_pt <- function(s) { k <- tolower(trimws(s)); out <- unname(pt_by_lower[k]); i <- is.na(out); out[i] <- unname(llt_to_pt[k[i]])
                       i <- is.na(out); out[i] <- trimws(s[i]); out }
u <- unique(na.omit(REAC_L$pt)); map <- setNames(to_pt(u), u)
REAC_L <- unique(REAC_L[!is.na(pt)][, pt := unname(map[pt])][!is.na(pt)], by = c("primaryid", "pt"))
INDI_L[!is.na(indi_pt), indi_pt := to_pt(indi_pt)]
PRIM <- MD_H[primary == "Y"][!duplicated(pt_name)]; setkey(PRIM, pt_name)
soc <- unique(REAC_L[, .(primaryid, soc = PRIM[J(REAC_L$pt), soc_name])][!is.na(soc)])[, .N, by = soc]
p5 <- py("A5_icsrs_by_primary_soc"); m5 <- merge(soc, p5, by.x = "soc", by.y = "primary SOC")
check("A5", "reports by primary SOC", nrow(m5) == nrow(p5) && all(m5$N == m5$ICSRs), sprintf("%d SOCs", nrow(m5)))

# A6 · active ingredients (same normalisation rules as Python) and the oncology list ---------------------
SALTS <- c("HYDROCHLORIDE", "DIHYDROCHLORIDE", "HCL", "HYDROBROMIDE", "MALATE", "DITOSYLATE", "TOSYLATE", "MESYLATE", "MESILATE", "DIMESYLATE",
           "ANHYDROUS", "HYDRATE", "HEMIHYDRATE", "MONOHYDRATE", "DIHYDRATE", "TRIHYDRATE", "SESQUIHYDRATE", "SODIUM", "DISODIUM", "POTASSIUM",
           "CALCIUM", "MAGNESIUM", "SULFATE", "SULPHATE", "PHOSPHATE", "ACETATE", "CITRATE", "MALEATE", "FUMARATE", "TARTRATE", "BITARTRATE",
           "BESYLATE", "BESILATE", "SUCCINATE", "OXALATE", "BROMIDE", "DIPROPIONATE", "HYCLATE", "LIPOSOME", "LIPOSOMAL", "PEGYLATED")
IONS <- c("CHLORIDE", "BICARBONATE", "CARBONATE", "OXIDE", "HYDROXIDE", "IODIDE", "FLUORIDE", "GLUCONATE", "LACTATE", "FERROUS", "FERRIC")
norm_part <- function(p) {
  p <- sub("-[A-Z]{4}$", "", sub("^(ADO|FAM)-", "", trimws(p))); w <- strsplit(trimws(gsub("\\s+", " ", gsub("[^A-Z0-9 ]+", " ", p))), " ")[[1]]
  w <- w[nzchar(w)]; core <- w[!w %in% SALTS]
  paste(if (length(core) && !all(core %in% IONS)) core else w, collapse = " ")
}
ingredients <- function(s) {
  parts <- strsplit(toupper(ifelse(is.na(s), "NAN", s)), "\\", fixed = TRUE)[[1]]; out <- vapply(parts, norm_part, "", USE.NAMES = FALSE)
  out[nzchar(out) & !startsWith(out, "HYALURONIDASE") & !startsWith(out, "BERAHYALURONIDASE")]
}
s_ <- DRUG_L[role_cod %in% CFG$SUSPECT_ROLES]
s_[, src := fifelse(!is.na(prod_ai) & trimws(prod_ai) != "", prod_ai, drugname)]
s_[, src_key := fifelse(is.na(src), "<NA>", src)]; us <- unique(s_$src_key)
ING_MAP <- rbindlist(lapply(us, function(k) { v <- ingredients(if (k == "<NA>") NA else k); if (length(v)) data.table(src_key = k, ing = v) }))
SUS <- merge(s_[, .(primaryid, drug_seq, role_cod, dechal, rechal, src_key)], ING_MAP, by = "src_key", allow.cartesian = TRUE)
SUS[, `:=`(role_rank = match(role_cod, c("PS", "SS", "I")), seq_ = as.numeric(drug_seq))]
setorderv(SUS, c("role_rank", "seq_")); SUS <- unique(SUS, by = c("primaryid", "ing"))[, .(primaryid, drug_seq, role_cod, ing, dechal, rechal)]
.onc_f <- list.files(BASE, "^oncology_drug_list\\.(csv|xlsx)$", recursive = TRUE, full.names = TRUE)[1]   # the Python cell reads the .xlsx
ONCO <- if (grepl("xlsx$", .onc_f)) as.data.table(read_excel(.onc_f, col_types = "text")) else fread(.onc_f, colClasses = "character"); ONCO[is.na(ONCO)] <- ""
oc <- rbindlist(lapply(seq_len(nrow(ONCO)), function(i) if (grepl("CHECKPOINT", toupper(ONCO$ingredient[i])))
  data.table(ing = CFG$ICI, cls = "Immune checkpoint inhibitors") else data.table(ing = ingredients(ONCO$ingredient[i])[1], cls = ONCO$oncology_class[i])))
oc <- oc[!duplicated(ing, fromLast = TRUE)]; ONCO_CLASS <- setNames(oc$cls, oc$ing); ONCO_ING <- names(ONCO_CLASS); CLASSES <- sort(unique(ONCO_CLASS))
cnt <- SUS[, .N, by = ing]; p6 <- py("A6_suspect_ingredient_counts"); m6 <- merge(cnt, p6, by.x = "ing", by.y = "ingredient")
check("A6", "suspect ingredients: same set and counts", nrow(m6) == nrow(p6) && nrow(m6) == nrow(cnt) && all(m6$N == m6$ICSRs),
      sprintf("%d ingredients, %d report-ingredient rows", nrow(cnt), nrow(SUS)))
check("A6", "oncology ingredients and classes", setequal(ONCO_ING, py("A6_oncology_ingredients")$ingredient), sprintf("%d ingredients", length(ONCO_ING)))

# A7 · cardiometabolic outcome = PTs of the single SMQ "Cardiometabolic syndrome" (scope narrow + broad) ----------------
SMQ <- as.data.table(read_excel(list.files(BASE, "^Cardiometabolic_SMQ_PT\\.xlsx$", recursive = TRUE, full.names = TRUE)[1]))
SMQ[, code_s := if (is.numeric(code)) sprintf("%.0f", code) else as.character(code)][, pt_name := unname(pt_by_code[code_s])][is.na(pt_name), pt_name := { k <- tolower(as.character(pt)); x <- unname(pt_by_lower[k])
                                                                                      fifelse(is.na(x), as.character(pt), x) }]
cv_ <- SMQ[SMQ == CFG$CV_SMQ & NB %in% CFG$CV_SCOPE]
CV_PTS <- unique(cv_$pt_name)
check("A7", "cardiometabolic PT list", setequal(CV_PTS, py("A7_cv_pt_list")$PT), sprintf("%d PTs", length(CV_PTS)))

# A8 · population and cardiometabolic share by oncology class with Wilson 95% CI -------------------------
ALL_PIDS <- intersect(unique(SUS$primaryid), unique(REAC_L$primaryid))
ONCO_PIDS <- intersect(unique(SUS[ing %in% ONCO_ING, primaryid]), ALL_PIDS); CV_PIDS <- intersect(unique(REAC_L[pt %in% CV_PTS, primaryid]), ALL_PIDS)
wilson <- function(k, n, z = 1.959964) { p <- k / n; d <- 1 + z^2 / n; c <- (p + z^2 / (2 * n)) / d; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
                                         c(share = p, low = c - h, high = c + h) }
cls_ <- SUS[ing %in% ONCO_ING & primaryid %in% ALL_PIDS][, cls := ONCO_CLASS[ing]]
grp_ <- c(setNames(lapply(CLASSES, function(c) unique(cls_[cls == c, primaryid])), CLASSES), list("Any oncology-list drug" = ONCO_PIDS, "All ICSRs (reference)" = ALL_PIDS))
COHORT <- rbindlist(lapply(names(grp_), function(g) { p <- grp_[[g]]; k <- sum(p %in% CV_PIDS)
                                                     as.data.table(c(list(group = g, ICSRs = length(p), `with CV PT` = k), as.list(wilson(k, length(p))))) }))
p8 <- py("A8_cv_share_by_oncology_class"); m8 <- merge(COHORT, p8, by = "group")
check("A8", "ICSRs, CV reports and Wilson CI by oncology class", nrow(m8) == nrow(p8) && all(m8$ICSRs.x == m8$ICSRs.y) &&
      same_num(m8$low.x, m8$low.y) && same_num(m8$high.x, m8$high.y), sprintf("target ICSRs = %s", format(length(intersect(ONCO_PIDS, CV_PIDS)), big.mark = ",")))
ggsave(file.path(RFIG, "A8_cv_share_by_class_R.png"), width = 8, height = 4, dpi = 150,
       ggplot(COHORT, aes(share, reorder(group, share))) + geom_pointrange(aes(xmin = low, xmax = high)) +
         geom_vline(xintercept = COHORT[group == "All ICSRs (reference)", share], linetype = 2) + scale_x_continuous(labels = scales::percent) +
         labs(x = "share of reports with >= 1 cardiometabolic PT (Wilson 95% CI)", y = NULL, title = "A8 (R) · cardiometabolic share by oncology class") + theme_minimal())

# A9 · time to onset (event_dt - start_dt of the same drug_seq), dechallenge/rechallenge, indications ---
th <- THER_L[nchar(start_dt) == 8, .(primaryid, drug_seq = dsg_drug_seq, start_dt)][order(start_dt)][!duplicated(paste(primaryid, drug_seq))]
ev <- DEMO_L[!is.na(event_dt) & nchar(event_dt) == 8, .(primaryid, event_dt)]
TTO <- merge(merge(SUS, th, by = c("primaryid", "drug_seq")), ev, by = "primaryid")
TTO[, tto_days := as.numeric(as.Date(event_dt, "%Y%m%d") - as.Date(start_dt, "%Y%m%d"))]; TTO <- TTO[!is.na(tto_days) & tto_days >= 0 & tto_days <= 3650]
INDI_DRUG <- merge(INDI_L[, .(primaryid, drug_seq = indi_drug_seq, indi_pt)], SUS[, .(primaryid, drug_seq, ing)], by = c("primaryid", "drug_seq"))
INDI_DRUG <- INDI_DRUG[!indi_pt %in% c("Product used for unknown indication", "Drug use for unknown indication")]
DECHAL <- SUS[, .(primaryid, ing, dechal_pos = dechal %in% "Y", dechal_known = dechal %in% c("Y", "N"), rechal_pos = rechal %in% "Y", rechal_known = rechal %in% c("Y", "N"))]
t9 <- TTO[, .(count = .N, median = median(tto_days)), by = ing]; p9 <- py("A9_tto_by_ingredient"); m9 <- merge(t9, p9, by = "ing")
check("A9", "time to onset: n and median by ingredient", nrow(m9) == nrow(p9) && all(m9$count.x == m9$count.y) && same_num(m9$median, m9$`50%`),
      sprintf("%s drug-report pairs with TTO", format(nrow(TTO), big.mark = ",")))

# B1 · sparse report × PT / report × ingredient matrices and the three context samplings ---------------
r_ <- REAC_L[primaryid %in% ALL_PIDS]; d_ <- SUS[primaryid %in% ALL_PIDS]
PIDS <- sort(unique(ALL_PIDS), method = "radix"); N_ICSR <- length(PIDS)
PT_LIST <- r_[, .N, by = pt][order(-N)]$pt; ING_LIST <- d_[, .N, by = ing][order(-N)]$ing
X_PT   <- sparseMatrix(i = match(r_$primaryid, PIDS), j = match(r_$pt, PT_LIST), x = 1, dims = c(N_ICSR, length(PT_LIST)), dimnames = list(NULL, PT_LIST))
X_DRUG <- sparseMatrix(i = match(d_$primaryid, PIDS), j = match(d_$ing, ING_LIST), x = 1, dims = c(N_ICSR, length(ING_LIST)), dimnames = list(NULL, ING_LIST))
ps_ <- d_[role_cod == "PS"]
X_PS   <- sparseMatrix(i = match(ps_$primaryid, PIDS), j = match(ps_$ing, ING_LIST), x = 1, dims = dim(X_DRUG), dimnames = list(NULL, ING_LIST))
PT_CFREQ <- colSums(X_PT); ING_FREQ <- colSums(X_DRUG)
IS_CV_PT <- PT_LIST %in% CV_PTS; IS_ONCO <- ING_LIST %in% ONCO_ING; ONCO_ROW <- rowSums(X_DRUG[, IS_ONCO, drop = FALSE]) > 0; BASE_ONCO <- mean(ONCO_ROW)
VOC_PT <- PT_LIST[PT_CFREQ > CFG$MIN_TERM_FREQ]; VOC_DR <- ING_LIST[ING_FREQ > CFG$MIN_TERM_FREQ]
Xp <- X_PT[, VOC_PT]; Xd <- X_DRUG[, VOC_DR]
C_RD <- crossprod(Xp, Xd); C_RR <- crossprod(Xp); diag(C_RR) <- 0; C_RR <- drop0(C_RR)
pairs_r <- data.table(sampling = c("reaction2drug", "reaction2reaction", "reaction2all"), `distinct pairs` = c(nnzero(C_RD), nnzero(C_RR), nnzero(C_RD) + nnzero(C_RR)),
                      `co-occurrences` = c(sum(C_RD), sum(C_RR), sum(C_RD) + sum(C_RR)))
p1 <- py("B1_context_pairs"); m1 <- merge(pairs_r, p1, by = "sampling")
check("B1", "context pairs (distinct pairs and co-occurrences)", all(m1$`distinct pairs.x` == m1$`distinct pairs.y`) && all(m1$`co-occurrences.x` == m1$`co-occurrences.y`))
pf <- py("B1_pt_frequencies"); check("B1", "PT frequencies", setequal(pf$PT, PT_LIST) && all(pf$ICSRs == PT_CFREQ[pf$PT]),
                                     sprintf("%s reports, %d PTs (%d in the vocabulary)", format(N_ICSR, big.mark = ","), length(PT_LIST), length(VOC_PT)))

# B2 · NSG in R with {torch} — reference implementation, NOT run by the test (set FAERS_R_TRAIN=1 to train) ---
# Differences from Python: dense RMSprop on the whole embedding tables (Python updates only the rows of the batch, like Keras).
train_nsg_r <- function(t_idx, c_idx, counts, nt, nc, dim = CFG$EMB_DIM, epochs = CFG$NSG_EPOCHS, k = CFG$NSG_K, lr = CFG$NSG_LR,
                        bpos = CFG$NSG_BATCH_POS, alpha = CFG$NSG_ALPHA, tt = CFG$NSG_T, regen = CFG$NSG_REGEN_EVERY) {
  library(torch); torch_manual_seed(SEED)
  Et <- nn_embedding(nt, dim); Ec <- nn_embedding(nc, dim)                     # indices are 1-based in R torch
  with_no_grad({ Et$weight$uniform_(-0.05, 0.05); Ec$weight$uniform_(-0.05, 0.05) })
  opt <- optim_rmsprop(c(Et$parameters, Ec$parameters), lr = lr, alpha = 0.9, eps = 1e-7)
  wsum <- function(idx, w, n) { v <- numeric(n); a <- rowsum(w, idx); v[as.integer(rownames(a))] <- a[, 1]; v }
  fn <- wsum(t_idx, counts, nt); fn <- fn / sum(fn); keep_p <- pmin(1, (sqrt(fn / tt) + 1) * tt / pmax(fn, 1e-12))   # sub-sampling
  pn <- wsum(c_idx, counts, nc)^alpha; pn <- pn / sum(pn)                                                            # unigram^0.75
  loss_hist <- numeric(epochs)
  for (ep in seq_len(epochs)) {
    if ((ep - 1) %% regen == 0) {
      s <- sample.int(length(t_idx), min(sum(counts), max(length(t_idx), 1e5)), replace = TRUE, prob = counts)
      s <- s[runif(length(s)) < keep_p[t_idx[s]]]; T_ <- t_idx[s]; C_ <- c_idx[s]
      NEG <- matrix(sample.int(nc, length(T_) * k, replace = TRUE, prob = pn), ncol = k)
      while (any(clash <- NEG == C_)) NEG[clash] <- sample.int(nc, sum(clash), replace = TRUE, prob = pn)
    }
    o <- sample.int(length(T_)); tot <- 0
    for (b in split(o, ceiling(seq_along(o) / bpos))) {
      et <- Et(torch_tensor(T_[b], dtype = torch_long())); ec <- Ec(torch_tensor(C_[b], dtype = torch_long()))
      en <- Ec(torch_tensor(NEG[b, , drop = FALSE], dtype = torch_long()))
      pos <- (et * ec)$sum(-1); negs <- torch_bmm(en, et$unsqueeze(3))$squeeze(3)
      loss <- -(nnf_logsigmoid(pos)$sum() + nnf_logsigmoid(-negs)$sum()) / (length(b) * (1 + k))
      opt$zero_grad(); loss$backward(); opt$step(); tot <- tot + loss$item() * length(b)
    }
    loss_hist[ep] <- tot / length(T_); cat(sprintf("epoch %d loss %.4f\n", ep, loss_hist[ep]))
  }
  list(E = as_array(Et$weight), ctx = as_array(Ec$weight), loss = loss_hist)
}
if (Sys.getenv("FAERS_R_TRAIN") == "1" && requireNamespace("torch", quietly = TRUE)) {
  cr <- summary(C_RD); NSG_R <- train_nsg_r(cr$i, cr$j, cr$x, length(VOC_PT), length(VOC_DR))      # NSG-reaction2drug
}
check("B2", "model definitions available (training in R is optional)", exists("train_nsg_r"))

# B3 · trained embeddings exported by Python: one row per vocabulary PT, EMB_DIM columns -------------------
MODELS <- c(paste0("NSG-", c("reaction2drug", "reaction2reaction", "reaction2all")), paste0("NTX-", c("reaction2drug", "reaction2reaction", "reaction2all")))
read_emb <- function(f) { x <- read.csv(gzfile(f), check.names = FALSE); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m }   # base R reads .gz
EMB <- setNames(lapply(MODELS, function(m) read_emb(file.path(OUT, sprintf("embedding_%s.csv.gz", m)))), MODELS)
CTX_R2D <- read_emb(file.path(OUT, "context_NSG-reaction2drug.csv.gz"))
check("B3", "six embedding matrices: vocabulary = PTs reported > MIN_TERM_FREQ times, EMB_DIM columns",
      all(sapply(EMB, function(E) setequal(rownames(E), VOC_PT) && ncol(E) == CFG$EMB_DIM)), sprintf("%d PTs x %d", nrow(EMB[[1]]), ncol(EMB[[1]])))
tr <- py("B3_training"); check("B3", "training finished with finite losses", all(is.finite(tr$`final loss`)), paste(sprintf("%s %.3f", tr$model, tr$`final loss`), collapse = "; "))

# B4 · cosine similarity vs co-reporting PMI on the same 20,000 random pairs ----------------------------
l2 <- function(E) E / sqrt(rowSums(E^2)); EN <- lapply(EMB, l2)
rp <- py("B4_random_pair_similarities")
co_r <- colSums(X_PT[, rp$pt_a] * X_PT[, rp$pt_b])                         # co-reports recomputed in R
pmi_r <- log2((co_r + 0.5) * N_ICSR / (PT_CFREQ[rp$pt_a] * PT_CFREQ[rp$pt_b]))
check("B4", "co-reports and PMI of the random pairs", all(co_r == rp$co_reports) && same_num(pmi_r, rp$pmi, 1e-9))
cos_r <- sapply(MODELS, function(m) rowSums(EN[[m]][rp$pt_a, ] * EN[[m]][rp$pt_b, ]))
check("B4", "cosine similarities from the exported embeddings", all(sapply(MODELS, function(m) same_num(cos_r[, m], rp[[m]], 1e-5))))
dg <- py("B4_embedding_diagnostics"); rho <- sapply(MODELS, function(m) cor(cos_r[, m], pmi_r, method = "spearman"))
check("B4", "Spearman cosine vs PMI", same_num(rho, dg[match(MODELS, representation), `Spearman cosine vs PMI`], 1e-6), paste(sprintf("%.3f", rho), collapse = " "))

# B5 · t-SNE in R (Rtsne) on the primary model and agreement of the local neighbourhoods with the Python map
PM <- CFG$PRIMARY_MODEL; tc <- py("B5_tsne_coordinates"); E0 <- EN[[PM]][tc$PT, ]
ts <- Rtsne(E0, dims = 2, perplexity = CFG$TSNE_PERPLEXITY, max_iter = CFG$TSNE_ITER, pca = FALSE, check_duplicates = FALSE, theta = 0.5, num_threads = 0)
Y_py <- as.matrix(tc[, paste0(PM, c("_x", "_y")), with = FALSE]); Y_r <- ts$Y
knn_overlap <- function(A, B, k = 10) { na <- kNN(A, k)$id; nb <- kNN(B, k)$id; mean(sapply(seq_len(nrow(A)), function(i) length(intersect(na[i, ], nb[i, ])) / k)) }
ov <- knn_overlap(Y_py, Y_r)
check("B5", "t-SNE (R vs Python): share of each PT's 10 nearest map neighbours in common (stochastic: > 0.2 expected; chance ~0)", ov > 0.2, sprintf("%.2f", ov))
png(file.path(RFIG, "B5_tsne_R.png"), 1400, 700, res = 120); par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
col_ <- ifelse(tc$cardiometabolic %in% c(TRUE, "True"), "#e04848", "#c3c2b7")
plot(Y_py, pch = 16, cex = 0.3, col = col_, axes = FALSE, main = paste("Python t-SNE ·", PM)); plot(Y_r, pch = 16, cex = 0.3, col = col_, axes = FALSE, main = "R Rtsne (red = CV PT)"); dev.off()

# B6 · HDBSCAN in R (dbscan::hdbscan, minPts = 10) on the Python t-SNE coordinates -> agreement (ARI) ----
cl <- py("B6_cluster_labels"); stopifnot(all(cl$PT == tc$PT))
ari <- sapply(MODELS, function(m) { h <- hdbscan(as.matrix(tc[, paste0(m, c("_x", "_y")), with = FALSE]), minPts = CFG$HDBSCAN_MIN_CLUSTER)
                                   adjustedRandIndex(h$cluster, ifelse(cl[[m]] < 0, 0, cl[[m]] + 1)) })
check("B6", "HDBSCAN R vs Python on the same maps (ARI > 0.9)", all(ari > 0.9), paste(sprintf("%.3f", ari), collapse = " "))
ari_py <- py("B6_ari_between_models"); a_r <- adjustedRandIndex(cl[[MODELS[1]]], cl[[MODELS[4]]])
check("B6", "ARI between models (NSG-reaction2drug vs NTX-reaction2drug)", same_num(a_r, ari_py[[MODELS[4]]][1], 1e-9), sprintf("%.3f", a_r))

# B7 · weighted SOC purity of every partition ----------------------------------------------------------
soc_of <- function(p) { x <- PRIM[J(p), soc_abbrev]; x[is.na(x)] <- "?"; x }
SOC_ARR <- soc_of(cl$PT)
purity <- function(lab) { m <- lab >= 0; t <- table(lab[m], SOC_ARR[m]); sum(apply(t, 1, max)) / sum(m) }
pur <- sapply(MODELS, function(m) purity(cl[[m]])); p7 <- py("B7_soc_purity")
check("B7", "weighted SOC purity", same_num(pur, p7[match(MODELS, model), `weighted SOC purity`], 1e-9), paste(sprintf("%.3f", pur), collapse = " "))

# B8 · cardiometabolic clusters of the primary model: hypergeometric enrichment and oncology RR -----------
lab <- setNames(cl[[PM]], cl$PT); m <- lab >= 0; N_ <- sum(m); K_ <- sum(names(lab)[m] %in% CV_PTS)
cvt <- rbindlist(lapply(sort(unique(lab[m])), function(c) {
  pts <- names(lab)[lab == c]; cvp <- pts[pts %in% CV_PTS]; if (length(cvp) < CFG$CV_MIN_PTS) return(NULL)
  rows <- which(rowSums(X_PT[, cvp, drop = FALSE]) >= 1)
  data.table(cluster = paste0("C", c), PTs = length(pts), `CV PTs` = length(cvp), p = phyper(length(cvp) - 1, K_, N_ - K_, length(pts), lower.tail = FALSE),
             `ICSRs with its CV PTs` = length(rows), `with oncology drug` = mean(ONCO_ROW[rows])) }))
p8b <- py("B8_cv_clusters_primary"); m8b <- merge(cvt, p8b, by = "cluster")
check("B8", "CV clusters: PTs, CV PTs, hypergeometric p, CV reports, oncology share", nrow(m8b) == nrow(p8b) && all(m8b$`CV PTs.x` == m8b$`CV PTs.y`) &&
      same_num(m8b$p.x, m8b$p.y, 1e-6) && all(m8b$`ICSRs with its CV PTs.x` == m8b$`ICSRs with its CV PTs.y`) && same_num(m8b$`with oncology drug.x`, m8b$`with oncology drug.y`),
      sprintf("%d clusters", nrow(cvt)))

# B9 · top-10 cosine neighbours of the key cardiometabolic PTs in every model --------------------------
nb <- py("B9_top10_neighbours"); ok <- TRUE
for (m in MODELS) for (q in unique(nb$query_pt)) {
  s <- drop(EN[[m]] %*% EN[[m]][q, ]); s[q] <- -Inf; top <- head(order(-s), 10); ref <- nb[model == m & query_pt == q][order(rank)]
  ok <- ok && identical(rownames(EN[[m]])[top], ref$neighbour) && same_num(s[top], ref$cosine, 1e-5)
}
check("B9", "top-10 neighbours and cosines", ok, sprintf("%d query PTs x %d models", uniqueN(nb$query_pt), length(MODELS)))

# B10 · reference ROR: oncology class x cardiometabolic SMQ (Woolf CI, Haldane correction) + forest plot
ror_ci <- function(a, b, c, d, z = Z) { zero <- a == 0 | b == 0 | c == 0 | d == 0; a <- a + 0.5 * zero; b <- b + 0.5 * zero; c <- c + 0.5 * zero; d <- d + 0.5 * zero
                                         ln <- log(a * d / (b * c)); se <- sqrt(1 / a + 1 / b + 1 / c + 1 / d); cbind(ROR = exp(ln), low = exp(ln - z * se), high = exp(ln + z * se)) }
OUTC <- list("Any cardiometabolic PT" = PT_LIST[IS_CV_PT])   # the single SMQ
Y_EV <- sapply(OUTC, function(p) rowSums(X_PT[, p, drop = FALSE]) > 0)
EXP <- cbind(sapply(CLASSES, function(c) rowSums(X_DRUG[, intersect(ING_LIST, names(ONCO_CLASS)[ONCO_CLASS == c]), drop = FALSE]) > 0), "Any oncology-list drug" = ONCO_ROW)
rr <- rbindlist(lapply(colnames(EXP), function(e) rbindlist(lapply(colnames(Y_EV), function(o) {
  a <- sum(EXP[, e] & Y_EV[, o]); b <- sum(EXP[, e]) - a; c <- sum(Y_EV[, o]) - a; d <- N_ICSR - a - b - c
  data.table(exposure = e, outcome = o, a, b, c, d, ror_ci(a, b, c, d)) }))))
p10 <- py("B10_ror_class"); m10 <- merge(rr, p10, by = c("exposure", "outcome"))
check("B10", "2x2 counts and ROR (class x outcome)", nrow(m10) == nrow(p10) && all(m10$a.x == m10$a.y) && same_num(m10$ROR.x, m10$ROR.y, 1e-9) && same_num(m10$low, m10$ROR_low, 1e-9))
fp <- rr[outcome == "Any cardiometabolic PT"]
ggsave(file.path(RFIG, "B10_forest_any_cv_R.png"), width = 8, height = 4.5, dpi = 150,
       ggplot(fp, aes(ROR, reorder(exposure, ROR))) + geom_vline(xintercept = 1, linetype = 2) + geom_errorbarh(aes(xmin = low, xmax = high), height = 0.2) +
         geom_point(aes(size = log1p(a)), shape = 15) + scale_x_log10() + labs(x = "ROR (95% CI, log scale)", y = NULL, size = "log(1+a)",
         title = "B10 (R) · any cardiometabolic PT by oncology class") + theme_minimal())

# C1 · the agents' tools in R: PubMed (E-utilities) and openFDA labels -----------------------------------
UA <- httr::user_agent("faers_cardio_onco_colab")
pubmed_search_r <- function(q, n = 5) {
  js <- httr::content(httr::GET("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", UA, httr::timeout(30),
                                query = list(db = "pubmed", term = q, retmax = n, sort = "relevance", retmode = "json")), as = "parsed")
  list(total = as.integer(js$esearchresult$count), pmids = unlist(js$esearchresult$idlist))
}
fda_label_r <- function(ing) {
  r <- httr::GET("https://api.fda.gov/drug/label.json", UA, httr::timeout(30),
                 query = list(search = sprintf('openfda.generic_name:"%s" OR openfda.substance_name:"%s"', ing, ing), limit = 5, sort = "effective_time:desc"))
  if (httr::status_code(r) != 200) return(NULL); httr::content(r, as = "parsed")$results
}
reach <- function(u) tryCatch(httr::status_code(httr::GET(u, UA, httr::timeout(10))) == 200, error = function(e) FALSE)
st <- py("C1_agent_status"); pub_py <- grepl("^reachable", st[component == "PubMed (NCBI E-utilities)", status])
pub_r <- reach("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?db=pubmed&retmode=json")
if (pub_r) { x <- pubmed_search_r('"trastuzumab"[tiab] AND "cardiometabolic toxicity"[tiab]'); check("C1", "PubMed search from R returns PMIDs", length(x$pmids) > 0, sprintf("%d hits", x$total))
} else info("C1", "PubMed not reachable from this R session", sprintf("(Python run: %s)", if (pub_py) "reachable" else "not reachable"))
info("C1", "language model used by the Python run", st[component == "language model", status])

# C2 · Module 1 syndromes: membership, size (reports with >= 2 syndrome PTs) and co-reporting graph ------
SYN <- py("C2_syndromes"); spl <- function(x) strsplit(x, "|", fixed = TRUE)
SYN[, `:=`(pts_l = spl(pts), core_l = spl(core_pts), cl_l = spl(cluster_pts))]
cluster_icsrs <- function(pts, min_pts = 2) which(rowSums(X_PT[, pts, drop = FALSE]) >= min(min_pts, length(pts)))
n2 <- sapply(SYN$pts_l, function(p) length(cluster_icsrs(p)))
check("C2", "syndrome reports (>= 2 PTs)", all(n2 == SYN$`ICSRs (>= 2 PTs)`), paste(sprintf("%s:%d", SYN$syndrome_id, n2), collapse = " "))
check("C2", "every syndrome PT belongs to its target PT list", all(mapply(function(a, b) all(a %in% b), SYN$pts_l, SYN$cl_l)))
small <- rowSums(X_PT) <= 20                                                  # co-reporting graph of the fallback (lift >= 2, >= 5 reports)
corep_graph <- function(pts) { X <- X_PT[small, pts, drop = FALSE]; co <- as.matrix(crossprod(X)); f <- diag(co) + 1e-9
                               lift <- co * sum(small) / outer(f, f); A <- (co >= 5) & (lift >= 2); diag(A) <- FALSE
                               graph_from_adjacency_matrix(A * log(pmax(lift, 1)), mode = "undirected", weighted = TRUE) }
g1 <- corep_graph(unique(unlist(SYN$pts_l[SYN$cluster == SYN$cluster[1]])))
info("C2", sprintf("co-reporting graph of target %s (igraph)", SYN$cluster[1]), sprintf("%d nodes, %d edges, %d Louvain communities",
     vcount(g1), ecount(g1), length(unique(membership(cluster_louvain(g1))))))

# C3 · Module 2: groups S / R / O and ROR of every drug vs rest of cluster and vs other clusters ---------
CLUSTERED <- cl$PT[cl[[PM]] >= 0]
syndrome_groups <- function(pts, cpts) {
  S <- unique(pts); C <- union(cpts, S); O <- setdiff(CLUSTERED, C); hits <- function(p) rowSums(X_PT[, p, drop = FALSE])
  in_s <- hits(S) >= min(2, length(S)); in_c <- in_s | hits(C) >= 1
  g <- rep("", N_ICSR); g[in_c & !in_s] <- "R"; g[!in_c & hits(O) >= 1] <- "O"; g[in_s] <- "S"; g
}
GROUPS <- setNames(lapply(seq_len(nrow(SYN)), function(i) syndrome_groups(SYN$pts_l[[i]], SYN$cl_l[[i]])), SYN$syndrome_id)
XS <- lapply(GROUPS, function(g) sapply(c("S", "R", "O"), function(k) colSums(X_DRUG[g == k, , drop = FALSE])))
m2r <- rbindlist(lapply(names(XS), function(s) { x <- XS[[s]]; N <- colSums(x); d <- which(x[, "S"] > 0); if (!length(d)) return(NULL)
  r1 <- ror_ci(x[d, "S"], N["S"] - x[d, "S"], x[d, "R"], N["R"] - x[d, "R"]); r2 <- ror_ci(x[d, "S"], N["S"] - x[d, "S"], x[d, "O"], N["O"] - x[d, "O"])
  data.table(syndrome_id = s, drug = ING_LIST[d], a = x[d, "S"], ror_c = r1[, 1], low_c = r1[, 2], ror_o = r2[, 1], low_o = r2[, 2]) }))
p3 <- py("C3_module2_ror_by_syndrome"); m3 <- merge(m2r, p3, by = c("syndrome_id", "drug"))
check("C3", "Module 2 counts and RORs (both comparisons)", nrow(m3) == nrow(p3) && nrow(m3) == nrow(m2r) && all(m3$a == m3$`a (syndrome ICSRs with drug)`) &&
      same_num(m3$ror_c, m3$`ROR vs cluster`, 1e-9) && same_num(m3$low_o, m3$`CI low vs other`, 1e-9), sprintf("%s drug-syndrome rows", format(nrow(m2r), big.mark = ",")))
sm <- py("C3_module2_summary"); check("C3", "group sizes S / R / O", all(sapply(seq_len(nrow(sm)), function(i) { g <- GROUPS[[sm$syndrome_id[i]]]
  sum(g == "S") == sm$S_icsr[i] && sum(g == "R") == sm$R_icsr[i] && sum(g == "O") == sm$O_icsr[i] })))

# C4 · drug-syndrome pairs (a >= MIN_A), possible bystanders --------------------------------------------
SYN_A <- py("C4_syndromes_analysed")$syndrome_id                         # syndromes with >= 10 reports go on to Part D
XS <- XS[SYN_A]; GROUPS <- GROUPS[SYN_A]; SYN <- SYN[match(SYN_A, syndrome_id)]
PAIRS <- rbindlist(lapply(names(XS), function(s) { x <- XS[[s]]; d <- which(x[, "S"] >= CFG$MIN_A)
  data.table(syndrome_id = s, drug = ING_LIST[d], a = x[d, "S"]) }))
PAIRS <- merge(PAIRS, m2r[, .(syndrome_id, drug, mod2_low_other = low_o)], by = c("syndrome_id", "drug"), all.x = TRUE, sort = FALSE)
PAIRS[, co_suspect_share := 0]
for (s in unique(PAIRS$syndrome_id)) {
  i <- which(PAIRS$syndrome_id == s); dr <- PAIRS$drug[i]; Xs <- X_DRUG[GROUPS[[s]] == "S", dr, drop = FALSE]; co <- as.matrix(crossprod(Xs))
  st_ <- fifelse(is.na(PAIRS$mod2_low_other[i]), 0, PAIRS$mod2_low_other[i])
  for (k in seq_along(i)) { stronger <- st_ > st_[k] & st_ > 1; if (any(stronger)) PAIRS$co_suspect_share[i[k]] <- max(co[k, stronger]) / co[k, k] }
}
PAIRS[, possible_bystander := mod2_low_other > 1 & co_suspect_share >= CFG$BYSTANDER_SHARE]
p4 <- py("C4_drug_syndrome_pairs"); m4 <- merge(PAIRS, p4, by = c("syndrome_id", "drug"))
check("C4", "pairs, co-suspect share and possible bystanders", nrow(m4) == nrow(p4) && nrow(m4) == nrow(PAIRS) && same_num(m4$co_suspect_share.x, m4$co_suspect_share.y, 1e-9) &&
      all(m4$possible_bystander.x == (m4$possible_bystander.y %in% c(TRUE, "True"))), sprintf("%d pairs, %d possible bystanders", nrow(PAIRS), sum(PAIRS$possible_bystander)))
SYN_N <- lapply(GROUPS, function(g) c(S = sum(g == "S"), R = sum(g == "R"), O = sum(g == "O")))

# D1 · three-group decomposition: ln OR(S vs O) = ln OR(S vs R) + ln OR(R vs O) ------------------------
REP <- DEMO_L[match(PIDS, primaryid), .(quarter, month, age_band, sex, hcp, region)][, `:=`(n_pt = rowSums(X_PT), n_sus = rowSums(X_DRUG))]
s1 <- rbindlist(lapply(names(XS), function(s) { x <- XS[[s]]; n <- SYN_N[[s]]; k <- x[, "S"] >= CFG$MIN_A
  lo <- sapply(c("S", "R", "O"), function(g) log((x[k, g] + .5) / (n[g] - x[k, g] + .5))); v <- sapply(c("S", "R", "O"), function(g) 1 / (x[k, g] + .5) + 1 / (n[g] - x[k, g] + .5))
  lo <- matrix(lo, ncol = 3, dimnames = list(NULL, c("S", "R", "O"))); v <- matrix(v, ncol = 3, dimnames = list(NULL, c("S", "R", "O")))
  data.table(syndrome_id = s, drug = ING_LIST[k], lnOR_SR = lo[, "S"] - lo[, "R"], seSR = sqrt(v[, "S"] + v[, "R"]), lnOR_RO = lo[, "R"] - lo[, "O"],
             seRO = sqrt(v[, "R"] + v[, "O"]), lnOR_SO = lo[, "S"] - lo[, "O"], seSO = sqrt(v[, "S"] + v[, "O"])) }))
s1[, profile := fifelse(lnOR_SR - Z * seSR > 0 & lnOR_SO - Z * seSO > 0, "syndrome-specific", fifelse(lnOR_RO - Z * seRO > 0 & !(lnOR_SR - Z * seSR > 0), "cluster-level only",
                 fifelse(lnOR_SR - Z * seSR > 0, "specific within cluster only", "no association")))]
pd1 <- py("D_S1"); md1 <- merge(s1, pd1, by = c("syndrome_id", "drug"))
check("D1", "decomposition (ln OR S/R, R/O, S/O) and profiles", nrow(md1) == nrow(pd1) && same_num(md1$lnOR_SR.x, md1$lnOR_SR.y, 1e-9) &&
      same_num(md1$seRO.x, md1$seRO.y, 1e-9) && all(md1$profile.x == md1$profile.y), paste(names(table(s1$profile)), table(s1$profile), collapse = "; "))

# D2 · BCPNN IC025 (vs cluster, vs other clusters) and empirical-Bayes shrinkage to the class mean -------
ic025 <- function(a, E) { ic <- log2((a + .5) / (E + .5)); ic - 3.3 * (a + .5)^-0.5 - 2 * (a + .5)^-1.5 }
s2 <- rbindlist(lapply(names(XS), function(s) { x <- XS[[s]]; n <- SYN_N[[s]]; k <- x[, "S"] >= CFG$MIN_A; a <- x[k, "S"]
  data.table(syndrome_id = s, drug = ING_LIST[k], IC025_R = ic025(a, (a + x[k, "R"]) * n["S"] / (n["S"] + n["R"])),
             IC025_O = ic025(a, (a + x[k, "O"]) * n["S"] / (n["S"] + n["O"]))) }))
m2a <- merge(s2, py("D_S2a"), by = c("syndrome_id", "drug")); m2b <- merge(s2, py("D_S2b"), by = c("syndrome_id", "drug"))
check("D2", "BCPNN IC025 vs cluster and vs other clusters", same_num(m2a$IC025_R, m2a$IC025, 1e-9) && same_num(m2b$IC025_O, m2b$IC025, 1e-9))
eb <- s1[, { cls <- ifelse(drug %in% ONCO_ING, ONCO_CLASS[drug], "not in the oncology list"); post <- lnOR_SO
  for (c in unique(cls)) { m <- cls == c; y <- lnOR_SO[m]; v <- seSO[m]^2
    if (sum(m) >= 2) { w <- 1 / v; mu <- sum(w * y) / sum(w); Q <- sum(w * (y - mu)^2); tau2 <- max(0, (Q - (sum(m) - 1)) / (sum(w) - sum(w^2) / sum(w))) }
    else { mu <- sum(lnOR_SO / seSO^2) / sum(1 / seSO^2); tau2 <- mean((lnOR_SO - mean(lnOR_SO))^2) }
    B <- if (tau2 > 0) v / (v + tau2) else rep(1, sum(m)); post[m] <- B * mu + (1 - B) * y }
  .(drug, lnROR_shrunk = post) }, by = syndrome_id]
m2c <- merge(eb, py("D_S2c"), by = c("syndrome_id", "drug"))
check("D2", "empirical-Bayes shrunk ln ROR (DerSimonian-Laird)", nrow(m2c) == nrow(eb) && same_num(m2c$lnROR_shrunk.x, m2c$lnROR_shrunk.y, 1e-8))

# D3 · Bayesian logistic regression with all co-suspects (Gaussian prior = L2 penalty) fitted by Newton-Raphson, Laplace SE
dum <- function(v, prefix) { lv <- sort(unique(as.character(v)), method = "radix")[-1]; m <- sapply(lv, function(l) as.numeric(v == l)); colnames(m) <- paste0(prefix, "_", lv); m }
cov_ <- cbind(dum(REP$age_band, "age_band"), dum(REP$sex, "sex"), dum(REP$region, "region"), hcp = as.numeric(REP$hcp), log_n_pt = log(REP$n_pt),
              log_n_suspects = log(pmax(REP$n_sus, 1)), if (uniqueN(REP$quarter) > 1) dum(REP$quarter, "q"))
sdv <- apply(cov_, 2, sd); sdv[sdv == 0] <- 1; COV <- sweep(sweep(cov_, 2, colMeans(cov_)), 2, sdv, "/")
rows_for <- function(g, comp, max_rows = 150000) { rows <- which(g == "S" | g == comp); if (length(rows) <= max_rows) return(rows)
  s_ <- rows[g[rows] == "S"]; c_ <- rows[g[rows] == comp]; n <- max_rows - length(s_); sort(c(s_, c_[1 + (as.numeric(0:(n - 1)) * (length(c_) - 1)) %/% max(n - 1, 1)])) }
blr_r <- function(rows, y, prior_var = 1) {                           # MAP of the logistic model with N(0, prior_var) priors: penalised Newton-Raphson
  Xd <- X_DRUG[rows, ]; keep <- which(colSums(Xd) >= CFG$MIN_A); Xi <- cbind(1, Xd[, keep], Matrix(COV[rows, ], sparse = TRUE))
  pen <- c(0, rep(1 / prior_var, ncol(Xi) - 1)); b <- numeric(ncol(Xi))           # intercept not penalised (as in scikit-learn)
  obj <- function(b) { eta <- as.numeric(Xi %*% b); sum(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta) + 0.5 * sum(pen * b^2) }
  hess <- function(b) { p <- plogis(as.numeric(Xi %*% b)); as.matrix(crossprod(Diagonal(x = sqrt(p * (1 - p))) %*% Xi)) + diag(pen) }
  for (it in 1:100) {
    p <- plogis(as.numeric(Xi %*% b)); g <- as.numeric(crossprod(Xi, y - p)) - pen * b; step <- solve(hess(b), g)
    f0 <- obj(b); t <- 1; while (obj(b + t * step) > f0 && t > 1e-8) t <- t / 2          # step halving
    b <- b + t * step; if (max(abs(t * step)) < 1e-7) break
  }
  se <- sqrt(diag(solve(hess(b))))                                               # Laplace approximation
  data.table(drug = ING_LIST[keep], coef = b[1 + seq_along(keep)], se = se[1 + seq_along(keep)])
}
s3b <- rbindlist(lapply(names(GROUPS), function(s) { g <- GROUPS[[s]]; rows <- rows_for(g, "O"); y <- as.numeric(g[rows] == "S")
  if (length(unique(y)) < 2) return(NULL); blr_r(rows, y)[, syndrome_id := s] }))
m3b <- merge(s3b, py("D_S3b"), by = c("syndrome_id", "drug"))
dc <- max(abs(m3b$coef.x - m3b$coef.y)); dse <- max(abs(m3b$se.x - m3b$se.y))
check("D3", "BLR vs other clusters: coefficients and Laplace SE (both at the exact optimum; |diff| < 0.001)", nrow(m3b) == nrow(s3b) && dc < 1e-3 && dse < 1e-3,
      sprintf("max |diff| coef %.1e, se %.1e over %d coefficients", dc, dse, nrow(m3b)))

# D4 · Mantel-Haenszel OR (Robins-Breslow-Greenland variance) and the oncology-treated population -------
STRATA <- paste(REP$age_band, REP$sex, REP$hcp, REP$region, sep = "|")
mh_r <- function(g) { acc <- matrix(0, ncol(X_DRUG), 5)
  for (k in unique(STRATA)) { mS <- STRATA == k & g == "S"; mC <- STRATA == k & g == "O"; nS <- sum(mS); nC <- sum(mC); if (!nS || !nC) next
    a <- colSums(X_DRUG[mS, , drop = FALSE]); c <- colSums(X_DRUG[mC, , drop = FALSE]); b <- nS - a; d <- nC - c; N <- nS + nC
    R <- a * d / N; S <- b * c / N; P <- (a + d) / N; Q <- (b + c) / N; acc <- acc + cbind(R, S, P * R, P * S + Q * R, Q * S) }
  ln <- log(acc[, 1] / acc[, 2]); se <- sqrt(acc[, 3] / (2 * acc[, 1]^2) + acc[, 4] / (2 * acc[, 1] * acc[, 2]) + acc[, 5] / (2 * acc[, 2]^2)); list(ln = ln, se = se) }
s4 <- rbindlist(lapply(names(GROUPS), function(s) { r <- mh_r(GROUPS[[s]]); k <- XS[[s]][, "S"] >= CFG$MIN_A
  data.table(syndrome_id = s, drug = ING_LIST[k], lnOR_MH = r$ln[k], se_MH = r$se[k]) }))
m4a <- merge(s4, py("D_S4a"), by = c("syndrome_id", "drug"))
check("D4", "Mantel-Haenszel ln OR and SE", nrow(m4a) == nrow(s4) && same_num(m4a$lnOR_MH.x, m4a$lnOR_MH.y, 1e-8) && same_num(m4a$se_MH.x, m4a$se_MH.y, 1e-8))
s4b <- rbindlist(lapply(names(GROUPS), function(s) { g <- ifelse(ONCO_ROW, GROUPS[[s]], ""); a <- colSums(X_DRUG[g == "S", , drop = FALSE]); c <- colSums(X_DRUG[g == "O", , drop = FALSE])
  nS <- sum(g == "S"); nO <- sum(g == "O"); k <- XS[[s]][, "S"] >= CFG$MIN_A; zero <- a == 0 | c == 0 | nS - a == 0 | nO - c == 0
  ln <- log((a + .5 * zero) * (nO - c + .5 * zero) / ((nS - a + .5 * zero) * (c + .5 * zero))); data.table(syndrome_id = s, drug = ING_LIST[k], lnOR_onc = ifelse(a[k] >= CFG$MIN_A, ln[k], NA)) }))
m4b <- merge(s4b, py("D_S4b"), by = c("syndrome_id", "drug"))
check("D4", "OR within oncology-treated patients", same_num(m4b$lnOR_onc.x, m4b$lnOR_onc.y, 1e-8))

# D5 · robustness: masking of the 3 strongest drugs, primary-suspect only, health-professional reports only
or_low <- function(a, b, c, d) ror_ci(a, b, c, d)[, 2]
s5 <- rbindlist(lapply(names(GROUPS), function(s) { g <- GROUPS[[s]]; x <- XS[[s]]; n <- SYN_N[[s]]; k <- which(x[, "S"] >= CFG$MIN_A)
  base <- or_low(x[, "S"], n["S"] - x[, "S"], x[, "O"], n["O"] - x[, "O"]); cand <- which(base > 1 & x[, "S"] >= CFG$MIN_A)
  maskers <- head(cand[order(-x[cand, "S"], ING_LIST[cand], method = "radix")], 3); keep_r <- rowSums(X_DRUG[, maskers, drop = FALSE]) == 0
  cnt <- function(gg, X = X_DRUG) { a <- colSums(X[gg == "S", , drop = FALSE]); c <- colSums(X[gg == "O", , drop = FALSE]); or_low(a, sum(gg == "S") - a, c, sum(gg == "O") - c) }
  lm_ <- cnt(ifelse(keep_r, g, "")); lm_[maskers] <- base[maskers]
  data.table(syndrome_id = s, drug = ING_LIST[k], low_base = base[k], low_masked = lm_[k], low_PS_only = cnt(g, X_PS)[k], low_HCP_only = cnt(ifelse(REP$hcp, g, ""))[k],
             maskers = paste(tolower(ING_LIST[maskers]), collapse = ", ")) }))
m5 <- merge(s5, py("D_S5"), by = c("syndrome_id", "drug"))
check("D5", "lower CI in the four analyses and maskers", nrow(m5) == nrow(s5) && all(sapply(c("low_base", "low_masked", "low_PS_only", "low_HCP_only"),
      function(v) same_num(m5[[paste0(v, ".x")]], m5[[paste0(v, ".y")]], 1e-8))) && all(m5$maskers.x == m5$maskers.y))

# D6 · syndrome completeness RR with ratio-estimator (cluster-robust) variance ---------------------------
s6 <- rbindlist(lapply(seq_len(nrow(SYN)), function(i) { s <- SYN$syndrome_id[i]; g <- GROUPS[[s]]; y <- rowSums(X_PT[, unique(SYN$pts_l[[i]]), drop = FALSE])
  rows <- g %in% c("S", "R"); Xr <- X_DRUG[rows, ]; yr <- y[rows]; Tr <- REP$n_pt[rows]; k <- XS[[s]][, "S"] >= CFG$MIN_A
  Y1 <- drop(crossprod(Xr, yr)); T1 <- drop(crossprod(Xr, Tr)); Y0 <- sum(yr) - Y1; T0 <- sum(Tr) - T1; r1 <- Y1 / T1; r0 <- Y0 / T0
  yy1 <- drop(crossprod(Xr, yr^2)); yT1 <- drop(crossprod(Xr, yr * Tr)); TT1 <- drop(crossprod(Xr, Tr^2))
  v1 <- (yy1 - 2 * r1 * yT1 + r1^2 * TT1) / Y1^2; v0 <- ((sum(yr^2) - yy1) - 2 * r0 * (sum(yr * Tr) - yT1) + r0^2 * (sum(Tr^2) - TT1)) / Y0^2
  data.table(syndrome_id = s, drug = ING_LIST[k], lnRR = log(r1 / r0)[k], se = sqrt(pmax(v1, 0) + pmax(v0, 0))[k]) }))
m6 <- merge(s6, py("D_S6a"), by = c("syndrome_id", "drug"))
check("D6", "completeness ln RR and SE (within the cluster)", nrow(m6) == nrow(s6) && same_num(m6$lnRR.x, m6$lnRR.y, 1e-8) && same_num(m6$se.x, m6$se.y, 1e-6))

# D7 · embedding specificity: mean NSG logit (PT target · drug context) over the syndrome PTs vs random PT sets
L_NSG <- EMB[["NSG-reaction2drug"]] %*% t(CTX_R2D); colnames(L_NSG) <- sub("^D:", "", rownames(CTX_R2D))
set.seed(11); s7 <- rbindlist(lapply(seq_len(nrow(SYN)), function(i) { s <- SYN$syndrome_id[i]; S <- intersect(unique(SYN$pts_l[[i]]), rownames(L_NSG))
  pool <- intersect(CLUSTERED, rownames(L_NSG)); k <- intersect(ING_LIST[XS[[s]][, "S"] >= CFG$MIN_A], colnames(L_NSG)); if (length(S) < 2) return(NULL)
  aff <- colMeans(L_NSG[S, k, drop = FALSE]); null <- t(replicate(300, colMeans(L_NSG[sample(pool, length(S)), k, drop = FALSE])))
  data.table(syndrome_id = s, drug = k, affinity = aff, z = (aff - colMeans(null)) / apply(null, 2, sd)) }))
m7 <- merge(s7, py("D_S7a"), by = c("syndrome_id", "drug"))
check("D7", "observed drug-syndrome affinity (exact)", same_num(m7$affinity.x, m7$affinity.y, 1e-6), sprintf("%d pairs", nrow(m7)))
rz <- cor(m7$z, m7$score, use = "complete.obs")
check("D7", "z-scores from independent permutations agree (Pearson r > 0.95)", rz > 0.95, sprintf("r = %.3f", rz))

# D8 · drug-PT signal network (ROR lower CI > 1, a >= 3): hypergeometric enrichment and personalised PageRank
A <- summary(crossprod(X_DRUG, X_PT)); A <- as.data.table(A)[x >= 3]                # i = drug, j = PT, x = co-reports
A[, `:=`(b = ING_FREQ[i] - x, c = PT_CFREQ[j] - x)][, d := N_ICSR - x - b - c][, low := log(x * d / (b * c)) - Z * sqrt(1 / x + 1 / b + 1 / c + 1 / d)]
E8 <- A[is.finite(low) & low > 0 & ING_FREQ[i] >= 3 & PT_CFREQ[j] >= 3]
check("D8", "number of signal edges in the network", nrow(E8) == py("D8_network_size")$edges, format(nrow(E8), big.mark = ","))
EDGE_PT <- split(PT_LIST[E8$j], ING_LIST[E8$i])
s8 <- rbindlist(lapply(seq_len(nrow(SYN)), function(i) { s <- SYN$syndrome_id[i]; S <- unique(SYN$pts_l[[i]]); U <- union(CLUSTERED, S)
  k <- ING_LIST[XS[[s]][, "S"] >= CFG$MIN_A]; ks <- sapply(k, function(d) sum(EDGE_PT[[d]] %in% S)); nd <- sapply(k, function(d) sum(EDGE_PT[[d]] %in% U))
  data.table(syndrome_id = s, drug = k, k = ks, p = phyper(ks - 1, length(S), length(U) - length(S), nd, lower.tail = FALSE)) }))
m8 <- merge(s8, py("D_S8a"), by = c("syndrome_id", "drug"))
check("D8", "hypergeometric enrichment (k and p)", all(m8$k.x == m8$k.y) && same_num(m8$p.x, m8$p.y, 1e-6))
G8 <- graph_from_data_frame(data.frame(from = paste0("D:", ING_LIST[E8$i]), to = paste0("P:", PT_LIST[E8$j]), weight = E8$low), directed = FALSE)
ex <- SYN$syndrome_id[1]; S <- paste0("P:", unique(SYN$pts_l[[1]])); U <- paste0("P:", union(CLUSTERED, SYN$pts_l[[1]]))
dr <- intersect(paste0("D:", ING_LIST[XS[[ex]][, "S"] >= CFG$MIN_A]), V(G8)$name)
enr <- sapply(dr, function(d) { pr <- page_rank(G8, damping = 0.85, personalized = as.numeric(V(G8)$name == d), weights = E(G8)$weight)$vector
  (sum(pr[intersect(S, names(pr))]) / sum(pr[intersect(U, names(pr))])) / (length(S) / length(U)) })
p8c <- py("D_S8c")[syndrome_id == ex]; rp <- cor(log(enr), log(p8c[match(sub("^D:", "", dr), drug), enrichment]), use = "complete.obs")
check("D8", sprintf("personalised PageRank enrichment, %s (igraph PRPACK vs 60 power iterations; r > 0.99)", ex), rp > 0.99, sprintf("r = %.4f", rp))

# D9 · Weibull time-to-onset (maximum likelihood) and month-by-month stability of IC025 ----------------------------------
TTO[, row := match(primaryid, PIDS)]; TTO <- TTO[!is.na(row)]
weibull_mle <- function(t) {                                                # MLE of (ln shape, ln scale), as in Python
  t <- t + 0.5; lt <- log(t); n <- length(t)
  nll <- function(p) { k <- exp(min(max(p[1], -4), 4)); lam <- exp(p[2]); -(n * log(k) - n * k * log(lam) + (k - 1) * sum(lt) - sum((t / lam)^k)) }
  exp(min(max(optim(c(0, log(median(t))), nll, method = "Nelder-Mead", control = list(reltol = 1e-14, maxit = 5000))$par[1], -4), 4))   # bounded as in Python
}
s9 <- rbindlist(lapply(names(GROUPS), function(s) { g <- GROUPS[[s]]; k <- ING_LIST[XS[[s]][, "S"] >= CFG$MIN_A]
  rbindlist(lapply(k, function(d) { t <- TTO[ing == d & g[row] == "S", tto_days]; if (length(t) < 5) return(NULL)
    data.table(syndrome_id = s, drug = d, n_tto = length(t), shape = weibull_mle(t)) })) }))
p9 <- py("D_S9"); m9 <- merge(s9, p9, by = c("syndrome_id", "drug"))
check("D9", "Weibull shape by maximum likelihood (relative diff < 1%)", nrow(m9) == nrow(p9) && all(m9$n_tto.x == m9$n_tto.y) &&
      same_num(m9$shape.x, m9$shape.y, 0.01), sprintf("%d pairs", nrow(m9)))
mc <- table(REP$month); PER <- sort(names(mc)[nchar(names(mc)) == 6 & grepl("^[0-9]+$", names(mc)) & mc >= 0.01 * N_ICSR], method = "radix")
if (length(PER) >= 4) {
  pidx <- pmin(pmax(findInterval(suppressWarnings(as.numeric(REP$month)), as.numeric(PER)), 1), length(PER)); pidx[is.na(pidx)] <- length(PER)   # as Python: missing month sorts last
  s9b <- rbindlist(lapply(names(GROUPS), function(s) { g <- GROUPS[[s]]; k <- XS[[s]][, "S"] >= CFG$MIN_A
    U <- outer(seq_along(PER), seq_along(PER), "<=")                          # cumulative sums over months by matrix product
    per <- function(sel) matrix(vapply(seq_along(PER), function(p) colSums(X_DRUG[sel & pidx == p, k, drop = FALSE]), numeric(sum(k))), nrow = sum(k))
    cumS <- t(per(g == "S") %*% U); cumO <- t(per(g == "O") %*% U)
    nS <- cumsum(sapply(seq_along(PER), function(p) sum(g == "S" & pidx == p))); nO <- cumsum(sapply(seq_along(PER), function(p) sum(g == "O" & pidx == p)))
    ic <- ic025(cumS, (cumS + cumO) * nS / pmax(nS + nO, 1)); sig <- ic > 0 & cumS >= CFG$MIN_A
    stab <- apply(sig, 2, function(v) if (any(v)) mean(v[which(v)[1]:length(v)]) else 0)
    data.table(syndrome_id = s, drug = ING_LIST[k], stability = stab) }))
  m9b <- merge(s9b, py("D_S9b"), by = c("syndrome_id", "drug"))
  check("D9", "month-by-month stability of IC025", nrow(m9b) == nrow(s9b) && same_num(m9b$stability.x, m9b$stability.y, 1e-9), paste(range(PER), collapse = "-"))
} else info("D9", "month-by-month stability not computed", sprintf("%d months", length(PER)))

# D10 · composite (mean percentile rank of the component strategies), consensus votes and triage rule -----
code_of <- c("Mod2c", "S1", "S2b", "S3b", "S4a", "S5", "S6a", "S7a", "S8a", "S9", "S9b", "S10a", "S10c")
comp <- py("D_S10b"); comp_cols <- grep("^(Mod2c|S[0-9]+[a-z]?) · ", names(comp), value = TRUE); comp_cols <- comp_cols[!grepl("_flag$", comp_cols)]
pct_rank <- function(x) { r <- rank(x, ties.method = "average", na.last = "keep"); r / sum(!is.na(x)) }
key <- PAIRS[, .(syndrome_id, drug)]
R <- sapply(comp_cols, function(cc) { f <- py(paste0("D_", sub(" · .*", "", cc))); v <- f[key, on = c("syndrome_id", "drug"), score]; pct_rank(as.numeric(v)) })
comp_r <- rowMeans(R, na.rm = TRUE); mc10 <- comp[key, on = c("syndrome_id", "drug"), score]
check("D10", "composite score (mean percentile rank)", same_num(comp_r, mc10, 1e-9), sprintf("%d components: %s", length(comp_cols), paste(sub(" · .*", "", comp_cols), collapse = ",")))
fl <- function(code) { f <- py(paste0("D_", code)); f[key, on = c("syndrome_id", "drug"), flag] %in% c(TRUE, "True") }
tri_r <- fl("Mod2c") & fl("S3b") & fl("S5"); tri_py <- fl("S10e")
check("D10", "triage rule Mod2c AND S3b AND S5", all(tri_r == tri_py), sprintf("%d pairs pass", sum(tri_r)))

# E1 · concordance of the strategies: Spearman correlation over the pairs both can estimate (>= 30) ------
RHO_py <- py("E1_strategy_concordance_spearman"); codes <- names(RHO_py)[-1]
S_ <- sapply(codes, function(cd) as.numeric(py(paste0("D_", cd))[key, on = c("syndrome_id", "drug"), score]))
sp <- function(x, y) { ok <- !is.na(x) & !is.na(y); if (sum(ok) < 30) return(NA_real_); cor(rank(x[ok]), rank(y[ok])) }
RHO_r <- outer(codes, codes, Vectorize(function(a, b) sp(S_[, a], S_[, b]))); dimnames(RHO_r) <- list(codes, codes)
M_py <- as.matrix(RHO_py[, -1]); rownames(M_py) <- RHO_py[[1]]
check("E1", "Spearman concordance matrix of the strategies", same_num(RHO_r[codes, codes], M_py[codes, codes], 1e-9), sprintf("%d strategies", length(codes)))
png(file.path(RFIG, "E1_concordance_R.png"), 1100, 1000, res = 130); heatmap(RHO_r, symm = TRUE, col = hcl.colors(21, "Blue-Red 3"), zlim = c(-1, 1), margins = c(6, 6),
                                                                         main = "E1 (R) · Spearman concordance"); dev.off()

# E2 · case dossiers: syndrome reports with the drug, dechallenge / rechallenge, sex, median age -----------
DOS <- fromJSON(file.path(OUT, "reports", "E2_signal_dossiers.json"), simplifyVector = FALSE); dm_ <- DEMO_L[match(PIDS, primaryid)]
ok <- all(sapply(DOS, function(D) { g <- GROUPS[[D$syndrome$id]]; rows <- which(g == "S" & X_DRUG[, D$drug] > 0); pids <- PIDS[rows]
  dc <- DECHAL[primaryid %in% pids & ing == D$drug]
  length(rows) == D$counts$syndrome_icsrs_with_drug && sum(dc$dechal_known) == D$dechallenge_rechallenge$dechallenge_known &&
    sum(dc$rechal_pos) == D$dechallenge_rechallenge$rechallenge_positive && abs(round(mean(dm_$sex[rows] == "F"), 2) - D$population$female_share) < 1e-9 }))
check("E2", "dossier numbers (reports, dechallenge, rechallenge, female share)", ok, sprintf("%d dossiers", length(DOS)))

# F1 · the rule-based Bradford Hill assessor re-implemented in R (same thresholds) -> same categories ------
EV <- fromJSON(file.path(OUT, "reports", "F1_signal_evaluation.json"), simplifyVector = FALSE)
low_of <- function(s) if (is.null(s)) NA_real_ else as.numeric(sub("–.*", "", sub(".*\\(", "", s)))
SIG_BOTH <- p3[`signal vs cluster` %in% c(TRUE, "True") & `signal vs other clusters` %in% c(TRUE, "True"), .(syndrome_id, drug)]
rule_r <- function(D, L, P) {
  dp <- D$disproportionality; tm <- D$temporality; dc <- D$dechallenge_rechallenge
  aor <- low_of(dp$adjusted_OR_all_cosuspects_S3b); ror <- low_of(dp$ROR_vs_other_clusters); vn <- as.numeric(strsplit(dp$strategies_flagging, "/")[[1]])
  r <- c(strength = if (isTRUE(aor > 2) || isTRUE(ror > 3)) "supports" else if (isTRUE(aor <= 1)) "against" else "neutral",
         consistency = if (isTRUE(dp$robust_masking_PSonly_HCPonly_S5) && vn[1] >= 0.6 * vn[2]) "supports" else if (!isTRUE(dp$robust_masking_PSonly_HCPonly_S5)) "against" else "neutral",
         specificity = if (identical(dp$S1_profile, "syndrome-specific") && isTRUE((if (is.null(dp$syndrome_completeness_RR_S6a)) 0 else dp$syndrome_completeness_RR_S6a) > 1)) "supports"
                       else if (identical(dp$S1_profile, "cluster-level only")) "against" else "neutral",
         temporality = if (is.null(tm$tto_n) || tm$tto_n < 5) "not assessable" else if (tm$median_tto_days <= 365) "supports" else "neutral",
         biological_gradient = "not assessable",
         plausibility = if (grepl("^(established|emerging)", P$evidence_level)) "supports" else "neutral",
         coherence = if (startsWith(L$label_status, "labelled")) "supports" else "neutral",
         experiment = if (dc$rechallenge_positive >= 1) "supports" else if (dc$dechallenge_known >= 3 && dc$dechallenge_positive / dc$dechallenge_known >= 0.5) "supports"
                      else if (dc$dechallenge_known >= 5 && dc$dechallenge_positive / dc$dechallenge_known < 0.2) "against" else "not assessable",
         analogy = if (nrow(SIG_BOTH[syndrome_id == D$syndrome$id & drug != D$drug & drug %in% names(ONCO_CLASS)[ONCO_CLASS == D$oncology_class]])) "supports" else "neutral")
  top3 <- head(D$indications$top, 3); hard <- any(sapply(top3, function(i) isTRUE(i$cardiometabolic_PT) || isTRUE(i$in_syndrome))) || !is.null(D$possible_bystander_of)
  sup <- sum(r == "supports"); ag <- sum(r == "against")
  if (hard && r[["strength"]] != "supports") "likely confounded or artefact" else if (startsWith(L$label_status, "labelled")) "known (labelled) association"
  else if (sup >= 4 && ag == 0) "new potential signal — prioritise for clinical review" else if (sup >= 2) "possible signal — monitor" else "insufficient evidence"
}
cat_r <- sapply(EV, function(e) { L <- e$label; P <- e$literature                    # rule-based statuses (before any language model)
  if (!is.null(L$label_status_rule)) L$label_status <- L$label_status_rule; if (!is.null(P$evidence_level_rule)) P$evidence_level <- P$evidence_level_rule
  rule_r(e$dossier, L, P) }); f2 <- py("F2_signal_evaluation")
check("F1", "rule-based Bradford Hill category reproduced in R", all(cat_r[f2$signal_id] == f2$`rule-based category`), paste(names(table(cat_r)), table(cat_r), collapse = "; "))

# F2 · Bradford Hill matrix (ggplot) and consistency of the summary columns ------------------------------
CRIT <- c("strength", "consistency", "specificity", "temporality", "biological_gradient", "plausibility", "coherence", "experiment", "analogy")
check("F2", "'supporting criteria' = number of criteria rated 'supports'", all(rowSums(f2[, CRIT, with = FALSE] == "supports") == f2$`supporting criteria`))
long <- melt(f2[, c("signal_id", "drug", CRIT), with = FALSE], id.vars = c("signal_id", "drug"), variable.name = "criterion", value.name = "rating")
ggsave(file.path(RFIG, "F2_bradford_hill_R.png"), width = 9, height = 0.28 * nrow(f2) + 2, dpi = 150, limitsize = FALSE,
       ggplot(long, aes(criterion, paste(signal_id, tolower(drug)), fill = rating)) + geom_tile(colour = "grey80") +
         scale_fill_manual(values = c(supports = "#1baf7a", neutral = "#e9e7df", against = "#e04848", `not assessable` = "white")) +
         labs(x = NULL, y = NULL, title = "F2 (R) · Bradford Hill assessment") + theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1)))

# H1 · candidate pairs: 2×2×2 counts, interacting role, interaction PTs, countries and distinct cases recomputed in R
HCFG <- fromJSON(file.path(OUT, "reports", "H1_config.json")); H1 <- py("H1_candidate_pairs")
XB <- X_DRUG; XB@x[] <- 1
di <- DRUG_L[role_cod == "I" & primaryid %in% PIDS][, src_key := fifelse(!is.na(prod_ai) & trimws(prod_ai) != "", prod_ai, drugname)]
di[is.na(src_key), src_key := "<NA>"]; ING_ALL <- rbindlist(lapply(unique(di$src_key), function(k) { v <- ingredients(if (k == "<NA>") NA else k); if (length(v)) data.table(src_key = k, ing = v) }))
di <- unique(merge(di[, .(primaryid, src_key)], ING_ALL, by = "src_key", allow.cartesian = TRUE)[ing %in% ING_LIST], by = c("primaryid", "ing"))
X_INT <- sparseMatrix(i = match(di$primaryid, PIDS), j = match(di$ing, ING_LIST), x = 1, dims = dim(XB), dimnames = list(NULL, ING_LIST))
INT_PTS <- intersect(HCFG$INTERACTION_PTS, PT_LIST); Y_INTPT <- if (length(INT_PTS)) rowSums(X_PT[, INT_PTS, drop = FALSE]) > 0 else rep(FALSE, N_ICSR)
dm <- DEMO_L[match(PIDS, primaryid)]; country <- fifelse(is.na(dm$reporter_country), "unknown", dm$reporter_country)
casekey <- paste(fifelse(is.na(dm$age_years), -1, round(dm$age_years)), fifelse(is.na(dm$sex), "UNK", dm$sex), fifelse(is.na(dm$event_dt), "", dm$event_dt))
ok_cnt <- ok_sh <- ok_div <- TRUE
for (s in unique(H1$syndrome_id)) {
  h <- H1[syndrome_id == s]; D <- union(h$drug_a, h$drug_b); S <- GROUPS[[s]] == "S"; ab <- cbind(h$drug_a, h$drug_b)
  XD <- XB[, D, drop = FALSE]; XS <- XD[S, , drop = FALSE]; Call <- as.matrix(crossprod(XD)); CS <- as.matrix(crossprod(XS))
  ok_cnt <- ok_cnt && all(CS[ab] == h$n111) && all(Call[ab] == h$n11) && all(diag(Call)[h$drug_a] == h$nA) && all(diag(CS)[h$drug_b] == h$nB1)
  XI <- X_INT[S, D, drop = FALSE]; M1 <- as.matrix(crossprod(XI, XS)); M2 <- as.matrix(crossprod(XI)); CP <- as.matrix(crossprod(XS, XS * Y_INTPT[S]))
  ok_sh <- ok_sh && same_num((M1[ab] + M1[ab[, 2:1]] - M2[ab]) / CS[ab], h$share_interacting_role, 1e-9) && same_num(CP[ab] / CS[ab], h$share_interaction_pt, 1e-9)
  NC <- Reduce(`+`, lapply(unique(country[S]), function(c) { Xc <- XS[country[S] == c, , drop = FALSE]; as.matrix(crossprod(Xc)) > 0 }))
  key <- factor(casekey[S]); XK <- (sparseMatrix(i = as.integer(key), j = seq_along(key), x = 1) %*% XS) > 0; NK <- as.matrix(crossprod(XK * 1))
  ok_div <- ok_div && all(NC[ab] == h$countries) && all(NK[ab] == h$distinct_cases)
}
check("H1", "pair counts n111, n11, nA, nB1", ok_cnt, sprintf("%s pairs in %d syndromes", format(nrow(H1), big.mark = ","), uniqueN(H1$syndrome_id)))
check("H1", "share of reports with an 'interacting' drug and with an interaction PT", ok_sh)
check("H1", "reporter countries and distinct cases behind each pair", ok_div)

# H2 · Ω (Norén et al. 2008): additive no-interaction baseline, shrinkage alpha = 0.5, Gamma credibility interval
H2 <- py("H2_omega"); a <- HCFG$DDI_CFG$ALPHA
omega_r <- function(d) with(d, {
  f00 <- (N_S - nA1 - nB1 + n111) / (N - nA - nB + n11)
  f10 <- ifelse(n10 > 0, (nA1 - n111) / n10, f00); f01 <- ifelse(n01 > 0, (nB1 - n111) / n01, f00)
  odds <- function(f) { f <- pmin(pmax(f, 0), 1 - 1e-12); f / (1 - f) }
  o00 <- odds(f00); o10 <- pmax(o00, odds(f10)); o01 <- pmax(o00, odds(f01))
  E <- (1 - 1 / (o10 + o01 - o00 + 1)) * n11; Em <- (o10 * o01 / o00) / (1 + o10 * o01 / o00) * n11
  data.table(E111 = E, omega = log2((n111 + a) / (E + a)), omega025 = log2(qgamma(0.025, n111 + a, rate = E + a)),
             omega975 = log2(qgamma(0.975, n111 + a, rate = E + a)), omega_mult = log2((n111 + a) / (Em + a))) })
om <- omega_r(H2)
check("H2", "Ω, Ω025, Ω975 and multiplicative Ω", same_num(om$omega, H2$omega, 1e-9) && same_num(om$omega025, H2$omega025, 1e-7) &&
      same_num(om$omega975, H2$omega975, 1e-7) && same_num(om$omega_mult, H2$omega_mult, 1e-9), sprintf("%s signals (Ω025 > 0)", format(sum(om$omega025 > 0), big.mark = ",")))

# H3 · network: excess edge weight, disparity-filter backbone (exact) and Louvain communities (igraph, compared by NMI)
H3 <- merge(py("H3_network_edges"), H2[, .(pair_id, syndrome_id, drug_a, drug_b, n111)], by = "pair_id"); ok_x <- ok_d <- TRUE; nmi <- c()
for (s in unique(H3$syndrome_id)) {
  h <- H3[syndrome_id == s]; D <- union(h$drug_a, h$drug_b); g <- GROUPS[[s]]; S <- g == "S"; O <- g == "O"; nS <- sum(S); nO <- sum(O)
  XD <- XB[, D, drop = FALSE]; CO <- as.matrix(crossprod(XD[O, , drop = FALSE])); aS <- colSums(XD[S, , drop = FALSE]); aO <- diag(CO)
  L1 <- log((aS + .5) / (nS + 1)) - log((aO + .5) / (nO + 1)); LAB <- log((h$n111 + .5) / (nS + 1)) - log((CO[cbind(h$drug_a, h$drug_b)] + .5) / (nO + 1))
  ex <- LAB - pmax(L1[h$drug_a], L1[h$drug_b]); ok_x <- ok_x && same_num(ex, h$excess, 1e-9)
  st <- tapply(c(h$n111, h$n111), c(h$drug_a, h$drug_b), sum); dg <- table(c(h$drug_a, h$drug_b))
  al <- function(u, w) ifelse(dg[u] > 1, (1 - w / st[u])^(dg[u] - 1), 1)
  ok_d <- ok_d && same_num(pmin(al(h$drug_a, h$n111), al(h$drug_b, h$n111)), h$p_disparity, 1e-9)
  gx <- h[excess > 0]; if (nrow(gx) < 2) next
  G <- graph_from_data_frame(gx[, .(drug_a, drug_b, weight = excess)], directed = FALSE); set.seed(SEED); cl <- membership(cluster_louvain(G, weights = E(G)$weight))
  pyc <- unique(rbind(gx[, .(n = drug_a, c = community_a)], gx[, .(n = drug_b, c = community_b)]), by = "n")
  nmi <- c(nmi, compare(cl[pyc$n], match(pyc$c, unique(pyc$c)), method = "nmi"))
}
check("H3", "excess edge weight X_AB", ok_x); check("H3", "disparity-filter p-values (backbone)", ok_d)
info("H3", "Louvain communities: igraph vs networkx (normalised mutual information, different implementations)", sprintf("median NMI %.2f", median(nmi)))

# H4 · supervised models: out-of-fold AUROC (exact) and the logistic interaction model of the example syndrome refitted by Newton-Raphson
MLC <- fromJSON(file.path(OUT, "reports", "H4_config.json"))$ML_CFG
auc_r <- function(y, s) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
oof <- py("H4_oof_predictions_example"); perf <- py("H4_ml_performance"); ex <- HCFG$EX_DDI
check("H4", sprintf("out-of-fold AUROC of %s", ex), same_num(auc_r(oof$y, oof$p_oof), perf[syndrome_id == ex, AUROC], 1e-9), sprintf("%.3f", auc_r(oof$y, oof$p_oof)))
if (!exists("REP")) REP <- DEMO_L[match(PIDS, primaryid), .(quarter, month, age_band, sex, hcp, region)][, `:=`(n_pt = rowSums(X_PT), n_sus = rowSums(X_DRUG))]
if (!exists("COV")) {                                                     # covariates of cell C4 (same construction as block D3)
  dum <- function(v, prefix) { lv <- sort(unique(as.character(v)), method = "radix")[-1]; m <- sapply(lv, function(l) as.numeric(v == l)); colnames(m) <- paste0(prefix, "_", lv); m }
  cov_ <- cbind(dum(REP$age_band, "age_band"), dum(REP$sex, "sex"), dum(REP$region, "region"), hcp = as.numeric(REP$hcp), log_n_pt = log(REP$n_pt),
                log_n_suspects = log(pmax(REP$n_sus, 1)), if (uniqueN(REP$quarter) > 1) dum(REP$quarter, "q"))
  sdv <- apply(cov_, 2, sd); sdv[sdv == 0] <- 1; COV <- sweep(sweep(cov_, 2, colMeans(cov_)), 2, sdv, "/")
}
systematic <- function(r, n) if (length(r) <= n) r else r[1 + (as.numeric(0:(n - 1)) * (length(r) - 1)) %/% max(n - 1, 1)]
ml_rows <- function(g, mx = MLC$MAX_ROWS) { s <- which(g == "S"); o <- which(g == "O")
  if (length(s) + length(o) > mx) { s <- systematic(s, max(mx %/% 2, mx - length(o))); o <- systematic(o, mx - length(s)) }; sort(c(s, o)) }
map_logit <- function(X, y, pv = MLC$PRIOR_VAR) {                         # MAP with N(0, pv) priors, intercept free: Newton-Raphson + Laplace SE
  Xi <- cbind(1, X); pen <- c(0, rep(1 / pv, ncol(X))); b <- numeric(ncol(Xi))
  obj <- function(b) { e <- as.numeric(Xi %*% b); sum(pmax(e, 0) + log1p(exp(-abs(e))) - y * e) + 0.5 * sum(pen * b^2) }
  H <- function(b) { p <- plogis(as.numeric(Xi %*% b)); as.matrix(crossprod(Diagonal(x = sqrt(p * (1 - p))) %*% Xi)) + diag(pen) }
  for (it in 1:100) { p <- plogis(as.numeric(Xi %*% b)); st <- solve(H(b), as.numeric(crossprod(Xi, y - p)) - pen * b); f0 <- obj(b); t <- 1
    while (obj(b + t * st) > f0 && t > 1e-8) t <- t / 2; b <- b + t * st; if (max(abs(t * st)) < 1e-8) break }
  list(b = b[-1], se = sqrt(diag(solve(H(b))))[-1])
}
mlp <- merge(py("H4_ml_pairs"), H2[, .(pair_id, syndrome_id, drug_a, drug_b)], by = "pair_id")[syndrome_id == ex]
D <- py("H4_logit_main_effects")[syndrome_id == ex, drug]; g <- GROUPS[[ex]]; rows <- ml_rows(g); y <- as.numeric(g[rows] == "S")
XD <- XB[rows, D, drop = FALSE]; XP <- do.call(cbind, lapply(seq_len(nrow(mlp)), function(k) XD[, mlp$drug_a[k]] * XD[, mlp$drug_b[k]]))
fit <- map_logit(cbind(XD, Matrix(XP, sparse = TRUE), Matrix(COV[rows, ], sparse = TRUE)), y)
bi <- fit$b[length(D) + seq_len(nrow(mlp))]; dmax <- max(abs(bi - mlp$beta_int))
check("H4", sprintf("logistic interaction coefficients β_AB of %s (|diff| < 0.001)", ex), dmax < 1e-3, sprintf("max |diff| %.1e over %d terms", dmax, nrow(mlp)))

# H5 · AUROC / AUPRC of every score against the Ω reference (point estimates), concordance and consensus
auprc_r <- function(y, s) { o <- order(-s); y <- y[o]; s <- s[o]; last <- c(s[-1] != s[-length(s)], TRUE)   # sklearn average_precision_score
  tp <- cumsum(y)[last]; k <- which(last); prec <- tp / k; rec <- tp / sum(y); sum(diff(c(0, rec)) * prec) }
ALL_H <- py("H5_all_ddi_scores"); ev <- py("H5_performance_vs_reference")[reference == "Ω reference"]
sc <- c("Ω multiplicative" = "omega_mult", "network excess X_AB" = "excess", "logistic interaction β_AB" = "beta_int", "GBM PD contrast" = "pd_ic")
ok <- all(sapply(names(sc), function(k) { v <- ALL_H[[sc[k]]]; m <- !is.na(v); y <- as.numeric(ALL_H$omega_signal[m] %in% c(TRUE, "True"))
  same_num(auc_r(y, v[m]), ev[score == k, AUROC], 1e-9) && same_num(auprc_r(y, v[m]), ev[score == k, AUPRC], 1e-9) }))
check("H5", "AUROC and AUPRC of the network and ML scores against Ω025 > 0", ok)
flags <- sapply(c("omega_signal", "network_signal", "logit_signal", "gbm_signal"), function(c) ALL_H[[c]] %in% c(TRUE, "True"))
cons <- sum(flags[, 1] & rowSums(flags) >= 2 & !(ALL_H$single_source %in% c(TRUE, "True")))
check("H5", "number of consensus DDI candidates", cons == nrow(py("H5_consensus_ddi_candidates")), sprintf("%d candidates", cons))

# G1 · every file listed in INDEX.csv exists; summary of the R tests --------------------------------------
idx <- fread(file.path(OUT, "INDEX.csv")); check("G1", "all indexed outputs exist", all(file.exists(file.path(OUT, idx$file))), sprintf("%d files", nrow(idx)))
fwrite(RESULTS, file.path(OUT, "R_replication_results.csv"))
cat(sprintf("\nR replication: %d PASS, %d FAIL, %d INFO -> %s\n", sum(RESULTS$status == "PASS"), sum(RESULTS$status == "FAIL"), sum(RESULTS$status == "INFO"),
            file.path(OUT, "R_replication_results.csv")))
print(sessionInfo())
