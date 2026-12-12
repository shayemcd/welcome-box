# Welcome-box field experiment: exact 95% CIs, standardized effects,
# multiple-testing adjustment, gtsummary balance tables, selection sensitivity, and power.
# Set WELCOME_BOX_DATA / WELCOME_BOX_OUTPUT to override default directories.
# Standardized contrasts divide estimates and CIs by the observed arms-combined SD.

if (!requireNamespace("here", quietly = TRUE)) stop("Install the here package first.")
local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  script <- if (length(source_files)) tail(source_files, 1)[[1]] else if (length(file_arg)) sub("^--file=", "", file_arg[1]) else stop("Cannot locate this script.")
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  old_dir <- setwd(dirname(dirname(normalizePath(script, mustWork = TRUE))))
  on.exit(setwd(old_dir))
  here::i_am("scripts/4.ci_effectsizes_selection_power.R", uuid = "a805ef2d-3d5c-479f-8355-d9d2a89d2fe5")
})

suppressMessages({
  library(dplyr); library(tidyr); library(lme4); library(lmerTest)
  library(emmeans); library(pwr); library(sandwich); library(lmtest); library(gtsummary)
})
set.seed(42)
emm_options(lmerTest.limit = 5000, pbkrtest.limit = 5000)

DATA <- Sys.getenv("WELCOME_BOX_DATA", unset = here::here("data", "hashed"))
OUT  <- Sys.getenv("WELCOME_BOX_OUTPUT", unset = here::here())
if (!dir.exists(DATA) || !dir.exists(OUT)) stop("Data and output directories must exist.")
sink(file.path(OUT, "4.results_output.txt"), split = FALSE)

load(file.path(DATA, "surveys1-6.RData"))
e <- new.env(); load(file.path(DATA, "survey1_and_6_analysis.RData"), envir = e)
df <- df %>% ungroup() %>% mutate(id = as.character(id))
frame <- e$df_demogr %>% mutate(id = as.character(id))

`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a
lev <- function(x) factor(x, levels = c("control", "box"))
walk2 <- function(b) factor(
  ifelse(is.na(b), NA_character_, ifelse(b %in% c("Very Car-Dependent", "Car-Dependent"), as.character(b), "Walkable")),
  levels = c("Very Car-Dependent", "Car-Dependent", "Walkable")
)
origin_lv <- c("Another address within the same county", "Another North Carolina county", "Out of state")
short <- c("Same county", "Another NC county", "Out of state")

rows <- list()
add <- function(family, analysis, label, est, lo, hi, p, sd, n = NA) {
  rows[[length(rows) + 1]] <<- data.frame(
    family = family, analysis = analysis, label = label, est = est,
    ci_lo = lo, ci_hi = hi, p = p, d = est / sd, d_lo = lo / sd, d_hi = hi / sd, n = n
  )
}
from_emm <- function(s, family, analysis, label, sd, n = NA, bycol = NULL) {
  s <- as.data.frame(s)
  for (i in seq_len(nrow(s))) {
    lb <- if (is.null(bycol)) label else paste(label, short[match(as.character(s[[bycol]][i]), origin_lv)] %||% as.character(s[[bycol]][i]))
    add(family, analysis, lb, s$estimate[i], s$lower.CL[i], s$upper.CL[i], s$p.value[i], sd, n)
  }
}

# ---------------------------------------------------------------- Survey 1 (H1 & subgroups)
s1 <- df %>% filter(survey == 1) %>% mutate(condition = lev(condition))
q <- quantile(s1$milesdriven, c(.25, .75), na.rm = TRUE); iq <- IQR(s1$milesdriven, na.rm = TRUE)
s1$keep <- !is.na(s1$milesdriven) & s1$milesdriven > q[1] - 1.5 * iq & s1$milesdriven < q[2] + 1.5 * iq
s1$wk <- walk2(s1$walkability_score_bucket)
s1$origin <- factor(s1$move_from, levels = origin_lv)

a <- s1 %>% filter(keep) %>% left_join(
  e$df1 %>% transmute(
    id = as.character(id),
    age = suppressWarnings(as.numeric(as.character(age))),
    drove_alone_before = factor(ifelse(!is.na(transport_before_3), "Yes", "No")),
    walked_before = factor(ifelse(!is.na(transport_before_1), "Yes", "No"))
  ), by = "id"
) %>% mutate(days_since_movein = as.numeric(days_since_movein_s1))
b <- s1 %>% filter(!is.na(milesdriven))
cat("Survey 1: N =", nrow(s1), "| with miles =", nrow(b), "| outlier-excluded =", nrow(a), "\n")
cat("Arm n (excluded sample):", paste(names(table(a$condition)), table(a$condition)), "\n\n")

for (nm in c("excl", "full")) {
  dd <- if (nm == "excl") a else b
  for (y in c("milesdriven_alone", "percentalonedrives_1")) {
    sd_y <- sd(dd[[y]], na.rm = TRUE)
    for (spec in list(list(sfx = "", rhs = "condition + area + days_since_movein_s1"),
                      list(sfx = " unadj", rhs = "condition"))) {
      m <- lm(as.formula(paste(y, "~", spec$rhs)), dd)
      ci <- confint(m)["conditionbox", ]; sm <- summary(m)$coef["conditionbox", ]
      add("H1", paste0("S1 ", nm, spec$sfx), y, sm[1], ci[1], ci[2], sm[4], sd_y, nrow(dd))
    }
  }
}

sdA <- sd(a$milesdriven_alone, na.rm = TRUE); sdP <- sd(a$percentalonedrives_1, na.rm = TRUE); sdT <- sd(a$milesdriven, na.rm = TRUE)
sub_s1 <- function(y, g, sdv, label) {
  m <- lm(as.formula(paste(y, "~ condition *", g, "+ area + days_since_movein_s1")), a)
  s <- summary(contrast(emmeans(m, as.formula(paste("~ condition |", g))), "revpairwise"), infer = c(TRUE, TRUE))
  from_emm(s, "S1 subgroup", paste(label, "by", g), "box-control", sdv, nrow(a), bycol = g)
  av <- anova(m)
  cat("Omnibus condition x", g, "on", y, ": F =", round(av[paste0("condition:", g), "F value"], 3),
      " p =", round(av[paste0("condition:", g), "Pr(>F)"], 4), "\n")
}
sub_s1("milesdriven_alone", "origin", sdA, "miles")
sub_s1("percentalonedrives_1", "origin", sdP, "share")
sub_s1("milesdriven", "origin", sdT, "total miles")
sub_s1("milesdriven_alone", "wk", sdA, "miles")
sub_s1("percentalonedrives_1", "wk", sdP, "share")

for (y in c("milesdriven_alone", "milesdriven")) {
  m <- lm(as.formula(paste(y, "~ condition * origin + area + days_since_movein_s1")), a)
  term <- "conditionbox:originAnother North Carolina county"
  ct <- confint(m)[term, ]; sm <- summary(m)$coef[term, ]
  cat("Interaction (NC county vs same county),", y, ": b =", round(sm[1], 2), " CI [", round(ct[1], 1), ",", round(ct[2], 1), "] p =", round(sm[4], 4), "\n")
}
cat("\n")

# ---------------------------------------------------------------- Follow-up panel (H2 & subgroups)
ids2 <- unique(df$id[df$survey != 1])
base <- df %>% filter(survey == 1) %>% transmute(
  id, condition = lev(condition), city = area, days_since_movein_s1,
  move_from, wk = walk2(walkability_score_bucket), milesS1 = milesdriven_alone, pctS1 = percentalonedrives_1
)
build_rp <- function(dat) {
  dat %>% filter(id %in% ids2) %>% group_by(id, time_pre) %>%
    summarise(mean_percent = mean(percentalonedrives_1, na.rm = TRUE), mean_absolute = mean(milesdriven_alone, na.rm = TRUE),
              nr_surveys = n(), .groups = "drop") %>%
    group_by(id) %>% mutate(nr_surveys = sum(nr_surveys)) %>% ungroup() %>%
    left_join(base, by = "id") %>% filter(!is.na(move_from)) %>%
    mutate(time_pre = factor(time_pre, levels = c("post", "follow-up")), origin = factor(move_from, levels = origin_lv))
}
rp <- build_rp(df)
cat("Follow-up respondents:", n_distinct(rp$id), "| arms:", paste(names(table(base$condition[base$id %in% rp$id])), table(base$condition[base$id %in% rp$id])), "\n")
s1_arms <- table(df$condition[df$survey == 1]); fu_arms <- table(base$condition[base$id %in% rp$id])
cat("Follow-up completion among Survey 1 respondents:\n")
print(prop.test(x = as.numeric(fu_arms[c("box", "control")]), n = as.numeric(s1_arms[c("box", "control")])))

rp_s1 <- rp %>% filter(time_pre == "post")
sdA2 <- sd(rp_s1$mean_absolute, na.rm = TRUE); sdP2 <- sd(rp_s1$mean_percent, na.rm = TRUE)

fit_h2 <- function(y, dat, sdv, analysis, n) {
  m <- lmer(as.formula(paste(y, "~ time_pre * condition + nr_surveys + city + days_since_movein_s1 + (1|id)")), dat)
  em <- emmeans(m, ~ time_pre * condition)
  ch <- summary(contrast(emmeans(m, ~ time_pre | condition), "revpairwise"), infer = c(TRUE, TRUE))
  for (i in 1:2) add("H2", analysis, paste(y, "change", ch$condition[i]), ch$estimate[i], ch$lower.CL[i], ch$upper.CL[i], ch$p.value[i], sdv, n)
  did <- summary(contrast(em, list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE))
  add("H2", analysis, paste(y, "box change - control change"), did$estimate, did$lower.CL, did$upper.CL, did$p.value, sdv, n)
  fu <- summary(pairs(emmeans(m, ~ condition | time_pre), reverse = TRUE), infer = c(TRUE, TRUE))
  for (i in 1:2) add("H2", analysis, paste(y, "box-control at", fu$time_pre[i]), fu$estimate[i], fu$lower.CL[i], fu$upper.CL[i], fu$p.value[i], sdv, n)
  invisible(m)
}
fit_h2("mean_absolute", rp, sdA2, "S1->follow-up", n_distinct(rp$id))
fit_h2("mean_percent", rp, sdP2, "S1->follow-up", n_distinct(rp$id))

rp_ex <- build_rp(df %>% filter(is.na(milesdriven) | milesdriven < 349)) %>%
  filter(!is.na(mean_absolute)) %>% group_by(id) %>% filter(n() == 2) %>% ungroup()
cat("Outlier-excluded follow-up respondents (>=349 records dropped):", n_distinct(rp_ex$id), "\n")
fit_h2("mean_absolute", rp_ex, sd(rp_ex$mean_absolute[rp_ex$time_pre == "post"], na.rm = TRUE), "S1->follow-up, <349", n_distinct(rp_ex$id))

d16 <- df %>% filter(survey %in% c(1, 6), id %in% df$id[df$survey == 6]) %>% mutate(condition = lev(condition), sv = factor(survey))
for (y in c("milesdriven_alone", "percentalonedrives_1")) {
  m <- lm(as.formula(paste(y, "~ condition * sv + area")), d16)
  ch <- summary(contrast(emmeans(m, ~ sv | condition), "revpairwise"), infer = c(TRUE, TRUE))
  sdv <- sd(d16[[y]][d16$survey == 1], na.rm = TRUE)
  for (i in 1:2) add("H2", "S1->S6", paste(y, "change", ch$condition[i]), ch$estimate[i], ch$lower.CL[i], ch$upper.CL[i], ch$p.value[i], sdv, n_distinct(d16$id))
  did <- summary(contrast(emmeans(m, ~ sv * condition), list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE))
  add("H2", "S1->S6", paste(y, "box change - control change"), did$estimate, did$lower.CL, did$upper.CL, did$p.value, sdv, n_distinct(d16$id))
}

dbox <- df %>% filter(condition == "box")
for (y in c("milesdriven_alone", "percentalonedrives_1")) {
  m <- lmer(as.formula(paste(y, "~ survey + area + (1|id)")), dbox)
  sm <- summary(m)$coef["survey", ]; ci <- confint(m, "survey", method = "Wald")
  add("A3", "box trend per survey, all box respondents", y, sm[1], ci[1, 1], ci[1, 2], sm[5], NA, n_distinct(dbox$id[!is.na(dbox[[y]])]))
}
dbox$post <- factor(ifelse(dbox$survey == 1, "S1", "later"), levels = c("S1", "later"))
m <- lmer(milesdriven_alone ~ post + area + (1|id), dbox)
sm <- summary(m)$coef["postlater", ]; ci <- confint(m, "postlater", method = "Wald")
add("A3", "box: all later records vs S1", "milesdriven_alone", sm[1], ci[1, 1], ci[1, 2], sm[5], NA, n_distinct(dbox$id[!is.na(dbox$milesdriven_alone)]))

sub_fu <- function(y, g, sdv, label) {
  m <- lmer(as.formula(paste(y, "~ time_pre * condition *", g, "+ nr_surveys + city + days_since_movein_s1 + (1|id)")), rp)
  em <- emmeans(m, as.formula(paste("~ time_pre * condition |", g)))
  ch <- summary(contrast(emmeans(m, as.formula(paste("~ time_pre | condition *", g))), "revpairwise"), infer = c(TRUE, TRUE))
  for (i in seq_len(nrow(ch))) add("FU subgroup", paste(label, "within-arm change by", g),
      paste(ch$condition[i], as.character(ch[[g]][i])), ch$estimate[i], ch$lower.CL[i], ch$upper.CL[i], ch$p.value[i], sdv, nrow(rp) / 2)
  did <- summary(contrast(em, list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE))
  from_emm(did, "FU subgroup", paste(label, "box change - control change by", g), "", sdv, nrow(rp) / 2, bycol = g)
  fu <- summary(pairs(emmeans(m, as.formula(paste("~ condition | time_pre *", g))), reverse = TRUE), infer = c(TRUE, TRUE))
  from_emm(fu[fu$time_pre == "follow-up", ], "FU subgroup", paste(label, "box-control at follow-up by", g), "", sdv, nrow(rp) / 2, bycol = g)
  av <- anova(m); tr <- paste0("time_pre:condition:", g)
  cat("Omnibus 3-way (time x condition x", g, ") on", y, ": F =", round(av[tr, "F value"], 3), " p =", round(av[tr, "Pr(>F)"], 4), "\n")
  invisible(m)
}
m_or <- sub_fu("mean_absolute", "origin", sdA2, "miles")
sub_fu("mean_percent", "origin", sdP2, "share")
sub_fu("mean_absolute", "wk", sdA2, "miles")
sub_fu("mean_percent", "wk", sdP2, "share")

# ---------------------------------------------------------------- Selection, balance (tbl_summary), & IPW
cat("\n================ SELECTION & BALANCE (gtsummary) ================\n")
fr <- frame %>% mutate(
  condition = lev(condition), box = as.numeric(condition == "box"),
  resp = as.numeric(id %in% df$id[df$survey == 1]),
  nc_prior = factor(ifelse(is.na(former_state), "Unknown", ifelse(former_state == "NC", "NC", "Out of state")), c("NC", "Out of state", "Unknown")),
  mfu = factor(ifelse(!is.na(multi_family_unit) & multi_family_unit == "Y", "Yes", "No/unknown"), c("No/unknown", "Yes")),
  hv = suppressWarnings(as.numeric(mean_home_value)),
  hv_miss = as.numeric(is.na(hv) | hv == 0), hv_100k = ifelse(hv_miss == 1, NA_real_, hv / 1e5),
  hv_imp = ifelse(hv_miss == 1, 0, hv / 1e5),
  dist = suppressWarnings(as.numeric(distance_move)),
  dist_miss = as.numeric(is.na(dist)), dist_log = ifelse(dist_miss == 1, NA_real_, log1p(dist)),
  dist_imp = ifelse(dist_miss == 1, 0, log1p(dist)),
  axle = factor(ifelse(!is.na(gender_axle), "Matched", "Unmatched"), c("Unmatched", "Matched")),
  month = factor(month), area = factor(area, c("Carrboro", "OC", "Raleigh")), addr = factor(address_type)
)

cat("Response to Survey 1 by arm:\n")
print(table(fr$condition, fr$resp)); print(prop.test(table(fr$condition, fr$resp)[c("box", "control"), c("1", "0")]))

cat("Omnibus frame balance LR tests (box ~ frame covariates):\n")
fr_r <- fr %>% filter(resp == 1)
lr_p <- function(d) anova(glm(box ~ 1, binomial, d), glm(box ~ area + addr + mfu + month + nc_prior + hv_imp + hv_miss + dist_imp + dist_miss + axle, binomial, d), test = "LRT")[2, "Pr(>Chi)"]
cat("  All randomised (N =", nrow(fr), "): p =", signif(lr_p(fr), 3),
    "| Respondents (N =", nrow(fr_r), "): p =", signif(lr_p(fr_r), 3), "\n\n")

# Custom p-value & SMD helpers so tbl_summary needs no optional cardx dependency
pval_stat <- function(data, variable, by, ...) {
  x <- data[[variable]]; g <- data[[by]]
  if (is.numeric(x)) return(t.test(x ~ g)$p.value)
  tb <- table(x, g)
  if (any(suppressWarnings(chisq.test(tb))$expected < 5)) fisher.test(tb)$p.value else chisq.test(tb)$p.value
}
smd_stat <- function(data, variable, by, ...) {
  x <- data[[variable]]; g <- data[[by]]
  if (!is.numeric(x) && nlevels(factor(x)) != 2) return(NA_real_)
  v <- if (is.numeric(x)) x else as.numeric(factor(x)) - 1
  (mean(v[g == "box"], na.rm = TRUE) - mean(v[g == "control"], na.rm = TRUE)) /
    sqrt((var(v[g == "box"], na.rm = TRUE) + var(v[g == "control"], na.rm = TRUE)) / 2)
}
make_balance_tbl <- function(dat, vars, labels) {
  dat %>% select(condition, all_of(vars)) %>%
    tbl_summary(by = condition, label = labels, missing = "ifany", missing_text = "Missing",
                statistic = list(all_continuous() ~ "{mean} ({sd})", all_categorical() ~ "{n} ({p}%)")) %>%
    add_stat(fns = everything() ~ pval_stat) %>%
    add_stat(fns = everything() ~ smd_stat) %>%
    modify_header(add_stat_1 ~ "**p**", add_stat_2 ~ "**SMD**") %>%
    modify_fmt_fun(add_stat_1 ~ style_pvalue, add_stat_2 ~ function(x) style_number(x, digits = 2))
}

frame_vars <- c("area", "mfu", "nc_prior", "axle", "hv_100k", "dist_log")
frame_lbls <- list(area ~ "Community", mfu ~ "Multi-family unit", nc_prior ~ "Prior address (frame)",
                   axle ~ "Data Axle match", hv_100k ~ "Home value ($100k)", dist_log ~ "Log move distance")
tbl_frame <- tbl_merge(
  list(make_balance_tbl(fr, frame_vars, frame_lbls), make_balance_tbl(fr_r, frame_vars, frame_lbls)),
  tab_spanner = c("**All randomised (N = 1,310)**", "**Survey 1 respondents (n = 258)**")
)
s1_vars <- c("origin", "wk", "walkability_score", "transit_score", "bike_score",
             "days_since_movein", "age", "drove_alone_before", "walked_before")
s1_lbls <- list(origin ~ "Move origin", wk ~ "Walkability tier", walkability_score ~ "Walkability score",
                transit_score ~ "Transit score", bike_score ~ "Bike score",
                days_since_movein ~ "Days since move-in", age ~ "Age (years)",
                drove_alone_before ~ "Drove alone before move", walked_before ~ "Walked before move")
tbl_s1 <- make_balance_tbl(a, s1_vars, s1_lbls)

bal <- as_tibble(tbl_frame)
bal_s1 <- as_tibble(tbl_s1)
old_w <- getOption("width"); options(width = 180)
cat("--- Frame Balance Table (All Randomised vs Survey 1 Respondents) ---\n")
print(as.data.frame(bal), row.names = FALSE)
cat("\n--- Survey 1 Analytic Sample Balance Table (N = 236) ---\n")
print(as.data.frame(bal_s1), row.names = FALSE)
options(width = old_w)

# IPW for frame non-response
fr$p_resp <- NA_real_
for (arm in c(0, 1)) {
  ix <- fr$box == arm
  mm <- glm(resp ~ area + addr + mfu + month + nc_prior + hv_imp + hv_miss + dist_imp + dist_miss + axle, binomial, fr[ix, ])
  fr$p_resp[ix] <- predict(mm, type = "response")
}
aw <- a %>% left_join(fr %>% transmute(id, w = 1 / p_resp), by = "id") %>%
  mutate(w = pmin(w, quantile(w, .99, na.rm = TRUE)))
m_ipw_h1 <- lm(milesdriven_alone ~ condition + area + days_since_movein_s1, aw, weights = w)
vc_h1 <- sandwich::vcovHC(m_ipw_h1, "HC3")
cf_h1 <- lmtest::coeftest(m_ipw_h1, vcov = vc_h1)["conditionbox", ]; ci_h1 <- lmtest::coefci(m_ipw_h1, "conditionbox", vcov = vc_h1)[1, ]
add("Selection", "IPW", "S1 miles, overall", cf_h1[1], ci_h1[1], ci_h1[2], cf_h1[4], sdA, nrow(aw))
cat("\nIPW H1 (miles): b =", round(cf_h1[1], 2), " CI [", round(ci_h1[1], 1), ",", round(ci_h1[2], 1), "] p =", round(cf_h1[4], 3), "\n")
for (sp in list(list(y = "milesdriven_alone", g = "origin", lb = "IPW miles by origin", sd = sdA),
                list(y = "percentalonedrives_1", g = "wk", lb = "IPW share by wk", sd = sdP))) {
  mw <- lm(as.formula(paste(sp$y, "~ condition *", sp$g, "+ area + days_since_movein_s1")), aw, weights = w)
  em <- summary(contrast(emmeans(mw, as.formula(paste("~ condition |", sp$g)), vcov. = sandwich::vcovHC(mw, "HC3")), "revpairwise"), infer = c(TRUE, TRUE))
  from_emm(em, "Selection", sp$lb, "box-control", sp$sd, nrow(aw), bycol = sp$g)
}
cat("\nLee bounds are not reported: outcome-dependent exclusion and an estimated response rate require a separately justified selection estimand and inference.\n")

# ---------------------------------------------------------------- Sensitivity & Power
cat("\n================ SENSITIVITY ANALYSES & POWER ================\n")
model_contrast <- function(model, analysis, n) {
  v <- as.data.frame(summary(contrast(emmeans(model, ~ time_pre * condition), list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE)))
  data.frame(analysis = analysis, n = n, estimate = v$estimate, ci_lo = v$lower.CL, ci_hi = v$upper.CL, p = v$p.value)
}
m_no_count <- lmer(mean_absolute ~ time_pre * condition + city + days_since_movein_s1 + (1|id), rp)
rp_same <- rp %>% filter(id %in% unique(rp_ex$id))
m_same <- lmer(mean_absolute ~ time_pre * condition + nr_surveys + city + days_since_movein_s1 + (1|id), rp_same)
paired16 <- d16 %>% select(id, survey, condition, area, milesdriven_alone) %>%
  pivot_wider(names_from = survey, values_from = milesdriven_alone, names_prefix = "s") %>%
  filter(is.finite(s1), is.finite(s6)) %>% mutate(change = s6 - s1)
m_paired <- lm(change ~ condition + area, paired16)
cp <- summary(m_paired)$coef["conditionbox", ]; ci_p <- confint(m_paired)["conditionbox", ]

m_s1_adj <- lm(milesdriven_alone ~ condition + area + days_since_movein_s1 + walkability_score + drove_alone_before + walked_before, a)
cs1 <- summary(m_s1_adj)$coef["conditionbox", ]; ci_s1 <- confint(m_s1_adj)["conditionbox", ]
m_or_adj <- lm(milesdriven_alone ~ condition * origin + area + days_since_movein_s1 + walkability_score + drove_alone_before + walked_before, a)
nc_adj <- as.data.frame(summary(contrast(emmeans(m_or_adj, ~ condition | origin), "revpairwise"), infer = c(TRUE, TRUE))) %>%
  filter(origin == origin_lv[2])

checks <- bind_rows(
  model_contrast(m_no_count, "Follow-up: no survey-count adjustment", n_distinct(rp$id)),
  model_contrast(m_same, "Original data: same respondents as outlier-excluded model", n_distinct(rp_same$id)),
  data.frame(analysis = "Survey 1 to 6: paired change, adjusted for area", n = nrow(paired16),
             estimate = cp[1], ci_lo = ci_p[1], ci_hi = ci_p[2], p = cp[4]),
  data.frame(analysis = "Survey 1 miles: adjusted for walkability and pre-move mode", n = nobs(m_s1_adj),
             estimate = cs1[1], ci_lo = ci_s1[1], ci_hi = ci_s1[2], p = cs1[4]),
  data.frame(analysis = "Survey 1 NC-county miles: adjusted for walkability and pre-move mode", n = sum(a$origin == origin_lv[2]),
             estimate = nc_adj$estimate, ci_lo = nc_adj$lower.CL, ci_hi = nc_adj$upper.CL, p = nc_adj$p.value)
)
print(checks, row.names = FALSE)

pw <- function(n1, n0, sdv, label) {
  d <- pwr.t2n.test(n1 = n1, n2 = n0, power = .8, sig.level = .05)$d
  data.frame(test = label, n_box = n1, n_control = n0, SD = round(sdv, 1), MDE_d = round(d, 2), MDE_units = round(d * sdv, 1))
}
chg <- rp %>% select(id, time_pre, mean_absolute, mean_percent, condition) %>%
  pivot_wider(names_from = time_pre, values_from = c(mean_absolute, mean_percent)) %>%
  mutate(dA = `mean_absolute_follow-up` - mean_absolute_post, dP = `mean_percent_follow-up` - mean_percent_post)
nb <- function(d, arm) sum(d$condition == arm)
chg_a <- chg %>% filter(is.finite(dA)); chg_p <- chg %>% filter(is.finite(dP))
fu_a <- chg %>% filter(is.finite(`mean_absolute_follow-up`))
pwr_tab <- bind_rows(
  pw(nb(a, "box"), nb(a, "control"), sdA, "H1: Survey 1 miles (N = 236)"),
  pw(nb(a, "box"), nb(a, "control"), sdP, "H1: Survey 1 share (pts)"),
  pw(nb(fu_a, "box"), nb(fu_a, "control"), sd(fu_a$`mean_absolute_follow-up`), "H1: follow-up mean miles, observed follow-up"),
  pw(nb(chg_a, "box"), nb(chg_a, "control"), sd(chg_a$dA), "H2: difference in change, miles, complete pairs"),
  pw(nb(chg_p, "box"), nb(chg_p, "control"), sd(chg_p$dP), "H2: difference in change, share, complete pairs"),
  pw(nb(paired16, "box"), nb(paired16, "control"), sd(paired16$change), "S1 vs S6: change in miles, complete pairs"),
  pw(sum(a$origin == origin_lv[2] & a$condition == "box"), sum(a$origin == origin_lv[2] & a$condition == "control"), sdA, "Exploratory: NC-county movers, S1 miles"),
  pw(sum(a$wk == "Walkable" & a$condition == "box"), sum(a$wk == "Walkable" & a$condition == "control"), sdP, "Exploratory: walkable, S1 share (pts)")
)
cat("\n"); print(pwr_tab, row.names = FALSE)

# ---------------------------------------------------------------- Multiple testing & Appendix Fig A1
res <- bind_rows(rows)
fam1 <- res$family == "S1 subgroup" & grepl("^(miles|share) by", res$analysis)
fam2 <- res$family == "FU subgroup" & grepl("box-control at follow-up", res$analysis)
fam3 <- res$family == "FU subgroup" & grepl("box change - control change", res$analysis)
res$adj_family <- NA_character_; res$p_holm <- NA_real_; res$p_fdr <- NA_real_
for (f in list(c("A. Survey 1 box-control by subgroup", "fam1"), c("B. Follow-up box-control by subgroup", "fam2"), c("C. Diff in change by subgroup", "fam3"))) {
  ix <- get(f[2]); res$adj_family[ix] <- f[1]; res$p_holm[ix] <- p.adjust(res$p[ix], "holm"); res$p_fdr[ix] <- p.adjust(res$p[ix], "BH")
}
ixall <- fam1 | fam2 | fam3
res$p_holm_all <- NA_real_; res$p_fdr_all <- NA_real_
res$p_holm_all[ixall] <- p.adjust(res$p[ixall], "holm"); res$p_fdr_all[ixall] <- p.adjust(res$p[ixall], "BH")

sink()
write.csv(res, file.path(OUT, "4.results_estimates.csv"), row.names = FALSE)
write.csv(fr %>% group_by(nc_prior, condition) %>% summarise(n = n(), responded = sum(resp), .groups = "drop"), file.path(OUT, "4.results_response.csv"), row.names = FALSE)
write.csv(pwr_tab, file.path(OUT, "4.results_power.csv"), row.names = FALSE)
write.csv(bal, file.path(OUT, "4.results_balance.csv"), row.names = FALSE)
write.csv(bal_s1, file.path(OUT, "4.results_balance_s1.csv"), row.names = FALSE)
write.csv(checks, file.path(OUT, "4.results_sensitivity.csv"), row.names = FALSE)

trip_counts <- sort(table(e$trip_details[["tripdetails#2_1"]]))
labels <- c("Drove (alone)" = "Drove alone", "Carpooled (with a member of my household)" = "Carpooled: household",
            "Walked" = "Walked", "Carpooled (with someone outside of my household)" = "Carpooled: non-household",
            "Other" = "Other", "Rode a bike" = "Rode a bike", "Rode a bus" = "Rode a bus", "Used Lyft, Uber, rideshare" = "Rideshare")
stopifnot(all(names(trip_counts) %in% names(labels)))
trip_pct <- 100 * as.numeric(trip_counts) / sum(trip_counts)
png(file.path(OUT, "4.figure_A1_trip_modes.png"), width = 2000, height = 1200, res = 250)
par(mar = c(4, 13, 2, 2))
pos <- barplot(trip_pct, names.arg = labels[names(trip_counts)], horiz = TRUE, las = 1,
               col = ifelse(names(trip_counts) == "Drove (alone)", "#D85B00", "#006079"),
               border = NA, xlim = c(0, 70), xlab = "Percentage of reported trips")
text(trip_pct + 1, pos, labels = paste0(round(trip_pct, 1), "%"), pos = 4, cex = 0.8)
dev.off()
