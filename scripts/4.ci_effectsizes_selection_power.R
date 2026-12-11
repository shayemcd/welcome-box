# Welcome-box field experiment: exact 95% CIs, standardized effects, multiple-testing
# adjustment, selection into Survey 1, and sensitivity power.
# Set WELCOME_BOX_DATA to override the directory containing both processed RData files.
# WELCOME_BOX_OUTPUT optionally changes the output directory.
# Standardized contrasts divide estimates and confidence limits by the observed arms-combined SD;
# these conditional intervals do not account for uncertainty in that SD.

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
suppressMessages({library(dplyr); library(tidyr); library(lme4); library(lmerTest); library(emmeans); library(pwr); library(sandwich); library(lmtest)})
set.seed(42)
emm_options(lmerTest.limit = 5000, pbkrtest.limit = 5000)

DATA <- Sys.getenv("WELCOME_BOX_DATA", unset = here::here("data", "hashed"))
OUT <- Sys.getenv("WELCOME_BOX_OUTPUT", unset = here::here())
if (!dir.exists(DATA) || !dir.exists(OUT)) stop("Data and output directories must exist.")
sink(file.path(OUT, "4.results_output.txt"), split = FALSE)

load(file.path(DATA, "surveys1-6.RData"))
e <- new.env(); load(file.path(DATA, "survey1_and_6_analysis.RData"), envir = e)
df <- df %>% ungroup(); df$id <- as.character(df$id)
frame <- e$df_demogr %>% mutate(id = as.character(id))

lev <- function(x) factor(x, levels = c("control", "box"))
walk2 <- function(b) factor(ifelse(is.na(b), NA_character_, ifelse(b %in% c("Very Car-Dependent", "Car-Dependent"), as.character(b), "Walkable")),
                            levels = c("Very Car-Dependent", "Car-Dependent", "Walkable"))
origin_lv <- c("Another address within the same county", "Another North Carolina county", "Out of state")
short <- c("Same county", "Another NC county", "Out of state")

rows <- list()
add <- function(family, analysis, label, est, lo, hi, p, sd, n = NA) {
  rows[[length(rows) + 1]] <<- data.frame(family = family, analysis = analysis, label = label, est = est,
    ci_lo = lo, ci_hi = hi, p = p, d = est / sd, d_lo = lo / sd, d_hi = hi / sd, n = n)
}
from_emm <- function(s, family, analysis, label, sd, n = NA, bycol = NULL) {
  s <- as.data.frame(s)
  for (i in seq_len(nrow(s))) {
    lb <- if (is.null(bycol)) label else paste(label, short[match(as.character(s[[bycol]][i]), origin_lv)] %||% as.character(s[[bycol]][i]))
    add(family, analysis, lb, s$estimate[i], s$lower.CL[i], s$upper.CL[i], s$p.value[i], sd, n)
  }
}
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a

# ---------------------------------------------------------------- Survey 1 sample
s1 <- df %>% filter(survey == 1) %>% mutate(condition = lev(condition))
q <- quantile(s1$milesdriven, c(.25, .75), na.rm = TRUE); iq <- IQR(s1$milesdriven, na.rm = TRUE)
s1$keep <- !is.na(s1$milesdriven) & s1$milesdriven > q[1] - 1.5 * iq & s1$milesdriven < q[2] + 1.5 * iq
s1$wk <- walk2(s1$walkability_score_bucket)
s1$origin <- factor(s1$move_from, levels = origin_lv)
a <- s1 %>% filter(keep)       # N = 236
b <- s1 %>% filter(!is.na(milesdriven))   # N = 247
cat("Survey 1: N =", nrow(s1), "| with miles =", nrow(b), "| outlier-excluded =", nrow(a), "\n")
cat("Arm n (excluded sample):", paste(names(table(a$condition)), table(a$condition)), "\n\n")

# ---------------------------------------------------------------- H1, Survey 1
for (nm in c("excl", "full")) {
  dd <- if (nm == "excl") a else b
  for (y in c("milesdriven_alone", "percentalonedrives_1")) {
    m <- lm(as.formula(paste(y, "~ condition + area + days_since_movein_s1")), dd)
    ci <- confint(m)["conditionbox", ]; sm <- summary(m)$coef["conditionbox", ]
    add("H1", paste0("S1 ", nm), y, sm[1], ci[1], ci[2], sm[4], sd(dd[[y]], na.rm = TRUE), nrow(dd))
    m0 <- lm(as.formula(paste(y, "~ condition")), dd)
    ci0 <- confint(m0)["conditionbox", ]; sm0 <- summary(m0)$coef["conditionbox", ]
    add("H1", paste0("S1 ", nm, " unadj"), y, sm0[1], ci0[1], ci0[2], sm0[4], sd(dd[[y]], na.rm = TRUE), nrow(dd))
  }
}

# ---------------------------------------------------------------- Survey 1 subgroups
sdA <- sd(a$milesdriven_alone, na.rm = TRUE); sdP <- sd(a$percentalonedrives_1, na.rm = TRUE); sdT <- sd(a$milesdriven, na.rm = TRUE)
sub_s1 <- function(y, g, sdv, label) {
  m <- lm(as.formula(paste(y, "~ condition *", g, "+ area + days_since_movein_s1")), a)
  s <- summary(contrast(emmeans(m, as.formula(paste("~ condition |", g))), "revpairwise"), infer = c(TRUE, TRUE))
  from_emm(s, "S1 subgroup", paste(label, "by", g), "box-control", sdv, nrow(a), bycol = g)
  av <- anova(m); cat("Omnibus condition x", g, "on", y, ": F =", round(av[paste0("condition:", g), "F value"], 3),
                      " p =", round(av[paste0("condition:", g), "Pr(>F)"], 4), "\n")
}
sub_s1("milesdriven_alone", "origin", sdA, "miles")
sub_s1("percentalonedrives_1", "origin", sdP, "share")
sub_s1("milesdriven", "origin", sdT, "total miles")
sub_s1("milesdriven_alone", "wk", sdA, "miles")
sub_s1("percentalonedrives_1", "wk", sdP, "share")

# Exploratory TOST: the +/-10-mile margin was chosen after reviewing the data.
equivalence_margin <- 10
equivalence_alpha <- .05
equivalence_result <- function(label, estimate, se, df, n_model, n_contrast) {
  critical <- qt(1 - equivalence_alpha, df)
  lower_p <- pt((estimate + equivalence_margin) / se, df, lower.tail = FALSE)
  upper_p <- pt((estimate - equivalence_margin) / se, df, lower.tail = TRUE)
  data.frame(
    contrast = label, estimate = estimate, se = se, df = df,
    n_model = n_model, n_contrast = n_contrast, margin_miles = equivalence_margin,
    ci90_lower = estimate - critical * se, ci90_upper = estimate + critical * se,
    p_lower = lower_p, p_upper = upper_p, p_tost = pmax(lower_p, upper_p),
    equivalent = pmax(lower_p, upper_p) < equivalence_alpha
  )
}
overall_equiv_model <- lm(milesdriven_alone ~ condition + area + days_since_movein_s1, a)
overall_equiv_coef <- summary(overall_equiv_model)$coefficients["conditionbox", ]
origin_equiv_model <- lm(milesdriven_alone ~ condition * origin + area + days_since_movein_s1, a)
origin_contrasts <- contrast(emmeans(origin_equiv_model, ~ condition | origin), "revpairwise")
origin_equiv <- as.data.frame(summary(origin_contrasts)) %>% filter(origin == origin_lv[2])
stopifnot(nrow(origin_equiv) == 1)
equivalence <- bind_rows(
  equivalence_result("Survey 1 overall", overall_equiv_coef["Estimate"],
                     overall_equiv_coef["Std. Error"], df.residual(overall_equiv_model),
                     nobs(overall_equiv_model), nobs(overall_equiv_model)),
  equivalence_result("Survey 1: another NC county", origin_equiv$estimate,
                     origin_equiv$SE, origin_equiv$df, nobs(origin_equiv_model),
                     sum(model.frame(origin_equiv_model)$origin == origin_lv[2]))
)
cat("Exploratory TOST, box minus postcard, margin +/-", equivalence_margin,
    "miles/week, 90% CI; margin selected after reviewing results:\n")
print(equivalence, row.names = FALSE)
cat("Neither test accounts for selection into response; subgroup inference is exploratory.\n\n")

# Interaction contrasts, NC county vs same county (as reported in the manuscript)
for (y in c("milesdriven_alone", "milesdriven")) {
  m <- lm(as.formula(paste(y, "~ condition * origin + area + days_since_movein_s1")), a)
  ct <- confint(m)["conditionbox:originAnother North Carolina county", ]; sm <- summary(m)$coef["conditionbox:originAnother North Carolina county", ]
  cat("Interaction (NC county vs same county),", y, ": b =", round(sm[1], 2), " CI [", round(ct[1], 1), ",", round(ct[2], 1), "] p =", round(sm[4], 4), "\n")
}
cat("\n")

# ---------------------------------------------------------------- Follow-up panel (H2)
ids2 <- unique(df$id[df$survey != 1])
base <- df %>% filter(survey == 1) %>% transmute(id, condition = lev(condition), city = area, days_since_movein_s1,
          move_from, wk = walk2(walkability_score_bucket), milesS1 = milesdriven_alone, pctS1 = percentalonedrives_1)
build_rp <- function(dat) dat %>% filter(id %in% ids2) %>% group_by(id, time_pre) %>%
  summarise(mean_percent = mean(percentalonedrives_1, na.rm = TRUE), mean_absolute = mean(milesdriven_alone, na.rm = TRUE),
            nr_surveys = n(), .groups = "drop") %>%
  group_by(id) %>% mutate(nr_surveys = sum(nr_surveys)) %>% ungroup() %>%
  left_join(base, by = "id") %>% filter(!is.na(move_from)) %>%
  mutate(time_pre = factor(time_pre, levels = c("post", "follow-up")), origin = factor(move_from, levels = origin_lv))
rp <- build_rp(df)
cat("Follow-up respondents:", n_distinct(rp$id), "| arms:", paste(names(table(base$condition[base$id %in% rp$id])), table(base$condition[base$id %in% rp$id])), "\n\n")
rp_s1 <- rp %>% filter(time_pre == "post")
sdA2 <- sd(rp_s1$mean_absolute, na.rm = TRUE); sdP2 <- sd(rp_s1$mean_percent, na.rm = TRUE)

fit_h2 <- function(y, dat, sdv, analysis, n) {
  m <- lmer(as.formula(paste(y, "~ time_pre*condition + nr_surveys + city + days_since_movein_s1 + (1|id)")), dat)
  em <- emmeans(m, ~ time_pre * condition)
  ch <- summary(contrast(emmeans(m, ~ time_pre | condition), "revpairwise"), infer = c(TRUE, TRUE))
  for (i in 1:2) add("H2", analysis, paste(y, "change", ch$condition[i]), ch$estimate[i], ch$lower.CL[i], ch$upper.CL[i], ch$p.value[i], sdv, n)
  did <- summary(contrast(em, list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE))   # box change - control change
  add("H2", analysis, paste(y, "box change - control change"), did$estimate, did$lower.CL, did$upper.CL, did$p.value, sdv, n)
  fu <- summary(pairs(emmeans(m, ~ condition | time_pre), reverse = TRUE), infer = c(TRUE, TRUE))
  for (i in 1:2) add("H2", analysis, paste(y, "box-control at", fu$time_pre[i]), fu$estimate[i], fu$lower.CL[i], fu$upper.CL[i], fu$p.value[i], sdv, n)
  invisible(m)
}
fit_h2("mean_absolute", rp, sdA2, "S1->follow-up", n_distinct(rp$id))
fit_h2("mean_percent", rp, sdP2, "S1->follow-up", n_distinct(rp$id))

# Outlier sensitivity: drop records at or above 349 miles (total) before averaging
rp_ex <- build_rp(df %>% filter(is.na(milesdriven) | milesdriven < 349))
rp_ex <- rp_ex %>% filter(!is.na(mean_absolute)) %>% group_by(id) %>% filter(n() == 2) %>% ungroup()
cat("Outlier-excluded follow-up respondents (>=349 records dropped):", n_distinct(rp_ex$id), "\n")
fit_h2("mean_absolute", rp_ex, sd(rp_ex$mean_absolute[rp_ex$time_pre == "post"], na.rm = TRUE), "S1->follow-up, <349", n_distinct(rp_ex$id))

# Survey 1 vs Survey 6 (OLS, as in the Rmd)
d16 <- df %>% filter(survey %in% c(1, 6), id %in% df$id[df$survey == 6]) %>% mutate(condition = lev(condition), sv = factor(survey))
for (y in c("milesdriven_alone", "percentalonedrives_1")) {
  m <- lm(as.formula(paste(y, "~ condition*sv + area")), d16)
  em <- emmeans(m, ~ sv * condition)   # order: S1.control, S6.control, S1.box, S6.box
  ch <- summary(contrast(emmeans(m, ~ sv | condition), "revpairwise"), infer = c(TRUE, TRUE))
  sdv <- sd(d16[[y]][d16$survey == 1], na.rm = TRUE)
  for (i in 1:2) add("H2", "S1->S6", paste(y, "change", ch$condition[i]), ch$estimate[i], ch$lower.CL[i], ch$upper.CL[i], ch$p.value[i], sdv, n_distinct(d16$id))
  did <- summary(contrast(em, list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE))
  add("H2", "S1->S6", paste(y, "box change - control change"), did$estimate, did$lower.CL, did$upper.CL, did$p.value, sdv, n_distinct(d16$id))
}

# Box-only rows of Table A3 (trend and all-record contrasts)
dbox <- df %>% filter(condition == "box")
for (y in c("milesdriven_alone", "percentalonedrives_1")) {
  m <- lmer(as.formula(paste(y, "~ survey + area + (1|id)")), dbox)
  sm <- summary(m)$coef["survey", ]; ci <- confint(m, "survey", method = "Wald")
  add("A3", "box trend per survey, all box respondents", y, sm[1], ci[1, 1], ci[1, 2], sm[5], NA, n_distinct(dbox$id[!is.na(dbox[[y]])]))
}
dbox$post <- factor(ifelse(dbox$survey == 1, "S1", "later"), levels = c("S1", "later"))
m <- lmer(milesdriven_alone ~ post + area + (1|id), dbox); sm <- summary(m)$coef["postlater", ]; ci <- confint(m, "postlater", method = "Wald")
add("A3", "box: all later records vs S1", "milesdriven_alone", sm[1], ci[1, 1], ci[1, 2], sm[5], NA, n_distinct(dbox$id[!is.na(dbox$milesdriven_alone)]))

# ---------------------------------------------------------------- Follow-up subgroups
sub_fu <- function(y, g, sdv, label) {
  m <- lmer(as.formula(paste(y, "~ time_pre*condition*", g, "+ nr_surveys + city + days_since_movein_s1 + (1|id)")), rp)
  em <- emmeans(m, as.formula(paste("~ time_pre * condition |", g)))
  ch <- summary(contrast(emmeans(m, as.formula(paste("~ time_pre | condition *", g))), "revpairwise"), infer = c(TRUE, TRUE))
  for (i in seq_len(nrow(ch))) add("FU subgroup", paste(label, "within-arm change by", g),
      paste(ch$condition[i], as.character(ch[[g]][i])), ch$estimate[i], ch$lower.CL[i], ch$upper.CL[i], ch$p.value[i], sdv, nrow(rp) / 2)
  did <- summary(contrast(em, list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE))
  from_emm(did, "FU subgroup", paste(label, "box change - control change by", g), "", sdv, nrow(rp) / 2, bycol = g)
  fu <- summary(pairs(emmeans(m, as.formula(paste("~ condition | time_pre *", g))), reverse = TRUE), infer = c(TRUE, TRUE))
  fu <- fu[fu$time_pre == "follow-up", ]
  from_emm(fu, "FU subgroup", paste(label, "box-control at follow-up by", g), "", sdv, nrow(rp) / 2, bycol = g)
  av <- anova(m); tr <- paste0("time_pre:condition:", g)
  cat("Omnibus 3-way (time x condition x", g, ") on", y, ": F =", round(av[tr, "F value"], 3), " p =", round(av[tr, "Pr(>F)"], 4), "\n")
  invisible(m)
}
m_or <- sub_fu("mean_absolute", "origin", sdA2, "miles")
sub_fu("mean_percent", "origin", sdP2, "share")
sub_fu("mean_absolute", "wk", sdA2, "miles")
sub_fu("mean_percent", "wk", sdP2, "share")
cat("\nCondition x time x origin coefficients (Wald 95% CI), miles:\n")
print(round(cbind(summary(m_or)$coef[grep("time_prefollow-up:conditionbox:origin", rownames(summary(m_or)$coef)), c(1, 2, 5), drop = FALSE],
                  confint(m_or, method = "Wald")[grep("time_prefollow-up:conditionbox:origin", rownames(confint(m_or, method = "Wald"))), , drop = FALSE]), 3))

# ---------------------------------------------------------------- Selection into Survey 1
cat("\n================ SELECTION INTO SURVEY 1 ================\n")
fr <- frame %>% mutate(box = as.numeric(condition == "box"), resp = as.numeric(id %in% df1$id),
  nc_prior = factor(ifelse(is.na(former_state), "unknown", ifelse(former_state == "NC", "NC", "out of state"))),
  mfu = factor(ifelse(is.na(multi_family_unit), "N/unknown", multi_family_unit)),
  hv = suppressWarnings(as.numeric(mean_home_value)), hv_miss = as.numeric(is.na(hv) | hv == 0), hv = ifelse(hv_miss == 1, 0, hv / 1e5),
  dist = suppressWarnings(as.numeric(distance_move)), dist_miss = as.numeric(is.na(dist)), dist = ifelse(dist_miss == 1, 0, log1p(dist)),
  axle = as.numeric(!is.na(gender_axle)), month = factor(month), area = factor(area), addr = factor(address_type))
cat("Response by arm:\n"); print(table(fr$condition, fr$resp)); print(prop.test(table(fr$condition, fr$resp)[, 2:1]))
cat("\nRandomization balance (all 1,310): LR test of arm on frame covariates\n")
f0 <- glm(box ~ area + addr + mfu + month + nc_prior + hv + hv_miss + dist + dist_miss + axle, binomial, fr)
print(anova(glm(box ~ 1, binomial, fr), f0, test = "LRT"))
cat("\nBalance among Survey 1 respondents (frame covariates): LR test of arm\n")
fr_r <- fr %>% filter(resp == 1)
f1 <- glm(box ~ area + addr + mfu + month + nc_prior + hv + hv_miss + dist + dist_miss + axle, binomial, fr_r)
print(anova(glm(box ~ 1, binomial, fr_r), f1, test = "LRT"))
smd <- function(x, g) (mean(x[g == 1], na.rm = TRUE) - mean(x[g == 0], na.rm = TRUE)) / sqrt((var(x[g == 1], na.rm = TRUE) + var(x[g == 0], na.rm = TRUE)) / 2)
bal <- data.frame(var = c("Raleigh", "Orange County", "Carrboro", "Multi-family unit", "Prior address in NC", "Prior address out of state",
                          "Prior state unknown", "Home value (100k)", "Log move distance", "Data Axle match"),
  SMD_all = NA, SMD_respondents = NA)
mk <- function(d) list(as.numeric(d$area == "Raleigh"), as.numeric(d$area == "OC"), as.numeric(d$area == "Carrboro"), as.numeric(d$mfu == "Y"),
  as.numeric(d$nc_prior == "NC"), as.numeric(d$nc_prior == "out of state"), as.numeric(d$nc_prior == "unknown"), d$hv, d$dist, d$axle)
for (i in 1:10) { bal$SMD_all[i] <- smd(mk(fr)[[i]], fr$box); bal$SMD_respondents[i] <- smd(mk(fr_r)[[i]], fr_r$box) }
print(bal, digits = 2)

cat("\nDifferential response: does the arm effect on response vary by frame subgroup? (LR test of interaction)\n")
for (v in c("area", "nc_prior", "mfu")) {
  m0 <- glm(as.formula(paste("resp ~ box +", v)), binomial, fr); m1 <- glm(as.formula(paste("resp ~ box *", v)), binomial, fr)
  cat(v, ": p =", signif(anova(m0, m1, test = "LRT")[2, "Pr(>Chi)"], 3), "\n")
}
cat("\nResponse rate by arm x prior address (frame):\n")
print(fr %>% group_by(nc_prior, condition) %>% summarise(n = n(), responded = sum(resp), rate_pct = round(mean(resp) * 100, 1), .groups = "drop") %>% as.data.frame())
cat("\nResponse rate by arm x area:\n")
print(fr %>% group_by(area, condition) %>% summarise(n = n(), responded = sum(resp), rate_pct = round(mean(resp) * 100, 1), .groups = "drop") %>% as.data.frame())

cat("\nSelf-reported covariates among Survey 1 respondents (outlier-excluded sample), box vs control:\n")
cat("Move origin x arm: chi-sq p =", signif(chisq.test(table(a$origin, a$condition))$p.value, 3), "\n")
cat("Walkability x arm: Fisher p =", signif(fisher.test(table(a$wk, a$condition))$p.value, 3), "\n")
cat("Days since move-in: t-test p =", signif(t.test(days_since_movein_s1 ~ condition, a)$p.value, 3), "\n")
ag <- a %>% left_join(e$df1 %>% transmute(id = as.character(id), age = suppressWarnings(as.numeric(as.character(age)))), by = "id")
cat("Age: t-test p =", signif(t.test(age ~ condition, ag)$p.value, 3), "\n")
print(round(prop.table(table(a$origin, a$condition), 2) * 100, 1))
print(round(prop.table(table(a$wk, a$condition), 2) * 100, 1))

# IPW for non-response (arm-specific response model on frame covariates)
fr$p_resp <- NA
for (arm in c(0, 1)) {
  ix <- fr$box == arm
  mm <- glm(resp ~ area + addr + mfu + month + nc_prior + hv + hv_miss + dist + dist_miss + axle, binomial, fr[ix, ])
  fr$p_resp[ix] <- predict(mm, type = "response")
}
fr$w <- 1 / fr$p_resp
cat("\nIPW weight summary (respondents):\n"); print(summary(fr$w[fr$resp == 1]))
aw <- a %>% mutate(id = as.character(id)) %>% left_join(fr %>% select(id, w), by = "id")
aw$w <- pmin(aw$w, quantile(aw$w, .99, na.rm = TRUE))
ipw_rows <- list()
m <- lm(milesdriven_alone ~ condition + area + days_since_movein_s1, aw, weights = w)
ct <- coef(summary(m))["conditionbox", ]
rob <- function(m, term) {
  cf <- lmtest::coeftest(m, vcov = sandwich::vcovHC(m, type = "HC3"))
  ci <- lmtest::coefci(m, parm = term, vcov = sandwich::vcovHC(m, type = "HC3"))
  c(cf[term, 1], ci[1], ci[2], cf[term, 4])
}
r <- rob(m, "conditionbox")
add("Selection", "IPW", "S1 miles, overall", r[1], r[2], r[3], r[4], sdA, nrow(aw))
cat("\nIPW H1 (miles): b =", round(r[1], 2), " CI [", round(r[2], 1), ",", round(r[3], 1), "] p =", round(r[4], 3), "\n")
m <- lm(milesdriven_alone ~ condition * origin + area + days_since_movein_s1, aw, weights = w)
em <- summary(contrast(emmeans(m, ~ condition | origin, vcov. = sandwich::vcovHC(m, "HC3")), "revpairwise"), infer = c(TRUE, TRUE))
cat("IPW box-control by origin (miles):\n"); print(em, digits = 3)
from_emm(em, "Selection", "IPW miles by origin", "box-control", sdA, nrow(aw), bycol = "origin")
m <- lm(percentalonedrives_1 ~ condition * wk + area + days_since_movein_s1, aw, weights = w)
em <- summary(contrast(emmeans(m, ~ condition | wk, vcov. = sandwich::vcovHC(m, "HC3")), "revpairwise"), infer = c(TRUE, TRUE))
cat("IPW box-control by walkability (share):\n"); print(em, digits = 3)
from_emm(em, "Selection", "IPW share by wk", "box-control", sdP, nrow(aw), bycol = "wk")

cat("\nLee bounds are not reported: outcome-dependent exclusion and an estimated response rate require a separately justified selection estimand and inference.\n")

# Sensitivity analyses addressing post-treatment survey count and repeated measurements
cat("\n================ ADDITIONAL SENSITIVITY ANALYSES ================\n")
model_contrast <- function(model, analysis, n) {
  em <- emmeans(model, ~ time_pre * condition)
  v <- as.data.frame(summary(contrast(em, list(did = c(1, -1, -1, 1))), infer = c(TRUE, TRUE)))
  data.frame(analysis = analysis, n = n, estimate = v$estimate, ci_lo = v$lower.CL, ci_hi = v$upper.CL, p = v$p.value)
}
m_no_count <- lmer(mean_absolute ~ time_pre * condition + city + days_since_movein_s1 + (1 | id), rp)
checks <- model_contrast(m_no_count, "Follow-up: no survey-count adjustment", n_distinct(rp$id))
same_ids <- unique(rp_ex$id)
rp_same <- rp %>% filter(id %in% same_ids)
m_same <- lmer(mean_absolute ~ time_pre * condition + nr_surveys + city + days_since_movein_s1 + (1 | id), rp_same)
checks <- bind_rows(checks, model_contrast(m_same, "Original data: same respondents as outlier-excluded model", n_distinct(rp_same$id)))
paired16 <- d16 %>% select(id, survey, condition, area, milesdriven_alone) %>%
  pivot_wider(names_from = survey, values_from = milesdriven_alone, names_prefix = "s") %>%
  filter(is.finite(s1), is.finite(s6)) %>% mutate(change = s6 - s1)
m_paired <- lm(change ~ condition + area, paired16)
cp <- summary(m_paired)$coefficients["conditionbox", ]
ci <- confint(m_paired)["conditionbox", ]
checks <- bind_rows(checks, data.frame(analysis = "Survey 1 to 6: paired change, adjusted for area",
  n = nrow(paired16), estimate = cp[1], ci_lo = ci[1], ci_hi = ci[2], p = cp[4]))
print(checks, row.names = FALSE)

# ---------------------------------------------------------------- Sensitivity power
cat("\n================ SENSITIVITY POWER (80%, two-sided alpha = .05) ================\n")
pw <- function(n1, n0, sdv, label) {
  d <- pwr.t2n.test(n1 = n1, n2 = n0, power = .8, sig.level = .05)$d
  data.frame(test = label, n_box = n1, n_control = n0, SD = round(sdv, 1), MDE_d = round(d, 2), MDE_units = round(d * sdv, 1))
}
chg <- rp %>% select(id, time_pre, mean_absolute, mean_percent, condition) %>% pivot_wider(names_from = time_pre, values_from = c(mean_absolute, mean_percent)) %>%
  mutate(dA = `mean_absolute_follow-up` - mean_absolute_post, dP = `mean_percent_follow-up` - mean_percent_post)
nb <- function(d, arm) sum(d$condition == arm)
chg_a <- chg %>% filter(is.finite(dA))
chg_p <- chg %>% filter(is.finite(dP))
fu_a <- chg %>% filter(is.finite(`mean_absolute_follow-up`))
pwr_tab <- bind_rows(
  pw(nb(a, "box"), nb(a, "control"), sdA, "H1: Survey 1 miles (N = 236)"),
  pw(nb(a, "box"), nb(a, "control"), sdP, "H1: Survey 1 share (pts)"),
  pw(nb(fu_a, "box"), nb(fu_a, "control"), sd(fu_a$`mean_absolute_follow-up`), "H1: follow-up mean miles, observed follow-up"),
  pw(nb(chg_a, "box"), nb(chg_a, "control"), sd(chg_a$dA), "H2: difference in change, miles, complete pairs"),
  pw(nb(chg_p, "box"), nb(chg_p, "control"), sd(chg_p$dP), "H2: difference in change, share, complete pairs"),
  pw(nb(paired16, "box"), nb(paired16, "control"), sd(paired16$change), "S1 vs S6: change in miles, complete pairs"),
  pw(sum(a$origin == origin_lv[2] & a$condition == "box"), sum(a$origin == origin_lv[2] & a$condition == "control"), sdA, "Exploratory: NC-county movers, S1 miles"),
  pw(sum(a$wk == "Walkable" & a$condition == "box"), sum(a$wk == "Walkable" & a$condition == "control"), sdP, "Exploratory: walkable, S1 share (pts)"))
print(pwr_tab, row.names = FALSE)
cat("\nObserved H1 estimates, for reference, are in 4.results_estimates.csv\n")

res <- bind_rows(rows)

# ---------------------------------------------------------------- Multiple testing
fam1 <- res$family == "S1 subgroup" & grepl("^(miles|share) by", res$analysis)
fam2 <- res$family == "FU subgroup" & grepl("box-control at follow-up", res$analysis)
fam3 <- res$family == "FU subgroup" & grepl("box change - control change", res$analysis)
res$adj_family <- NA_character_; res$p_holm <- NA_real_; res$p_fdr <- NA_real_
for (f in list(c("A. Survey 1 box-control by subgroup", "fam1"), c("B. Follow-up box-control by subgroup", "fam2"), c("C. Diff in change by subgroup", "fam3"))) {
  ix <- get(f[2])
  res$adj_family[ix] <- f[1]; res$p_holm[ix] <- p.adjust(res$p[ix], "holm"); res$p_fdr[ix] <- p.adjust(res$p[ix], "BH")
}
ixall <- fam1 | fam2 | fam3
res$p_holm_all <- NA_real_; res$p_fdr_all <- NA_real_
res$p_holm_all[ixall] <- p.adjust(res$p[ixall], "holm"); res$p_fdr_all[ixall] <- p.adjust(res$p[ixall], "BH")


sink()
write.csv(res, file.path(OUT, "4.results_estimates.csv"), row.names = FALSE)
write.csv(fr %>% group_by(nc_prior, condition) %>% summarise(n = n(), responded = sum(resp), .groups = "drop"), file.path(OUT, "4.results_response.csv"), row.names = FALSE)
write.csv(pwr_tab, file.path(OUT, "4.results_power.csv"), row.names = FALSE)
write.csv(bal, file.path(OUT, "4.results_balance.csv"), row.names = FALSE)
write.csv(checks, file.path(OUT, "4.results_sensitivity.csv"), row.names = FALSE)
write.csv(equivalence, file.path(OUT, "4.results_equivalence.csv"), row.names = FALSE)

fig <- bind_rows(
  res %>% filter(family == "H1", analysis == "S1 excl", label == "milesdriven_alone"),
  res %>% filter(family == "H2", analysis == "S1->follow-up", label == "mean_absolute box-control at follow-up"),
  res %>% filter(family == "H2", analysis == "S1->follow-up", label == "mean_absolute box change - control change")
)
stopifnot(nrow(fig) == 3)
png(file.path(OUT, "4.figure_primary_contrasts.png"), width = 2000, height = 1200, res = 250)
par(mar = c(5, 14, 2, 1))
plot(fig$est, 3:1, xlim = c(-70, 25), ylim = c(0.5, 3.5), yaxt = "n", xlab = "Box minus postcard (miles per week)",
     ylab = "", pch = 19, col = "#215A75", xaxs = "i")
abline(v = 0, lty = 2, col = "grey55")
segments(fig$ci_lo, 3:1, fig$ci_hi, 3:1, col = "#215A75", lwd = 2)
points(fig$est, 3:1, pch = 19, col = "#215A75")
axis(2, at = 3:1, labels = c("Survey 1", "Follow-up mean", "Difference in change"), las = 1, tick = FALSE)
dev.off()

trip_counts <- sort(table(e$trip_details[["tripdetails#2_1"]]))
labels <- c(
  "Drove (alone)" = "Drove alone",
  "Carpooled (with a member of my household)" = "Carpooled: household",
  "Walked" = "Walked",
  "Carpooled (with someone outside of my household)" = "Carpooled: non-household",
  "Other" = "Other",
  "Rode a bike" = "Rode a bike",
  "Rode a bus" = "Rode a bus",
  "Used Lyft, Uber, rideshare" = "Rideshare"
)
stopifnot(all(names(trip_counts) %in% names(labels)))
trip_pct <- 100 * as.numeric(trip_counts) / sum(trip_counts)
png(file.path(OUT, "4.figure_A1_trip_modes.png"), width = 2000, height = 1200, res = 250)
par(mar = c(4, 13, 2, 2))
pos <- barplot(trip_pct, names.arg = labels[names(trip_counts)], horiz = TRUE, las = 1,
  col = ifelse(names(trip_counts) == "Drove (alone)", "#D85B00", "#006079"),
  border = NA, xlim = c(0, 70), xlab = "Percentage of reported trips")
text(trip_pct + 1, pos, labels = paste0(round(trip_pct, 1), "%"), pos = 4, cex = 0.8)
dev.off()
