# =============================================================================
# A weather-driven crop ODE as the cheap level beneath APSIM -- case study
# =============================================================================
#
# One season of the stock APSIM Next Generation Wheat example is the
# expensive model; crop_lai_biomass_forward_model(), fitted once to that
# season's daily leaf area and biomass, is the cheap one. Both take the same
# calibration parameter, APSIM's wheat radiation-use efficiency (RUE): APSIM
# through the node [Wheat].Leaf.Photosynthesis.RUE.FixedValue, the ODE through
# d1 = d1_fit * rue / rue_reference. The twin experiment simulates
# observations from APSIM at a known RUE, then calibrates it twice with
# pesto_ies_callback(): once with APSIM at every iteration, once with the ODE
# for the early iterations and APSIM for the last one and the final refresh.
# The script reports both posteriors and how many APSIM runs each used.
#
# The ODE reads the season's temperature, radiation and APSIM's leaf water
# stress factor as drivers, all taken from the reference run. The stress
# factor depends on the crop, so for other RUE values the ODE sees the
# reference season's stress: this is structure the cheap level lacks.
#
# This is a single-season illustration of the two-level mechanism. It does
# not show that the ODE reproduces APSIM across seasons, and a held-out
# test showed that it does not: with one parameter vector fitted to 14
# seasons of the same example, the efficiency of daily biomass on 9
# held-out seasons was 0.703 against a bound of 0.80, and of daily leaf
# area index 0.444 against 0.50. Driven by another season's weather the
# fitted ODE scored slightly better, so it barely varies between years.
#
# REQUIREMENTS
#   * R packages: PESTO, apsimR (>= 0.3.2), data.table, jsonlite
#   * APSIM Next Generation, found by apsimR (apsimR::apsim_available()).
#     The results quoted below came from build 2026.5.8046.0 with apsimR
#     0.3.2.9000 under R 4.6.1, on one machine only; other builds of APSIM
#     may give other numbers.
#
# USAGE
#   Rscript driven_ode_under_apsim.R [output_dir] [n_real] [arms]
#     output_dir  where the results go (default: tempdir())
#     n_real      ensemble size (default 6)
#     arms        "both" (default), "two_level" or "expensive"
#
# Timing, as measured on that machine: one APSIM run of the season took
# 12.4 s, and the default design (both arms, n_real = 6) took about 6
# minutes, 237 s for APSIM alone and 109 s for the two-level arm. Output:
# <output_dir>/driven_ode_under_apsim_result.rds and two CSV tables beside
# it.
# -----------------------------------------------------------------------------

suppressMessages({
  library(PESTO)
  library(data.table)
})
for (pkg in c("apsimR", "jsonlite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(pkg, " is not installed; install it to run this case study.")
    quit(save = "no", status = 0L)
  }
}
if (!apsimR::apsim_available()) {
  message("APSIM was not found by apsimR; see apsimR::apsim_configure().")
  quit(save = "no", status = 0L)
}

args_cl <- commandArgs(trailingOnly = TRUE)
dir_out <- if (length(args_cl) >= 1L) args_cl[[1L]] else tempdir()
n_real  <- if (length(args_cl) >= 2L) as.integer(args_cl[[2L]]) else 6L
arms    <- if (length(args_cl) >= 3L) args_cl[[3L]] else "both"
if (!dir.exists(dir_out)) {
  stop("output_dir does not exist: ", dir_out, call. = FALSE)
}
if (is.na(n_real) || n_real < 3L) {
  stop("n_real must be an integer >= 3", call. = FALSE)
}
if (!arms %in% c("both", "two_level", "expensive")) {
  stop("arms must be \"both\", \"two_level\" or \"expensive\"",
       call. = FALSE)
}
SEED <- 20261128L
set.seed(SEED)

# ---- Design ----------------------------------------------------------------
rue_path      <- "[Wheat].Leaf.Photosynthesis.RUE.FixedValue"
rue_reference <- 1.5        # the stock Wheat value of that node
rue_truth     <- 1.3        # the value the twin experiment hides
season_start  <- "1990-01-01T00:00:00"
season_end    <- "1990-12-31T00:00:00"
obs_every     <- 14L        # days between observations, from emergence
sd_lai        <- 0.15
sd_biomass    <- 40         # g per square metre
noptmax       <- 3L
schedule      <- c(0L, 0L, 1L)

# ---- A one-season copy of the stock file with a daily report ---------------
file_stock <- apsimR::apsim_example("Wheat")
json <- jsonlite::read_json(file_stock, simplifyVector = FALSE)
report_vars <- c(
  "[Clock].Today as Date",
  "[Wheat].LAI as LAI",
  "[Wheat].AboveGround.Wt as Biomass",
  "[Weather].MeanT as MeanT",
  "[Weather].Radn as Radn",
  "[Wheat].Leaf.Fw as Fw"
)
n_report <- 0L
n_clock  <- 0L
set_nodes <- function(node) {
  type <- node[["$type"]]
  if (!is.null(type) && grepl("^Models\\.Report,", type)) {
    node[["VariableNames"]] <- as.list(report_vars)
    node[["EventNames"]] <- list("[Clock].EndOfDay")
    n_report <<- n_report + 1L
  }
  if (!is.null(type) && grepl("^Models\\.Clock,", type)) {
    node[["Start"]] <- season_start
    node[["End"]]   <- season_end
    n_clock <<- n_clock + 1L
  }
  if (length(node[["Children"]]) > 0L) {
    node[["Children"]] <- lapply(node[["Children"]], set_nodes)
  }
  node
}
json <- set_nodes(json)
if (n_report != 1L || n_clock != 1L) {
  stop("expected one Report and one Clock node; found ", n_report, " and ",
       n_clock, call. = FALSE)
}
file_base <- file.path(tempdir(), "wheat_one_season_daily.apsimx")
jsonlite::write_json(json, file_base, auto_unbox = TRUE, pretty = TRUE,
                     digits = NA, null = "null")

# ---- APSIM as a forward model of RUE ----------------------------------------
# The report is reduced to the full daily table; the observation map below
# picks the observation days out of it.
apsim_calls <- new.env()
apsim_calls$n <- 0L
daily_of <- function(rue) {
  fm_raw <- apsimR::apsim_forward_model(
    file_base, parm_paths = rue_path, report = "Report",
    output = function(report) {
      d <- data.table::as.data.table(report)
      stats::setNames(c(d$LAI, d$Biomass, d$MeanT, d$Radn, d$Fw),
                      paste0(rep(c("LAI", "Biomass", "MeanT", "Radn", "Fw"),
                                 each = nrow(d)), "_", seq_len(nrow(d))))
    }
  )
  if (apsimR::is_apsim_abstention(fm_raw)) {
    stop("APSIM abstained", call. = FALSE)
  }
  apsim_calls$n <- apsim_calls$n + 1L
  v <- as.numeric(fm_raw(matrix(rue, 1L)))
  if (anyNA(v)) stop("the APSIM run at RUE = ", rue, " failed", call. = FALSE)
  matrix(v, ncol = 5L, dimnames = list(NULL, c("LAI", "Biomass", "MeanT",
                                               "Radn", "Fw")))
}

# ---- Reference season: drivers and the cheap model's fit -------------------
# One RK4 step per day keeps every step on the daily driver grid.
t0 <- proc.time()[["elapsed"]]
ref <- daily_of(rue_reference)
sec_one_run <- proc.time()[["elapsed"]] - t0
day_emerge <- which(ref[, "LAI"] > 0)[1L]
day_last   <- max(which(ref[, "LAI"] > 0))
if (is.na(day_emerge) || day_last - day_emerge < 60L) {
  stop("the reference season has no usable crop (emergence ", day_emerge,
       ", last green day ", day_last, ")", call. = FALSE)
}
rows_season <- seq(day_emerge, day_last)
drivers <- data.frame(
  time     = seq_along(rows_season) - 1,
  temp     = ref[rows_season, "MeanT"],
  radn     = ref[rows_season, "Radn"],
  moisture = pmin(pmax(ref[rows_season, "Fw"], 0), 1)
)
t_daily <- drivers$time

fit_cheap <- function() {
  lai_ref <- ref[rows_season, "LAI"]
  bio_ref <- ref[rows_season, "Biomass"]
  objective <- function(lp) {
    p <- exp(lp)
    fm <- crop_lai_biomass_forward_model(
      times = t_daily, drivers = drivers, on_failure = "na", n_steps = 1L,
      s_switch = function(tsum) 1 / (1 + exp(-(tsum - p[[8L]]) / 80))
    )
    out <- pesto_evaluate(fm, matrix(p[seq_len(7L)], 1L, dimnames = list(
      NULL, c("c1", "c2", "c3", "d1", "d2", "l0", "w0"))))
    if (anyNA(out)) return(1e10)
    n <- length(t_daily) - 1L
    sum(((out[seq_len(n)] - lai_ref[-1L]) / sd_lai)^2) +
      sum(((out[n + seq_len(n)] - bio_ref[-1L]) / sd_biomass)^2)
  }
  start <- log(c(0.25, 0.05, 0.08, 1.5, 0.01, max(lai_ref[1L], 1e-3),
                 max(bio_ref[1L], 0.1), 1100))
  opt <- stats::optim(start, objective, control = list(maxit = 3000L))
  list(par = exp(opt$par), value = opt$value, convergence = opt$convergence)
}
cheap_fit <- fit_cheap()
p_fit <- stats::setNames(cheap_fit$par[seq_len(7L)],
                         c("c1", "c2", "c3", "d1", "d2", "l0", "w0"))
switch_mid <- cheap_fit$par[[8L]]

# ---- The two levels on the observation days ----------------------------------
obs_days <- seq(obs_every, max(t_daily), by = obs_every)
times_obs <- c(0, obs_days)
n_obs_t <- length(obs_days)

ode_template <- crop_lai_biomass_forward_model(
  times = times_obs, drivers = drivers, on_failure = "stop",
  n_steps = obs_every,
  s_switch = function(tsum) 1 / (1 + exp(-(tsum - switch_mid) / 80))
)
cheap <- pesto_forward_model(
  fn = function(theta) {
    rue <- as.numeric(theta[, 1L])
    th <- matrix(rep(p_fit, each = length(rue)), nrow = length(rue),
                 dimnames = list(NULL, names(p_fit)))
    th[, "d1"] <- p_fit[["d1"]] * rue / rue_reference
    ode_template@fn(th)
  },
  n_obs = 2L * n_obs_t, param_names = "rue", on_failure = "stop",
  fidelity = 0L, label = "crop ODE"
)
expensive <- pesto_forward_model(
  fn = function(theta) {
    t(vapply(as.numeric(theta[, 1L]), function(rue) {
      d <- daily_of(rue)
      idx <- day_emerge + obs_days
      c(d[idx, "LAI"], d[idx, "Biomass"])
    }, numeric(2L * n_obs_t)))
  },
  n_obs = 2L * n_obs_t, param_names = "rue", on_failure = "stop",
  fidelity = 1L, label = "APSIM Wheat"
)
two_level <- pesto_multifidelity_model(levels = list(cheap, expensive),
                                       costs = c(1, 1000))

# ---- Twin experiment ---------------------------------------------------------
y_true <- as.numeric(pesto_evaluate(expensive, matrix(rue_truth, 1L)))
obs_sd <- c(rep(sd_lai, n_obs_t), rep(sd_biomass, n_obs_t))
y_obs <- y_true + stats::rnorm(length(y_true), sd = obs_sd)
names(y_obs) <- c(paste0("LAI_d", obs_days), paste0("Biomass_d", obs_days))
prior <- matrix(stats::runif(n_real, 0.9, 1.9), ncol = 1L,
                dimnames = list(NULL, "rue"))
gap_cheap <- as.numeric(pesto_evaluate(cheap, matrix(rue_truth, 1L))) - y_true

run_arm <- function(model, schedule_arm) {
  apsim_calls$n <- 0L
  t_arm <- proc.time()[["elapsed"]]
  fit <- pesto_ies_callback(model, prior, y_obs, obs_sd = obs_sd,
                            noptmax = noptmax,
                            fidelity_schedule = schedule_arm,
                            seed = SEED, verbose = FALSE)
  list(fit = fit, apsim_runs = apsim_calls$n,
       seconds = proc.time()[["elapsed"]] - t_arm)
}
res <- list()
if (arms %in% c("both", "expensive")) res$expensive <- run_arm(expensive, NULL)
if (arms %in% c("both", "two_level")) res$two_level <- run_arm(two_level,
                                                               schedule)

# ---- Results ---------------------------------------------------------------
tab_arms <- data.table::rbindlist(lapply(names(res), function(a) {
  post <- as.numeric(res[[a]]$fit$par_ensemble$rue)
  data.table::data.table(
    arm = a, n_real = n_real, noptmax = noptmax,
    schedule = if (a == "two_level") paste(schedule, collapse = "") else "",
    rue_truth = rue_truth, prior_mean = mean(prior), post_mean = mean(post),
    post_sd = stats::sd(post), apsim_runs = res[[a]]$apsim_runs,
    seconds = round(res[[a]]$seconds, 1), n_failures = res[[a]]$fit$n_failures
  )
}))
tab_fit <- data.table::data.table(
  quantity = c(names(p_fit), "switch_midpoint", "fit_objective",
               "optim_convergence", "seconds_one_apsim_run", "emergence_day",
               "season_days", "max_abs_gap_lai_at_truth",
               "max_abs_gap_biomass_at_truth"),
  value = c(p_fit, switch_mid, cheap_fit$value, cheap_fit$convergence,
            sec_one_run, day_emerge, length(t_daily),
            max(abs(gap_cheap[seq_len(n_obs_t)])),
            max(abs(gap_cheap[n_obs_t + seq_len(n_obs_t)])))
)
data.table::fwrite(tab_arms,
                   file.path(dir_out, "driven_ode_under_apsim_arms.csv"))
data.table::fwrite(tab_fit,
                   file.path(dir_out, "driven_ode_under_apsim_fit.csv"))
saveRDS(list(arms = tab_arms, fit = tab_fit, obs = y_obs, prior = prior,
             drivers = drivers, results = res, session = utils::sessionInfo()),
        file.path(dir_out, "driven_ode_under_apsim_result.rds"))
print(tab_fit)
print(tab_arms)
