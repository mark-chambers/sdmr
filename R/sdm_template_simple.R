## ---------------------------
## Script name:
## Purpose of script:
## Project name:
## Project reference number:

## Author: ADD YOUR NAME
## Date created: ADD DATE
## Date last updated:
## Copyright (c) Kent Public Health Observatory, Kent County Council, ADD YEAR
## Email: kpho@kent.gov.uk

## ---------------------------
## Notes:
## Template for SMALL models: a handful of stocks, no arrays/dimensions.
## (For models split by age, sex, locality etc. use sdm_template_array.R.)
##
## It runs as it stands, as an EXAMPLE: an SIR model (S susceptible, I infectious,
## R recovered; beta is a transmission rate and gamma a recovery rate). Work down
## the sections and replace each with your own model. Look for the <<< EDIT markers.
## Placeholder comments of the form <...> are there to be replaced.
##
## Naming conventions:
## - Stocks: capital letters (S, I, R). Parameters: short lower-case names.
## - Flows: name them (infection, recovery), then build the d-variables from them.
## - d-variables (dS, dI, ...) are rates of change, not stock values.
##
## How ode() works:
## 1. y = init gives ode() the starting values for all stocks.
## 2. ode() calls sd_mod() with the current time, current stock values, and
##    parms = parameters. The argument name 'state' is user-chosen.
## 3. sd_mod() calculates each stock's net flow (inflows minus outflows),
##    in stock units per time.
## 4. sd_mod() returns the rates in a list, in the same order as the stocks in
##    init. These rates are not the updated stock values.
## 5. The solver integrates the rates to estimate updated stock values. With
##    method = "lsoda" internal step sizes are chosen by the solver and need not
##    match `times`; `times` specifies when results are returned.
##
## Scenarios: each scenario is a set of overrides to `parameters`, `init` and/or
## `events`. Every scenario is run and plotted together. One scenario ("base") is fine.
##
## Order of the script: 1-5 describe the model and check the set-up, 6 is the model,
## 7 runs it, 8 checks the results, 9-10 report them.
## ---------------------------


## ---- 1. Packages ---- ##
library(deSolve)
library(dplyr)
library(tidyr)
library(ggplot2)


## ---- 2. Settings ---- ##

# Filepaths
# dir_data <- "data"                      # <<< EDIT: data sub folder
# dir_out  <- "output"                    # <<< EDIT: where to save results

# Units (used to label the plot)
value_unit <- "People"                    # <<< EDIT: what does the model measure?
time_unit  <- "days"                      # <<< EDIT: every rate below is per this unit

# Can the stocks be negative? TRUE for counts of people or money in a pot.
# FALSE for quantities like temperature, which can legitimately be below zero.
non_negative <- TRUE                      # <<< EDIT

# Closed-total check. Set TRUE only if nothing enters or leaves the model, so the
# total across all stocks should never change. Leave FALSE if there are inflows,
# outflows, births, deaths, events that change stocks, or stocks that cannot be added.
check_closed_total <- FALSE               # <<< EDIT

# Plot: which outputs to show (NULL = every column the model returns, i.e. the
# stocks plus any extra outputs) and readable names for the panels.
plot_vars  <- NULL                        # <<< EDIT, e.g. c("S", "I", "R")
var_labels <- NULL                        # <<< EDIT, e.g. c(S = "Susceptible", I = "Infectious")

# Colours (one per scenario, cycled) and line width
base_cols    <- c("#2D7C82", "#A9A9A9", "#D98E04", "#8C4A8C", "#B5413B")
my_linewidth <- 1.5
plot_title   <- "System dynamic model"    # <<< EDIT


## ---- 3. Get data ---- ##
# Read real inputs here and use them in section 4.
# dat <- read.csv(file.path(dir_data, "inputs.csv"))                     # <<< EDIT


## ---- 4. Model setup ---- ##

# Parameters (the Stella constants). Short lower-case names, each with a description
# and unit.
parameters <- c(                                                 # <<< EDIT
  beta  = 0.4,    # <description, unit>
  gamma = 0.2     # <description, unit>
)

# Initial states of the stocks. Names must match those used in sd_mod below
# and must be in the same order as the d-variables it returns.
init <- c(                                                       # <<< EDIT
  S = 9990,       # <description, unit>
  I = 10,
  R = 0
)

# Time frame: numeric, finite, increasing
times <- seq(0, 160, by = 1)                                     # <<< EDIT

# ---- Things that change over time, and lookups ----
# Some models contain something that depends on the clock rather than on the stocks.
# There are two tools for this, for two different situations:
#
# 1. A lookup of time: a quantity that CHANGES GRADUALLY.
#    Examples: a rate that varies with the season, a policy that phases in over several
#    weeks, a measured pattern over time. A lookup is the equivalent of a Stella
#    graphical function. You set it up once here, then call it inside sd_mod and use it
#    to scale a rate, e.g.
#        infection <- beta * season_fn(time) * S * I / N
#
# 2. events: something that HAPPENS INSTANTLY at one moment.
#    Examples: a one-off batch of cases arriving, a policy switching on at a set date,
#    a stock being reset. The solver stops at exactly that time, makes the change, and
#    carries on from the new values.
#
# Why not write ifelse(time > t0, ...) inside sd_mod instead? That makes the equations
# jump suddenly, and the adaptive solver may step over the jump or lose accuracy near it.
# An event makes the solver stop at the right moment, and a lookup gives it a smooth
# curve to follow. Rule of thumb: gradual change = lookup, sudden change = event.
#
# --- Lookups (Stella graphical functions): use as many as the model needs ---
# Each lookup is its own function with a name that says what it is (season_fn,
# policy_fn, crowding_fn ...), so they are not mixed up. Two lookups with the same name
# would silently overwrite each other. For each lookup, choose ONE way to define it,
# (a) or (b) below. A lookup can take TIME as its input, or ANY OTHER VARIABLE in the
# model, as a Stella graphical function does (see c).
#
# a) A table of points joined by straight lines. Best for measured or policy data.
#    rule = 2 holds the end values flat outside the table, as Stella does. Always use
#    it: without it, values outside the table become NA and break the model.
# season_fn <- approxfun(x = c(0, 50, 100), y = c(0, 1, 0.5), rule = 2)   # <<< EDIT
#
# b) A formula, e.g. a logistic S-curve that rises from `lo` to `hi` and is halfway at
#    `midpoint` (a larger `steepness` makes the change sharper). Best when you have a
#    theory for the shape. plogis() is R's built-in logistic curve. Put its numbers in
#    `parameters`, so scenarios can vary them. Give each lookup its own parameter names
#    (season_lo, season_hi, season_midpoint, season_steepness ...), and write this line
#    inside sd_mod instead of calling a function:
#        season <- season_lo + (season_hi - season_lo) *
#                  plogis(time, location = season_midpoint, scale = 1 / season_steepness)
#
# c) A lookup of another variable instead of time, e.g. an effect that depends on
#    crowding. Build it the same way as (a), but call it with that variable:
# crowding_fn <- approxfun(x = c(0, 1, 2), y = c(0.1, 1, 1.3), rule = 2)   # <<< EDIT
#    and inside sd_mod:   bites <- normal_bites * crowding_fn(density / normal_density)
#
# Defining a lookup does nothing until sd_mod calls it (see the reminder in sd_mod).
#
# --- events: each row of the table is ONE change to ONE stock ---
#   var     the stock's name, exactly as in `init`
#   time    when, in the model's time unit (it must lie within `times`)
#   value   the number to use
#   method  "replace" sets the stock to value; "add" adds value (a negative value
#           subtracts); "multiply" multiplies the stock by value (0.9 removes 10%)
# Rows can share a time (different stocks) or repeat a stock at different times.
# A scenario can have its own events (see `scenarios` below). NULL = no events.
#
# IMPORTANT: a table event changes only the stock named on that row, by a fixed number.
# Anything it removes simply disappears from the model. If you mean to MOVE amounts
# between stocks (say 10% of S into R) the table cannot do it, because it cannot
# calculate from the current stock values. Use the function form shown below.
events <- NULL                                                   # <<< EDIT
# Table form, example: 5 new cases arrive at time 20 and again at time 40
# events <- list(data = data.frame(var = "I", time = c(20, 40), value = 5, method = "add"))
#
# Function form, example: at time 50, move 10% of S into R (nobody is lost). The
# function receives the current stocks as the named vector y and returns the changed y.
# move_event <- function(t, y, parms) {
#   moved    <- 0.1 * y[["S"]]
#   y[["S"]] <- y[["S"]] - moved
#   y[["R"]] <- y[["R"]] + moved
#   y
# }
# events <- list(func = move_event, time = 50)

# Scenarios: a named list. Each element can override `parameters`, `init` and/or
# `events` by name; anything not mentioned keeps its base value above.
# Include at least one EXTREME scenario as a sanity test: set a key parameter to 0
# (the flow it drives should vanish) or to a very large value (the model should stay
# finite and sensible).
scenarios <- list(                                               # <<< EDIT
  "base" = list(),
  "no transmission (sanity test)" = list(parameters = c(beta = 0))
  # "another scenario" = list(parameters = c(gamma = 0.1), init = c(I = 50))
)


## ---- 5. Validation ---- ##
if (!is.numeric(times) || any(!is.finite(times)) || !all(diff(times) > 0)) {
  stop("'times' must be a numeric vector of finite values in increasing order.")
}
if (length(unique(names(init))) != length(init) || is.null(names(init))) {
  stop("Stock names in 'init' must be present and unique.")
}
if (length(unique(names(parameters))) != length(parameters) || is.null(names(parameters))) {
  stop("Parameter names in 'parameters' must be present and unique.")
}
if (length(intersect(names(init), names(parameters))) > 0) {
  stop("Stock names and parameter names must be disjoint (no overlap).")
}
if (any(!is.finite(init)) || (non_negative && any(init < 0))) {
  stop(paste0("Initial stock values must be finite", if (non_negative) " and not negative", "."))
}
if (length(scenarios) < 1 || is.null(names(scenarios)) ||
    any(names(scenarios) == "") || anyDuplicated(names(scenarios))) {
  stop("'scenarios' must be a list with a unique name for every element.")
}

# events must be a data frame of var, time, value, method, and refer to real stocks
check_events <- function(ev, label) {
  if (is.null(ev)) return(invisible(TRUE))
  if (!is.null(ev$func)) {                                       # function form
    if (!is.function(ev$func) || !is.numeric(ev$time)) {
      stop(label, ": function-form events must be list(func = <function>, time = <numeric>).")
    }
    if (any(ev$time < min(times) | ev$time > max(times))) {
      warning(label, ": some events fall outside the range of 'times' and will have no effect.")
    }
    return(invisible(TRUE))
  }
  d <- ev$data                                                   # table form
  if (!is.data.frame(d) || !all(c("var", "time", "value", "method") %in% names(d))) {
    stop(label, ": events must be list(data = data.frame(var, time, value, method)) ",
         "or list(func = <function>, time = <numeric>).")
  }
  if (!all(d$var %in% names(init))) {
    stop(label, ": events refer to unknown stock(s): ",
         paste(setdiff(d$var, names(init)), collapse = ", "))
  }
  if (!all(d$method %in% c("replace", "add", "multiply"))) {
    stop(label, ": event method must be \"replace\", \"add\" or \"multiply\".")
  }
  if (any(d$time < min(times) | d$time > max(times))) {
    warning(label, ": some events fall outside the range of 'times' and will have no effect.")
  }
  invisible(TRUE)
}
check_events(events, "Base events")

# scenario overrides must name things that exist (catches typos)
for (nm in names(scenarios)) {
  sc <- scenarios[[nm]]
  unknown_fields <- setdiff(names(sc), c("parameters", "init", "events"))
  if (length(unknown_fields) > 0) {
    stop("Scenario '", nm, "' has unknown field(s): ", paste(unknown_fields, collapse = ", "),
         " (allowed: parameters, init, events)")
  }
  bad <- c(setdiff(names(sc$parameters), names(parameters)),
           setdiff(names(sc$init), names(init)))
  if (length(bad) > 0) {
    stop("Scenario '", nm, "' overrides unknown name(s): ", paste(bad, collapse = ", "))
  }
  check_events(sc$events, paste0("Scenario '", nm, "'"))
}

# a nudge if the template's defaults have not been edited
if (identical(plot_title, "System dynamic model")) {
  message("Reminder: 'plot_title' is still the template default.")
}


## ---- 6. The model: auxiliaries, flows, then derivatives ---- ##
# deSolve calls this at every time step. Keep to the same order each time:
#   a) auxiliaries   b) flows   c) derivatives
# A stock's derivative = inflows - outflows. Return them in the same order as `init`.
#
# If non_negative is TRUE, a flow that drains a stock must not keep draining once the
# stock is empty. Either make the flow proportional to the stock (rate * stock), or
# limit it when the stock is empty, e.g.  ifelse(stock > 0, wanted, pmin(wanted, inflows)).
# (The second form is not smooth, so if the solver struggles prefer the first.)
#
# Inputs that change over time (see "Things that change over time" in section 4 for
# the purpose of each):
# - gradual change (a seasonal rate, a phased-in policy): use input_fn(time), or a
#   formula in `time`, here in the equations.
# - sudden change (switch on or off, a one-off input): use `events`, not an
#   ifelse(time > t0, ...) in these equations.
sd_mod <- function(time, state, parameters) {
  # Make the named stocks and parameters available by name in the equations.
  with(as.list(c(state, parameters)), {

    # a) auxiliaries (variables worked out from the stocks)           <<< EDIT
    N <- S + I + R

    # If you defined lookups (graphical functions) in section 4, APPLY them here, or in
    # the flows below. A lookup does nothing until it is called, and no error appears
    # if you forget. For example:
    #   seasonal_factor <- season_fn(time)                        # a lookup of time
    #   crowding        <- crowding_fn(density / normal_density)  # a lookup of another variable
    # then use the result in a flow, e.g.
    #   infection <- beta * seasonal_factor * S * I / N

    # b) flows (rates, per time unit). Name them, then build the derivatives from them.
    infection <- beta * S * I / N
    recovery  <- gamma * I

    # c) derivatives: net flow into each stock. Positive values increase the
    # stock, negative values decrease it.
    dS <- -infection
    dI <-  infection - recovery
    dR <-  recovery

    # The first element is the derivatives. Anything after is an extra output
    # column. Returning the flows lets you plot them, which is often the quickest
    # way to understand a model. Named, single values only.
    return(list(c(dS, dI, dR), infection = infection, recovery = recovery))
  })
}


## ---- 7. Run every scenario ---- ##
override <- function(x, new) {
  if (length(new) > 0) x[names(new)] <- new
  x
}

run_scenario <- function(sc, method = "lsoda") {
  deSolve::ode(
    y      = override(init, sc$init),               # starting values for the stocks
    times  = times,                                 # times at which to return results
    func   = sd_mod,                                # calculates the rates of change
    parms  = override(parameters, sc$parameters),   # supplied to sd_mod on each call
    method = method,                                # "lsoda": adaptive, handles stiff systems
    events = if (!is.null(sc$events)) sc$events else events
  )
}
# method = "euler" uses fixed steps at the spacing of `times` (to match Stella's
# Euler, use the same DT as the Stella model).

output <- lapply(names(scenarios), function(nm) {
  as.data.frame(run_scenario(scenarios[[nm]])) |> mutate(scenario = nm)
}) |>
  bind_rows() |>
  mutate(scenario = factor(scenario, levels = names(scenarios)))


## ---- 8. Checks (do these every time) ---- ##
stock_names <- names(init)

# 8a. Stocks that cannot be negative should not be, at any time in the run.
# Tiny negative values (about 1e-8 of the largest stock) are solver noise.
if (non_negative) {
  lowest <- tapply(apply(output[stock_names], 1, min), output$scenario, min)
  cat("smallest stock value, by scenario:\n"); print(signif(lowest, 3))
  tol <- 1e-8 * max(abs(as.matrix(output[stock_names])))
  if (any(lowest < -tol)) {
    warning("A stock went negative during the run in scenario(s): ",
            paste(names(lowest)[lowest < -tol], collapse = ", "),
            ". Check that flows draining a stock stop when it is empty.")
  }
}

# 8b. Closed-total check (only if you set check_closed_total <- TRUE above)
if (check_closed_total) {
  total <- rowSums(output[stock_names])
  drift <- tapply(total, output$scenario, function(x) max(abs(x - x[1])))
  cat("max drift in total, by scenario:\n"); print(signif(drift, 3))
}

# 8c. Compare with a known answer: an exact solution, a simplified limiting case of
# your model, or a hand calculation. Give one function per variable. It receives the
# times, the parameters and the starting values for that scenario, and returns the
# expected value of the variable at each time.
known <- NULL                                                    # <<< EDIT
# known <- list(
#   X = function(time, p, y0) y0[["X"]] * exp(-p[["k"]] * time)
# )
if (!is.null(known)) {
  if (!all(names(known) %in% names(output))) {
    stop("'known' refers to variable(s) that are not in the output: ",
         paste(setdiff(names(known), names(output)), collapse = ", "))
  }
  for (v in names(known)) {
    diffs <- sapply(names(scenarios), function(nm) {
      sc   <- scenarios[[nm]]
      rows <- output$scenario == nm
      exact <- known[[v]](output$time[rows], override(parameters, sc$parameters),
                          override(init, sc$init))
      max(abs(output[[v]][rows] - exact))
    })
    cat("max difference from known answer for", v, ", by scenario:\n"); print(signif(diffs, 3))
  }
}


## ---- 9. Key results ---- ##
# The one or two headline numbers the model exists to produce, by scenario.
# These are neutral summaries that suit any shape of curve: the highest and lowest
# values, the time each is first reached, and the value at the end of the run.
# which.max() and which.min() return the FIRST time, if a value is held for a while.
# Caution: if a variable decays towards zero, its minimum is just solver noise (a tiny
# value such as -3e-8, at an arbitrary time). Use final_value, or round, in that case.
key_results <- output |>
  group_by(scenario) |>
  summarise(max_value   = max(I),                   # <<< EDIT: replace I with your variable
            time_of_max = time[which.max(I)],
            min_value   = min(I),
            time_of_min = time[which.min(I)],
            final_value = last(I),                  # value at the last time in the run
            .groups = "drop")
print(key_results)
# write.csv(key_results, file.path(dir_out, "key_results.csv"), row.names = FALSE)


## ---- 10. Outputs ---- ##

# Long format: one row per time x scenario x variable (stocks and any extra outputs)
output_long <- output |>
  pivot_longer(-c(time, scenario), names_to = "Variable", values_to = "Value") |>
  mutate(Variable = factor(Variable, levels = unique(Variable)))

# Choose which variables to plot
if (!is.null(plot_vars)) {
  if (!all(plot_vars %in% levels(output_long$Variable))) {
    stop("'plot_vars' refers to variable(s) not in the output: ",
         paste(setdiff(plot_vars, levels(output_long$Variable)), collapse = ", "))
  }
  output_long <- output_long |>
    filter(Variable %in% plot_vars) |>
    mutate(Variable = factor(Variable, levels = plot_vars))
}

# Readable panel names
if (!is.null(var_labels)) {
  lvl <- levels(output_long$Variable)
  output_long <- output_long |>
    mutate(Variable = factor(Variable, levels = lvl,
                             labels = ifelse(lvl %in% names(var_labels), var_labels[lvl], lvl)))
}

# One panel per variable, one line per scenario
n_scen       <- nlevels(output_long$scenario)
scen_palette <- setNames(rep_len(base_cols, n_scen), levels(output_long$scenario))

p <- ggplot(output_long, aes(x = time, y = Value, colour = scenario)) +
  geom_line(linewidth = my_linewidth) +
  facet_wrap(~ Variable, scales = "free_y") +
  scale_colour_manual(values = scen_palette) +
  labs(title = plot_title,
       x = paste0("Time (", time_unit, ")"),
       y = value_unit,
       colour = NULL) +
  theme_minimal()

if (n_scen == 1) p <- p + theme(legend.position = "none")

print(p)
