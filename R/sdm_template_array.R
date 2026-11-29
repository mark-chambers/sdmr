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
## Template for models whose stocks are split by one or more dimensions
## (age, sex, locality, deprivation quintile ...). For a handful of stocks with no
## dimensions, use sdm_template_simple.R instead.
##
## It runs as it stands, as an EXAMPLE: an SIR model split by age group (S
## susceptible, I infectious, R recovered; beta is a transmission rate and gamma a
## recovery rate). Work down the sections and replace each with your own model.
## Look for the <<< EDIT markers. Placeholder comments of the form <...> are there
## to be replaced.
##
## Naming conventions:
## - Stocks: capital letters (S, I, R). They are stored as arrays with one cell
##   per combination of the dimensions defined in the Dimensions section.
## - Parameters: short lower-case names, all held in the list `parameters`.
##   Each is a single value, or an array shaped like the dimensions.
## - Flows: name them (infection, recovery), then build the d-variables from them.
## - d-variables (dS, dI, ...) are rates of change, not stock values.
##
## How ode() works:
## 1. y = y0 gives ode() the starting values for all stocks (as one flat vector).
## 2. ode() calls sd_mod() with the current time, current stock values, and
##    parms = parameters.
## 3. sd_mod() unpacks the stocks into arrays, works out the auxiliaries and
##    flows, and calculates each stock's net flow (inflows minus outflows),
##    in stock units per time.
## 4. sd_mod() returns the rates in a list, in the same order as the stocks in
##    `init`. These rates are not the updated stock values.
## 5. The solver integrates the rates to estimate updated stock values. With
##    method = "lsoda" internal step sizes are chosen by the solver and need not
##    match `times`; `times` specifies when results are returned.
##
## Final steps: converting to a data frame and reshaping for plotting changes the
## output format, not the model calculation.
##
## Order of the script: 1-6 describe the model and check the set-up, 7 is the model,
## 8 runs it, 9 checks the results, 10 reports them.
## ---------------------------


## ---- 1. Packages ---- ##
library(deSolve)
library(dplyr)
library(tidyr)      # needs version 1.3.0 or later for separate_wider_delim()
library(ggplot2)


## ---- 2. Settings ---- ##

# Filepaths
dir_data <- "data"                       # <<< EDIT: data sub folder
# dir_out  <- "output"                   # <<< EDIT: where to save results

# Units (used to label the plots)
value_unit <- "People"                   # <<< EDIT: what does the model measure?
time_unit  <- "days"                     # <<< EDIT: every rate below is per this unit

# Can the stocks be negative? TRUE for counts of people.
# FALSE for quantities like temperature, which can legitimately be below zero.
non_negative <- TRUE                     # <<< EDIT

# Closed-total check. Set TRUE only if nothing enters or leaves the model, so the
# total across all stocks should never change. Leave FALSE if there are inflows,
# outflows, births, deaths, events that change stocks, or stocks that cannot be added.
check_closed_total <- FALSE              # <<< EDIT

# Readable names for the stocks in the plot legend (NULL = use the stock names)
stock_labels <- NULL                     # <<< EDIT, e.g. c(S = "Susceptible", I = "Infectious")

# Colours (cycled across stocks, so give at least as many as you have stocks)
base_cols    <- c("#2D7C82", "#A9A9A9", "#D98E04", "#8C4A8C", "#B5413B")
my_linewidth <- 1.5
plot_title   <- "System dynamic model"   # <<< EDIT


## ---- 3. Get data ---- ##
# Read real inputs here (population, rates, etc.) and use them in the Model setup.
# pop <- read.csv(file.path(dir_data, "population.csv"))                 # <<< EDIT


## ---- 4. Dimensions (the Stella "dimensions") ---- ##
# One entry per dimension, in a fixed order. Add more for more dimensions, e.g.
#   dn <- list(age = ..., sex = c("F","M"), loc = c("A","B"), dep = paste0("Q",1:5))
# Level names must not contain the character "|" (it is used to label cells).
dn <- list(                                                      # <<< EDIT
  age = c("0-14", "15-64", "65+")
)

dims    <- unname(lengths(dn))     # size of each dimension
n_cells <- prod(dims)              # number of cells in each stock

# "15-64|F|A|Q3"-style label for every cell, in the same order as as.vector()
cell_labels <- function() {
  do.call(paste, c(expand.grid(dn, stringsAsFactors = FALSE), sep = "|"))
}

# TRUE if x is an array shaped like the dimensions
is_cell_array <- function(x) {
  !is.null(dim(x)) && length(dim(x)) == length(dims) && all(dim(x) == dims)
}

# Spread a vector along dimension k to fill a whole array.
# Use it to build arrays of parameters or starting values that vary by one dimension.
#   along(c(1, 0.8, 1.2), 1)   # a parameter that varies by the first dimension
along <- function(v, k) {
  array(v[slice.index(array(0, dims), k)], dim = dims, dimnames = dn)
}

# Division that returns 0 where the denominator is 0 (e.g. an empty cell).
# Without it, a per-cell a / b gives NaN, which then spreads through the model.
safe_div <- function(a, b) ifelse(b > 0, a / b, 0)

# Full stock|cell names for the cells you describe, for use in `events`.
#   cells_where("S", age = "15-64")                    # every S cell in that age group
#   cells_where("S", age = "65+", loc = c("A", "B"))   # filter on several dimensions
cells_where <- function(stock, ...) {
  filt    <- list(...)
  unknown <- setdiff(names(filt), names(dn))
  if (length(unknown) > 0) stop("Unknown dimension(s): ", paste(unknown, collapse = ", "))
  grid <- expand.grid(dn, stringsAsFactors = FALSE)
  keep <- rep(TRUE, nrow(grid))
  for (d in names(filt)) keep <- keep & grid[[d]] %in% filt[[d]]
  paste(stock, cell_labels()[keep], sep = "|")
}

# Structured mixing, one contact matrix per dimension (optional; see the model below).
# mix_dim() applies matrix M along dimension k of array x; mix_all() applies one matrix
# per dimension in turn. The result has the same shape as the input. Assumes each
# dimension mixes independently of the others.
mix_dim <- function(x, M, k) {
  d    <- dim(x)
  perm <- c(k, setdiff(seq_along(d), k))          # bring dimension k to the front
  xm   <- M %*% matrix(aperm(x, perm), nrow = d[k])
  aperm(array(xm, dim = d[perm]), order(perm))    # put the dimensions back in order
}
mix_all <- function(P, mats) {
  for (k in seq_along(mats)) P <- mix_dim(P, mats[[k]], k)
  P
}


## ---- 5. Model setup ---- ##

# Parameters (the Stella constants)
# All parameters used in the model must be defined here. Use lower case short
# names, each with a description and unit. Each is a single value, or an array built
# with along() (or array()) that is shaped like the dimensions. It doesn't matter if
# one is defined but not used.
parameters <- list(                                              # <<< EDIT
  beta  = 0.4,                          # <description, unit>
  gamma = 0.2                           # <description, unit>
  # x = along(c(1.0, 0.8, 1.2), 1)      # example: a parameter that varies by the first dimension
)

# Contact matrices for structured mixing: one per dimension, in the same order as dn
# (rows and columns follow that dimension's levels). Used by mix_all() in the model.
# contact <- list(matrix(c(8, 3, 1,
#                          3, 6, 2,
#                          1, 2, 3), 3, 3, byrow = TRUE))            # <<< EDIT

# Lookup tables (the Stella graphical functions)
# rule = 2 holds the end values flat outside the range, as Stella does.
# effect_fn <- approxfun(x = c(0, 1, 2), y = c(0, 1, 1.3), rule = 2)   # <<< EDIT
# (For something that changes over TIME, see "Things that change over time" below
# the time frame: input_fn for gradual change, events for sudden change.)

# Initial states of the stocks. Each stock is an array shaped like the dimensions.
# Names must match those used in sd_mod below, and be in the same order.
N0 <- along(c(20000, 60000, 20000), 1)       # <description, unit>  <<< EDIT
I0 <- 0 * N0
I0["15-64"] <- 10                            # set cells by name, e.g. I0["15-64", , "A", ] <- 5

init <- list(
  S = N0 - I0,
  I = I0,
  R = 0 * N0
)

# Flat state vector for deSolve, with a label on every element
y0 <- unlist(lapply(init, as.vector))
names(y0) <- paste(rep(names(init), each = n_cells),
                   rep(cell_labels(), times = length(init)), sep = "|")

# Turn the flat vector back into one array per stock (used inside sd_mod)
unpack <- function(y) {
  stocks <- names(init)
  setNames(lapply(seq_along(stocks), function(i)
    array(y[(i - 1) * n_cells + seq_len(n_cells)], dim = dims, dimnames = dn)),
    stocks)
}

# Time frame
# Must be numeric and in increasing order
times <- seq(0, 365, by = 1)                                     # <<< EDIT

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
# --- events: each row of the table is ONE change to ONE CELL of one stock ---
#   var     the full cell name, as in names(y0), e.g. "S|15-64|F|A|Q3". To change every
#           cell in a group, use cells_where() to make one row per cell.
#   time    when, in the model's time unit (it must lie within `times`)
#   value   the number to use
#   method  "replace" sets the cell to value; "add" adds value to each cell (a negative
#           value subtracts); "multiply" multiplies each cell by value (0.9 removes 10%)
# Rows can share a time (different cells) or repeat a cell at different times.
# NULL = no events.
#
# IMPORTANT: a table event changes only the cells named, by a fixed number. Anything it
# removes simply disappears from the model. If you mean to MOVE amounts between stocks
# (say 10% of S into R) the table cannot do it, because it cannot calculate from the
# current stock values. Use the function form shown below.
events <- NULL                                                   # <<< EDIT
# Table form, example: 5 new cases arrive in EACH cell of the 15-64 age group at time 20
# events <- list(data = data.frame(var = cells_where("I", age = "15-64"),
#                                  time = 20, value = 5, method = "add"))
#
# Function form, example: at time 50, move 10% of S into R in the 15-64 age group
# (nobody is lost). The function receives the current stocks as the named vector y and
# returns the changed y. cells_where() lists the cells in the same order for S and R,
# so each S cell feeds the matching R cell.
# move_event <- function(t, y, parms) {
#   s <- cells_where("S", age = "15-64")
#   r <- cells_where("R", age = "15-64")
#   moved <- 0.1 * y[s]
#   y[s]  <- y[s] - moved
#   y[r]  <- y[r] + moved
#   y
# }
# events <- list(func = move_event, time = 50)


## ---- 6. Validation ---- ##
# times is finite and increasing
if (!is.numeric(times) || any(!is.finite(times)) || !all(diff(times) > 0)) {
  stop("'times' must be a numeric vector of finite values in increasing order.")
}
# dimension names are unique, every dimension has levels, and no level contains "|"
if (length(unique(names(dn))) != length(dn) || is.null(names(dn)) || any(lengths(dn) < 1)) {
  stop("Dimension names in 'dn' must be present and unique, and each dimension needs at least one level.")
}
if (any(grepl("|", unlist(dn), fixed = TRUE))) {
  stop("Dimension level names must not contain the character '|'.")
}
# parameters is a fully named list, with unique names
if (!is.list(parameters) || is.null(names(parameters)) || any(names(parameters) == "")) {
  stop("'parameters' must be a list with a name for every element.")
}
if (length(unique(names(parameters))) != length(parameters)) {
  stop("Parameter names in 'parameters' must be unique.")
}
# each parameter is a single value or an array shaped like the dimensions
# (a wrongly shaped one would otherwise be silently recycled)
bad_shape <- !vapply(parameters, function(p) is.list(p) || length(p) == 1 || is_cell_array(p),
                     logical(1))
if (any(bad_shape)) {
  stop("Parameter(s) with the wrong shape (need one value, or an array shaped like the dimensions): ",
       paste(names(parameters)[bad_shape], collapse = ", "))
}
# stock names are unique
if (length(unique(names(init))) != length(init) || is.null(names(init))) {
  stop("Stock names in 'init' must be present and unique.")
}
# names are disjoint between stocks and parameters
if (length(intersect(names(init), names(parameters))) > 0) {
  stop("Stock names and parameter names must be disjoint (no overlap).")
}
# every stock is an array shaped like the dimensions, with finite values
if (!all(vapply(init, is_cell_array, logical(1)))) {
  stop("Every stock in 'init' must be an array shaped like the dimensions (build it with along() or array()).")
}
if (any(!is.finite(y0)) || (non_negative && any(y0 < 0))) {
  stop(paste0("Initial stock values must be finite", if (non_negative) " and not negative", "."))
}
# events: either a table (var, time, value, method) referring to real cells, or a
# function with its times
if (!is.null(events)) {
  if (!is.null(events$func)) {                                   # function form
    if (!is.function(events$func) || !is.numeric(events$time)) {
      stop("Function-form 'events' must be list(func = <function>, time = <numeric>).")
    }
    if (any(events$time < min(times) | events$time > max(times))) {
      warning("Some events fall outside the range of 'times' and will have no effect.")
    }
  } else {                                                       # table form
    d <- events$data
    if (!is.data.frame(d) || !all(c("var", "time", "value", "method") %in% names(d))) {
      stop("'events' must be list(data = data.frame(var, time, value, method)) ",
           "or list(func = <function>, time = <numeric>).")
    }
    if (!all(d$var %in% names(y0))) {
      stop("Some events refer to cells that do not exist: ",
           paste(setdiff(d$var, names(y0)), collapse = ", "))
    }
    if (!all(d$method %in% c("replace", "add", "multiply"))) {
      stop("Event method must be \"replace\", \"add\" or \"multiply\".")
    }
    if (any(d$time < min(times) | d$time > max(times))) {
      warning("Some events fall outside the range of 'times' and will have no effect.")
    }
  }
}
# a nudge if the template's defaults have not been edited
if (identical(plot_title, "System dynamic model")) {
  message("Reminder: 'plot_title' is still the template default.")
}


## ---- 7. The model: auxiliaries, flows, then derivatives ---- ##
# deSolve calls this at every time step. Keep to the same order each time:
#   a) unpack the stocks   b) auxiliaries   c) flows   d) derivatives
# A stock's derivative = inflows - outflows. Return them in the same order as `init`.
#
# If non_negative is TRUE, a flow that drains a stock must not keep draining once the
# stock is empty. Either make the flow proportional to the stock (rate * stock), or
# limit it when the stock is empty, e.g.  ifelse(stock > 0, wanted, pmin(wanted, inflows)).
# (The second form is not smooth, so if the solver struggles prefer the first.)
#
# Inputs that change over time (see "Things that change over time" in the Model setup
# for the purpose of each):
# - gradual change (a seasonal rate, a phased-in policy): use input_fn(time), or a
#   formula in `time`, here in the equations.
# - sudden change (switch on or off, a one-off input): use `events`, not an
#   ifelse(time > t0, ...) in these equations.
sd_mod <- function(time, state, parameters) {
  with(parameters, {

    # a) stocks
    st <- unpack(state)
    S <- st$S; I <- st$I; R <- st$R

    # b) auxiliaries (variables worked out from the stocks)             <<< EDIT
    N          <- S + I + R
    prevalence <- sum(I) / sum(N)           # everyone mixes equally
    lambda     <- beta * prevalence         # per-person rate of infection
    # Structured mixing instead (define `contact` in the Model setup):
    # lambda <- beta * mix_all(safe_div(I, N), contact)    # one value per cell
    # beta then needs scaling to hit a target R0. See sd_array_models.R (scale_beta).

    # If you defined lookups (graphical functions) in section 5, APPLY them here, or in
    # the flows below. A lookup does nothing until it is called, and no error appears
    # if you forget. For example:
    #   seasonal_factor <- season_fn(time)                        # a lookup of time
    #   crowding        <- crowding_fn(density / normal_density)  # a lookup of another variable
    # then use the result in a flow, e.g.
    #   infection <- beta * seasonal_factor * S * I / N

    # c) flows (rates, per time unit). Name them, then build the derivatives from them.
    infection  <- S * lambda
    recovery   <- gamma * I

    # d) derivatives, in the same order as `init`
    # Each is the net flow into the stock: positive values increase it,
    # negative values decrease it.
    dS <- -infection
    dI <-  infection - recovery
    dR <-  recovery

    # The first element is the derivatives. Anything after is an extra output column:
    # named, SINGLE values only, so total an array flow with sum() (or sum over
    # the cells you want). Returning flows lets you plot them.
    return(list(c(dS, dI, dR),
                prevalence     = prevalence,
                new_infections = sum(infection),
                recoveries     = sum(recovery)))
  })
}


## ---- 8. Processing ---- ##

# A function, so scenarios and sensitivity runs are one-liners
run_model <- function(parameters, method = "lsoda") {
  deSolve::ode(
    y      = y0,           # Starting values for the stocks; updated as the model runs
    times  = times,        # Times at which to return results
    func   = sd_mod,       # Function that calculates the rates of change
    parms  = parameters,   # Parameters supplied to sd_mod on each call
    method = method,       # "lsoda" is adaptive and handles stiff systems
    events = events
  )
}
# method = "euler" uses fixed steps at the spacing of `times`. To match Stella's
# Euler, use a `times` grid with the same DT and add a non-negative guard.

output <- run_model(parameters)


## ---- 9. Checks (do these every time) ---- ##
state_cols <- grep("\\|", colnames(output))   # the stock columns (names contain "|")

# 9a. Stocks that cannot be negative should not be, at any time in the run.
# Tiny negative values (about 1e-8 of the largest stock) are solver noise.
if (non_negative) {
  lowest <- min(output[, state_cols])
  cat("smallest stock value:", signif(lowest, 3), "\n")
  if (lowest < -1e-8 * max(abs(output[, state_cols]))) {
    warning("A stock went negative during the run (smallest value ", signif(lowest, 3),
            "). Check that flows draining a stock stop when it is empty.")
  }
}

# 9b. Closed-total check (only if you set check_closed_total <- TRUE above)
if (check_closed_total) {
  total <- rowSums(output[, state_cols])
  cat("max drift in total:", signif(max(abs(total - total[1])), 3), "\n")
}

# 9c. Compare with a known answer: an exact solution, a simplified limiting case
# (for example with the dimensions collapsed to one group), or a hand calculation.
# Give one function per stock. It receives the times, the parameters and the initial
# stocks, and returns the expected TOTAL of that stock over all cells at each time.
known <- NULL                                                    # <<< EDIT
# known <- list(
#   X = function(time, p, y0) sum(y0$X) * exp(-p$k * time)
# )
if (!is.null(known)) {
  if (!all(names(known) %in% names(init))) {
    stop("'known' refers to stock(s) that do not exist: ",
         paste(setdiff(names(known), names(init)), collapse = ", "))
  }
  for (v in names(known)) {
    cols  <- grep(paste0("^", v, "\\|"), colnames(output))
    obs   <- rowSums(output[, cols, drop = FALSE])
    exact <- known[[v]](output[, "time"], parameters, init)
    cat("max difference from known answer for", v, ":", signif(max(abs(obs - exact)), 3), "\n")
  }
}


## ---- 10. Outputs ---- ##

# Convert to long format: one row per time x stock x cell, one column per dimension
output_long <- as.data.frame(output) |>
  select(time, contains("|")) |>
  pivot_longer(-time, names_to = "cell", values_to = "Value") |>
  separate_wider_delim(cell, delim = "|", names = c("Stock", names(dn))) |>
  mutate(Stock = factor(Stock, levels = names(init)),
         across(all_of(names(dn)), ~ factor(.x, levels = dn[[cur_column()]])))

# ARRAYSUM equivalent: total over every dimension except the ones you group by
totals <- output_long |> group_by(time, Stock) |> summarise(Value = sum(Value), .groups = "drop")

# Extra outputs returned by sd_mod (flows, prevalence ...), one row per time
extras <- as.data.frame(output)[, c("time", setdiff(colnames(output)[-1], colnames(output)[state_cols])),
                                drop = FALSE]

# Key results: the one or two headline numbers the model exists to produce. These are
# neutral summaries that suit any shape of curve: the highest and lowest values, the
# time each is first reached, and the value at the end of the run. which.max() and
# which.min() return the FIRST time, if a value is held for a while.
# Caution: if a variable decays towards zero, its minimum is just solver noise (a tiny
# value such as -3e-8, at an arbitrary time). Use final_value, or round, in that case.
key_results <- totals |>
  filter(Stock == "I") |>                                        # <<< EDIT: your stock
  summarise(max_value   = max(Value),
            time_of_max = time[which.max(Value)],
            min_value   = min(Value),
            time_of_min = time[which.min(Value)],
            final_value = last(Value))                           # value at the last time
print(key_results)
# write.csv(key_results, file.path(dir_out, "key_results.csv"), row.names = FALSE)

# Plot using ggplot2, one panel per level of one dimension
plot_by       <- names(dn)[1]                                    # <<< EDIT
stock_palette <- setNames(rep_len(base_cols, length(init)), names(init))

p <- output_long |>
  group_by(time, Stock, across(all_of(plot_by))) |>
  summarise(Value = sum(Value), .groups = "drop") |>
  ggplot(aes(x = time, y = Value, colour = Stock)) +
  geom_line(linewidth = my_linewidth) +
  facet_wrap(plot_by) +
  scale_colour_manual(values = stock_palette,
                      labels = if (is.null(stock_labels)) waiver() else stock_labels) +
  labs(title = plot_title,
       x = paste0("Time (", time_unit, ")"),
       y = value_unit) +
  theme_minimal()

print(p)


## ---- 11. Optional: scenarios and sensitivity ---- ##
# Because run_model() takes the parameter list, a scenario is a copy with one change:
# scenario <- modifyList(parameters, list(beta = 0.3))
# output_b <- run_model(scenario)
#
# Include at least one EXTREME scenario as a sanity test: set a key parameter to 0
# (the flow it drives should vanish) or to a very large value (the model should
# stay finite and sensible).
# output_zero <- run_model(modifyList(parameters, list(beta = 0)))
#
# Sensitivity over a range:
# betas <- seq(0.2, 0.6, by = 0.1)
# max_values <- sapply(betas, function(b) {
#   o <- run_model(modifyList(parameters, list(beta = b)))
#   max(rowSums(o[, grep("^I\\|", colnames(o))]))
# })
# plot(betas, max_values, type = "b", xlab = "beta", ylab = "Maximum infectious")
