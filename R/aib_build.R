#' Build an AIBias audit object
#'
#' @description
#' Constructs the core `aibias` S3 object from a panel dataset. Validates
#' the panel structure and prepares internal data for downstream analysis.
#'
#' @param data A data frame in long (panel) format.
#' @param id Character. Name of the unit identifier column.
#' @param time Character. Name of the time/wave column (integer or factor).
#' @param group Character. Name of the protected group column.
#' @param decision Character. Name of the binary decision column. Numeric
#'   0/1, logical, or character/factor with values "0"/"1" or
#'   "TRUE"/"FALSE" (any case); `NA` marks a present unit without a recorded
#'   decision. Any other value is an error.
#' @param schedule Optional vector of all scheduled occasions, in order. Use it
#'   when an occasion may be absent from `data` altogether, so that the
#'   occasions on either side are not treated as consecutive. If NULL, the
#'   levels of `time` are used when it is a factor (including unused levels),
#'   otherwise its sorted unique values. Every value of `time` must appear in
#'   the schedule.
#' @param outcome Character or NULL. Optional downstream outcome column.
#' @param verbose Logical. Print validation messages. Default TRUE.
#'
#' @return An object of class `"aibias"`.
#'
#' @details
#' The function expects a balanced or unbalanced panel where:
#' - `id` indexes units observed over multiple periods
#' - `time` is an ordered index, mapped to its position in the schedule
#' - `group` is a categorical variable indicating protected group membership
#' - `decision` is a binary 0/1 variable (1 = favorable decision)
#'
#' Each unit may have at most one row per occasion. A row whose decision is
#' `NA` marks a unit that was present (for example, eligible or enrolled) at
#' that occasion but has no recorded decision. [AIBias::aib_decompose()]
#' reports such units separately from units with no row at all.
#'
#' Group membership is taken from `group` at each row. If a unit's group
#' changes over time, `aib_build()` warns; trajectory and transition
#' summaries can still be computed, but [AIBias::aib_decompose()] and
#' [AIBias::aib_bootstrap()] stop, because both follow units over time and
#' need one group per unit.
#'
#' @examples
#' data(lending_panel)
#' obj <- aib_build(lending_panel,
#'                  id       = "applicant_id",
#'                  time     = "year",
#'                  group    = "race",
#'                  decision = "approved")
#'
#' @export
aib_build <- function(data,
                      id,
                      time,
                      group,
                      decision,
                      outcome  = NULL,
                      verbose  = TRUE,
                      schedule = NULL) {

  # ---- Input validation ------------------------------------------------
  data  <- as_tibble(data)
  cols  <- c(id, time, group, decision)
  if (!is.null(outcome)) cols <- c(cols, outcome)

  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols) > 0) {
    abort(c(
      "Missing columns in `data`:",
      paste0("  x ", missing_cols)
    ))
  }

  # Coerce decision to integer 0/1
  data[[decision]] <- .coerce_decision(data[[decision]], decision)

  # Map time onto the schedule
  tvals <- data[[time]]
  if (is.null(schedule)) {
    schedule <- if (is.factor(tvals)) levels(tvals) else sort(unique(tvals))
  } else {
    if (anyDuplicated(schedule)) abort("`schedule` contains duplicated occasions.")
  }
  if (anyNA(tvals)) abort("`time` contains missing values.")
  off <- setdiff(unique(as.character(tvals)), as.character(schedule))
  if (length(off) > 0) {
    abort(c("Every value of `time` must appear in `schedule`.",
            "x" = paste0("Not in schedule: ", paste(off, collapse = ", "))))
  }
  raw_times       <- schedule
  time_map        <- setNames(seq_along(raw_times), as.character(raw_times))
  data$.time_int  <- unname(time_map[as.character(tvals)])
  absent <- setdiff(seq_along(raw_times), unique(data$.time_int))
  if (length(absent) > 0) {
    warn(paste0("Scheduled occasion(s) with no rows: ",
                paste(raw_times[absent], collapse = ", "),
                ". Steps into and out of them have no paired units."))
  }

  # One row per unit and occasion
  dup <- duplicated(data[c(id, time)])
  if (any(dup)) {
    abort(c(
      "Each unit may have at most one row per occasion.",
      "x" = paste0(sum(dup), " duplicated `", id, "` x `", time, "` row(s).")
    ))
  }

  # Unused levels of a factor id (e.g. after subsetting) carry no units
  if (is.factor(data[[id]])) data[[id]] <- droplevels(data[[id]])

  # Factor-encode group
  if (anyNA(data[[group]]))
    abort("`group` contains missing values.")
  data[[group]] <- as.factor(data[[group]])
  n_grp_per_unit <- tapply(as.integer(data[[group]]), as.character(data[[id]]),
                           function(x) length(unique(x)))
  group_varies <- any(n_grp_per_unit > 1)
  if (group_varies) {
    warn(paste0(
      sum(n_grp_per_unit > 1), " unit(s) change `", group, "` over time. ",
      "Trajectories and transitions use the group recorded at each occasion; ",
      "`aib_decompose()` and `aib_bootstrap()` need one group per unit and will stop."))
  }
  groups        <- levels(data[[group]])

  # Basic panel summary
  n_units  <- length(unique(data[[id]]))
  n_times  <- length(raw_times)
  n_groups <- length(groups)

  if (verbose) {
    cli_h1("AIBias: Building audit object")
    cli_alert_info("Units       : {n_units}")
    cli_alert_info("Time points : {n_times} ({paste(raw_times, collapse = ', ')})")
    cli_alert_info("Groups      : {n_groups} ({paste(groups, collapse = ', ')})")
    cli_alert_info("Decision    : '{decision}' (mean = {round(mean(data[[decision]], na.rm=TRUE), 3)})")
    if (!is.null(outcome))
      cli_alert_info("Outcome     : '{outcome}'")
  }

  # ---- Compute base rates by group x time --------------------------------
  rates <- .compute_rates(data, group, decision, ".time_int")

  # ---- Build object ------------------------------------------------------
  obj <- structure(
    list(
      data     = data,
      meta     = list(
        id        = id,
        time      = time,
        time_int  = ".time_int",
        time_map  = time_map,
        group     = group,
        decision  = decision,
        outcome   = outcome,
        groups    = groups,
        n_units   = n_units,
        n_times   = n_times,
        raw_times = raw_times,
        group_varies = group_varies
      ),
      rates          = rates,
      bias           = NULL,
      transitions    = NULL,
      amplification  = NULL,
      adjusted       = NULL,
      bootstrap      = NULL,
      decomposition  = NULL,
      diagnostics    = list()
    ),
    class = "aibias"
  )

  if (verbose) cli_alert_success("Object built successfully.")
  obj
}


# -------------------------------------------------------------------------
# Internal helpers
# -------------------------------------------------------------------------

.coerce_decision <- function(x, name = "decision") {
  bad <- function(v) abort(c(
    paste0("`", name, "` must be binary: 0/1, TRUE/FALSE, or \"0\"/\"1\"."),
    "x" = paste0("Found value(s): ", paste(utils::head(unique(v), 5), collapse = ", "))))
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x)) return(as.integer(x))
  if (is.character(x)) {
    y <- toupper(trimws(x))
    out <- rep(NA_integer_, length(y))
    out[y %in% c("1", "TRUE")]  <- 1L
    out[y %in% c("0", "FALSE")] <- 0L
    unknown <- !is.na(y) & !(y %in% c("0", "1", "TRUE", "FALSE"))
    if (any(unknown)) bad(x[unknown])
    return(out)
  }
  if (is.numeric(x)) {
    unknown <- !is.na(x) & !(x %in% c(0, 1))
    if (any(unknown)) bad(x[unknown])
    return(as.integer(x))
  }
  bad(x)
}

.compute_rates <- function(data, group, decision, time_int) {
  data |>
    group_by(.data[[group]], .data[[time_int]]) |>
    summarise(
      n          = n(),
      n_positive = sum(.data[[decision]], na.rm = TRUE),
      rate       = mean(.data[[decision]], na.rm = TRUE),
      .groups    = "drop"
    ) |>
    rename(group = 1, time = 2)
}
