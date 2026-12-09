### from stats:::safe_pchisq for stats:::drop1.*
safe_pchisq <- function(q, df, ...){
  .Deprecated(new = "pchisq(q, ifelse(df <= 0.0, NA_real_, df), ...)", old = "safe_pchisq(q, df, ...)")
  df[df <= 0.0] <- NA
  pchisq(q = q, df = df, ...)
}



extractAIC.DirichletRegModel <- function(fit, scale, k = 2.0, ...){
  npar <- fit$npar
  c(npar, AIC(fit) + (k - 2.0) * npar)
}



drop1.DirichletRegModel <- function(
  object,
  scope,
  test      = c("LRT", "none"),
  k         = 2.0,
  sort      = TRUE,
  verbosity = 1L,
  ...
){
  
  ### print caveat
  if(get("print_drop1_message", envir = ._DirichletRegEnv) && !exists("._DirichletReg_drop1_warning", where = ".GlobalEnv")){ # keep ._DirichletReg_drop1_warning for legacy code
    assign("print_drop1_message", FALSE, envir = ._DirichletRegEnv) # disable in this session
    
    message(paste(c(
      if(interactive()) f_dst(max(40L, getOption("width"))) else NULL,
      strwrap(width = max(40L, getOption("width")), initial = initial_txt <- sprintf("%s: ", gettext("CAVEAT")),
        prefix = strrep(" ", init_txt_len <- nchar(initial_txt)), x = gettextf(fmt = c(
          "%1$s is still an experimental feature.",
          "If you plan to use this function, please double-check results, e.g., by comparing models using %2$s. This warning will only be displayed once per session (see %3$s)."
        ), "drop1()", "anova()", "?set_DR_caution")),
      if(interactive()) f_dst(max(40L, getOption("width"))) else NULL
    ), collapse = "\n"), domain = NA)
  }
  ###
  
  if(!is.numeric(verbosity) || verbosity < 0L) stop("'verbosity' must be a positive integer.")
  if(verbosity != as.integer(verbosity)){
    verbosity <- as.integer(verbosity)
    warning(gettextf("'verbosity' is not an integer (rounded to %d)", verbosity), domain = NA)
  }
  
  if(missing(test)){
    test <- "LRT"
  } else if(test == "Chisq"){
    test <- "LRT"
    message("Use test = \"LRT\" instead of \"Chisq\".")
  } else 
  test <- match.arg(test, c("LRT", "none"))
  
  model_mat <- model.matrix(object)
  Frmula    <- as.Formula(formula(object))
  
  if(object$parametrization == "common"){
    asgn     <- lapply(model_mat[["X"]], attr, which = "assign")
    term_lab <- lapply(seq_len(object$dims), function(f_index){ attr(terms(Frmula, rhs = f_index), "term.labels") })
  } else {
    asgn <- list(
      attr(model_mat[["X"]][[1L]], which = "assign"),
      attr(model_mat[["Z"]]      , which = "assign")
    )
    term_lab <- list(
      attr(terms(Frmula, rhs = 1L), "term.labels"),
      attr(terms(Frmula, rhs = 2L), "term.labels")
    )
  }
  
  # define scope for variables to drop
  if(missing(scope)){
    scope <- lapply(seq_along(term_lab), function(f_index){
      drop.scope(formula(Frmula, rhs = f_index))
    })
  } else {
    stop("\"scope\" is not implemented yet!") # TODO implement
  # if(!is.character(scope)){
  #   scope <- attr(terms(update.formula(object, scope)), "term.labels")
  # }
  # if(!all(match(scope, term_lab, 0L) > 0L)){
  #   stop("scope is not a subset of term labels")
  # }
  }
  
  ndrop <- lapply(seq_along(scope), function(i){ match(scope[[i]], term_lab[[i]]) })
  
  ###
  # naming stuff
  if(object$parametrization == "common"){
    names(asgn) <- names(term_lab) <- names(scope) <- names(ndrop) <- object$varnames
  } else {
    names(asgn) <- names(term_lab) <- names(scope) <- names(ndrop) <- c("Mean", "Precision")
  }
  ###
  
  scp_len <- lapply(scope, length)
  chisq   <- -2.0 * object$logLik
  dfs     <- lapply(scp_len, numeric)
  dev     <- lapply(scp_len, numeric)
  
#  y <- object$Y
#  wt <- object$weights
  
  msg_names <- gettext("Mean", "Precision")
  msg_names <- if(object$parametrization == "common") sprintf("%s #%d:", dQuote(object$varnames), seq_len(object$dims)) else sprintf("%s:", msg_names)
  
  # refit and save values
  for(comp in seq_along(scp_len)){                               # loop over all dependent variables
    for(subterm in seq_len(scp_len[[comp]])){                    # loop over all terms in that sub-model
      removed_term <- term_lab[[comp]][ndrop[[comp]][subterm]]   # extract the term to be deleted from the terms labels
      
      if(verbosity > 0L){
        message(gettextf(fmt = "%s Removing term %s", msg_names[comp], removed_term), domain = NA)
        flush.console()
      }
      
      z_val <- update(object, as.formula(sprintf(". ~ %s",
          paste(unlist(lapply(seq_along(scp_len), function(idx){ if(idx != comp){ "." } else { sprintf(". - %s", removed_term)} })), collapse = " | ")
        )))
      
      dfs[[comp]][subterm] <- z_val$npar
      dev[[comp]][subterm] <- -2.0 * z_val$logLik
    }
  }
  
  # add components in front of terms
  if(object$parametrization == "alternative"){
    scope[[1L]] <- if(length(scope[[1L]]) == 0L) NULL else paste("Mean:", scope[[1L]])
    scope[[2L]] <- if(length(scope[[2L]]) == 0L) NULL else paste("Prec:", scope[[2L]])
  } else {
    for(i in seq_along(scope)){
      scope[[i]] <- if(length(scope[[i]]) == 0L) NULL else sprintf("%s: %s", names(asgn)[i], scope[[i]])
    }
  }
  
  scope   <- c("<none>",    unlist(scope))
  dfs     <- c(object$npar, unlist(dfs))
  dev     <- c(chisq,       unlist(dev))
  aic     <- dev + k * dfs
  dfs     <- dfs[1L] - dfs
  dfs[1L] <- NA_real_
  
  aic <- aic + (AIC(object, k = k) - aic[1L]) # TODO !?
  
  aod <- data.frame(Df = dfs, Deviance = dev, AIC = aic, row.names = scope, check.names = FALSE)
  if(all(is.na(aic))) aod <- aod[, -3L]
  
  if(test == "LRT"){
    dev_diff       <- pmax(0.0, dev - dev[1L])
    dev_diff[1L]   <- NA_real_
    noNA           <- !is.na(dev_diff)
    aod$LRT        <- dev_diff
    p_val          <- rep(NA_real_, length(dev_diff))
    p_val[noNA]    <- pchisq(dev_diff[noNA], ifelse(aod$Df[noNA] <= 0.0, NA_real_, aod$Df[noNA]), lower.tail = FALSE)
    aod$`Pr(>Chi)` <- p_val
    
    if(sort) aod <- aod[order(aod$`Pr(>Chi)`, decreasing = TRUE, na.last = FALSE), ]
  }
  
  class(aod) <- c("anova", "data.frame")
  
  attr(aod, "heading") <- c(gettext("Single term deletions"), paste0("\n", gettext("Model"), ":"), deparse_formula(formula(object)))
  
  aod

}
