._DirichletRegEnv <- new.env()

set_DR_env <- function(element, value){ assign(element, value, envir = ._DirichletRegEnv) }
get_DR_env <- function(element){ get(element, envir = ._DirichletRegEnv) }

set_DR_env("msg_drop1", TRUE)   # arm the drop1-warning when loaded



get_DR_caution <- function(){
  c(
    msg_drop1 = get_DR_env("msg_drop1")
  )
}

set_DR_caution <- function(print_messages){
  if(!is.logical(print_messages) || anyNA(print_messages)) stop(gettextf("%s must be either TRUE or FALSE.", sQuote("print_warnings")), domain = NA)
  set_DR_env("msg_drop1", print_messages)
  invisible(c(
    msg_drop1 = get_DR_env("msg_drop1")
  ))
}



.onLoad <- function(libname, pkgname){
  # set the internal variable isDEVEL for additional messages etc.
  set_DR_env("lib_loc", libname)
  set_DR_env("pkg_ver", packageVersion(pkg = pkgname, lib.loc = libname))
  set_DR_env("isDEVEL", length(unclass(get_DR_env("pkg_ver"))[[1L]]) > 3L)
}

.onAttach <- function(libname, pkgname){
  if(get_DR_env("isDEVEL")){
    packageStartupMessage(paste(c(
      if(interactive()) f_dst(max(60L, getOption("width"))) else NULL,
      strwrap(width = max(60L, getOption("width")), initial = initial_txt <- sprintf("%s: ", gettext("WARNING")),
        prefix = strrep(" ", init_txt_len <- nchar(initial_txt)), x = gettextf(fmt = c(
          "This is a development version of \"%1$s\"",
          "As it might contain bugs, you should use it with care.",
          "If you encounter any problems, please report them here:"
        ), pkgname)),
      paste0(strrep(" ", init_txt_len), "https://github.com/maiermarco/DirichletReg/issues"),
      if(interactive()) f_dst(max(60L, getOption("width"))) else NULL
    ), collapse = "\n"), domain = NA)
  }
}



.onUnload <- function(libpath){
  library.dynam.unload(chname = "DirichletReg", libpath = libpath) # unload DirichletReg's DLL
}



blank.trim <- function(x){
  .Deprecated(msg = "This function is unused and will be removed in future versions.")
  
  x_split <- unlist(strsplit(x, "^\\s+|\\s+$")) # trim leading/trailing space
  paste(x_split[x_split != ""], collapse = " ") # combine w/o empty char. elements # nolint
}



deparse_formula <- function(frml){
  if(!inherits(frml, "formula")) stop(gettextf("%s is not an instance of class 'formula'.", "'frml'"), domain = NA)
  parts <- as.character(frml)
  if(length(parts) != 3L || parts[1L] != "~") stop("unexpected error while deparsing a 'formula' object.")
  sprintf("%s ~ %s", parts[2L], parts[3L])
}



deparse_nocutoff <- function(expr, width.cutoff = 500L, ...){ # similar to deparse1() but removes duplicated whitespace
  paste(gsub("^[[:space:]]+|[[:space:]]+$", "", deparse(expr, width.cutoff = width.cutoff, ...)), collapse = " ") # no#lint: paste_linter
}



inv.logit <- function(x){
  .Deprecated(new = "qlogis(p)", old = "inv.logit(x)")
  log(x) - log(1.0 - x)
}



swrap <- function(text, type = c("stop", "warning", "message"), xdent){
  .Deprecated(msg = "This function is unused and will be removed in future versions.")
  
  if(missing(xdent)) xdent <- if(match.arg(type) == "message") 0L else 4L
  width <- if(getOption("width") < 40L) 40L else getOption("width")
  
  paste0(
    if(match.arg(type) == "stop") "\n" else "",
    paste0(strwrap(text, width = width, indent = xdent, exdent = xdent), collapse = "\n"),
  collapse = "")
}



na_delete <- function(x){
  if(is.null(dim(x))){
    x[is.finite(x)]
  } else if(length(dim(x)) == 2L){
    x[rowSums(!is.finite(x)) == 0L, ]
  } else {
    stop("'x' must be a vector or matrix-like object.")
  }
}

na.delete <- function(x){
  .Deprecated(new = "na_delete(x)", old = "na.delete(x)")
  na_delete(x)
}



make.symmetric <- function(x){
  .Deprecated(msg = "This function is unused and will be removed in future versions.")
  
  if(nrow(x) != ncol(x)) stop("'x' must be a square matrix")
  cell.ind <- which(is.na(x), arr.ind = TRUE)
  x[cell.ind] <- x[cell.ind[, 2:1]] # nolint
  x
}



pretty_list <- function(x, quotes = FALSE, oxford = TRUE, ampersand = FALSE, remove_empty_NA = TRUE){
  et <- sprintf(" %s ", if(ampersand) "&" else gettext("and")) # supports translations!
  
  if(remove_empty_NA) x <- x[!is.na(x) & nzchar(x)]
  if(quotes) x <- dQuote(x) # automatically inserts regular or fancy quotation marks according to getOption("useFancyQuotes")
  
  if(length(x) < 2L){
    x
  } else if(length(x) == 2L){
    paste(x, collapse = et)
  } else {
    if(oxford) et <- sprintf(",%s", et)
    paste(paste(head(x, -2L), collapse = ", "), paste(tail(x, 2L), collapse = et), sep = ", ")
  }

}



maxLik_code_msg <- function(maxLik_code){
  msg <- switch(as.character(maxLik_code),
    "1" = "gradient close to zero.",
    "2" = "successive function values within tolerance limit.",
    "3" = "last step could not find higher value - try changing \"steptol\".",
    "4" = "iteration limit exceeded.",
    "5" = "Infinite value.",
    "6" = "Infinite gradient.",
    "7" = "Infinite Hessian.",
    "8" = "Successive function values within relative tolerance limit.",
    "9" = "Hessian approximation cannot be improved because of gradient did not change.",
   "10" = "Lost patience: The optimizer has hit an inferior value too many times.",
  "100" = "Initial value out of range.",
          "UNKNOWN CODE"
  )
  
  if(maxLik_code %notin% c(1L, 2L, 8L)){
    if(msg != "UNKNOWN CODE"){
      warning(paste(strwrap(gettextf(
        c("Possible convergence problems!", "%1$s code %2$d: %3$s, see", "%4$s # Section 'Details'"),
        sQuote("maxLik"), maxLik_code, dQuote(msg), "help(\"returnCode\", package = \"maxLik\")"
      ), width = getOption("width")), collapse = "\n"), call. = FALSE, domain = NA)
    } else {
      warning(paste(strwrap(gettextf("Unknown %1$s code %2$d. Please report this at", sQuote("maxLik"), maxLik_code), width = getOption("width")), collapse = "\n"),
        "\nhttps://github.com/maiermarco/DirichletReg/issues", call. = FALSE, domain = NA)
    }
  }

}



# fancy single stripes
f_sst <- function(n){ strrep(if(interactive() && getOption("useFancyQuotes", default = FALSE)) "\u2500" else "-", n) }
# fancy double stripes
f_dst <- function(n){ strrep(if(interactive() && getOption("useFancyQuotes", default = FALSE)) "\u2550" else "=", n) }

# (optional: all lowercase with) capitalized first letter
first_cap <- function(x, all_lower = FALSE){ gsub("^([[:alpha:]])", "\\U\\1", if(all_lower) tolower(x) else x, perl = TRUE) }
