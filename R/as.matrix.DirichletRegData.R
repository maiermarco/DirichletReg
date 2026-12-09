as.matrix.DirichletRegData <- function(x, ...){
  
  # remove all special DirichletReg-attributes from matrix
  attributes(x)[c(
    "Y.original",
    "dims",
    "dim.names",
    "obs",
    "valid_obs",
    "normalized",
    "transformed",
    "base",
    "class"
  )] <- NULL
  
  # set class attribute
  class(x) <- c("matrix", "array")
  
  x

}
