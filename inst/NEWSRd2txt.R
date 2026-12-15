library(tools)
options(useFancyQuotes = TRUE)



# get all package files matching the regex pattern (except in revdep)
package_grep <- function(regex){ grep("^..[/\\]revdep[/\\]", dir("..", pattern = regex, recursive = TRUE, full.names = TRUE), invert = TRUE, value = TRUE) }
# set up aspell settings (incl. custom wordlists)
aspell_control <- function(wordlist) c("--master=en_US", if(missing(wordlist)) NULL else sprintf("--add-wordlists=%s", wordlist),
    "--add-wordlists=wordlist_names.txt", "--add-wordlists=wordlist_stats.txt", "--add-wordlists=wordlist_DirichletReg.txt",
    sprintf('--add-wordlists="%s"', file.path(R.home("share"), "dictionaries", c("en_stats.rds", "R_manuals.rds", "R_Rd_files.rds", "R_vignettes.rds")))
  )

# read and combine Rd-macros from the package and NEWS.Rd
macros_env <- loadRdMacros(file.path(R.home("share"), "Rd", "macros", "system.Rd"))
DirichletReg_macros <- loadRdMacros("../man/macros/DirichletReg-macros.Rd")
for(drm in ls(DirichletReg_macros, all.names = TRUE)){
  assign(drm, get(drm, envir = DirichletReg_macros), envir = macros_env)
}; rm(DirichletReg_macros)

# check spelling
aspell_R   <- aspell(package_grep("\\.R$"), filter = "R", control = aspell_control())
aspell_Rd  <- aspell(sapply(package_grep("\\.Rd$"), parse_Rd, macros = macros_env), filter = list("Rd", drop = "\\references"), control = aspell_control())
#aspell_pot <- aspell(package_grep("\\.pot$"), filter = "pot", control = aspell_control())
aspell_dcf <- aspell("../DESCRIPTION", filter = "dcf", control = aspell_control())
aspell_md  <- aspell(package_grep("README\\.R?md$"), filter = "md", control = aspell_control("wordlist_README.txt"))

# print any typos
if(nrow(typos <- do.call("rbind", lapply(ls(pattern = "^aspell\\_(R|Rd|pot|dcf|md)$"), get))) > 0L){
  message("\n\n\nPotential typing errors found:\n", strrep("=", min(120L, getOption("width"))), "\n\a")
  print(typos, verbose = TRUE)
  message("\n", strrep("=", min(120L, getOption("width"))), "\n\n\n")
}



# NEWS.Rd --> ../NEWS.md
parsed_rd <- Rd2md::read_rdfile(path = "NEWS.Rd")
writeLines(Rd2md::as_markdown(parsed_rd), con = "../NEWS.md")



# NEWS.Rd --> ../NEWS
Rd2txt_options(
  width            = 90L,
  minIndent        = 2L,
  extraIndent      = 2L,
  sectionIndent    = 2L,
  sectionExtra     = 2L,
  underline_titles = FALSE,
  unicode_symbols  = TRUE,
  itemBullet       = "\u2022 ",
  descStyle        = "colon"
)
Rd2txt("NEWS.Rd", out="../NEWS", package = "DirichletReg", stages = c("build", "install", "render"), outputEncoding = "UTF-8")



# NEWS.Rd --> NEWS.pdf
system("R CMD Rd2pdf --no-preview --encoding=UTF-8 --force NEWS.Rd")
compactPDF("NEWS.pdf", gs_quality="printer", verbose = TRUE)



# build CITATION.cff
pkg_desc <- read.dcf("../DESCRIPTION")[1L, ]
writeLines(sprintf(grep("^[^#]", readLines("build_CITATION-cff.yaml"), value = TRUE), pkg_desc["Version"], pkg_desc["Date"]), con = "../CITATION.cff")



# build README.md
knitr::knit(input = "../README.Rmd", output = "../README.md")
