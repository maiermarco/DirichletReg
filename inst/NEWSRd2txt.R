library(tools)
options(useFancyQuotes = TRUE)

package_grep <- function(regex){ grep("revdep", dir("..", pattern = regex, recursive = TRUE, full.names = TRUE), invert = TRUE, value = TRUE) }
.aspell_control <- function(wordlist) c("--master=en_US", if(missing(wordlist)) NULL else sprintf("--add-wordlists=%s", wordlist))

macros_env <- loadRdMacros(file.path(R.home("share"), "Rd", "macros", "system.Rd"))
DirichletReg_macros <- loadRdMacros("../man/macros/DirichletReg-macros.Rd")
for(drm in ls(DirichletReg_macros, all.names = TRUE)){
  assign(drm, get(drm, envir = DirichletReg_macros), envir = macros_env)
}; rm(DirichletReg_macros)


aspell_R   <- aspell(package_grep("\\.R$"), filter = "R", control = .aspell_control("WORDLIST_R.txt"))
aspell_Rd  <- aspell(sapply(package_grep("\\.Rd$"), parse_Rd, macros = macros_env), filter = list("Rd", drop = "\\references"), control = .aspell_control("WORDLIST_Rd.txt"))
#aspell_pot <- aspell(package_grep("\\.pot$"), filter = "pot", control = .aspell_control())
aspell_dcf <- aspell("../DESCRIPTION", filter = "dcf", control = .aspell_control())
#aspell_md  <- aspell(package_grep("\\.R?md$"), filter = "md", control = .aspell_control())

print(eval(str2expression(sprintf("rbind(%s)", paste(grep("^aspell\\_(R|Rd|pot|dcf|md)$", ls(), value = TRUE), collapse = ", ")))), verbose = TRUE)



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
