\encoding{UTF-8}
\name{Auxiliaries}
\alias{get_DR_caution}
\alias{set_DR_caution}
\title{Auxiliary Functions for \pkg{DirichletReg}}
\description{
  \code{get_DR_caution()} and \code{set_DR_caution()} show and control whether additional cautionary messages will be printed (currently only implemented in \code{\link[=drop1.DirichletRegModel]{drop1}}).
}
\usage{
get_DR_caution()
set_DR_caution(print_messages)
}
\arguments{
  \item{print_messages}{a logical value determining whether messages are printed (\code{TRUE}) or not (\code{FALSE}).}
}
%\details{
%}
\value{
  \code{get_DR_caution} returns a vector with the status of each message (currently just one element).
  \code{set_DR_caution} returns the same list as \code{get_DR_caution} with changed values.
}
\authorMJM%
\examples{
ALake <- ArcticLake["depth"]
ALake$AL <- DR_data(ArcticLake[, 1:3])
mod1 <- DirichReg(AL ~ depth, data = ALake, model = "alternative")

# if drop1 is called for the first time in this session, a warning will be issued:
d1res <- drop1(mod1)

# get_DR_caution reports that "print_drop1_message" is FALSE, so nothing is printed:
get_DR_caution()
# drop1 does not print a the message:
d1res <- drop1(mod1)

# using set_DR_caution to switch on all messages and drop1 prints it again:
set_DR_caution(TRUE)
d1res <- drop1(mod1)
}
