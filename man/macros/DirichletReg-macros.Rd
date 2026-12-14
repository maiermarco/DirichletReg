\newcommand{\GithubIssue}{\ifelse{text}{<https://github.com/maiermarco/DirichletReg/issues/#1>}{\href{https://github.com/maiermarco/DirichletReg/issues/#1}{##1}}}
\newcommand{\GithubPR}{\ifelse{text}{<https://github.com/maiermarco/DirichletReg/pull/#1>}{\href{https://github.com/maiermarco/DirichletReg/pull/#1}{##1}}}
\newcommand{\GithubAccount}{\ifelse{text}{#2 (@#1)}{\href{https://github.com/#1}{\I{#2}}}}
\newcommand{\ospace}{\ifelse{latex}{\out{\ }}{ }}

\newcommand{\authorMJM}{\author{\I{Marco J.\ospace{}Maier}}}
