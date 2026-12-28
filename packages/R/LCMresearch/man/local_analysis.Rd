\name{local_analysis}
\alias{lcm_fingerprint_local}
\alias{lcm_compare_local}
\title{Local fingerprints and user-owned profile comparisons}
\description{Use the installed LCM Python engine to prepare user-owned data and calculate a fingerprint or a pairwise comparison. No Atlas catalog, network request or biological QC is performed.}
\usage{
lcm_fingerprint_local(input, configuration = "S1|abundance",
  options = list(), python = Sys.getenv("LCM_PYTHON", "python3"))
lcm_compare_local(input, reference, configuration = "S1|abundance",
  options = list(), reference_options = options,
  python = Sys.getenv("LCM_PYTHON", "python3"))
}
\arguments{
\item{input}{Path to the query CSV on the local computer.}
\item{reference}{Path to a user-owned reference CSV.}
\item{configuration}{An existing LCM fingerprint configuration ID.}
\item{options}{Existing input preparation options, including input mode and measurement scale.}
\item{reference_options}{Input preparation options for the reference.}
\item{python}{Python executable with the matching LCM package installed.}
}
\value{A list containing local fingerprint features or the existing pairwise score, shared-feature count, status and feature contributions.}
\details{Shared-panel Percentage requires a pair and cannot produce a standalone global fingerprint. Pair comparisons retain fixed engine support and cosine rules. Users establish compatible organism, functional direction and measurement scale for their own reference profiles. These helpers do not perform source-balanced Atlas gene ranking or infer QC pass.}
