\name{lcm_fingerprint_summary}
\alias{lcm_fingerprint_summary}
\alias{lcm_candidate_summary}
\title{Summarize saved independent fingerprint rankings}
\description{Generate descriptive fingerprint and Top-K recurrence summaries from existing results without a new analysis or Atlas access.}
\usage{
lcm_fingerprint_summary(results,
  python = Sys.getenv("LCM_PYTHON", "python3"))
lcm_candidate_summary(results, k = 10L, unit = c("gene", "profile"),
  python = Sys.getenv("LCM_PYTHON", "python3"))
}
\arguments{
\item{results}{Saved result list, or path to a JSON result file, in one organism, direction and reference-tier context.}
\item{k}{Top-K cutoff: 1, 3, 5 or 10.}
\item{unit}{Summarize source-balanced genes or individual profiles.}
\item{python}{Python executable with the matching LCM engine installed.}
}
\value{A list of fingerprint results or candidate recurrence statistics with explicit analyzed and scored denominators.}
\details{H counts Top-K appearances; M counts configurations with a rank for the candidate; N counts analyzed configurations with a scoreable result. H/N is overall recurrence, M/N is scoreable coverage and H/M is conditional recurrence. These are descriptive summaries of correlated fingerprints, not probabilities or independent tests. Unscorable results retain their reasons.}
