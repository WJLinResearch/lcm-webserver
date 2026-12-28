\name{lcm_analyze}
\alias{lcm_analyze}
\alias{lcm_analyze_api}
\alias{lcm_prepare_input}
\title{Prepare lipid measurements or retrieve Atlas-associated genes}
\description{Use the frozen Python engine locally or submit a signature to the protected LCM API. Public packages do not contain the numeric Atlas catalog.}
\usage{
lcm_analyze(input, atlas, options = list(),
  python = Sys.getenv("LCM_PYTHON", "python3"))
lcm_analyze_api(input, url, options = list(),
  token = Sys.getenv("LCM_API_TOKEN", ""))
lcm_prepare_input(input, options = list(),
  python = Sys.getenv("LCM_PYTHON", "python3"))
}
\arguments{
\item{input}{Path to a CSV or TSV file containing supported lipid measurements.}
\item{atlas}{Path to the exact version-pinned, independently authorized numeric catalog. Not distributed with the package.}
\item{options}{Named list of existing engine settings, including input mode, species, direction, configuration, reference mode, study exclusion and supported experimental-design metadata. Arbitrary QC thresholds are not supported.}
\item{python}{Python executable with the matching LCM engine installed.}
\item{url}{HTTPS API origin, or an explicit localhost development endpoint.}
\item{token}{Optional API authorization token. Do not disclose private job tokens.}
}
\value{A list containing input mapping and prepared measurements, or rankings, pairwise scores, QC diagnostics and version metadata.}
\details{Preparation performs no Atlas access, biological QC or ranking. Local Atlas retrieval requires the exact catalog authorized separately. API calls use the same protected resources and request limits as the website, make one request without automatic resubmission, and surface HTTP failures. Summary log2 fold changes cannot establish sample-level biological QC.}
\examples{
\dontrun{
prepared <- lcm_prepare_input("query.csv")
r <- lcm_analyze_api("query.csv", "https://your-authorized-lcm-host",
  options = list(input_mode = "log2FC", species = "9606",
    direction = "LOF", reference_mode = "formal",
    configuration = "S1|abundance"))
}
}
