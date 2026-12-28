#' Analyze a lipidomics CSV using the shared frozen LCM engine
#' @export
lcm_analyze <- function(input, atlas, options=list(), python=Sys.getenv("LCM_PYTHON", "python3")) {
  stopifnot(file.exists(input),file.exists(atlas))
  opts <- tempfile(fileext=".json"); result <- tempfile(fileext=".json")
  on.exit(unlink(c(opts,result)),add=TRUE)
  jsonlite::write_json(options,opts,auto_unbox=TRUE,null="null",digits=NA)
  status <- system2(python,c("-m","lcm_v1","--atlas",shQuote(normalizePath(atlas)),"--input",shQuote(normalizePath(input)),"--options",shQuote(opts),"--output",shQuote(result)),stdout=FALSE,stderr=FALSE)
  if(status != 0 || !file.exists(result)) stop("LCM analysis failed; inspect input and configured engine")
  jsonlite::fromJSON(result,simplifyVector=FALSE)
}

#' Analyze through an explicitly authorized LCM API without a local catalog
#' @export
lcm_analyze_api <- function(input, url, options=list(), token=Sys.getenv("LCM_API_TOKEN", "")) {
  if (!grepl("^https://|^http://(127[.]0[.]0[.]1|localhost):",url)) stop("Use HTTPS or localhost")
  h <- curl::new_handle()
  headers <- c("Content-Type"="application/json")
  if(nzchar(token)) headers <- c(headers,"Authorization"=paste("Bearer",token))
  curl::handle_setheaders(h,.list=as.list(headers))
  body <- jsonlite::toJSON(list(csv=paste(readLines(input,warn=FALSE),collapse="\n"),options=options),auto_unbox=TRUE,null="null",digits=NA)
  curl::handle_setopt(h,post=TRUE,postfields=body,timeout=180)
  r <- curl::curl_fetch_memory(paste0(sub("/$","",url),"/api/analyze"),handle=h)
  if(r$status_code!=200) stop(paste("LCM API request failed with status",r$status_code))
  jsonlite::fromJSON(rawToChar(r$content),simplifyVector=FALSE)
}

#' Prepare lipid input without catalog QC or ranking
#' @export
lcm_prepare_input <- function(input, options=list(), python=Sys.getenv("LCM_PYTHON", "python3")) {
  stopifnot(file.exists(input))
  opts <- tempfile(fileext=".json"); result <- tempfile(fileext=".json")
  on.exit(unlink(c(opts,result)),add=TRUE)
  jsonlite::write_json(options,opts,auto_unbox=TRUE,null="null",digits=NA)
  status <- system2(python,c("-m","lcm_v1","--prepare-only","--input",shQuote(normalizePath(input)),"--options",shQuote(opts),"--output",shQuote(result)),stdout=FALSE,stderr=FALSE)
  if(status != 0 || !file.exists(result)) stop("LCM input preparation failed")
  jsonlite::fromJSON(result,simplifyVector=FALSE)
}

#' Summarize existing LCM results without running a new analysis
#' @export
lcm_fingerprint_summary <- function(results, python=Sys.getenv("LCM_PYTHON", "python3")) {
  .lcm_summary(results, "fingerprints", "gene", 10L, python)
}

#' Count Top-K appearances in one organism/direction/reference context
#' @export
lcm_candidate_summary <- function(results, k=10L, unit=c("gene", "profile"), python=Sys.getenv("LCM_PYTHON", "python3")) {
  unit <- match.arg(unit)
  if(!k %in% c(1L,3L,5L,10L)) stop("k must be 1, 3, 5 or 10")
  .lcm_summary(results, "candidates", unit, k, python)
}

.lcm_summary <- function(results, mode, unit, k, python) {
  input <- tempfile(fileext=".json"); output <- tempfile(fileext=".json")
  on.exit(unlink(c(input,output)),add=TRUE)
  if(is.character(results) && length(results)==1L && file.exists(results)) {
    file.copy(results,input,overwrite=TRUE)
  } else jsonlite::write_json(results,input,auto_unbox=TRUE,null="null",digits=NA)
  args <- c("-m","lcm_v1.summaries","--input",shQuote(input),"--output",shQuote(output),
            "--mode",mode,"--unit",unit,"--top-k",as.character(k))
  status <- system2(python,args,stdout=FALSE,stderr=FALSE)
  if(status!=0 || !file.exists(output)) stop("LCM summary failed; provide existing results from one biological/reference context")
  jsonlite::fromJSON(output,simplifyVector=FALSE)
}

#' Calculate a fingerprint from user-owned data locally, without Atlas or QC
#' @export
lcm_fingerprint_local <- function(input, configuration="S1|abundance", options=list(), python=Sys.getenv("LCM_PYTHON", "python3")) {
  .lcm_local(input, NULL, configuration, options, list(), python)
}

#' Compare two user-owned profiles locally with the existing signed cosine rules
#' @export
lcm_compare_local <- function(input, reference, configuration="S1|abundance", options=list(), reference_options=options, python=Sys.getenv("LCM_PYTHON", "python3")) {
  .lcm_local(input, reference, configuration, options, reference_options, python)
}

.lcm_local <- function(input, reference, configuration, options, reference_options, python) {
  stopifnot(file.exists(input), is.null(reference) || file.exists(reference))
  request <- tempfile(fileext=".json"); result <- tempfile(fileext=".json")
  on.exit(unlink(c(request,result)),add=TRUE)
  payload <- list(operation=if(is.null(reference)) "fingerprint" else "compare",
                  query=paste(readLines(input,warn=FALSE),collapse="\n"),
                  configuration=configuration,options=options)
  if(!is.null(reference)) {
    payload$reference <- paste(readLines(reference,warn=FALSE),collapse="\n")
    payload$reference_options <- reference_options
  }
  jsonlite::write_json(payload,request,auto_unbox=TRUE,null="null",digits=NA)
  status <- system2(python,c("-m","lcm_v1.local_cli","--input",shQuote(request),"--output",shQuote(result)),stdout=FALSE,stderr=FALSE)
  if(status!=0 || !file.exists(result)) stop("Local LCM operation failed; inspect input and fingerprint eligibility")
  jsonlite::fromJSON(result,simplifyVector=FALSE)
}
