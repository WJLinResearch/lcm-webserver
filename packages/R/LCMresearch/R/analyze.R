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
