if (!requireNamespace("digest", quietly = TRUE)) stop("Install the digest package first.")
if (!requireNamespace("here", quietly = TRUE)) stop("Install the here package first.")

local({
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  script <- if (length(source_files)) tail(source_files, 1)[[1]] else if (length(file_arg)) sub("^--file=", "", file_arg[1]) else stop("Cannot locate this script.")
  if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
  old_dir <- setwd(dirname(dirname(normalizePath(script, mustWork = TRUE))))
  on.exit(setwd(old_dir))
  here::i_am("scripts/1.pseudonymize_emails.R", uuid = "e8783e06-9cd0-46fa-aeaf-5f406f314167")
})

input_dir <- here::here("data", "raw-unhashed")
output_dir <- here::here("data", "hashed")
key_dir <- here::here(".private")
key_file <- file.path(key_dir, "email-pseudonym.key")
missing_values <- c("", "na", "n/a", "null", "nan", "none", "#n/a", "-", "(blank)")

if (file.exists(output_dir)) stop("Output already exists; choose a fresh output directory.")
previous_umask <- Sys.umask("0077")
on.exit(Sys.umask(previous_umask), add = TRUE)
if (!dir.exists(key_dir) && !dir.create(key_dir, mode = "0700")) stop("Cannot create private key directory.")
Sys.chmod(key_dir, "0700")
if (!file.exists(key_file)) {
  random <- file("/dev/urandom", "rb")
  key_bytes <- readBin(random, "raw", n = 32)
  close(random)
  if (length(key_bytes) != 32) stop("Could not obtain a complete random key.")
  writeLines(paste(sprintf("%02x", as.integer(key_bytes)), collapse = ""), key_file)
  Sys.chmod(key_file, "0600")
}
key <- readLines(key_file, warn = FALSE)
if (length(key) != 1L || !grepl("^[0-9a-f]{64}$", key)) stop("Invalid private key.")

pseudonymize <- function(values, context) {
  if (!is.character(values)) stop("Expected character email field: ", context)
  vapply(values, function(value) {
    if (is.na(value) || tolower(trimws(value)) %in% missing_values) return(value)
    normalized <- tolower(trimws(value))
    legacy <- if (grepl("^[0-9a-f]{32}$", normalized)) {
      normalized
    } else if (grepl("^[^[:space:]@]+@[^[:space:]@]+\\.[[:alpha:]]{2,}$", normalized)) {
      digest::digest(normalized, algo = "md5", serialize = FALSE)
    } else {
      stop("Unexpected email-field value in ", context, "; no value was printed.")
    }
    digest::hmac(key, legacy, algo = "sha256", serialize = FALSE)
  }, character(1), USE.NAMES = FALSE)
}

transform_table <- function(x, context) {
  columns <- grep("email", names(x), ignore.case = TRUE, value = TRUE)
  for (column in columns) x[[column]] <- pseudonymize(x[[column]], paste(context, column, sep = ":"))
  for (column in setdiff(names(x), columns)) {
    if (!is.character(x[[column]])) next
    values <- x[[column]]
    pattern <- "[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\\.[A-Za-z]{2,}"
    indexes <- which(!is.na(values) & grepl(pattern, values, perl = TRUE))
    for (i in indexes) {
      value <- values[[i]]
      matches <- gregexpr(pattern, value, perl = TRUE)
      found <- regmatches(value, matches)
      found <- lapply(found, function(v) pseudonymize(v, paste(context, column, sep = ":")))
      regmatches(value, matches) <- found
      values[[i]] <- value
    }
    if (length(indexes)) x[[column]] <- values
  }
  x
}

inputs <- list.files(input_dir, pattern = "\\.RData$", full.names = TRUE)
csv_inputs <- list.files(file.path(input_dir, "raw"), pattern = "\\.csv$", full.names = TRUE)
if (length(inputs) != 3L || length(csv_inputs) != 7L) stop("Unexpected dataset inventory; inspect before running.")
if (!dir.create(output_dir) || !dir.create(file.path(output_dir, "raw"))) stop("Cannot create output directories.")

for (input in inputs) {
  env <- new.env(parent = emptyenv())
  object_names <- load(input, envir = env)
  for (name in object_names) {
    x <- get(name, envir = env)
    if (is.data.frame(x)) assign(name, transform_table(x, paste(basename(input), name, sep = ":")), envir = env)
  }
  save(list = object_names, envir = env, file = file.path(output_dir, basename(input)))
}
for (input in csv_inputs) {
  x <- read.csv(input, colClasses = "character", na.strings = NULL, check.names = FALSE,
                fileEncoding = "UTF-8-BOM")
  x <- transform_table(x, basename(input))
  write.csv(x, file.path(output_dir, "raw", basename(input)), row.names = FALSE, na = "")
}
cat("Created email-pseudonymized working copies. Other disclosure risks remain.\n")
