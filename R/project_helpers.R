# Internal helpers used by the project vignettes.

cache_dir <- function() {
  root <- if (file.exists("DESCRIPTION")) "." else if (file.exists("../DESCRIPTION")) ".." else stop("Run from the project root or vignettes directory.")
  d <- file.path(root, "vignettes", "data-raw", "cache")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  normalizePath(d, mustWork = TRUE)
}

cached_download <- function(url, filename) {
  dest <- file.path(cache_dir(), filename)
  if (!file.exists(dest)) {
    message("Downloading ", filename, " ...")
    tmp <- paste0(dest, ".part")
    on.exit(unlink(tmp), add = TRUE)
    options(timeout = max(1800, getOption("timeout")))
    status <- utils::download.file(url, tmp, mode = "wb", quiet = FALSE)
    if (!identical(as.integer(status), 0L) || !file.rename(tmp, dest)) stop("Download failed: ", filename)
  }
  dest
}

cached_parsed <- function(filename, compute) {
  path <- file.path(cache_dir(), filename)
  if (file.exists(path)) return(readRDS(path))
  value <- compute()
  tmp <- paste0(path, ".part")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(value, tmp)
  if (!file.rename(tmp, path)) stop("Could not save cache: ", filename)
  value
}

orphadata_file <- function(filename) {
  cached_download(
    paste0("https://www.orphadata.com/data/xml/", filename),
    filename
  )
}

clinvar_file <- function() {
  cached_download(
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
    "variant_summary.txt.gz"
  )
}

node_text <- function(x, xpath) {
  out <- xml2::xml_text(xml2::xml_find_first(x, xpath), trim = TRUE)
  ifelse(is.na(out) | out == "", NA_character_, out)
}

parse_epidemiology <- function(path = orphadata_file("en_product9_prev.xml")) {
  doc <- xml2::read_xml(path)
  disorders <- xml2::xml_find_all(doc, ".//Disorder")
  purrr::map_dfr(disorders, function(d) {
    code <- node_text(d, "./OrphaCode")
    name <- node_text(d, "./Name")
    typology <- node_text(d, "./DisorderType/Name")
    level <- node_text(d, "./DisorderDisorderAssociationType/Name")
    prevs <- xml2::xml_find_all(d, ".//Prevalence")
    if (length(prevs) == 0) {
      return(tibble::tibble(orpha_code = code, disease = name,
                            typology = typology, classification_level = level,
                            prevalence_type = NA_character_, prevalence_class = NA_character_,
                            prevalence_value = NA_real_, geography = NA_character_))
    }
    purrr::map_dfr(prevs, function(p) {
      tibble::tibble(
        orpha_code = code,
        disease = name,
        typology = typology,
        classification_level = level,
        prevalence_type = node_text(p, "./PrevalenceType/Name"),
        prevalence_class = node_text(p, "./PrevalenceClass/Name"),
        prevalence_value = suppressWarnings(as.numeric(node_text(p, "./ValMoy"))),
        geography = node_text(p, "./PrevalenceGeographic/Name")
      )
    })
  })
}

parse_natural_history <- function(path = orphadata_file("en_product9_ages.xml")) {
  doc <- xml2::read_xml(path)
  disorders <- xml2::xml_find_all(doc, ".//Disorder")
  purrr::map_dfr(disorders, function(d) {
    code <- node_text(d, "./OrphaCode")
    name <- node_text(d, "./Name")
    onset <- xml2::xml_text(xml2::xml_find_all(d, ".//AverageAgeOfOnset/Name"), trim = TRUE)
    death <- xml2::xml_text(xml2::xml_find_all(d, ".//AverageAgeOfDeath/Name"), trim = TRUE)
    inherit <- xml2::xml_text(xml2::xml_find_all(d, ".//TypeOfInheritance/Name"), trim = TRUE)
    tibble::tibble(
      orpha_code = code,
      disease = name,
      age_onset = if (length(onset)) paste(unique(onset), collapse = "; ") else NA_character_,
      age_death = if (length(death)) paste(unique(death), collapse = "; ") else NA_character_,
      inheritance = if (length(inherit)) paste(unique(inherit), collapse = "; ") else NA_character_
    )
  })
}

parse_genes <- function(path = orphadata_file("en_product6.xml")) {
  doc <- xml2::read_xml(path)
  disorders <- xml2::xml_find_all(doc, ".//Disorder")
  purrr::map_dfr(disorders, function(d) {
    code <- node_text(d, "./OrphaCode")
    name <- node_text(d, "./Name")
    genes <- xml2::xml_text(xml2::xml_find_all(d, ".//Gene/Symbol"), trim = TRUE)
    tibble::tibble(orpha_code = code, disease = name,
                   n_orphanet_genes = dplyr::n_distinct(genes[genes != ""]))
  })
}

parse_crossrefs <- function(path = orphadata_file("en_product1.xml")) {
  cached_parsed("crossrefs.rds", function() {
    doc <- xml2::read_xml(path)
    refs <- xml2::xml_find_all(doc, ".//Disorder//ExternalReference")
    if (!length(refs)) stop("No disease cross-references found in product 1")
    disorders <- xml2::xml_find_first(refs, "ancestor::Disorder[1]")
    tibble::tibble(
      orpha_code = node_text(disorders, "./OrphaCode"),
      disease = node_text(disorders, "./Name"),
      source = node_text(refs, "./Source"),
      external_id = node_text(refs, "./Reference")
    )
  })
}

prevalence_rank <- function(x) {
  # Lower numeric rank = rarer. Labels follow Orphadata prevalence classes.
  dplyr::case_when(
    stringr::str_detect(x, "<1 / 1 000 000") ~ 1,
    stringr::str_detect(x, "1-9 / 1 000 000") ~ 2,
    stringr::str_detect(x, "1-9 / 100 000") ~ 3,
    stringr::str_detect(x, "1-5 / 10 000") ~ 4,
    stringr::str_detect(x, "6-9 / 10 000") ~ 5,
    stringr::str_detect(x, ">1 / 1000") ~ 6,
    TRUE ~ NA_real_
  )
}

load_clinvar_pathogenic <- function(path = clinvar_file()) {
  cached_parsed("clinvar_pathogenic_v2.rds", function() {
    con <- gzfile(path, "rt")
    header <- tryCatch(strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]], finally = close(con))
    allele <- intersect(c("#AlleleID", "AlleleID"), header)
    if (length(allele) != 1L) stop("ClinVar AlleleID column not found")
    keep <- c(allele, "GeneSymbol", "ClinicalSignificance", "PhenotypeIDS", "Assembly")
    if (!all(keep %in% header)) stop("ClinVar header does not contain required columns")
    x <- data.table::fread(path, select = keep, showProgress = TRUE)
    if (allele != "AlleleID") data.table::setnames(x, allele, "AlleleID")
    x <- x[Assembly == "GRCh38" & trimws(ClinicalSignificance) %in%
             c("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic")]
    x <- x[!is.na(AlleleID) & !is.na(PhenotypeIDS) & grepl("OMIM:[0-9]+", PhenotypeIDS)]
    x
  })
}

clinvar_by_omim <- function(cv) {
  # One ClinVar row can contain several phenotype identifiers. Expand OMIM ids only.
  tibble::as_tibble(cv) |>
    dplyr::mutate(omim_id = stringr::str_extract_all(PhenotypeIDS, "OMIM:[0-9]+")) |>
    tidyr::unnest_longer(omim_id) |>
    dplyr::mutate(omim_id = stringr::str_remove(omim_id, "OMIM:")) |>
    dplyr::filter(!is.na(omim_id)) |>
    dplyr::group_by(omim_id) |>
    dplyr::summarise(
      n_pathogenic_variants = dplyr::n_distinct(AlleleID),
      n_clinvar_genes = dplyr::n_distinct(GeneSymbol[!is.na(GeneSymbol) & GeneSymbol != "-"]),
      n_clinvar_records = dplyr::n(),
      .groups = "drop"
    )
}

build_disease_table <- function() {
  raw <- cached_parsed("epidemiology.rds", parse_epidemiology)
  nh <- cached_parsed("natural_history.rds", parse_natural_history)
  genes <- cached_parsed("genes.rds", parse_genes)
  # Keep the original disease universe; restrict prevalence to comparable point estimates.
  labels <- c("<1 / 1 000 000", "1-9 / 1 000 000", "1-9 / 100 000",
              "1-5 / 10 000", "6-9 / 10 000", ">1 / 1000")
  base <- dplyr::bind_rows(raw[, c("orpha_code", "disease")],
                           nh[, c("orpha_code", "disease")],
                           genes[, c("orpha_code", "disease")]) |>
    dplyr::filter(!is.na(orpha_code)) |>
    dplyr::distinct(orpha_code, .keep_all = TRUE)
  prev <- raw |>
    dplyr::mutate(prev_rank = match(prevalence_class, labels),
                  global = !is.na(geography) & tolower(trimws(geography)) %in% c("worldwide", "world", "global")) |>
    dplyr::filter(prevalence_type == "Point prevalence", !is.na(prev_rank), !is.na(orpha_code)) |>
    dplyr::group_by(orpha_code) |>
    dplyr::filter(!any(global) | global) |>
    dplyr::summarise(n_prevalence_records = dplyr::n(),
                     n_prevalence_classes = dplyr::n_distinct(prev_rank),
                     prev_rank = sort(unique(prev_rank))[ceiling(dplyr::n_distinct(prev_rank)/2)],
                     .groups = "drop") |>
    dplyr::mutate(prevalence_class = labels[prev_rank])
  base |>
    dplyr::left_join(prev, by = "orpha_code") |>
    dplyr::left_join(dplyr::distinct(dplyr::select(nh, -disease), orpha_code, .keep_all = TRUE), by = "orpha_code") |>
    dplyr::left_join(dplyr::distinct(dplyr::select(genes, -disease), orpha_code, .keep_all = TRUE), by = "orpha_code") |>
    dplyr::mutate(n_orphanet_genes = tidyr::replace_na(n_orphanet_genes, 0L),
                  n_prevalence_records = tidyr::replace_na(n_prevalence_records, 0L),
                  n_prevalence_classes = tidyr::replace_na(n_prevalence_classes, 0L))
}

# Link at allele level before aggregation, so multiple OMIM identifiers cannot
# count the same allele twice for a disease. Unmapped diseases remain NA.
link_clinvar <- function(disease, xref, cv) {
  map <- xref |>
    dplyr::filter(toupper(trimws(source)) == "OMIM", !is.na(external_id)) |>
    dplyr::transmute(orpha_code, omim_id = sub("^OMIM:", "", trimws(external_id), ignore.case = TRUE)) |>
    dplyr::filter(grepl("^[0-9]+$", omim_id), orpha_code %in% disease$orpha_code) |>
    dplyr::distinct()
  if (!nrow(map)) stop("No valid OMIM cross-references; inspect the source labels.")
  counts <- dplyr::count(map, orpha_code, name = "n_omim_ids")
  pairs <- tibble::as_tibble(cv) |>
    dplyr::select(AlleleID, PhenotypeIDS) |>
    dplyr::distinct() |>
    dplyr::mutate(omim_id = stringr::str_extract_all(PhenotypeIDS, "OMIM:[0-9]+")) |>
    tidyr::unnest_longer(omim_id) |>
    dplyr::transmute(AlleleID, omim_id = sub("^OMIM:", "", omim_id)) |>
    dplyr::filter(!is.na(omim_id)) |>
    dplyr::distinct()
  hits <- dplyr::inner_join(map, pairs, by = "omim_id", relationship = "many-to-many") |>
    dplyr::distinct(orpha_code, AlleleID) |>
    dplyr::count(orpha_code, name = "n_pathogenic_variants")
  disease |>
    dplyr::left_join(counts, by = "orpha_code") |>
    dplyr::left_join(hits, by = "orpha_code") |>
    dplyr::mutate(n_omim_ids = tidyr::replace_na(n_omim_ids, 0L),
                  n_pathogenic_variants = dplyr::if_else(n_omim_ids > 0L,
                    tidyr::replace_na(n_pathogenic_variants, 0L), NA_integer_))
}
