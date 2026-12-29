#!/usr/bin/env Rscript
# Render the seven manuscript figure reports or the two plasma niche figures.

args <- commandArgs(trailingOnly = TRUE)
mode <- if ("--mode" %in% args) {
  args[which(args == "--mode")[1] + 1]
} else {
  "figures"
}

repo <- Sys.getenv("IMMUNE_HEALTHY_BODY_MAP_ROOT", unset = "")
if (!nzchar(repo)) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  repo <- normalizePath(file.path(dirname(normalizePath(script)), "..", ".."))
}
Sys.setenv(IMMUNE_HEALTHY_BODY_MAP_ROOT = repo)
Sys.setenv(
  IMMUNE_HEALTHY_BODY_MAP_DATA = Sys.getenv(
    "IMMUNE_HEALTHY_BODY_MAP_DATA",
    unset = file.path(repo, "vignettes", "data")
  )
)

reports_dir <- file.path(repo, "vignettes", "reports")
reports <- c(
  "Fig1_umap.qmd",
  "Fig2.qmd",
  "Fig4.qmd",
  "Fig5.qmd",
  "Fig2_supplementary.qmd",
  "Fig4_supplementary.qmd",
  "Fig5_supplementary.qmd"
)

if (identical(mode, "plasma-niche")) {
  reports <- c("plasma_niche_lung_age.qmd", "plasma_niche_intestine_sex.qmd")
} else if (identical(mode, "reduced")) {
  message("The revised reports use the analysis inputs listed in vignettes/README.md.")
} else if (!identical(mode, "figures")) {
  stop("Choose --mode figures, reduced or plasma-niche. See vignettes/README.md.", call. = FALSE)
}
message("Mode: ", mode)
message("Repo: ", repo)
message("Data: ", Sys.getenv("IMMUNE_HEALTHY_BODY_MAP_DATA"))

if (!requireNamespace("quarto", quietly = TRUE)) {
  stop(
    "Install the quarto R package and Quarto CLI to render reports.",
    call. = FALSE
  )
}

results <- lapply(reports, function(f) {
  path <- file.path(reports_dir, f)
  message("\n=== Rendering ", f, " ===")
  ok <- FALSE
  err <- NULL
  tryCatch({
    quarto::quarto_render(path, as_job = FALSE)
    ok <- TRUE
  }, error = function(e) {
    err <<- conditionMessage(e)
    message("FAILED: ", err)
  })
  data.frame(report = f, ok = ok, error = if (is.null(err)) "" else err)
})

tab <- do.call(rbind, results)
print(tab)
out <- file.path(repo, "vignettes", "manifests", "render_results.csv")
utils::write.csv(tab, out, row.names = FALSE)
message("Wrote ", out)

quit(save = "no", status = if (all(tab$ok)) 0L else 1L)
