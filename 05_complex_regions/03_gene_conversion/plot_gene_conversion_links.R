#!/usr/bin/env Rscript
# Plot reference-genome donor/acceptor links. Input: 0-based, half-open.
# Source this file to reuse/test helpers without running the command-line driver.

fail <- function(...) stop(..., call. = FALSE)

usage <- function() cat(paste0(
  "Plot gene-conversion donor/acceptor links using karyoploteR.\n\n",
  "Rscript plot_gene_conversion_links.R --pipeline-dir DIR [options]\n",
  "Rscript plot_gene_conversion_links.R --events FILE --regions-bed FILE [options]\n",
  "Rscript plot_gene_conversion_links.R --events FILE --chrom-sizes FILE [options]\n\n",
  "--pipeline-dir DIR     Completed pipeline directory\n",
  "--events FILE          Default: DIR/high_confidence_events.tsv\n",
  "--output-dir DIR       Default: DIR/karyotype_links (or beside events)\n",
  "--regions-bed FILE     BED3/BED4 plotting intervals; NO .fai or reference manifest needed\n",
  "                      Each interval becomes a separate bar with region-relative coordinates\n",
  "--chrom-sizes FILE     Two-column chrom/length TSV or whole-genome .fai; one reference only\n",
  "--sizes-manifest FILE  TSV: reference_sample, chrom_sizes (paths relative to this TSV)\n",
  "                      Otherwise use genome_fasta.fai from reference_manifest.tsv\n",
  "--selection MODE      high_confidence_p05 [default], high_confidence_fdr05, all\n",
  "--reference ID        Filter reference_sample (exact name)\n",
  "--haplotype ID        Filter haplotype (exact name)\n",
  "--sample ID           Filter sample (exact name)\n",
  "--per-sample          Separate plots per sample, in addition to haplotype/reference\n",
  "--color-by FIELD      donor_group [default; alias donor], sample, or haplotype\n",
  "--donor-merge-gap BP  Merge donor intervals overlapping or separated by <=BP [0]\n",
  "                      Within each reference/chromosome, ignoring strand; coloring only\n",
  "--chromosomes VALUE   involved [default], all, or comma-separated exact contig names\n",
  "--layout VALUE        stacked [default] or linear\n",
  "--link-style VALUE    both [default], line [midpoint links], ribbon [interval links]\n",
  "                      both adds .region_links.pdf/.png alongside the original point-link plot\n",
  "--format VALUE        both [PDF + PNG, default], pdf, png\n",
  "--width NUMBER        Figure width in inches [12]\n",
  "--height NUMBER       Figure height in inches [9]\n",
  "--dpi NUMBER          PNG resolution [200]\n",
  "--alpha NUMBER        Link, midpoint and interval-track opacity, >0 and <=1 [0.45]\n",
  "--check-only          Validate inputs, selection and genome coordinates; no plots/packages needed\n",
  "-h, --help            Show help\n\n",
  "Distinct references are NEVER overlaid. BED and event coordinates must be in\n",
  "the same reference assembly. Chromosome names are matched verbatim.\n"
))

parse_args <- function(args) {
  opts <- list(pipeline_dir = NULL, events = NULL, output_dir = NULL, chrom_sizes = NULL,
               regions_bed = NULL, sizes_manifest = NULL, selection = "high_confidence_p05", reference = NULL,
               haplotype = NULL, sample = NULL, per_sample = FALSE, color_by = "donor_group", donor_merge_gap = 0,
               chromosomes = "involved", layout = "stacked", link_style = "both",
               format = "both", width = 12, height = 9, dpi = 200, alpha = 0.45,
               check_only = FALSE, help = FALSE)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg == "--region-bed") arg <- "--regions-bed"
    if (arg %in% c("-h", "--help")) { opts$help <- TRUE; return(opts) }
    key <- gsub("-", "_", sub("^--", "", arg), fixed = TRUE)
    if (!startsWith(arg, "--") || !key %in% names(opts)) fail("Unknown option: ", arg)
    if (key %in% c("per_sample", "check_only")) {
      opts[[key]] <- TRUE
      i <- i + 1L
    } else {
      if (i == length(args) || startsWith(args[i + 1L], "--")) fail("Missing value for ", arg)
      opts[[key]] <- args[i + 1L]
      i <- i + 2L
    }
  }
  if (opts$color_by == "donor") opts$color_by <- "donor_group"
  choices <- list(selection = c("high_confidence_p05", "high_confidence_fdr05", "all"),
                  color_by = c("donor_group", "sample", "haplotype"), layout = c("stacked", "linear"),
                  link_style = c("both", "line", "ribbon"), format = c("both", "pdf", "png"))
  for (key in names(choices)) if (!opts[[key]] %in% choices[[key]]) fail("Invalid --", key)
  for (key in c("width", "height", "dpi", "alpha")) {
    opts[[key]] <- suppressWarnings(as.numeric(opts[[key]]))
    if (length(opts[[key]]) != 1L || !is.finite(opts[[key]]) || opts[[key]] <= 0) fail("Invalid --", key)
  }
  if (opts$alpha > 1) fail("--alpha must not exceed 1")
  opts$donor_merge_gap <- integer_values(opts$donor_merge_gap, 0, "--donor-merge-gap")
  if (sum(!vapply(opts[c("regions_bed", "chrom_sizes", "sizes_manifest")], is.null, logical(1))) > 1L) {
    fail("Choose only one of --regions-bed, --chrom-sizes, --sizes-manifest")
  }
  if (is.null(opts$events)) {
    if (is.null(opts$pipeline_dir)) fail("Supply --pipeline-dir or --events")
    opts$events <- file.path(opts$pipeline_dir, "high_confidence_events.tsv")
  }
  root <- if (is.null(opts$pipeline_dir)) dirname(opts$events) else opts$pipeline_dir
  if (is.null(opts$output_dir)) opts$output_dir <- file.path(root, "karyotype_links")
  opts
}

read_tsv <- function(path, required) {
  if (!file.exists(path)) fail("Missing file: ", path)
  tab <- read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "",
                    colClasses = "character", check.names = FALSE, stringsAsFactors = FALSE,
                    fileEncoding = "UTF-8", na.strings = "", fill = FALSE)
  if (anyDuplicated(names(tab))) fail("Duplicate column names: ", path)
  missing <- setdiff(required, names(tab))
  if (length(missing)) fail(path, ": missing columns: ", paste(missing, collapse = ", "))
  for (key in required) if (anyNA(tab[[key]]) || any(!nzchar(tab[[key]]))) fail(path, ": blank ", key)
  tab
}

integer_values <- function(values, minimum, label) {
  result <- suppressWarnings(as.numeric(values))
  if (any(!is.finite(result) | result < minimum | result > .Machine$integer.max | result != floor(result))) {
    fail(label, ": expected whole numbers in [", minimum, ", ", .Machine$integer.max, "]")
  }
  result
}

load_events <- function(opts) {
  required <- c("event_id", "haplotype", "reference_sample", "sample",
                "donor_chrom", "donor_start", "donor_end", "acceptor_chrom", "acceptor_start", "acceptor_end")
  if (opts$selection != "all") required <- c(required, opts$selection)
  tab <- read_tsv(opts$events, required)
  if (opts$selection != "all") {
    flag <- tolower(tab[[opts$selection]])
    if (any(!flag %in% c("0", "1", "true", "false"))) fail("Invalid selection flag: ", opts$selection)
    tab <- tab[flag %in% c("1", "true"), , drop = FALSE]
  }
  for (key in c("reference", "haplotype", "sample")) {
    field <- if (key == "reference") "reference_sample" else key
    if (!is.null(opts[[key]])) tab <- tab[tab[[field]] == opts[[key]], , drop = FALSE]
  }
  if (anyDuplicated(tab[c("reference_sample", "haplotype", "sample", "event_id")])) fail("Duplicate selected event IDs within a sample/haplotype/reference")
  for (role in c("donor", "acceptor")) {
    for (edge in c("start", "end")) {
      key <- paste(role, edge, sep = "_")
      tab[[key]] <- integer_values(tab[[key]], 0, key)
    }
    if (any(tab[[paste0(role, "end")]] <= tab[[paste0(role, "start")]])) fail("Empty/reversed ", role, " interval")
    key <- paste0(role, "_strand")
    if (!key %in% names(tab)) tab[[key]] <- rep("*", nrow(tab))
    if (anyNA(tab[[key]]) || any(!tab[[key]] %in% c("+", "-", "*"))) fail("Invalid ", key)
  }
  tab$link_strand <- relative_link_strand(tab$donor_strand, tab$acceptor_strand)
  tab
}

relative_link_strand <- function(donor, acceptor) {
  # Inputs have already been validated as +, - or *. Unknown is not same-strand.
  result <- rep("*", length(donor))
  known <- donor %in% c("+", "-") & acceptor %in% c("+", "-")
  result[known] <- ifelse(donor[known] == acceptor[known], "+", "-")
  result
}

merge_donors <- function(events, gap = 0) {
  gap <- integer_values(gap, 0, "donor merge gap")
  if (length(gap) != 1L) fail("donor merge gap must be one integer")
  groups <- data.frame(donor_group = character(), reference_sample = character(),
                       donor_chrom = character(), donor_start = numeric(), donor_end = numeric(),
                       event_count = integer(), sample_count = integer(), haplotype_count = integer(),
                       stringsAsFactors = FALSE)
  events$donor_group <- rep("", nrow(events))
  events$donor_group_start <- numeric(nrow(events))
  events$donor_group_end <- numeric(nrow(events))
  if (!nrow(events)) return(list(events = events, groups = groups))
  # Sort genomic, not BED-relative, coordinates. Keep the running maximum end
  # so nested intervals cannot break transitive overlap chains.
  ordering <- order(events$reference_sample, events$donor_chrom, events$donor_start,
                    events$donor_end, method = "radix")
  memberships <- integer(nrow(events))
  group_index <- 0L
  for (i in ordering) {
    new_group <- group_index == 0L || events$reference_sample[i] != current_reference ||
      events$donor_chrom[i] != current_chrom || events$donor_start[i] > current_end + gap
    if (new_group) {
      group_index <- group_index + 1L
      current_reference <- events$reference_sample[i]
      current_chrom <- events$donor_chrom[i]
      current_end <- events$donor_end[i]
    } else current_end <- max(current_end, events$donor_end[i])
    memberships[i] <- group_index
  }
  # Rows and original event intervals remain unchanged; only annotate membership.
  rows <- split(seq_len(nrow(events)), memberships)
  groups <- do.call(rbind, lapply(seq_len(group_index), function(j) {
    idx <- rows[[as.character(j)]]
    data.frame(donor_group = sprintf("D%06d", j), reference_sample = events$reference_sample[idx[1]],
                donor_chrom = events$donor_chrom[idx[1]], donor_start = min(events$donor_start[idx]),
                donor_end = max(events$donor_end[idx]), event_count = length(idx),
                sample_count = length(unique(events$sample[idx])),
                haplotype_count = length(unique(events$haplotype[idx])), stringsAsFactors = FALSE)
  }))
  events$donor_group <- groups$donor_group[memberships]
  events$donor_group_start <- groups$donor_start[memberships]
  events$donor_group_end <- groups$donor_end[memberships]
  list(events = events, groups = groups)
}

resolve_path <- function(path, base) {
  path <- path.expand(path)
  if (grepl("^(/|[A-Za-z]:[/\\\\])", path)) path else file.path(base, path)
}

size_paths <- function(opts, references) {
  if (!length(references)) return(setNames(character(), character()))
  if (!is.null(opts$chrom_sizes)) {
    if (length(references) != 1L) fail("--chrom-sizes is allowed for ONE reference only; use --reference or --sizes-manifest")
    return(setNames(opts$chrom_sizes, references))
  }
  if (!is.null(opts$sizes_manifest)) {
    tab <- read_tsv(opts$sizes_manifest, c("reference_sample", "chrom_sizes"))
    if (anyDuplicated(tab$reference_sample)) fail("Duplicate references in sizes manifest")
    paths <- vapply(tab$chrom_sizes, resolve_path, character(1), base = dirname(opts$sizes_manifest))
  } else {
    root <- if (is.null(opts$pipeline_dir)) dirname(opts$events) else opts$pipeline_dir
    tab <- read_tsv(file.path(root, "reference_manifest.tsv"), c("reference_sample", "genome_fasta"))
    tab <- unique(tab[c("reference_sample", "genome_fasta")])
    if (anyDuplicated(tab$reference_sample)) fail("Conflicting genome FASTA paths in reference manifest")
    paths <- paste0(vapply(tab$genome_fasta, resolve_path, character(1), base = root), ".fai")
  }
  missing <- setdiff(references, tab$reference_sample)
  if (length(missing)) fail("No genome lengths for reference(s): ", paste(missing, collapse = ", "))
  setNames(paths, tab$reference_sample)[references]
}

read_sizes <- function(path) {
  if (!file.exists(path)) fail("Missing whole-genome lengths: ", path,
                              ". Supply --chrom-sizes/--sizes-manifest or create the reference FASTA .fai with samtools faidx.")
  tab <- read.delim(path, header = FALSE, sep = "\t", quote = "", comment.char = "",
                    colClasses = "character", stringsAsFactors = FALSE, fill = TRUE)
  if (ncol(tab) < 2L || !nrow(tab)) fail("Expected chromosome and length columns: ", path)
  if (tolower(tab[1, 1]) %in% c("chrom", "chromosome", "contig", "seqname") &&
      tolower(tab[1, 2]) %in% c("length", "size", "end")) tab <- tab[-1, , drop = FALSE]
  sizes <- data.frame(chrom = tab[[1]], length = integer_values(tab[[2]], 1, path), stringsAsFactors = FALSE)
  if (!nrow(sizes) || anyNA(sizes$chrom) || any(!nzchar(sizes$chrom)) || anyDuplicated(sizes$chrom)) fail("Empty or duplicate chromosome names: ", path)
  sizes
}

read_regions <- function(path) {
  if (!file.exists(path)) fail("Missing region BED: ", path)
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines)) & !grepl("^\\s*(#|track(\\s|$)|browser(\\s|$))", lines, perl = TRUE)]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if (length(fields) && length(fields[[1]]) >= 3L &&
      tolower(fields[[1]][1]) %in% c("chrom", "chromosome", "contig") &&
      identical(tolower(fields[[1]][2:3]), c("start", "end"))) fields <- fields[-1]
  if (!length(fields) || any(lengths(fields) < 3L)) fail("Region BED must contain tab-separated chrom/start/end intervals")
  regions <- data.frame(
    chrom = vapply(fields, `[`, character(1), 1L),
    start = integer_values(vapply(fields, `[`, character(1), 2L), 0, "BED start"),
    end = integer_values(vapply(fields, `[`, character(1), 3L), 1, "BED end"),
    name = vapply(fields, function(x) if (length(x) >= 4L) x[4] else "", character(1)),
    stringsAsFactors = FALSE)
  if (any(!nzchar(regions$chrom)) || any(regions$end <= regions$start)) fail("Empty/reversed region BED interval")
  # Overlapping bars make assignment of an endpoint ambiguous. Adjacent bars
  # are allowed, but an endpoint crossing their boundary is not split/clipped.
  for (chrom in unique(regions$chrom)) {
    idx <- which(regions$chrom == chrom)
    idx <- idx[order(regions$start[idx], regions$end[idx])]
    if (length(idx) > 1L && any(regions$start[idx[-1]] < cummax(regions$end[idx])[-length(idx)])) {
      fail("Overlapping/duplicate BED intervals on ", chrom, "; supply non-overlapping plotting regions")
    }
  }
  regions$plot_id <- sprintf("R%03d", seq_len(nrow(regions)))
  regions$label <- paste0(regions$plot_id, " ", regions$chrom, ":", regions$start, "-", regions$end)
  regions
}

prepare_region_plan <- function(events, regions, chromosomes) {
  shown <- if (chromosomes == "all") rep(TRUE, nrow(regions)) else if (chromosomes == "involved") {
    regions$chrom %in% unique(c(events$donor_chrom, events$acceptor_chrom))
  } else {
    chrs <- unique(trimws(strsplit(chromosomes, ",", fixed = TRUE)[[1]]))
    if (!length(chrs) || any(!nzchar(chrs)) || any(!chrs %in% regions$chrom)) fail("Unknown/empty --chromosomes selection in BED")
    regions$chrom %in% chrs
  }
  # A completely disjoint event set is still a valid empty regional plot;
  # keep the BED bars and report every omitted endpoint in the exclusion table.
  if (!any(shown) && chromosomes == "involved") shown <- rep(TRUE, nrow(regions))
  if (!any(shown)) fail("No BED regions remain after chromosome selection")
  regions <- regions[shown, , drop = FALSE]
  reasons <- rep("", nrow(events))
  for (role in c("donor", "acceptor")) {
    indices <- vapply(seq_len(nrow(events)), function(i) {
      hit <- which(regions$chrom == events[[paste0(role, "_chrom")]][i] &
                     regions$start <= events[[paste0(role, "_start")]][i] &
                     regions$end >= events[[paste0(role, "_end")]][i])
      if (length(hit)) hit[1] else NA_integer_
    }, integer(1))
    absent <- is.na(indices)
    reasons[absent] <- paste0(reasons[absent], ifelse(nzchar(reasons[absent]), ";", ""),
                              role, "_not_fully_in_displayed_BED_region")
    events[[paste0(role, "_plot_region")]] <- regions$plot_id[indices]
    events[[paste0(role, "_plot_start")]] <- events[[paste0(role, "_start")]] - regions$start[indices]
    events[[paste0(role, "_plot_end")]] <- events[[paste0(role, "_end")]] - regions$start[indices]
  }
  keep <- !nzchar(reasons)
  excluded <- events[!keep, , drop = FALSE]
  excluded$exclusion_reason <- reasons[!keep]
  list(events = events[keep, , drop = FALSE], excluded = excluded, mode = "regions", regions = regions,
       sizes = data.frame(chrom = regions$plot_id, length = regions$end - regions$start, stringsAsFactors = FALSE))
}

prepare_plan <- function(events, sizes, chromosomes) {
  for (role in c("donor", "acceptor")) {
    index <- match(events[[paste0(role, "_chrom")]], sizes$chrom)
    if (anyNA(index)) fail("Contig absent from reference lengths: ",
                          paste(unique(events[[paste0(role, "_chrom")]][is.na(index)]), collapse = ", "))
    if (any(events[[paste0(role, "_end")]] > sizes$length[index])) fail(role, " interval exceeds reference chromosome length")
  }
  involved <- unique(c(events$donor_chrom, events$acceptor_chrom))
  chrs <- if (chromosomes == "all") sizes$chrom else if (chromosomes == "involved") {
    sizes$chrom[sizes$chrom %in% involved]
  } else unique(trimws(strsplit(chromosomes, ",", fixed = TRUE)[[1]]))
  if (!length(chrs) || any(!nzchar(chrs)) || any(!chrs %in% sizes$chrom)) fail("Unknown/empty --chromosomes selection")
  keep <- events$donor_chrom %in% chrs & events$acceptor_chrom %in% chrs
  excluded <- events[!keep, , drop = FALSE]
  excluded$exclusion_reason <- rep("endpoint_outside_selected_chromosomes", sum(!keep))
  list(events = events[keep, , drop = FALSE], excluded = excluded, mode = "genome", regions = NULL,
       sizes = sizes[match(chrs, sizes$chrom), , drop = FALSE])
}

as_ranges <- function(events, role, midpoint = FALSE) {
  # Convert BED-like [start,end) to GRanges [start+1,end], exactly once.
  left <- events[[paste0(role, "_start")]] + 1
  right <- events[[paste0(role, "_end")]]
  if (midpoint) left <- right <- floor((left + right) / 2)
  GenomicRanges::GRanges(events[[paste0(role, "_chrom")]],
                        IRanges::IRanges(start = left, end = right),
                        strand = events[[paste0(role, "_strand")]])
}

as_link_ranges <- function(events, midpoint = FALSE) {
  # Normalize only a plotting copy: donor is the + anchor and acceptor carries
  # the relative orientation. Original endpoint strands stay in the output.
  relative <- relative_link_strand(events$donor_strand, events$acceptor_strand)
  events$donor_strand <- ifelse(relative == "*", "*", "+")
  events$acceptor_strand <- relative
  list(donor = as_ranges(events, "donor", midpoint),
       acceptor = as_ranges(events, "acceptor", midpoint))
}

draw_links <- function(plan, opts, palette, title) {
  if (!opts$link_style %in% c("line", "ribbon")) fail("draw_links requires one concrete link style")
  line <- opts$link_style == "line"
  events <- plan$events
  regional <- identical(plan$mode, "regions")
  plot_sizes <- plan$sizes
  if (regional) {
    short_chr <- ifelse(nchar(plan$regions$chrom) > 18,
                        paste0(substr(plan$regions$chrom, 1, 15), "..."), plan$regions$chrom)
    display_labels <- paste0(plan$regions$plot_id, " ", short_chr, ":", plan$regions$start, "-", plan$regions$end)
    plot_sizes$chrom <- display_labels
    for (role in c("donor", "acceptor")) {
      events[[paste0(role, "_chrom")]] <- display_labels[match(events[[paste0(role, "_plot_region")]], plan$regions$plot_id)]
      for (edge in c("start", "end")) events[[paste0(role, "_", edge)]] <- events[[paste0(role, "_plot_", edge)]]
    }
  }
  genome <- GenomicRanges::GRanges(plot_sizes$chrom,
                                  IRanges::IRanges(start = rep(1, nrow(plot_sizes)), end = plot_sizes$length))
  plot_type <- if (opts$layout == "stacked") 1L else 4L
  params <- karyoploteR::getDefaultPlotParams(plot.type = plot_type)
  if (regional && opts$layout == "stacked") params$leftmargin <- 0.29
  graphics::par(fig = c(0, 0.79, 0, 1), mar = c(0, 0, 0, 0))
  kp <- karyoploteR::plotKaryotype(genome = genome, chromosomes = plot_sizes$chrom,
                                  cytobands = GenomicRanges::GRanges(), plot.type = plot_type,
                                  plot.params = params, main = title, cex = if (regional) 0.6 else 0.8)
  scale_length <- if (opts$layout == "stacked") max(plan$sizes$length) else sum(plan$sizes$length)
  tick <- max(1, diff(pretty(c(0, scale_length), n = 5))[1])
  karyoploteR::kpAddBaseNumbers(kp, tick.dist = tick, minor.tick.dist = max(1, tick / 5),
                               add.units = TRUE, cex = 0.45, tick.len = 3, minor.tick.len = 1)
  role_colors <- grDevices::adjustcolor(c(donor = "#D55E00", acceptor = "#0072B2"),
                                        alpha.f = opts$alpha)
  if (nrow(events)) {
    ranges <- as_link_ranges(events, midpoint = line)
    donor <- ranges$donor
    acceptor <- ranges$acceptor
    cols <- unname(palette[events[[opts$color_by]]])
    karyoploteR::kpPlotLinks(kp,
      data = donor, data2 = acceptor,
      y = 0.03, arch.height = 0.65, ymin = 0, ymax = 1,
      col = if (line) NA else grDevices::adjustcolor(cols, alpha.f = opts$alpha),
      border = if (line) grDevices::adjustcolor(cols, alpha.f = opts$alpha) else NA,
      lwd = 0.8)
    # Keep the two views separate: midpoint links/symbols only in line mode,
    # full interval ribbons/tracks only in ribbon mode.
    if (line) {
      karyoploteR::kpPoints(kp, data = donor, y = 0.03, pch = 16, cex = 0.45, col = role_colors[1])
      karyoploteR::kpPoints(kp, data = acceptor, y = 0.03, pch = 17, cex = 0.55, col = role_colors[2])
    } else {
      karyoploteR::kpRect(kp, data = donor, y0 = 0.55, y1 = 0.95,
                          data.panel = "ideogram", col = role_colors[1], border = NA)
      karyoploteR::kpRect(kp, data = acceptor, y0 = 0.05, y1 = 0.45,
                          data.panel = "ideogram", col = role_colors[2], border = NA)
    }
  }
  graphics::par(fig = c(0.80, 1, 0, 1), new = TRUE, mar = c(1, 0, 2, 1))
  graphics::plot.new()
  graphics::text(0, 0.99, paste0(nrow(events), " events\n", length(unique(events$sample)),
                               " samples\nSelection: ", opts$selection), adj = c(0, 1), cex = 0.70)
  graphics::legend(0, 0.86, legend = c("Candidate donor", "Reference acceptor"),
                    pch = if (line) c(16, 17) else c(15, 15),
                    col = role_colors, bty = "n", cex = 0.8)
  levels <- sort(unique(events[[opts$color_by]]))
  shown <- head(levels, 22)
  labels <- ifelse(nchar(shown) > 25, paste0(substr(shown, 1, 22), "..."), shown)
  if (length(shown)) graphics::legend(0, 0.73, legend = labels, col = palette[shown],
                                      lwd = 1.5, title = paste("Link color:", opts$color_by), bty = "n", cex = 0.65)
  notes <- c(if (!length(levels)) "No events after chromosome selection.",
             if (length(levels) > length(shown)) "More colors: see colors.tsv",
             "Full color labels: colors.tsv",
             if (opts$color_by == "donor_group") "D IDs / merged loci: donor_groups.tsv",
             "Genome coordinates: selected reference",
             if (regional) "Axes: 1-based position within each BED region.",
             if (regional) "R IDs / genomic intervals: .regions.tsv",
             if (regional) "Omitted genomic gaps are not to scale.",
             if (line) "Midpoint symbols are not tract widths." else "Ribbons span the called donor/acceptor intervals.",
             if (!line && regional) "Ribbon widths are not the full BED bar widths.",
             "Links indicate inferred relationships,",
             "not proven historical transfer.",
             if (regional) "Gray bars: BED regions (not chromosomes)." else "Gray bars: chromosomes (no cytobands).")
  graphics::text(0, 0.04, paste(notes, collapse = "\n"), adj = c(0, 0), cex = 0.55)
}

write_tsv <- function(tab, path) write.table(tab, path, sep = "\t", quote = FALSE,
                                            row.names = FALSE, col.names = TRUE, na = "")

plot_outputs <- function(base, opts) {
  styles <- if (opts$link_style == "both") c("line", "ribbon") else opts$link_style
  formats <- if (opts$format == "both") c("pdf", "png") else opts$format
  result <- expand.grid(format = formats, style = styles, stringsAsFactors = FALSE)
  # Preserve existing filenames, adding a second, explicitly named region view.
  suffix <- ifelse(opts$link_style == "both" & result$style == "ribbon", ".region_links", "")
  result$path <- paste0(base, suffix, ".", result$format)
  result
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- parse_args(args)
  if (opts$help) { usage(); return(invisible(NULL)) }
  events <- load_events(opts)
  merged <- merge_donors(events, opts$donor_merge_gap)
  events <- merged$events
  references <- unique(events$reference_sample)
  regional <- !is.null(opts$regions_bed)
  if (regional) {
    regions <- read_regions(opts$regions_bed)
    paths <- setNames(rep(opts$regions_bed, length(references)), references)
  } else {
    paths <- size_paths(opts, references)
    sizes <- lapply(paths, read_sizes)
  }
  fields <- c("reference_sample", "haplotype", if (opts$per_sample) "sample")
  groups <- unique(events[fields])
  plans <- vector("list", nrow(groups))
  for (i in seq_len(nrow(groups))) {
    keep <- rep(TRUE, nrow(events))
    for (field in fields) keep <- keep & events[[field]] == groups[[field]][i]
    plans[[i]] <- if (regional) prepare_region_plan(events[keep, , drop = FALSE], regions, opts$chromosomes) else {
      prepare_plan(events[keep, , drop = FALSE], sizes[[groups$reference_sample[i]]], opts$chromosomes)
    }
  }
  message(nrow(events), " selected events; ", nrow(groups), " haplotype/reference",
          if (opts$per_sample) "/sample" else "", " plot groups.")
  message(nrow(merged$groups), " merged donor groups (gap <= ", opts$donor_merge_gap,
          " bp; before BED/chromosome display filtering); link color: ", opts$color_by)
  excluded <- sum(vapply(plans, function(p) nrow(p$excluded), integer(1)))
  if (excluded) warning(excluded, " events excluded: one or both endpoints not fully in the displayed regions/chromosomes; recorded in excluded_events.tsv", call. = FALSE)
  if (opts$check_only) { message("Input checks passed; no output files written."); return(invisible(plans)) }
  if (nrow(groups)) {
    packages <- c("karyoploteR", "GenomicRanges", "IRanges")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) fail("Missing R packages: ", paste(missing, collapse = ", "),
                               ". Install with BiocManager::install('karyoploteR').")
  }
  if (!dir.exists(opts$output_dir) && !dir.create(opts$output_dir, recursive = TRUE)) fail("Cannot create output directory")
  levels <- sort(unique(events[[opts$color_by]]))
  palette <- setNames(if (length(levels)) grDevices::hcl.colors(length(levels), "Dark 3") else character(), levels)
  donor_groups <- merged$groups
  plotted_groups <- unlist(lapply(plans, function(p) p$events$donor_group), use.names = FALSE)
  donor_groups$plotted_event_count <- tabulate(match(plotted_groups, donor_groups$donor_group), nbins = nrow(donor_groups))
  donor_groups$color <- if (opts$color_by == "donor_group") unname(palette[donor_groups$donor_group]) else rep("", nrow(donor_groups))
  write_tsv(donor_groups, file.path(opts$output_dir, "donor_groups.tsv"))
  colors <- data.frame(value = levels, color = unname(palette), stringsAsFactors = FALSE)
  if (opts$color_by == "donor_group") {
    metadata <- donor_groups[match(levels, donor_groups$donor_group),
                              setdiff(names(donor_groups), c("donor_group", "color")), drop = FALSE]
    colors <- cbind(colors, metadata)
  }
  write_tsv(colors, file.path(opts$output_dir, "colors.tsv"))
  manifest <- data.frame(reference_sample = character(), haplotype = character(), sample = character(),
                          events = integer(), excluded_events = integer(), chrom_sizes = character(),
                          regions_bed = character(), regions = character(),
                          link_style = character(), pdf = character(), png = character(),
                          region_pdf = character(), region_png = character(), links = character(), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(groups))) {
    plan <- plans[[i]]
    label <- paste(unlist(groups[i, , drop = FALSE], use.names = FALSE), collapse = " | ")
    # Numeric prefix avoids collisions when distinct identifiers sanitize identically.
    stem <- sprintf("%03d_%s", i, substr(gsub("[^A-Za-z0-9_.-]", "_", label), 1, 150))
    base <- file.path(opts$output_dir, stem)
    output <- c(pdf = "", png = "")
    region_output <- c(pdf = "", png = "")
    figures <- plot_outputs(base, opts)
    for (j in seq_len(nrow(figures))) {
      format <- figures$format[j]
      style <- figures$style[j]
      path <- figures$path[j]
      if (style == "ribbon") region_output[format] <- path
      if (style == "line" || opts$link_style == "ribbon") output[format] <- path
      if (format == "pdf") grDevices::pdf(path, width = opts$width, height = opts$height, useDingbats = FALSE)
      else grDevices::png(path, width = opts$width, height = opts$height, units = "in", res = opts$dpi)
      draw_opts <- opts
      draw_opts$link_style <- style
      title <- paste0(label, "\n", if (style == "line") "Midpoint links" else "Donor-acceptor interval links")
      tryCatch(draw_links(plan, draw_opts, palette, title), finally = grDevices::dev.off())
    }
    links <- plan$events
    links$link_color <- unname(palette[links[[opts$color_by]]])
    write_tsv(links, paste0(base, ".links.tsv"))
    region_file <- if (regional) paste0(base, ".regions.tsv") else ""
    if (regional) write_tsv(plan$regions, region_file)
    manifest[nrow(manifest) + 1L, ] <- list(groups$reference_sample[i], groups$haplotype[i],
      if (opts$per_sample) groups$sample[i] else "ALL", nrow(plan$events), nrow(plan$excluded),
      if (regional) "" else unname(paths[groups$reference_sample[i]]),
      if (regional) unname(paths[groups$reference_sample[i]]) else "", region_file,
      opts$link_style, output["pdf"], output["png"], region_output["pdf"], region_output["png"], paste0(base, ".links.tsv"))
  }
  dropped <- if (length(plans)) do.call(rbind, lapply(plans, function(p) p$excluded)) else events[FALSE, , drop = FALSE]
  write_tsv(dropped, file.path(opts$output_dir, "excluded_events.tsv"))
  write_tsv(manifest, file.path(opts$output_dir, "plot_manifest.tsv"))
  capture.output(list(options = opts, session = sessionInfo()), file = file.path(opts$output_dir, "plot_run_info.txt"))
  message("Output: ", opts$output_dir)
  invisible(manifest)
}

if (sys.nframe() == 0L) {
  tryCatch(main(), error = function(e) { message("error: ", conditionMessage(e)); quit(save = "no", status = 1L) })
}
