# common.R — shared setup for assembly and comparison report templates
#
# Sourced at the top of each Rmd's setup chunk.  Provides:
#   - Package loading (base set; callers may p_load additional packages)
#   - Font detection and showtext setup
#   - Shared theming constants (base_font_pt, axis_theme, apply_legend_theme)
#   - Okabe-Ito palette, oi_rgba(), bar_cell()
#   - Classification colors / labels / levels
#   - Helper functions: save_pdf, girafe_styled, gt_theme, fmt_mb
#   - setup_subgenomes(): compute subgenome color palettes from ref_lengths

# ---------------------------------------------------------------------------
# Packages
# ---------------------------------------------------------------------------
if (!requireNamespace("pacman", quietly = TRUE))
  install.packages("pacman", repos = "https://cloud.r-project.org")
library(pacman)
pacman::p_load(readr, dplyr, stringr, tidyr, tibble,
               ggplot2, ggnewscale, patchwork, grid,
               ggiraph, htmlwidgets, ggrepel,
               ggokabeito, colorspace,
               gt, gtExtras, scales,
               showtext, sysfonts, knitr)

# ---------------------------------------------------------------------------
# TSV reading
# ---------------------------------------------------------------------------
# Columns that hold sequence, chromosome, subgenome or assembly names.
# readr guesses a column of digit-only names (reference chromosomes "1".."10",
# query contigs named after them) as numeric, so the same column comes back
# numeric from one file and character from another (where "1_f1" or "chrC"
# appears), and bind_rows() and joins across files fail.
dnadis_name_cols <- c(
  "assembly", "contig", "original_name", "contig_new", "orig_contig",
  "seqid", "scaffold", "component", "array_id",
  "ref_id", "orig_ref_id", "chrom_id", "subgenome",
  "assigned_ref_id", "assigned_chrom_id", "assigned_subgenome",
  "query_subgenome", "second_ref_id", "sister_ref_id", "partner_ref_id",
  "redundancy_target", "target_chrom_id", "target_subgenome"
)

# read_tsv() for dnadis outputs: name columns (dnadis_name_cols) present in
# the file are read as character unless `col_types` already sets them; the
# remaining columns follow `col_types` (default: guessed).  The misjoin_*
# columns of rearrangements.tsv are character too: per-break values are
# ";"-separated lists in one file and single numbers in another.  They and
# junction_pos are filled on fusion rows only, which can lie beyond the rows
# readr guesses types from, so junction_pos is read as double.
read_dnadis_tsv <- function(path, col_types = NULL, ...) {
  header <- names(readr::read_tsv(path, n_max = 0, show_col_types = FALSE,
                                  col_types = readr::cols(.default = readr::col_character()),
                                  ...))
  spec <- if (is.null(col_types)) readr::cols(.default = readr::col_guess()) else col_types
  for (nm in union(intersect(header, dnadis_name_cols), grep("^misjoin_", header, value = TRUE))) {
    if (is.null(spec$cols[[nm]])) spec$cols[[nm]] <- readr::col_character()
  }
  # Numeric columns that can be empty in most rows (junction_pos; the
  # heterozygosity of chromosome contigs only; rDNA array spans of
  # assemblies without the consensus step), which a guess from a sample of
  # rows would read as logical
  for (nm in intersect(header, c("junction_pos", "heterozygosity", "het_callable_bp",
                                  "rdna_chr_bp", "rdna_other_bp"))) {
    if (is.null(spec$cols[[nm]])) spec$cols[[nm]] <- readr::col_double()
  }
  readr::read_tsv(path, col_types = spec, show_col_types = FALSE, ...)
}

# ---------------------------------------------------------------------------
# Font setup
# ---------------------------------------------------------------------------
.resolve_font <- function(family) {
  slug <- tolower(gsub(" ", "", family))
  path <- systemfonts::match_fonts(family)$path
  if (nzchar(path) && grepl(slug, tolower(gsub("[- ]", "", basename(path)))))
    return(path)
  NULL
}
base_family <- "sans"
for (.fam in c("Helvetica Neue", "Helvetica", "Liberation Sans")) {
  .r <- .resolve_font(.fam)
  if (!is.null(.r)) {
    sysfonts::font_add(.fam,
      regular    = .r,
      bold       = systemfonts::match_fonts(.fam, weight = "bold")$path,
      italic     = systemfonts::match_fonts(.fam, italic = TRUE)$path,
      bolditalic = systemfonts::match_fonts(.fam, italic = TRUE, weight = "bold")$path
    )
    base_family <- .fam
    break
  }
}
showtext_auto()

# ---------------------------------------------------------------------------
# Shared theming
# ---------------------------------------------------------------------------
# HTML plots are drawn report_content_px wide (the content column's maximum
# width, common.css) at 96 px per inch, so a point in a plot is a CSS point
# when the column is at full width.  Plot text is then the size of the table
# text (table_font_px: gt_theme() and the .gt_table rule in common.css):
# 11 px = 8.25 pt.
report_content_px <- 1024
html_plot_width_in <- report_content_px / 96
table_font_px <- 11
base_font_pt <- table_font_px * 72 / 96
axis_title_margin_pt <- 4
axis_text_margin_pt <- 4

axis_theme <- theme(
  axis.title.x = element_text(size = base_font_pt, family = base_family,
                               margin = margin(t = axis_title_margin_pt)),
  axis.title.y = element_text(size = base_font_pt, family = base_family,
                               margin = margin(r = axis_title_margin_pt)),
  axis.text.x = element_text(size = base_font_pt, family = base_family,
                               margin = margin(t = axis_text_margin_pt)),
  axis.text.y = element_text(size = base_font_pt, family = base_family)
)

# Added after theme_classic()/theme_minimal(base_size = base_font_pt): those
# set tick labels, legend text and facet labels to 0.8 of the base size,
# smaller than the table text.
report_text_theme <- theme(
  axis.text = element_text(size = base_font_pt),
  legend.text = element_text(size = base_font_pt),
  legend.title = element_text(size = base_font_pt),
  strip.text = element_text(size = base_font_pt)
)

apply_legend_theme <- function(p, text_pt = base_font_pt, key_pt = base_font_pt,
                               tight = TRUE) {
  base <- theme(
    legend.title = element_text(size = text_pt, family = base_family),
    legend.text  = element_text(size = text_pt, family = base_family),
    legend.key.height = grid::unit(key_pt, "pt"),
    legend.key.width  = grid::unit(key_pt, "pt"),
    legend.direction = "horizontal",
    legend.box = "horizontal"
  )
  if (tight) {
    base <- base + theme(
      legend.box.margin = margin(0, 0, 0, 0),
      legend.margin = margin(0, 0, 0, 0),
      legend.spacing.y = grid::unit(0, "pt"),
      legend.spacing.x = grid::unit(2, "pt")
    )
  }
  p + base
}

# ---------------------------------------------------------------------------
# Okabe-Ito palette and classification colors
# ---------------------------------------------------------------------------
oi <- palette_okabe_ito()

oi_rgba <- function(col, alpha = 0.25) {
  v <- col2rgb(col)
  sprintf("rgba(%d,%d,%d,%.2f)", v[1], v[2], v[3], alpha)
}

bar_cell <- function(pct, col, label, alpha = 0.25) {
  paste0(
    '<div style="position:relative;padding:2px 6px;white-space:nowrap;border-radius:2px;">',
    sprintf('<div style="position:absolute;inset:0;width:%.1f%%;background-color:%s;border-radius:2px;z-index:0;"></div>', pct, oi_rgba(col, alpha)),
    '<span style="position:relative;z-index:1;">', label, '</span></div>'
  )
}

classification_colors <- c(
  "chrom_assigned"     = oi[5],
  "chrom_fragment"     = lighten(oi[5], amount = 0.25),
  "chrom_unassigned"   = oi[2],
  "organelle_complete" = oi[3],
  "organelle_partial"  = lighten(oi[3], amount = 0.4),
  "organelle_fragment" = oi[4],
  "rDNA"               = oi[1],
  "cobiont"        = oi[7],
  "circular_element"   = "#8856a7",  # dedicated purple (distinct from chrM=oi[6] in depth plot)
  "haplotypic_duplication" = lighten(oi[5], amount = 0.5),
  "false_duplication"  = lighten(oi[6], amount = 0.45),
  "extra_copy"         = darken(oi[5], amount = 0.45),
  "redundant"          = lighten(oi[8], amount = 0.45),
  "unplaced"           = oi[8]
)

classification_labels <- c(
  "chrom_assigned"     = "Chromosome (assigned)",
  "chrom_fragment"     = "Chromosome (fragment)",
  "chrom_unassigned"   = "Chromosome (unassigned)",
  "organelle_complete" = "Organelle (complete)",
  "organelle_partial"  = "Organelle (partial set)",
  "organelle_fragment" = "Organelle (fragment)",
  "rDNA"               = "rDNA",
  "cobiont"        = "Cobiont",
  "circular_element"   = "Circular element",
  "haplotypic_duplication" = "Haplotypic duplication",
  "false_duplication"  = "False duplication",
  "extra_copy"         = "Extra copy",
  "redundant"          = "Copy (kind undecided)",
  "unplaced"           = "Unplaced"
)

clf_labels_short <- c(
  "chrom_assigned"     = "Chr assigned",
  "chrom_fragment"     = "Chr fragment",
  "chrom_unassigned"   = "Chr unassigned",
  "organelle_complete" = "Organelle",
  "organelle_partial"  = "Organelle partial",
  "organelle_fragment" = "Organelle fragment",
  "rDNA"               = "rDNA",
  "cobiont"        = "Cobiont",
  "circular_element"   = "Circular element",
  "haplotypic_duplication" = "Haplotypic dup",
  "false_duplication"  = "False dup",
  "extra_copy"         = "Extra copy",
  "redundant"          = "Copy (undecided)",
  "unplaced"           = "Unplaced"
)

classification_levels <- c(
  "chrom_assigned", "chrom_fragment", "chrom_unassigned", "organelle_complete",
  "organelle_partial", "organelle_fragment", "rDNA", "cobiont", "circular_element",
  "haplotypic_duplication", "false_duplication", "extra_copy", "redundant", "unplaced"
)

# Contig classes that make up the chromosomes: an rDNA array on one of them is
# chromosome-placed (a NOR).  Mirrors comparison.py CHROMOSOMAL_CLASSES.
chromosomal_classes <- c("chrom_assigned", "chrom_fragment")

# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------
# Length written for an organelle contig: the circle built from the chrM
# contigs (contig_summary organelle_graph "circle;len=N;..."), one unit when
# it was cut from a concatemer (organelle_unit "start-end(+)"), else the contig.
organelle_unit_length <- function(length, unit, graph = NA_character_) {
  unit <- ifelse(is.na(unit), "", as.character(unit))
  coords <- regmatches(unit, regexec("^(\\d+)-(\\d+)", unit))
  unit_len <- vapply(coords, function(m) {
    if (length(m) == 3) as.numeric(m[3]) - as.numeric(m[2]) + 1 else NA_real_
  }, numeric(1))
  graph <- rep_len(ifelse(is.na(graph), "", as.character(graph)), length(unit))
  circle_len <- vapply(regmatches(graph, regexec("(^|;)len=(\\d+)", graph)), function(m) {
    if (length(m) == 3) as.numeric(m[3]) else NA_real_
  }, numeric(1))
  ifelse(!is.na(circle_len), circle_len,
         ifelse(is.na(unit_len), as.numeric(length), unit_len))
}

# Input contigs of a chrM master circle (organelle_graph "circle;...;inputs=N;...")
circle_inputs <- function(graph) {
  graph <- ifelse(is.na(graph), "", as.character(graph))
  vapply(regmatches(graph, regexec("(^|;)inputs=(\\d+)", graph)), function(m) {
    if (length(m) == 3) as.integer(m[3]) else NA_integer_
  }, integer(1))
}

# Heterozygosity of the assembly from contig_summary's per-contig estimates
# (heterozygosity: two-base sites per callable base; het_callable_bp: the
# bases sampled): sites over callable bp of all contigs.  NA without them.
assembly_heterozygosity <- function(summary_df) {
  if (!all(c("heterozygosity", "het_callable_bp") %in% names(summary_df))) return(NA_real_)
  h <- suppressWarnings(as.numeric(summary_df$heterozygosity))
  bp <- suppressWarnings(as.numeric(summary_df$het_callable_bp))
  ok <- !is.na(h) & !is.na(bp) & bp > 0
  if (!any(ok)) return(NA_real_)
  sum(h[ok] * bp[ok]) / sum(bp[ok])
}

# Heterozygosity as a percentage with three significant digits ("0.123%"),
# an em dash for NA.
fmt_heterozygosity <- function(x) {
  ifelse(is.na(x), "—",
         paste0(formatC(signif(x * 100, 3), format = "fg", digits = 3, flag = "#"), "%"))
}

# Writes a gt table (in a results='asis' chunk) closed under a one-line
# "Expand table" button.  The ```{=html} fence makes the whole block one raw
# HTML block, so pandoc still closes the tabset sections around it.
cat_collapsed_table <- function(gt_obj, label = "Expand table") {
  icon <- paste0(
    '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" ',
    'stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">',
    '<rect x="3" y="3" width="18" height="18" rx="2"/><path d="M3 9h18"/>',
    '<path d="M3 15h18"/><path d="M12 3v18"/></svg>')
  cat("\n```{=html}\n")
  cat('<details class="table-toggle"><summary>', icon,
      '<span class="when-closed">', label, '</span>',
      '<span class="when-open">', sub("^Expand", "Collapse", label), '</span>',
      '</summary>\n', sep = "")
  cat(as.character(gt::as_raw_html(gt_obj)))
  cat("\n</details>\n```\n\n")
}

save_pdf <- function(path, plot, width = 7.2, height = 5, dpi = 300) {
  dev <- if (capabilities("cairo")) cairo_pdf else "pdf"
  invisible(ggsave(path, plot, width = width, height = height, dpi = dpi, device = dev))
}

# natural_size: drawn at width_svg (as a share of the content column) rather
# than stretched to the column's width
girafe_styled <- function(ggobj, width_svg = html_plot_width_in, height_svg = 6.9,
                          natural_size = FALSE) {
  g <- ggiraph::girafe(ggobj = ggobj, width_svg = width_svg, height_svg = height_svg)
  ggiraph::girafe_options(g,
    ggiraph::opts_sizing(rescale = TRUE,
                         width = if (natural_size) min(1, width_svg / html_plot_width_in) else 1),
    ggiraph::opts_tooltip(css = paste0(
      "font-family: ", base_family, "; font-size: 9pt; ",
      "background: white; padding: 6px; border: 1px solid #666;"
    )),
    ggiraph::opts_hover(css = "opacity: 0.8;"),
    ggiraph::opts_toolbar(saveaspng = FALSE)
  )
}

gt_theme <- function(gt_obj) {
  gt_obj %>%
    tab_options(
      table.font.size = px(table_font_px),
      column_labels.font.weight = "bold",
      column_labels.border.top.style = "none",
      column_labels.border.bottom.width = px(2),
      column_labels.border.bottom.color = "#333",
      table.border.top.style = "none",
      table.border.bottom.style = "none",
      table_body.border.bottom.color = "#999",
      data_row.padding = px(4),
      heading.border.bottom.style = "none"
    ) %>%
    opt_row_striping(row_striping = FALSE)
}

fmt_mb <- function(x) sprintf("%.1f", x / 1e6)

# A length in report text: "37.5 Mb", "57 kb", "800 bp".
fmt_length <- function(bp) {
  # Switch units where rounding would reach the next one ("1000 kb").
  ifelse(bp >= 999500, sprintf("%.1f Mb", bp / 1e6),
         ifelse(bp >= 999.5, sprintf("%.0f kb", bp / 1e3), sprintf("%.0f bp", bp)))
}

# ---------------------------------------------------------------------------
# Reference chromosome order and labels
# ---------------------------------------------------------------------------

SEX_CHROM_LETTERS <- c("X", "Y", "Z", "W", "U", "V")

# Sex-chromosome letter of each name (chrX -> "X"), NA for other names.
sex_chrom_letter <- function(ids) {
  ids <- as.character(ids)
  has_chr <- grepl("^chr", ids, ignore.case = TRUE)
  core <- toupper(sub("^chr_?", "", ids, ignore.case = TRUE))
  roman_ref <- any(has_chr & grepl("^[IVXLC]{2,}$", core), na.rm = TRUE)
  ifelse(has_chr & !roman_ref & core %in% SEX_CHROM_LETTERS, core, NA_character_)
}

# Sort key for reference chromosome names (ref_id or chrom_id): numbered
# names (chr1, Chr01, chr1A) by their number, then the sex chromosomes
# (chrX, chrY, chrZ, chrW, chrU, chrV, in that order), then all other names
# by name.  As in reference_utils.py:configure_sex_chromosomes(), a
# reference with chr-prefixed Roman names of two or more letters (chrII) has
# no sex chromosomes: chrV and chrX are chromosome numbers there, and sort
# with the other names.
chrom_sort_key <- function(ids) {
  ids <- as.character(ids)
  key <- suppressWarnings(as.numeric(str_extract(ids, "\\d+")))
  sex <- sex_chrom_letter(ids)
  is_sex <- is.na(key) & !is.na(sex)
  key[is_sex] <- 1e6 + match(sex[is_sex], SEX_CHROM_LETTERS)
  # Other names after all of these, by name (radix: the same order in
  # every locale)
  other <- is.na(key) & !is.na(ids)
  key[other] <- 2e6 + match(ids[other], sort(unique(ids[other]), method = "radix"))
  key
}

# Axis label for a chromosome: the name without its chr prefix (chr1 -> 1,
# chrX -> X).  Pass chrom_id, not ref_id, to drop subgenome suffixes.
chrom_axis_label <- function(ids) {
  sub("^chr_?", "", as.character(ids), ignore.case = TRUE)
}

# ---------------------------------------------------------------------------
# Input checks
# ---------------------------------------------------------------------------

# Stop with a clear message when a TSV lacks columns this report needs, i.e.
# it was written by a different dnadis version than the report template.
require_columns <- function(df, cols, what) {
  missing <- setdiff(cols, names(df))
  if (length(missing) > 0) {
    stop(sprintf(paste0(
      "%s lacks column(s) %s: it was written by a different dnadis version than ",
      "this report. Rerun dnadis on the output directory to regenerate it ",
      "(cached alignments and depth are reused)."),
      what, paste(missing, collapse = ", ")), call. = FALSE)
  }
  invisible(df)
}

# The reference's BUSCO completeness (reference/reference.compleasm_summary.tsv:
# one row, comparison_summary.tsv's compleasm_* columns, with chrs = nuclear
# chromosomes and non_chrs = every other reference sequence), as a one-row
# tibble with columns reference, lineage, chrs_N..chrs_M, non_N..non_M.
# NULL when the path is empty or missing (compleasm off, or a run that
# predates the reference baseline).
read_reference_compleasm <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  df <- readr::read_tsv(path, col_types = readr::cols(.default = readr::col_character()),
                        show_col_types = FALSE)
  if (nrow(df) == 0) return(NULL)
  sets <- c("chrs", "non_chrs")
  codes <- c("N", "S", "D", "F", "I", "M")
  require_columns(df, c("reference", "compleasm_lineage",
                        as.vector(outer(paste0("compleasm_", sets, "_"), codes, paste0))),
                  "reference.compleasm_summary.tsv")
  out <- tibble::tibble(reference = df$reference[1], lineage = df$compleasm_lineage[1])
  for (set in sets) {
    short <- if (set == "chrs") "chrs" else "non"
    for (code in codes) {
      out[[paste0(short, "_", code)]] <-
        suppressWarnings(as.numeric(df[[paste0("compleasm_", set, "_", code)]][1]))
    }
  }
  out
}

# ---------------------------------------------------------------------------
# Per-chromosome contiguity / under-assembly accounting
# ---------------------------------------------------------------------------

# Total bp covered by the union of [start, end) intervals (overlaps counted once).
merge_intervals_bp <- function(starts, ends) {
  if (length(starts) == 0) return(0)
  lo <- pmin(starts, ends); hi <- pmax(starts, ends)
  ord <- order(lo)
  lo <- lo[ord]; hi <- hi[ord]
  total <- 0; cur_lo <- lo[1]; cur_hi <- hi[1]
  for (i in seq_along(lo)[-1]) {
    if (lo[i] <= cur_hi) {
      cur_hi <- max(cur_hi, hi[i])
    } else {
      total <- total + (cur_hi - cur_lo)
      cur_lo <- lo[i]; cur_hi <- hi[i]
    }
  }
  total + (cur_hi - cur_lo)
}

# rDNA arrays (rdna_arrays.tsv rows, contig = original contig name) with
# span_bp (end - start) and on_chr: the contig is classified in
# chromosomal_classes in summary_df (contig_summary rows, matched on
# original_name, and on assembly when both tables have that column).  The
# split comparison.py:rdna_array_bp() makes for comparison_summary
# rdna_chr_bp / rdna_other_bp.
rdna_arrays_on_chr <- function(arrays_df, summary_df) {
  keys <- intersect("assembly", intersect(names(arrays_df), names(summary_df)))
  clf <- summary_df[!duplicated(summary_df[c(keys, "original_name")]), ] %>%
    select(all_of(keys), contig = original_name, .contig_class = classification)
  arrays_df %>%
    left_join(clf, by = c(keys, "contig")) %>%
    mutate(span_bp = end - start,
           on_chr = !is.na(.contig_class) & .contig_class %in% chromosomal_classes) %>%
    select(-.contig_class)
}

# Per-reference-chromosome assembly state for one assembly.
#
# Joins the chromosomal contigs (chrom_assigned + chrom_fragment) against the
# reference chromosome list and, when macro-block reference intervals are
# available, computes union coverage (fraction of the reference chromosome
# spanned by the assigned contigs, overlaps counted once).  Reference
# chromosomes with no assigned contig are retained as "absent" rows when they
# are at least chr_like_minlen (i.e. real chromosomes, not small scaffolds),
# so missing chromosomes / aneuploidy are visible.
#
# Returns a tibble with one row per reference chromosome:
#   ref_id, chrom_id, subgenome, ref_len, n_contigs, n_anchor, n_frag,
#   n_copies, assembled_bp, union_bp, coverage (0-1), both_telo (logical),
#   n_gaps, n_collapsed, state.
# state in: T2T, gapped, single, split, fragments_only, absent.
#
# n_anchor counts chrom_assigned contigs (substantial, gate-passing chromosome
# pieces) and n_frag counts chrom_fragment contigs (sub-chr_like_minlen arms).
# Anchors are grouped into copies of the chromosome by ref_copy: anchors that
# overlap on the reference are separate copies, anchors that tile it are
# pieces of one copy.  A copy is T2T (one gap-free contig, telomeres at both
# ends), gapped (one contig, telomeres at both ends, scaffold gaps inside),
# single (one contig) or split (two or more contigs); a fission copy, whose
# contigs are all pieces with telomeres at both ends (ref_piece), is T2T, or
# gapped when a piece has scaffold gaps.  The chromosome takes its least
# contiguous copy's state.  Anchors without a ref_copy (no alignment to
# the reference) are left out unless no anchor has one; then they are taken as
# one copy.  both_telo: at least one anchor has telomeres at both ends.
# n_gaps: scaffold gaps (N runs) summed over the anchors.
# n_collapsed: copies with at least half their length (collapsed_bp, bp at
# >= 1.5x single-copy read depth) collapsed: each holds two or more copies of
# the chromosome assembled as one.  0 without read depth.
# Mirrors comparison.py:_chrom_contiguity_state; tests/test_report_templates.py
# checks that the two agree.
compute_chrom_contiguity <- function(summary_df, ref_lengths, macro_df = NULL,
                                     chr_like_minlen = 0) {
  yn <- function(x) !is.na(x) & x == "yes"
  require_columns(summary_df, c("classification", "assigned_ref_id", "length",
                                "ref_copy", "ref_piece", "has_5p_telomere",
                                "has_3p_telomere", "n_gaps", "collapsed_bp"),
                  "contig_summary.tsv")

  chrom_contigs <- summary_df %>%
    filter(classification %in% c("chrom_assigned", "chrom_fragment"),
           !is.na(assigned_ref_id), nzchar(assigned_ref_id)) %>%
    mutate(n_gaps = coalesce(as.integer(n_gaps), 0L),
           collapsed_bp = coalesce(as.numeric(collapsed_bp), 0))

  # Union coverage per ref_id from macro-block reference intervals, restricted
  # to each chromosomal contig's own assigned reference.
  cov_by_ref <- tibble(ref_id = character(), union_bp = numeric())
  if (!is.null(macro_df) && nrow(macro_df) > 0 && nrow(chrom_contigs) > 0) {
    pairs <- chrom_contigs %>%
      distinct(original_name, assigned_ref_id) %>%
      rename(contig = original_name, ref_id = assigned_ref_id)
    cov_by_ref <- macro_df %>%
      inner_join(pairs, by = c("contig", "ref_id")) %>%
      group_by(ref_id) %>%
      summarise(union_bp = merge_intervals_bp(ref_start, ref_end), .groups = "drop")
  }

  per_ref <- chrom_contigs %>%
    group_by(ref_id = assigned_ref_id) %>%
    summarise(
      n_contigs    = n(),
      n_anchor     = sum(classification == "chrom_assigned"),
      assembled_bp = sum(length, na.rm = TRUE),
      both_telo    = any(classification == "chrom_assigned" &
                         yn(has_5p_telomere) & yn(has_3p_telomere)),
      n_gaps       = sum(n_gaps[classification == "chrom_assigned"]),
      .groups = "drop"
    ) %>%
    mutate(n_frag = n_contigs - n_anchor)

  # Per-copy contiguity of the anchors (placed ones, or all when none is).
  per_copy <- chrom_contigs %>%
    filter(classification == "chrom_assigned") %>%
    group_by(ref_id = assigned_ref_id) %>%
    filter(!is.na(ref_copy) | all(is.na(ref_copy))) %>%
    group_by(ref_id, ref_copy) %>%
    summarise(
      n_pieces = n(),
      fission  = n() > 1 & all(!is.na(ref_piece)),
      telo     = (n() == 1 & yn(has_5p_telomere[1]) & yn(has_3p_telomere[1])) |
                 fission,
      gaps     = sum(n_gaps),
      # Mirrors copy_number.COLLAPSED_COPY_FRAC
      collapsed = sum(length) > 0 & sum(collapsed_bp) >= 0.5 * sum(length),
      .groups  = "drop"
    ) %>%
    mutate(copy_rank = dplyr::case_when(n_pieces > 1 & !fission ~ 4L,
                                        telo & gaps == 0 ~ 1L,
                                        telo ~ 2L,
                                        TRUE ~ 3L)) %>%
    group_by(ref_id) %>%
    summarise(n_copies = n(), copy_rank = max(copy_rank),
              n_collapsed = sum(collapsed), .groups = "drop")

  # Reference chromosomes to display: any with an assigned contig, plus
  # chromosome-scale references with none (absent), excluding small scaffolds.
  ref_show <- ref_lengths %>%
    filter(ref_id %in% per_ref$ref_id | ref_len >= chr_like_minlen)

  ref_show %>%
    left_join(per_ref, by = "ref_id") %>%
    left_join(per_copy, by = "ref_id") %>%
    left_join(cov_by_ref, by = "ref_id") %>%
    mutate(
      n_contigs    = coalesce(n_contigs, 0L),
      n_anchor     = coalesce(n_anchor, 0L),
      n_frag       = coalesce(n_frag, 0L),
      n_copies     = coalesce(n_copies, 0L),
      n_collapsed  = coalesce(n_collapsed, 0L),
      assembled_bp = coalesce(assembled_bp, 0),
      both_telo    = coalesce(both_telo, FALSE),
      n_gaps       = coalesce(n_gaps, 0L),
      union_bp     = coalesce(union_bp, 0),
      coverage     = pmin(1, ifelse(ref_len > 0, union_bp / ref_len, 0)),
      # State is derived from anchors only; fragment contigs (n_frag) are
      # reported separately (see n_frag / the +N badge) rather than folded in,
      # so a chromosome complete in one anchor stays T2T/single even when extra
      # fragments are also assigned to it.
      state = dplyr::case_when(
        n_contigs == 0     ~ "absent",
        n_anchor == 0      ~ "fragments_only",
        copy_rank == 1L    ~ "T2T",
        copy_rank == 2L    ~ "gapped",
        copy_rank == 3L    ~ "single",
        TRUE               ~ "split"
      )
    ) %>%
    select(-copy_rank)
}

# Display palette / labels for chromosome assembly states (best → missing).
# State reflects anchor reconstruction only; fragment load is shown as a
# separate +N badge and the number of copies as a ×N badge.
chrom_state_levels <- c("T2T", "gapped", "single", "split",
                        "fragments_only", "absent")
chrom_state_colors <- c(
  "T2T"            = "#1a7d3c",
  "gapped"         = "#5bb56e",
  "single"         = "#45b0c8",
  "split"          = "#f0a73a",
  "fragments_only" = "#d6452f",
  "absent"         = "#9aa0a6"
)
chrom_state_labels <- c(
  "T2T"            = "T2T",
  "gapped"         = "T2T with gaps",
  "single"         = "Single contig",
  "split"          = "Split",
  "fragments_only" = "Fragments only",
  "absent"         = "Absent"
)

# ---------------------------------------------------------------------------
# Subgenome detection and color setup
# ---------------------------------------------------------------------------
# Group of each reference sequence in layouts that group chromosomes by
# subgenome: its subgenome when it has one of sg_levels.  Nuclear
# chromosomes without one (sex chromosomes, which split_chrom_subgenome()
# gives no subgenome) share one group, named by their letters ("XY", "ZW"),
# or "Other" when names other than sex chromosomes are among them.  NA for
# organelles and other sequences.
ref_sg_groups <- function(ref_lengths, sg_levels) {
  sg <- as.character(ref_lengths$subgenome)
  nuclear <- if ("kind" %in% names(ref_lengths)) {
    ref_lengths$kind == "nuclear"
  } else {
    !grepl("^chr[CM]$|^chrPt$|^chrMt$", ref_lengths$ref_id)
  }
  grp <- ifelse(!is.na(sg) & sg %in% sg_levels, sg, NA_character_)
  lone <- is.na(grp) & nuclear
  if (any(lone)) {
    sex <- sex_chrom_letter(ref_lengths$ref_id[lone])
    grp[lone] <- if (all(!is.na(sex))) {
      paste(SEX_CHROM_LETTERS[SEX_CHROM_LETTERS %in% sex], collapse = "")
    } else "Other"
  }
  grp
}

# Reference IDs of organelle sequences: `kind` "organelle" (which includes
# species-tagged ones such as chrC_P), by name in older ref_lengths.tsv files.
organelle_ref_ids <- function(ref_lengths) {
  if ("kind" %in% names(ref_lengths)) {
    ref_lengths$ref_id[ref_lengths$kind == "organelle"]
  } else {
    grep("^chr[CM]$|^chrPt$|^chrMt$", ref_lengths$ref_id, value = TRUE)
  }
}

# Title of a group from ref_sg_groups(): "Subgenome A", or for the group of
# chromosomes without a subgenome "Sex chromosomes (XY)" / "Other chromosomes".
sg_group_title <- function(g, sg_levels) {
  ifelse(g %in% sg_levels, paste("Subgenome", g),
         ifelse(g == "Other", "Other chromosomes", paste0("Sex chromosomes (", g, ")")))
}

setup_subgenomes <- function(ref_lengths) {
  sg_levels <- ref_lengths %>%
    distinct(subgenome) %>% pull(subgenome) %>% as.character()
  sg_levels <- sg_levels[grepl("^[A-Z]$", sg_levels)]
  sg_levels <- sort(sg_levels)
  n_sg <- length(sg_levels)
  if (n_sg > 8) { sg_levels <- sg_levels[1:8]; n_sg <- 8 }
  has_subgenomes <- (n_sg >= 2)

  pal_sg_dark  <- c(oi[5], oi[1], oi[3], oi[6], oi[7], oi[4], oi[2], oi[8])
  pal_sg_light <- lighten(pal_sg_dark, amount = 0.5)
  plot_levels  <- if (has_subgenomes) sg_levels else c("G")

  sg_cols_dark  <- setNames(pal_sg_dark[seq_along(plot_levels)],  plot_levels)
  sg_cols_light <- setNames(pal_sg_light[seq_along(plot_levels)], plot_levels)
  # Nuclear chromosomes without a subgenome (sex chromosomes) form one more
  # group beside the subgenomes, drawn in grey.
  ref_sg_group <- if (has_subgenomes) ref_sg_groups(ref_lengths, sg_levels)
                  else rep("G", nrow(ref_lengths))
  lone_groups <- setdiff(unique(na.omit(ref_sg_group)), plot_levels)
  sg_group_levels <- c(plot_levels, lone_groups)
  sg_cols_dark  <- c(sg_cols_dark,  setNames(rep("#7F7F7F", length(lone_groups)), lone_groups))
  sg_cols_light <- c(sg_cols_light, setNames(rep(lighten("#7F7F7F", amount = 0.5),
                                                 length(lone_groups)), lone_groups))
  col_dark  <- c(sg_cols_dark,  "NA" = pal_sg_dark[1])
  col_light <- c(sg_cols_light, "NA" = pal_sg_light[1])

  list(
    ref_sg_group = ref_sg_group,
    sg_group_levels = sg_group_levels,
    sg_levels = sg_levels,
    n_sg = n_sg,
    has_subgenomes = has_subgenomes,
    pal_sg_dark = pal_sg_dark,
    pal_sg_light = pal_sg_light,
    plot_levels = plot_levels,
    sg_cols_dark = sg_cols_dark,
    sg_cols_light = sg_cols_light,
    col_dark = col_dark,
    col_light = col_light
  )
}

# IQ-TREE command recorded next to a species-tree treefile (<prefix>.cmd), as
# whitespace-separated tokens; NULL when there is no record.
iqtree_cmd_tokens <- function(treefile) {
  if (!grepl("\\.treefile$", treefile)) return(NULL)
  cmd <- sub("\\.treefile$", ".cmd", treefile)
  if (!file.exists(cmd)) return(NULL)
  strsplit(trimws(paste(readLines(cmd, warn = FALSE), collapse = " ")), "\\s+")[[1]]
}

# Branch supports in the treefile's node labels, in Newick order ("SH-aLRT",
# "UFBoot"). With no command record, both are assumed (the default run).
iqtree_support_kinds <- function(tokens) {
  if (is.null(tokens)) return(c("SH-aLRT", "UFBoot"))
  kinds <- character(0)
  if ("--alrt" %in% tokens) kinds <- c(kinds, "SH-aLRT")
  if (any(c("-B", "--ufboot") %in% tokens) && !("--fast" %in% tokens)) kinds <- c(kinds, "UFBoot")
  kinds
}

# Blank node labels with SH-aLRT >= 80 and UFBoot >= 95. The thresholds are
# a joint rule, so with only one kind of support every label is kept.
# Labels without one number per support kind are kept.
hide_strong_supports <- function(labels, kinds) {
  if (!identical(kinds, c("SH-aLRT", "UFBoot"))) return(labels)
  thr <- c("SH-aLRT" = 80, "UFBoot" = 95)
  vapply(labels, function(lbl) {
    if (is.na(lbl) || lbl == "") return(lbl)
    parts <- suppressWarnings(as.numeric(strsplit(lbl, "/", fixed = TRUE)[[1]]))
    if (length(parts) != length(kinds) || anyNA(parts)) return(lbl)
    if (all(parts >= thr)) "" else lbl
  }, character(1), USE.NAMES = FALSE)
}

# Joins neighboring synteny blocks of one contig pair (ref_id, contig) and
# strand whose query and reference gaps are both at most max_gap_bp, the
# reference gap taken in the direction the strand gives (a step back of up to
# max_gap_bp, as from a short tandem duplication, joins too).  Blocks are the
# pieces chaining leaves between indels and repeat insertions; at plot
# resolution their gaps cannot be seen, and drawn one by one most are too
# narrow to draw at all.  A block of another reference or strand spanning at
# least min_break_bp of query, with its midpoint past the run's last block,
# ends the run, so an insert from elsewhere is not drawn over.  A block that
# continues no open run starts one beside them (a repeat copy or duplicated
# stretch elsewhere on the reference), leaving them open.  Coordinates
# become the run's extent, union_bp the sum and identity the union_bp-weighted
# mean, n_blocks the number of blocks; when df has a block_bp column, it
# becomes the query bp the run's blocks cover (overlaps counted once).  Other
# columns come from the run's first block.  A run of several blocks gets
# q_anchors and r_anchors (list columns): the query and reference positions
# of its blocks' ends, which top_range() maps positions through.
merge_collinear_blocks <- function(df, max_gap_bp, min_break_bp = 0) {
  if (is.null(df) || nrow(df) < 2) return(df)
  df <- df[order(df$contig, df$qstart, df$qend), , drop = FALSE]
  n <- nrow(df)
  ctg <- as.character(df$contig); ref <- as.character(df$ref_id)
  strand <- as.character(df$strand)
  qs <- as.numeric(df$qstart); qe <- as.numeric(df$qend)
  rs <- as.numeric(df$ref_start); re <- as.numeric(df$ref_end)
  key <- paste(ref, strand, sep = "\x01")
  run <- integer(n)
  n_run <- 0L
  df$n_blocks <- 1L
  # Open runs of the current contig: run id, reference and strand, query end,
  # and the reference end the next block continues from.  One reference and
  # strand can have several open runs, so a block aligned elsewhere on the
  # same reference (a repeat copy) does not cut the run it lies in.
  open_id <- integer(0); open_k <- character(0)
  open_q <- numeric(0); open_r <- numeric(0)
  for (i in seq_len(n)) {
    if (i == 1 || ctg[i] != ctg[i - 1]) {
      open_id <- integer(0); open_k <- character(0)
      open_q <- numeric(0); open_r <- numeric(0)
    }
    k <- key[i]
    minus <- strand[i] == "-"
    # Runs the query has moved past can no longer be joined.
    shut <- open_q < qs[i] - max_gap_bp
    if (qe[i] - qs[i] >= min_break_bp) {
      mid <- (qs[i] + qe[i]) / 2
      shut <- shut | (open_k != k & open_q < mid)
    }
    open_id <- open_id[!shut]; open_k <- open_k[!shut]
    open_q <- open_q[!shut]; open_r <- open_r[!shut]
    target <- 0L
    same <- which(open_k == k)
    if (length(same) > 0) {
      q_gap <- qs[i] - open_q[same]
      r_gap <- if (minus) open_r[same] - re[i] else rs[i] - open_r[same]
      ok <- abs(q_gap) <= max_gap_bp & abs(r_gap) <= max_gap_bp
      if (any(ok)) target <- same[ok][which.min(abs(r_gap[ok]))]
    }
    if (target > 0L) {
      run[i] <- open_id[target]
      open_q[target] <- max(open_q[target], qe[i])
      open_r[target] <- if (minus) min(open_r[target], rs[i]) else max(open_r[target], re[i])
    } else {
      n_run <- n_run + 1L
      run[i] <- n_run
      open_id <- c(open_id, n_run); open_k <- c(open_k, k)
      open_q <- c(open_q, qe[i]); open_r <- c(open_r, if (minus) rs[i] else re[i])
    }
  }
  if (n_run == n) return(df)
  first <- !duplicated(run)
  out <- df[first, , drop = FALSE]
  bp <- as.numeric(df$union_bp)
  out$qstart <- as.vector(tapply(qs, run, min))
  out$qend <- as.vector(tapply(qe, run, max))
  out$ref_start <- as.vector(tapply(rs, run, min))
  out$ref_end <- as.vector(tapply(re, run, max))
  out$union_bp <- as.vector(tapply(bp, run, sum, na.rm = TRUE))
  members <- split(seq_len(n), run)
  if ("block_bp" %in% names(df))
    out$block_bp <- vapply(members, function(ix) {
      # Blocks are in query start order; overlapping ones are merged.
      covered <- 0; cs <- qs[ix[1]]; ce <- qe[ix[1]]
      for (j in ix[-1]) {
        if (qs[j] <= ce) { ce <- max(ce, qe[j]); next }
        covered <- covered + ce - cs; cs <- qs[j]; ce <- qe[j]
      }
      covered + ce - cs
    }, numeric(1), USE.NAMES = FALSE)
  if ("identity" %in% names(df)) {
    ident <- as.numeric(df$identity)
    w <- ifelse(is.na(bp) | bp <= 0, 1, bp)
    w[is.na(ident)] <- 0
    ident[is.na(ident)] <- 0
    w_sum <- as.vector(tapply(w, run, sum))
    out$identity <- ifelse(w_sum > 0,
                           as.vector(tapply(ident * w, run, sum)) / w_sum,
                           NA_real_)
  }
  if ("qspan_bp" %in% names(df)) out$qspan_bp <- out$qend - out$qstart
  out$n_blocks <- as.vector(tabulate(run, nbins = n_run))
  out$q_anchors <- I(lapply(members, function(ix)
    if (length(ix) < 2) NULL else as.vector(rbind(qs[ix], qe[ix]))))
  out$r_anchors <- I(lapply(members, function(ix)
    if (length(ix) < 2) NULL
    else if (strand[ix[1]] == "-") as.vector(rbind(re[ix], rs[ix]))
    else as.vector(rbind(rs[ix], re[ix]))))
  out
}

# The runs of merge_collinear_blocks() drawn as ribbons: those with at least
# min_bp aligned, at least min_density of their query extent.  Runs join
# across gaps of up to max_gap_bp, so short hits scattered over a repeat array
# or satellite region can make a run megabases wide with little aligned; the
# density floor leaves those out, while collinear runs of short blocks stay.
# With aligned = FALSE (protein mode, where union_bp is coding-exon bp) the
# query bp the run's blocks cover (block_bp) takes the place of aligned bp.
ribbon_runs <- function(df, max_gap_bp, min_bp, min_density = 0.2,
                        aligned = TRUE) {
  if (is.null(df) || nrow(df) == 0) return(df)
  if (!aligned) df$block_bp <- as.numeric(df$qend) - as.numeric(df$qstart)
  df <- merge_collinear_blocks(df, max_gap_bp, min_break_bp = min_bp)
  span <- as.numeric(df$qend) - as.numeric(df$qstart)
  bp <- as.numeric(if (aligned) df$union_bp else df$block_bp)
  df[which(bp >= min_bp & bp >= min_density * span), , drop = FALSE]
}

# Reference (top) range of the piece of a ribbon between fractions frac_s and
# frac_e of its query (bottom) span [r_start, r_end], within the ribbon's
# reference span [l_start, l_end].  With the anchors of a merged run
# (merge_collinear_blocks()), positions are mapped through the run's blocks,
# so a piece boundary lands where its block puts it rather than where the
# run's overall ratio of reference to query would; otherwise linearly,
# reversed on the - strand.  Returns c(start, end).
top_range <- function(frac_s, frac_e, l_start, l_end, r_start, r_end, strand,
                      q_anchors = NULL, r_anchors = NULL) {
  if (length(q_anchors) >= 2 && length(q_anchors) == length(r_anchors)) {
    p <- r_start + c(frac_s, frac_e) * (r_end - r_start)
    t <- stats::approx(q_anchors, r_anchors, xout = p, rule = 2,
                       ties = mean)$y
    t <- pmin(pmax(t, l_start), l_end)
    return(c(min(t), max(t)))
  }
  top_s <- if (strand == "-") 1 - frac_e else frac_s
  top_e <- if (strand == "-") 1 - frac_s else frac_e
  c(l_start + top_s * (l_end - l_start), l_start + top_e * (l_end - l_start))
}

# Adds the input names of pairwise contigs (orig_ref_id for the left assembly,
# orig_contig for the right) to pairwise macro_blocks, whose ref_id and contig
# are dnadis names (pairwise alignments read chrs.fasta.gz).  lookup has the
# columns assembly, contig (dnadis name) and original_name; names it lacks
# (scaffolds) are kept.
pairwise_input_names <- function(pw, lookup) {
  pw$orig_ref_id <- as.character(pw$ref_id)
  pw$orig_contig <- as.character(pw$contig)
  if (is.null(lookup) || nrow(lookup) == 0) return(pw)
  map <- setNames(as.character(lookup$original_name),
                  paste(lookup$assembly, lookup$contig, sep = "\x01"))
  left <- map[paste(pw$left_assembly, pw$ref_id, sep = "\x01")]
  right <- map[paste(pw$right_assembly, pw$contig, sep = "\x01")]
  pw$orig_ref_id <- ifelse(is.na(left), pw$orig_ref_id, unname(left))
  pw$orig_contig <- ifelse(is.na(right), pw$orig_contig, unname(right))
  pw
}

# Reference-origin segments of the query stretch [q_start, q_end) from
# intervals (qs, qe) of a contig aligned to reference chromosomes cid: in
# query order, consecutive intervals of one chromosome joined, each clipped to
# the stretch and to the end of the segment before it, after intervals at
# least half covered by a longer one of another chromosome are dropped.  The
# segments then cover the whole stretch: each reaches to the start of the
# next, the first from q_start and the last to q_end.  Returns list(qstart,
# qend, cid, total_bp), total_bp the aligned bp of each segment.
origin_segments <- function(qs, qe, cid, q_start, q_end) {
  cs <- pmax(qs, q_start); ce <- pmin(qe, q_end)
  keep <- ce > cs
  cs <- cs[keep]; ce <- ce[keep]; cid <- as.character(cid[keep])
  empty <- list(qstart = numeric(0), qend = numeric(0), cid = character(0),
                total_bp = numeric(0))
  if (length(cs) == 0) return(empty)
  # An interval at least half covered by a longer one of another chromosome
  # (a stretch aligned to both, e.g. a duplicated segment) gives way to it,
  # whichever starts first.
  len <- ce - cs
  covered <- vapply(seq_along(cs), function(i) {
    other <- cid != cid[i] & len > len[i]
    any(other) &&
      any(pmin(ce[other], ce[i]) - pmax(cs[other], cs[i]) >= 0.5 * len[i])
  }, logical(1))
  cs <- cs[!covered]; ce <- ce[!covered]; cid <- cid[!covered]
  ord <- order(cs, ce)
  cs <- cs[ord]; ce <- ce[ord]; cid <- cid[ord]
  s_qs <- numeric(0); s_qe <- numeric(0); s_cid <- character(0); s_bp <- numeric(0)
  for (i in seq_along(cs)) {
    n <- length(s_cid)
    if (n > 0 && s_cid[n] == cid[i]) {
      s_bp[n] <- s_bp[n] + max(0, ce[i] - max(cs[i], s_qe[n]))
      s_qe[n] <- max(s_qe[n], ce[i])
    } else {
      start <- if (n > 0) max(cs[i], s_qe[n]) else cs[i]
      if (ce[i] <= start) next
      s_qs <- c(s_qs, start); s_qe <- c(s_qe, ce[i]); s_cid <- c(s_cid, cid[i])
      s_bp <- c(s_bp, ce[i] - start)
    }
  }
  n <- length(s_cid)
  if (n == 0) return(empty)
  s_qs[1] <- q_start
  if (n > 1) s_qe[-n] <- s_qs[-1]
  s_qe[n] <- q_end
  list(qstart = s_qs, qend = s_qe, cid = s_cid, total_bp = s_bp)
}
