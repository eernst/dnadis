"""Checks on the R Markdown report templates and their shared R helpers."""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_DIR))  # refresh_reports.py lives at the repo root

REPORTS_DIR = REPO_DIR / "dnadis" / "output" / "reports"
TEMPLATES = sorted(REPORTS_DIR.glob("*.tmpl.Rmd"))

_CHUNK_RE = re.compile(r"^```\{r\s*(?P<header>[^}]*)\}\s*$(?P<body>.*?)^```\s*$",
                       re.MULTILINE | re.DOTALL)
_FIG_OPT_RE = re.compile(r"\b(?:fig\.(?:height|width)|out\.(?:height|width))\s*=\s*"
                         r"(?P<expr>[^,()]*(?:\([^()]*\))?[^,]*)")
_IDENT_RE = re.compile(r"(?<![\w.])([A-Za-z][\w.]*)\b(?!\s*\()")


def _chunks(text: str) -> list[tuple[str, str]]:
    return [(m.group("header"), m.group("body")) for m in _CHUNK_RE.finditer(text)]


@pytest.mark.parametrize("template", TEMPLATES, ids=lambda p: p.name)
def test_fig_option_variables_defined_in_unconditional_chunks(template):
    """knitr evaluates fig.* chunk options even when the chunk's eval is FALSE,
    so a variable used there must be assigned in a chunk that always runs."""
    chunks = _chunks(template.read_text())
    assert chunks, f"no R chunks parsed from {template.name}"

    always_assigned: set[str] = set()
    for header, body in chunks:
        if re.search(r"\beval\s*=", header):
            continue
        always_assigned.update(re.findall(r"^\s*([A-Za-z][\w.]*)\s*<-", body, re.MULTILINE))

    missing = []
    for header, _ in chunks:
        for m in _FIG_OPT_RE.finditer(header):
            for name in _IDENT_RE.findall(m.group("expr")):
                if name in {"TRUE", "FALSE", "NA", "NULL"}:
                    continue
                if name not in always_assigned:
                    label = header.split(",")[0].strip()
                    missing.append(f"{label}: {name}")
    assert not missing, (
        "chunk options use variables assigned only in conditional chunks: "
        + ", ".join(missing)
    )


def _r_packages_available() -> bool:
    if shutil.which("Rscript") is None:
        return False
    rc = subprocess.run(
        ["Rscript", "-e",
         "for (p in c('pacman', 'readr', 'dplyr')) "
         "if (!requireNamespace(p, quietly = TRUE)) quit(status = 1)"],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    ).returncode
    return rc == 0


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_read_dnadis_tsv_keeps_digit_only_names_as_character(tmp_path):
    """Name columns are character in every file, so per-assembly tables bind
    even when one file has only digit-only names (reference chromosomes
    named "1".."10") and another has "1_f1"-style names."""
    a = tmp_path / "a.contig_summary.tsv"
    b = tmp_path / "b.contig_summary.tsv"
    a.write_text(
        "contig\tassigned_ref_id\tassigned_subgenome\tlength\tredundancy_target\n"
        "1\t1\tNA\t1000\t9\n"
        "ptg000002l\tNA\tNA\t200\t3\n"
    )
    b.write_text(
        "contig\tassigned_ref_id\tassigned_subgenome\tlength\tredundancy_target\n"
        "1_f1\t1\tNA\t800\t\n"
        "ptg000005l\tNA\tNA\t300\t1_f1\n"
    )
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
a <- read_dnadis_tsv("{a}")
b <- read_dnadis_tsv("{b}",
                     col_types = cols(assigned_subgenome = col_character(),
                                      length = col_integer()))
stopifnot(is.character(a$contig), is.character(a$assigned_ref_id),
          is.character(a$redundancy_target), is.character(b$redundancy_target),
          is.numeric(a$length), is.integer(b$length))
df <- dplyr::bind_rows(a, b)
stopifnot(identical(df$redundancy_target, c("9", "3", NA, "1_f1")),
          identical(df$contig, c("1", "ptg000002l", "1_f1", "ptg000005l")))
cat("OK\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "OK" in proc.stdout


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_read_dnadis_tsv_binds_misjoin_columns_across_assemblies(tmp_path):
    """A fusion with one break in one assembly and two in another: the
    misjoin_* columns are character in both, so the comparison report can
    bind every assembly's rearrangements.tsv."""
    cols = "contig\trearrangement_type\tjunction_pos\tmisjoin_break_pos\tmisjoin_reads_split\n"
    a = tmp_path / "a.rearrangements.tsv"
    b = tmp_path / "b.rearrangements.tsv"
    a.write_text(cols + "c1\tfusion\t13566053\t13190989\t2\n")
    b.write_text(cols + "c2\tinversion\t\t\t\n" + "c3\tfusion\t3034215\t2700414;2707927\t1;NA\n")
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
df <- dplyr::bind_rows(read_dnadis_tsv("{a}"), read_dnadis_tsv("{b}"))
stopifnot(identical(df$misjoin_break_pos, c("13190989", NA, "2700414;2707927")),
          is.double(df$junction_pos), identical(df$misjoin_reads_split, c("2", NA, "1;NA")))
cat("OK\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "OK" in proc.stdout


def _contiguity_cases():
    """(ref_id, [(contig, ref_copy, has_5p, has_3p, n_gaps[, ref_piece]), ...])
    for each state rule."""
    return [
        ("chr1", [("t2t", 1, True, True, 0)]),
        ("chr2", [("one", 1, True, False, 0)]),
        ("chr3", [("p", 1, True, False, 0), ("q", 1, False, True, 0)]),
        ("chr4", [("h1", 1, True, True, 0), ("h2", 2, True, True, 0)]),
        ("chr5", [("h1b", 1, True, True, 0), ("h2a", 2, False, False, 0), ("h2b", 2, True, False, 0)]),
        ("chr6", [("t2t6", 1, True, True, 0), ("unplaced", None, False, False, 0)]),
        ("chr7", [("u1", None, False, False, 0), ("u2", None, True, True, 0)]),
        # Scaffold gaps: telomere-to-telomere with gaps is "gapped"; a gapped
        # contig without both telomeres stays "single"; the least contiguous
        # copy sets the state.
        ("chr8", [("gapped", 1, True, True, 3)]),
        ("chr9", [("gap_single", 1, True, False, 2)]),
        ("chr10", [("t2t10", 1, True, True, 0), ("gapped10", 2, True, True, 1)]),
        ("chr11", [("gapped11", 1, True, True, 1), ("one11", 2, False, False, 0)]),
        # Fission copies: pieces with telomeres at both ends are complete
        # (T2T, gapped when a piece has gaps); a fission copy with a further
        # telomere-less piece is split.  A homeolog beside it is another copy.
        ("chr12", [("p1", 1, True, True, 0, 1), ("p2", 1, True, True, 0, 2)]),
        ("chr13", [("p1", 1, True, True, 0, 1), ("p2", 1, True, True, 2, 2)]),
        ("chr14", [("p1", 1, True, True, 0, 1), ("p2", 1, True, True, 0, 2),
                   ("frag", 1, False, False, 0)]),
        ("chr15", [("p1", 1, True, True, 0, 1), ("p2", 1, True, True, 0, 2),
                   ("h", 2, True, True, 0)]),
        # Collapsed copies (_COLLAPSED_BP): a copy is collapsed when at least
        # half its length is at collapsed depth, summed over its pieces.
        ("chr16", [("c", 1, True, True, 0)]),
        ("chr17", [("c", 1, True, True, 0), ("s", 2, True, True, 0)]),
        ("chr18", [("a", 1, True, False, 0), ("b", 1, False, True, 0)]),
        ("chr19", [("a", 1, True, False, 0), ("b", 1, False, True, 0)]),
    ]


# collapsed_bp of the 1 Mb test contigs; the others have none.
_COLLAPSED_BP = {
    "chr16_c": 600_000,
    "chr17_c": 900_000, "chr17_s": 200_000,
    "chr18_a": 800_000, "chr18_b": 100_000,
    "chr19_a": 900_000, "chr19_b": 300_000,
}


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_contiguity_state_python_and_r_agree(tmp_path):
    """comparison.py and common.R compute the same per-chromosome state,
    copy count, telomere flag and collapsed-copy count from the same contigs."""
    from dnadis.models import ContigClassification
    from dnadis.analysis.copy_number import n_collapsed_copies as _n_collapsed_copies
    from dnadis.output.comparison import _chrom_contiguity_state

    rows = ["contig\toriginal_name\tclassification\tassigned_ref_id\tlength\t"
            "ref_copy\tref_piece\thas_5p_telomere\thas_3p_telomere\tn_gaps\tcollapsed_bp"]
    expected = {}
    for ref_id, contigs in _contiguity_cases():
        clfs = []
        for name, copy, t5, t3, gaps, *piece in contigs:
            piece = piece[0] if piece else None
            name = f"{ref_id}_{name}"
            c = ContigClassification(
                original_name=name, new_name=name, classification="chrom_assigned",
                reversed=False, cobiont_taxid=None, cobiont_sci=None,
                assigned_ref_id=ref_id, ref_gene_proportion=None, contig_len=1_000_000,
            )
            c.ref_copy, c.has_5p_telomere, c.has_3p_telomere = copy, t5, t3
            c.n_gaps, c.ref_piece = gaps, piece
            c.collapsed_bp = _COLLAPSED_BP.get(name)
            clfs.append(c)
            yn = lambda v: "yes" if v else "no"
            rows.append(f"{name}\t{name}\tchrom_assigned\t{ref_id}\t1000000\t"
                        f"{'' if copy is None else copy}\t{'' if piece is None else piece}\t"
                        f"{yn(t5)}\t{yn(t3)}\t{gaps}\t{_COLLAPSED_BP.get(name, '')}")
        state, n_copies = _chrom_contiguity_state(clfs, 0)
        both = any(c.has_5p_telomere and c.has_3p_telomere for c in clfs)
        expected[ref_id] = (f"{state}|{n_copies}|{'TRUE' if both else 'FALSE'}"
                            f"|{_n_collapsed_copies(clfs)}")
    summary = tmp_path / "x.contig_summary.tsv"
    summary.write_text("\n".join(rows) + "\n")
    refs = tmp_path / "ref_lengths.tsv"
    refs.write_text("ref_id\tref_len\n" + "".join(
        f"{r}\t5000000\n" for r, _ in _contiguity_cases()))

    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
s <- read_dnadis_tsv("{summary}")
r <- read_dnadis_tsv("{refs}")
ct <- compute_chrom_contiguity(s, r)
cat(paste0(ct$ref_id, "=", ct$state, "|", ct$n_copies, "|", ct$both_telo, "|",
           ct$n_collapsed), sep = "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    got = dict(line.split("=", 1) for line in proc.stdout.split())
    assert got == expected
    assert expected["chr8"].startswith("gapped|") and expected["chr9"].startswith("single|")
    assert expected["chr10"].startswith("gapped|") and expected["chr11"].startswith("single|")
    assert expected["chr12"] == "T2T|1|TRUE|0" and expected["chr13"].startswith("gapped|1|")
    assert expected["chr14"].startswith("split|1|") and expected["chr15"] == "T2T|2|TRUE|0"
    assert expected["chr16"] == "T2T|1|TRUE|1" and expected["chr17"] == "T2T|2|TRUE|1"
    assert expected["chr18"].endswith("|0") and expected["chr19"].endswith("|1")


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_rdna_array_split_python_and_r_agree(tmp_path):
    """comparison.py:rdna_array_bp() (comparison_summary rdna_chr_bp /
    rdna_other_bp) and common.R rdna_arrays_on_chr() (the reports' array
    tables and counts) split the arrays the same way, per assembly when the
    tables hold several, from the same chromosome classes."""
    from dnadis.models import ContigClassification, RdnaArray
    from dnadis.output.comparison import CHROMOSOMAL_CLASSES, rdna_array_bp
    from dnadis.output.tsv_output import write_rdna_arrays_tsv

    # The same original names in two assemblies, classified differently
    classes = {
        "a1": {"ctg1": "chrom_assigned", "ctg2": "chrom_fragment", "ctg3": "rDNA",
               "ctg4": "unplaced"},
        "a2": {"ctg1": "chrom_assigned", "ctg2": "rDNA", "ctg3": "rDNA",
               "ctg4": "chrom_fragment"},
    }
    spans = [("ctg1", 100, 2_100), ("ctg2", 0, 3_000), ("ctg3", 50, 450),
             ("ctg4", 10, 70), ("ctg9", 0, 5)]  # ctg9: in no contig summary
    expected, arrays_paths, summary_rows = {}, [], ["assembly\tcontig\toriginal_name\tclassification"]
    for asm, by_name in classes.items():
        clfs = [ContigClassification(
            original_name=n, new_name=f"{asm}_{n}", classification=c, reversed=False,
            cobiont_taxid=None, cobiont_sci=None, assigned_ref_id=None,
            ref_gene_proportion=None, contig_len=10_000) for n, c in by_name.items()]
        summary_rows += [f"{asm}\t{asm}_{n}\t{n}\t{c}" for n, c in by_name.items()]
        arrays = [RdnaArray(array_id=f"array_{i}", contig=n, start=s0, end=e0, strand="+",
                            loci=[], n_total=1, n_full=1, n_partial=0, n_fragment=0,
                            identity_median=0.99, identity_min=0.99, identity_max=0.99)
                  for i, (n, s0, e0) in enumerate(spans, 1)]
        path = tmp_path / f"{asm}.rdna_arrays.tsv"
        write_rdna_arrays_tsv(path, arrays, {c.original_name: c.classification for c in clfs})
        arrays_paths.append((asm, path))
        expected[asm] = "{}|{}".format(*rdna_array_bp(arrays, clfs))
    summary = tmp_path / "all.contig_summary.tsv"
    summary.write_text("\n".join(summary_rows) + "\n")

    reads = "\n".join(f'a <- read_dnadis_tsv("{path}"); a$assembly <- "{asm}"; '
                      f'arr[["{asm}"]] <- a' for asm, path in arrays_paths)
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
cat(paste0("classes=", paste(chromosomal_classes, collapse = ",")), sep = "\\n")
s <- read_dnadis_tsv("{summary}")
arr <- list()
{reads}
all <- rdna_arrays_on_chr(bind_rows(arr), s)
for (asm in unique(all$assembly)) {{
  d <- all[all$assembly == asm, ]
  cat(paste0(asm, "=", sum(d$span_bp[d$on_chr]), "|", sum(d$span_bp[!d$on_chr])), sep = "\\n")
}}
# One assembly's tables, without an assembly column (the assembly report)
one <- rdna_arrays_on_chr(select(arr[["a2"]], -assembly), filter(s, assembly == "a2") %>% select(-assembly))
cat(paste0("single=", sum(one$span_bp[one$on_chr]), "|", sum(one$span_bp[!one$on_chr])), sep = "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    got = dict(line.split("=", 1) for line in proc.stdout.split())
    assert got.pop("classes") == ",".join(CHROMOSOMAL_CLASSES)
    assert got.pop("single") == expected["a2"]
    assert got == expected
    assert expected == {"a1": "5000|465", "a2": "2060|3405"}


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_compute_chrom_contiguity_names_missing_columns(tmp_path):
    """A contig summary from a different dnadis version stops with a message
    naming the missing column and the fix, instead of a silent fallback."""
    summary = tmp_path / "x.contig_summary.tsv"
    summary.write_text("contig\toriginal_name\tclassification\tassigned_ref_id\tlength\t"
                       "has_5p_telomere\thas_3p_telomere\n"
                       "a\ta\tchrom_assigned\tchr1\t10\tyes\tno\n")
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
s <- read_dnadis_tsv("{summary}")
compute_chrom_contiguity(s, tibble::tibble(ref_id = "chr1", ref_len = 10))
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode != 0
    assert "ref_copy" in proc.stderr and "Rerun dnadis" in proc.stderr


def test_generated_report_inlines_common_r():
    """Generated .Rmd files carry the helpers instead of sourcing common.R."""
    from dnadis.output.plotting import inline_common_r

    for template in TEMPLATES:
        text = template.read_text()
        assert 'source("__COMMON_R__")' in text
        filled = inline_common_r(text)
        assert "__COMMON_R__" not in filled
        assert "compute_chrom_contiguity <- function" in filled


def test_html_plots_are_drawn_at_the_content_width():
    """Plot text matches the table text only when the HTML plots are drawn
    as wide as the content column (common.css) at 96 px per inch."""
    common_r = (REPORTS_DIR / "common.R").read_text()
    content_px = int(re.search(r"^report_content_px <- (\d+)$", common_r, re.M).group(1))
    assert re.search(r"^html_plot_width_in <- report_content_px / 96$", common_r, re.M)
    css = (REPORTS_DIR / "common.css").read_text()
    assert re.search(rf"max-width: calc\(\({content_px}px \+ 70px\) / 0\.75\)", css)
    assert re.search(r"^girafe_styled <- function\(ggobj, width_svg = html_plot_width_in,",
                     common_r, re.M)
    table_px = int(re.search(r"^table_font_px <- (\d+)$", common_r, re.M).group(1))
    assert re.search(rf"\.gt_table {{ font-size: {table_px}px !important; }}", css)
    for template in TEMPLATES:
        text = template.read_text()
        # A plot of another width is drawn at that width (natural_size), as a
        # share of the content column, so its points are CSS points too.
        for call in re.findall(r"girafe_styled\((.*?)\)\s*$", text, re.M | re.S):
            width = re.search(r"width_svg\s*=\s*([^,)\s]+)", call)
            if width and width.group(1) != "html_plot_width_in":
                assert re.search(r"natural_size\s*=\s*TRUE", call), (template.name, call[:80])
        text_no_styled = re.sub(r"girafe_styled\((.*?)\)\s*$", "", text, flags=re.M | re.S)
        widths = re.findall(r"width_svg\s*=\s*([^,)\s]+)", text_no_styled)
        assert set(widths) <= {"html_plot_width_in"}, (template.name, widths)
        # Direct girafe() calls take ggiraph's default width unless given one.
        for call in re.findall(r"ggiraph::girafe\((.*?)\)\s*$", text, re.M | re.S):
            assert "width_svg" in call, (template.name, call[:80])


def test_templates_declare_output_schema():
    import refresh_reports

    for template in TEMPLATES:
        assert refresh_reports.output_schema(template.read_text()) >= 1, template.name


@pytest.mark.parametrize("template", TEMPLATES, ids=lambda p: p.name)
def test_cli_flags_in_html_text_escape_their_dashes(template):
    """Pandoc's smart punctuation turns ``--flag`` in report text into an en
    dash, even inside ``<code>``; flags have to be written ``&#45;&#45;``."""
    assert "<code>--" not in template.read_text()


def test_busco_tables_split_chromosome_length_from_other():
    """The BUSCO tables name the compleasm subsets after what they hold:
    chromosome-length contigs and all other contigs."""
    for name in ("assembly_report.tmpl.Rmd", "comparison_report.tmpl.Rmd"):
        text = (REPORTS_DIR / name).read_text()
        assert "Non-chromosomes" not in text
        assert "<b>Chromosome-length</b>" in text
    assert 'Dataset = "Chromosome-length"' in (REPORTS_DIR / "assembly_report.tmpl.Rmd").read_text()
    assert 'tab_spanner(label = "Chromosome-length"' in (REPORTS_DIR / "comparison_report.tmpl.Rmd").read_text()


def test_refresh_skips_reports_with_older_outputs(tmp_path, capsys):
    """A report generated before the template's output schema is left alone."""
    import refresh_reports

    template_dir = tmp_path / "templates"
    template_dir.mkdir()
    (template_dir / "assembly_report.tmpl.Rmd").write_text(
        "params:\n  summary_tsv: \"__SUMMARY__\"\n  output_schema: 2\n")
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    old = run_dir / "asm.assembly_report.Rmd"
    old_text = "params:\n  summary_tsv: \"/x/asm.contig_summary.tsv\"\n  output_schema: 1\n"
    old.write_text(old_text)

    result = refresh_reports.refresh_script(
        "assembly_report", old, template_dir, run_dir / "asm")
    assert result is None
    assert old.read_text() == old_text
    assert "Rerun dnadis" in capsys.readouterr().err

    old.write_text(old_text.replace("output_schema: 1", "output_schema: 2"))
    assert refresh_reports.refresh_script(
        "assembly_report", old, template_dir, run_dir / "asm") is not None


def test_refresh_prefers_current_agp_name(tmp_path):
    """With both AGP names in the folder, refresh uses the current one."""
    import refresh_reports

    prefix = tmp_path / "asm" / "asm"
    prefix.parent.mkdir()
    for sfx in (".chrs.scaffolds.agp", ".scaffolded.agp"):
        Path(str(prefix) + sfx).write_text("")
    template = 'params:\n  agp_tsv: "__AGP__"\n'
    values = refresh_reports.build_placeholder_values(
        "assembly_report", prefix, template, template)
    assert values["__AGP__"].endswith("asm.chrs.scaffolds.agp")

    Path(str(prefix) + ".chrs.scaffolds.agp").unlink()
    values = refresh_reports.build_placeholder_values(
        "assembly_report", prefix, template, template)
    assert values["__AGP__"].endswith("asm.scaffolded.agp")


def test_refresh_finds_reference_compleasm(tmp_path):
    """Both reports find the reference BUSCO baseline in the run's reference/."""
    import refresh_reports

    template = 'params:\n  reference_compleasm_tsv: "__REF_COMPLEASM__"\n'
    asm_prefix = tmp_path / "asm" / "asm"
    asm_prefix.parent.mkdir()
    cmp_prefix = tmp_path / "cmp"
    for prefix in (asm_prefix, cmp_prefix):
        values = refresh_reports.build_placeholder_values(
            "assembly_report", prefix, template, "params:\n")
        assert values["__REF_COMPLEASM__"] == ""  # older run: no reference row
    tsv = tmp_path / "reference" / "reference.compleasm_summary.tsv"
    tsv.parent.mkdir()
    tsv.write_text("")
    for prefix in (asm_prefix, cmp_prefix):
        values = refresh_reports.build_placeholder_values(
            "assembly_report", prefix, template, "params:\n")
        assert values["__REF_COMPLEASM__"].endswith("reference/reference.compleasm_summary.tsv")


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_read_reference_compleasm(tmp_path):
    """The shared R reader takes the TSV the pipeline writes."""
    from dnadis.detection.compleasm import write_reference_compleasm_tsv
    from dnadis.models import CompleasmResult

    def res(s):
        return CompleasmResult(
            lineage="poales_odb10", n_total=10, n_single=s, n_duplicated=1,
            n_fragmented=0, n_interspersed=0, n_missing=9 - s,
            pct_single=10.0 * s, pct_duplicated=10.0, pct_fragmented=0.0,
            pct_interspersed=0.0, pct_missing=10.0 * (9 - s),
            summary_path=tmp_path / "summary.txt")

    tsv = tmp_path / "ref.tsv"
    write_reference_compleasm_tsv(tsv, "sorghum reference v1", res(8), None)
    script = f"""
suppressMessages({{library(dplyr); source("{REPORTS_DIR / 'common.R'}")}})
r <- read_reference_compleasm("{tsv}")
stopifnot(r$reference == "sorghum reference v1", r$lineage == "poales_odb10",
          r$chrs_S == 80, r$chrs_N == 10, is.na(r$non_S))
stopifnot(is.null(read_reference_compleasm("")),
          is.null(read_reference_compleasm("{tmp_path / 'missing.tsv'}")))
"""
    res_ = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True)
    assert res_.returncode == 0, res_.stderr


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_species_tree_support_labels_follow_iqtree_command(tmp_path):
    """The comparison report reads which supports IQ-TREE computed from
    species_tree.cmd: SH-aLRT/UFBoot by default, SH-aLRT only with --fast.
    Strong-support labels are hidden only under the joint SH-aLRT/UFBoot rule."""
    full = tmp_path / "full.treefile"
    (tmp_path / "full.cmd").write_text("iqtree3 -s x --prefix full --mset LG -B 1000 --alrt 1000\n")
    fast = tmp_path / "fast.treefile"
    (tmp_path / "fast.cmd").write_text("iqtree3 -s x --prefix fast -m JTT+F+R4 --fast --alrt 1000\n")
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
k_full <- iqtree_support_kinds(iqtree_cmd_tokens("{full}"))
k_fast <- iqtree_support_kinds(iqtree_cmd_tokens("{fast}"))
k_none <- iqtree_support_kinds(iqtree_cmd_tokens("{tmp_path / 'missing.treefile'}"))
stopifnot(identical(k_full, c("SH-aLRT", "UFBoot")), identical(k_fast, "SH-aLRT"),
          identical(k_none, c("SH-aLRT", "UFBoot")))
lbl <- c("", "100/100", "79/100", "95.5", "60", "Root")
stopifnot(identical(hide_strong_supports(lbl, k_full), c("", "", "79/100", "95.5", "60", "Root")))
stopifnot(identical(hide_strong_supports(lbl, k_fast), lbl))
stopifnot(identical(hide_strong_supports(lbl, character(0)), lbl))
# Without a .treefile suffix there is no record to read (not the tree itself).
stopifnot(is.null(iqtree_cmd_tokens("{tmp_path / 'full.cmd'}")))
cat("OK\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert "OK" in proc.stdout


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_chrom_sort_key_places_sex_chromosomes_after_autosomes():
    """Sex chromosomes sort after the numbered ones (not as NA, which dropped
    them from the plots); in a chrII-style reference chrV and chrX are
    chromosome numbers and sort with the other names."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
ids <- c("chr10", "chrY", "chr2", "chrX", "chrUn_a", "chr1")
cat(ids[order(chrom_sort_key(ids))], "\\n")
cat(chrom_axis_label(c("chrX", "chr1")), "\\n")
roman <- c("chrX", "chrII", "chrV", "chrI")
cat(roman[order(chrom_sort_key(roman))], "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = proc.stdout.splitlines()
    assert lines[0].split() == ["chr1", "chr2", "chr10", "chrX", "chrY", "chrUn_a"]
    assert lines[1].split() == ["X", "1"]
    assert lines[2].split() == ["chrI", "chrII", "chrV", "chrX"]


@pytest.mark.parametrize("template", ["assembly_report.tmpl.Rmd", "comparison_report.tmpl.Rmd"])
def test_templates_order_chromosomes_with_chrom_sort_key(template):
    """Chromosome order comes from chrom_sort_key(), not from the digits in a
    name: names without digits (chrX, chrY) got NA there and were dropped
    from plots or labelled NA."""
    text = (REPORTS_DIR / template).read_text()
    digit_keys = re.findall(
        r"str_extract\((?:ref_id|chrom_id|assigned_ref_id|assigned_chrom_id|unique_chroms|chrom_label)"
        r",\s*\"\\\\d\+\"\)", text)
    assert not digit_keys
    assert "as.numeric(chrom_label)" not in text


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_sex_chromosomes_form_their_own_group_beside_subgenomes():
    """In a reference with subgenomes, chrX/chrY (no subgenome) form one
    group named by their letters, coloured, after the subgenomes; organelles
    get none."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
rl <- tibble::tibble(
  ref_id = c("chr1A", "chr1B", "chrX", "chrY", "chrM"),
  chrom_id = c("chr1", "chr1", "chrX", "chrY", "chrM"),
  subgenome = c("A", "B", NA, NA, NA),
  kind = c("nuclear", "nuclear", "nuclear", "nuclear", "organelle"))
sg <- setup_subgenomes(rl)
cat(sg$ref_sg_group, "\\n")
cat(sg$sg_group_levels, "\\n")
cat(!is.na(sg$sg_cols_dark[["XY"]]), "\\n")
cat(sg_group_title(c("A", "XY", "Other"), sg$sg_levels), sep = "|")
cat("\\n")
rl1 <- rl[c(1, 3, 5), ]
cat(setup_subgenomes(rl1)$ref_sg_group, "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = proc.stdout.splitlines()
    assert lines[0].split() == ["A", "B", "XY", "XY", "NA"]
    assert lines[1].split() == ["A", "B", "XY"]
    assert lines[2].strip() == "TRUE"
    assert lines[3] == "Subgenome A|Sex chromosomes (XY)|Other chromosomes"
    # One subgenome only: no subgenome layout, every sequence in one group
    assert lines[4].split() == ["G", "G", "G"]


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_organelle_ref_ids_include_species_tagged_organelles():
    """Organelle sequences come from `kind`, so species-tagged ones (chrC_P)
    are found; older tables without `kind` fall back to the plain names."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
rl <- tibble::tibble(
  ref_id = c("chr1A", "chrC_P", "chrM_P", "chrX", "chrM"),
  kind = c("nuclear", "organelle", "organelle", "nuclear", "organelle"))
cat(organelle_ref_ids(rl), "\\n")
cat(organelle_ref_ids(rl[, "ref_id"]), "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = proc.stdout.splitlines()
    assert lines[0].split() == ["chrC_P", "chrM_P", "chrM"]
    assert lines[1].split() == ["chrM"]


_MEDIAN_DEPTH_PLOTS = ["p_class_depth", "p_chrom_depth"]  # assembly report


def test_assembly_depth_plots_use_median_depth():
    """Per-contig depth plots map each contig's median window depth: a mean is
    pulled up by collapsed repeats (a plastid insertion taking every plastome
    read, a collapsed NOR), which makes assemblies that leave those sequences out
    look deeper."""
    text = (REPORTS_DIR / "assembly_report.tmpl.Rmd").read_text()
    for plot in _MEDIAN_DEPTH_PLOTS:
        m = re.search(rf"^\s*{plot}\s*<-\s*ggplot\((?P<args>[^\n]*)", text, re.MULTILINE)
        assert m, f"{plot} not found"
        assert re.search(r"\bx\s*=\s*depth_median\b", m.group("args")), (
            f"{plot} does not map x = depth_median: {m.group('args')}")


def test_comparison_depth_plot_uses_window_depths():
    """The comparison report's Read Depth plot draws the window-depth histogram
    of the chromosome contigs, not a density of a few per-chromosome values."""
    text = (REPORTS_DIR / "comparison_report.tmpl.Rmd").read_text()
    chunk = next(body for header, body in _chunks(text) if header.startswith("depth_section"))
    assert "params$depth_hist_tsv" in chunk
    assert "geom_density_ridges" not in chunk
    for name in ("assembly_report.tmpl.Rmd", "comparison_report.tmpl.Rmd"):
        assert not re.search(r"aes\(\s*x\s*=\s*depth_mean\b",
                             (REPORTS_DIR / name).read_text()), f"{name} plots depth_mean"


def _r_has(*packages: str) -> bool:
    if not _r_packages_available():
        return False
    check = "; ".join(f"if (!requireNamespace('{p}', quietly = TRUE)) quit(status = 1)"
                      for p in packages)
    return subprocess.run(["Rscript", "-e", check], stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL).returncode == 0


@pytest.mark.skipif(not _r_has("ggplot2", "ggridges", "ggiraph", "colorspace"),
                    reason="Rscript with ggplot2/ggridges/ggiraph/colorspace not available")
def test_comparison_depth_section_runs(tmp_path):
    """Run the comparison report's Read Depth chunks on a histogram written by
    write_chromosome_depth_hist_tsv: the plot builds, labels the window size
    and the overflow cutoff, and the explanation follows the plot."""
    import gzip
    from types import SimpleNamespace
    sys.path.insert(0, str(REPO_DIR))
    from dnadis.output.comparison import write_chromosome_depth_hist_tsv

    results, summaries = [], []
    for name, depth in (("asmA", 30.0), ("asmB", 45.0)):
        bed = tmp_path / f"{name}.regions.bed.gz"
        with gzip.open(bed, "wt") as fh:
            for i in range(200):
                fh.write(f"chr1\t{i * 500}\t{(i + 1) * 500}\t{depth + (i % 7) - 3}\n")
            fh.write(f"chr2\t0\t500\t{depth * 50}\n")
        results.append(SimpleNamespace(
            assembly_name=name, depth_regions_bed=bed,
            classifications=[SimpleNamespace(original_name=c, classification="chrom_assigned")
                             for c in ("chr1", "chr2")]))
        summary = tmp_path / f"{name}.contig_summary.tsv"
        summary.write_text("contig\tclassification\tassigned_ref_id\tdepth_median\n"
                           f"chr1\tchrom_assigned\t1\t{depth}\n"
                           f"chr2\tchrom_assigned\t2\t{depth * 50}\n")
        summaries.append(summary)
    hist = tmp_path / "hist.tsv"
    assert write_chromosome_depth_hist_tsv(hist, results)

    text = (REPORTS_DIR / "comparison_report.tmpl.Rmd").read_text()
    bodies = {header.split(",")[0].strip(): body for header, body in _chunks(text)}
    section = bodies["depth_section"].replace(
        "girafe_styled(ggobj = p_depth, height_svg = ridge_h)",
        "invisible(ggplot2::ggplot_build(p_depth))")
    (tmp_path / "section.R").write_text(section)
    (tmp_path / "legend.R").write_text(bodies["depth_legend"])
    script = f"""
suppressMessages({{
  source("{REPORTS_DIR / 'common.R'}")
  pacman::p_load(ggridges, ggiraph, colorspace)
}})
params <- list(depth_hist_tsv = "{hist}")
asm_names <- c("asmA", "asmB")
all_summary_df <- dplyr::bind_rows(
  read_dnadis_tsv("{summaries[0]}") %>% mutate(assembly = "asmA"),
  read_dnadis_tsv("{summaries[1]}") %>% mutate(assembly = "asmB"))
ridge_h <- 3
source("{tmp_path / 'section.R'}")
stopifnot(depth_plotted, p_depth$labels$x == "Read depth of 500 bp windows on chromosome contigs")
stopifnot(all(grepl("^> [0-9]+\\\\.5x: ", stats$over_label)))
stopifnot(min(steps$x) == 0)
source("{tmp_path / 'legend.R'}")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=600)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert "Read depth of every 500 bp window" in proc.stdout
    assert "the same reads" in proc.stdout


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_pairwise_ribbons_keep_dnadis_names():
    """Pairwise macro_blocks already use dnadis names (chrs.fasta.gz), so the
    names that place ribbons stay as they are; the input names are only added
    for tooltips.  An input chr2 that dnadis named chr3 must not send a block
    of dnadis chr2 to chr3."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
pw <- data.frame(left_assembly = "a", right_assembly = "b",
                 ref_id = c("chr2", "chr3"), contig = c("chr2", "chr3"))
lookup <- data.frame(assembly = c("a", "a", "b", "b"),
                     contig = c("chr2", "chr3", "chr2", "chr3"),
                     original_name = c("chr2", "chr4", "chr3", "chr2"))
out <- pairwise_input_names(pw, lookup)
cat(out$ref_id, "\\n"); cat(out$contig, "\\n")
cat(out$orig_ref_id, "\\n"); cat(out$orig_contig, "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = [line.split() for line in proc.stdout.splitlines()]
    assert lines[0] == ["chr2", "chr3"]
    assert lines[1] == ["chr2", "chr3"]
    assert lines[2] == ["chr2", "chr4"]
    assert lines[3] == ["chr3", "chr2"]


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_merge_collinear_blocks():
    """Neighboring blocks of one contig pair and strand join when both gaps
    are within max_gap_bp and the reference runs in strand order; a block of
    another reference between them, a reference jump, a strand change or a
    new contig does not join, and a duplicated stretch inside a run or a
    repeat copy between its blocks leaves the run open."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
blk <- function(ref, ctg, qs, qe, rs, re, strand = "+", bp = qe - qs, id = 0.9)
  data.frame(ref_id = ref, contig = ctg, qstart = qs, qend = qe,
             ref_start = rs, ref_end = re, strand = strand, union_bp = bp,
             identity = id, qspan_bp = qe - qs)
show <- function(df) for (i in seq_len(nrow(df)))
  cat(df$ref_id[i], df$contig[i], df$strand[i],
      sprintf("%.0f", c(df$qstart[i], df$qend[i], df$ref_start[i], df$ref_end[i],
                        df$union_bp[i])),
      sprintf("%.3f", df$identity[i]), "\\n")
# Three + blocks with 10 kb gaps, then a reference jump of 5 Mb.
plus <- rbind(blk("r1", "c1", 0, 100e3, 0, 100e3, id = 0.9),
              blk("r1", "c1", 110e3, 200e3, 110e3, 200e3, id = 1.0),
              blk("r1", "c1", 210e3, 300e3, 205e3, 300e3, id = 0.9),
              blk("r1", "c1", 310e3, 400e3, 5.3e6, 5.4e6))
show(merge_collinear_blocks(plus, 50e3))
cat("--\\n")
# - strand: reference descends along the query.
minus <- rbind(blk("r1", "c2", 0, 100e3, 900e3, 1e6, "-"),
               blk("r1", "c2", 120e3, 200e3, 780e3, 880e3, "-"))
show(merge_collinear_blocks(minus, 50e3))
cat("--\\n")
# A 60 kb block of r2 between two r1 blocks ends the r1 run; a 5 kb one does
# not when min_break_bp is 50 kb.
ins <- rbind(blk("r1", "c3", 0, 100e3, 0, 100e3),
             blk("r2", "c3", 101e3, 161e3, 0, 60e3),
             blk("r1", "c3", 162e3, 200e3, 120e3, 158e3))
show(merge_collinear_blocks(ins, 100e3, 50e3))
cat("--\\n")
small <- rbind(blk("r1", "c4", 0, 100e3, 0, 100e3),
               blk("r2", "c4", 101e3, 106e3, 0, 5e3),
               blk("r1", "c4", 107e3, 200e3, 107e3, 200e3))
show(merge_collinear_blocks(small, 100e3, 50e3))
cat("--\\n")
# A strand change and a new contig start new runs.
strands <- rbind(blk("r1", "c5", 0, 100e3, 0, 100e3),
                 blk("r1", "c5", 110e3, 200e3, 110e3, 200e3, "-"),
                 blk("r1", "c6", 0, 100e3, 200e3, 300e3))
show(merge_collinear_blocks(strands, 50e3))
cat("--\\n")
# A duplicated stretch inside a run stays apart and the run goes on.
nested <- rbind(blk("r1", "c7", 0, 200e3, 0, 200e3),
                blk("r1", "c7", 20e3, 60e3, 5e6, 5.04e6),
                blk("r1", "c7", 210e3, 300e3, 210e3, 300e3))
show(merge_collinear_blocks(nested, 50e3))
cat("--\\n")
# A block starting inside the run but running past its end opens a new run,
# which the next block joins.
past <- rbind(blk("r1", "c8", 0, 1e6, 0, 1e6),
              blk("r1", "c8", 500e3, 1.5e6, 500e3, 1.5e6),
              blk("r1", "c8", 1.51e6, 2e6, 1.51e6, 2e6))
show(merge_collinear_blocks(past, 100e3))
cat("--\\n")
# A short hit elsewhere on the same reference (a repeat copy) between two
# blocks of a run does not cut it.
copy <- rbind(blk("r1", "c9", 0, 100e3, 0, 100e3),
              blk("r1", "c9", 105e3, 110e3, 5e6, 5.005e6),
              blk("r1", "c9", 115e3, 200e3, 115e3, 200e3))
show(merge_collinear_blocks(copy, 50e3))
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    groups = [[line.split() for line in g.strip().splitlines()]
              for g in proc.stdout.split("--")]
    plus, minus, ins, small, strands, nested, past, copy = groups
    assert plus == [["r1", "c1", "+", "0", "300000", "0", "300000", "280000", "0.932"],
                    ["r1", "c1", "+", "310000", "400000", "5300000", "5400000", "90000",
                     "0.900"]]
    assert minus == [["r1", "c2", "-", "0", "200000", "780000", "1000000", "180000", "0.900"]]
    assert [row[0] for row in ins] == ["r1", "r2", "r1"]
    assert [row[0] for row in small] == ["r1", "r2"]
    assert small[0][3:5] == ["0", "200000"]
    assert [(row[1], row[2]) for row in strands] == [("c5", "+"), ("c5", "-"), ("c6", "+")]
    assert [row[0] for row in nested] == ["r1", "r1"]
    assert nested[0][3:5] == ["0", "300000"]
    assert [row[3:5] for row in past] == [["0", "1000000"], ["500000", "2000000"]]
    assert [row[3:7] for row in copy] == [["0", "200000", "0", "200000"],
                                          ["105000", "110000", "5000000", "5005000"]]


def test_comparison_ribbons_use_block_extent_in_protein_mode():
    """Both ribbon_runs() calls of the comparison report pass aligned = FALSE
    when params$synteny_mode is "protein" (union_bp is coding-exon bp there),
    the value --synteny-mode gives it."""
    text = (REPORTS_DIR / "comparison_report.tmpl.Rmd").read_text()
    assert re.search(r'^\s+synteny_mode: "__SYNTENY_MODE__"$', text, re.M)
    assert 'ribbon_aligned <- params$synteny_mode != "protein"' in text
    calls = re.findall(r"ribbon_runs,[^)]*\)", text)
    assert len(calls) == 2
    assert all("aligned = ribbon_aligned" in c for c in calls)
    cli = (REPORTS_DIR.parents[1] / "cli.py").read_text()
    assert re.search(r'"--synteny-mode",\s*choices=\["protein", "nucleotide"\]', cli)


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_ribbon_runs_keep_dense_runs_of_short_blocks():
    """Ribbons are drawn for merged runs with at least min_bp aligned at a
    density of at least min_density: a collinear run of 30 kb blocks is kept,
    a lone 30 kb block and short hits scattered over 1 Mb (a repeat array)
    are not, and each run counts its blocks.  In protein mode the blocks'
    query extents take the place of aligned bp."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
blk <- function(ref, qs, qe, rs, re)
  data.frame(ref_id = ref, contig = "c1", qstart = qs, qend = qe,
             ref_start = rs, ref_end = re, strand = "+", union_bp = qe - qs,
             identity = 0.9, qspan_bp = qe - qs)
q <- c(0, 40e3, 80e3)
dense <- blk("r1", q, q + 30e3, q, q + 30e3)
lone <- blk("r2", 2e6, 2.03e6, 0, 30e3)
q <- seq(3e6, 4e6, by = 100e3)
sparse <- blk("r3", q, q + 5e3, q, q + 5e3)
r <- ribbon_runs(rbind(dense, lone, sparse), max_gap_bp = 200e3, min_bp = 50e3)
cat(r$ref_id, "\\n"); cat(sprintf("%.0f", c(r$qstart, r$qend, r$union_bp)), "\\n")
cat(r$n_blocks, "\\n")
# Protein mode: union_bp is exon bp (a tenth of each block here) and is not
# read; block extents keep the run of 30 kb blocks and a 60 kb chain, not
# the scattered hits, the lone block or six 30 kb chains stacked on one
# 40 kb stretch (covered once: 40 kb).
big <- blk("r4", 5e6, 5.06e6, 0, 60e3)
q <- 6e6 + c(0, 2e3, 4e3, 6e3, 8e3, 10e3)
stack <- blk("r5", q, q + 30e3, (0:5) * 35e3, (0:5) * 35e3 + 30e3)
pm <- rbind(dense, lone, sparse, big, stack)
pm$union_bp <- pm$union_bp / 10
r <- ribbon_runs(pm, max_gap_bp = 200e3, min_bp = 50e3, aligned = FALSE)
cat(r$ref_id, "\\n"); cat(sprintf("%.0f", c(r$union_bp, r$block_bp)), "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = [line.split() for line in proc.stdout.splitlines()]
    assert lines[0] == ["r1"]
    assert lines[1] == ["0", "110000", "90000"]
    assert lines[2] == ["3"]
    assert lines[3] == ["r1", "r4"]  # not r5: 40 kb covered, not 180 kb
    assert lines[4] == ["9000", "6000", "90000", "60000"]


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_top_range_maps_through_merged_blocks():
    """A piece boundary inside a merged run lands on the top where its block
    puts it: here the bottom carries a 400 kb insertion between two blocks,
    so the linear ratio over the whole run would put the start of the
    second block 167 kb off."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
blk <- function(qs, qe, rs, re, strand)
  data.frame(ref_id = "r1", contig = "c1", qstart = qs, qend = qe,
             ref_start = rs, ref_end = re, strand = strand, union_bp = qe - qs,
             identity = 0.9, qspan_bp = qe - qs)
p <- merge_collinear_blocks(rbind(blk(0, 1e6, 0, 1e6, "+"),
                                  blk(1.4e6, 2.4e6, 1e6, 2e6, "+")), 500e3)
f <- (1.4e6 - 0) / 2.4e6
cat(sprintf("%.0f", top_range(f, 1, 0, 2e6, 0, 2.4e6, "+",
                              p$q_anchors[[1]], p$r_anchors[[1]])), "\\n")
cat(sprintf("%.0f", top_range(f, 1, 0, 2e6, 0, 2.4e6, "+")), "\\n")
m <- merge_collinear_blocks(rbind(blk(0, 1e6, 1e6, 2e6, "-"),
                                  blk(1.4e6, 2.4e6, 0, 1e6, "-")), 500e3)
cat(sprintf("%.0f", top_range(f, 1, 0, 2e6, 0, 2.4e6, "-",
                              m$q_anchors[[1]], m$r_anchors[[1]])), "\\n")
cat(is.null(p$q_anchors[[1]]), "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = [line.split() for line in proc.stdout.splitlines()]
    assert lines[0] == ["1000000", "2000000"]
    assert lines[1] == ["1166667", "2000000"]
    assert lines[2] == ["0", "1000000"]
    assert lines[3] == ["FALSE"]


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_origin_segments_follow_query_order():
    """Reference-origin segments follow the query: hits of another chromosome
    at both ends of a stretch do not make one segment over all of it, the
    segments cover the stretch without overlapping, and a stretch mostly
    inside a longer one of another chromosome gives way to it."""
    script = f"""
suppressMessages(source("{REPORTS_DIR / 'common.R'}"))
s <- origin_segments(qs = c(0, 100, 400, 900), qe = c(100, 400, 900, 1000),
                     cid = c("chr6", "chr3", "chr3", "chr6"), 0, 1000)
cat(s$cid, "\\n"); cat(s$qstart, "\\n"); cat(s$qend, "\\n")
s <- origin_segments(qs = c(10, 300, 250), qe = c(200, 500, 280),
                     cid = c("chr3", "chr8", "chr3"), 0, 600)
cat(s$cid, "\\n"); cat(s$qstart, "\\n"); cat(s$qend, "\\n")
# A shorter stretch of another chromosome, mostly inside a longer one, gives
# way to it even when it starts first.
s <- origin_segments(qs = c(0, 10), qe = c(300, 1000), cid = c("chr6", "chr3"), 0, 1000)
cat(s$cid, "\\n"); cat(s$qstart, "\\n"); cat(s$qend, "\\n")
"""
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    lines = [line.split() for line in proc.stdout.splitlines()]
    assert lines[0] == ["chr6", "chr3", "chr6"]
    assert lines[1] == ["0", "100", "900"]
    assert lines[2] == ["100", "900", "1000"]
    assert lines[3] == ["chr3", "chr8"]
    assert lines[4] == ["0", "300"]
    assert lines[5] == ["300", "600"]
    assert lines[6] == ["chr3"]
    assert lines[7] == ["0"]
    assert lines[8] == ["1000"]


def test_comparison_sorts_by_ref_coverage_identity():
    """The identity sort reads comparison_summary.tsv's ref_coverage_identity
    (the same key as cli.py), falling back to mean_identity, instead of
    recomputing a chrom_assigned-only identity from the contig summaries."""
    text = (REPORTS_DIR / "comparison_report.tmpl.Rmd").read_text()
    start = text.index('if (params$assembly_sort_order == "identity"')
    block = text[start:text.index("asm_names <- c(intersect(", start)]
    assert "coalesce(as.numeric(ref_coverage_identity)" in block
    assert "as.numeric(mean_identity)" in block
    assert "all_summary_df" not in block


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_organelle_length_reads_the_circle_length():
    """A chrM contig with a constructed circle reports the circle's length;
    a cut unit its unit's; other contigs their own."""
    common = Path(__file__).resolve().parents[1] / "dnadis" / "output" / "reports" / "common.R"
    script = f"""
    suppressMessages(source("{common}"))
    x <- organelle_unit_length(c(900000, 160000, 50000),
                               c(NA, "1001-155000(+)", NA),
                               c("circle;len=600123;inputs=4", NA, ""))
    # a summary from before organelle_graph existed: no third argument
    y <- organelle_unit_length(c(900000, 160000), c(NA, "1001-155000(+)"))
    n <- circle_inputs(c("circle;len=600123;inputs=4;nodes=9", NA))
    cat(paste(sprintf("%.0f", c(x, y)), collapse = ","), "\n")
    cat(paste(n, collapse = ","))
    """
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    lengths, inputs = proc.stdout.strip().splitlines()[-2:]
    assert lengths.split()[0].split(",") == ["600123", "154000", "50000", "900000", "154000"]
    assert inputs.strip() == "4,NA"


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_assembly_heterozygosity_pools_contigs():
    """The assembly's heterozygosity is sites over callable bp of every
    sampled contig; a summary without the columns (an older run) has none."""
    common = Path(__file__).resolve().parents[1] / "dnadis" / "output" / "reports" / "common.R"
    script = f"""
    suppressMessages(source("{common}"))
    df <- tibble::tibble(heterozygosity = c(0.002, 0.001, NA),
                         het_callable_bp = c(1e6, 3e6, NA))
    cat(sprintf("%.6f", assembly_heterozygosity(df)), "\\n")
    cat(is.na(assembly_heterozygosity(tibble::tibble(length = 1))), "\\n")
    cat(paste(fmt_heterozygosity(c(0.00125, 1.2e-5, NA)), collapse = ","))
    """
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    pooled, missing, formatted = proc.stdout.strip().splitlines()[-3:]
    assert pooled.strip() == "0.001250"
    assert missing.strip() == "TRUE"
    assert formatted.strip() == "0.125%,0.00120%,\u2014"


@pytest.mark.skipif(not _r_packages_available(), reason="Rscript with readr/dplyr not available")
def test_sparse_heterozygosity_columns_are_read_as_numbers(tmp_path):
    """Heterozygosity is set on chromosome contigs only: among thousands of
    empty rows a type guessed from sampled rows would be logical."""
    common = Path(__file__).resolve().parents[1] / "dnadis" / "output" / "reports" / "common.R"
    tsv = tmp_path / "s.tsv"
    rows = ["contig\theterozygosity\thet_callable_bp"]
    rows += [f"c{i}\t\t" for i in range(5000)] + ["chr1\t0.00125\t400000"]
    tsv.write_text("\n".join(rows) + "\n")
    script = f"""
    suppressMessages(source("{common}"))
    df <- read_dnadis_tsv("{tsv}")
    cat(class(df$heterozygosity), sprintf("%.5f", assembly_heterozygosity(df)))
    """
    proc = subprocess.run(["Rscript", "-e", script], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip().splitlines()[-1] == "numeric 0.00125"


def test_assembly_heterozygosity_reaches_the_report(tmp_path, monkeypatch):
    """The run's heterozygosity fills the report's param; refreshing a report
    generated before the param existed leaves it empty."""
    import refresh_reports
    from dnadis.output import plotting

    monkeypatch.setattr(plotting, "_check_r_dependencies", lambda: True)
    monkeypatch.setattr(plotting, "_render_rmd", lambda *a, **k: True)
    prefix = tmp_path / "asm"
    tsvs = [tmp_path / f"{n}.tsv" for n in ("s", "r", "g", "e", "m")]
    for t in tsvs:
        t.write_text("")
    assert plotting.run_assembly_report(*tsvs, prefix, 1_000_000, "x", "nucleotide",
                                        heterozygosity=0.000512)
    generated = Path(str(prefix) + ".assembly_report.Rmd").read_text()
    assert 'heterozygosity: "0.000512"' in generated

    template = (REPORTS_DIR / "assembly_report.tmpl.Rmd").read_text()
    values = refresh_reports.build_placeholder_values(
        "assembly_report", prefix, template, generated, REPORTS_DIR)
    assert values["__HET__"] == "0.000512"
    older = generated.replace('  heterozygosity: "0.000512"\n', "")
    values = refresh_reports.build_placeholder_values(
        "assembly_report", prefix, template, older, REPORTS_DIR)
    assert values["__HET__"] == ""
