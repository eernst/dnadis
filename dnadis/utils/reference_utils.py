#!/usr/bin/env python3
"""
Reference utilities for dnadis.

Contains functions for reference ID normalization, GFF3 parsing, and PAF helpers.
"""
from __future__ import annotations

import functools
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

from dnadis.utils.io_utils import open_maybe_gzip
from dnadis.utils.logging_config import get_logger
from dnadis.utils.sequence_utils import read_fasta_lengths

logger = get_logger("reference_utils")


# ----------------------------
# Reference ID normalization
# ----------------------------
def normalize_ref_id(ref_id: str) -> str:
    """Normalize reference IDs to a lowercase 'chr' prefix when present.

    Handles various case patterns: Chr1 -> chr1, CHR1 -> chr1, etc.
    IDs already starting with lowercase 'chr' are unchanged.
    """
    if len(ref_id) >= 3 and ref_id[:3].upper() == "CHR" and not ref_id.startswith("chr"):
        return "chr" + ref_id[3:]
    return ref_id


# Nuclear chromosomes:
#   chr1            (single-set reference; no suffix)
#   chr1A, chr1P... (multi-set reference; suffix is any A-Z)
_NUCLEAR_SINGLE_RE = re.compile(r"^(?P<chrom>chr\d+)$")
_NUCLEAR_RE = re.compile(r"^(?P<chrom>chr\d+)(?P<sg>[A-Z])$")

# Organelles (plant convention).  Names recognised as organelle sequences
# (case-insensitive), listed in the README.  A species tag may follow (see
# parse_organelle_id); bare "C"/"M" count only in references whose nuclear
# chromosomes are numbered 1..n or I, II, III...
_ORGANELLE = {"chrC", "chrM"}
_ORGANELLE_ALIASES = {
    "chrC": {"chrc", "chrpt", "pt", "cpdna", "ptdna", "plastid",
             "plastome", "chloroplast", "chrchloroplast", "chrplastid"},
    "chrM": {"chrm", "chrmt", "mt", "mtdna", "mito", "mitochondrion",
             "mitochondria", "mitochondrial", "mitogenome", "chrmitochondrion",
             "chrmito"},
}
_BARE_ORGANELLE = {"C": "chrC", "M": "chrM"}
# Organelle named in a FASTA description (NCBI style)
_DESC_ORGANELLE = (
    ("chrC", re.compile(r"\b(chloroplast|plastid)\b", re.IGNORECASE)),
    ("chrM", re.compile(r"\bmitochondri(on|al|a)\b", re.IGNORECASE)),
)
_DESC_COMPLETE = re.compile(r"\bcomplete\s+(genome|sequence)\b", re.IGNORECASE)
_ROMAN_RE = re.compile(r"^[IVXLC]+$")
_NUMBERED_RE = re.compile(r"^\d+$")

# Reference naming presets (tried in order when pattern not provided)
_REF_ID_PATTERNS = [
    re.compile(r"^(?P<chrom>chr\d+)(?P<sg>[A-Z])$", re.IGNORECASE),
    re.compile(r"^(?P<chrom>chr\d+)(?P<sg>At|Dt)$", re.IGNORECASE),
    re.compile(r"^(?P<chrom>chr\d+)$", re.IGNORECASE),
]
# Sex chromosomes (XY, ZW, UV systems), appended to the presets above.  The
# chr prefix is required: a bare X is Roman 10 in references numbered
# I, II, III...  configure_sex_chromosomes() narrows the letters to the
# reference at hand.
_SEX_CHROM_LETTERS_ALL = "XYZWUV"
_sex_chrom_letters = _SEX_CHROM_LETTERS_ALL
# chr-prefixed Roman numerals of two or more letters (chrII, chrIV, chrXVI):
# their presence marks a Roman-numbered reference.
_CHR_ROMAN_MULTI_RE = re.compile(r"^chr[IVXLC]{2,}$", re.IGNORECASE)
_ACTIVE_REF_ID_PATTERNS: Optional[List[re.Pattern[str]]] = None


def _strict_organelle_id(ref_id: str) -> Optional[str]:
    """chrC/chrM when *ref_id* is exactly an organelle name (any case)."""
    if not ref_id:
        return None
    norm = normalize_ref_id(ref_id)
    if norm in _ORGANELLE:
        return norm
    norm_l = norm.lower()
    if norm_l in _ORGANELLE_ALIASES["chrC"]:
        return "chrC"
    if norm_l in _ORGANELLE_ALIASES["chrM"]:
        return "chrM"
    return None


# One species tag after an organelle name: chrC_A, chrCA, Pt.P, Mt-Dt
_ORGANELLE_TAG_RE = re.compile(r"^(?P<base>.+?)(?:[_.\-][A-Za-z0-9]{1,3}|[A-Z][a-z]?)$")


def normalize_organelle_id(ref_id: str) -> Optional[str]:
    """chrC/chrM for an organelle sequence name, with or without a species tag."""
    organelle = _strict_organelle_id(ref_id)
    if organelle or not ref_id:
        return organelle
    m = _ORGANELLE_TAG_RE.match(ref_id)
    return _strict_organelle_id(m.group("base")) if m else None


def parse_organelle_id(
    ref_id: str,
    species_tags: Optional[Set[str]] = None,
    allow_bare: bool = False,
) -> Optional[Tuple[str, Optional[str]]]:
    """Organelle and species tag of a reference sequence ID, or None.

    The tag is one of *species_tags* (the subgenome suffixes of the nuclear
    chromosomes, e.g. A/P/T), after the organelle name with an optional
    ``_``, ``.`` or ``-``: chrCA, chrC_A, Pt.A, Mt-T.  With *allow_bare*,
    "C" and "M" alone also count.
    """
    if not ref_id:
        return None
    if allow_bare and ref_id in _BARE_ORGANELLE:
        return _BARE_ORGANELLE[ref_id], None
    organelle = _strict_organelle_id(ref_id)
    if organelle:
        return organelle, None
    for tag in sorted(species_tags or (), key=len, reverse=True):
        for sep in ("_", ".", "-", ""):
            suffix = sep + tag
            if len(ref_id) > len(suffix) and ref_id.endswith(suffix):
                organelle = _strict_organelle_id(ref_id[: -len(suffix)])
                if organelle:
                    return organelle, tag
    # An organelle name with a suffix that is not a nuclear tag: untagged
    organelle = normalize_organelle_id(ref_id)
    return (organelle, None) if organelle else None


def organelle_from_description(description: str) -> Optional[str]:
    """chrC/chrM from an NCBI-style description such as 'Sorghum bicolor
    chloroplast, complete genome', or None."""
    if not description or not _DESC_COMPLETE.search(description):
        return None
    hits = [org for org, pat in _DESC_ORGANELLE if pat.search(description)]
    return hits[0] if len(hits) == 1 else None


def reference_species_tags(ref_ids) -> Set[str]:
    """Subgenome suffixes of the nuclear chromosomes (e.g. {'A', 'P', 'T'})."""
    tags = set()
    for ref_id in ref_ids:
        if is_nuclear_chromosome(ref_id):
            sub = split_chrom_subgenome(ref_id)[1]
            if sub != "NA":
                tags.add(sub)
    return tags


def bare_organelle_names_allowed(ref_ids) -> bool:
    """True when the nuclear chromosomes are numbered (1..n) or Roman (I, II...)."""
    ids = [i for i in ref_ids if i not in _BARE_ORGANELLE]
    return any(_NUMBERED_RE.match(i) or _ROMAN_RE.match(i) for i in ids)


def find_organelle_sequences(
    headers: List[Tuple[str, str, int]],
    species_tags: Optional[Set[str]] = None,
    allow_bare: Optional[bool] = None,
) -> Dict[Tuple[str, Optional[str]], str]:
    """Organelle reference sequences among FASTA *headers* (id, description, length).

    Returns (organelle, species tag or None) -> sequence id.  A sequence is
    recognised by its ID (see parse_organelle_id) or, failing that, by an
    NCBI-style description.  Species tags and whether bare C/M count come
    from the headers themselves unless given.  When several sequences share
    an organelle and tag, the longest is used and the others are named in a
    warning.
    """
    ids = [h[0] for h in headers]
    tags = reference_species_tags(ids) if species_tags is None else species_tags
    bare = bare_organelle_names_allowed(ids) if allow_bare is None else allow_bare
    found: Dict[Tuple[str, Optional[str]], List[Tuple[int, str]]] = {}
    for seq_id, description, length in headers:
        parsed = parse_organelle_id(seq_id, tags, bare)
        if parsed is None:
            organelle = organelle_from_description(description)
            parsed = (organelle, None) if organelle else None
        if parsed is not None:
            found.setdefault(parsed, []).append((length, seq_id))
    chosen: Dict[Tuple[str, Optional[str]], str] = {}
    for key, seqs in found.items():
        seqs.sort(key=lambda x: (-x[0], x[1]))
        chosen[key] = seqs[0][1]
        if len(seqs) > 1:
            label = key[0] + (f" ({key[1]})" if key[1] else "")
            logger.warning(
                f"{len(seqs)} reference sequences match {label}: using the longest, "
                f"{seqs[0][1]} ({seqs[0][0]:,} bp); ignoring "
                + ", ".join(f"{n} ({L:,} bp)" for L, n in seqs[1:])
            )
    return chosen


def organelle_ref_name(organelle: str, tag: Optional[str]) -> str:
    """Name of an organelle reference in dnadis outputs: chrC, or chrC_A with a tag."""
    return f"{organelle}_{tag}" if tag else organelle


@functools.lru_cache(maxsize=None)
def _compile_sex_chrom_re(letters: str) -> Optional[re.Pattern[str]]:
    if not letters:
        return None
    return re.compile(rf"^(?P<chrom>chr[{letters}])$", re.IGNORECASE)


def _sex_chrom_re() -> Optional[re.Pattern[str]]:
    return _compile_sex_chrom_re(_sex_chrom_letters)


def configure_sex_chromosomes(ref_ids: Optional[Iterable[str]]) -> None:
    """Fit the sex-chromosome preset to the reference's sequence names.

    - A Roman-numbered reference with a chr prefix (chrI, chrII, ... as in
      yeast or nematode references): no sex-chromosome preset, since chrV
      and chrX are chromosome numbers there.
    - chrU and chrV count only when both are present (UV systems); a lone
      chrU is often an unplaced bin.
    - Otherwise chrX, chrY, chrZ and chrW.

    None restores the default (all six letters).  Called once per run from
    prepare_reference(), before reference IDs are normalized.
    """
    global _sex_chrom_letters
    if ref_ids is None:
        _sex_chrom_letters = _SEX_CHROM_LETTERS_ALL
        return
    names = {normalize_ref_id(r).lower() for r in ref_ids if r}
    if any(_CHR_ROMAN_MULTI_RE.match(n) for n in names):
        _sex_chrom_letters = ""
    elif "chru" in names and "chrv" in names:
        _sex_chrom_letters = _SEX_CHROM_LETTERS_ALL
    else:
        _sex_chrom_letters = "XYZW"


def get_ref_id_patterns() -> List[re.Pattern[str]]:
    """Return active reference ID patterns (custom if set, else defaults)."""
    if _ACTIVE_REF_ID_PATTERNS:
        return _ACTIVE_REF_ID_PATTERNS
    return _preset_patterns(_sex_chrom_letters)


@functools.lru_cache(maxsize=None)
def _preset_patterns(letters: str) -> List[re.Pattern[str]]:
    sex = _compile_sex_chrom_re(letters)
    return _REF_ID_PATTERNS + [sex] if sex else _REF_ID_PATTERNS


def set_ref_id_patterns(patterns: Optional[List[re.Pattern[str]]]) -> None:
    """Set custom reference ID patterns. Pass None to reset to defaults.

    This is called once at startup from main() if --ref-id-pattern is provided.
    For testing, call with None to reset to default patterns.
    """
    global _ACTIVE_REF_ID_PATTERNS
    _ACTIVE_REF_ID_PATTERNS = patterns


def compile_ref_id_patterns(patterns: List[str]) -> List[re.Pattern[str]]:
    compiled: List[re.Pattern[str]] = []
    for pat in patterns:
        try:
            c = re.compile(pat, re.IGNORECASE)
        except re.error as exc:
            raise ValueError(f"Invalid --ref-id-pattern regex: {pat} ({exc})") from exc
        if "chrom" not in c.groupindex:
            raise ValueError(f"--ref-id-pattern must define a (?P<chrom>...) group: {pat}")
        compiled.append(c)
    return compiled


def build_ref_id_maps(ref_ids) -> tuple[dict[str, str], dict[str, str]]:
    """Build bidirectional mappings between original and normalized reference IDs.

    Args:
        ref_ids: Iterable of original reference IDs from the reference FASTA.

    Returns:
        Tuple of (orig_to_norm, norm_to_orig) dictionaries.
        - orig_to_norm: Maps each original ID to its normalized form
        - norm_to_orig: Maps each normalized ID back to an original ID

    Note:
        If multiple original IDs normalize to the same value (e.g., "ChrM" and "Mt"
        both normalize to "chrM"), the first encountered ID is used for the
        reverse mapping (norm_to_orig). This preserves the reference's primary
        naming convention in output files.
    """
    orig_to_norm: dict[str, str] = {}
    norm_to_orig: dict[str, str] = {}
    for ref_id in ref_ids:
        norm = normalize_ref_id(ref_id)
        organelle = normalize_organelle_id(ref_id)
        if organelle:
            norm = organelle
        orig_to_norm[ref_id] = norm
        if norm not in norm_to_orig:
            norm_to_orig[norm] = ref_id
    return orig_to_norm, norm_to_orig


def normalize_ref_lengths(ref_lengths: Dict[str, int], orig_to_norm: Dict[str, str]) -> Dict[str, int]:
    normalized: Dict[str, int] = {}
    for ref_id, length in ref_lengths.items():
        norm_id = orig_to_norm.get(ref_id, normalize_ref_id(ref_id))
        if norm_id not in normalized:
            normalized[norm_id] = int(length)
        else:
            normalized[norm_id] = max(int(length), normalized[norm_id])
    return normalized


def read_fasta_lengths_with_map(
    fasta_path: Path,
) -> tuple[Dict[str, int], Dict[str, str], Dict[str, str]]:
    lengths = read_fasta_lengths(fasta_path)
    orig_to_norm, norm_to_orig = build_ref_id_maps(lengths.keys())
    normalized = normalize_ref_lengths(lengths, orig_to_norm)
    return normalized, orig_to_norm, norm_to_orig


def is_nuclear_chromosome(ref_id: str) -> bool:
    """Check if a reference ID matches a nuclear chromosome pattern.

    Returns True only for IDs that positively match chromosome patterns
    (e.g., chr1, chr5A, Chr12Dt, chrX). Returns False for organelles, scaffolds,
    unplaced contigs, or any other non-chromosome sequences.
    """
    if normalize_organelle_id(ref_id) is not None:
        return False

    norm_id = normalize_ref_id(ref_id)
    for pat in get_ref_id_patterns():
        if pat.match(norm_id):
            return True
    return False


def is_sex_chromosome(ref_id: str) -> bool:
    """True for chrX, chrY, chrZ, chrW, chrU and chrV (any case of the prefix),
    as narrowed by configure_sex_chromosomes()."""
    sex = _sex_chrom_re()
    return bool(ref_id) and sex is not None and bool(sex.match(normalize_ref_id(ref_id)))


def get_min_nuclear_chrom_length(ref_lengths: Dict[str, int]) -> int:
    """Return the length of the smallest nuclear autosome.

    Only considers reference sequences that positively match chromosome
    naming patterns (e.g., chr1, chr5A). Excludes organelles, scaffolds,
    unplaced contigs, other non-chromosome sequences, and sex chromosomes
    (a Y or W chromosome can be much shorter than any autosome).

    Returns 0 if no nuclear chromosomes found.
    """
    nuclear_lengths = [
        length for ref_id, length in ref_lengths.items()
        if is_nuclear_chromosome(ref_id) and not is_sex_chromosome(ref_id)
    ]
    return min(nuclear_lengths) if nuclear_lengths else 0


def split_chrom_subgenome(
    ref_id: str,
    patterns: Optional[List[re.Pattern[str]]] = None,
    dnadis_name: bool = False,
) -> tuple[str, str]:
    """Split reference ID into chromosome and subgenome components.

    Args:
        ref_id: Reference sequence ID (e.g., "chr1A", "Chr5", "chrM")
        patterns: Optional list of compiled regex patterns to use. If None,
                  uses get_ref_id_patterns() (global/default patterns).
        dnadis_name: ``ref_id`` is a contig name dnadis gave (e.g. a
                  ``chrs.fasta`` header), so a fission piece suffix
                  (``_p<n>``) is stripped too.  Off for reference IDs,
                  where a name like ``chr3_p1`` is its own sequence.

    Returns:
        Tuple of (chrom_id, subgenome). Subgenome is "NA" if not present.
        Preserves original case style (Chr vs chr) in output.
    """
    if not ref_id:
        return "", "NA"

    style = "Chr" if ref_id.startswith("Chr") else "chr" if ref_id.startswith("chr") else ""
    norm_id = normalize_ref_id(ref_id)

    organelle = normalize_organelle_id(norm_id)
    if organelle:
        chrom_id = organelle
        if style == "Chr" and chrom_id.startswith("chr"):
            chrom_id = "Chr" + chrom_id[3:]
        return chrom_id, "NA"

    # Strip query subgenome set + fragment/copy/piece suffixes so that contigs
    # like chr6A_s2_f1, chr1A_c2 or chr1A_c2_p1 are recognized as belonging to
    # their base chromosome.
    # Naming scheme: chr<ref>(_s<set>)?((_c<copy>)?(_p<piece>)?|_f<frag>)
    # Strip right-to-left: first _f1/_c2 (and with dnadis_name, _c2_p1/_p1),
    # then _s1/_s2.  Single uppercase letters (_B, _C) are the set labels of
    # earlier dnadis versions.
    if dnadis_name:
        norm_id = re.sub(r"_p\d+$", "", norm_id)
    base_id = re.sub(r"_[fc]\d+$", "", norm_id)
    base_id = re.sub(r"_(s\d+|[A-Z])$", "", base_id)

    active_patterns = patterns if patterns is not None else get_ref_id_patterns()
    for pat in active_patterns:
        m = pat.match(base_id)
        if not m:
            continue
        chrom_id = m.groupdict().get("chrom", base_id)
        sub = m.groupdict().get("sg", "NA")
        if style == "Chr" and chrom_id.startswith("chr"):
            chrom_id = "Chr" + chrom_id[3:]
        return chrom_id, sub

    return ref_id, "NA"


# ----------------------------
# GFF3 utilities
# ----------------------------
def filter_gff3_by_ref(
    gff3_path: Path,
    ref_ids: Set[str],
    output_path: Path,
    ref_norm_to_orig: Optional[Dict[str, str]] = None,
) -> Path:
    """Write a filtered GFF3 containing only records whose seqid is in ref_ids.

    Comment/pragma lines are preserved. Returns the output path.
    """
    if output_path.exists():
        return output_path

    with open_maybe_gzip(gff3_path, "rt") as fh_in, output_path.open("w") as fh_out:
        for line in fh_in:
            if not line or line.startswith("#"):
                fh_out.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9:
                continue
            seqid = parts[0]
            if seqid in ref_ids:
                fh_out.write(line)
                continue

            norm_id = normalize_ref_id(seqid)
            organelle = normalize_organelle_id(seqid)
            if organelle:
                norm_id = organelle

            if ref_norm_to_orig and norm_id in ref_norm_to_orig:
                parts[0] = ref_norm_to_orig[norm_id]
                fh_out.write("\t".join(parts) + "\n")

    return output_path


def ref_seq_kind(ref_id: str) -> str:
    """Classify a reference sequence as 'nuclear', 'organelle' or 'other'.

    'other' covers unplaced scaffolds, unlocalized contigs and anything else that
    does not match a nuclear-chromosome pattern (presets or --ref-id-pattern).
    """
    if normalize_organelle_id(ref_id) is not None:
        return "organelle"
    return "nuclear" if is_nuclear_chromosome(ref_id) else "other"


def write_ref_lengths_tsv(
    ref_lengths_path: Path,
    ref_fasta: Path,
    lengths: Optional[Dict[str, int]] = None,
    telomeres: Optional[Dict[str, Tuple[bool, bool]]] = None,
) -> None:
    """Write ref_lengths.tsv; *lengths* (raw IDs) saves re-reading *ref_fasta*.

    *telomeres* maps raw IDs to (5', 3') telomere calls; without it
    (--skip-telomeres) the telomere columns are NA.
    """
    if lengths is None:
        lengths = read_fasta_lengths(ref_fasta)

    def _yn(ref_id: str, end: int) -> str:
        if telomeres is None or ref_id not in telomeres:
            return "NA"
        return "yes" if telomeres[ref_id][end] else "no"

    with ref_lengths_path.open("w") as out:
        out.write("ref_id\tchrom_id\tsubgenome\tref_len\tkind"
                  "\thas_5p_telomere\thas_3p_telomere\n")
        for ref_id, L in sorted(lengths.items()):
            chrom_id, sub = split_chrom_subgenome(ref_id)
            out.write(f"{ref_id}\t{chrom_id}\t{sub}\t{L}\t{ref_seq_kind(ref_id)}"
                      f"\t{_yn(ref_id, 0)}\t{_yn(ref_id, 1)}\n")


def parse_gff3_transcript_coords(
    gff3_path: Path,
    ref_id_map: Optional[Dict[str, str]] = None,
):
    """
    Parse GFF3 to map transcript IDs (mRNA/transcript) -> (ref_chrom, start, end, strand)
    AND transcript IDs -> gene ID (from Parent=...; fallback to transcript ID).

    Returns:
      tx2loc:  dict[str] -> (chrom, start0, end0, strand)
      tx2gene: dict[str] -> gene_id

    Raises:
      RuntimeError: If no transcript features are found
    """
    tx2loc: dict[str, tuple[str, int, int, str]] = {}
    tx2gene: dict[str, str] = {}

    # Track parsing issues for reporting
    parse_errors: List[str] = []
    total_lines = 0
    malformed_lines = 0
    missing_id_count = 0
    invalid_coord_count = 0

    def _attrs_to_dict(attr_str: str) -> dict[str, str]:
        d: dict[str, str] = {}
        for kv in attr_str.split(";"):
            kv = kv.strip()
            if not kv:
                continue
            if "=" in kv:
                k, v = kv.split("=", 1)
                d[k] = v
        return d

    with open_maybe_gzip(gff3_path, "rt") as fh:
        for line_num, line in enumerate(fh, 1):
            if not line or line.startswith("#"):
                continue
            total_lines += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 9:
                malformed_lines += 1
                if len(parse_errors) < 5:
                    parse_errors.append(f"Line {line_num}: Expected 9 fields, got {len(parts)}")
                continue
            seqid, _src, ftype, start, end, _score, strand, _phase, attrs = parts
            ftype_l = ftype.lower()
            if ftype_l not in ("mrna", "transcript"):
                continue

            try:
                s = int(start) - 1  # 0-based half-open
                e = int(end)
            except ValueError:
                invalid_coord_count += 1
                if len(parse_errors) < 5:
                    parse_errors.append(f"Line {line_num}: Invalid coordinates: start={start}, end={end}")
                continue

            ad = _attrs_to_dict(attrs)
            tid = ad.get("ID")
            if not tid:
                missing_id_count += 1
                if len(parse_errors) < 5:
                    parse_errors.append(f"Line {line_num}: mRNA/transcript missing ID attribute")
                continue

            parent = ad.get("Parent", "")
            gene_id = parent.split(",")[0] if parent else tid

            ref_id = ref_id_map.get(seqid, normalize_ref_id(seqid)) if ref_id_map else seqid
            tx2loc[tid] = (ref_id, s, e, strand if strand in ("+", "-") else "+")
            tx2gene[tid] = gene_id

    # Report parsing issues
    total_errors = malformed_lines + missing_id_count + invalid_coord_count
    if total_errors > 0:
        logger.warning(
            f"GFF3 parsing: {total_errors} issues "
            f"(malformed={malformed_lines}, missing_id={missing_id_count}, invalid_coords={invalid_coord_count})"
        )
        for err in parse_errors:
            logger.warning(f"  {err}")
        if total_errors > 5:
            logger.warning(f"  ... and {total_errors - len(parse_errors)} more")

    if not tx2loc:
        raise RuntimeError(
            f"No transcript features found in GFF3: {gff3_path}\n"
            f"Total lines: {total_lines}, Errors: {total_errors}\n"
            "Expected: mRNA or transcript features with ID= attribute"
        )

    return tx2loc, tx2gene


# ----------------------------
# PAF helpers
# ----------------------------
def paf_tag_value(tokens: list[str], prefix: str) -> Optional[str]:
    for tok in tokens[12:]:
        if tok.startswith(prefix):
            # tok like "tp:A:P" -> last field "P"
            return tok.split(":")[-1]
    return None


def is_primary_only(tokens: list[str]) -> bool:
    """
    Keep only primary alignments (tp:A:P). Drop supplementary (tp:A:I) and secondary (tp:A:S).
    If tp tag is absent, conservatively keep.
    """
    tp = paf_tag_value(tokens, "tp:A:")
    if tp is None:
        return True
    return tp == "P"
