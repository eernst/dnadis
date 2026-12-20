"""BUSCO hits of contig subsets chosen from the subset's own alignments.

compleasm keeps, per BUSCO, the hits it chose over the whole assembly, so a
subset whose copy scores below a copy elsewhere loses the BUSCO when the
whole-assembly table is split by contig.  ``select_compleasm()`` reruns
compleasm's selection (``compleasm analyze``) on each subset's alignments.

The fixtures are synthetic: a three-BUSCO lineage, two chromosome contigs
and a haplotig.
"""
from __future__ import annotations

import json
import os
import shutil
import stat
import sys
import tempfile
from pathlib import Path

import pytest

from dnadis.detection.compleasm import (
    MINIPROT_CONTIGS,
    SELECTION_LIBRARY,
    SELECTION_RECORD,
    _keep_selection_library,
    _derive_splits,
    _split_gff,
    derive_chrs_non_chrs_compleasm,
    miniprot_contigs,
    parse_compleasm_summary,
    select_compleasm,
)
from dnadis.models import ContigClassification
from dnadis.phylogeny.busco_extraction import (
    LeafSelector,
    build_assembly_leaves,
)

LINEAGE = "testlin_odb12"

# BUSCO b1: complete on the haplotig and on chr1, but chr1's copy is aligned
# only from another of the BUSCO's proteins, which scores lower in hmmsearch;
# compleasm takes a BUSCO's hits from its best-scoring protein, so the run
# reports the haplotig's copy only.  b2: complete on the haplotig, only a
# partial alignment on chr2.  b3: complete on chr1 only.
B1, B2, B3 = "101at1", "102at1", "103at1"
QLEN = 200
# (protein, contig, start, end, protein aligned aa, hmm_from, hmm_to, ms, identity)
ALIGNMENTS = [
    (f"{B1}_1_0:000001", "htg1", 1000, 1600, 200, 1, 200, 1200, 0.99),
    (f"{B1}_2_0:000005", "chr1", 5000, 5600, 200, 1, 200, 1000, 0.95),
    (f"{B2}_1_0:000002", "htg1", 3000, 3600, 200, 1, 200, 1100, 0.98),
    (f"{B2}_1_0:000002", "chr2", 8000, 8150, 50, 150, 200, 250, 0.95),
    (f"{B3}_1_0:000003", "chr1", 9000, 9600, 200, 1, 200, 1150, 0.97),
]
CONTIG_LEN = {"chr1": 20000, "chr2": 20000, "htg1": 8000}


def _gff(alignments) -> str:
    lines = ["##gff-version 3"]
    for i, (prot, contig, cs, ce, aa, *_rest, ms, ident) in enumerate(alignments, 1):
        lines.append("\t".join([
            "##PAF", prot, str(QLEN), "0", str(aa), "+", contig, str(CONTIG_LEN[contig]),
            str(cs), str(ce), str(3 * aa), str(3 * aa), "0", "AS:i:1", f"ms:i:{ms}",
            "np:i:1", "da:i:0", "do:i:0", f"cg:Z:{aa}M"]))
        lines.append("##STA\t" + "M" * aa)
        mid = f"MP{i:06d}"
        lines.append("\t".join([
            contig, "miniprot", "mRNA", str(cs + 1), str(ce), str(ms), "+", ".",
            f"ID={mid};Rank=1;Identity={ident};Positive={ident};Target={prot} 1 {aa}"]))
        lines.append("\t".join([
            contig, "miniprot", "CDS", str(cs + 1), str(ce), str(ms), "+", "0",
            f"Parent={mid};Rank=1;Identity={ident};Target={prot} 1 {aa}"]))
    # an unmapped protein
    lines.append("\t".join(["##PAF", f"{B3}_2_0:000004", str(QLEN), "0", "0", "*", "*",
                            "0", "0", "0", "0", "0", "0"]))
    return "\n".join(lines) + "\n"


def _hmmer(busco: str) -> str:
    rows = []
    # hmmsearch lists targets best first
    for prot, contig, cs, ce, aa, hf, ht, ms, _ in sorted(ALIGNMENTS, key=lambda a: -a[7]):
        if not prot.startswith(busco + "_"):
            continue
        target = f"{prot}|{contig}:{cs}-{ce}"
        score = ms / 3
        rows.append(f"{target} - {aa} {busco} - {QLEN} 1e-50 {score:.1f} 0.0 1 1 1e-50 "
                    f"1e-50 {score:.1f} 0.0 {hf} {ht} 1 {aa} 1 {aa} 0.99 -")
    return "#\n" + "\n".join(rows) + "\n"


def _make_run(tmp_path: Path, table_rows):
    """A compleasm run folder (``summary.txt``, the lineage folder with the
    alignments, hmmsearch results and *table_rows*) and its library."""
    library = tmp_path / "library"
    lin = library / LINEAGE
    (lin / "hmms").mkdir(parents=True)
    (lin / "scores_cutoff").write_text("".join(f"{b}\t40.0\n" for b in (B1, B2, B3)))
    (lin / "dataset.cfg").write_text("name=testlin_odb12\nnumber_of_BUSCOs=3\n")

    run = tmp_path / "compleasm_full"
    run_lin = run / LINEAGE
    (run_lin / "hmmer_output").mkdir(parents=True)
    for b in (B1, B2, B3):
        (run_lin / "hmmer_output" / f"{b}.out").write_text(_hmmer(b))
    (run_lin / "hmmsearch.done").touch()
    (run_lin / "miniprot_output.gff").write_text(_gff(ALIGNMENTS))
    (run_lin / "translated_protein.fasta").write_text(">x\nM\n")
    header = "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\n"
    (run_lin / "full_table_busco_format.tsv").write_text(
        header + "".join("\t".join(r) + "\n" for r in table_rows))
    s = sum(1 for r in table_rows if r[1] == "Complete")
    (run / "summary.txt").write_text(
        f"## lineage: {LINEAGE}\nS:{100 * s / 3:.2f}%, {s}\nD:0.00%, 0\nF:0.00%, 0\n"
        f"I:0.00%, 0\nM:{100 * (3 - s) / 3:.2f}%, {3 - s}\nN:3\n")
    full = parse_compleasm_summary(run / "summary.txt")
    full.library_path = str(library)
    return full


# What a whole-assembly run reports: each BUSCO on its best copy only
RUN_TABLE = [
    (B1, "Complete", "htg1", "1000", "1600", "+", "1200", "200"),
    (B2, "Complete", "htg1", "3000", "3600", "+", "1100", "200"),
    (B3, "Complete", "chr1", "9000", "9600", "+", "1150", "200"),
]


def _clf(name: str, cls: str, ref_id=None) -> ContigClassification:
    return ContigClassification(
        original_name=name, new_name=name, classification=cls, reversed=False,
        cobiont_taxid=None, cobiont_sci=None, assigned_ref_id=ref_id,
        ref_gene_proportion=None, contig_len=CONTIG_LEN[name])


CLASSES = [_clf("chr1", "chrom_assigned"), _clf("chr2", "chrom_assigned"),
           _clf("htg1", "haplotypic_duplication")]


def _table(result) -> dict:
    rows = {}
    for line in result.full_table_path.read_text().splitlines():
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        rows.setdefault(cols[0], []).append(cols[1:3])
    return rows


# ---------------------------------------------------------------------------
# Splitting the alignments
# ---------------------------------------------------------------------------

def test_split_gff_writes_each_alignment_to_its_group(tmp_path):
    full = _make_run(tmp_path, RUN_TABLE)
    gff = full.full_table_path.parent / "miniprot_output.gff"
    groups = {"chr1": "a", "chr2": "a", "htg1": "b"}
    out = {"a": tmp_path / "a.gff", "b": tmp_path / "b.gff", "c": tmp_path / "c.gff"}
    counts = _split_gff(gff, groups.get, out)
    assert counts == {"a": 3, "b": 2, "c": 0}
    a = out["a"].read_text()
    assert a.startswith("##gff-version 3\n") and a.count("##gff-version") == 1
    assert a.count("##PAF") == 3 and "htg1" not in a and "\t*\t" not in a
    # every line of an alignment block goes with it
    assert a.count("##STA") == 3 and a.count("\tmRNA\t") == 3 and a.count("\tCDS\t") == 3
    assert out["c"].read_text() == "##gff-version 3\n"


def test_miniprot_contigs_listed_once_and_kept_after_gff_removal(tmp_path):
    full = _make_run(tmp_path, RUN_TABLE)
    lin = full.full_table_path.parent
    assert miniprot_contigs(lin) == ["chr1", "chr2", "htg1"]
    assert (lin / MINIPROT_CONTIGS).read_text() == "chr1\nchr2\nhtg1\n"
    (lin / "miniprot_output.gff").unlink()
    assert miniprot_contigs(lin) == ["chr1", "chr2", "htg1"]
    (lin / MINIPROT_CONTIGS).unlink()
    assert miniprot_contigs(lin) is None


def test_lineage_cutoffs_kept_beside_the_run(tmp_path, monkeypatch):
    # without --compleasm-library compleasm downloads to ./mb_downloads of its
    # working directory (a job's own folder with --cluster)
    job = tmp_path / "job"
    lin = job / "mb_downloads" / LINEAGE
    (lin / "hmms").mkdir(parents=True)
    (lin / "scores_cutoff").write_text(f"{B1}\t40.0\n")
    (lin / "dataset.cfg").write_text("name=testlin_odb12\n")
    run = tmp_path / "compleasm_full"
    monkeypatch.chdir(job)
    kept = _keep_selection_library(run, LINEAGE, None)
    assert kept == str((run / SELECTION_LIBRARY).resolve())
    assert sorted(p.name for p in (run / SELECTION_LIBRARY / LINEAGE).iterdir()) == [
        "dataset.cfg", "scores_cutoff"]
    # another working directory (a later job, a rerun that reused the run)
    other = tmp_path / "other"
    other.mkdir()
    monkeypatch.chdir(other)
    assert _keep_selection_library(run, LINEAGE, None) == kept
    assert _keep_selection_library(tmp_path / "elsewhere", LINEAGE, None) is None


# ---------------------------------------------------------------------------
# Selection with a stand-in compleasm
# ---------------------------------------------------------------------------

FAKE_COMPLEASM = r'''#!{python}
import sys, os, json
from pathlib import Path
args = sys.argv[1:]
opt = dict(zip(args[1::2], args[2::2]))
out = Path(opt["-o"]); lineage = opt["-l"] + "_" + opt.get("--odb", "odb12")
run = out / lineage
assert (run / "hmmsearch.done").exists() and (run / "hmmer_output").is_dir()
contigs = sorted({{l.split("\t")[6] for l in open(opt["-g"]) if l.startswith("##PAF")}})
with open({log!r}, "a") as fh:
    fh.write(json.dumps({{"args": args, "contigs": contigs,
                         "hmmer": sorted(os.listdir(run / "hmmer_output"))}}) + "\n")
if os.environ.get("FAKE_COMPLEASM_FAIL"):
    sys.exit(3)
(run / "translated_protein.fasta").write_text(">x\nM\n")
(run / "gene_marker.fasta").write_text(">x\nM\n")
(run / "full_table_busco_format.tsv").write_text(
    "# Busco id\tStatus\tSequence\n" + "".join(f"b{{i}}\tComplete\t{{c}}\t1\t600\t+\t500\t200\n" for i, c in enumerate(contigs)))
(out / "summary.txt").write_text(
    f"## lineage: {{lineage}}\nS:0%, {{len(contigs)}}\nD:0%, 0\nF:0%, 0\nI:0%, 0\nM:0%, {{3 - len(contigs)}}\nN:3\n")
'''


@pytest.fixture
def fake_compleasm(tmp_path):
    log = tmp_path / "calls.jsonl"
    exe = tmp_path / "bin" / "compleasm"
    exe.parent.mkdir()
    exe.write_text(FAKE_COMPLEASM.format(python=sys.executable, log=str(log)))
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)

    def calls():
        if not log.exists():
            return []
        return [json.loads(line) for line in log.read_text().splitlines()]

    return str(exe), calls


def test_select_runs_analyze_per_group_and_cleans_up(tmp_path, fake_compleasm, monkeypatch):
    exe, calls = fake_compleasm
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(scratch))
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    groups = {"chr1": "chrs", "chr2": "chrs", "htg1": "non_chrs"}
    out = {"chrs": tmp_path / "compleasm_chrs", "non_chrs": tmp_path / "compleasm_non_chrs"}
    res = select_compleasm(full, groups.get, out, workers=2)

    by_out = {Path(c["args"][c["args"].index("-o") + 1]).name: c for c in calls()}
    assert by_out["compleasm_chrs"]["contigs"] == ["chr1", "chr2"]
    assert by_out["compleasm_non_chrs"]["contigs"] == ["htg1"]
    # hmmsearch results only for BUSCOs with rows on the set's contigs, in
    # local scratch that is removed afterwards
    assert by_out["compleasm_chrs"]["hmmer"] == [f"{b}.out" for b in (B1, B2, B3)]
    assert by_out["compleasm_non_chrs"]["hmmer"] == [f"{b}.out" for b in (B1, B2)]
    assert not list(scratch.iterdir())
    args = by_out["compleasm_chrs"]["args"]
    assert args[0] == "analyze"
    assert args[args.index("-l") + 1] == "testlin"
    assert args[args.index("--odb") + 1] == "odb12"
    assert args[args.index("-L") + 1] == full.library_path

    for group, d in out.items():
        run = d / LINEAGE
        for gone in ("hmmer_output", "hmmsearch.done", "translated_protein.fasta",
                     "gene_marker.fasta"):
            assert not (run / gone).exists() and not (run / gone).is_symlink()
        assert not list(d.glob("*.gff"))
        assert (d / SELECTION_RECORD).exists()
        assert res[group].n_total == 3
        # translations of the run, which hold every alignment
        assert res[group].translated_protein_path == full.translated_protein_path
    assert res["chrs"].n_single == 2 and res["non_chrs"].n_single == 1
    # the run's own hmmsearch results are untouched
    assert (full.full_table_path.parent / "hmmer_output" / f"{B1}.out").exists()


def test_cached_selection_reused_after_alignments_removed(tmp_path, fake_compleasm):
    exe, calls = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    groups = {"chr1": "chrs", "chr2": "chrs", "htg1": "non_chrs"}
    out = {"chrs": tmp_path / "c", "non_chrs": tmp_path / "n"}
    select_compleasm(full, groups.get, out)
    assert len(calls()) == 2
    # dnadis cleanup removes the alignments; the contig list stays
    lin = full.full_table_path.parent
    (lin / "miniprot_output.gff").unlink()
    shutil.rmtree(lin / "hmmer_output")
    res = select_compleasm(full, groups.get, out)
    assert len(calls()) == 2
    assert res["chrs"].n_single == 2

    # other contigs in a group: not served by the cache, and nothing to run on
    moved = {"chr1": "chrs", "chr2": "non_chrs", "htg1": "non_chrs"}
    res = select_compleasm(full, moved.get, out)
    assert res == {"chrs": None, "non_chrs": None}
    assert not (out["chrs"] / SELECTION_RECORD).exists()


def test_rerun_of_compleasm_invalidates_selection(tmp_path, fake_compleasm):
    exe, calls = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    groups = {"chr1": "chrs", "chr2": "chrs", "htg1": "non_chrs"}
    out = {"chrs": tmp_path / "c", "non_chrs": tmp_path / "n"}
    select_compleasm(full, groups.get, out)
    st = full.summary_path.stat()
    os.utime(full.summary_path, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    select_compleasm(full, groups.get, out)
    assert len(calls()) == 4


def test_group_without_alignments_is_all_missing(tmp_path, fake_compleasm):
    exe, calls = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    groups = {"chr1": "chrs", "chr2": "chrs", "htg1": "chrs"}
    out = {"chrs": tmp_path / "c", "non_chrs": tmp_path / "n"}
    res = select_compleasm(full, groups.get, out)
    assert [Path(c["args"][c["args"].index("-o") + 1]).name for c in calls()] == ["c"]
    assert res["non_chrs"].n_missing == 3 and res["non_chrs"].n_single == 0
    assert res["non_chrs"].full_table_path.exists()


def test_failed_analyze_falls_back_to_table_split(tmp_path, fake_compleasm, monkeypatch):
    exe, _ = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    monkeypatch.setenv("FAKE_COMPLEASM_FAIL", "1")
    chrs, non = derive_chrs_non_chrs_compleasm(full, CLASSES, tmp_path / "c", tmp_path / "n")
    # the table split: b1 and b2 lie on the haplotig in the run's table
    assert (chrs.n_single, chrs.n_missing) == (1, 2)
    assert (non.n_single, non.n_missing) == (2, 1)
    assert not (tmp_path / "c" / SELECTION_RECORD).exists()
    assert not (tmp_path / "c" / LINEAGE / "hmmer_output").is_symlink()


def test_table_split_rewrites_status(tmp_path):
    """A BUSCO Duplicated over the assembly with one row in a split is
    Complete there."""
    rows = [
        (B1, "Duplicated", "htg1", "1000", "1600", "+", "1200", "200"),
        (B1, "Duplicated", "chr1", "5000", "5600", "+", "1000", "200"),
        (B2, "Duplicated", "chr1", "1", "600", "+", "900", "200"),
        (B2, "Duplicated", "chr2", "1", "600", "+", "900", "200"),
        (B3, "Fragmented", "chr2", "1", "300", "+", "300", "90"),
    ]
    full = _make_run(tmp_path, rows)
    shutil.rmtree(full.full_table_path.parent / "hmmer_output")
    chrs, non = derive_chrs_non_chrs_compleasm(full, CLASSES, tmp_path / "c", tmp_path / "n")
    t = _table(chrs)
    assert t[B1] == [["Complete", "chr1"]]
    assert t[B2] == [["Duplicated", "chr1"], ["Duplicated", "chr2"]]
    assert t[B3] == [["Fragmented", "chr2"]]
    assert (chrs.n_single, chrs.n_duplicated, chrs.n_fragmented) == (1, 1, 1)
    assert _table(non)[B1] == [["Complete", "htg1"]]


def test_leaf_selector_one_leaf_holding_every_contig_uses_run_table(tmp_path, fake_compleasm):
    exe, calls = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    select = LeafSelector(tmp_path / "busco_leaves")
    clfs = [_clf(n, "chrom_assigned", ref_id=f"chr{i}")
            for i, n in enumerate(("chr1", "chr2", "htg1"), 1)]
    leaves = build_assembly_leaves("asm", clfs, full, select=select)
    assert calls() == []
    assert {b for lb in leaves for b in lb.hits_by_busco} == {B1, B2, B3}


# ---------------------------------------------------------------------------
# compleasm itself
# ---------------------------------------------------------------------------

def _compleasm_exe():
    found = shutil.which("compleasm")
    if found:
        return found
    # compleasm in a conda environment of its own, beside this one
    envs = Path(sys.executable).resolve().parents[2]
    candidate = envs / "compleasm" / "bin" / "compleasm"
    return str(candidate) if candidate.is_file() else None


needs_compleasm = pytest.mark.skipif(_compleasm_exe() is None, reason="compleasm not installed")


@needs_compleasm
def test_compleasm_selects_chromosome_copy_and_keeps_partial_hit_incomplete(tmp_path):
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = _compleasm_exe()

    # the whole-assembly selection keeps only the haplotig's copy of b1
    whole = select_compleasm(full, lambda c: "all", {"all": tmp_path / "whole"})["all"]
    assert whole is not None, (tmp_path / "whole" / "compleasm.err").read_text()
    assert [c for _, c in _table(whole)[B1]] == ["htg1"]

    chrs, non = _derive_splits(full, {c.original_name: (
        "chrs" if c.classification == "chrom_assigned" else "non_chrs") for c in CLASSES}.get,
        tmp_path / "c", tmp_path / "n")
    t = _table(chrs)
    # b1: the chromosome copy, ranked below the haplotig's over the assembly
    assert t[B1] == [["Complete", "chr1"]]
    # b2: a partial alignment only
    assert t.get(B2, [["Missing"]])[0][0] in ("Fragmented", "Missing")
    assert t[B3] == [["Complete", "chr1"]]
    assert chrs.n_single == 2 and chrs.n_single + chrs.n_fragmented + chrs.n_missing == 3
    assert _table(non)[B1] == [["Complete", "htg1"]]
    assert non.n_single == 2 and non.n_missing == 1


# ---------------------------------------------------------------------------
# Jobs: whole run plus its splits
# ---------------------------------------------------------------------------

def test_run_compleasm_split_returns_run_and_splits(tmp_path, fake_compleasm, monkeypatch):
    import dnadis.detection.compleasm as cm
    exe, _ = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    monkeypatch.setattr(cm, "run_compleasm", lambda **kw: full)
    split = cm.chromosome_length_split(CLASSES)
    assert split == {"chr1": "chrs", "chr2": "chrs", "htg1": "non_chrs"}
    got, chrs, non = cm.run_compleasm_split(split, tmp_path / "c", tmp_path / "n",
                                            fasta=Path("x.fa"))
    assert got is full and not chrs.from_run_table and not non.from_run_table
    assert chrs.n_single == 2

    # alignments removed: the run's table, flagged
    shutil.rmtree(full.full_table_path.parent / "hmmer_output")
    shutil.rmtree(tmp_path / "c")
    _, chrs, non = cm.run_compleasm_split(split, tmp_path / "c", tmp_path / "n",
                                          fasta=Path("x.fa"))
    assert chrs.from_run_table and not non.from_run_table  # non_chrs: still cached

    monkeypatch.setattr(cm, "run_compleasm", lambda **kw: None)
    assert cm.run_compleasm_split(split, tmp_path / "c", tmp_path / "n") == (None, None, None)


def test_reference_job_splits_by_names_given(tmp_path, fake_compleasm, monkeypatch):
    import dnadis.detection.compleasm as cm
    exe, calls = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    monkeypatch.setattr(cm, "run_compleasm", lambda **kw: full)
    split = cm.reference_split(["chr1", "chr2", "htg1", "chrC"])
    assert split == {"chr1": "chrs", "chr2": "chrs", "htg1": "non_chrs", "chrC": "non_chrs"}
    ref_dir = tmp_path / "reference"
    got = cm.run_reference_compleasm(split, ref_dir, fasta=Path("ref.fa"))
    assert got[0] is full and got[1].n_single == 2 and got[2].n_single == 1

    class Done:
        def result(self):
            return got
    rc = cm.ReferenceCompleasm(lambda: Done(), ref_dir, "Ref")
    assert rc.result() is full and rc.tsv().exists()
    assert len(calls()) == 2  # the job's selections, not again here


# ---------------------------------------------------------------------------
# Species-tree leaves
# ---------------------------------------------------------------------------

SUBGENOME_CLASSES = [_clf("chr1", "chrom_assigned", ref_id="chr1A"),
                     _clf("chr2", "chrom_assigned", ref_id="chr1B"),
                     _clf("htg1", "haplotypic_duplication")]


def _leaf_contigs(leaves):
    return {lb.leaf.label: sorted({h.contig for hs in lb.hits_by_busco.values() for h in hs})
            for lb in leaves}


def test_leaf_selector_chooses_hits_per_leaf(tmp_path, fake_compleasm):
    exe, calls = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    select = LeafSelector(tmp_path / "busco_leaves")
    leaves = build_assembly_leaves("asm", SUBGENOME_CLASSES, full, select=select)
    # the stand-in reports one hit per contig of the leaf
    assert _leaf_contigs(leaves) == {"asm_A": ["chr1"], "asm_B": ["chr2"]}
    assert sorted(c["contigs"] for c in calls()) == [["chr1"], ["chr2"]]
    # without the selector: the run's table, where the leaves hold one BUSCO
    leaves = build_assembly_leaves("asm", SUBGENOME_CLASSES, full)
    assert _leaf_contigs(leaves) == {"asm_A": ["chr1"]}


def test_leaf_selector_submits_one_job_per_run(tmp_path, fake_compleasm):
    from dnadis.utils.distributed import ClusterConfig, LocalExecutor
    exe, _ = fake_compleasm
    full = _make_run(tmp_path, RUN_TABLE)
    full.compleasm_exe = exe
    submitted = []

    class Recording(LocalExecutor):
        def submit(self, fn, /, *args, resource_spec=None, **kwargs):
            submitted.append((fn.__name__, args[1], resource_spec))
            return super().submit(fn, *args, **kwargs)

    select = LeafSelector(tmp_path / "busco_leaves", Recording(), ClusterConfig(enabled=True))
    leaves = build_assembly_leaves("asm", SUBGENOME_CLASSES, full, select=select)
    assert _leaf_contigs(leaves) == {"asm_A": ["chr1"], "asm_B": ["chr2"]}
    [(name, groups, spec)] = submitted
    assert name == "select_compleasm"
    # contigs outside every leaf are left out of the job's groups
    assert groups == {"chr1": "asm_A", "chr2": "asm_B"}
    assert spec.cores == 2
