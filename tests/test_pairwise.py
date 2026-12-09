"""Tests for pairwise assembly-vs-assembly synteny alignment."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pytest

from dnadis.alignment.pairwise import compute_pairwise_synteny


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# Default chain-parsing kwargs matching _make_args() from the old tests.
_CHAIN_KWARGS = dict(
    preset="asm20",
    kmer=None,
    window=None,
    assign_minlen=10000,
    assign_minmapq=0,
    assign_tp="PI",
    chain_q_gap=200000,
    chain_r_gap=400000,
    chain_diag_slop=150000,
    assign_min_ident=0.0,
    assign_chain_topk=3,
    assign_chain_score="matches",
    assign_chain_min_bp=0,
    assign_ref_score="all",
)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
class TestComputePairwiseSynteny:
    """Tests for compute_pairwise_synteny()."""

    def test_missing_left_chrs_returns_none(self, tmp_path):
        """Should return None when left chrs.fasta doesn't exist."""
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        right_fasta.parent.mkdir(parents=True)
        right_fasta.write_text(">chr1\nACGT\n")

        pair_prefix = tmp_path / "pairwise" / "left_vs_right"

        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            **_CHAIN_KWARGS,
        )
        assert result is None

    def test_missing_right_chrs_returns_none(self, tmp_path):
        """Should return None when right chrs.fasta doesn't exist."""
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        left_fasta.parent.mkdir(parents=True)
        left_fasta.write_text(">chr1\nACGT\n")

        pair_prefix = tmp_path / "pairwise" / "left_vs_right"

        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            **_CHAIN_KWARGS,
        )
        assert result is None

    def test_empty_right_chrs_returns_none(self, tmp_path):
        """Should return None when right chrs.fasta is empty."""
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        left_fasta.parent.mkdir(parents=True)
        right_fasta.parent.mkdir(parents=True)
        left_fasta.write_text(">chr1\nACGT\n")
        right_fasta.write_text("")  # empty

        pair_prefix = tmp_path / "pairwise" / "left_vs_right"

        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            **_CHAIN_KWARGS,
        )
        # Empty file should be caught by file_exists_and_valid
        assert result is None

    def test_reuses_cached_macro_blocks(self, tmp_path):
        """Should reuse existing macro_blocks TSV without re-running alignment."""
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        left_fasta.parent.mkdir(parents=True)
        right_fasta.parent.mkdir(parents=True)
        left_fasta.write_text(">chr1\nACGT\n")
        right_fasta.write_text(">chr1\nACGT\n")

        # Pre-create the macro_blocks TSV (cached)
        pair_prefix = tmp_path / "pairwise" / "left_vs_right"
        pair_prefix.parent.mkdir(parents=True)
        macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
        macro_tsv.write_text("contig\tcontig_len\tref_id\n")  # minimal header

        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            **_CHAIN_KWARGS,
        )
        assert result == macro_tsv

    def test_recomputes_when_input_fasta_is_newer(self, tmp_path, monkeypatch):
        """A cached macro_blocks TSV older than an input FASTA is discarded."""
        import os
        import dnadis.alignment.pairwise as pw

        left_fasta = tmp_path / "left.chrs.fasta"
        right_fasta = tmp_path / "right.chrs.fasta"
        left_fasta.write_text(">chr1\nACGT\n")
        right_fasta.write_text(">chr1\nACGT\n")
        pair_prefix = tmp_path / "pairwise" / "left_vs_right"
        pair_prefix.parent.mkdir(parents=True)
        macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
        macro_tsv.write_text("contig\tcontig_len\tref_id\n")
        old = macro_tsv.stat().st_mtime - 100
        os.utime(macro_tsv, (old, old))

        class Realigned(Exception):
            pass

        def fake_minimap2(*args, **kwargs):
            raise Realigned

        monkeypatch.setattr(pw, "run_minimap2_synteny", fake_minimap2)
        with pytest.raises(Realigned):
            compute_pairwise_synteny(
                left_fasta=left_fasta,
                right_fasta=right_fasta,
                left_name="left",
                right_name="right",
                outprefix=pair_prefix,
                threads=1,
                **_CHAIN_KWARGS,
            )
        assert not macro_tsv.exists()


    def _stub_minimap2(self, monkeypatch, ref_name="Chr01_f1", qry_name="Chr01_f1"):
        """Replace minimap2 with a writer of one 20 kb primary alignment."""
        import gzip
        import dnadis.alignment.pairwise as pw

        calls = []

        def fake_minimap2(*, paf_gz_out, **kwargs):
            calls.append(paf_gz_out)
            row = [qry_name, "30000", "0", "20000", "+", ref_name, "30000",
                   "0", "20000", "20000", "20000", "60", "tp:A:P"]
            with gzip.open(paf_gz_out, "wt") as fh:
                fh.write("\t".join(row) + "\n")

        monkeypatch.setattr(pw, "run_minimap2_synteny", fake_minimap2)
        return calls

    def _write_pair(self, tmp_path, name="Chr01_f1"):
        left_fasta = tmp_path / "left.chrs.fasta"
        right_fasta = tmp_path / "right.chrs.fasta"
        left_fasta.write_text(f">{name}\n{'A' * 30000}\n")
        right_fasta.write_text(f">{name}\n{'A' * 30000}\n")
        pair_prefix = tmp_path / "pairwise" / "left_vs_right"
        pair_prefix.parent.mkdir(parents=True)
        return left_fasta, right_fasta, pair_prefix

    def test_left_contig_names_kept_verbatim(self, tmp_path, monkeypatch):
        """A "Chr" prefix on left contig names is not rewritten to "chr"."""
        self._stub_minimap2(monkeypatch)
        left_fasta, right_fasta, pair_prefix = self._write_pair(tmp_path)

        result = compute_pairwise_synteny(
            left_fasta=left_fasta, right_fasta=right_fasta,
            left_name="left", right_name="right",
            outprefix=pair_prefix, threads=1, **_CHAIN_KWARGS,
        )
        lines = result.read_text().splitlines()
        col = lines[0].split("\t").index("ref_id")
        ref_ids = {line.split("\t")[col] for line in lines[1:]}
        assert ref_ids == {"Chr01_f1"}

    def test_recomputes_cache_with_unknown_left_names(self, tmp_path, monkeypatch):
        """A cached TSV whose ref_ids are not left contig names is discarded."""
        import gzip
        from dnadis.alignment.pairwise import pairwise_cache_is_current

        calls = self._stub_minimap2(monkeypatch)
        left_fasta, right_fasta, pair_prefix = self._write_pair(tmp_path)
        paf_gz = Path(str(pair_prefix) + ".paf.gz")
        with gzip.open(paf_gz, "wt") as fh:
            fh.write("Chr01_f1\t30000\t0\t20000\t+\tChr01_f1\t30000\t0\t20000\n")
        macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
        macro_tsv.write_text("contig\tcontig_len\tref_id\nChr01_f1\t30000\tchr01_f1\n")

        assert not pairwise_cache_is_current(macro_tsv, left_fasta, right_fasta)
        result = compute_pairwise_synteny(
            left_fasta=left_fasta, right_fasta=right_fasta,
            left_name="left", right_name="right",
            outprefix=pair_prefix, threads=1, **_CHAIN_KWARGS,
        )
        assert calls, "stale cache should have been recomputed"
        assert "chr01_f1" not in result.read_text()
        assert pairwise_cache_is_current(result, left_fasta, right_fasta)

    def test_creates_output_directory(self, tmp_path):
        """Should create the pairwise output directory if it doesn't exist."""
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        left_fasta.parent.mkdir(parents=True)
        right_fasta.parent.mkdir(parents=True)
        left_fasta.write_text(">chr1\nACGT\n")
        right_fasta.write_text(">chr1\nACGT\n")

        # Pre-create cached result so we don't need minimap2
        pair_prefix = tmp_path / "pairwise" / "subdir" / "left_vs_right"
        pair_prefix.parent.mkdir(parents=True, exist_ok=True)
        macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
        macro_tsv.write_text("contig\tcontig_len\tref_id\n")

        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            **_CHAIN_KWARGS,
        )
        assert result is not None
        assert result.exists()


class TestModeAwareCache:
    """Tests for cache validation across synteny_mode changes."""

    def _make_pair(self, tmp_path):
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        left_fasta.parent.mkdir(parents=True)
        right_fasta.parent.mkdir(parents=True)
        left_fasta.write_text(">chr1\nACGT\n")
        right_fasta.write_text(">chr1\nACGT\n")
        pair_prefix = tmp_path / "pairwise" / "left_vs_right"
        pair_prefix.parent.mkdir(parents=True)
        macro_tsv = Path(str(pair_prefix) + ".macro_blocks.tsv")
        macro_tsv.write_text("contig\tcontig_len\tref_id\n")
        return left_fasta, right_fasta, pair_prefix, macro_tsv

    def test_protein_mode_invalidates_nucleotide_cache(self, tmp_path):
        """When the cached TSV came from minimap2 (.paf.gz present, no
        .left.miniprot.paf.gz), a protein-mode rerun must invalidate the
        cache instead of reusing it."""
        left_fasta, right_fasta, pair_prefix, macro_tsv = self._make_pair(tmp_path)
        # Stamp the prior nucleotide intermediate.
        Path(str(pair_prefix) + ".paf.gz").write_bytes(b"stub")

        # No proteins_faa → protein dispatch returns None after invalidation.
        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            synteny_mode="protein",
            proteins_faa=None,
            **{k: v for k, v in _CHAIN_KWARGS.items() if k != "preset"},
            preset=_CHAIN_KWARGS["preset"],
        )
        # Protein dispatch returned None due to missing proteins_faa, but
        # the stale TSV must have been removed first.
        assert result is None
        assert not macro_tsv.exists()

    def test_nucleotide_mode_invalidates_protein_cache(self, tmp_path):
        """A protein-mode cache must be invalidated when running in
        nucleotide mode.  Verified via a sentinel string in the cached
        TSV — after invalidation the file is either deleted or rewritten,
        but the sentinel must not survive.
        """
        left_fasta, right_fasta, pair_prefix, macro_tsv = self._make_pair(tmp_path)
        sentinel = "STALE_PROTEIN_CACHE_DO_NOT_REUSE"
        macro_tsv.write_text(f"{sentinel}\n")
        # Stamp prior protein intermediates only.
        Path(str(pair_prefix) + ".left.miniprot.paf.gz").write_bytes(b"stub")
        Path(str(pair_prefix) + ".right.miniprot.paf.gz").write_bytes(b"stub")

        try:
            compute_pairwise_synteny(
                left_fasta=left_fasta,
                right_fasta=right_fasta,
                left_name="left",
                right_name="right",
                outprefix=pair_prefix,
                threads=1,
                synteny_mode="nucleotide",
                **_CHAIN_KWARGS,
            )
        except Exception:
            pass
        # Sentinel content must not survive (file deleted or rewritten).
        if macro_tsv.exists():
            assert sentinel not in macro_tsv.read_text()

    def test_protein_cache_reused_when_intermediates_present(self, tmp_path):
        """A protein-mode cache should be reused when both miniprot PAFs
        are present alongside the macro_blocks TSV."""
        left_fasta, right_fasta, pair_prefix, macro_tsv = self._make_pair(tmp_path)
        Path(str(pair_prefix) + ".left.miniprot.paf.gz").write_bytes(b"x")
        Path(str(pair_prefix) + ".right.miniprot.paf.gz").write_bytes(b"x")

        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            synteny_mode="protein",
            proteins_faa=Path("/dev/null"),  # not consulted on cache hit
            **{k: v for k, v in _CHAIN_KWARGS.items() if k != "preset"},
            preset=_CHAIN_KWARGS["preset"],
        )
        assert result == macro_tsv
        assert macro_tsv.exists()


class TestProteinPairwise:
    """Tests for protein-mode dispatch in compute_pairwise_synteny()."""

    def test_protein_mode_missing_proteins_faa_returns_none(self, tmp_path):
        """Protein mode with no proteins FASTA should warn and return None."""
        left_fasta = tmp_path / "left" / "left.chrs.fasta"
        right_fasta = tmp_path / "right" / "right.chrs.fasta"
        left_fasta.parent.mkdir(parents=True)
        right_fasta.parent.mkdir(parents=True)
        left_fasta.write_text(">chr1\nACGT\n")
        right_fasta.write_text(">chr1\nACGT\n")

        pair_prefix = tmp_path / "pairwise" / "left_vs_right"
        result = compute_pairwise_synteny(
            left_fasta=left_fasta,
            right_fasta=right_fasta,
            left_name="left",
            right_name="right",
            outprefix=pair_prefix,
            threads=1,
            synteny_mode="protein",
            proteins_faa=None,
            **{k: v for k, v in _CHAIN_KWARGS.items() if k != "preset"},
            preset=_CHAIN_KWARGS["preset"],
        )
        assert result is None

    def test_read_miniprot_protein_hits_parses_paf(self, tmp_path):
        """_read_miniprot_protein_hits should group hits by protein id."""
        from dnadis.alignment.pairwise import _read_miniprot_protein_hits

        paf = tmp_path / "x.paf"
        paf.write_text(
            "\n".join([
                # protein, plen, pstart, pend, strand, contig, clen, ts, te, m, alen, mq
                "geneA\t300\t0\t300\t+\tchr1\t1000000\t1000\t2000\t900\t1050\t60",
                "geneA\t300\t0\t300\t-\tchr2\t800000\t500000\t501000\t800\t1000\t40",
                "geneB\t250\t0\t250\t+\tchr1\t1000000\t5000\t5750\t700\t800\t60",
                "# comment line",
                "",
                "tooshort\t100\t0\t100",  # malformed: <12 fields, skipped
            ]) + "\n"
        )
        hits = _read_miniprot_protein_hits(paf)
        assert set(hits.keys()) == {"geneA", "geneB"}
        assert len(hits["geneA"]) == 2
        assert len(hits["geneB"]) == 1
        # First geneA hit: (contig, clen, ts, te, strand, matches, alen, mapq)
        assert hits["geneA"][0] == ("chr1", 1_000_000, 1000, 2000, "+", 900, 1050, 60)
        assert hits["geneA"][1][4] == "-"  # strand preserved

    def test_read_miniprot_protein_hits_strips_mrna_prefix(self, tmp_path):
        """mRNA:/transcript: prefixes on protein names should be stripped."""
        from dnadis.alignment.pairwise import _read_miniprot_protein_hits

        paf = tmp_path / "x.paf"
        paf.write_text(
            "mRNA:geneA\t300\t0\t300\t+\tchr1\t1000\t100\t400\t250\t300\t60\n"
            "transcript:geneB\t300\t0\t300\t+\tchr1\t1000\t500\t800\t250\t300\t60\n"
        )
        hits = _read_miniprot_protein_hits(paf)
        assert set(hits.keys()) == {"geneA", "geneB"}


class TestPairwiseImport:
    """Test that the module imports correctly."""

    def test_import(self):
        from dnadis.alignment.pairwise import compute_pairwise_synteny
        assert callable(compute_pairwise_synteny)

def test_write_fasta_if_changed_keeps_unchanged_file(tmp_path):
    import os
    from dnadis.utils.sequence_utils import write_fasta, write_fasta_if_changed

    seqs = {"chr1A": "ACGT" * 50, "chr2A": "GGCC" * 10}
    path = tmp_path / "x.fasta"
    assert write_fasta_if_changed(seqs, path)
    reference = tmp_path / "ref.fasta"
    write_fasta(seqs, reference)
    assert path.read_text() == reference.read_text()

    old = path.stat().st_mtime - 100
    os.utime(path, (old, old))
    assert not write_fasta_if_changed(seqs, path)
    assert path.stat().st_mtime == old

    # Same length and size, different name: rewritten.
    assert write_fasta_if_changed({"chr1B": seqs["chr1A"], "chr2A": seqs["chr2A"]}, path)
    assert path.read_text().startswith(">chr1B\n")


def test_minimap2_paf_reused_only_when_newer_than_inputs(tmp_path, monkeypatch):
    import os
    import dnadis.alignment.external_tools as et

    ref = tmp_path / "ref.fa"
    qry = tmp_path / "qry.fa"
    paf = tmp_path / "out.paf.gz"
    for p in (ref, qry, paf):
        p.write_text(">a\nACGT\n")

    class Realigned(Exception):
        pass

    def no_mapper():
        raise Realigned

    monkeypatch.setattr(et, "get_minimap2_exe", no_mapper)
    kwargs = dict(threads=1, preset="asm20", k=None, w=None,
                  err_path=tmp_path / "err.log")

    options = et.synteny_minimap2_options("asm20", None, None)
    et.synteny_options_record(paf).write_text(" ".join(options) + "\n")

    old = qry.stat().st_mtime - 100
    os.utime(ref, (old, old))
    os.utime(qry, (old, old))
    et.run_minimap2_synteny(ref, qry, paf, **kwargs)  # cached: no mapper call

    newer = paf.stat().st_mtime + 100
    os.utime(qry, (newer, newer))
    with pytest.raises(Realigned):
        et.run_minimap2_synteny(ref, qry, paf, **kwargs)


def test_minimap2_paf_reused_only_with_same_options(tmp_path, monkeypatch):
    import os
    import dnadis.alignment.external_tools as et

    ref = tmp_path / "ref.fa"
    qry = tmp_path / "qry.fa"
    paf = tmp_path / "out.paf.gz"
    for p in (ref, qry, paf):
        p.write_text(">a\nACGT\n")
    old = paf.stat().st_mtime - 100
    os.utime(ref, (old, old))
    os.utime(qry, (old, old))

    class Realigned(Exception):
        pass

    def no_mapper():
        raise Realigned

    monkeypatch.setattr(et, "get_minimap2_exe", no_mapper)
    kwargs = dict(threads=1, preset="asm20", k=None, w=None,
                  err_path=tmp_path / "err.log", permissive=True)
    record = et.synteny_options_record(paf)

    # No record: the PAF predates options records and is realigned.
    with pytest.raises(Realigned):
        et.run_minimap2_synteny(ref, qry, paf, **kwargs)

    # Record from other options (here without --no-long-join): realigned.
    opts = et.synteny_minimap2_options("asm20", None, None, permissive=True)
    record.write_text(" ".join(o for o in opts if o != "--no-long-join") + "\n")
    with pytest.raises(Realigned):
        et.run_minimap2_synteny(ref, qry, paf, **kwargs)

    record.write_text(" ".join(opts) + "\n")
    et.run_minimap2_synteny(ref, qry, paf, **kwargs)  # cached: no mapper call

    # Threads are not part of the record.
    et.run_minimap2_synteny(ref, qry, paf, **{**kwargs, "threads": 8})


def test_minimap2_synteny_writes_options_record(tmp_path, monkeypatch):
    import dnadis.alignment.external_tools as et

    calls = []

    def fake_run_to_gzip(cmd, gz_out, err_path):
        calls.append(cmd)
        gz_out.write_text("")

    monkeypatch.setattr(et, "get_minimap2_exe", lambda: "minimap2")
    monkeypatch.setattr(et, "run_to_gzip", fake_run_to_gzip)
    ref, qry, paf = tmp_path / "ref.fa", tmp_path / "qry.fa", tmp_path / "out.paf.gz"
    for p in (ref, qry):
        p.write_text(">a\nACGT\n")
    et.run_minimap2_synteny(ref, qry, paf, threads=4, preset="asm20", k=None, w=None,
                            err_path=tmp_path / "err.log", permissive=True)

    cmd = calls[0]
    assert "--no-long-join" in cmd
    assert cmd[-2:] == [str(ref), str(qry)]
    assert cmd[cmd.index("-t") + 1] == "4"
    assert cmd[cmd.index("-K") + 1] == "500M"
    assert et.synteny_options_match(
        paf, et.synteny_minimap2_options("asm20", None, None, permissive=True),
    )
    # The batch size is not part of the options record: it does not change
    # the alignments, so a PAF made with another -K stays valid.
    assert "-K" not in et.synteny_options_record(paf).read_text().split()


def test_query_batch_option_holds_whole_query(tmp_path, monkeypatch):
    import dnadis.alignment.external_tools as et
    import dnadis.utils.resource_estimation as re_

    def sized(name, n):
        p = tmp_path / name
        with p.open("wb") as fh:
            fh.truncate(n)
        return p

    ref = sized("ref.fa", 3_000_000_000)  # ~2.94 Gb
    small = sized("small.fa", 1000)
    gz = sized("qry.fa.gz", 1_500_000_000)  # ~6 Gb

    # Plenty of memory: the whole query (with a 10% margin) in one batch;
    # never below minimap2's own 500M.
    monkeypatch.setattr(et, "available_memory_gb", lambda: 1000.0)
    assert et.query_batch_option(ref, small) == ["-K", "500M"]
    assert et.query_batch_option(ref, gz) == ["-K", "6600M"]
    # Unknown memory: the whole query.
    monkeypatch.setattr(et, "available_memory_gb", lambda: None)
    assert et.query_batch_option(ref, gz) == ["-K", "6600M"]

    # Less memory: the largest batch that fits, at least 500M.
    monkeypatch.setattr(et, "available_memory_gb", lambda: 64.0)
    k = int(et.query_batch_option(ref, gz)[1].rstrip("M")) * 1_000_000
    assert 500_000_000 < k < 6_600_000_000
    assert re_.minimap2_memory_gb(2_940_000_000, k) <= 64.0 * 0.9 + 0.1  # -K rounds up to 1M
    monkeypatch.setattr(et, "available_memory_gb", lambda: 8.0)
    assert et.query_batch_option(ref, gz) == ["-K", "500M"]


def test_available_memory_prefers_slurm_allocation(monkeypatch):
    import dnadis.utils.resource_estimation as re_

    monkeypatch.setattr(re_, "_cgroup_memory_limits", lambda: [])
    monkeypatch.setattr(re_, "_physical_memory_bytes", lambda: 1_000_000_000_000)
    monkeypatch.setattr(re_, "_mem_available_bytes", lambda: 500_000_000_000)
    monkeypatch.delenv("SLURM_MEM_PER_CPU", raising=False)
    monkeypatch.setenv("SLURM_MEM_PER_NODE", "65536")
    assert re_.available_memory_gb() == 64.0
    monkeypatch.delenv("SLURM_MEM_PER_NODE")
    monkeypatch.setenv("SLURM_MEM_PER_CPU", "4096")
    monkeypatch.setenv("SLURM_CPUS_ON_NODE", "8")
    assert re_.available_memory_gb() == 32.0
    # A cgroup limit below the allocation (a salloc shell on a login node)
    # wins.
    monkeypatch.setattr(re_, "_cgroup_memory_limits", lambda: [16_000_000_000])
    assert re_.available_memory_gb() == 16.0

    # Outside SLURM: the smallest of RAM, cgroup limits and available memory.
    monkeypatch.delenv("SLURM_MEM_PER_CPU")
    monkeypatch.setattr(re_, "_cgroup_memory_limits", lambda: [64_000_000_000])
    assert re_.available_memory_gb() == 64.0
    monkeypatch.setattr(re_, "_cgroup_memory_limits", lambda: [])
    monkeypatch.setattr(re_, "_mem_available_bytes", lambda: 2_000_000_000)
    assert re_.available_memory_gb() == 2.0
    monkeypatch.setattr(re_, "_mem_available_bytes", lambda: None)
    monkeypatch.setattr(re_, "_physical_memory_bytes", lambda: 8_000_000_000)
    assert re_.available_memory_gb() == 8.0
    monkeypatch.setattr(re_, "_physical_memory_bytes", lambda: None)
    assert re_.available_memory_gb() is None


def _fake_cgroup_tree(tmp_path, fstype, options, cgroup_line, limits):
    """A /proc/self stand-in plus a cgroup hierarchy with *limits* set."""
    mnt = tmp_path / "cg"
    proc = tmp_path / "proc"
    proc.mkdir()
    (proc / "mountinfo").write_text(
        "25 1 8:1 / / rw,relatime shared:1 - ext4 /dev/sda1 rw\n"
        f"30 25 0:27 / {mnt} rw,nosuid shared:10 - {fstype} cgroup {options}\n"
    )
    (proc / "cgroup").write_text(cgroup_line + "\n")
    rel = cgroup_line.split(":", 2)[2].lstrip("/")
    (mnt / rel).mkdir(parents=True)
    for sub, (name, value) in limits.items():
        (mnt / sub / name).write_text(value + "\n")
    return proc


def test_cgroup_limits_include_ancestors_v1(tmp_path):
    """v1, memory co-mounted with other controllers: the user slice limit
    above an unlimited session scope counts."""
    from dnadis.utils.resource_estimation import _cgroup_memory_limits

    unlimited = "9223372036854771712"
    proc = _fake_cgroup_tree(
        tmp_path, "cgroup", "rw,cpuacct,blkio,memory,freezer",
        "3:cpuacct,blkio,memory,freezer:/user.slice/user-1.slice/session-2.scope",
        {
            "": ("memory.limit_in_bytes", unlimited),
            "user.slice": ("memory.limit_in_bytes", unlimited),
            "user.slice/user-1.slice": ("memory.limit_in_bytes", "137438949376"),
            "user.slice/user-1.slice/session-2.scope": ("memory.limit_in_bytes", unlimited),
        },
    )
    limits = _cgroup_memory_limits(proc)
    assert min(limits) == 137438949376


def test_cgroup_limits_include_ancestors_v2(tmp_path):
    """v2: a limit on the job above the step and task; "max" is no limit."""
    from dnadis.utils.resource_estimation import _cgroup_memory_limits

    proc = _fake_cgroup_tree(
        tmp_path, "cgroup2", "rw,nsdelegate",
        "0::/system.slice/job_1/step_0/task_0",
        {
            "system.slice/job_1": ("memory.max", "8589934592"),
            "system.slice/job_1/step_0": ("memory.max", "max"),
            "system.slice/job_1/step_0/task_0": ("memory.max", "max"),
        },
    )
    assert _cgroup_memory_limits(proc) == [8589934592]
    # No memory hierarchy mounted: no limits.
    (proc / "mountinfo").write_text("25 1 8:1 / / rw - ext4 /dev/sda1 rw\n")
    assert _cgroup_memory_limits(proc) == []


def test_minimap2_memory_small_query_costs_its_own_size():
    """A query smaller than the 500M batch floor holds only itself."""
    import dnadis.utils.resource_estimation as re_

    t, q = 150_000_000, 150_000_000
    assert re_.minimap2_memory_gb(t, 500_000_000, q) == pytest.approx(
        t * 8 / 1e9 + q * 1.1 * 15 / 1e9 + 2.0
    )
    # Without the query size, the batch is costed in full.
    assert re_.minimap2_memory_gb(t, 500_000_000) == pytest.approx(
        t * 8 / 1e9 + 0.5 * 15 + 2.0
    )
    assert re_.minimap2_request_gb(t, q) < 7.0


def test_minimap2_request_gets_whole_batch():
    """A job given the memory it requested aligns the whole query at once."""
    import math
    import dnadis.utils.resource_estimation as re_

    for target_bp, query_bp in [(3_500_000_000, 3_500_000_000),
                                (3_500_000_000, 7_000_000_000),
                                (100_000_000, 120_000_000)]:
        allocation = math.ceil(re_.minimap2_request_gb(target_bp, query_bp))
        assert re_.minimap2_batch_bp(target_bp, query_bp, allocation) >= (
            re_.minimap2_whole_batch_bp(query_bp) - 1
        )
        # The batch passed as -K is what the memory figure covers.
        assert re_.minimap2_memory_gb(
            target_bp, re_.minimap2_whole_batch_bp(query_bp), query_bp,
        ) <= allocation * re_._MM2_MEMORY_HEADROOM + 1e-6


def test_pairwise_cache_requires_same_options_record(tmp_path):
    import os
    import dnadis.alignment.external_tools as et
    import dnadis.alignment.pairwise as pw

    left = tmp_path / "left.fa"
    right = tmp_path / "right.fa"
    left.write_text(">chr1A\nACGT\n")
    right.write_text(">chr1A\nACGT\n")
    macro = tmp_path / "a_vs_b.macro_blocks.tsv"
    macro.write_text(
        "contig\tcontig_len\tref_id\nchr1A\t4\tchr1A\n"
    )
    old = macro.stat().st_mtime - 100
    os.utime(left, (old, old))
    os.utime(right, (old, old))
    opts = pw.pairwise_minimap2_options("asm20", None, None)
    record = et.synteny_options_record(macro)

    # No record (earlier version, or protein mode): recomputed, with or
    # without a PAF beside it.
    assert not pw.pairwise_cache_is_current(macro, left, right, opts)

    record.write_text(" ".join(o for o in opts if o != "--no-long-join") + "\n")
    assert not pw.pairwise_cache_is_current(macro, left, right, opts)

    # Options alone: written before chain identity was gap-compressed.
    record.write_text(" ".join(opts) + "\n")
    assert not pw.pairwise_cache_is_current(macro, left, right, opts)

    record.write_text(" ".join(pw.pairwise_tsv_record(opts)) + "\n")
    assert pw.pairwise_cache_is_current(macro, left, right, opts)

    # Protein mode: a TSV with a record was made in nucleotide mode.
    assert not pw.pairwise_cache_is_current(macro, left, right, None, protein=True)
    record.unlink()
    assert pw.pairwise_cache_is_current(macro, left, right, None, protein=True)


def test_protein_mode_recomputes_nucleotide_tsv_after_cleanup(tmp_path, monkeypatch):
    """With every pairwise PAF removed (as dnadis cleanup does), the options
    record still marks a TSV as nucleotide-made, so protein mode recomputes."""
    import os
    import dnadis.alignment.external_tools as et
    import dnadis.alignment.pairwise as pw

    left = tmp_path / "left.fa"
    right = tmp_path / "right.fa"
    faa = tmp_path / "prot.faa"
    left.write_text(">chr1A\nACGT\n")
    right.write_text(">ctg1\nACGT\n")
    faa.write_text(">p1\nMK\n")
    tsv = tmp_path / "a_vs_b.macro_blocks.tsv"
    tsv.write_text("contig\tcontig_len\tref_id\nctg1\t4\tchr1A\n")
    et.synteny_options_record(tsv).write_text("-c --no-long-join\n")
    old = tsv.stat().st_mtime - 100
    for p in (left, right):
        os.utime(p, (old, old))

    calls = []

    def fake_protein(**kw):
        calls.append(kw)
        return kw["outprefix"].with_suffix(".macro_blocks.tsv")

    monkeypatch.setattr(pw, "_compute_pairwise_synteny_protein", fake_protein)
    pw.compute_pairwise_synteny(
        left, right, "a", "b", tmp_path / "a_vs_b", 1,
        synteny_mode="protein", proteins_faa=faa,
    )
    assert len(calls) == 1
    assert not et.synteny_options_record(tsv).exists()


def test_pairwise_nucleotide_writes_tsv_record_and_reuses_without_paf(
    tmp_path, monkeypatch,
):
    """The TSV record survives cleanup removing the PAF."""
    import gzip
    import dnadis.alignment.external_tools as et
    import dnadis.alignment.pairwise as pw

    left = tmp_path / "left.fa"
    right = tmp_path / "right.fa"
    left.write_text(">chr1A\n" + "ACGT" * 50 + "\n")
    right.write_text(">ctg1\n" + "ACGT" * 50 + "\n")
    calls = []

    def fake_run_minimap2_synteny(ref, qry, paf_gz_out, **kw):
        calls.append(paf_gz_out)
        with gzip.open(paf_gz_out, "wt") as fh:
            fh.write("ctg1\t200\t0\t200\t+\tchr1A\t200\t0\t200\t200\t200\t60\n")

    monkeypatch.setattr(pw, "run_minimap2_synteny", fake_run_minimap2_synteny)
    prefix = tmp_path / "a_vs_b"
    kw = dict(preset="asm20", assign_minlen=1, assign_chain_min_bp=1)
    tsv = pw.compute_pairwise_synteny(left, right, "a", "b", prefix, 1, **kw)
    assert tsv is not None and len(calls) == 1
    opts = pw.pairwise_minimap2_options("asm20", None, None)
    assert et.synteny_options_match(tsv, pw.pairwise_tsv_record(opts))

    (tmp_path / "a_vs_b.paf.gz").unlink()  # as dnadis cleanup does
    assert pw.pairwise_cache_is_current(tsv, left, right, opts)
    assert pw.compute_pairwise_synteny(left, right, "a", "b", prefix, 1, **kw) == tsv
    assert len(calls) == 1

    # A record from other options: recomputed, and the record replaced.
    et.synteny_options_record(tsv).write_text("-c -x asm5\n")
    assert pw.compute_pairwise_synteny(left, right, "a", "b", prefix, 1, **kw) == tsv
    assert len(calls) == 2
    assert et.synteny_options_match(tsv, pw.pairwise_tsv_record(opts))
