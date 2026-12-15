"""Shared helpers for scaffolding tests."""
from __future__ import annotations

from dnadis.utils.sequence_utils import read_fasta_sequences


def macro_row(contig, ref_start, ref_end, ref="chr1A", strand="+"):
    """A 19-field macro block tuple with reference coordinates."""
    span = ref_end - ref_start
    return (contig, span, ref, ref[:-1], ref[-1], strand, 1, 0, span, span,
            span, 0, 0, 0.9, 0.0, 1, 0, ref_start, ref_end)


def fake_ragtag(order, confidences, orients=None):
    """A stand-in for _run_ragtag_scaffold that writes RagTag's AGP (the
    contigs in ``order`` on chr1A, oriented + unless ``orients`` says
    otherwise) and its confidence file.  ``confidences`` maps each contig to
    its location confidence, or to (location, orientation) confidences."""
    orients = orients or {}
    def run(ref_chr_fasta, contigs_fasta, work_dir, threads):
        lengths = {k: len(v) for k, v in read_fasta_sequences(contigs_fasta).items()}
        work_dir.mkdir(parents=True, exist_ok=True)
        rows, pos = [], 1
        for i, contig in enumerate(order):
            if i:
                rows.append(f"chr1A_RagTag\t{pos}\t{pos + 99}\t{2 * i}\tU\t100\tscaffold\tyes\talign_genus")
                pos += 100
            n = lengths[contig]
            rows.append(f"chr1A_RagTag\t{pos}\t{pos + n - 1}\t{2 * i + 1}\tW\t{contig}\t1\t{n}\t{orients.get(contig, '+')}")
            pos += n
        agp = work_dir / "ragtag.scaffold.agp"
        agp.write_text("## agp-version 2.1\n" + "\n".join(rows) + "\n")
        (work_dir / "ragtag.scaffold.confidence.txt").write_text(
            "query\tgrouping_confidence\tlocation_confidence\torientation_confidence\n"
            + "".join(
                f"{c}\t1.0\t{v[0]}\t{v[1]}\n" if isinstance(v, tuple) else f"{c}\t1.0\t{v}\t1.0\n"
                for c, v in confidences.items()
            )
        )
        return agp
    return run
