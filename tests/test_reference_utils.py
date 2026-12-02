"""Tests for reference sequence naming: sex chromosomes."""
from __future__ import annotations

import pytest

from dnadis.utils.reference_utils import (
    bare_organelle_names_allowed,
    configure_sex_chromosomes,
    find_organelle_sequences,
    get_min_nuclear_chrom_length,
    is_nuclear_chromosome,
    is_sex_chromosome,
    ref_seq_kind,
    reference_species_tags,
    split_chrom_subgenome,
)


@pytest.fixture(autouse=True)
def _default_sex_chromosomes():
    configure_sex_chromosomes(None)
    yield
    configure_sex_chromosomes(None)


@pytest.mark.parametrize("ref_id", ["chrX", "chrY", "chrZ", "chrW", "chrU", "chrV",
                                    "ChrX", "CHRY", "chrz"])
def test_sex_chromosomes_are_nuclear(ref_id):
    assert is_nuclear_chromosome(ref_id)
    assert is_sex_chromosome(ref_id)
    assert ref_seq_kind(ref_id) == "nuclear"
    chrom, sub = split_chrom_subgenome(ref_id)
    assert chrom.lower() == ref_id.lower() and sub == "NA"


@pytest.mark.parametrize("ref_id", ["chrX_s1", "chrY_f2", "chrX_s2_c1"])
def test_sex_chromosome_contig_names_strip_to_the_chromosome(ref_id):
    assert split_chrom_subgenome(ref_id) == (ref_id[:4], "NA")


@pytest.mark.parametrize("ref_id", ["X", "V", "chrUn", "chrUn_KI270302v1",
                                    "chrY_KI270740v1_random", "chrXY", "chr1"])
def test_other_names_are_not_sex_chromosomes(ref_id):
    assert not is_sex_chromosome(ref_id)


def test_bare_roman_x_is_not_a_sex_chromosome():
    roman = ["I", "II", "IX", "X", "XI", "C", "M"]
    assert not any(is_nuclear_chromosome(i) for i in roman if i not in ("C", "M"))
    assert bare_organelle_names_allowed(roman)
    headers = [(i, "", 10**7) for i in roman[:-2]] + [("C", "", 140_000), ("M", "", 400_000)]
    assert find_organelle_sequences(headers) == {("chrC", None): "C", ("chrM", None): "M"}


def test_sex_chromosomes_give_no_species_tags():
    assert reference_species_tags(["chr1A", "chr1B", "chrX", "chrY"]) == {"A", "B"}
    assert reference_species_tags(["chr1", "chrZ", "chrW"]) == set()


def test_min_nuclear_length_ignores_sex_chromosomes():
    lengths = {"chr1": 200_000_000, "chr2": 50_000_000, "chrX": 150_000_000,
               "chrY": 20_000_000, "chrM": 16_569, "chrUn_1": 100_000}
    assert get_min_nuclear_chrom_length(lengths) == 50_000_000
    assert get_min_nuclear_chrom_length({"chrX": 10, "chrY": 5}) == 0


def test_roman_reference_has_no_sex_chromosomes():
    """chrV and chrX are chromosomes 5 and 10 in chrI..chrXVI references."""
    configure_sex_chromosomes([f"chr{r}" for r in ("I", "II", "III", "IV", "V", "X", "XVI")] + ["chrM"])
    assert not is_sex_chromosome("chrX") and not is_sex_chromosome("chrV")
    assert not is_nuclear_chromosome("chrV") and not is_nuclear_chromosome("chrIV")
    assert get_min_nuclear_chrom_length({"chrV": 10, "chrX": 20}) == 0


def test_lone_chrU_is_not_a_sex_chromosome():
    configure_sex_chromosomes(["chr2L", "chr2R", "chrX", "chrY", "chrU", "chrUextra"])
    assert is_sex_chromosome("chrX") and is_nuclear_chromosome("chrY")
    assert not is_sex_chromosome("chrU") and not is_nuclear_chromosome("chrU")


def test_uv_pair_is_sex_chromosomes():
    configure_sex_chromosomes(["chr1", "chr2", "chrU", "chrV"])
    assert is_sex_chromosome("chrU") and is_nuclear_chromosome("chrV")


def test_human_reference_keeps_x_and_y():
    configure_sex_chromosomes([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"])
    assert is_nuclear_chromosome("chrX") and is_sex_chromosome("chrY")
