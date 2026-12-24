"""CPIN extension end-to-end: every reference genome must call its species.

The CPIN reference genomes live in the gitignored ``D2_ani/genomes/``
directory (copied in by the CPIN build); each test skips when its genome is
absent, so CI stays green without the large fixtures.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gside.config import which as _which

_REPO = Path(__file__).resolve().parents[2]
_GENOMES = _REPO / "data" / "db" / "D2_ani" / "genomes"
_CPIN_DB = _REPO / "data" / "db" / "D1_marker" / "cpin"
_HAS_BLASTN = _which("blastn") is not None

_EXPECTED: dict[str, str] = {
    # CPIN bacteria (RefSeq reference strains used to extract the markers)
    "GCF_000742195.1": "Brucella",
    "GCF_000195955.2": "Mycobacterium_tuberculosis",
    "GCF_000008685.2": "Borreliella_burgdorferi",
    "GCF_000834295.1": "Yersinia_pseudotuberculosis",
    "GCF_011064845.1": "Citrobacter",
    "GCF_000013125.1": "Anaplasmataceae",
    "GCF_988247085.1": "Escherichia_albertii",
    "GCF_057076405.1": "Plesiomonas_shigelloides",
    "GCF_002796765.2": "Vibrio_fluvialis",
    "GCF_000833335.1": "Francisella_tularensis",
    "GCF_000011705.1": "Burkholderia_mallei",
    "GCF_000194745.1": "Burkholderia_gladioli",
    "GCF_000009805.1": "Nocardia",
    "GCF_058804955.1": "Bartonella",
    "GCF_044059125.1": "Rickettsiaceae",
    "GCF_000191925.1": "Chlamydia_psittaci",
    "GCF_000008745.1": "Chlamydia_pneumoniae",
    "GCF_000009065.1": "Yersinia_pestis",
    # CPIN fungi (ITS barcodes)
    "GCF_000149245.1": "Cryptococcus",
    "GCF_000002655.1": "Aspergillus",
    "GCF_001477535.1": "Pneumocystis",
    "GCF_000149335.2": "Coccidioides",
    "GCF_000150115.1": "Histoplasma",
    "GCF_000003525.1": "Blastomyces",
    "GCF_000150705.2": "Paracoccidioides",
    "GCF_046127475.1": "Talaromyces_marneffei",
    "GCF_000835555.1": "Rhinocladiella",
    "GCF_000835475.1": "Cladophialophora",
    "GCF_000182965.3": "Candida",
    "GCF_050370095.1": "Fusarium",
    "GCF_000961545.1": "Sporothrix",
    # pre-existing coverage regression (bundled panel genomes)
    "GCF_000005845.2": "Escherichia_coli",
    "GCF_000006745.1": "Vibrio_cholerae",
    "GCF_000006945.2": "Salmonella_enterica",
    "GCF_000009005.1": "Staphylococcus_aureus",
    "GCF_000009085.1": "Campylobacter_jejuni",
    "GCF_000465235.1": "Campylobacter_coli",
}


def _genome(accession: str) -> Path | None:
    matches = sorted(_GENOMES.glob(f"{accession}*.fna"))
    return matches[0] if matches else None


# These reference assemblies omit the rDNA tandem repeat, so the ITS barcode
# cannot self-validate against them (blastn finds zero ITS hits). The markers
# come from type/clinical strain records and are validated by the inter-genus
# cross matrix instead.
_RDNA_ABSENT_ASSEMBLIES = {
    "GCF_046127475.1",  # Talaromyces marneffei ATCC 18224 (2024 assembly)
    "GCF_000835555.1",  # Rhinocladiella mackenziei CBS 650.93
}


@pytest.mark.skipif(not _HAS_BLASTN, reason="blastn not available")
@pytest.mark.parametrize("accession,expected", sorted(_EXPECTED.items()))
def test_reference_genome_calls_expected_species(accession: str, expected: str):
    genome = _genome(accession)
    if genome is None:
        pytest.skip(f"{accession} not provisioned locally")
    if accession in _RDNA_ABSENT_ASSEMBLIES:
        pytest.skip(f"{accession} assembly lacks the rDNA cluster (ITS not testable)")
    from gside.analysis.multigene_identifier import identify_multigene

    cpin_species = expected not in {
        "Escherichia_coli",
        "Vibrio_cholerae",
        "Salmonella",
        "Salmonella_enterica",
        "Staphylococcus_aureus",
        "Campylobacter_jejuni",
        "Campylobacter_coli",
    }
    if accession == "GCF_000009065.1":  # pestis needs default markers to exclude ptb
        marker_db = [str(_REPO / "data/db/D1_marker/default"), str(_CPIN_DB)]
    elif cpin_species:
        marker_db = str(_CPIN_DB)
    else:
        marker_db = None
    result = (
        identify_multigene(str(genome), marker_db=marker_db).to_dict()
        if marker_db
        else identify_multigene(str(genome)).to_dict()
    )
    assert result["species"] == expected, (
        f"{accession} called {result['species']} "
        f"(confidence={result['confidence']}, rule={result['matched_rule']!r})"
    )


def _cpin_gene_seq(gene: str) -> str:
    """Gene sequence from cpin, falling back to the default database.

    Citrobacter/MTBC/C. pneumoniae moved to default while cpin still
    extends it, so the shared rules must be testable from either DB.
    """
    default_db = _REPO / "data" / "db" / "D1_marker" / "default"
    for root, prefix in ((_CPIN_DB, "cpin_markers"), (default_db, "species_markers_v2")):
        blocks = (root / "markers.fasta").read_text(encoding="utf-8").split(">")
        start = f"gside|db={prefix}|gene={gene}|"
        block = next((b for b in blocks if b.startswith(start)), None)
        if block is not None:
            return block.split("\n", 1)[1].replace("\n", "")
    raise KeyError(gene)


@pytest.mark.skipif(not _HAS_BLASTN, reason="blastn not available")
class TestCpinBarcodeRules:
    """The 1-2 gene genus/family barcodes fire on their own marker sequences."""

    def test_16s_rickettsiaceae_calls_family(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "rickettsiaceae.fna"
        q.write_text(f">r16s\n{_cpin_gene_seq('16s-rickettsiaceae')}\n")
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Rickettsiaceae"

    def test_16s_anaplasmataceae_calls_family(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "anaplasmataceae.fna"
        q.write_text(f">a16s\n{_cpin_gene_seq('16s-anaplasmataceae')}\n")
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Anaplasmataceae"

    def test_hsp65_alone_calls_nocardia(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "nocardia.fna"
        q.write_text(f">hsp65\n{_cpin_gene_seq('hsp65')}\n")
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Nocardia"

    def test_bartonella_pair_calls_genus(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "bartonella.fna"
        q.write_text(
            f">gltA\n{_cpin_gene_seq('glta-bartonella')}\n>rpoB\n{_cpin_gene_seq('rpob-bh')}\n"
        )
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Bartonella"

    def test_bena_alone_calls_aspergillus(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "aspergillus.fna"
        q.write_text(f">benA\n{_cpin_gene_seq('bena-aspergillus')}\n")
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Aspergillus"

    def test_tef1_alone_calls_fusarium(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "fusarium.fna"
        q.write_text(f">tef1\n{_cpin_gene_seq('tef1-fusarium')}\n")
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Fusarium"

    def test_aeromonas_species_barcodes(self, tmp_path):
        """Each Aeromonas species marker calls its own species, not the genus."""
        from gside.analysis.multigene_identifier import identify_multigene

        markers = {
            "Aeromonas_hydrophila": "gyrb-ahyd",
            "Aeromonas_caviae": "gyrb-acav",
            "Aeromonas_veronii": "rpob-aver",
            "Aeromonas_dhakensis": "gyrb-adha",
            "Aeromonas_jandaei": "gyrb-ajan",
            "Aeromonas_schubertii": "gyrb-asch",
            "Aeromonas_salmonicida": "gyrb-asal",
        }
        for expected, gene in markers.items():
            q = tmp_path / f"{gene}.fna"
            q.write_text(f">{gene}\n{_cpin_gene_seq(gene)}\n")
            r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
            assert r["species"] == expected

    def test_mtlsu_alone_calls_pneumocystis(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "pneumocystis.fna"
        q.write_text(f">mtLSU\n{_cpin_gene_seq('mtlsu-pneumocystis')}\n")
        r = identify_multigene(str(q), marker_db=str(_CPIN_DB)).to_dict()
        assert r["species"] == "Pneumocystis"

    def test_cdsa_alone_calls_citrobacter(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "citrobacter.fna"
        q.write_text(f">cdsA\n{_cpin_gene_seq('cdsa-citrobacter')}\n")
        default_db = _REPO / "data" / "db" / "D1_marker" / "default"
        r = identify_multigene(str(q), marker_db=str(default_db)).to_dict()
        assert r["species"] == "Citrobacter"

    def test_is1081_calls_mtb_complex(self, tmp_path):
        from gside.analysis.multigene_identifier import identify_multigene

        q = tmp_path / "mtbc.fna"
        q.write_text(f">IS1081\n{_cpin_gene_seq('is1081')}\n")
        default_db = _REPO / "data" / "db" / "D1_marker" / "default"
        r = identify_multigene(str(q), marker_db=str(default_db)).to_dict()
        assert r["species"] == "Mycobacterium_tuberculosis"
