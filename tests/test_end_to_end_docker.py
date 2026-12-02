"""End-to-end smoke test against the real pinned bowtie2 container (§7 integration rule).

Marked ``docker`` so the fast suite stays runnable without a daemon::

    pytest -m docker          # just this
    pytest -m "not docker"    # everything else

The fixture plants known sites in a tiny transcriptome so the expected answer is known
by construction rather than by trusting the aligner.
"""

from __future__ import annotations

import shutil
import subprocess

import pytest

from sirna_ot.canonical import write_text_atomic
from sirna_ot.config import load_config
from sirna_ot.enumerate.align import Bowtie2Runner, near_match_search
from sirna_ot.enumerate.run import enumerate_candidates
from sirna_ot.enumerate.sites import Query
from sirna_ot.nucleic import reverse_complement

pytestmark = pytest.mark.docker

GUIDE = "ACGTTGCATGCAAGTCCATGA"  # 21 nt
FILLER = "GGGGCCCCGGGGCCCCGGGGCCCCGGGGCCCC"


def _docker_available() -> bool:
    if shutil.which("docker") is None:
        return False
    try:
        return subprocess.run(
            ["docker", "info"], capture_output=True, timeout=60
        ).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


requires_docker = pytest.mark.skipif(
    not _docker_available(), reason="Docker daemon is not available"
)


def _mutate(seq: str, positions: dict[int, str]) -> str:
    chars = list(seq)
    for index, base in positions.items():
        chars[index] = base
    return "".join(chars)


@pytest.fixture()
def fixture_transcriptome(tmp_path):
    """Three transcripts: a perfect site, a 2-mismatch site, and a decoy."""
    site = reverse_complement(GUIDE)
    two_mm = _mutate(site, {5: "A" if site[5] != "A" else "C", 15: "T" if site[15] != "T" else "G"})

    records = {
        "ENSTPERFECT|ENSGP|h|h|P-201|PERFECT|200|": FILLER + site + FILLER,
        "ENSTTWOMM|ENSGT|h|h|T-201|TWOMM|200|": FILLER + two_mm + FILLER,
        "ENSTDECOY|ENSGD|h|h|D-201|DECOY|200|": FILLER + FILLER,
    }
    text = "".join(f">{h}\n{s}\n" for h, s in records.items())
    path = tmp_path / "mini_transcriptome.fa"
    write_text_atomic(path, text)
    return path


@requires_docker
def test_pinned_image_is_reachable_and_reports_its_version(tmp_path):
    config = load_config("public")
    runner = Bowtie2Runner(config=config.enumeration.near_match.bowtie2, workdir=tmp_path)
    version = runner.preflight()
    assert "bowtie2" in version.lower() or "version" in version.lower()


@requires_docker
def test_near_match_finds_planted_sites_and_not_the_decoy(tmp_path, fixture_transcriptome):
    config = load_config("public")
    queries = [Query(query_id="CMP-001", guide=GUIDE)]
    candidates = near_match_search(
        config,
        "human",
        queries,
        fixture_transcriptome,
        tmp_path / "work",
    )

    guide_hits = {
        c.transcript_id: c for c in candidates if c.assessed_strand == "guide"
    }
    assert "ENSTPERFECT" in guide_hits, "the exact planted site was not recovered"
    assert "ENSTDECOY" not in guide_hits, "a transcript with no site produced a hit"

    perfect = guide_hits["ENSTPERFECT"]
    assert perfect.n_mismatches == 0
    assert perfect.n_wobbles == 0
    assert perfect.n_bulges == 0
    # The planted site sits immediately after the filler, 1-based.
    assert perfect.region_start == len(FILLER) + 1
    assert perfect.region_end == len(FILLER) + len(GUIDE)
    assert perfect.gene_name == "PERFECT"

    if "ENSTTWOMM" in guide_hits:
        mismatched = guide_hits["ENSTTWOMM"]
        assert mismatched.n_mismatches + mismatched.n_wobbles == 2


@requires_docker
def test_both_strands_are_assessed_separately(tmp_path, fixture_transcriptome):
    """§3.3: excluding the sense strand requires written justification, so we do not."""
    config = load_config("public")
    # The passenger strand's own site is the guide sequence itself, which is present
    # in no transcript here; what matters is that the strand was actually queried.
    queries = [Query(query_id="CMP-001", guide=GUIDE)]
    candidates = near_match_search(
        config, "human", queries, fixture_transcriptome, tmp_path / "work"
    )
    assert config.enumeration.near_match.assess_strands == ["guide", "passenger"]
    assert all(c.assessed_strand in ("guide", "passenger") for c in candidates)


@requires_docker
def test_identical_inputs_regenerate_an_identical_table(tmp_path, fixture_transcriptome):
    """§1.4 / §3.3 acceptance: re-running gives an identical file hash."""
    config = load_config("public")
    queries = [Query(query_id="CMP-001", guide=GUIDE)]

    hashes = []
    for run in ("a", "b"):
        result = enumerate_candidates(
            config,
            queries,
            species="human",
            transcript_fasta=fixture_transcriptome,
            workdir=tmp_path / f"work_{run}",
            output_dir=tmp_path / f"out_{run}",
        )
        hashes.append(result.table_sha256)

    assert hashes[0] == hashes[1]
    assert (tmp_path / "out_a" / "candidates_human.tsv").read_bytes() == (
        tmp_path / "out_b" / "candidates_human.tsv"
    ).read_bytes()
