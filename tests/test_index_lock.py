"""Index build locking.

Two concurrent bowtie2-build runs against the same prefix in the same directory
interleave their writes and silently corrupt the index. This happened for real: an
orphaned watcher process and a freshly started one each launched a build, producing
two containers writing the same .bt2.tmp files.

A clear refusal is far better than a corrupt index that aligns slightly wrong.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from sirna_ot.config import Bowtie2Config
from sirna_ot.enumerate.align import (
    Bowtie2Runner,
    IndexLockedError,
    _acquire_index_lock,
    build_index,
)


def runner_for(tmp_path: Path) -> Bowtie2Runner:
    return Bowtie2Runner(config=Bowtie2Config(), workdir=tmp_path)


def test_lock_is_exclusive(tmp_path):
    _acquire_index_lock(tmp_path, "transcripts")
    with pytest.raises(IndexLockedError, match="another process is building"):
        _acquire_index_lock(tmp_path, "transcripts")


def test_lock_error_says_how_to_recover(tmp_path):
    _acquire_index_lock(tmp_path, "transcripts")
    with pytest.raises(IndexLockedError, match="delete .*transcripts.build.lock"):
        _acquire_index_lock(tmp_path, "transcripts")


def test_different_prefixes_do_not_block_each_other(tmp_path):
    _acquire_index_lock(tmp_path, "human")
    _acquire_index_lock(tmp_path, "rat")  # must not raise


def test_existing_index_short_circuits_without_running_the_aligner(tmp_path):
    """An already-built index must not be rebuilt, and must not need a container."""
    (tmp_path / "transcripts.1.bt2").write_bytes(b"stub")
    result = build_index(runner_for(tmp_path), tmp_path / "ref.fa", "transcripts")
    assert result == tmp_path / "transcripts"
    # No lock should be left behind.
    assert not (tmp_path / "transcripts.build.lock").exists()


def test_large_index_variant_is_also_recognised(tmp_path):
    """Big references produce .bt2l, not .bt2 -- both count as built."""
    (tmp_path / "transcripts.1.bt2l").write_bytes(b"stub")
    build_index(runner_for(tmp_path), tmp_path / "ref.fa", "transcripts")
    assert not (tmp_path / "transcripts.build.lock").exists()


def test_lock_is_released_when_the_build_fails(tmp_path):
    """A failed build must not leave the prefix permanently locked."""
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">a\nACGT\n", encoding="utf-8")

    class _Failing(Bowtie2Runner):
        def run(self, tool, args):
            raise RuntimeError("simulated aligner failure")

    failing = _Failing(config=Bowtie2Config(), workdir=tmp_path)
    with pytest.raises(RuntimeError, match="simulated"):
        build_index(failing, fasta, "transcripts")
    assert not (tmp_path / "transcripts.build.lock").exists()
    # And a retry is possible rather than blocked by a stale lock.
    _acquire_index_lock(tmp_path, "transcripts")


def test_stale_tmp_files_are_cleared_before_building(tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">a\nACGT\n", encoding="utf-8")
    stale = tmp_path / "transcripts.4.bt2.tmp"
    stale.write_bytes(b"partial output from an interrupted build")

    seen: dict[str, bool] = {}

    class _Recording(Bowtie2Runner):
        def run(self, tool, args):
            seen["tmp_present"] = stale.exists()
            (tmp_path / "transcripts.1.bt2").write_bytes(b"built")
            return None

    build_index(_Recording(config=Bowtie2Config(), workdir=tmp_path), fasta, "transcripts")
    assert seen["tmp_present"] is False
