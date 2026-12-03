"""Download retry and resume tests.

A real transfer failed mid-flight with a connection reset from the mirror and, having
no retry, discarded ~68 MiB. These tests pin the behaviour that replaced it. They use
a local HTTP server rather than mocks, so Range handling, 206 responses and mid-stream
disconnects are exercised for real.
"""

from __future__ import annotations

import hashlib
import threading
from functools import partial
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import pytest

from sirna_ot.refdata.fetch import (
    ReferenceFetchError,
    _download_parallel,
    _fetch_range,
    _probe,
)

PAYLOAD = bytes((i * 7 + 11) % 256 for i in range(300_000))
EXPECTED_SHA = hashlib.sha256(PAYLOAD).hexdigest()


class _Handler(BaseHTTPRequestHandler):
    """Serves PAYLOAD with Range support, failing the first N range requests."""

    def log_message(self, *args):  # silence the test run
        pass

    def _range(self):
        header = self.headers.get("Range", "")
        if not header.startswith("bytes="):
            return None
        lo, _, hi = header[len("bytes=") :].partition("-")
        return int(lo), int(hi)

    def do_HEAD(self):
        self.send_response(200)
        self.send_header("Content-Length", str(len(PAYLOAD)))
        self.send_header("Accept-Ranges", "bytes")
        self.end_headers()

    def do_GET(self):
        state = self.server.state
        rng = self._range()

        with state["lock"]:
            state["requests"] += 1
            should_fail = state["fail_remaining"] > 0
            if should_fail:
                state["fail_remaining"] -= 1

        if should_fail:
            # Reset mid-stream, exactly like the real failure.
            self.send_response(206 if rng else 200)
            self.send_header("Content-Length", str(len(PAYLOAD)))
            self.end_headers()
            try:
                self.wfile.write(b"\x00" * 16)
                self.wfile.flush()
            except OSError:
                pass
            self.close_connection = True
            return

        if rng:
            lo, hi = rng
            body = PAYLOAD[lo : hi + 1]
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {lo}-{hi}/{len(PAYLOAD)}")
        else:
            body = PAYLOAD
            self.send_response(200)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


@pytest.fixture()
def server():
    httpd = HTTPServer(("127.0.0.1", 0), _Handler)
    httpd.state = {"requests": 0, "fail_remaining": 0, "lock": threading.Lock()}
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield httpd
    httpd.shutdown()
    httpd.server_close()


def url_of(server) -> str:
    host, port = server.server_address
    return f"http://{host}:{port}/payload.bin"


def test_probe_reports_length_and_range_support(server):
    total, supports_range = _probe(url_of(server))
    assert total == len(PAYLOAD)
    assert supports_range is True


def test_parallel_download_reproduces_the_payload_exactly(tmp_path, server):
    destination = tmp_path / "out.bin"
    checksum, size = _download_parallel(
        url_of(server), destination, len(PAYLOAD), connections=4, chunk_size=32_768
    )
    assert size == len(PAYLOAD)
    assert checksum == EXPECTED_SHA
    assert destination.read_bytes() == PAYLOAD


def test_chunk_order_is_byte_identical_regardless_of_completion_order(tmp_path, server):
    """Parts are assembled by index, never by whichever finished first."""
    a = tmp_path / "a.bin"
    b = tmp_path / "b.bin"
    _download_parallel(url_of(server), a, len(PAYLOAD), connections=1, chunk_size=8192)
    _download_parallel(url_of(server), b, len(PAYLOAD), connections=8, chunk_size=8192)
    assert a.read_bytes() == b.read_bytes() == PAYLOAD


def test_transient_failures_are_retried(tmp_path, server):
    """The real incident: the mirror drops connections. It must not lose the transfer."""
    server.state["fail_remaining"] = 5
    destination = tmp_path / "out.bin"
    checksum, _ = _download_parallel(
        url_of(server), destination, len(PAYLOAD), connections=4, chunk_size=32_768
    )
    assert checksum == EXPECTED_SHA
    assert server.state["fail_remaining"] == 0  # the failures really did happen


def test_completed_chunks_are_reused_on_a_second_run(tmp_path, server):
    """Resume: a restart must not refetch bytes already on disk."""
    destination = tmp_path / "out.bin"
    _download_parallel(
        url_of(server), destination, len(PAYLOAD), connections=2, chunk_size=32_768
    )
    first_pass = server.state["requests"]
    assert first_pass > 0

    # Simulate an interrupted run: the assembled file is gone, parts remain.
    destination.unlink()
    parts_dir = tmp_path / f".parts-{destination.name}"
    parts_dir.mkdir(exist_ok=True)
    # Rebuild the part files as a half-finished run would have left them.
    chunk = 32_768
    kept = 0
    for index, start in enumerate(range(0, len(PAYLOAD), chunk)):
        end = min(start + chunk, len(PAYLOAD)) - 1
        if index % 2 == 0:
            (parts_dir / f"part-{index:04d}").write_bytes(PAYLOAD[start : end + 1])
            kept += 1
    before = server.state["requests"]

    checksum, _ = _download_parallel(
        url_of(server), destination, len(PAYLOAD), connections=2, chunk_size=chunk
    )
    assert checksum == EXPECTED_SHA
    refetched = server.state["requests"] - before
    assert refetched < first_pass, "resume refetched everything"
    assert kept > 0


def test_parts_survive_a_failure_so_the_next_run_can_resume(tmp_path, server):
    """On give-up the parts directory must be left behind, not cleaned away."""
    server.state["fail_remaining"] = 10_000  # never succeeds
    destination = tmp_path / "out.bin"
    with pytest.raises(ReferenceFetchError):
        # attempts=2 keeps the test fast. The retry logic is exercised by
        # test_transient_failures_are_retried; what matters here is the cleanup path.
        _download_parallel(
            url_of(server),
            destination,
            len(PAYLOAD),
            connections=2,
            chunk_size=100_000,
            attempts=2,
        )
    assert (tmp_path / f".parts-{destination.name}").exists()
    assert not destination.exists()


def test_exhausted_retries_raise_a_clear_error(tmp_path, server):
    server.state["fail_remaining"] = 10_000
    with pytest.raises(ReferenceFetchError, match="after .* attempts"):
        _fetch_range(url_of(server), 0, 999, tmp_path / "p", attempts=2)


def test_already_complete_chunk_makes_no_request(tmp_path, server):
    path = tmp_path / "part"
    path.write_bytes(PAYLOAD[:1000])
    before = server.state["requests"]
    written = _fetch_range(url_of(server), 0, 999, path)
    assert written == 0
    assert server.state["requests"] == before
