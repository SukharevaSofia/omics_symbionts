"""Tests for the version-pinned downloader and species key, against a local server.

Usage:
    python -I scripts/test_fetch.py
"""
from __future__ import annotations

import importlib.util
import os
import re
import sys
import tempfile
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

TMP = tempfile.TemporaryDirectory()
os.environ["TGAP_RESULTS"] = TMP.name
os.environ.pop("TGAP_REFDATA", None)
sys.path.insert(0, str(Path(__file__).parent))
import common  # noqa: E402

common.CHUNK = 1000
common.time.sleep = lambda s: None
spec = importlib.util.spec_from_file_location(
    "fg", Path(__file__).parent / "00_fetch_genomes.py")
fg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fg)

OLD, NEW = b"o" * 9500, b"n" * 9700
STATE = {"stale_every": 0, "drop_every": 0, "n": 0}


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def reply(self, body: bool):
        data, mod = NEW, "new"
        m = re.match(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
        if m:
            STATE["n"] += 1
            if STATE["stale_every"] and STATE["n"] % STATE["stale_every"] == 0:
                data, mod = OLD, "old"
        lo, hi = (int(m[1]), min(int(m[2]), len(data) - 1)) if m else (0, len(data) - 1)
        self.send_response(206 if m else 200)
        self.send_header("Last-Modified", mod)
        self.send_header("Content-Length", str(hi - lo + 1))
        if m:
            self.send_header("Content-Range", f"bytes {lo}-{hi}/{len(data)}")
        self.end_headers()
        if body:
            out = data[lo:hi + 1]
            if m and STATE["drop_every"] and STATE["n"] % STATE["drop_every"] == 0:
                out = out[:len(out) // 2]
            self.wfile.write(out)

    def do_GET(self):
        self.reply(True)

    def do_HEAD(self):
        self.reply(False)


def fetched(name: str, **state) -> bytes:
    STATE.update({"stale_every": 0, "drop_every": 0, "n": 0}, **state)
    return common.fetch(URL, Path(TMP.name) / name, tries=20).read_bytes()


def test_clean_download():
    assert fetched("a") == NEW


def test_stale_mirror_is_never_spliced_in():
    assert fetched("b", stale_every=3) == NEW


def test_dropped_connections_are_retried():
    assert fetched("c", drop_every=3) == NEW


def test_chunks_of_an_older_version_are_discarded():
    d = Path(TMP.name) / "d.chunks" / "9500_old"
    d.mkdir(parents=True)
    (d / "00000").write_bytes(OLD[:1000])
    assert fetched("d") == NEW


def test_corrupt_summary_row_raises():
    p = Path(TMP.name) / "s.txt"
    p.write_text("# readme\n#a\tb\tc\n1\t2\t3\n1\t2\n")
    try:
        fg.load_summary("x", p)
    except ValueError:
        return
    raise AssertionError("malformed row was accepted")


def test_candidatus_species_key_keeps_the_epithet():
    key = lambda n: fg.species_key({"organism_name": n})  # noqa: E731
    assert key("Candidatus Carsonella ruddii PV") == "Ca. Carsonella ruddii"
    assert key("Buchnera aphidicola str. APS") == "Buchnera aphidicola"


if __name__ == "__main__":
    srv = ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    URL = f"http://127.0.0.1:{srv.server_port}/f"
    bad = 0
    for n, f in list(globals().items()):
        if n.startswith("test_"):
            try:
                f()
                print("PASS ", n)
            except Exception as e:  # noqa: BLE001
                bad += 1
                print("FAIL ", n, repr(e))
    print(f"\n{bad} failure(s)")
    sys.exit(bool(bad))
