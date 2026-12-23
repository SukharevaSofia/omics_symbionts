"""recruit() must build a complete mapping pipeline and reject non-gzip downloads.

No network and no bioinformatics tools: subprocess.run is replaced and only the
commands are inspected. Run:  python3 scripts/test_recruit.py
"""
import importlib.util
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).parent))
spec = importlib.util.spec_from_file_location("rv", Path(__file__).parent / "11_read_validation.py")
rv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rv)

calls = []


def fake_run(args, **kw):
    calls.append(args)
    if args[0] == "curl" and "-o" in args:          # download: second file is an error page
        out = Path(args[args.index("-o") + 1])
        out.write_bytes(b"<!DOCTYPE HTML>301" if "_2" in args[-1] else b"\x1f\x8bdata")
    return SimpleNamespace(stdout="", returncode=0)


with tempfile.TemporaryDirectory() as tmp:
    rv.subprocess.run = fake_run
    rv.READS = Path(tmp)
    (Path(tmp) / "ACC").mkdir()
    (Path(tmp) / "ACC" / "RUN.1.fastq.gz").write_bytes(b"<html>left over from a failed run</html>")
    rv.fastq_urls = lambda run: ["http://x/r_1.fastq.gz", "http://x/r_2.fastq.gz"]
    rv.genome_fna = lambda acc: Path(tmp) / "g.fna"
    bam, fa = rv.recruit("ACC", "RUN", "illumina", 3_000_000, 2)
    cmd = next(a[-1] for a in calls if a[0] == "bash" and "bwa mem" in a[-1])
    assert "samtools view -@ 2 -b -F 0x904 -" in cmd and f"samtools sort -@ 2 -o {bam} -" in cmd, cmd
    assert "RUN.0.fastq.gz" in cmd and "RUN.1.fastq.gz" not in cmd, "error page reached the mapper"
print("recruit() OK")
