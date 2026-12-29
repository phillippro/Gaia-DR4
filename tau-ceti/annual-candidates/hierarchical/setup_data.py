"""Check the analysis snapshot (no network)."""

from pathlib import Path
import hashlib, zipfile, io

P = Path(__file__).parent
for line in (P / "inputs.sha256").read_text().splitlines():
    h, name = line.split()
    path = P / name
    if not path.exists():
        blob = b"".join(p.read_bytes() for p in sorted((P / "inputs").glob("part*")))
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            raw = z.read(name)
        if hashlib.sha256(raw).hexdigest() != h:
            raise ValueError(name)
        path.write_bytes(raw)
    if hashlib.sha256(path.read_bytes()).hexdigest() != h:
        raise ValueError(name)
    print("OK", name)
