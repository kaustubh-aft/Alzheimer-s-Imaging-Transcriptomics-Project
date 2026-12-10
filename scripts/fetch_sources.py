"""Download or validate the exact public source files used in this audit."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.error import URLError
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]


def verified(path, source):
    if not path.is_file() or path.stat().st_size != source["bytes"]:
        return False
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() == source["sha256"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "data/raw")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    for source in json.loads((ROOT / "SOURCES.json").read_text()):
        path = args.raw_dir / source["file"]
        if not verified(path, source):
            if args.verify_only or path.exists():
                raise SystemExit(f"Missing or checksum mismatch: {path}")
            temporary = path.with_suffix(path.suffix + ".part")
            try:
                request = Request(source["url"], headers={"User-Agent": "Alzheimer-imaging-verification/1.0"})
                try:
                    with urlopen(request, timeout=45) as response:
                        payload = response.read(source["bytes"] + 1)
                except (URLError, TimeoutError) as error:
                    raise SystemExit(f"Download failed for {path.name}: {error}") from error
                temporary.write_bytes(payload)
                if not verified(temporary, source):
                    raise SystemExit(f"Remote bytes differ from frozen source: {path.name}")
                temporary.replace(path)
            finally:
                temporary.unlink(missing_ok=True)
        print(f"Verified {path.name}")


if __name__ == "__main__":
    main()
