"""Check this study's complete, flat release from an unmodified checkout."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "SHA256SUMS"


def snapshot():
    hashes = {}
    for path in sorted(ROOT.iterdir()):
        if not path.is_file() or path == MANIFEST:
            continue
        data = path.read_bytes()
        if path.suffix != ".png":
            data = data.replace(b"\r\n", b"\n")
        hashes[path.name] = sha256(data).hexdigest()
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true",
                        help="Maintainers only. Replace the reference after reviewing changes.")
    args = parser.parse_args()
    actual = snapshot()
    if args.write:
        MANIFEST.write_text("".join(f"{v}  {k}\n" for k, v in actual.items()),
                            encoding="utf-8", newline="\n")
        print("Wrote", len(actual), "checksums")
        return
    expected = {}
    for line in MANIFEST.read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if name in expected or len(digest) != 64:
            sys.exit("Invalid checksum entry for " + name)
        expected[name] = digest
    if not expected or expected != actual:
        for name in sorted(expected.keys() | actual.keys()):
            if expected.get(name) != actual.get(name):
                print(name, "missing" if name not in actual else
                      "extra" if name not in expected else "changed")
        sys.exit("Check failed. Compare with the original commit.")
    print("PASS", len(expected), "files including code, documentation, tables and figures")


if __name__ == "__main__":
    main()
