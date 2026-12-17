"""Integrity check of simulator outputs in <campaign>/out.

    python3 validate_out.py lazy6 [lazy7 ...]

For every task of the manifest: the time series must contain no NUL bytes, only
complete numeric records with strictly increasing times, and either a final
"# done" line (run reached T or absorbed) or, for a task with a stop density,
a last record below that density.  Prints the tasks that fail; exit code 1 if any.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(path, stop):
    raw = path.read_bytes()
    if b"\x00" in raw:
        return "NUL bytes"
    done, last_t, last_rho, n = False, -1.0, None, 0
    for line in raw.decode(errors="replace").splitlines():
        if line.startswith("#"):
            done = done or line.startswith("# done")
            continue
        c = line.split()
        if len(c) != 5:
            return f"malformed record after t={last_t:.0f}"
        try:
            v = [float(x) for x in c]
        except ValueError:
            return f"non-numeric record after t={last_t:.0f}"
        if v[0] <= last_t:
            return f"time not increasing at t={v[0]:.0f}"
        last_t, last_rho, n = v[0], v[2], n + 1
    if n < 3:
        return "too few records"
    if not done and not (stop is not None and last_rho < stop):
        return f"incomplete: last t={last_t:.0f} rho={last_rho:.4f}"
    return None


def main():
    bad = 0
    for campaign in sys.argv[1:]:
        d = HERE / campaign
        total = 0
        for line in (d / "manifest.tsv").read_text().splitlines()[1:]:
            name, stop, _ = line.split("\t")
            total += 1
            path = d / "out" / f"{name}.txt"
            msg = "missing" if not path.exists() else check(path, None if stop == "-" else float(stop))
            if msg:
                bad += 1
                print(f"{campaign}/{name}: {msg}")
        print(f"{campaign}: {total} tasks checked")
    print("OK" if not bad else f"{bad} problems")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
