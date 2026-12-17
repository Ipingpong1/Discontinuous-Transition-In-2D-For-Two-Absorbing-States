#!/usr/bin/env python3
"""Stage the core Zenodo record from an explicit list of project paths.

    python3 _deposit/tools/build_record1.py            # stage the tree, scrub, run the gate
    python3 _deposit/tools/build_record1.py --series   # also pack the time series (slow)

Output: _deposit/record1/dn-core/ (the tree) and _deposit/record1/*.tar.xz (time series).
The project is only read.  Paths keep their place relative to the project root, so the scripts run
unchanged.  Text files are rewritten so that no absolute path, account, host or address is left;
the gate then searches every staged file (archives, .npz members and PDF streams included).
"""
import argparse, fnmatch, json, os, re, shutil, subprocess, sys, tarfile, zipfile, zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STAGE = ROOT / "_deposit" / "record1"
TREE = STAGE / "dn-core"

# (source relative to the project root, patterns excluded below it)
COMMON_EX = ["__pycache__", "*.pyc", ".mplconfig", "*.o", ".directory", "submitted.json"]
INCLUDE = [
    ("dnsim.c", []), ("Makefile", []), ("profile.py", []), ("build.slurm", []),
    ("campaign/round2/dnsim.c", []),
    ("campaign/README.md", []),
    ("campaign/final", ["out", "logs", "dryrun"]),
    ("campaign/oneday", ["out", "logs", "sync.log", "dryrun"]),
    ("campaign/firstorder", ["out", "ckpt", "local", "*.png", "queue.log", "claims", "logs"]),
    ("campaign/v2", ["logs"]),
    ("campaign/v3", []),
    ("campaign/window_lifetimes", []),
    ("data/runs/E13_bulk05", []), ("data/runs/E14_drop05", []), ("data/runs/E15_orient", []),
    ("data/runs/E16_wall", []), ("data/runs/R2_seed22", []),
    ("data/figdata", []), ("data/snap", []),
    ("manuscript/figure_data", ["large_r025"]),
    ("manuscript/figcommon.py", []), ("manuscript/fig_relabel.py", []),
    ("manuscript/tools", []),
    ("manuscript_short/fig_collapse3.py", []),
]
INCLUDE += [(str(p.relative_to(ROOT)), []) for p in sorted((ROOT / "campaign").glob("*.py"))]
INCLUDE += [(str(p.relative_to(ROOT)), []) for p in sorted((ROOT / "manuscript").glob("fig_*.py"))
            if p.name not in ("fig_large.py", "fig_relabel.py")]
SERIES = {"final": "campaign/final/out", "oneday": "campaign/oneday/out"}

USER = "mo" + "2273"
SUBS = [  # order matters
    (re.compile(r"/home/%s/Desktop/dn/" % USER), ""),
    (re.compile(r"/home/%s/Desktop/dn\b" % USER), "."),
    (re.compile(r"~/Desktop/dn/"), ""),
    (re.compile(r"/scratch/%s\b" % USER), "$SCRATCH"),
    (re.compile(r"/home/%s\b" % USER), "$HOME"),
    (re.compile(r"/home/matias\b"), "$HOME"),
    (re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)*\.(edu|com|org|net)\b"), "USER@HOST"),
    (re.compile(r"\b%s\b" % USER), "USER"),
    (re.compile(r"torch_pr_[0-9]+_[a-z]+"), "SLURM_ACCOUNT"),
    (re.compile(r"\b[a-z0-9-]+\.hpc\.nyu\.edu\b"), "CLUSTER_HOST"),
]
GATE = re.compile(rb"%s|/home/[a-z0-9]|/scratch/[a-z0-9]|hpc\.nyu\.edu|torch_pr_|nyu\.edu|[A-Za-z0-9._%%+-]+@[A-Za-z0-9-]+\.(edu|com|org)\b"
                  % USER.encode())
GATE_OK = re.compile(rb"noreply@|@article|@misc|@book")  # nothing of this kind is expected; kept for clarity


def excluded(rel, patterns):
    parts = Path(rel).parts
    return any(fnmatch.fnmatch(part, pat) for part in parts for pat in patterns + COMMON_EX)


def is_elf(p):
    with open(p, "rb") as f:
        return f.read(4) == b"\x7fELF"


def stage():
    if TREE.exists():
        shutil.rmtree(TREE)
    n = 0
    skipped = {"symlink": 0, "binary": 0}
    for src, ex in INCLUDE:
        s = ROOT / src
        if not s.exists():
            sys.exit(f"missing: {src}")
        files = [s] if s.is_file() else sorted(p for p in s.rglob("*") if not p.is_dir() or p.is_symlink())
        for f in files:
            rel = f.relative_to(ROOT)
            sub = f.relative_to(s) if s.is_dir() else Path(f.name)
            if s.is_dir() and excluded(sub, ex):
                continue
            if any(q.is_symlink() for q in [f] + list(f.parents)[:len(sub.parts)]):
                skipped["symlink"] += 1
                continue
            if f.is_dir():
                continue
            if is_elf(f):
                skipped["binary"] += 1
                continue
            d = TREE / rel
            d.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, d)
            n += 1
    figs = TREE / "manuscript_short" / "figs"
    figs.mkdir(parents=True, exist_ok=True)
    for f in sorted((ROOT / "manuscript_short" / "figs").glob("*.pdf")):
        shutil.copy2(f, figs / f.name)
        n += 1
    print(f"staged {n} files; skipped {skipped}")


def scrub_text(b):
    try:
        t = b.decode("utf-8")
    except UnicodeDecodeError:
        return None
    if "\x00" in t:
        return None
    new = t
    for rx, rep in SUBS:
        new = rx.sub(rep, new)
    return new.encode("utf-8") if new != t else b


def scrub():
    changed = []
    for f in sorted(p for p in TREE.rglob("*") if p.is_file()):
        if f.suffix in (".npz", ".pdf", ".png", ".npy", ".xz"):
            continue
        b = f.read_bytes()
        new = scrub_text(b)
        if new is not None and new != b:
            st = f.stat()
            f.write_bytes(new)
            os.utime(f, (st.st_atime, st.st_mtime))
            changed.append(str(f.relative_to(TREE)))
    (STAGE / "scrubbed_files.txt").write_text("\n".join(changed) + "\n")
    print(f"scrubbed {len(changed)} files (list: _deposit/record1/scrubbed_files.txt)")


def blobs(f):
    b = f.read_bytes()
    yield "", b
    if f.suffix in (".npz", ".zip"):
        with zipfile.ZipFile(f) as z:
            for name in z.namelist():
                yield "::" + name, z.read(name)
    elif f.suffix == ".pdf":
        for m in re.finditer(rb"stream\r?\n", b):
            try:
                yield "::stream", zlib.decompressobj().decompress(b[m.end():m.end() + 4_000_000])
            except zlib.error:
                pass


def gate():
    hits = []
    for f in sorted(p for p in TREE.rglob("*") if p.is_file()):
        for tag, b in blobs(f):
            for m in GATE.finditer(b):
                hits.append((str(f.relative_to(TREE)) + tag, b[max(0, m.start() - 30):m.end() + 30]))
                break
    for name, ctx in hits[:60]:
        print("HIT", name, ctx)
    print(f"gate: {len(hits)} hits in the tree")
    return len(hits)


def pack_series():
    total = 0
    for name, src in SERIES.items():
        out = STAGE / f"timeseries_{name}.tar.xz"
        files = sorted((ROOT / src).glob("*.txt"))
        bad = 0
        tmp = STAGE / f"_ts_{name}"
        if tmp.exists():
            shutil.rmtree(tmp)
        dst = tmp / src
        dst.mkdir(parents=True)
        for f in files:
            b = f.read_bytes()
            new = scrub_text(b)
            if new is None:
                sys.exit(f"not text: {f}")
            if GATE.search(new):
                bad += 1
            (dst / f.name).write_bytes(new)
            os.utime(dst / f.name, (f.stat().st_atime, f.stat().st_mtime))
        subprocess.run(f"tar -C {tmp} -cf - {src} | xz -T0 -6 > {out}", shell=True, check=True)
        shutil.rmtree(tmp)
        total += bad
        print(f"{out.name}: {len(files)} files, {out.stat().st_size / 1e6:.1f} MB, gate hits {bad}")
    return total


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--series", action="store_true")
    ap.add_argument("--gate-only", action="store_true")
    a = ap.parse_args()
    if not a.gate_only:
        stage()
        scrub()
    bad = gate()
    if a.series:
        bad += pack_series()
    sys.exit(1 if bad else 0)
