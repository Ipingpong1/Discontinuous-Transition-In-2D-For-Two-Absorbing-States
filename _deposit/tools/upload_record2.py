#!/usr/bin/env python3
"""Upload the block maps to the Zenodo draft, one archive at a time.

    python3 _deposit/tools/upload_record2.py --dry-run     # build and check every archive list, upload nothing
    python3 _deposit/tools/upload_record2.py --check       # asks for the token, shows both drafts, uploads nothing
    python3 _deposit/tools/upload_record2.py --core        # core record first, then the block maps; never publishes
    python3 _deposit/tools/upload_record2.py               # block maps only

For each run family it builds one tar archive in _deposit/record2/tmp (largest 7.6 GB), uploads it to
the draft's file bucket, compares the checksum Zenodo returns with the local one, and deletes the
archive.  Files already in the draft with the right size and checksum are skipped, so the script can
be stopped and started again.  It uploads README.md, SHA256SUMS and archives.tsv last.  It does not
publish the record and it does not change its metadata.

The token is typed at the prompt (not shown, not stored, not put on a command line).  It needs the
scope deposit:write only.  Create it at https://zenodo.org/account/settings/applications/tokens/new/
and delete it there when the upload is done.
"""
import argparse, getpass, hashlib, json, os, re, shutil, subprocess, sys, tarfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REC = ROOT / "_deposit" / "record2"
TMP = REC / "tmp"
API = "https://zenodo.org/api"
CORE = "25205821"                  # DOI 10.5281/zenodo.25205821
DEPOSITION = "25205880"            # DOI 10.5281/zenodo.25205880


def families():
    """archive name -> sorted list of member files, exactly as counted in archives.tsv"""
    groups = {}
    for camp in ("final", "oneday"):
        names = sorted(json.load(open(ROOT / "campaign" / camp / "families.json")), key=len, reverse=True)
        for f in sorted((ROOT / "campaign" / camp / "out").glob("*.npz")):
            fam = next((x for x in names if f.name.startswith(x + "_")), None)
            if fam is None:
                fam = re.split(r"_(?:g[0-9.]+|L[0-9]+)", f.name)[0]
            groups.setdefault(f"blockmaps_{camp}_{fam}.tar", []).append(f)
    return groups


def check_against_list(groups):
    rows = [l.split("\t") for l in (REC / "archives.tsv").read_text().splitlines()[1:]]
    want = {r[1]: (int(r[2]), int(r[3])) for r in rows}
    have = {k: (len(v), sum(f.stat().st_size for f in v)) for k, v in groups.items()}
    if want != have:
        sys.exit("the files on disk do not match archives.tsv; nothing was uploaded")
    sums = sum(1 for _ in open(REC / "SHA256SUMS"))
    if sums != sum(n for n, _ in have.values()):
        sys.exit("SHA256SUMS does not list every file; nothing was uploaded")


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def curl(token, args):
    """Run curl with the token passed on standard input, so that it never appears in a process list."""
    cfg = f'header = "Authorization: Bearer {token}"\n'
    r = subprocess.run(["curl", "--silent", "--show-error", "--fail-with-body", "-K", "-"] + args, input=cfg.encode(), stdout=subprocess.PIPE)
    if r.returncode != 0:
        raise RuntimeError(f"request failed: {r.stdout.decode(errors='replace')[:500]}")
    return json.loads(r.stdout)


def put(token, path, url, tries=4):
    """Upload one file; a server error or a stalled connection is tried again after a pause."""
    for k in range(tries):
        try:
            return curl(token, ["--request", "PUT", "--upload-file", str(path), url])
        except RuntimeError as e:
            print(f"  attempt {k + 1} of {tries} failed: {e}", flush=True)
            if k + 1 < tries:
                time.sleep(120 * (k + 1))
    raise RuntimeError(f"{Path(url).name} could not be uploaded after {tries} attempts")


def build(name, members):
    TMP.mkdir(exist_ok=True)
    free = shutil.disk_usage(TMP).free
    need = sum(f.stat().st_size for f in members)
    if free - need < 1e9:
        sys.exit(f"not enough free disk for {name}: {free / 1e9:.1f} GB free, {need / 1e9:.1f} GB needed")
    out = TMP / name
    with tarfile.open(out, "w") as tar:           # .npz files are already compressed
        for f in members:
            tar.add(f, arcname=str(f.relative_to(ROOT)))
    return out


def show(dep):
    files = dep.get("files", [])
    print(f"record {dep['id']}: title {dep.get('title') or '(none)'!r}, state {dep.get('state')}, "
          f"published {dep.get('submitted')}, {len(files)} files, {sum(f['filesize'] for f in files) / 1e9:.2f} GB")
    for f in files:
        print(f"   {f['filename']}  {f['filesize']}")


def upload_core(token, dep):
    if dep.get("submitted"):
        sys.exit("the core record is already published; nothing was uploaded")
    present = {f["filename"]: f for f in dep.get("files", [])}
    for name in ("dn-core.zip", "timeseries_final.tar.xz", "timeseries_oneday.tar.xz", "SHA256SUMS", "README.md"):
        path = ROOT / "_deposit" / "record1" / name
        local = md5(path)
        if name in present and present[name].get("checksum", "").replace("md5:", "") == local:
            print(f"skip {name} (already uploaded)")
            continue
        print(f"upload {name} ({path.stat().st_size / 1e6:.1f} MB) ...", flush=True)
        r = put(token, path, f"{dep['links']['bucket']}/{name}")
        if str(r.get("checksum", "")).replace("md5:", "") != local:
            sys.exit(f"checksum of {name} differs after upload; delete it in the draft and run again")
        print(f"  ok, md5 {local}")
    print("core record: all five files are in the draft; it is NOT published.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--only", help="upload only the archive with this name")
    ap.add_argument("--check", action="store_true", help="show the state of both drafts, upload nothing")
    ap.add_argument("--core", action="store_true", help="upload the five files of the core record first")
    ap.add_argument("--core-only", action="store_true", help="with --core: stop after the core record")
    a = ap.parse_args()
    groups = families()
    check_against_list(groups)
    print(f"{len(groups)} archives, {sum(f.stat().st_size for v in groups.values() for f in v) / 1e9:.2f} GB")
    if a.dry_run:
        name = min(groups, key=lambda k: sum(f.stat().st_size for f in groups[k]))
        out = build(name, groups[name])
        with tarfile.open(out) as tar:
            ok = sorted(tar.getnames()) == sorted(str(f.relative_to(ROOT)) for f in groups[name])
        print(f"test archive {name}: {out.stat().st_size / 1e6:.1f} MB, member list {'correct' if ok else 'WRONG'}")
        out.unlink()
        TMP.rmdir()
        return
    token = os.environ.get("ZENODO_TOKEN") or getpass.getpass("Zenodo token (deposit:write): ").strip()
    if a.check or a.core:
        core = curl(token, [f"{API}/deposit/depositions/{CORE}"])
        show(core)
    if a.check:
        show(curl(token, [f"{API}/deposit/depositions/{DEPOSITION}"]))
        return
    if a.core:
        upload_core(token, core)
        if a.core_only:
            return
    try:
        run_maps(a, token, groups)
    except RuntimeError as e:
        sys.exit(str(e) + "\nNothing is broken: run the same command again and it continues where it stopped.")


def run_maps(a, token, groups):
    dep = curl(token, [f"{API}/deposit/depositions/{DEPOSITION}"])
    if dep.get("submitted"):
        sys.exit("this record is already published; nothing was uploaded")
    bucket = dep["links"]["bucket"]
    present = {f["filename"]: f for f in dep.get("files", [])}
    print(f"draft: {dep.get('title') or '(no title yet)'}; {len(present)} files already there")
    todo = [(n, groups[n]) for n in sorted(groups)] + [(n, None) for n in ("archives.tsv", "SHA256SUMS", "README.md")]
    for name, members in todo:
        if a.only and name != a.only:
            continue
        path = REC / name if members is None else None
        size = path.stat().st_size if path else None
        if name in present and members is not None and present[name]["filesize"] >= sum(f.stat().st_size for f in members):
            print(f"skip {name} (already uploaded)")
            continue
        if members is not None:
            print(f"build {name} ...", flush=True)
            path = build(name, members)
            size = path.stat().st_size
        local = md5(path)
        print(f"upload {name} ({size / 1e9:.2f} GB) ...", flush=True)
        try:
            r = put(token, path, f"{bucket}/{name}")
        finally:
            if members is not None:
                path.unlink()                      # never leave an archive behind, also after a failure
        remote = str(r.get("checksum", "")).replace("md5:", "")
        if remote != local or int(r.get("size", -1)) != size:
            sys.exit(f"checksum or size of {name} differs after upload (local {local}, Zenodo {remote}); "
                     "delete that file in the draft and run the script again")
        print(f"  ok, md5 {local}")
    if TMP.exists() and not any(TMP.iterdir()):
        TMP.rmdir()
    if a.only:
        return
    final = {f["filename"]: f["filesize"] for f in curl(token, [f"{API}/deposit/depositions/{DEPOSITION}"]).get("files", [])}
    bad = [n for n, m in groups.items() if final.get(n, 0) < sum(f.stat().st_size for f in m)]
    bad += [n for n in ("archives.tsv", "SHA256SUMS", "README.md") if final.get(n) != (REC / n).stat().st_size]
    extra = sorted(set(final) - set(groups) - {"archives.tsv", "SHA256SUMS", "README.md"})
    if bad or extra:
        sys.exit(f"the draft is not complete. Missing or short: {bad}. Unexpected: {extra}")
    print(f"all {len(final)} files are in the draft with the expected sizes ({sum(final.values()) / 1e9:.2f} GB); "
          "it is NOT published. Review it on zenodo.org before publishing.")


if __name__ == "__main__":
    try:
        main()
    except RuntimeError as e:
        sys.exit(str(e))
