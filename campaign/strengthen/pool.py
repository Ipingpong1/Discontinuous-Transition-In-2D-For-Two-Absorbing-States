"""Run the tasks of one or more campaign directories on the local workstation.

Each campaign directory holds manifest.tsv (columns: name, stop_rho, args) written
by make_tasks.py; simulator output goes to <campaign>/out and the outcome of every
task to <campaign>/status.tsv.

A task whose args start with "SH" is a shell line of several simulator calls
(DNSIM stands for the simulator), used for quenches from a prepared state.

stop_rho: a number stops the run once its recorded interface density is below it
at t >= 1000 (the decay has then been recorded); "-" lets the run reach T.

Usage:  python3 pool.py eta lazy [--jobs 16] [--resume] [--wait-pid PID]

--resume skips tasks already in status.tsv, adopts simulator processes that are
still running, and reruns any other task from the start (same seed, identical
trajectory).  --wait-pid delays the start until that process has exited.
"""
import argparse
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
DNSIM = HERE.parents[1] / "dnsim"
T_MIN = 1000


class Adopted:
    def __init__(self, pid):
        self.pid = pid

    def poll(self):
        try:
            os.kill(self.pid, 0)
            return None
        except OSError:
            return 0

    def send_signal(self, sig):
        os.kill(self.pid, sig)

    def wait(self):
        while self.poll() is None:
            time.sleep(0.2)


def last_record(path):
    try:
        with open(path, "rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - 400))
            lines = [x for x in f.read().decode(errors="ignore").splitlines() if x and not x.startswith("#")]
        cols = lines[-1].split()
        return float(cols[0]), float(cols[2])
    except (OSError, ValueError, IndexError):
        return None


def load(campaign):
    d = HERE / campaign
    tasks = []
    for line in (d / "manifest.tsv").read_text().splitlines()[1:]:
        name, stop, args = line.split("\t")
        tasks.append(dict(dir=d, name=name, stop=None if stop == "-" else float(stop), args=args.split(" ")))
    return tasks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--wait-pid", type=int)
    a = ap.parse_args()
    if a.wait_pid:
        while Adopted(a.wait_pid).poll() is None:
            time.sleep(15)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    start = time.time()
    for campaign in a.campaigns:
        queue = load(campaign)
        d = HERE / campaign
        (d / "out").mkdir(exist_ok=True)
        running = {}
        if a.resume and (d / "status.tsv").exists():
            finished = {line.split("\t")[0] for line in open(d / "status.tsv")}
            queue = [t for t in queue if t["name"] not in finished]
            for t in list(queue):
                found = subprocess.run(["pgrep", "-f", f"/{t['name']}.txt"], capture_output=True, text=True).stdout.split()
                if found:
                    running[t["name"]] = (Adopted(int(found[0])), t, time.time())
                    queue.remove(t)
            status = open(d / "status.tsv", "a")
        else:
            status = open(d / "status.tsv", "w")
            status.write("name\toutcome\tt_last\trho_last\twall_s\n")
        print(f"[{time.time() - start:7.0f}s] campaign {campaign}: {len(queue)} to run, {len(running)} adopted", flush=True)
        while queue or running:
            while queue and len(running) < a.jobs:
                t = queue.pop(0)
                if t["args"][0] == "SH":      # multi-step task: a shell line in which DNSIM is the simulator
                    line = " ".join(t["args"][1:]).replace("DNSIM", f"nice -n 10 {DNSIM}")
                    proc = subprocess.Popen(["bash", "-c", line], env=env, cwd=d, start_new_session=True,
                                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                    proc.group = True
                else:
                    proc = subprocess.Popen(["nice", "-n", "10", str(DNSIM)] + t["args"], env=env, cwd=d,
                                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                running[t["name"]] = (proc, t, time.time())
            time.sleep(10)
            for name in list(running):
                proc, t, t0 = running[name]
                out = d / "out" / f"{name}.txt"
                rec = last_record(out)
                code = proc.poll()
                outcome = None
                if code is not None:
                    outcome = "finished" if code == 0 else f"exit{code}"
                elif t["stop"] is not None and rec and rec[0] >= T_MIN and rec[1] < t["stop"]:
                    if getattr(proc, "group", False):
                        os.killpg(proc.pid, signal.SIGTERM)
                    else:
                        proc.send_signal(signal.SIGTERM)
                    proc.wait()
                    outcome = "stopped_after_decay"
                if outcome:
                    rec = last_record(out) or (float("nan"), float("nan"))
                    status.write(f"{name}\t{outcome}\t{rec[0]:.0f}\t{rec[1]:.6f}\t{time.time() - t0:.0f}\n")
                    status.flush()
                    del running[name]
                    if outcome != "finished" or not queue:
                        print(f"[{time.time() - start:7.0f}s] {campaign}/{name}: {outcome} at t={rec[0]:.0f} "
                              f"rho={rec[1]:.4f} ({len(queue)} queued, {len(running)} running)", flush=True)
        status.close()
        print(f"[{time.time() - start:7.0f}s] CAMPAIGN DONE {campaign}", flush=True)
    print(f"ALL DONE in {time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    sys.exit(main())
