"""Bounded QE rank telemetry, CI heartbeat, and optional debugger samples."""
import argparse
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path


def ranks(cwd, names):
    result = []
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid != os.getuid() or (proc / "cwd").resolve(strict=True) != cwd:
                continue
            if (proc / "comm").read_text().strip() not in names:
                continue
            fields = (proc / "stat").read_text().rsplit(")", 1)[1].split()
            status = (proc / "status").read_text().splitlines()
            result.append({"pid": int(proc.name), "state": fields[0],
                           "cpu_ticks": int(fields[11]) + int(fields[12]),
                           "memory": [s for s in status if s.startswith(("VmRSS:", "VmHWM:", "Threads:"))]})
        except (OSError, ValueError, IndexError):
            continue
    return sorted(result, key=lambda x: x["pid"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--log", required=True, type=Path)
    parser.add_argument("--trace", required=True, type=Path)
    parser.add_argument("--interval", type=float, default=15)
    parser.add_argument("--stack-after", type=float, default=120)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command or args.interval <= 0 or args.stack_after <= 0:
        parser.error("command and positive intervals required")
    args.trace.mkdir(parents=True, exist_ok=True)
    cwd = Path.cwd().resolve()
    names = {"ph.x", "ph-original", "ph-candidate"}
    started = time.monotonic()
    last_progress = started
    last_marker = ""
    pos = 0
    pending = ""
    samples = 0
    stack_count = 0
    with args.log.open("wb") as stream, (args.trace / "heartbeat.jsonl").open("w") as telemetry:
        proc = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)

        def forward(signum, _frame):
            if proc.poll() is None:
                os.killpg(proc.pid, signum)

        for sig in (signal.SIGINT, signal.SIGTERM):
            signal.signal(sig, forward)
        while True:
            now = time.monotonic()
            with args.log.open("rb") as reader:
                reader.seek(pos)
                chunk = reader.read()
                pos = reader.tell()
            lines = (pending + chunk.decode(errors="replace")).split("\n")
            pending = lines.pop()
            for line in lines:
                if "QE_TRACE " in line or "iter #" in line:
                    last_marker = line.strip()
                    last_progress = now
            active = ranks(cwd, names)
            row = {"elapsed_s": round(now-started, 3), "stdout_bytes": pos,
                   "marker": last_marker, "quiet_s": round(now-last_progress, 3),
                   "ranks": active, "exit": proc.poll()}
            for name in ("memory.current", "memory.events"):
                path = Path("/sys/fs/cgroup") / name
                if path.exists():
                    row[name] = path.read_text().strip()
            telemetry.write(json.dumps(row) + "\n")
            telemetry.flush()
            print("QE_HEARTBEAT " + json.dumps(row), flush=True)
            samples += 1
            if proc.poll() is not None:
                break
            if active and now-last_progress >= args.stack_after*(stack_count+1) and stack_count < 8:
                stack_count += 1
                pid = active[0]["pid"]
                if shutil.which("gdb") and shutil.which("sudo") and any(x["pid"] == pid for x in ranks(cwd, names)):
                    with (args.trace / f"stack-{stack_count}-{pid}.log").open("w") as stack:
                        cmd = ["timeout", "--kill-after=2s", "10s", "sudo", "-n", "gdb", "-nx",
                               "-batch", "-p", str(pid), "-ex", "set pagination off", "-ex", "bt 20", "-ex", "detach"]
                        result = subprocess.run(cmd, stdout=stack, stderr=subprocess.STDOUT, check=False)
                        stack.write(f"\ngdb_exit={result.returncode}\n")
            time.sleep(args.interval)
    rc = proc.wait()
    summary = {"exit": rc, "elapsed_s": round(time.monotonic()-started, 3),
               "last_marker": last_marker, "samples": samples,
               "remaining_ranks": ranks(cwd, names)}
    (args.trace / "summary.json").write_text(json.dumps(summary, indent=2))
    print("QE_TERMINAL " + json.dumps(summary), flush=True)
    return rc if rc >= 0 else 128-rc


if __name__ == "__main__":
    raise SystemExit(main())
