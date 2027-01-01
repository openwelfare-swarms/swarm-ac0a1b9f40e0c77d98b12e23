"""Run a command with child wall time and peak-RSS receipt; exit status propagated."""
import json, os, resource, subprocess, sys, time
if len(sys.argv) < 3:
    raise SystemExit("usage: run_with_metrics.py OUT.json -- CMD [ARGS...]")
out = sys.argv[1]
cmd = sys.argv[sys.argv.index("--") + 1:]
t0 = time.monotonic()
p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
wall = time.monotonic() - t0
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
meta = {"cmd": cmd, "returncode": p.returncode, "wall_s": wall,
        "maxrss_kb": ru.ru_maxrss, "stdout_len": len(p.stdout),
        "stderr_len": len(p.stderr)}
with open(out, "w") as f:
    json.dump(meta, f, sort_keys=True)
sys.stdout.buffer.write(p.stdout)
sys.stderr.buffer.write(p.stderr)
sys.exit(p.returncode)
