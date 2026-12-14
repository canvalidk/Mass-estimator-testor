"""Seeded ours37e replays and the T94 sum comparison, with fixed designs."""

import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import yaml

TOOLS = Path(__file__).resolve().parents[1] / "tools"


def validate(data):
    if set(data) != {"kind", "question", "protocol", "seed", "replicates"}:
        raise ValueError("ours37e needs kind, question, protocol, seed and replicates")
    if data["kind"] != "ours37e" or data["protocol"] not in ("coverage", "benchmark", "success", "shared_total"):
        raise ValueError("choose the ours37e coverage, benchmark, success or shared_total protocol")
    if not isinstance(data["question"], str) or not data["question"].strip():
        raise ValueError("question must be nonempty")
    if type(data["seed"]) is not int or data["seed"] < 0:
        raise ValueError("seed must be a nonnegative integer")
    if type(data["replicates"]) is not int or data["replicates"] < 1:
        raise ValueError("replicates must be a positive integer")
    return data


def _shared_total(count, seed):
    from .shared_total import compare
    return compare(count, seed)


def _coverage(count, seed):
    from tools.ours37e_coverage import count_kept

    rows = []
    lines = ["3D unit noise, total whitened push, level 0.95. Cells reuse the same streams.",
             "", "| Readings | Push | Mass | Kept | Coverage |", "|---:|---:|---:|---:|---:|"]
    for n, push, mass in itertools.product((1, 10, 1000), (0, 10, 1000), (0, 1, math.inf)):
        kept = count_kept(n, 3, push, mass, count, seed)
        rows.append(dict(readings=n, push=push, mass="inf" if math.isinf(mass) else mass,
                         kept=kept, series=count, coverage=kept/count))
        lines.append(f"| {n} | {push} | {mass} | {kept} | {kept/count:.5f} |")
    return {"cells": rows}, "\n".join(lines)


def _success(count, seed):
    from tools import success_test as t88
    import numpy as np

    rules = ("ours37c", "ours37d", "ours37e")
    rng = np.random.default_rng(seed)
    cells = []
    lines = ["T88 design, 3D, unit noise. All three rules see the same series.",
             "", "| Readings | Angle | Push | ours37c | ours37d | ours37e |",
             "|---:|---:|---:|---:|---:|---:|"]
    for n, angle, push in itertools.product(t88.CELLS_N, t88.CELLS_PHI, t88.CELLS_PUSH):
        shares, _ = t88.score(rng, rules, n, 3, angle, push, count)
        verdicts = {r: t88.verdict(v, count) for r, v in shares.items()}
        cells.append(dict(readings=n, angle=angle, push=push, series=count,
                          coverage=shares, verdict=verdicts))
        row = " | ".join(f"{shares[r]:.6f}" for r in rules)
        lines.append(f"| {n} | {angle:.6f} | {push} | {row} |")
    return {"cells": cells}, "\n".join(lines)


def _benchmark(count, seed):
    # Run the original scalar path even when the caller has NumPy and SciPy.
    cmd = [sys.executable, "-I", "-S", "-X", "utf8", str(TOOLS / "physics_benchmark.py"),
           "--one-body", "--seed", str(seed), "--nsim", str(count)]
    result = subprocess.run(cmd, encoding="utf-8", stdout=subprocess.PIPE, check=True)
    table = result.stdout.split("Total benchmark runtime:")[0].rstrip()
    return {"arc_series": min(250, count), "mixed_series": min(200, count),
            "mixed_draws": 99, "table": table}, f"```text\n{table}\n```"


def run(spec, out_root, replicates=None, progress=print):
    from .runner import code_version

    effective = validate(dict(spec, replicates=spec["replicates"] if replicates is None else replicates))
    protocol, count, seed = effective["protocol"], effective["replicates"], effective["seed"]
    if progress:
        progress(f"ours37e {protocol}, seed {seed}, {count} series per main cell")
    version = code_version()
    study, scripts = {
        "shared_total": (_shared_total, []),
        "coverage": (_coverage, ["ours37e_coverage.py"]),
        "success": (_success, ["success_test.py", "cut_level.py"]),
        "benchmark": (_benchmark, ["physics_benchmark.py"]),
    }[protocol]
    version["tool_sha256"] = {s: hashlib.sha256((TOOLS / s).read_bytes()).hexdigest() for s in scripts}
    if protocol != "benchmark":
        import scipy
        version["scipy"] = scipy.__version__
    results, table = study(count, seed)
    payload = dict(preset=spec, effective=effective, code=version, **results)
    summary = f"# {spec['question']}\n\nSeed {seed}, {count} series per main cell.\n\n{table}\n"
    root = Path(out_root)
    root.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix=f"ours37e_{protocol}_", dir=root))
    (folder / "run.json").write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    (folder / "preset.yaml").write_text(yaml.safe_dump(effective), encoding="utf-8")
    (folder / "summary.md").write_text(summary, encoding="utf-8")
    if progress:
        progress(f"Saved {folder}")
    return folder, payload
