#!/usr/bin/env python3
"""Compare OPENMM_CPU_THREADS at process launch using archived normalized inputs.

Run with the study Python. --verify uses only the standard library, reads the
archive and never imports the study software or launches a simulation.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
OUT = ROOT / "results/rescue/threads"
CSV = OUT / "import_probe.csv"
NOTE = OUT / "import_probe.md"
REPLAY = ROOT / "results/rescue/replay/records"
CASES = {"XB_8ZNQ_s1_fp32": "expanded", "XB_22MZ_s1_bf16": "expanded",
         "XB_9MFH_s2_fp32": "seed2"}
CONDS = ("unset", "1")
SEED = 120126
REPS = (1, 2, 3)
FIELDS = """id pool repeat env_before env_after cpu_default_threads hydrogen_context_threads
main_context_threads seed status error energy_start_kJmol energy_end_kJmol rms_shift_A
input_sha256 prepared_sha256 output_sha256 replay_status replay_output_sha256
matches_replay original_status original_output_sha256 matches_original openmm
script_sha256 probe_sha256 expansion_score_sha256 measure_sha256 replay_record_sha256""".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(mid):
    return ROOT / "results" / CASES[mid] / "data/models" / (mid + ".pdb")


def child(mid):
    # This function is called exactly once in a new interpreter. The import
    # order is the one in expansion_score, including the transitive imports.
    before = os.environ.get("OPENMM_CPU_THREADS", "unset")
    require("openmm" not in sys.modules, "OpenMM imported before the probe")
    import expansion_score
    am = expansion_score.am
    mm = am.mm
    cpu = mm.Platform.getPlatformByName("CPU")
    sample = dict(env_before=before, env_after=os.environ.get("OPENMM_CPU_THREADS", "unset"),
                  cpu_default_threads=cpu.getPropertyDefaultValue("Threads"))
    # Read the properties of the actual contexts, without replacing the
    # optimizer, Modeller methods, Context constructor or any seed. A return
    # trace also retains e0 when a later exception prevents normal logging.
    callers = {am.app.Modeller.addHydrogens.__code__: "hydrogen_context_threads",
               am.one.__code__: "main_context_threads"}
    constructor = mm.Context.__init__.__code__

    def observe(frame, event, arg):
        if event == "return":
            if frame.f_code == constructor:
                field = callers.get(frame.f_back.f_code)
                if field:
                    ctx = frame.f_locals["self"]
                    sample[field] = cpu.getPropertyValue(ctx, "Threads")
            else:
                local = frame.f_locals
                if "e0" in local:
                    sample["energy_start_kJmol"] = repr(float(local["e0"]))
                if "m" in local and "hydrogen_context_threads" in sample:
                    arr = am.np.asarray(local["m"].positions.value_in_unit(am.u.angstrom), dtype="<f8")
                    sample["prepared_sha256"] = hashlib.sha256(arr.tobytes()).hexdigest()
        return observe

    def trace(frame, event, arg):
        if frame.f_code in (constructor, am.one.__code__):
            frame.f_trace_lines = False
            return observe
        return None

    for folder in ("data/models", "work/openmm", "results/openmm"):
        Path(folder).mkdir(parents=True, exist_ok=False)
    shutil.copyfile(source(mid), Path("data/models", mid + ".pdb"))
    sys.settrace(trace)
    try:
        record = am.one((mid, "openmm", SEED))
    finally:
        sys.settrace(None)
    dest = Path("results/openmm", mid + ".pdb")
    if record["status"] == "ok":
        require(sha(dest) == record["output_sha256"], "Output digest differs")
        require(float(sample["energy_start_kJmol"]) == record["energy_start_kJmol"],
                "Initial energy differs from trace")
    else:
        require(not dest.exists(), "Failed run returned a structure")
    record.update(sample)
    print(json.dumps(record, allow_nan=False))


def launch(mid, setting):
    env = os.environ.copy()
    env.pop("OPENMM_CPU_THREADS", None)
    if setting != "unset":
        env["OPENMM_CPU_THREADS"] = setting
    with tempfile.TemporaryDirectory(prefix="rna_thread_probe_") as tmp:
        env.update(TMPDIR=tmp, MPLCONFIGDIR=tmp, XDG_CACHE_HOME=tmp, PYTHONDONTWRITEBYTECODE="1",
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   RNA_STUDY_SEED="2" if CASES[mid] == "seed2" else "1")
        proc = subprocess.run([sys.executable, "-B", str(HERE), "--child", mid],
                              cwd=tmp, env=env, text=True, stdout=subprocess.PIPE, check=True)
        return json.loads(proc.stdout.strip().splitlines()[-1])


def archived(mid):
    path = REPLAY / (mid + ".json")
    replay = json.loads(path.read_text())
    with (ROOT / "results" / CASES[mid] / "run_log.csv").open(newline="") as src:
        original, = (r for r in csv.DictReader(src) if r["id"] == mid and r["stage"] == "openmm")
    dig = sha(source(mid))
    runner = sha(ROOT / "src/amber_minimize.py")
    for record in (original, replay):
        require(record["id"] == mid and int(float(record["seed"])) == SEED and
                record["input_sha256"] == dig and record["script_sha256"] == runner,
                "Archive input or minimizer mismatch for " + mid)
    require(original["openmm"] == replay["openmm"], "Inconsistent archived OpenMM")
    return original, replay, dict(pool=CASES[mid], seed=str(SEED), input_sha256=dig,
        script_sha256=runner, probe_sha256=sha(HERE), openmm=replay["openmm"],
        expansion_score_sha256=sha(ROOT / "src/expansion_score.py"),
        measure_sha256=sha(ROOT / "src/measure.py"), replay_record_sha256=sha(path),
        replay_status=replay["status"], replay_output_sha256=replay.get("output_sha256", ""),
        original_status=original["status"], original_output_sha256=original.get("output_sha256", ""))


def matches(row, reference):
    if row["status"] != reference["status"]:
        return False
    if row["status"] == "ok":
        return row["output_sha256"] == reference["output_sha256"]
    return bool(row["error"]) and row["error"] == reference["error"]


def check(rows):
    expected = {(mid, cond, str(rep)) for mid in CASES for cond in CONDS for rep in REPS}
    require(len(rows) == len(expected) and
            {(r["id"], r["env_before"], r["repeat"]) for r in rows} == expected,
            "Incomplete, duplicate or unexpected trial")
    for mid in CASES:
        orig, replay, constants = archived(mid)
        explicit = []
        for r in (r for r in rows if r["id"] == mid):
            require(all(r[k] == v for k, v in constants.items()), "Provenance mismatch for " + mid)
            require(r["env_after"] == "1" and int(r["cpu_default_threads"]) > 0 and
                    r["hydrogen_context_threads"] == r["cpu_default_threads"] and
                    r["main_context_threads"] == "1", "Unexpected CPU settings for " + mid)
            require(re.fullmatch("[0-9a-f]{64}", r["prepared_sha256"]), "Invalid prepared digest")
            require(r["matches_replay"] == str(matches(r, replay)) and
                    r["matches_original"] == str(matches(r, orig)), "Comparison flags differ")
            if r["status"] == "ok":
                require(not r["error"] and re.fullmatch("[0-9a-f]{64}", r["output_sha256"]) and
                        all(math.isfinite(float(r[k])) for k in ("energy_start_kJmol", "energy_end_kJmol", "rms_shift_A")),
                        "Incomplete successful run for " + mid)
            else:
                require(r["status"] == "failed" and r["error"] and not r["output_sha256"] and
                        not r["energy_end_kJmol"] and not r["rms_shift_A"], "Invalid failed run")
            if r["env_before"] == "1":
                require(r["cpu_default_threads"] == "1" and matches(r, replay),
                        "Explicit one-thread outcome differs from the archived replay for " + mid)
                if replay["status"] == "ok":
                    require(all(float(r[k]) == replay[k] for k in ("energy_start_kJmol", "energy_end_kJmol", "rms_shift_A")),
                            "Explicit quantitative values differ from the replay for " + mid)
                explicit.append(tuple(r[k] for k in ("prepared_sha256", "status", "error", "output_sha256",
                                                      "energy_start_kJmol", "energy_end_kJmol", "rms_shift_A")))
        require(len(set(explicit)) == 1, "Explicit branch not uniform for " + mid)


def describe(rows, checksum):
    def values(field, records):
        return ", ".join(sorted(set(r[field] for r in records)))

    lines = ["# OpenMM import order and hydrogen preparation", "",
             "This post hoc check used three existing Boltz-2 predictions. Each of the 18 vacuum minimizations "
             "started in a fresh Python process and a separate temporary directory. The only experimental "
             "change was whether the process inherited `OPENMM_CPU_THREADS=1` or no value for that variable. "
             "Each process imported `expansion_score` and called the unchanged `amber_minimize.one` with "
             "hydrogen seed 120126. No prediction was regenerated. The main minimizer explicitly requested "
             "one CPU thread and deterministic forces in both conditions.", "",
             "A Python return trace read the Threads property of each context at construction. "
             "The prepared digest covers all post-addition coordinates, including hydrogens, in atom order "
             "as little-endian float64 values in Å. Output digests cover the written heavy-atom PDB. "
             "Initial energy is the main context’s potential energy after hydrogen placement, in kJ/mol. "
             "A blank energy means the calculation never returned it. Nonfinite observations are retained.", "",
             "| Existing model | Before import | H threads | Main threads | Successful | Distinct preparations | Distinct PDBs | Matches replay | Matches original |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for mid in CASES:
        for cond in CONDS:
            group = [r for r in rows if r["id"] == mid and r["env_before"] == cond]
            counts = [values("hydrogen_context_threads", group), values("main_context_threads", group),
                      str(sum(r["status"] == "ok" for r in group)) + "/3",
                      len({r["prepared_sha256"] for r in group}),
                      len({r["output_sha256"] for r in group if r["output_sha256"]}),
                      str(sum(r["matches_replay"] == "True" for r in group)) + "/3",
                      str(sum(r["matches_original"] == "True" for r in group)) + "/3"]
            lines.append("| " + " | ".join(map(str, [mid, cond] + counts)) + " |")
    unset = [r for r in rows if r["env_before"] == "unset"]
    lines += ["", "Both branches reported `OPENMM_CPU_THREADS=1` after import. Without a launch setting, "
              "the CPU platform default and hydrogen context used " + values("cpu_default_threads", unset) +
              " threads on this host. Setting the variable before import gave one thread in both contexts. "
              "All three explicit repeats per input agreed in prepared coordinates, starting energy and outcome. "
              "They matched the separate replay records for all nine runs.", "",
              "A match requires the same successful PDB digest or the same failure message. Failed runs "
              "produce no PDB. In the explicit branch, XB_9MFH_s2_fp32 repeatedly failed with a NaN "
              "coordinate. XB_22MZ_s1_bf16 returned unchanged rounded coordinates. These runs remain "
              "diagnostics and do not replace any original result.", "",
              "The observed thread counts apply only to these new processes. The original jobs did not "
              "record their effective hydrogen context settings. This experiment cannot reconstruct those "
              "settings, prove the cause of an individual historical discrepancy or estimate how often "
              "such discrepancies occur in other systems.", "",
              "## Reproduction", "",
              "From the project root, run `python3 -B src/expansion_thread_probe.py --verify` to check the "
              "archived design, source and input digests, replay and original comparisons, explicit "
              "replicates, and this summary with the standard library. The probe PDBs were temporary. "
              "Their individual hashes are observations, not files that the verifier can independently "
              "rehash. Run `.venv/bin/python -B src/expansion_thread_probe.py` in a working copy with the "
              "study dependencies to regenerate the two reports. The unset branch can vary between runs.",
              "", "OpenMM build `" + values("openmm", rows) + "`", "",
              "CSV SHA-256 `" + checksum + "`", ""]
    return "\n".join(lines)


def verify():
    with CSV.open(newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == FIELDS, "Unexpected probe schema")
        rows = list(reader)
    check(rows)
    require(NOTE.read_text(encoding="utf-8") == describe(rows, sha(CSV)), "Summary or CSV checksum differs")
    print("Verified 18 isolated attempts, including nine explicit one-thread replay matches.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--verify", action="store_true")
    action.add_argument("--child", choices=CASES, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child:
        child(args.child)
        return
    if args.verify:
        verify()
        return
    rows = []
    for mid in CASES:
        original, replay, constants = archived(mid)
        for rep in REPS:
            for setting in CONDS:
                result = launch(mid, setting)
                require(result["id"] == mid and result["env_before"] == setting and
                        all(str(result[k]) == constants[k] for k in ("input_sha256", "script_sha256", "openmm", "seed")),
                        "Unexpected subprocess inputs or environment")
                r = {k: str(result.get(k, constants.get(k, ""))) for k in FIELDS}
                r.update(repeat=str(rep), matches_replay=str(matches(r, replay)), matches_original=str(matches(r, original)))
                rows.append(r)
                print(mid, rep, setting, r["hydrogen_context_threads"], r["status"],
                      r["energy_start_kJmol"], r["output_sha256"][:12], r["matches_replay"], flush=True)
    check(rows)
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    raw = stream.getvalue().encode("utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    CSV.write_bytes(raw)
    NOTE.write_text(describe(rows, hashlib.sha256(raw).hexdigest()), encoding="utf-8")
    verify()


if __name__ == "__main__":
    main()
