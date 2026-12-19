#!/usr/bin/env python3
"""Run a lab-agent analysis with a frozen plan and a verifiable closeout."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


PLAN = ("decision", "prior_run", "comparison", "inputs", "assumption", "check", "decision_rule")
REVIEW = ("evidence", "coverage", "counterexample", "verdict", "limits", "next_action")


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def save(path, data):
    # Link the complete document into place only if no other writer claimed it.
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        name = Path(tmp.name)
        try:
            tmp.write((json.dumps(data, indent=2, ensure_ascii=False) + "\n").encode())
            tmp.flush()
            os.link(name, path)
        finally:
            name.unlink(missing_ok=True)


def read_fields(path, required):
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain an object")
    missing = [k for k in required if not isinstance(data.get(k), str) or not data[k].strip()]
    if missing:
        raise ValueError(f"{path}: fill in {', '.join(missing)}")
    return data


def prepare(folder):
    folder.mkdir(parents=True, exist_ok=False)
    for filename, fields in (("plan.json", PLAN), ("review.json", REVIEW)):
        save(folder / filename, dict.fromkeys(fields, ""))
    print(f"Fill {folder / 'plan.json'} before running the analysis.")


def version():
    result = subprocess.run(["git", "rev-parse", "--verify", "HEAD"],
                            text=True, capture_output=True, check=False)
    return result.stdout.strip() if result.returncode == 0 else None


def run(folder, command):
    if not command:
        raise ValueError("supply an analysis command after --")
    plan = read_fields(folder / "plan.json", PLAN)
    save(folder / "started.json", {"utc": now(), "git_head": version(), "command": command,
                                    "plan": plan})
    try:
        result = subprocess.run(command, check=False)
        code = result.returncode if result.returncode >= 0 else 128 - result.returncode
    except KeyboardInterrupt:
        code = 130
    except OSError as error:
        print(error, file=sys.stderr)
        code = 127 if isinstance(error, FileNotFoundError) else 126
    save(folder / "execution.json", {"utc": now(), "exit_code": code})
    print(f"Exit {code}. Fill {folder / 'review.json'}, then run close.", file=sys.stderr)
    return code


def close(folder):
    started = json.loads((folder / "started.json").read_text())
    if read_fields(folder / "plan.json", PLAN) != started["plan"]:
        raise ValueError("plan differs from the copy frozen at launch; restore it and record deviations in review.json")
    execution = json.loads((folder / "execution.json").read_text())
    review = read_fields(folder / "review.json", REVIEW)
    if execution["exit_code"] != 0 and review["verdict"].split()[0].lower().rstrip(":.") != "failed":
        raise ValueError("start the verdict with 'Failed' and explain what can be recovered")
    inputs = {p: hashlib.sha256((folder / p).read_bytes()).hexdigest()
              for p in ("started.json", "execution.json", "review.json")}
    dest = folder / "closed.json"
    if dest.exists():
        if json.loads(dest.read_text())["sha256"] != inputs:
            raise ValueError("closed record changed; create a linked follow-up entry")
    else:
        save(dest, {"utc": now(), "sha256": inputs})
    print(f"Closed {folder}. Next: {review['next_action']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="phase", required=True)
    for name in ("prepare", "run", "close"):
        phase = sub.add_parser(name)
        phase.add_argument("folder", type=Path)
        if name == "run":
            phase.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    try:
        if args.phase == "prepare":
            prepare(args.folder)
        elif args.phase == "run":
            return run(args.folder, args.command)
        else:
            close(args.folder)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"research_run: {error}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
