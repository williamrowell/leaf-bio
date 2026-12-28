#!/usr/bin/env python3
"""Runs leaf-bio as Leaf does on every file it is given, in every view, and
checks the replies against the rules of extension API 1.

    python3 tests/samples.py extension/leaf-bio FILE...
"""
import json
import os
import subprocess
import sys
import time
import unicodedata

SETTINGS = {"view": "records", "records": 100, "reference": "", "width": 100}


def run(program, *args, **settings):
    request = json.dumps({"api": 1, "args": list(args), "settings": {**SETTINGS, **settings}})
    program = os.path.abspath(program)
    started = time.monotonic()
    done = subprocess.run([program], input=request.encode() + b"\n", capture_output=True,
                          env={"PATH": "/usr/bin:/bin"}, cwd=os.path.dirname(program))
    return done, time.monotonic() - started


def check(done):
    """The last reply. Raises when a line breaks a rule."""
    assert done.returncode == 0, f"exit {done.returncode}"
    lines = done.stdout.split(b"\n")[:-1]
    assert lines, "no output"
    for line in lines:
        assert len(line) <= 65536, f"{len(line)} bytes in one line"
        reply = json.loads(line.decode())
        assert ("text" in reply) != ("error" in reply), "needs one of text and error"
        text = reply.get("text") or reply.get("error")
        assert text.strip(), "blank"
        if "text" in reply:
            assert not any(unicodedata.category(c) == "Cc" and c not in "\n\t" for c in text), "controls"
    return reply


def main():
    program, *files = sys.argv[1:]
    failures = 0
    for path in files:
        result = []
        for view in ("records", "detail", "raw", "header", "stats"):
            done, took = run(program, os.path.abspath(path), "--view", view)
            try:
                reply = check(done)
                result.append("error: " + reply["error"] if "error" in reply else f"{took:.1f}s")
                stopped = [l for l in reply.get("text", "").split("\n") if l.startswith("Stopped")]
                result += stopped
            except (AssertionError, ValueError) as problem:
                failures += 1
                result.append(f"BROKEN {view}: {problem}")
        print(path, "|", " ".join(dict.fromkeys(result)))
    sys.exit(failures > 0)


if __name__ == "__main__":
    main()
