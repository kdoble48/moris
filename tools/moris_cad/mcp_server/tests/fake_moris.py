#!/usr/bin/env python3
"""Stands in for the `moris` executable. The input's <Fake> tag picks what it does.

The log lines copy the wording in projects/MRS/IOS/src/cl_Logger.cpp and
projects/MRS/ASR/src/fn_log_assert.hpp.
"""

import os
import re
import subprocess
import sys
import time
from pathlib import Path


def say(text: str) -> None:
    print(text, flush=True)


source = Path(sys.argv[-1])
text = source.read_text()
found = re.search(r"<Fake>(\w+)</Fake>", text)
behavior = found.group(1) if found else "mesh"

say(f"arguments: {sys.argv[1:]}")
say(f"PWD matches: {os.environ['PWD'] == os.getcwd()}")

if behavior == "error":
    say("*** ---------------------------------------------------------------------------")
    say("*** ")
    say("*** Error - Moris encountered an error.***")
    say("*** Unable to complete call to function load().")
    say("*** Reason:  Assertion tOK failed.")
    say("***          No object file name provided")
    say("*** Where:   This error was encountered on processor 0 inside a.cpp:1 (line 1).")
    say("***")
    say("*** ---------------------------------------------------------------------------")
    sys.exit(134)

if behavior == "sleep":
    # A child process, as mpirun would have; it must be stopped too.
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(300)"])
    Path("child.pid").write_text(str(child.pid))
    for step in range(1, 1500):
        say(f"|  |_GCMMA - Iteration: {step} ")
        say("|  |  |_Newton - Iteration: 99 ")
        time.sleep(0.2)

if behavior == "flood":
    with open("big.bin", "wb") as file:
        while True:
            file.write(b"x" * 1_000_000)
            file.flush()
            time.sleep(0.02)

Path("foreground_mesh.exo").write_bytes(b"not a real mesh")
say("|_OPT - IQI values: (1.5, -2e-3) ")
