"""Generate accepted setup and temperature event witnesses from native ngspice."""

import itertools
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REVISIONS = ("3.2", "3.2.2", "3.2.3", "3.2.4")
BODY = """BSIM3 lifecycle
vd d 0 0.1
vg g 0 1.5
m1 d g 0 0 mm l=5u w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0
m2 d g 0 0 mm w=5u ad=10p as=10p pd=12u ps=12u nrd=0 nrs=0
.model mm nmos level=8 version=VERSION lmlt=1.2 cj=1m cjsw=2e-10 cjswg=3e-10 tcj=0.001 tcjsw=0.002 tcjswg=0.003
.options temp=27 tnom=27
"""
KEYS = ("@m1[l]", "@m2[l]", "@m1[capbd]", "@m2[capbd]")
SCRIPT = (
    "op",
    "op",
    "set temp=77",
    "op",
    "op",
    "set temp=27",
    "op",
    "dc temp 27 77 25",
    "op",
    "reset",
    "op",
)


def generate(binary: str, root: Path) -> None:
    print("# native ngspice 47: repeated OP, hot repeats, DC temperature sweep, reset")
    print("# revision op_index explicit_L omitted_L explicit_Cbd omitted_Cbd")
    for revision in REVISIONS:
        controls = ["set numdgt=17"]
        for line in SCRIPT:
            controls.append(line)
            if line == "op":
                controls.append("print " + " ".join(KEYS))
        deck = (
            BODY.replace("VERSION", revision)
            + ".control\n"
            + "\n".join(controls)
            + "\nquit\n.endc\n.end\n"
        )
        (root / "reference.cir").write_text(deck)
        run = subprocess.run(
            [binary, "-b", "-n", "reference.cir"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
        )
        columns = [
            [
                float(v)
                for v in re.findall(
                    rf"^{re.escape(key)}\s*=\s*(\S+)", run.stdout, re.MULTILINE
                )
            ]
            for key in KEYS
        ]
        assert all(len(column) == 7 for column in columns), (revision, columns)
        for index, row in enumerate(zip(*columns, strict=True)):
            print(revision, index, *(f"{v:.17g}" for v in row))


def generate_mixed(binary: str, root: Path) -> None:
    """Same two occurrences, with mixed given-bit density and TNOM setters."""
    print(
        "# native ngspice 47: mixed density presence, nominal changes, temp sweep, reset"
    )
    print(
        "# revision given_mask explicit_tnom op_index explicit_L omitted_L explicit_Cbd omitted_Cbd"
    )
    for revision, mask, explicit_tnom in itertools.product(REVISIONS, range(8), (0, 1)):
        body = BODY.replace("VERSION", revision)
        for index, field in enumerate((" cj=1m", " cjsw=2e-10", " cjswg=3e-10")):
            if not mask & (1 << index):
                body = body.replace(field, "")
        if explicit_tnom:
            body = body.replace(" lmlt=1.2", " lmlt=1.2 tnom=27")
        script = (
            "op",
            "set temp=77",
            "op",
            "op",
            "option tnom=42",
            "op",
            "set temp=27",
            "op",
            "dc temp 27 77 25",
            "op",
            "reset",
            "op",
        )
        controls = ["set num_threads=1", "set numdgt=17"]
        for line in script:
            controls.append(line)
            if line == "op":
                controls.append("print " + " ".join(KEYS))
        deck = body + ".control\n" + "\n".join(controls) + "\nquit\n.endc\n.end\n"
        (root / "reference.cir").write_text(deck)
        run = subprocess.run(
            [binary, "-b", "-n", "reference.cir"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
        columns = [
            [
                float(v)
                for v in re.findall(
                    rf"^{re.escape(key)}\s*=\s*(\S+)", run.stdout, re.MULTILINE
                )
            ]
            for key in KEYS
        ]
        assert all(len(column) == 7 for column in columns), (
            revision,
            mask,
            explicit_tnom,
            columns,
        )
        for index, row in enumerate(zip(*columns, strict=True)):
            print(revision, mask, explicit_tnom, index, *(f"{v:.17g}" for v in row))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="native-bsim3v32-lifecycle-") as directory:
        (generate_mixed if "--mixed" in sys.argv else generate)(
            sys.argv[1], Path(directory)
        )
