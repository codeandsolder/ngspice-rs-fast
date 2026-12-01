"""Generate native transient circuit trajectories on two bias orientations.

Samples are interpolated from adaptive native steps, not forced into the
solver's integration schedule. The four series-prime voltages and output
currents exercise the loaded circuit, while the optional charge coordinate
exposes native NQS relaxation directly.
"""

import bisect
import itertools
import subprocess
import sys
import tempfile
from operator import itemgetter
from pathlib import Path

from generate import REVISIONS, body

SAMPLES = (0.25e-9, 0.5e-9, 0.75e-9, 1.0e-9, 1.25e-9, 1.5e-9, 1.75e-9, 2.0e-9)


def deck_body(version: str, sign: int, nqs: int, capmod: int, direction: int) -> str:
    text = body(version, sign, nqs, capmod, 1)
    text = text.replace(
        f"vd supply 0 {1.8 * sign}",
        f"vd supply 0 {(1.8 if direction > 0 else -0.8) * sign}",
    )
    text = text.replace(
        f"vg g 0 dc {1.5 * sign} ac 1",
        f"vg g 0 sin({1.5 * sign} {0.3 * sign} 500meg)",
    )
    text = text.replace(
        f"vb b 0 {-0.25 * sign}", f"vb b 0 {(-0.3 if direction > 0 else -1.1) * sign}"
    )
    return text.replace(
        "reltol=1e-9 abstol=1e-15 vntol=1e-12", "reltol=1e-6 abstol=1e-12 vntol=1e-8"
    )


def sample(rows: list[list[float]], time: float) -> list[float]:
    right = bisect.bisect_left(rows, time, key=itemgetter(0))
    lo, hi = rows[right - 1], rows[right]
    fraction = (time - lo[0]) / (hi[0] - lo[0])
    return [a + fraction * (b - a) for a, b in zip(lo[1:], hi[1:], strict=True)]


def generate(binary: str, root: Path) -> None:
    print("# native ngspice 47 loaded circuit transient, Gear/trapezoid defaults")
    print(
        "# version sign nqs capmod direction time v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) [v(m1#charge)]"
    )
    for args in itertools.product(REVISIONS, (1, -1), (0, 1), range(4), (1, -1)):
        variables = "v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb)"
        if args[2]:
            variables += " v(m1#charge)"
        deck = (
            "Native BSIM3 v3.2 transient reference\n"
            + deck_body(*args)
            + f""".control
set numdgt=17
set num_threads=1
set wr_singlescale
save {variables}
tran 0.5p 2.1n 0 0.5p
wrdata transient.tsv {variables}
quit
.endc
.end
"""
        )
        (root / "reference.cir").write_text(deck)
        run = subprocess.run(
            [binary, "-b", "-n", "reference.cir"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        )
        if "Error" in run.stderr:
            raise RuntimeError((args, run.stderr))
        rows = [
            [float(v) for v in line.split()]
            for line in (root / "transient.tsv").read_text().splitlines()
        ]
        assert rows[-1][0] >= SAMPLES[-1], (args, rows[-1])
        for time in SAMPLES:
            print(*args, f"{time:.17g}", *(f"{v:.17g}" for v in sample(rows, time)))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="native-bsim3v32-transient-") as directory:
        generate(sys.argv[1], Path(directory))
