"""Independent ngspice-47 loaded transient reference, with ELM=0."""
import bisect
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

from generate import body

SAMPLES = tuple(i * 0.25e-9 for i in range(1, 9))


def sample(rows, time):
    right = bisect.bisect_left(rows, time, key=lambda row: row[0])
    lo, hi = rows[right - 1], rows[right]
    fraction = (time - lo[0]) / (hi[0] - lo[0])
    return [a + fraction * (b - a) for a, b in zip(lo[1:], hi[1:], strict=True)]


def generate(binary, scratch):
    print("# sign orientation squares capmod nqs noimod temp time v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb) [v(m1#charge)]")
    with tempfile.TemporaryDirectory(prefix="native-bsim3v0-tran-", dir=scratch) as root:
        path = Path(root)
        for sign, orientation, capmod, nqs, temp in itertools.product((1, -1), (1, -1), range(3), (0, 1), (0, 85)):
            args = (sign, orientation, 2, capmod, nqs, 1, temp)
            text = body(*args).replace(f"vg g 0 dc {0.4 + 1.5 * sign} ac 1", f"vg g 0 sin({0.4 + 1.5 * sign} {0.2 * sign} 500meg)")
            text = text.replace("reltol=1e-9 abstol=1e-15 vntol=1e-12", "reltol=1e-7 abstol=1e-14 vntol=1e-10")
            variables = "v(d) v(m1#drain) v(m1#source) i(vd) i(vg) i(vs) i(vb)"
            if nqs:
                variables += " v(m1#charge)"
            deck = text + f""".control
set numdgt=17
set wr_singlescale
save {variables}
tran 0.0625p 2.1n 0 0.0625p
wrdata transient.tsv {variables}
quit
.endc
.end
"""
            (path / "reference.cir").write_text(deck)
            (path / "transient.tsv").unlink(missing_ok=True)
            run = subprocess.run([str(binary), "-b", "-n", "reference.cir"], cwd=path, capture_output=True, text=True, timeout=30, check=True)
            if "Error" in run.stderr:
                raise RuntimeError((args, run.stderr))
            rows = [[float(v) for v in row.split()] for row in (path / "transient.tsv").read_text().splitlines()]
            assert rows[-1][0] >= SAMPLES[-1], (args, rows[-1])
            for time in SAMPLES:
                values = sample(rows, time)
                assert len(values) == 7 + nqs, (args, values)
                print(*args, f"{time:.17g}", *(f"{v:.17g}" for v in values))


if __name__ == "__main__":
    generate(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve(strict=True))
