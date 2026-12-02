"""Generate independent Berkeley-matched source BSIM3 circuit witnesses.

Source deck uses HSPICE LEVEL=49/53, ACM=10. Native reference uses LEVEL=8,
ACM=0, explicit CAPMOD, XPART, overlaps, geometry and temperature.
The reference is generated from standalone ngspice-47, not the Rust solver.
"""

import argparse
import bisect
import itertools
import math
import subprocess
import tempfile
from operator import itemgetter
from pathlib import Path


def body(version: str, sign: int, capmod: int, nqs: int, *, uic: bool = False) -> str:
    family = "nmos" if sign == 1 else "pmos"
    initial = f" ic=({0.8 * sign},{1.2 * sign},{-0.2 * sign})" if uic else ""
    return f"""vd supply 0 {1.8 * sign}
vg g 0 dc {1.2 * sign} ac 1
vb b 0 {-0.2 * sign}
vs s 0 0
rl supply d 2k
cl d 0 500f
m1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=0 nrs=0{initial}
.model mm {family} level=8 version={version} acm=0 capmod={capmod} xpart=0 nqsmod={nqs} vth0={0.6 * sign} k1=0.5 k2=-0.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cgbo=0 cj=5e-4 cjsw=1e-10 cjswg=2e-10 js=1e-4 alpha0=1e-8 beta0=0.1
.options temp=27 tnom=27 reltol=1e-7 abstol=1e-14 vntol=1e-10 gmin=1e-12
"""


def run(
    binary: Path, root: Path, deck: str, commands: str, filename: str
) -> list[list[float]]:
    text = (
        "Independent BSIM3 source projection witness\n"
        + deck
        + "\n.control\nset numdgt=17\nset num_threads=1\nset wr_singlescale\n"
        + commands
        + "\nquit\n.endc\n.end\n"
    )
    (root / "reference.cir").write_text(text, encoding="utf-8")
    output = root / filename
    output.unlink(missing_ok=True)
    result = subprocess.run(
        [binary, "-b", "-n", "reference.cir"],
        cwd=root,
        capture_output=True,
        text=True,
        timeout=30,
        check=True,
    )
    if "Error" in result.stderr or "failed" in result.stderr:
        raise RuntimeError(result.stdout + result.stderr)
    rows = [
        [float(v) for v in line.split()]
        for line in output.read_text(encoding="utf-8").splitlines()
    ]
    if not rows or any(not row or not all(map(math.isfinite, row)) for row in rows):
        raise ValueError(f"{filename}: missing or nonfinite native output")
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        raise ValueError(f"{filename}: inconsistent native output width")
    return rows


def interpolated(rows: list[list[float]], time: float) -> list[float]:
    right = bisect.bisect_left(rows, time, key=itemgetter(0))
    if right < len(rows) and not rows[right][0] - time:
        return rows[right][1:]
    if not 0 < right < len(rows):
        raise ValueError(f"unbracketed reference time: {time}")
    if rows[right][0] <= rows[right - 1][0]:
        raise ValueError(f"degenerate reference interval: {time}")
    a, b = rows[right - 1], rows[right]
    f = (time - a[0]) / (b[0] - a[0])
    return [x + f * (y - x) for x, y in zip(a[1:], b[1:], strict=True)]


def generate(binary: Path, root: Path) -> None:
    print("# ngspice-47 version polarity CAPMOD NQSMOD analysis coordinate outputs")
    for version, sign, capmod, nqs in itertools.product(
        ("3.2.4", "3.3.0"), (1, -1), range(4), (0, 1)
    ):
        prefix = (version, sign, capmod, nqs)
        base = body(*prefix)
        dc = run(
            binary,
            root,
            base,
            f"dc vg {0.6 * sign} {1.6 * sign} {0.25 * sign}\nwrdata dc.tsv v(d) i(vd) i(vg) i(vs) i(vb)",
            "dc.tsv",
        )
        for row in dc:
            print(*prefix, "dc", *(f"{v:.17g}" for v in row))
        ac = run(
            binary,
            root,
            base,
            "ac dec 1 1meg 100meg\nwrdata ac.tsv v(d) i(vd) i(vg) i(vs) i(vb)",
            "ac.tsv",
        )
        for row in ac:
            print(*prefix, "ac", *(f"{v:.17g}" for v in row))
        # Smooth gate excitation avoids corner interpolation artifacts.
        for uic in (False, True):
            transient = body(*prefix, uic=uic).replace(
                f"vg g 0 dc {1.2 * sign} ac 1",
                f"vg g 0 sin({1.2 * sign} {0.15 * sign} 500meg)",
            )
            if uic:
                transient += f".ic v(d)={0.8 * sign} v(g)={1.2 * sign} v(b)={-0.2 * sign} v(s)=0\n"
            rows = run(
                binary,
                root,
                transient,
                "tran 0.5p 1.1n 0 0.5p"
                + (" uic" if uic else "")
                + "\nwrdata tran.tsv v(d) i(vd) i(vg) i(vs) i(vb)",
                "tran.tsv",
            )
            for t in (0.25e-9, 0.5e-9, 0.75e-9, 1e-9):
                print(
                    *prefix,
                    "uic" if uic else "tran",
                    f"{t:.17g}",
                    *(f"{v:.17g}" for v in interpolated(rows, t)),
                )


def generate_acnqs(binary: Path, root: Path) -> None:
    print(
        "# ngspice-47 version polarity CAPMOD NQSMOD ACNQS coordinate complex outputs"
    )
    for sign, capmod, nqs in itertools.product((1, -1), range(4), (0, 1)):
        prefix = ("3.3.0", sign, capmod, nqs)
        base = body(*prefix).replace(" nqsmod=", " acnqsmod=1 nqsmod=")
        ac = run(
            binary,
            root,
            base,
            "ac dec 1 1meg 100meg\nwrdata ac.tsv v(d) i(vd) i(vg) i(vs) i(vb)",
            "ac.tsv",
        )
        for row in ac:
            print(*prefix, "acnqs", *(f"{v:.17g}" for v in row))


def generate_consistent_uic(binary: Path, root: Path) -> None:
    """Same initial physical state, independently established with C .ic forcing.

    The native UIC load can jump despite an impulse-free initial state.
    Retain the original UIC rows in the main fixture for diagnosis, but use
    the constrained OP to establish the exact initial terminal charge.
    """
    print(
        "# ngspice-47 version polarity CAPMOD NQSMOD constrained initial charge coordinate outputs"
    )
    for version, sign, capmod, nqs in itertools.product(
        ("3.2.4", "3.3.0"), (1, -1), range(4), (0, 1)
    ):
        prefix = (version, sign, capmod, nqs)
        base = body(*prefix, uic=True).replace(
            f"vg g 0 dc {1.2 * sign} ac 1",
            f"vg g 0 sin({1.2 * sign} {0.15 * sign} 500meg)",
        )
        base += f".ic v(d)={0.8 * sign} v(g)={1.2 * sign} v(b)={-0.2 * sign} v(s)=0\n"
        variables = "v(d) i(vd) i(vg) i(vs) i(vb) v(g) v(b) v(s)"
        if nqs:
            variables += " v(m1#charge)"
        rows = run(
            binary,
            root,
            base,
            f"tran 0.125p 1.1n 0 0.125p\nwrdata consistent.tsv {variables}",
            "consistent.tsv",
        )
        initial = rows[0]
        assert not initial[0]
        assert abs(initial[1] - 0.8 * sign) < 1e-10
        assert abs(initial[6] - 1.2 * sign) < 1e-10
        assert abs(initial[7] + 0.2 * sign) < 1e-10
        assert abs(initial[8]) < 1e-10
        if nqs:
            assert abs(initial[9]) < 1e-12
        for t in (1e-12, 0.25e-9, 0.5e-9, 0.75e-9, 1e-9):
            print(
                *prefix,
                "uic",
                f"{t:.17g}",
                *(f"{v:.17g}" for v in interpolated(rows, t)[:5]),
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ngspice", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--acnqs", action="store_true")
    mode.add_argument("--consistent-uic", action="store_true")
    args = parser.parse_args()
    binary = args.ngspice.resolve(strict=True)
    banner = subprocess.run(
        [binary, "--version"], capture_output=True, text=True, timeout=10, check=True
    )
    if "ngspice-47" not in banner.stdout + banner.stderr:
        raise ValueError("the reference requires ngspice 47")
    generator = (
        generate_acnqs
        if args.acnqs
        else generate_consistent_uic
        if args.consistent_uic
        else generate
    )
    with tempfile.TemporaryDirectory(prefix="source-bsim3-release-") as directory:
        generator(binary, Path(directory))


if __name__ == "__main__":
    main()
