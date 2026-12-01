"""Generate independent native ngspice 47 DC, AC and noise references.

All four releases, both polarities, QS/NQS, all CAPMOD and NOIMOD
selectors. Asymmetric physical series resistances and junction geometry;
resistive drain load and finite external output storage.
"""

import itertools
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REVISIONS = ("3.2", "3.2.2", "3.2.3", "3.2.4")


def body(version: str, sign: int, nqs: int, capmod: int, noimod: int) -> str:
    return f"""vd supply 0 {1.8 * sign}
vg g 0 dc {1.5 * sign} ac 1
vb b 0 {-0.25 * sign}
vs s 0 0
rl supply d 2k
cl d 0 500f
m1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd=2 nrs=3
.model mm {"nmos" if sign == 1 else "pmos"} level=8 version={version} nqsmod={nqs} capmod={capmod} noimod={noimod} vth0={0.6 * sign} k1=0.5 k2=-0.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 cjswg=2e-10
.options temp=85 tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12 gmin=1e-12
"""


def generate(binary: str, root: Path) -> None:
    print(
        "# native ngspice 47, common-source with series primes, complex gain and noise amplitudes"
    )
    print(
        "# version sign nqs capmod noimod voltage drain_current gm gds capbd ac1_real ac1_imag ac2_real ac2_imag ac3_real ac3_imag noise1 noise2 noise3"
    )
    for args in itertools.product(REVISIONS, (1, -1), (0, 1), range(4), range(1, 5)):
        deck = (
            "Native BSIM3 v3.2 circuit reference\n"
            + body(*args)
            + """.control
set numdgt=17
op
let p0=v(d)
let p1=i(vd)
let p2=@m1[gm]
let p3=@m1[gds]
let p4=@m1[capbd]
print p0 p1 p2 p3 p4
ac dec 1 1meg 100meg
let a0=real(v(d))
let a1=imag(v(d))
wrdata ac.tsv a0 a1
noise v(d) vg dec 1 1meg 100meg
setplot noise1
wrdata noise.tsv onoise_spectrum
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
        )
        results = []
        for i in range(5):
            match = re.search(rf"^p{i}\s*=\s*(\S+)", run.stdout, re.MULTILINE)
            if match is None:
                raise ValueError(f"Missing observation p{i} for {args}")
            results.append(float(match[1]))
        ac = [
            [float(v) for v in line.split()]
            for line in (root / "ac.tsv").read_text().splitlines()
        ]
        noise = [
            [float(v) for v in line.split()]
            for line in (root / "noise.tsv").read_text().splitlines()
        ]
        assert len(ac) == len(noise) == 3, (args, ac, noise)
        assert [row[0] for row in ac] == [row[0] for row in noise]
        results.extend(v for row in ac for v in (row[1], row[3]))
        results.extend(row[1] for row in noise)
        print(*args, *(f"{v:.17g}" for v in results))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="native-bsim3v32-") as directory:
        generate(sys.argv[1], Path(directory))
