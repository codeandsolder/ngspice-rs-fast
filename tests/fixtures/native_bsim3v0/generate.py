"""Generate independent ngspice-47 operating point/AC/noise witnesses."""
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

def body(sign, orientation, squares, capmod, nqs, noimod, temp):
    family = "nmos" if sign > 0 else "pmos"
    # Diffusion-only NQS avoids the known native drift stamp defects.
    common = 0.4
    return f"""Native BSIM3 v3.0 reference
vd supply 0 {common + 1.2 * sign * orientation}
vg g 0 dc {common + 1.5 * sign} ac 1
vb b 0 {common - .25 * sign}
vs s 0 {common}
rl supply d 2k
m1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd={squares} nrs={squares}
.model mm {family} level=8 version=3.0 capmod={capmod} nqsmod={nqs} noimod={noimod} vth0={.6*sign} k1=.5 k2=-.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 alpha0=0 js=0 elm=0
.options temp={temp} tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-12 gmin=0
"""


def generate(binary, scratch):
    print("# sign orientation squares capmod nqs noimod temp v(d) i(vd) gain.re gain.im noise")
    with tempfile.TemporaryDirectory(prefix="native-bsim3v0-", dir=scratch) as root:
        path = Path(root)
        for sign, orientation, squares, capmod, nqs, temp in itertools.product(
            (1, -1), (1, -1), (0, 2), (0, 1, 2), (0, 1), (0, 85)
        ):
            noimod = 1 if temp == 0 else 2
            deck = body(sign, orientation, squares, capmod, nqs, noimod, temp) + """.control
set numdgt=17
set wr_vecnames
set wr_singlescale
op
wrdata op.tsv v(d) i(vd)
ac lin 1 1meg 1meg
wrdata ac.tsv v(d)
noise v(d) vg lin 1 1meg 1meg
setplot noise1
wrdata noise.tsv onoise_spectrum
quit
.endc
.end
"""
            (path / "reference.cir").write_text(deck)
            for file in ("op.tsv", "ac.tsv", "noise.tsv"):
                (path / file).unlink(missing_ok=True)
            result = subprocess.run(
                [str(binary), "-b", "reference.cir"], cwd=path,
                capture_output=True, text=True, timeout=30, check=True,
            )
            def row(file, count):
                lines = (path / file).read_text().splitlines()
                if len(lines) != 2:
                    raise RuntimeError(f"{file}: {lines}\n{result.stdout}\n{result.stderr}")
                values = [float(value) for value in lines[-1].split()]
                return values[-count:]
            values = row("op.tsv", 2) + row("ac.tsv", 2) + row("noise.tsv", 1)
            print(sign, orientation, squares, capmod, nqs, noimod, temp, *values)


if __name__ == "__main__":
    generate(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve(strict=True))
