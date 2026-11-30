# Independent ideal transformer reference

`reference.cir` implements a four-winding ideal transformer with conventional
dependent sources and a zero-volt current sensor. It uses no native transformer
code. The primary has 47 Ω source resistance; three independently loaded
secondary windings have ratios 2, -0.5 and 3. One secondary is isolated and
biased at 7 V common mode. Each secondary has a different parallel RC load.

Run stock ngspice-47 without compatibility mode:

```sh
ngspice -b reference.cir
```

The `wrdata` output is captured as `reference.tsv` (trailing whitespace removed).
Columns are frequency followed by real/imaginary pairs for four differential
winding voltages and four currents entering the positive winding terminals.
Generated using the SPARSE 1.3 solver in ngspice-47 (creation date
2026-08-19). The committed native test independently checks both the exact
reference and winding-current/voltage constraints at every frequency.
