# Synthetic SIMetrix graph reference

`phase.net` is an independently authored four-pole RC cascade, with ideal unity-gain isolation stages. Each stage has transfer `1/(1+j*f/1000)`; hence the continuous phase is `-4*atan(f/1000)`. The frequency grid avoids sampling the discontinuity of the wrapped phase exactly. The Rust regression compares independently against this analytic function over the actual saved frequency grid.

The identical input was run using SIMetrix Elements 9.40d (x64), 27 °C, through its GUI's SIMetrix Simulator → Run Netlist on 2026-12-02. `phase.tsv` transcribes the three signed extrema shown by the vendor graph measurement table, in declaration order, with half a final displayed digit as the absolute tolerance. The separate unit-consistency trace returned two extrema with absolute magnitudes 778.0443 f and 110.44676 p degrees; the exact ordering of the two unlabeled UI rows was not established. The analytic Rust witness independently checks both extrema against zero.

Reference provenance (SHA-256):

- Input `phase.net`: `9123cfada7bbc5865c1933da08654cc156acce2fbb9ccc1a6c5277d297a8d8ff`.
- Vendor listing `phase.out`: `4099abae0309c482bb169150070c35a1dd704bfe7436d945e1c7dabcfd93cd17`.
- Initial graph screenshot: `accb962429f02df9d6aa8add44af8ab8561dced8bf3b9b4ba467b5377b87e4cc`.
- Measurement table screenshots: `ef6bf60a81a5a1c5cf6c3f22560d4cfce5b4993f4ca2d695cec736bd0ab50601` and `58eb7c4f37dd56c26e72804cab6198a7398f69031ffd82fbbdaac2a37759e812`.

See the [SIMetrix function reference](https://help.simetrix.co.uk/9.4/simetrix/user_manual/topics/commandandfunctionreference_functionreference.htm) for `phase`, `phase_rad`, and `arg` semantics. The proprietary executable and raw vendor GUI/listing evidence are not redistributed.

## Fixed-probe reductions

`fixed-nonlinear.net` is an independently authored 1:2 resistor divider, swept from 0 to 4 V in 1 V steps. Four fixed probes observe the square of the output. The vendor's SIMetrix Elements 9.40d GUI displayed maximum 4 V² at 4 V, minimum 0 V² at 0 V, mean 1.375 V², and peak-to-peak 4 V². The mean is the trapezoidal area of the sampled curve divided by the sweep span, not the arithmetic sample mean (1.5) or the exact continuous quadratic integral (4/3). The four all-zero encoded option fields were retained verbatim; other encodings are unqualified. The separate linear divider witness also returned the expected 2, 0, 1, 2 V values for these four operations.

Reference provenance (SHA-256):

- Input `fixed-nonlinear.net`: `ba800c7fd563dd5df12e3c5f693c5804843eab622db5c69fbf8f275a58aed5ee`.
- Vendor listing: `ff998e9c97fec6c6a9f749f97f9fa90f180ea096efc18d87767457b8bc37d055`.
- Measurement screenshots: `77f96a32378c3f114265bd605c09b2afe28959ddf330a0f14fc91b75905d1460`, `fce14e7fa3765a7ab4cefb96ccb13613ebb852376cd75723f2489c27da9eb480`.

The GUI table is arranged by curve label; source command order remains the prepared-plan result contract. Tests assert extrema locations as well as all values. Legacy dB-plot gain margin remains distinct from complex transfer margin: the GUI description specifies a zero-degree phase crossover and the independently attempted explicit gain/phase graph pairing returned a vendor measurement error. No mapping to native gain-margin semantics is claimed for that encoding.
