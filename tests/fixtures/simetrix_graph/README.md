# Synthetic SIMetrix graph reference

`phase.net` is an independently authored four-pole RC cascade, with ideal unity-gain isolation stages. Each stage has transfer `1/(1+j*f/1000)`; hence the continuous phase is `-4*atan(f/1000)`. The frequency grid avoids sampling the discontinuity of the wrapped phase exactly. The Rust regression compares independently against this analytic function over the actual saved frequency grid.

The identical input was run using SIMetrix Elements 9.40d (x64), 27 °C, through its GUI's SIMetrix Simulator → Run Netlist on 2026-12-02. `phase.tsv` transcribes the three signed extrema shown by the vendor graph measurement table, in declaration order, with half a final displayed digit as the absolute tolerance. The separate unit-consistency trace returned two extrema with absolute magnitudes 778.0443 f and 110.44676 p degrees; the exact ordering of the two unlabeled UI rows was not established. The analytic Rust witness independently checks both extrema against zero.

Reference provenance (SHA-256):

- Input `phase.net`: `9123cfada7bbc5865c1933da08654cc156acce2fbb9ccc1a6c5277d297a8d8ff`.
- Vendor listing `phase.out`: `4099abae0309c482bb169150070c35a1dd704bfe7436d945e1c7dabcfd93cd17`.
- Initial graph screenshot: `accb962429f02df9d6aa8add44af8ab8561dced8bf3b9b4ba467b5377b87e4cc`.
- Measurement table screenshots: `ef6bf60a81a5a1c5cf6c3f22560d4cfce5b4993f4ca2d695cec736bd0ab50601` and `58eb7c4f37dd56c26e72804cab6198a7398f69031ffd82fbbdaac2a37759e812`.

See the [SIMetrix function reference](https://help.simetrix.co.uk/9.4/simetrix/user_manual/topics/commandandfunctionreference_functionreference.htm) for `phase`, `phase_rad`, and `arg` semantics. The proprietary executable and raw vendor GUI/listing evidence are not redistributed.
