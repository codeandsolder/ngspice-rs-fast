# Rail-driver terminal witnesses

Independent amplifier terminal observations from ngspice-rs-preprocess commit
`be970c6c38e4174d595b8d7062cf08f6f0a484fe`, `crates/model-kernel-mixed-signal/tests/fixtures/amplifier_{dc,ac}.tsv`.
DC retains the endpoints and quartiles of each contiguous source case (unique
indices); AC retains every original row. These witnesses exercise the native
MNA binding, rather than only the producer's constitutive function. Voltages
are reconstructed from source and sink drops with the low rail at zero.

The secondary-input AC fixture contains 96 independently measured QSPICE
terminal-current samples (48 decks, 100 Hz and 1 MHz), with both selected
secondaries or mixed primary/secondary selection, and with/without FT.
All decks use 5 V/0 V rails, 2.5 V forced output, GM=0.01, CAPINCM=1 nF,
CAPINNM=2 nF, configured GMIN=1e-8 S, and FT=100 kHz when enabled.
The physical primary loading remains independent of which candidate is
selected; secondary candidates receive the unloaded FT pole only.
