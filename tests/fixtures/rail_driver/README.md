# Rail-driver terminal witnesses

Independent amplifier terminal observations from ngspice-rs-preprocess commit
`be970c6c38e4174d595b8d7062cf08f6f0a484fe`, `crates/model-kernel-mixed-signal/tests/fixtures/amplifier_{dc,ac}.tsv`.
DC retains the endpoints and quartiles of each contiguous source case (unique
indices); AC retains every original row. These witnesses exercise the native
MNA binding, rather than only the producer's constitutive function. Voltages
are reconstructed from source and sink drops with the low rail at zero.
