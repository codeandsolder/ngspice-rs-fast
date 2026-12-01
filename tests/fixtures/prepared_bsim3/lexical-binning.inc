.param width=3u
.model n.1 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=1u wmax=5u vth0=.5 wmlt=2 rsh=0
.model n.2 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=5u wmax=10u vth0=.8 wmlt=.5 rsh=25
M1 d g s s n L=1u W={width} AD=0 NRD=1 NRS=2 DTEMP=10
Vd d 0 1
Vg g 0 1.4
Vs s 0 0