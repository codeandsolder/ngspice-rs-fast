.param f=100 db=20
.subckt filter in out params: gainv=1
a1 in out mdl
.model mdl polar_xfer(table=[{f} 0 0 {100*f} {db} 360] dc_gain=1 scale={gainv} low_policy=1 high_policy=1)
.ends filter
v1 in 0 dc 1 ac 1
x1 in a filter gainv=1
x2 in b filter gainv=-3
r1 a 0 1
r2 b 0 1