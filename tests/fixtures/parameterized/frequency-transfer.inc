.param g=2 f=100
.subckt filter in out params: gainv=1
a1 in out mdl
.model mdl xfer(r_i=true table=[{f} {gainv*g} 0 {3*f} 0 {gainv*g}])
.ends filter
v1 in 0 dc 1 ac 1
x1 in a filter gainv=1
x2 in b filter gainv=3
r1 a 0 1
r2 b 0 1