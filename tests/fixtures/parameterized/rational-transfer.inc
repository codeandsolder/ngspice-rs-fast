.param g=2 p=1 initial=0.4
v1 in 0 dc 1 ac 1
a1 in out mdl
r1 out 0 1k
.model mdl s_xfer(num_coeff=[{g}] den_coeff=[{p} {p}] denormalized_freq=1000 int_ic=[{initial}])