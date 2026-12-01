Mixed LTspice waveform and series topology
.option parhier=global
.param factor=9
.func u(x) {42}
.func lt_intrinsic_limit(x,a,b) {99}
Vroot rootval 0 'u(1)+lt_intrinsic_limit(1,2,3)'
Rroot rootval 0 1k
.inc lt.lib
.inc ps.lib
V1 p1 0 DC 1 AC 1
V2 p2 0 DC 1 AC 1
X1 p1 0 w1 o1 cell factor=2
X2 p2 0 w2 o2 cell factor=4
Rload1 o1 0 100
Rload2 o2 0 100
Rw1 w1 0 1k
Rw2 w2 0 1k
.end
