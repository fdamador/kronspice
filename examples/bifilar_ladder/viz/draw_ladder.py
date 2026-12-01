# Per-turn ladder schematic of a 10-turn Tesla bifilar coil (Kron Fig. 3 without the shunt inductor).
import schemdraw, schemdraw.elements as e
import sys
N = int(sys.argv[1]) if len(sys.argv) > 1 else 10
dx = 3.0
yA, yB = 7.0, 0.0
yGA, yGB = 10.5, -3.5
off = dx/2  # strand B sits half a pitch along: its turns interleave with A's
schemdraw.config(fontsize=11, lw=1.4)
d = schemdraw.Drawing(show=False)
A = [(i*dx, yA) for i in range(N+1)]
B = [(i*dx+off, yB) for i in range(N+1)]
# series inductors, one per turn
for k in range(1, N+1):
    d.add(e.Inductor2(loops=3).at(A[k-1]).to(A[k]).label(f'$L_{{A{k}}}$', loc='top', ofst=0.1))
    d.add(e.Inductor2(loops=3).at(B[k-1]).to(B[k]).label(f'$L_{{B{k}}}$', loc='bottom', ofst=0.1))
# node dots and names
for k in range(N+1):
    d.add(e.Dot().at(A[k])); d.add(e.Dot().at(B[k]))
    d.add(e.Label().at((A[k][0]+0.45, A[k][1]-0.45)).label(f'$a_{{{k}}}$', fontsize=9))
    d.add(e.Label().at((B[k][0]+0.45, B[k][1]+0.45)).label(f'$b_{{{k}}}$', fontsize=9))
# capacitors to ground at every node (a_N and b_0 are the same node: one capacitor, drawn at a_N)
for k in range(N+1):
    d.add(e.Capacitor().at(A[k]).to((A[k][0], yGA)).label(f'$C_{{a{k}}}$', loc='bottom', fontsize=9))
    if k > 0:
        d.add(e.Capacitor().at(B[k]).to((B[k][0], yGB)).label(f'$C_{{b{k}}}$', loc='top', fontsize=9))
d.add(e.Line().at((A[0][0], yGA)).to((A[N][0], yGA)))
d.add(e.Line().at((B[1][0], yGB)).to((B[N][0], yGB)))
d.add(e.Ground().at((A[N][0], yGA)).theta(180))
d.add(e.Ground().at((B[N][0], yGB)))
# inter-winding capacitors: zigzag a_k - b_k and b_k - a_(k+1) (neighbouring turns of the two strands)
for k in range(N+1):
    d.add(e.Capacitor().at(A[k]).to(B[k]).color('#1f5fa8'))
    if k < N:
        d.add(e.Capacitor().at(B[k]).to(A[k+1]).color('#1f5fa8'))
# drive and series link
src = (A[0][0]-3.0, yA)
d.add(e.Line().at(A[0]).to(src))
d.add(e.SourceSin().at(src).to((src[0], yGA)).reverse().label('drive', loc='bottom'))
d.add(e.Line().at((src[0], yGA)).to((A[0][0], yGA)))
d.add(e.Line().at(A[N]).right(1.2)); d.add(e.Label().label('J', fontsize=13, color='#b03030').at((A[N][0]+1.7, yA)))
d.add(e.Line().at(B[0]).left(1.5)); d.add(e.Label().label('J', fontsize=13, color='#b03030').at((B[0][0]-2.0, yB)))
d.add(e.Line().at(B[N]).right(1.2)); d.add(e.Dot(open=True).at((B[N][0]+1.2, yB)).label('top terminal', loc='right'))
W = A[N][0]
d.add(e.Label().at((W/2, yGA+2.2)).label(f'Tesla bifilar coil as a per-turn ladder, {N} turns per strand (Kron 1945 Fig. 3 without the shunt inductor)', fontsize=13))
d.add(e.Label().at((W/2, yGB-1.8)).label(
    'Strand A (a$_0$→a$_{%d}$) joined at J to strand B (b$_0$→b$_{%d}$), both wound the same way.  '
    'Black C: node to ground.  Blue C: neighbouring turns of A and B.\n'
    'Not drawn: mutual inductance $M_{ij}$ between every pair of the %d turn inductors (K elements), '
    'and turn resistance.  Geometry (tube, cone, flat spiral) sets every L, M and C.' % (N, N, 2*N), fontsize=10))
d.save(f'bifilar_ladder_{N}turn.png', dpi=170)
d.save(f'bifilar_ladder_{N}turn.svg')
