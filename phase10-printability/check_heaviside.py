"""
Check the projection against your hand work, then against finite differences.

    python check_heaviside.py

1. endpoints: rho_t = 0 -> 0 and rho_t = 1 -> 1 for every beta
2. midpoint:  rho_t = 0.5 -> 0.5 for every beta
3. your hand numbers: slope at 0.5 is 1.08 (beta 1) and 16 (beta 32),
   slope at 0.7 with beta 32 is 1.8e-4
4. finite differences: grad() matches (f(x+h) - f(x-h)) / 2h everywhere
"""
import numpy as np
from heaviside import Projection

ok = True
x = np.linspace(0, 1, 201)
for beta in [1, 2, 4, 8, 16, 32, 64]:
    p = Projection(beta)
    rb = p.forward(np.array([0.0, 0.5, 1.0]))
    e1 = max(abs(rb[0]), abs(rb[2] - 1)); e2 = abs(rb[1] - 0.5)
    h = 1e-6
    fd = (p.forward(x + h) - p.forward(x - h))/(2*h)
    e4 = np.abs(fd - p.grad(x)).max()/max(np.abs(fd).max(), 1e-30)
    good = e1 < 1e-12 and e2 < 1e-12 and e4 < 1e-6
    ok &= good
    print(f"beta {beta:3d}:  endpoint err {e1:.1e}   midpoint err {e2:.1e}   "
          f"FD grad err {e4:.1e}   {'PASS' if good else 'FAIL'}")

hand = [(1, 0.5, 1.08), (32, 0.5, 16.0), (32, 0.7, 1.8e-4)]
print("\nyour hand numbers vs code:")
for beta, r, want in hand:
    got = Projection(beta).grad(np.array([r]))[0]
    print(f"  beta {beta:2d}, rho_t {r}:  hand {want:<8g} code {got:.4g}")
print("\nALL PASS" if ok else "\nSOMETHING FAILED")
