# PC-9692: Automatic Smoothness and Grazing-Collar Rigidity for $C^2$ (and $C^1$) Convex Billiards

Solution to **PC-9692** (*Birkhoff–Poritsky grazing-collar rigidity at $C^2$ regularity*).

## Summary of Main Results

1. **Unconditional automatic $C^\infty$ smoothness from $C^2$ positive curvature (`PROOF-9692.md`, Part I of `paper.pdf`)**:
   - **Theorem**: Suppose a strictly convex planar billiard table has a $C^2$ boundary of everywhere positive curvature. If every orbit in an invariant annulus containing all sufficiently grazing collisions has nonpositive second variation of length on all its finite pieces with fixed endpoints, then the boundary is $C^\infty$.
   - **Application to PC-9692**: A $C^0$ grazing-collar foliation by invariant essential circles implies by Birkhoff's graph theorem and elementary graph calibration that every orbit in a grazing invariant annulus satisfies the nonpositive second-variation hypothesis, without assuming symmetry, closeness to an ellipse, or regularity of physical caustics. Hence the boundary is automatically $C^\infty$.
   - The proof averages the second variation over the collision space, pairs a formal Lazutkin/Marvizi–Melrose interpolating-Hamiltonian Jacobi test (for low curvature frequencies) against a resonant spatial-frequency test making one full turn per short chord (whose quadratic cost scales as $O(\eta^3 E^2)$ while its curvature coupling is $\eta\|f\|_2^2 + O(\eta^2 E^2)$), and deduces $\|P_h k\|_2 = o(E)$ at every dyadic frequency scale and arbitrary order $m \ge 2$, placing $k$ in every Sobolev space.
2. **Optional strengthening from regular strictly convex $C^1$ boundaries (`C1-9692.md`, Part II of `paper.pdf`)**:
   - Proves unconditionally that if a strictly convex regular $C^1$ boundary has a grazing strip covered by continuous invariant essential graphs, then its turning measure is absolutely continuous with positive Hölder-continuous curvature $k \in C^\beta$ (bounded away from zero), so the boundary is $C^2$ and hence $C^\infty$ by Part I.
3. **Final step from $C^\infty$ smoothness to ellipse rigidity (transparent scope note)**:
   - Applying Theorem 1.1 of the September 24, 2026 smooth phase-foliation preprint (*Continuous Phase Foliations Create Analytic Caustic Collars*, which in turn invokes its companion manuscript *Rigidity of Smooth Billiards with a Continuous Caustic Collar*) to the $C^\infty$ positively curved table yields that the boundary is an ellipse (including a circle). The entire regularity gain from $C^1$ and $C^2$ to $C^\infty$ is proved unconditionally and independently of both September 2026 manuscripts; we verified the exact hypothesis match and did not independently re-verify their global $C^\infty$ rigidity arguments.

## Repository Contents

- `paper.pdf` / `paper/main.pdf` (`paper/main.tex`): Complete unified manuscript (Parts I–II).
- `PROOF-9692.md`: Main unconditional proof of automatic $C^\infty$ smoothness at $C^2$ regularity.
- `C1-9692.md`: Extension from regular strictly convex $C^1$ boundaries to positive Hölder-continuous curvature.
- `scripts/check.py`: Numerical verification of the exact chord variations and resonance coefficients in Eqs. (14) and (17) across 15 parameter combinations $(c, \xi, \eta)$ and step sizes $h = 1/32, 1/128, 1/512$.
- `AI_TRAJECTORY.md` and `trace/session_trace.jsonl`: Sanitized AI derivation and independent verification trajectory.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and SHA-256 integrity manifest.

## Reproducibility

```bash
python3 scripts/check.py
shasum -a 256 -c SHA256SUMS
```
