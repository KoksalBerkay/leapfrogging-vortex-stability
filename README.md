# Global Linear Stability of Leapfrogging Vortex Pairs

Köksal Berkay Denktaş · [ORCID](https://orcid.org/0009-0008-9261-1007) · [Read the paper](paper/Denktas%20-%20Global%20Linear%20Stability%20of%20Leapfrogging%20Vortex%20Pairs.pdf)
[Zenodo preprint](https://doi.org/10.5281/zenodo.25640411)


Two pairs of planar point vortices repeatedly overtake each other. If I perturb this symmetric motion, can the transverse linear dynamics switch between stability and instability more than once?

I prove that there is only one transition throughout the leapfrogging family. For the ratio $\alpha$ of the inner to the outer separation at a collinear passage, the result is

| Range | Transverse monodromy over the coefficient period |
| --- | --- |
| $3-2\sqrt{2}<\alpha<(3-\sqrt{5})/2$ | Hyperbolic |
| $\alpha=(3-\sqrt{5})/2$ | Nontrivial Jordan block at 1 |
| $(3-\sqrt{5})/2<\alpha<1$ | Elliptic |

[Goodman and Behring (2023)](https://doi.org/10.1016/j.mechrescom.2023.104068) derived the exact crossing and the critical shear. I exclude additional stability windows by controlling both trace thresholds globally. The theorem concerns transverse linear perturbations in the equal-strength point-vortex model. Nonlinear stability and distributed Euler vorticity lie outside its scope.

## Reproduce the checks

I tested Lean 4.36.0 and Node.js 22.22.3. With Lean on PATH (or elan using [lean-toolchain](lean-toolchain)) and Node.js installed, run from the repository root

```sh
./check.sh
```

No Mathlib or npm packages are needed. Set LEAN_OVERRIDE to a pinned Lean executable if needed. The two checks can also be run individually.

- `lean -DwarningAsError=true Certificate.lean` checks [nine algebraic and arithmetic statements](Certificate.lean). The script compares their axiom reports with [AXIOMS.txt](AXIOMS.txt).
- `node verify.js` runs the [interval calculation](verify.js). I use $h=(1-\alpha)^2/(8\alpha)$. The first four blocks each cover 32 closed cells up to $h=1/4$ and bound the normalized second derivative of A, B, the first derivative of C, and D at the quarter orbit. The final 64 cells bound A, B, C and D at the earlier angle $\arctan 2$. Each row reports the smallest lower endpoints across that block. The program tests strict inequalities using integers before displaying rounded decimals.

The paper derives the trace criterion and the boundary identities, justifies the Taylor remainder and finishes the singular end analytically. Lean does not verify the JavaScript implementation, the ODE enclosure or the complete theorem.

## Build the PDF

Use pdfLaTeX with a standard TeX Live installation. I used TeX Live 2026. The timestamp settings reproduce the build date on the same toolchain.

```sh
cd paper
export SOURCE_DATE_EPOCH=1798156800 FORCE_SOURCE_DATE=1
for i in 1 2 3; do pdflatex -halt-on-error -interaction=nonstopmode paper.tex || exit 1; done
```

The [main source](paper/paper.tex) includes [the validation argument](paper/certificate-method.tex). The generated paper.pdf corresponds to the named release PDF.

## License

I release the manuscript, code and documentation under [CC BY 4.0](LICENSE). See [CITATION.cff](CITATION.cff) for citation metadata.
