# Nonlinear finite elements from scratch (MATLAB and Python)

Finite element codes for large-deformation solid mechanics, written from scratch while following
Bonet, Gil & Wood, *Nonlinear Solid Mechanics for Finite Element Analysis* (Cambridge University Press),
in the course *Nonlinear Computational Mechanics* (MSc in Computational Engineering, University of Pavia, 2025/26).

Every example exists in **MATLAB** and in **Python**, and the two versions match line by line.
Comments and variable names are in Italian.

The path goes from one-degree-of-freedom problems to 3D elements with plasticity:

| Folder | Content |
|---|---|
| `01_rigid_bar_spring` | Rigid bars with springs (1 DOF): equilibrium paths, force and displacement control, Newton–Raphson, bifurcation of the perfect column, imperfect column, linearized vs nonlinear solution |
| `02_bonet_truss_1dof` | Bonet's two-bar truss: Newton–Raphson under force control, then **arc-length** to follow the snap-through, with different arc lengths |
| `03_truss_elements` | Nonlinear truss elements assembled into structures (inclined bar, truss cantilever, buckling with imperfection, snap-back of a frame), arc-length solver |
| `04_quad4_finite_strain` | **Quad4** element at finite strains, compressible **neo-Hookean** material, consistent tangent (constitutive + initial-stress part), Newton–Raphson with load increments |
| `05_hex8` | **Hex8** element: finite strains; **mean dilatation** for near-incompressible materials; **finite-strain J2 plasticity** (Hencky model, radial return mapping, isotropic hardening); **follower pressure** loads with their load stiffness |

## Verification

The codes are checked against exact solutions, finite differences and the linear theory.
All numbers below are printed by the scripts themselves (`results/output/` after `run_all.py`).

- **Tangent matrices against finite differences**: Hex8 with mean dilatation 2.7e-10, Hex8 elastoplastic in a plastic state 3.4e-10, follower pressure 9.0e-11 (relative error).
- **Quadratic convergence** of Newton–Raphson: residual 1e+00 → 8e-02 → 1e-04 → 6e-10 → 3e-15 in the nonlinear Hex8 patch test.
- **Patch test** (linear Hex8, distorted mesh): maximum nodal error 1.7e-18.
- **Large-deflection cantilever** (Quad4) against the elastica solution.
- **Uniaxial tension with plasticity** (Hex8): Kirchhoff stress and plastic strain equal to the exact solution of Bonet's Box 3.1 to every printed digit, in loading and in reverse loading; the consistent elastoplastic tangent keeps Newton's convergence rate close to 2.
- **Volumetric locking**: thick cylinder under internal pressure. As ν → 0.5 the standard Hex8 gives 2 % of the exact (Lamé) displacement at ν = 0.49999, while mean dilatation stays at 99.9 %.
- **Mesh convergence** of a beam in bending: second-order convergence of the tip displacement.

## Some results

| Snap-through with arc-length | Snap-back of a truss frame |
|---|---|
| ![](docs/figures/Esercizio_10_bis_2.png) | ![](docs/figures/Esercizio_14_1.png) |

| Quad4 cantilever vs elastica | Locking and mean dilatation |
|---|---|
| ![](docs/figures/main_Mensola_NL_1.png) | ![](docs/figures/Confronto_MD_main_Barra_Flessione_H8_MD_1.png) |

| Finite-strain plasticity vs exact solution | Mesh convergence (slope 2) |
|---|---|
| ![](docs/figures/main_Trazione_H8_EP_1.png) | ![](docs/figures/main_Convergenza_Flessione_H8_1.png) |

Column twisted by a follower pressure: about 3.5 turns.

![](docs/figures/main_Colonna_H8_2.png)

## How to run

**Python** (NumPy, SciPy, Matplotlib):

```bash
pip install -r requirements.txt
python run_all.py                       # every example, about 10 minutes
python run_all.py main_Patch_H8_NL      # a single example
```

Figures go to `results/figures/`, printed output to `results/output/`.
Each script can also be run on its own from its `Python/` folder.

**MATLAB**: open the `MatLab/` folder of an example and run the `main_*.m` (or `Esercizio_*.m`) script.
`Gen_File_*` scripts write the mesh files (`nodes`, `elements`, `bc`, `loads`, `materials`) that the solvers read.

## Structure of the solvers

Each nonlinear solver follows the same scheme (Bonet, chapter 10):

1. read the mesh and data files;
2. for each load increment, Newton–Raphson iterations: assemble internal forces **T** and tangent **K**, solve **K** Δ**u** = −**R**, update the geometry;
3. check convergence on ‖**R**‖/‖**F**‖ and print the residual at every iteration;
4. post-process: deformed shape, stresses, load–displacement curves.

## Author

Christian Canni Ferrari — MSc student in Computational Engineering and Materials Modeling, University of Pavia.
[LinkedIn](https://www.linkedin.com/in/christiancanniferrari/)
