# Vortex Shedding Past a Cylinder — an OpenFOAM CFD project

---

## 1. The 60-second mental model of CFD

CFD solves the equations of fluid motion (Navier–Stokes) by chopping space into millions
of tiny cells and stepping forward in time. Every OpenFOAM case is just three folders:

| Folder | What it holds | In this case |
|---|---|---|
| `0/` | Initial & boundary conditions for each field | `U` (velocity), `p` (pressure) |
| `constant/` | Physical properties + the mesh | `transportProperties` (viscosity), `turbulenceProperties` (laminar) |
| `system/` | Numerical settings | `blockMeshDict` (grid), `controlDict` (time, outputs), `fvSchemes`, `fvSolution` |

The workflow is always the same four verbs:

```
blockMesh   ->  build the grid       (reads system/blockMeshDict)
checkMesh   ->  sanity-check it
pimpleFoam  ->  solve                (the transient incompressible solver)
paraFoam    ->  look at the answer   (post-processing in ParaView)
```

**Reynolds number** `Re = U·D/ν` is the one knob that controls the physics: free-stream
speed U, cylinder diameter D, kinematic viscosity ν. We fix U = 1 and D = 1, so we set
the Reynolds number purely by choosing ν. Re ≈ 100 sits in the clean 2D periodic-shedding
regime — simple enough to be laminar, interesting enough to oscillate.

## 2. Run it

Copy the `cylinder` folder into your run directory, then:
```bash
cd cylinder
./Allrun
```
`Allrun` runs `blockMesh`, `checkMesh`, then `pimpleFoam`, logging each to `log.*`.
The solve is ~20k cells over ~40 shedding cycles — expect roughly 10–40 minutes on a
laptop. Watch progress live:
```bash
tail -f log.pimpleFoam        # Courant number + per-step residuals stream by
```

If you'd rather run the steps by hand (good for learning):
```bash
blockMesh                     # build grid -> constant/polyMesh
checkMesh                     # expect "Mesh OK"
pimpleFoam                    # solve; Ctrl-C is safe, restart picks up
```

---

## 4. The Reynolds sweep ]

This is what elevates the project. Run the same case at three Reynolds numbers:
```bash
./Allclean && ./setRe.sh 40  && ./Allrun && python3 tools/strouhal.py   # steady wake
./Allclean && ./setRe.sh 100 && ./Allrun && python3 tools/strouhal.py   # shedding starts
./Allclean && ./setRe.sh 200 && ./Allrun && python3 tools/strouhal.py   # stronger shedding
```
(`setRe.sh` just rewrites ν = 1/Re in `transportProperties`.) Save each `strouhal.png` and the
numbers. You now have a plot of St vs Re showing the onset of vortex shedding — a textbook
result you reproduced from scratch.

---

> **Vortex Shedding Past a Cylinder — OpenFOAM CFD study.** Built a structured O-grid mesh
> and solved 2D incompressible Navier–Stokes (pimpleFoam) for Re = 40–200. Extracted the
> Strouhal number by FFT of the lift coefficient and validated against published benchmarks
> (St ≈ 0.165 at Re = 100, within ~3%). [github link]

That single bullet is concrete, quantitative, and verifiable. It beats "familiar with CFD".

---

