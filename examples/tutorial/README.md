# Beginner workflow (command line only)

`./run_tutorial.sh` runs the complete workflow offline in about a minute with ASE's EMT calculator:

1. import a bulk crystal (`gg inspect Cu.cif`),
2. generate a Cu(111) slab (`gg generate slab`),
3. identify adsorption and subsurface sites (`gg sites`),
4. configure chemical transformations (`transformations.yaml`, `input.yaml`),
5. validate the configuration (`gg validate`),
6. preview candidate structures (`gg preview`),
7. run a short GCBH optimization (`gg run`),
8. inspect and export the minima (`gg status`, `gg export`, `gg report`).

Everything is written to `work/`. EMT is a toy model for Cu-O; the chemical potential in
`input.yaml` is chosen only so that the run visits several compositions. Replace `calculator:` by a
real calculator (see the configuration reference) for production work.
