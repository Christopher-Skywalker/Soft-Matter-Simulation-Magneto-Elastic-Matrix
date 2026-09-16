# Twenty-period frequency scan

This scan keeps `Lambda=0.01`, `Dstar=0.1`, and `Kcontact=4e6`, reduces the
timestep from `1e-5` to `5e-6`, and targets exactly 20 field cycles for every
frequency.

The five cases with safe period checkpoints resume from the latest checkpoint.
`Omega=0.2` and `0.3` restart from the original lattice because they failed
before completing their first period. LAMMPS preserves accumulated physical
time when the timestep changes, and the rotating dipoles use absolute `time`,
so resumed field phase remains continuous.

Cases run sequentially with four MPI ranks and write new checkpoints once per
period. Analysis uses the final three cycles after all cases complete.
