# Reproducing the BaMg2Bi2 spin-orbit spillage (target: 2.094)

This folder recreates the calculation described in `qe_spillage_pipeline.pdf`
(Duy Quan Nguyen, 2026-07) from scratch. The PDF refers to files in a
`chem-lab/qe/` directory that is not included with it, so everything here was
rebuilt from the information in the PDF plus the public sources it cites.

| file | what it is |
|---|---|
| `BaMg2Bi2.scf.nosoc.nc.in` | QE input deck, run 2a: no SOC, scalar-relativistic pseudopotentials |
| `BaMg2Bi2.scf.soc.nc.in`   | QE input deck, run 2b: SOC on, fully-relativistic pseudopotentials |
| `get_pseudos.sh`           | downloads PseudoDojo NC v0.4 PBE (SR + FR) and renames Ba/Mg/Bi files |
| `compute_spillage.py`      | the post-processor: two wavefunction sets in, spillage out |
| `run_all.sh`               | runs everything in order |

The two input decks differ only in `prefix`/`outdir`, `nbnd` (48 vs 96),
`noncolin`/`lspinorb` (false vs true) and the `_SR` vs `_FR` pseudopotential
file names. Run `diff` on them to confirm. That is the whole "run it twice" idea.

## What the pipeline does (one paragraph)

Run DFT once without spin-orbit coupling and once with it, on the identical
crystal, identical cutoffs and identical k-points, with symmetry switched off so
both runs write their wavefunctions on the same list of plane waves. Then, at
each k-point, ask how much of the "with SOC" filled space is NOT contained in
the "without SOC" filled space. That number is gamma(k). The material's
spillage is the largest gamma(k) over the grid. For BaMg2Bi2 it peaks at Gamma
and the PDF reports 2.094 (JARVIS/VASP reference: 2.075).

## Step 0: where to run it

Quantum ESPRESSO does not run natively on Windows. You already have WSL with
Ubuntu 26.04, 12 cores and 15 GB RAM, which is plenty (the PDF ran on an M2
Pro laptop in about 15 minutes total). Do all steps below in an Ubuntu terminal.

Do not run the calculation inside the OneDrive folder. QE writes hundreds of
wavefunction files and OneDrive will fight it. Copy this folder into your Linux
home first:

```bash
mkdir -p ~/qe && cp -r "/mnt/c/Users/LENOVO/OneDrive/Desktop/SFU/Fall 2026/Vol/reproduce" ~/qe/BaMg2Bi2 && cd ~/qe/BaMg2Bi2 && sed -i 's/\r$//' *.sh *.in *.py
```

(The `sed` strips Windows line endings, which would otherwise break the shell scripts.)

## Step 1: install Quantum ESPRESSO and Python deps

Option A (simplest, Ubuntu package, QE 6.7):

```bash
sudo apt update && sudo apt install -y quantum-espresso python3-numpy python3-h5py
```

Option B (closer to the PDF, QE 7.x with HDF5 output, via conda-forge):

```bash
curl -L -o Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh && bash Miniforge3.sh -b && ~/miniforge3/bin/conda init bash && exec bash
```

```bash
conda create -n qe -c conda-forge qe numpy h5py -y && conda activate qe
```

Either works. `compute_spillage.py` reads both `wfcN.dat` and `wfcN.hdf5`
(the conda-forge QE 7.0 build installed on 2026-09-04 wrote `.dat`). Check:

```bash
which pw.x mpirun && pw.x -h 2>&1 | head -3
```

## Step 2: pseudopotentials

```bash
bash get_pseudos.sh
```

This downloads the PseudoDojo NC v0.4 PBE "standard" tables (scalar-relativistic
and fully-relativistic) from pseudo-dojo.org and copies the Ba, Mg, Bi files to
`pseudo_nc/{Ba,Mg,Bi}_{SR,FR}.upf`. The script prints the valence counts; you
must see Ba 10, Mg 10, Bi 15 (total 60 electrons) and `has_so="T"` on the FR
files. These two facts are what the whole number rests on:

- **Norm-conserving** (not PAW/ultrasoft) so the plane-wave dot product is the
  exact overlap and no correction is needed (PDF Section 7).
- **Fully-relativistic** FR files carry the spin-orbit information; the SOC
  run needs both the FR file *and* `lspinorb=.true.` (PDF Section 6).

## Step 3: the two SCF runs

```bash
bash run_all.sh 12
```

This is equivalent to running by hand:

```bash
export OMP_NUM_THREADS=1
mpirun -np 12 pw.x -npool 12 -in BaMg2Bi2.scf.nosoc.nc.in > nosoc_nc_BaMg2Bi2.out
mpirun -np 12 pw.x -npool 12 -in BaMg2Bi2.scf.soc.nc.in   > soc_nc_BaMg2Bi2.out
```

`-npool 12` gives each of the 12 MPI processes its own set of k-points (144
k-points / 12 pools = 12 each). Expect roughly 2 to 3 minutes for the non-SOC
run and 10 to 15 minutes for the SOC run. If mpirun complains about running as
root or about slots, add `--oversubscribe` or lower the number to 8.

Things to look for in the `.out` files:

- `convergence has been achieved` near the end of both.
- `number of k points= 144` in both (proof that `nosym`/`noinv` worked).
- In the SOC output, `Non magnetic calculation with spin-orbit`.
- At Gamma both runs should report the same number of plane waves (the PDF
  saw 11573); `compute_spillage.py` checks this for every k-point.

## Step 4: the spillage

```bash
SPILLAGE_NELEC=60 python3 compute_spillage.py out_nosoc_nc_BaMg2Bi2/BaMg2Bi2_nosoc_nc.save out_soc_nc_BaMg2Bi2/BaMg2Bi2_soc_nc.save
```

(`run_all.sh` already does this and saves the table to `spillage_BaMg2Bi2.txt`.)

Expected output, per the PDF:

- one row per k-point with `gamma_raw` and `gamma_lowdin`;
- the two columns equal to four decimals at every k (exact overlap, PDF Section 9);
- `max gamma_raw = 2.094` at ik=1, k = (0, 0, 0), i.e. Gamma;
- the neighbouring k-points around 0.22;
- band-gap check: about 0.455 eV (no SOC) and 0.040 eV (SOC) at Gamma, 0 closures.

Small differences in the third decimal (e.g. 2.093 vs 2.094) can come from the
QE version, the BLAS library, or SCF convergence threshold. Anything within
about 0.01 of 2.094 is a successful reproduction. A value near 2.07 to 2.10
is also consistent with the JARVIS reference of 2.075.

## Result obtained on this machine (2026-09-04)

Run in WSL Ubuntu 26.04 with conda-forge QE 7.0, 12 MPI pools. Output files
are in `results/`; the full run directory with wavefunctions is `~/qe/BaMg2Bi2`
inside WSL (about 6 GB, safe to delete).

| quantity | this run | paper | JARVIS |
|---|---|---|---|
| spillage, max gamma(k) | 2.0941 at Gamma | 2.0941 | 2.075 |
| next-largest gamma | 0.2226 (k = ±0.1 along c*) | 0.22 | |
| plane waves at Gamma | 11573 | 11573 | |
| direct gap, no SOC | 0.455 eV | 0.455 eV | 0.451 |
| direct gap, with SOC | 0.040 eV | 0.040 eV | 0.040 |
| gamma_raw vs gamma_lowdin | equal to 5e-14 | equal to 4 decimals | |
| wall time non-SOC / SOC | 3.5 min / 20 min | 2.3 min / 12.7 min | |

## Step 5 (optional): the tidier occupation setting

The PDF notes that `degauss = 0.01 Ry` is wider than the 0.040 eV SOC gap, so
QE's printed occupation numbers look fractional even though the material is an
insulator. That does not affect the spillage (the script uses the fixed count
of 60), but if you want clean occupations, change in both decks:

```
occupations = 'fixed'
```

and delete the `smearing` and `degauss` lines. Rerun and confirm the spillage
barely moves.

## Where each number in the decks came from

| item | value | source |
|---|---|---|
| structure | P-3m1, a = 4.90579 Å, c = 8.29268 Å, 5 atoms | JARVIS-DFT JVASP-4053 CIF |
| atomic positions | Ba (0,0,0); Bi ±(1/3, 2/3, 0.2632); Mg (2/3,1/3,0.37645), (1/3,2/3,0.62355) | same |
| cutoffs | ecutwfc 70 Ry, ecutrho 280 Ry | PDF Listing 1 |
| k-grid | Gamma-centred 6x6x4 = 144 points | PDF Section 4 |
| bands | 48 (no SOC) / 96 (SOC) | PDF Section 5 |
| smearing | Methfessel-Paxton, degauss 0.01 Ry | PDF Listing 1 |
| N_occ | 60 electrons | Ba 10 + 2 Mg x 10 + 2 Bi x 15 (PDF Section 7, verified in the .upf files) |
| pseudopotentials | PseudoDojo NC v0.4 PBE standard, SR and FR | PDF Section 7 |
| SCF threshold | conv_thr 1e-9, mixing_beta 0.4 | not stated in PDF; reasonable defaults |

## If something goes wrong

- `plane-wave counts differ`: the two runs did not use identical cutoffs, cell,
  or `nosym`/`noinv`. Diff the two `.in` files.
- `k-point counts differ` or `k-points differ`: same cause, or one run did not finish.
- `no wfc*.hdf5 / wfc*.dat`: the run crashed before writing wavefunctions.
  Look at the end of the `.out` file.
- SOC run will not converge: try `mixing_beta = 0.3` and `electron_maxstep = 200`.
- Out of memory: reduce `-np`/`-npool` (each pool holds one full k-point).
