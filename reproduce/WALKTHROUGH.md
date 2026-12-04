# Do-it-yourself walkthrough: from a crystal to the number 2.094

This is the same calculation I ran, rewritten so that *you* do every step by
hand and understand why. Budget: about 2 hours of your attention plus ~30
minutes of computer time. Do it in a fresh directory so the finished run in
`~/qe/BaMg2Bi2` stays untouched as an answer key.

Every step has three parts: **Do** (what to type), **See** (what should come
back), **Why** (what it means). Type the commands yourself rather than copying
the scripts; that is where the understanding comes from.

---

## Part 0: the ideas you need (15 minutes of reading)

You know from chemistry that electrons in an atom sit in orbitals with definite
energies, filled from the bottom up. In a crystal, the atoms repeat forever, so
the orbitals merge into *bands*: continuous ranges of allowed energies. Filled
bands are the "valence" bands, empty ones the "conduction" bands. If there is an
energy gap between the highest filled and lowest empty band, the material is an
insulator.

Five more ideas and you can follow everything:

1. **A crystal is a repeating box.** You only need to describe one box (the
   *unit cell*: its size, shape, and the atoms inside). BaMg2Bi2's box has 5
   atoms. Everything else is copies.

2. **Electrons in a crystal are waves, and waves have a direction and
   wavelength.** Physicists bundle that into a vector called **k**. Each band's
   energy depends on k, so to describe a material you sample many k values.
   Our sample is a 6 x 6 x 4 grid = 144 k-points. The special point k = 0 is
   called Gamma (Γ).

3. **DFT (density functional theory)** is the method a computer uses to solve
   the Schrödinger equation approximately for all the electrons at once. It
   guesses where the electrons are, computes the forces they feel, re-solves,
   and repeats until the answer stops changing. That loop is called **SCF**
   (self-consistent field). Quantum ESPRESSO (QE) is a free program that does
   this. Its output includes, for every k-point, the energy and the wave of
   every band.

4. **Pseudopotentials.** The inner (core) electrons of Ba and Bi never take
   part in bonding. QE replaces the nucleus + core with a smoothed
   "pseudopotential" and only computes the outer electrons. A file per element
   carries this. Two families matter here:
   - *scalar-relativistic (SR)* files: include relativity but average away
     spin-orbit coupling;
   - *fully-relativistic (FR)* files: keep spin-orbit coupling.
   Also, "norm-conserving" files store waves whose dot product is the true
   overlap; "PAW" files do not. We need norm-conserving.

5. **Spin-orbit coupling (SOC)** is a relativistic effect: an electron's spin
   interacts with its own orbital motion. It is tiny in light atoms, large in
   heavy ones like bismuth. It can shift bands enough that a filled band and an
   empty band swap places. That swap is called *band inversion* and is the
   fingerprint of a **topological insulator**.

The **spillage** measures the swap directly. Run DFT without SOC, get the set of
filled waves at each k. Run again with SOC, get the new set of filled waves.
Ask: how much of the new filled set is *not* contained in the old one? If
nothing moved, zero. If one band (two electrons' worth) swapped, about 2.
Take the largest value over all k-points. For BaMg2Bi2 it is 2.094, at Γ.

That is the whole paper. Everything below is making it happen.

---

## Part 1: get the recipe from the paper (10 min)

**Do:** open `qe_spillage_pipeline.pdf` and find these numbers. Write them in
a notebook.

- Section 1: the material, its space group, a and c.
- Listing 1: `ecutwfc`, `ecutrho`, `nbnd`, `noncolin`, `lspinorb`, `nosym`,
  `noinv`, `occupations`, `smearing`, `degauss`.
- Section 4: the k-grid.
- Section 5: the table of what differs between the two runs.
- Section 7: which pseudopotential family, and the valence electron count 60.
- Section 8: 11573 plane waves at Γ (a checksum you will hit later).
- Section 10: the three target numbers 2.094, 0.455 eV, 0.040 eV.

**Why:** the paper is a recipe. Reproducing it means using exactly these
ingredients. Anything the paper does *not* specify (SCF threshold, mixing) is
free, and you will see it does not change the answer to three decimals.

---

## Part 2: set up a Linux workspace (10 min)

QE runs on Linux. You have WSL Ubuntu. Open an Ubuntu terminal (search
"Ubuntu" in the Start menu).

**Do:**
```bash
mkdir -p ~/qe/mine && cd ~/qe/mine
```

**Why not in OneDrive?** The run writes ~6 GB of wavefunction files. OneDrive
would try to sync them and slow everything down.

QE is already installed (I did it with Miniforge, a user-space package
manager, because `sudo apt` needs your password). Activate it:

**Do:**
```bash
source ~/miniforge3/bin/activate qe
which pw.x mpirun python3
```

**See:** three paths under `~/miniforge3/envs/qe/bin/`. `pw.x` is the QE
program that does SCF. `mpirun` launches several copies of it in parallel.

If you ever want to redo the install yourself, it was:
```bash
curl -L -o Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3.sh -b -p ~/miniforge3
~/miniforge3/bin/conda create -n qe -c conda-forge qe numpy h5py -y
```

---

## Part 3: the crystal structure (15 min)

**Do:** open in a browser:
`https://www.ctcms.nist.gov/~knc6/static/JARVIS-DFT/JVASP-4053.xml`
Search the page for `_cell_length_a`. Read off a, c, and the five atom rows.

**See:**
```
a = 4.90579   c = 8.29268   (Angstrom), gamma = 120 degrees, space group P-3m1
Ba  0        0        0
Bi  0.33333  0.66667  0.26320
Bi  0.66667  0.33333  0.73680
Mg  0.66667  0.33333  0.37645
Mg  0.33333  0.66667  0.62355
```

**Why:** JARVIS is the database the paper's reference value came from, so we
take the identical structure. The positions are *fractions* of the cell edges,
which is why they run from 0 to 1. Notice the mirror symmetry: the two Bi
atoms have z = 0.2632 and 1 - 0.2632.

Check yourself: 60 valence electrons comes from Ba 10 + 2 Mg x 10 + 2 Bi x 15.
Where does 10 for Mg come from, when chemistry class says Mg has 2 valence
electrons? (Answer: the PseudoDojo files treat the 2s and 2p shell as valence
too for accuracy, 2 + 6 + 2 = 10. Same story for Ba: 5s 5p 6s. Bi: 5d 6s 6p =
10 + 2 + 3 = 15.)

---

## Part 4: pseudopotentials (10 min)

**Do:**
```bash
mkdir pseudo_nc && cd pseudo_nc
curl -L -o sr.tgz https://www.pseudo-dojo.org/pseudos/nc-sr-04_pbe_standard_upf.tgz
curl -L -o fr.tgz https://www.pseudo-dojo.org/pseudos/nc-fr-04_pbe_standard_upf.tgz
mkdir sr fr && tar xzf sr.tgz -C sr && tar xzf fr.tgz -C fr
find . -name "Ba.upf" -o -name "Mg.upf" -o -name "Bi.upf"
```

**See:** six files, three under `sr/`, three under `fr/nc-fr-04_pbe_standard/`.

**Do:** copy them to the names the input decks will use, then look inside:
```bash
for el in Ba Mg Bi; do cp $(find sr -name $el.upf) ${el}_SR.upf; cp $(find fr -name $el.upf) ${el}_FR.upf; done
grep z_valence *.upf
grep -l 'has_so="T"' *.upf
head -30 Bi_FR.upf
cd ..
```

**See:** `z_valence` 10, 10, 15. Only the `_FR` files contain `has_so="T"`
("has spin-orbit"). The header of `Bi_FR.upf` says "fully-relativistic" and
lists the atomic configuration it was generated from.

**Why:** the name breaks down as `nc` (norm-conserving), `sr`/`fr`, `04`
(table version 0.4), `pbe` (the flavour of DFT approximation), `standard`
(accuracy level), `upf` (the file format QE reads). The SOC physics of the
whole calculation is inside these FR files: someone solved the relativistic
Dirac equation for a single Bi atom and froze the result in there. QE just
reads it.

---

## Part 5: write the two input decks yourself (20 min)

Create `nosoc.in` with a text editor (`nano nosoc.in`). Type it; every line
below is explained afterwards.

```
&control
  calculation = 'scf'
  prefix      = 'nosoc'
  outdir      = './out_nosoc'
  pseudo_dir  = './pseudo_nc'
  verbosity   = 'high'
/
&system
  ibrav = 4
  A     = 4.90579
  C     = 8.29268
  nat   = 5
  ntyp  = 3
  ecutwfc = 70.0
  ecutrho = 280.0
  nbnd    = 48
  noncolin = .false.
  lspinorb = .false.
  nosym = .true.
  noinv = .true.
  occupations = 'smearing'
  smearing    = 'mp'
  degauss     = 0.01
/
&electrons
  conv_thr    = 1.0d-9
  mixing_beta = 0.4
/
ATOMIC_SPECIES
Ba 137.327 Ba_SR.upf
Mg  24.305 Mg_SR.upf
Bi 208.980 Bi_SR.upf
ATOMIC_POSITIONS crystal
Ba 0.0000000000 0.0000000000 0.0000000000
Bi 0.3333333333 0.6666666667 0.2632000000
Bi 0.6666666667 0.3333333333 0.7368000000
Mg 0.6666666667 0.3333333333 0.3764500000
Mg 0.3333333333 0.6666666667 0.6235500000
K_POINTS automatic
6 6 4 0 0 0
```

Line by line:

- `&control`: bookkeeping. `prefix` names the output files, `outdir` is where
  the wavefunctions go, `pseudo_dir` is where the .upf files are.
  `verbosity='high'` makes QE print all band energies at all k-points.
- `ibrav = 4` means "hexagonal cell"; `A` and `C` are its edge lengths in
  Angstrom. `nat` = 5 atoms, `ntyp` = 3 elements.
- `ecutwfc = 70` and `ecutrho = 280`: how many plane waves (sine waves) are
  used to build each electron wave. More = more accurate = slower. The paper
  used these, and the two runs MUST use the same values so their waves are
  built from the same set of sines (that is what lets us compare them).
- `nbnd = 48`: compute 48 bands. 60 electrons fill 30 (two per band without
  SOC); the rest are a safety margin.
- `noncolin`, `lspinorb` both false: this is the no-SOC run.
- `nosym`, `noinv` true: do NOT use crystal symmetry to skip k-points. Normally
  QE would compute fewer k-points and reconstruct the rest; but SOC changes the
  symmetry, so the two runs would end up with different k-point lists. With
  symmetry off both runs use the same 144 points in the same order.
- `occupations = 'smearing'`, `mp`, `degauss = 0.01`: smooth the boundary
  between filled and empty slightly, for numerical stability. Copied from the
  paper; Section 11 explains a small side effect.
- `conv_thr`: stop the SCF loop when the energy changes by less than this.
  `mixing_beta`: how boldly to update the guess each cycle. Not in the paper;
  reasonable defaults.
- `ATOMIC_SPECIES`: element, atomic mass, pseudopotential file.
- `ATOMIC_POSITIONS crystal`: the JARVIS fractions.
- `K_POINTS automatic 6 6 4 0 0 0`: the 6 x 6 x 4 grid, no offset (so Γ is
  included).

**Do:** make the SOC deck as a copy and change exactly six things:
```bash
cp nosoc.in soc.in
nano soc.in
```
Change `prefix` to `soc`, `outdir` to `./out_soc`, `nbnd` to 96,
`noncolin` and `lspinorb` to `.true.`, and the three `_SR.upf` to `_FR.upf`.
Then prove that is all you changed:
```bash
diff nosoc.in soc.in
```

**Why 96?** With SOC every band holds one electron instead of two (spin is no
longer a separate label), so 60 electrons fill 60 bands, and we keep the same
margin.

---

## Part 6: run the no-SOC calculation (5 min typing, 4 min waiting)

**Do:**
```bash
export OMP_NUM_THREADS=1
mpirun -np 12 pw.x -npool 12 -in nosoc.in > nosoc.out &
```
The `&` puts it in the background so you can watch it. `-np 12` starts 12
copies of pw.x; `-npool 12` gives each one 12 of the 144 k-points.

Watch it work:
```bash
grep -E "iteration #|estimated scf accuracy" nosoc.out | tail -4
```
Repeat every minute. **See:** the iteration counter climbing and the
"estimated scf accuracy" shrinking by roughly a factor of 10 each time. That
shrinking number IS the self-consistency loop converging. After ~4 minutes:
```bash
grep -E "convergence has been|number of k points|Kohn-Sham states|No symmetry|WALL" nosoc.out
```
**See:** `number of k points= 144`, `Kohn-Sham states= 48`, `No symmetry
found`, `convergence has been achieved in 10 iterations`, and a wall time of a
few minutes. (You may also see an MPI warning about "CMA support"; harmless.)

Now look at what it computed. Because of `verbosity='high'`, the energies of
all 48 bands at every k-point are in the file:
```bash
grep -A 8 "k = 0.0000 0.0000 0.0000" nosoc.out | head -12
```
**See:** a list of 48 energies in eV at Γ, eight per row, in increasing order.
Count to the 30th and 31st (row 4, 6th and 7th numbers). The 30th is the
highest filled band, the 31st the lowest empty one. In my run they were 7.2377
and 7.6928 eV, 0.455 eV apart. That is the paper's "gap without SOC" and your
first independent check.

Check the output files:
```bash
ls out_nosoc/nosoc.save | head; ls out_nosoc/nosoc.save | grep -c wfc
```
**See:** 144 files `wfc1.dat` ... `wfc144.dat` (one per k-point) plus
`data-file-schema.xml` and `charge-density.dat`. The `wfc` files are the
electron waves, the thing we are going to compare.

---

## Part 7: run the SOC calculation (1 min typing, ~20 min waiting)

**Do:**
```bash
mpirun -np 12 pw.x -npool 12 -in soc.in > soc.out &
```
Same monitoring as before. This one takes ~20 minutes because each wave now
has two components (spin up and spin down) and there are twice as many bands.

While it runs, read Part 8. When it finishes:
```bash
grep -E "convergence has been|Kohn-Sham states|spin-orbit|WALL" soc.out
grep -A 12 "k = 0.0000 0.0000 0.0000" soc.out | head -16
```
**See:** `Non magnetic calculation with spin-orbit`, 96 states, converged.
At Γ, count to the 60th and 61st energies (row 8, 4th and 5th numbers). In my
run: 7.7978 and 7.8377 eV, 0.040 eV apart. Notice every energy now appears
twice: with SOC each band holds one electron, so what was one line is now a
pair. The half-electron-volt gap nearly closed. That collapse is SOC
reshuffling the bands at Γ, and it is exactly where the spillage will peak.

---

## Part 8: understand the post-processor (30 min reading)

Open `compute_spillage.py` (a copy is in `~/qe/BaMg2Bi2/`). Read it top to
bottom with the paper's Section 9 next to you. Map these pieces:

1. `read_wfc_dat`: opens one `wfcN.dat`. QE wrote it from Fortran, which wraps
   each chunk of data in length markers; the little `rec()` helper strips
   those. Out come: `xk` (the k-point), `mill` (a list of integer triples
   naming which sine waves are used; "Miller indices"), and `c` (a table with
   one row per band and one complex number per sine wave: the wave's recipe).
   This is what "a wavefunction is concretely a list of complex numbers"
   means in the paper's Section 4.

2. `align`: both runs should use the same sine waves, but not necessarily in
   the same order. This sorts both lists by their Miller indices so column j
   means the same sine wave in both. It also refuses to continue if the two
   sets differ (which would mean you changed a cutoff or the cell).

3. `spillage_at_k`: the equation. Take the 30 filled no-SOC rows (`Cns`). Take
   the 60 filled SOC rows and split each into its spin-up half (`up`) and
   spin-down half (`dn`). Then:
   ```
   A_up = up.conj() @ Cns.T      # 60 x 30 table of overlaps <up_m | phi_a>
   A_dn = dn.conj() @ Cns.T      # 60 x 30 table of overlaps <dn_m | phi_a>
   gamma = 60 - (|A_up|^2 + |A_dn|^2).sum()
   ```
   If the SOC filled waves are just recombinations of the no-SOC filled
   waves, the squared overlaps sum to exactly 60 and gamma = 0. Every bit of
   SOC filled space that "spills" outside the no-SOC filled space lowers the
   sum and raises gamma. That is Eq. (1)/(4) of the paper, and `nocc = 60` is
   the fixed count justified in Section 11.

4. `lowdin`: a correction that would be needed with PAW pseudopotentials. With
   our norm-conserving ones it should do nothing, so the script computes gamma
   both ways and prints both. If the two columns agree, the overlap was exact.

5. `main`: loops over the 144 k-point pairs, prints a row each, reports the
   maximum, then reads the band energies from the XML to redo the gap check
   you did by eye in Parts 6 and 7.

Check yourself: why is the no-SOC set 30 rows but the SOC set 60? (Each no-SOC
row stands for two electrons, spin up and spin down; the script handles this by
overlapping the SOC up-half and down-half against the same 30 rows, which is
the same as building 60 spinors out of them.)

---

## Part 9: compute the spillage (1 min)

**Do:**
```bash
cp ~/qe/BaMg2Bi2/compute_spillage.py .
SPILLAGE_NELEC=60 python3 compute_spillage.py out_nosoc/nosoc.save out_soc/soc.save | tee spillage.txt
```

**See:** 144 rows. The first, k = (0, 0, 0), reads `2.0941  2.0941`. The rows
for k just above and below Γ along c read about 0.22. Everything else is
smaller. At the bottom: `max gamma_raw = 2.0941 at ik=1`, the raw/Löwdin
difference around 1e-14, and the gap check 0.455 / 0.040 eV with 0 closures.

Compare with the answer key:
```bash
diff <(grep -E "^ +[0-9]" spillage.txt | awk '{print $1,$6}') <(grep -E "^ +[0-9]" ~/qe/BaMg2Bi2/spillage_BaMg2Bi2.txt | awk '{print $1,$6}') && echo IDENTICAL
```

**Why 2.09 and not exactly 2?** A clean single-band inversion gives 2. The
extra 0.09 is the other filled bands also shifting a little under SOC. The
paper's rule of thumb (Section 14) is that anything above 0.5 flags a
topological candidate, so 2.09 is a very strong signal.

---

## Part 10: experiments that teach (optional, each ~25 min of compute)

Once the baseline works, change ONE thing and rerun both SCFs plus the
spillage. Predict the outcome first, then check.

1. **Break the rule "identical except SOC".** Set `ecutwfc = 60` in `soc.in`
   only. Prediction: the script refuses with "plane-wave counts differ".
2. **Turn symmetry back on** (`nosym = .false.`, `noinv = .false.` in both).
   Prediction: fewer k-points, and the two runs get different k-lists, so the
   script fails on the k-point check. This is why the paper switches it off.
3. **Change the occupation count.** Run the script with `SPILLAGE_NELEC=58`
   and `=62` (no rerun needed). Prediction: the number moves a lot. This is
   the paper's Section 12 point: on an insulator 60 is unambiguous, so the
   result is trustworthy; on a semimetal it would not be.
4. **Tidier occupations.** `occupations = 'fixed'` and delete the smearing
   lines in both decks. Prediction: spillage unchanged to 3 decimals, and the
   occupation numbers in `soc.out` become clean 1s and 0s.
5. **Coarser k-grid** `4 4 3`. Prediction: same 2.094 at Γ (Γ is always in the
   grid), fewer rows, faster run.

If your predictions match, you understand the pipeline better than most people
who only read the paper.

---

## Cleanup

Each full run leaves ~6 GB in `out_nosoc/` and `out_soc/`. Delete them when
done with `rm -rf out_nosoc out_soc`; the `.out` logs and `spillage.txt` are
small and worth keeping.
