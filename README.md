# Sporadic failure of the OT preconditioner FULL_ALL in CP2K

System: 64 water molecules, PBE0 with ADMM (admm-dzp), OT with `PRECONDITIONER FULL_ALL`; matrix size 2560, 256 occupied orbitals. Noctua 2 (AMD Milan), foss/2025b (GCC 14.3, OpenBLAS 0.3.30, ScaLAPACK 2.2.2).

![figure](figure.png)

- `cp2k_runs/one_core_master`, `one_core_pr`: one core. The current CP2K master stops after SCF step 4 with INFO = 5121; with the change the diagonalisation succeeds. `nan.err` lists every PDSYEVD call, written by `programs/save_matrix.c`.
- `cp2k_runs/threads16_*`: the same calculation until convergence on 16 cores (energy and number of SCF steps; other jobs ran on the node, so its times are not compared).
- `cp2k_runs/timing`: two preconditioners on 16 cores, both versions alternating, three times on each of three nodes. Mean time of `make_full_all`: 5.7 s before, 5.8 s after; mean peak memory 6529 MiB before, 6537 MiB after.
- `cp2k_runs/spread_trials`: DSYEVD for the matrix with elements changed at random in the last digit, 12 runs of 420 s each (89 to 103 diagonalisations per run). `one_level`: matrix of the current CP2K master. `distinct_levels`: the same matrix with the 256 equal eigenvalues moved to distinct levels by `programs/spread.c`, with the formula of the change. All runs together: 35 of 1139 fail before, 0 of 1150 after; the figure counts the first 89 of every run.
- `cp2k_runs/pdsyevd_4_ranks`: PDSYEVD on four MPI ranks for the matrix of the current CP2K master with elements changed at random in the last digit (`programs/parallel_trials.f90`): 57 of 2894 diagonalisations return NaN in the eigenvectors with INFO = 0; in 21 of these the eigenvalues are finite. Therefore the check in CP2K looks at the eigenvectors.
- `cp2k_runs/insert_nan`: test of this check. `programs/insert_nan.c` puts one NaN into the eigenvectors of one PDSYEVD or PZHEEVD call of two CP2K regtests (H2O-plan-2, he_ot_fixed_strict_full_all; two ranks). `master`: current CP2K master, `pr`: with the change.
- `tridiagonal_matrices`: three tridiagonal matrices for which DSTEDC failed (integer n, diagonal, off-diagonal); read by `programs/tri.c`.
- `lapack_dlaed2_pdlaed2.patch`: the origin in LAPACK. DLAED2 rotates equal eigenvalues together with D(PJ)*S**2 + D(NJ)*C**2; the rounding error of C**2 + S**2 adds up until two eigenvalues for DLAED4 are equal or in the wrong order. With the patch 0 of 750 varied tridiagonal matrices fail, without it 38 of 750.
- `cp2k_distinct_reference_levels.patch`: the change in CP2K. `make_figure.py`: the figure.
