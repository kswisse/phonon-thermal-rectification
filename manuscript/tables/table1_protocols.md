| Phase | System | N | Potential | dt | Equilibration | Production | Seeds | Integrator | Notes |
|---|---|---|---|---|---|---|---|---|---|
| I | BISL harmonic | 20, 21 | harmonic | — | — | — | — | exact diagonalization | BISL-SSH mapping, winding, edge modes |
| II | BISL baseline | 20 | on-site quartic, $\lambda_D=0.1$ | 0.05 | 2.0e7 steps | 120 x 1.0e5 steps | 8/dir | BAOAB, fastmath=True | topological and trivial mirror |
| II | BISL sweep | 20 | on-site quartic, $\lambda_D=0$ to $0.4$ | 0.05 | 1.5e7 steps | 80 x 1.0e5 steps | 3/dir | BAOAB, fastmath=True | harmonic limit and anharmonicity trend |
| III | BISL paired | 20 | on-site quartic, $\lambda_D=0.1$ | 0.05 | 2.0e7 steps | 120 x 1.0e5 steps | 32/dir (topo, primary); 16/dir (other controls) | BAOAB, fastmath=True | original control comparison |
| III-r | BISL paired revalidation | 20 | on-site quartic, $\lambda_D=0.1$ | 0.025 | 3.0e5 time | 6.0e5 time, 120 blocks | 32/dir | BAOAB, fastmath=False, exact OU work | used for final transport and boundary audit |
| IV | BISL anharmonicity | 20 | on-site or bond cubic/quartic | 0.05 | 2.0e7 steps | 120 x 1.0e5 steps | 24/dir (topo); 16/dir (primary) | BAOAB, fastmath=True | original model comparison |
| IV-a | BISL normalization audit | 20 | on-site or bond quartic | 0.025 | 2.0e5 time | 4.0e5 time, 80 blocks | 16/dir | BAOAB, fastmath=False | four per-system normalizations |
| V | Mechanical SSH | 19 | on-site quartic, $\lambda_D=0.1$ | 0.05 | 5.0e5 time (pilot); 2.5e5 time (new) | 5.0e5 time (pilot); 2.5e5 time (new) | 4/dir (pilot); 2/dir (new); 32 realizations | BAOAB, fastmath=True | STS and on-site disorder; NNN harmonic only |
| VI | BISL convergence | 20 | on-site quartic, $\lambda_D=0.1$ | 0.05 | 2.0e7 or 4.0e7 steps | 120 or 240 x 1.0e5 steps | 4/dir | BAOAB, fastmath=True | block averaging, drift, equilibration, averaging interval |
| VI-dt | BISL timestep validation | 20 | on-site quartic, $\lambda_D=0.1$ | 0.05, 0.025, 0.0125, 0.00625 | 3.0e5 time | 3.0e5 time, 100 blocks | 8/dir | BAOAB, fastmath=False, exact OU work | energy balance and timestep refinement |
